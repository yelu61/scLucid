"""Ecosystem/longitudinal unit preservation and external replication contracts."""

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData
from scipy.stats import pearsonr

from scLucid.tumor import (
    analyze_ecosystem_covariation,
    analyze_treatment_response_trajectory,
    validate_ecosystem_covariation,
)
from scLucid.tumor.microenvironment.ecosystem import EcosystemAnalyzer


def cells():
    obs = pd.DataFrame(
        [
            dict(
                sample=f"s{i}",
                patient=f"p{i}",
                cell_type="A" if j < i + 1 else "B",
                time=0,
                treatment="drug",
                response="R" if i % 2 else "NR",
                clone="x" if j % 2 else "y",
            )
            for i in range(6)
            for j in range(8)
        ]
    )
    obs.index = obs.index.astype(str)
    obs["cell_type"] = pd.Categorical(obs.cell_type, categories=["A", "B", "unused"])
    obs["clone"] = pd.Categorical(obs.clone, categories=["x", "y", "unused"])
    return AnnData(np.ones((len(obs), 2)), obs=obs)


def test_ecotypes_cluster_samples_and_reject_pooled_or_repeated_patients():
    a = cells()
    analyzer = EcosystemAnalyzer()
    result = analyzer.identify_ecosystem_subtypes(
        a, n_clusters=2, sample_key="sample", patient_key="patient"
    )
    assert len(result) == 6
    assert result.nunique() == 2
    assert "unused_freq" not in analyzer.composition_
    with pytest.raises(ValueError, match="sample_key"):
        analyzer.identify_ecosystem_subtypes(a)
    a.obs["patient"] = "one_patient"
    with pytest.raises(ValueError, match="one sample per patient"):
        analyzer.identify_ecosystem_subtypes(
            a, n_clusters=2, sample_key="sample", patient_key="patient"
        )


def temporal(a):
    return analyze_treatment_response_trajectory(
        a, time_key="time", clone_key="clone", patient_key="patient", sample_key="sample"
    )


def test_time_summary_keeps_mixed_response_patients_separate():
    a = cells()
    result = temporal(a)
    assert len(result) == 6
    assert set(result.response) == {"R", "NR"}
    assert result.n_clones.eq(2).all()
    assert result.shannon_diversity.eq(np.log(2)).all()
    with pytest.raises(ValueError, match="patient_key"):
        analyze_treatment_response_trajectory(a, time_key="time", clone_key="clone")
    a.obs.loc[a.obs_names[0], "response"] = "R"
    with pytest.raises(ValueError, match="inconsistent"):
        temporal(a)


def features(seed=4, prefix="d"):
    rng = np.random.default_rng(seed)
    n = 45
    z = rng.normal(size=n)
    x = z * 5 + rng.normal(size=n)
    y = z * 5 + rng.normal(size=n)
    return pd.DataFrame(
        dict(
            patient=[f"{prefix}{i}" for i in range(n)],
            x=x,
            y=y,
            linked=x + rng.normal(0, 0.1, n),
            cov=z,
        )
    )


def analyze(table, **kwargs):
    return analyze_ecosystem_covariation(
        table,
        unit_col="patient",
        feature_cols=["x", "y", "linked"],
        feature_definition="programs_v1",
        feature_scale="program_score",
        **kwargs,
    )


def test_edges_match_independent_correlations_and_adjustment():
    f = features()
    raw = analyze(f, n_bootstrap=0)["edges"].iloc[0]
    assert raw.effect == pytest.approx(pearsonr(f.x, f.y).statistic)
    assert raw.p_value == pytest.approx(pearsonr(f.x, f.y).pvalue)
    adjusted = analyze(f, covariates=["cov"], n_bootstrap=30)
    design = np.column_stack([np.ones(len(f)), f["cov"]])
    residual = (
        f[["x", "y"]].values - design @ np.linalg.lstsq(design, f[["x", "y"]].values, rcond=None)[0]
    )
    assert adjusted["edges"].iloc[0].effect == pytest.approx(pearsonr(*residual.T).statistic)
    assert abs(adjusted["edges"].iloc[0].effect) < abs(raw.effect)
    pd.testing.assert_frame_equal(
        adjusted["edges"], analyze(f, covariates=["cov"], n_bootstrap=30)["edges"]
    )


def test_missing_and_constant_features_remain_reviewable():
    f = features()
    f.loc[:4, "x"] = np.nan
    f["linked"] = 1.0
    result = analyze(f, n_bootstrap=0)["edges"]
    assert result.iloc[0].n_units == 40
    assert result.iloc[0].n_missing == 5
    assert result.loc[result.feature2 == "linked", "status"].eq("not_estimable").all()
    assert result.loc[result.feature2 == "linked", "p_value"].isna().all()
    with pytest.raises(ValueError, match="one observation"):
        analyze(pd.concat([f, f.iloc[:1]]))


def test_validation_freezes_pairs_and_rejects_patient_overlap_and_definition_drift():
    discovery = analyze(features(), n_bootstrap=0)
    val = validate_ecosystem_covariation(
        discovery, features(seed=12, prefix="v"), feature_definition="programs_v1"
    )
    assert len(val["comparison"]) == 3
    assert val["comparison"].query("feature2 == 'linked'").direction_reproduced.all()
    with pytest.raises(ValueError, match="overlap"):
        validate_ecosystem_covariation(discovery, features(), feature_definition="programs_v1")
    with pytest.raises(ValueError, match="definition"):
        validate_ecosystem_covariation(
            discovery, features(prefix="v"), feature_definition="changed"
        )
    discovery["edges"] = discovery["edges"].iloc[:1]
    with pytest.raises(ValueError, match="frozen"):
        validate_ecosystem_covariation(
            discovery, features(prefix="v"), feature_definition="programs_v1"
        )


def test_external_covariate_type_is_frozen():
    f = features()
    f["batch"] = pd.Categorical(np.arange(len(f)) % 2)
    d = analyze(f, covariates=["batch"], n_bootstrap=0)
    v = features(prefix="v")
    v["batch"] = np.arange(len(v)) % 2
    with pytest.raises(ValueError, match="Covariate type"):
        validate_ecosystem_covariation(d, v, feature_definition="programs_v1")
