"""Fixed-network activity: complete profiles, real OLS and sealed handoff."""

import hashlib
import json
from copy import deepcopy

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData
from scipy import sparse, stats


def inputs():
    genes = [f"G{i}" for i in range(12)]
    weights = np.array(
        [
            [1, 0],
            [-1, 0],
            [0.5, 0],
            [-0.5, 0],
            [2, 1],
            [-2, -1],
            [0, 1],
            [0, -1],
            [0, 0.5],
            [0, -0.5],
            [0, 0],
            [0, 0],
        ]
    )
    noise = np.array([0.2, -0.3, 0.6, 0.1, -0.2, 0.3, -0.4, 0.5, -0.1, 0.2, -0.6, 0.4])
    y = np.stack(
        [5 + weights @ [1, 0.4] + noise, 5 + weights @ [-0.7, 1.1] + noise[::-1], np.full(12, 3.0)]
    )
    values = np.vstack([y[0]] * 3 + [y[1]] * 3 + [y[2]] * 3 + [y[0]])
    obs = pd.DataFrame(
        {
            "sample": ["s1"] * 3 + ["s2"] * 3 + ["constant"] * 3 + ["s1"],
            "unit": ["p1"] * 3 + ["p2"] * 3 + ["p3"] * 3 + ["p1"],
            "population": ["A"] * 9 + ["unknown"],
        },
        index=[f"c{i}" for i in range(10)],
    )
    data = AnnData(X=np.full(values.shape, 99.0), obs=obs, var=pd.DataFrame(index=genes))
    data.layers["log1p"] = sparse.csr_matrix(values)
    samples = pd.DataFrame(
        {
            "sample_id": ["s1", "s2", "constant", "empty", "missing"],
            "unit_id": ["p1", "p2", "p3", "p4", "p5"],
            "status": ["observed"] * 4 + ["missing"],
        }
    )
    network = pd.DataFrame(
        [(f"TF{j}", genes[i], weights[i, j]) for j in range(2) for i in range(12) if weights[i, j]],
        columns=["source", "target", "weight"],
    )
    network = pd.concat(
        [
            network,
            pd.DataFrame(
                [("low", "G0", 1.0), ("low", "G1", -1.0), ("absent", "absent", 1.0)],
                columns=network.columns,
            ),
        ],
        ignore_index=True,
    )
    return data, samples, network, weights, y


def parameters(**changes):
    return (
        dict(
            sample_key="sample",
            unit_key="unit",
            groupby="population",
            populations=["A", "B"],
            layer="log1p",
            min_cells=2,
            expression_provenance=dict(
                definition="frozen normalized expression",
                normalization="library size then log1p",
                scale="log1p",
                species="human",
                gene_namespace="symbol",
            ),
            population_provenance=dict(
                definition="fixed reviewed groups",
                method="manual",
                version="1",
                source="synthetic",
                origin="external_fixed",
            ),
        )
        | changes
    )


def prepare(data=None, samples=None, **changes):
    from scLucid.tools.regulators import prepare_regulator_profiles

    if data is None:
        data, samples, *_ = inputs()
    return prepare_regulator_profiles(data, samples, **parameters(**changes))


def activity(prepared=None, resource=None, **changes):
    from scLucid.tools.regulators import run_regulator_activity

    if prepared is None:
        prepared = prepare()
    if resource is None:
        resource = inputs()[2]
    params = (
        dict(
            method="ulm",
            min_targets=3,
            resource_provenance=dict(
                resource_id="fixed",
                version="1",
                source="synthetic",
                species="human",
                gene_namespace="symbol",
            ),
        )
        | changes
    )
    return run_regulator_activity(
        prepared["profiles"],
        prepared["observations"],
        prepared["genes"],
        prepared["audit"],
        resource,
        **params,
    )


def test_profiles_exact_means_complete_grid_and_input_unchanged():
    data, samples, _, _, y = inputs()
    before, obs_before, samples_before = (
        data.layers["log1p"].copy(),
        data.obs.copy(deep=True),
        samples.copy(),
    )
    result = prepare(data, samples)
    assert set(result) == {"profiles", "observations", "genes", "audit"}
    assert len(result["observations"]) == 10
    np.testing.assert_allclose(result["profiles"].iloc[0, 1:].astype(float), y[0])
    row = result["observations"].iloc[0]
    assert row.n_cells == 3 and row.total_cells == 4
    assert (
        row.observation_id
        == hashlib.sha256(json.dumps(["s1", "A"], separators=(",", ":")).encode()).hexdigest()
    )
    assert result["observations"].query("sample_id == 'missing'").total_cells.isna().all()
    assert (result["observations"].query("sample_id == 'empty'").total_cells == 0).all()
    assert (
        result["observations"]
        .query("sample_id == 'constant' and population_id == 'A'")
        .source_status.item()
        == "constant_profile"
    )
    assert result["genes"].gene_id.tolist() == data.var_names.tolist()
    assert result["audit"]["estimand"] == "activity_of_sample_population_mean_log1p_expression"
    pd.testing.assert_frame_equal(data.obs, obs_before)
    pd.testing.assert_frame_equal(samples, samples_before)
    assert (data.layers["log1p"] != before).nnz == 0
    assert np.all(data.X == 99.0) and not data.obsm


@pytest.mark.parametrize("method", ["ulm", "mlm"])
def test_native_real_ols_oracle_and_complete_target_coverage(method):
    data, samples, resource, weights, y = inputs()
    result = activity(prepare(data, samples), resource, method=method)
    assert set(result) == {
        "table",
        "sample_table",
        "observations",
        "regulators",
        "resource",
        "audit",
    }
    assert len(result["table"]) == 40
    for j in range(2):
        design = (
            np.column_stack([np.ones(12), weights[:, j]])
            if method == "ulm"
            else np.column_stack([np.ones(12), weights])
        )
        coef = np.linalg.lstsq(design, y[0], rcond=None)[0]
        residual = y[0] - design @ coef
        dof = 12 - design.shape[1]
        se = np.sqrt((residual @ residual / dof) * np.diag(np.linalg.inv(design.T @ design)))
        expected = (coef / se)[1 if method == "ulm" else j + 1]
        tf = "TF" + str(j)
        row = (
            result["table"]
            .loc[
                result["table"].sample_id.eq("s1")
                & result["table"].population_id.eq("A")
                & result["table"].regulator_id.eq(tf)
            ]
            .iloc[0]
        )
        assert row.activity == pytest.approx(expected, abs=1e-12)
        assert row.eligible
        if method == "mlm":
            assert row.native_pvalue == pytest.approx(2 * stats.t.sf(abs(expected), dof), abs=1e-14)
            assert pd.isna(row.native_padj)
        else:
            assert pd.isna(row.native_pvalue)
            assert 0 <= row.native_padj <= 1
    assert result["table"].query("regulator_id == 'low'").activity.isna().all()
    assert result["table"].query("regulator_id == 'absent'").activity.isna().all()
    assert result["table"].query("sample_id == 'constant'").activity.isna().all()
    low = result["regulators"].query("regulator_id == 'low'").iloc[0]
    assert low.n_targets_prior == 2 and low.n_targets_measured == 2
    assert low.n_positive_targets_measured == low.n_negative_targets_measured == 1
    assert low.score_column == "tf_" + hashlib.sha256(b"low").hexdigest()
    assert result["audit"]["scientific_validation"] == "NOT_EVALUATED"


@pytest.mark.parametrize("port", ["profiles", "observations", "genes", "audit"])
def test_handoff_mutation_is_rejected(port):
    result = prepare()
    if port == "profiles":
        result[port].iloc[0, 1] += 1
    elif port == "observations":
        result[port].loc[0, "unit_id"] = "another"
    elif port == "genes":
        result[port].loc[0, "gene_id"] = "another"
    else:
        result[port]["parameters"]["min_cells"] = 1
    with pytest.raises(ValueError, match="binding|hash|profile"):
        activity(result)


def test_mlm_rank_failure_never_drops_regulators():
    resource = inputs()[2]
    copy = resource.query("source == 'TF0'").assign(source="duplicate")
    with pytest.raises(ValueError, match="rank"):
        activity(resource=pd.concat([resource, copy]), method="mlm")


def test_table_roundtrip_preserves_sealed_profile(tmp_path):
    from scLucid.utils._table_io import read_table, write_table

    result = prepare()
    for port in ["profiles", "observations", "genes"]:
        path = tmp_path / f"{port}.json"
        write_table(path, result[port], index=False)
        result[port] = read_table(path)
    result["audit"] = json.loads(json.dumps(result["audit"]))
    assert len(activity(result)["table"]) == 40


@pytest.mark.parametrize(
    "change",
    [
        {"layer": None},
        {"layer": "missing"},
        {"min_cells": True},
        {"populations": ["A", "A"]},
        {"groupby": "sample"},
    ],
)
def test_invalid_profile_parameters_fail_without_mutation(change):
    data, samples, *_ = inputs()
    before = data.obs.copy()
    with pytest.raises((ValueError, KeyError)):
        prepare(data, samples, **change)
    pd.testing.assert_frame_equal(data.obs, before)


@pytest.mark.parametrize("invalid", [-1.0, np.nan, np.inf])
def test_invalid_expression_rejected(invalid):
    data, samples, *_ = inputs()
    data.layers["log1p"][0, 0] = invalid
    with pytest.raises(ValueError, match="expression|finite|nonnegative"):
        prepare(data, samples)


def test_all_missing_no_native_call(monkeypatch):
    import decoupler as dc

    data, samples, *_ = inputs()
    data = data[:0].copy()
    samples.status = "missing"
    prepared = prepare(data, samples)

    def forbidden(*args, **kwargs):
        raise AssertionError("native must not run")

    monkeypatch.setattr(dc.mt, "ulm", forbidden)
    output = activity(prepared)
    assert len(output["table"]) == 40 and output["table"].activity.isna().all()


def test_relabelled_duplicate_index_cannot_corrupt_wide_scores():
    prepared = prepare()
    expected = activity(prepared)
    prepared["observations"].index = [0] * len(prepared["observations"])
    actual = activity(prepared)
    pd.testing.assert_frame_equal(
        actual["sample_table"].reset_index(drop=True),
        expected["sample_table"].reset_index(drop=True),
    )
    pd.testing.assert_frame_equal(actual["table"], expected["table"])


def test_all_ineligible_profiles_are_masked_not_silently_finite():
    prepared = prepare(min_cells=4)
    assert not prepared["observations"].eligible.any()
    assert prepared["profiles"].iloc[:, 1:].isna().all().all()


def test_ulm_bh_uses_only_eligible_sources_and_complete_gene_background():
    _, _, _, weights, y = inputs()
    output = activity()
    pvalues = []
    for j in range(2):
        design = np.column_stack([np.ones(12), weights[:, j]])
        coef = np.linalg.lstsq(design, y[0], rcond=None)[0]
        residual = y[0] - design @ coef
        se = np.sqrt(residual @ residual / 10 * np.linalg.inv(design.T @ design)[1, 1])
        pvalues.append(2 * stats.t.sf(abs(coef[1] / se), 10))
    expected = stats.false_discovery_control(pvalues, method="bh")
    actual = (
        output["table"]
        .query("sample_id == 's1' and population_id == 'A' and eligible")
        .sort_values("regulator_id")
        .native_padj
    )
    np.testing.assert_allclose(actual, expected, rtol=1e-6, atol=1e-14)
    assert output["audit"]["design"]["n_measured_genes"] == 12
    assert output["audit"]["design"]["degrees_of_freedom"] == 10
    assert output["audit"]["design"]["modeled_regulators"] == ["TF0", "TF1"]


def test_allzero_gene_is_retained_in_native_background():
    data, samples, resource, *_ = inputs()
    data.layers["log1p"][:, -1] = 0
    output = activity(prepare(data, samples), resource)
    assert output["audit"]["design"]["n_measured_genes"] == 12
    assert output["audit"]["native_parameters"]["empty"] is False
    assert (
        output["table"]
        .query("sample_id == 's1' and population_id == 'A' and eligible")
        .activity.notna()
        .all()
    )


@pytest.mark.parametrize("case", ["duplicate", "bool", "zero", "nan", "infinity", "missing_id"])
def test_invalid_resource_is_rejected_without_input_mutation(case):
    resource = inputs()[2]
    if case == "duplicate":
        resource = pd.concat([resource, resource.iloc[:1]])
    elif case == "missing_id":
        resource.loc[0, "source"] = None
    else:
        resource["weight"] = resource.weight.astype(object)
        resource.loc[0, "weight"] = {"bool": True, "zero": 0, "nan": np.nan, "infinity": np.inf}[
            case
        ]
    before = deepcopy(resource)
    with pytest.raises(ValueError):
        activity(resource=resource)
    pd.testing.assert_frame_equal(resource, before)


@pytest.mark.parametrize(
    "case",
    [
        "unknown_sample",
        "unit_conflict",
        "duplicate_sample",
        "missing_with_cells",
        "numeric_population",
    ],
)
def test_metadata_conflicts_never_guess_ids(case):
    data, samples, *_ = inputs()
    if case == "unknown_sample":
        data.obs.loc["c0", "sample"] = "unlisted"
    elif case == "unit_conflict":
        data.obs.loc["c0", "unit"] = "wrong"
    elif case == "duplicate_sample":
        samples = pd.concat([samples, samples.iloc[:1]])
    elif case == "missing_with_cells":
        samples.loc[0, "status"] = "missing"
    else:
        data.obs.loc["c0", "population"] = 1
    with pytest.raises(ValueError):
        prepare(data, samples)


def test_unknown_backend_version_does_not_inherit_pvalue_semantics(monkeypatch):
    import scLucid.tools.regulators as module

    original = module.importlib.metadata.version
    monkeypatch.setattr(
        module.importlib.metadata,
        "version",
        lambda key: "2.2.0" if key == "decoupler" else original(key),
    )
    with pytest.raises(ValueError, match="Unsupported decoupler"):
        activity()


@pytest.mark.parametrize("method", ["ulm", "mlm"])
def test_near_constant_profiles_are_unavailable_at_numeric_resolution(method):
    data, samples, *_ = inputs()
    data.layers["log1p"] = sparse.csr_matrix(10 + 1e-14 * (data.layers["log1p"].toarray() - 5))
    prepared = prepare(data, samples)
    assert (
        prepared["observations"]
        .query("sample_id in ['s1', 's2'] and population_id == 'A'")
        .source_status.tolist()
        == ["near_constant_profile"] * 2
    )
    assert activity(prepared, method=method)["table"].activity.isna().all()


@pytest.mark.parametrize("method", ["ulm", "mlm"])
def test_small_resolvable_profiles_still_use_real_native_scores(method):
    data, samples, *_ = inputs()
    data.layers["log1p"] = sparse.csr_matrix(10 + 1e-4 * (data.layers["log1p"].toarray() - 5))
    result = activity(prepare(data, samples), method=method)
    assert len(result["table"].query("eligible")) == 4


def test_near_collinear_mlm_native_disagreement_is_rejected():
    resource = inputs()[2]
    first = resource.query("source == 'TF0'").set_index("target").weight
    second = resource.query("source == 'TF1'").set_index("target").weight
    perturbed = first.add(second * 1e-7, fill_value=0)
    replacement = pd.DataFrame(
        {"source": "TF1", "target": perturbed.index, "weight": perturbed.values}
    )
    resource = pd.concat([resource.query("source != 'TF1'"), replacement], ignore_index=True)
    with pytest.raises(ValueError, match="numerical|QR"):
        activity(resource=resource, method="mlm")


@pytest.mark.parametrize("method", ["ulm", "mlm"])
def test_perfect_fit_profiles_are_non_estimable_not_epsilon_significance(method):
    data, samples, _, weights, _ = inputs()
    matrix = data.layers["log1p"].toarray()
    matrix[:3] = 5 + weights[:, 0]
    data.layers["log1p"] = sparse.csr_matrix(matrix)
    output = activity(prepare(data, samples), method=method)
    rows = output["table"].query("sample_id == 's1' and population_id == 'A'")
    assert rows.activity.isna().all()
    assert set(rows.source_status) == {"non_estimable"}
    assert "near_zero_model_residual_variance" in rows.source_reason.iloc[0]
