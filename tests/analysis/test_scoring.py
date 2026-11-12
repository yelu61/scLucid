"""Tests for scoring helpers."""

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData

from scLucid.analysis import (
    calculate_signature_matrix,
    compare_sample_scores,
    plot_delta_heatmap,
    plot_score_violin_with_stats,
    run_module_scoring_workflow,
    score_by_gene_sets,
)
from scLucid.utils.manager import load_gene_set_manager


@pytest.fixture
def scoring_adata():
    x = np.array(
        [
            [5, 4, 0, 0, 1, 1],
            [4, 5, 0, 0, 1, 1],
            [0, 1, 5, 4, 2, 2],
            [0, 0, 4, 5, 2, 2],
        ],
        dtype=float,
    )
    adata = AnnData(x)
    adata.var_names = ["CD3D", "CD3E", "NKG7", "GNLY", "ACTB", "GAPDH"]
    adata.obs_names = [f"cell_{idx}" for idx in range(adata.n_obs)]
    adata.obs["celltype"] = pd.Categorical(["T", "T", "NK", "NK"])
    adata.obs["sample_id"] = pd.Categorical(["S1", "S1", "S2", "S2"])
    adata.obs["condition"] = pd.Categorical(["ctrl", "ctrl", "tx", "tx"])
    adata.raw = adata.copy()
    return adata


@pytest.mark.parametrize("resolve_aliases,include_legacy,expected_found", [
    (False, False, 39), (True, False, 40), (True, True, 40),
])
def test_xiong_alias_scoring_preserves_provenance_and_roundtrips(
    resolve_aliases, include_legacy, expected_found, tmp_path,
):
    from anndata import read_h5ad

    signature = "Xiong2020_TREM2hi_Macrophage_40"
    feature_set = "Xiong2020_ImmuneCells_Sig_108"
    mgr = load_gene_set_manager(name="cancer_signatures", resolve_aliases=resolve_aliases)
    mgr = mgr.select_cells([signature, feature_set])
    published = load_gene_set_manager(name="cancer_signatures").CELLS[signature].markers
    genes = list(dict.fromkeys(
        ["SELENOP" if g == "SEPP1" else g for g in published]
        + mgr.CELLS[feature_set].markers + [f"control{i}" for i in range(200)]
    ))
    if include_legacy:
        genes.append("SEPP1")
    adata = AnnData(np.random.default_rng(42).normal(2, 0.5, (12, len(genes))))
    adata.var_names = genes
    score_by_gene_sets(adata, mgr, layer=None, ctrl_size=10, n_bins=5, random_state=0)
    trace = adata.uns["sclucid"]["analysis"]["scoring"]["gene_set_scoring"]
    assert trace["per_set_stats"][signature]["n_found"] == expected_found
    assert trace["per_set_stats"][signature]["scored"] == 1
    assert np.isfinite(adata.obs[f"{signature}_score"]).all()
    metadata = trace["gene_set_metadata"]
    assert metadata[feature_set]["evidence_role"] == "classifier_feature_set"
    assert "unidirectional_resistance_score" in metadata[feature_set]["not_for"]
    if resolve_aliases:
        assert metadata[signature]["symbol_resolution"]["applied_aliases"] == {"SEPP1": "SELENOP"}
    else:
        assert "symbol_resolution" not in metadata[signature]
    path = tmp_path / "scores.h5ad"
    adata.write_h5ad(path)
    saved = read_h5ad(path).uns["sclucid"]["analysis"]["scoring"]["gene_set_scoring"]
    assert saved["gene_set_metadata"][feature_set]["evidence_role"] == "classifier_feature_set"
    if resolve_aliases:
        assert saved["gene_set_metadata"][signature]["symbol_resolution"]["applied_aliases"] == {
            "SEPP1": "SELENOP"
        }


@pytest.mark.unit
def test_run_module_scoring_workflow_returns_summary_tables(scoring_adata):
    modules = {
        "T_core": ["CD3D", "CD3E", "MISSING1"],
        "NK_core": ["NKG7", "GNLY"],
    }

    scored, results = run_module_scoring_workflow(
        scoring_adata,
        modules,
        groupby="celltype",
        sample_col="sample_id",
        condition_col="condition",
        use_raw=True,
    )

    assert "T_core_score" in scored.obs.columns
    assert "NK_core_score" in scored.obs.columns
    assert set(results) >= {
        "module_summary",
        "group_mean_scores",
        "sample_mean_scores",
        "condition_mean_scores",
    }
    assert results["module_summary"]["scored"].all()
    assert set(results["group_mean_scores"]["celltype"].astype(str)) == {"T", "NK"}


@pytest.mark.unit
def test_run_module_scoring_workflow_tracks_unscored_modules(scoring_adata):
    modules = {
        "valid": ["CD3D", "CD3E"],
        "invalid": ["DOES_NOT_EXIST"],
    }

    _, results = run_module_scoring_workflow(
        scoring_adata,
        modules,
        use_raw=True,
        min_genes_required=2,
    )

    summary = results["module_summary"].set_index("module")
    assert bool(summary.loc["valid", "scored"]) is True
    assert bool(summary.loc["invalid", "scored"]) is False


def test_score_by_gene_sets_accepts_legacy_log1p_norm_alias(scoring_adata):
    scoring_adata.raw = None
    scoring_adata.layers["log1p_norm"] = np.log1p(scoring_adata.X.copy())

    result = score_by_gene_sets(
        scoring_adata,
        {"T_core": ["CD3D", "CD3E"]},
        layer="normalized",
        use_raw=False,
    )

    assert "T_core_score" in result.obs.columns


def test_calculate_signature_matrix_falls_back_when_raw_missing(scoring_adata):
    scoring_adata.raw = None
    matrix = calculate_signature_matrix(
        scoring_adata,
        {"T_core": ["CD3D", "CD3E"], "NK_core": ["NKG7", "GNLY"]},
        groupby="celltype",
        use_raw=True,
        z_score=False,
    )

    assert set(matrix.index) == {"T_core", "NK_core"}
    assert set(matrix.columns.astype(str)) == {"T", "NK"}


def test_calculate_signature_matrix_constant_zscore_has_no_nan():
    adata = AnnData(np.ones((4, 2), dtype=float))
    adata.var_names = ["GeneA", "GeneB"]
    adata.obs["celltype"] = pd.Categorical(["A", "A", "B", "B"])

    matrix = calculate_signature_matrix(
        adata,
        {"constant": ["GeneA", "GeneB"]},
        groupby="celltype",
        use_raw=True,
        z_score=True,
    )

    assert not matrix.isna().any().any()


def test_plot_delta_heatmap_reports_no_common_groups(scoring_adata):
    with pytest.raises(ValueError, match="No common"):
        plot_delta_heatmap(
            scoring_adata,
            {"T_core": ["CD3D", "CD3E"]},
            groupby="celltype",
            compare_group="condition",
            ref_group="ctrl",
            target_group="tx",
            use_raw=True,
        )


def test_plot_score_violin_with_stats_validates_input(scoring_adata):
    scoring_adata.obs["toy_score"] = [1.0, 1.1, 2.0, 2.1]

    with pytest.raises(KeyError, match="missing_score"):
        plot_score_violin_with_stats(
            scoring_adata,
            score_key="missing_score",
            groupby="condition",
            group1="ctrl",
            group2="tx",
        )

    with pytest.raises(ValueError, match="at least 2 observations"):
        plot_score_violin_with_stats(
            scoring_adata,
            score_key="toy_score",
            groupby="sample_id",
            group1="S1",
            group2="missing",
        )


def test_module_sample_group_tables_are_observed_and_sample_weighted(monkeypatch):
    import scLucid.analysis.scoring as scoring

    adata = AnnData(np.ones((6, 2)))
    adata.obs["sample"] = pd.Categorical(["s1", "s1", "s1", "s2", "s3", "s4"])
    adata.obs["condition"] = pd.Categorical(["A", "A", "A", "A", "B", "B"])
    adata.obs["celltype"] = pd.Categorical(["T"] * 6, categories=["T", "NK"])

    def known_scores(ad, *args, **kwargs):
        ad.obs["program_score"] = [0.0, 0.0, 0.0, 10.0, 20.0, 30.0]
        scoring._ensure_scoring_namespace(ad)["gene_set_scoring"] = {
            "per_set_stats": {"program": {"scored": 1, "n_input": 2, "n_found": 2}}
        }
        return ad

    monkeypatch.setattr(scoring, "score_by_gene_sets", known_scores)
    _, tables = run_module_scoring_workflow(
        adata,
        {"program": ["a", "b"]},
        sample_col="sample",
        condition_col="condition",
        groupby="celltype",
    )
    assert len(tables["sample_mean_scores"]) == 4
    samples = tables["sample_group_scores"]
    assert len(samples) == 4
    assert samples["program_score"].notna().all()
    assert set(samples["celltype"].astype(str)) == {"T"}
    means = tables["condition_group_scores"].set_index("condition")["program_score"]
    assert means.to_dict() == {"A": 5.0, "B": 25.0}


def _score_table():
    return pd.DataFrame(
        {
            "sample": [f"s{i}" for i in range(6)],
            "condition": ["A"] * 3 + ["B"] * 3,
            "program": [1.0, 2.0, 4.0, 5.0, 7.0, 8.0],
            "n_cells": [5, 100, 1000, 10, 40, 2000],
        }
    )


def test_compare_sample_scores_matches_welch_and_ignores_cell_weights():
    from scipy.stats import ttest_ind

    table = _score_table()
    original = table.copy(deep=True)
    result = compare_sample_scores(
        table,
        score_keys=["program"],
        sample_col="sample",
        condition_col="condition",
        contrasts=[("A", "B"), ("B", "A")],
    )
    expected = ttest_ind(table.loc[3:, "program"], table.loc[:2, "program"], equal_var=False)
    interval = expected.confidence_interval()
    forward, reverse = result.iloc[0], result.iloc[1]
    assert forward["status"] == "ok"
    assert forward["n_units_condition1"] == forward["n_units_condition2"] == 3
    assert forward["difference"] == pytest.approx(13 / 3)
    assert forward["p_value"] == pytest.approx(expected.pvalue)
    assert forward["ci_low"] == pytest.approx(interval.low)
    assert forward["ci_high"] == pytest.approx(interval.high)
    assert reverse["difference"] == pytest.approx(-forward["difference"])
    assert reverse["ci_low"] == pytest.approx(-forward["ci_high"])
    pd.testing.assert_frame_equal(table, original)


def test_compare_sample_scores_pairs_by_identifier_and_reports_missing_pairs():
    from scipy.stats import ttest_rel

    table = pd.DataFrame(
        {
            "sample": ["a1", "a2", "a3", "a4", "b3", "b1", "b2", "b5"],
            "condition": ["A"] * 4 + ["B"] * 4,
            "mouse": ["m1", "m2", "m3", "m4", "m3", "m1", "m2", "m5"],
            "program": [10.0, 20.0, 30.0, 40.0, 33.0, 12.0, 25.0, np.nan],
        }
    )
    result = compare_sample_scores(
        table,
        score_keys=["program"],
        sample_col="sample",
        condition_col="condition",
        contrasts=[("A", "B")],
        experimental_unit_col="mouse",
        pairing_col="mouse",
        method="paired_t",
    ).iloc[0]
    expected = ttest_rel([12.0, 25.0, 33.0], [10.0, 20.0, 30.0])
    interval = expected.confidence_interval()
    assert result["n_pairs"] == 3
    assert result["n_units_condition1"] == result["n_units_condition2"] == 3
    assert result["n_samples_condition1"] == 4
    assert result["n_nonfinite_condition2"] == 1
    assert result["n_unpaired_condition1"] == 1
    assert result["difference"] == pytest.approx(10 / 3)
    assert result["p_value"] == pytest.approx(expected.pvalue)
    assert result["ci_low"] == pytest.approx(interval.low)


@pytest.mark.parametrize(
    "case", ["cells", "repeated_unit", "cross_condition_unit", "ignored_pairing"]
)
def test_compare_sample_scores_rejects_pseudoreplication(case):
    table = _score_table()
    kwargs = {}
    if case == "cells":
        table = pd.concat([table, table.iloc[[0]]], ignore_index=True)
    elif case == "repeated_unit":
        table["mouse"] = ["m1", "m1", "m2", "m3", "m4", "m5"]
        kwargs["experimental_unit_col"] = "mouse"
    elif case == "cross_condition_unit":
        table["mouse"] = ["m1", "m2", "m3", "m1", "m2", "m3"]
        kwargs["experimental_unit_col"] = "mouse"
    else:
        kwargs["pairing_col"] = "mouse"
    with pytest.raises(ValueError):
        compare_sample_scores(
            table,
            score_keys=["program"],
            sample_col="sample",
            condition_col="condition",
            contrasts=[("A", "B")],
            **kwargs,
        )


def test_compare_sample_scores_reports_missing_and_degenerate_results_with_valid_fdr():
    from statsmodels.stats.multitest import multipletests

    table = _score_table()
    table["second"] = [0.0, 2.0, 5.0, 3.0, 4.0, 9.0]
    table["missing"] = [np.nan, np.inf, 1.0, 2.0, 3.0, 4.0]
    table["constant"] = 1.0
    result = compare_sample_scores(
        table,
        score_keys=["program", "second", "missing", "constant"],
        sample_col="sample",
        condition_col="condition",
        contrasts=[("A", "B")],
    ).set_index("score")
    assert result.loc["missing", "status"] == "insufficient_samples"
    assert result.loc["missing", "n_nonfinite_condition1"] == 2
    assert result.loc["constant", "status"] == "degenerate_variance"
    assert result.loc[["missing", "constant"], ["p_value", "q_value", "ci_low"]].isna().all().all()
    valid = result.loc[["program", "second"]]
    np.testing.assert_allclose(
        valid["q_value"], multipletests(valid["p_value"], method="fdr_bh")[1]
    )


def test_compare_sample_scores_repeated_samples_across_groups_are_not_extra_replicates():
    t = _score_table().assign(celltype="T")
    nk = _score_table().assign(celltype="NK", program=lambda df: df["program"] * 2)
    table = pd.concat([t, nk], ignore_index=True)
    table["celltype"] = pd.Categorical(table["celltype"], categories=["T", "NK", "absent"])
    result = compare_sample_scores(
        table,
        score_keys=["program"],
        sample_col="sample",
        condition_col="condition",
        contrasts=[("A", "B")],
        groupby="celltype",
    ).set_index("group")
    assert set(result.index) == {"T", "NK"}
    assert result["n_units_condition1"].eq(3).all()
    assert result.loc["NK", "difference"] == pytest.approx(2 * result.loc["T", "difference"])


def test_compare_sample_scores_nullable_missing_scores_remain_explicit():
    table = _score_table()
    table["program"] = pd.Series([pd.NA, 2.0, 4.0, 5.0, 7.0, 8.0], dtype="Float64")
    result = compare_sample_scores(
        table,
        score_keys=["program"],
        sample_col="sample",
        condition_col="condition",
        contrasts=[("A", "B")],
    ).iloc[0]
    assert result["n_nonfinite_condition1"] == 1
    assert result["n_units_condition1"] == 2
    assert result["status"] == "ok"


def test_compare_sample_scores_paired_repeated_unit_requires_explicit_aggregation():
    table = _score_table()
    table["mouse"] = ["m1", "m1", "m2", "m1", "m2", "m3"]
    with pytest.raises(ValueError, match="Repeated experimental units within condition"):
        compare_sample_scores(
            table,
            score_keys=["program"],
            sample_col="sample",
            condition_col="condition",
            contrasts=[("A", "B")],
            pairing_col="mouse",
            method="paired_t",
        )


def test_descriptive_violin_does_not_test_or_annotate_cells(scoring_adata, monkeypatch):
    import matplotlib.pyplot as plt

    import scLucid.analysis.scoring as scoring

    def forbidden_test(*args, **kwargs):
        raise AssertionError("Descriptive cell distributions must not perform a test")

    monkeypatch.setattr(scoring, "mannwhitneyu", forbidden_test)
    monkeypatch.setattr(scoring, "ttest_ind", forbidden_test)
    monkeypatch.setattr(plt, "show", lambda: None)
    scoring_adata.obs["program"] = [1.0, 2.0, 4.0, 6.0]
    ax, stats = plot_score_violin_with_stats(
        scoring_adata,
        "program",
        "condition",
        "ctrl",
        "tx",
        test=None,
    )
    assert np.isnan(stats["pvalue"])
    assert stats["cohens_d"] is None
    assert not ax.texts
    plt.close(ax.figure)
