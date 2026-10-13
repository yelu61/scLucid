"""Tests for cell-type proportion statistics."""

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData
from pydantic import ValidationError

from scLucid.analysis.config import ProportionConfig as PublicProportionConfig
from scLucid.analysis.proportion.config import ProportionConfig
from scLucid.analysis.proportion.pseudobulk import (
    _auto_configure_analysis,
    celltype_proportion_analysis,
)
from scLucid.analysis.proportion.stats import (
    _run_ancom_like_clr_test,
    composition_transform,
    run_statistical_test,
)


def test_proportion_config_accepts_kruskal():
    cfg = ProportionConfig(
        celltype_col="cell_type",
        sample_col="sample",
        condition_col="condition",
        test_method="kruskal",
    )

    assert cfg.test_method == "kruskal"


def test_proportion_config_defaults_to_clr_sample_level():
    cfg = ProportionConfig(
        celltype_col="cell_type",
        sample_col="sample",
        condition_col="condition",
    )

    assert cfg.test_method == "clr-t-test"
    assert cfg.composition_transform == "clr"


def test_proportion_auto_configure_false_preserves_method_and_empty_plot_plan():
    adata = AnnData(X=np.ones((24, 1)))
    adata.obs["sample"] = np.repeat([f"s{i}" for i in range(6)], 4)
    adata.obs["condition"] = adata.obs["sample"].map(
        {"s0": "A", "s1": "A", "s2": "A", "s3": "B", "s4": "B", "s5": "B"}
    )
    config = ProportionConfig(
        celltype_col="cell_type",
        sample_col="sample",
        condition_col="condition",
        auto_configure=False,
        test_method="clr-t-test",
        plot_types=[],
    )

    resolved = _auto_configure_analysis(adata, config)

    assert resolved.test_method == "clr-t-test"
    assert resolved.plot_types == []


def test_proportion_config_rejects_unimplemented_fisher():
    with pytest.raises(ValidationError):
        ProportionConfig(
            celltype_col="cell_type",
            sample_col="sample",
            condition_col="condition",
            test_method="fisher",
        )


def test_public_proportion_config_rejects_unimplemented_fisher():
    with pytest.raises(ValidationError):
        PublicProportionConfig(
            celltype_col="cell_type",
            sample_col="sample",
            condition_col="condition",
            test_method="fisher",
        )


@pytest.mark.parametrize("config_class", [ProportionConfig, PublicProportionConfig])
def test_proportion_config_explicit_contrast_serializes_and_validates(config_class):
    config = config_class(
        celltype_col="cell_type",
        sample_col="sample",
        condition_col="condition",
        contrast=("reference", "test"),
    )
    assert config.model_dump()["contrast"] == ("reference", "test")
    with pytest.raises(ValidationError, match="distinct"):
        config_class(
            celltype_col="cell_type",
            sample_col="sample",
            condition_col="condition",
            contrast=("same", "same"),
        )


@pytest.mark.parametrize("method", ["clr-t-test", "clr-wilcoxon", "clr-ols", "t-test"])
def test_explicit_contrast_is_invariant_to_rows_and_reverses_effect(method):
    prop_df = pd.DataFrame(
        {"T": [0.6, 0.65, 0.7, 0.2, 0.3, 0.35], "B": [0.4, 0.35, 0.3, 0.8, 0.7, 0.65]},
        index=["r1", "r2", "r3", "t1", "t2", "t3"],
    )
    condition = pd.Series(["Zref"] * 3 + ["Atest"] * 3, index=prop_df.index)
    batch = pd.Series(["x", "y", "x"] * 2, index=prop_df.index)

    def run(frame, contrast):
        return (
            run_statistical_test(
                frame,
                condition_col="condition",
                test_method=method,
                sample_to_cond=condition.reindex(frame.index),
                sample_to_batch=batch,
                contrast=contrast,
                legacy_exploratory=method == "t-test",
            )
            .set_index("cell_type")
            .sort_index()
        )

    forward = run(prop_df, ("Zref", "Atest"))
    shuffled = run(prop_df.sample(frac=1, random_state=19), ("Zref", "Atest"))
    reverse = run(prop_df.iloc[::-1], ("Atest", "Zref"))
    assert set(forward["direction"]) == {"Atest - Zref"}
    assert set(forward["contrast_source"]) == {"explicit"}
    np.testing.assert_allclose(forward["mean_diff"], shuffled["mean_diff"])
    np.testing.assert_allclose(forward["pval"], shuffled["pval"])
    np.testing.assert_allclose(forward["mean_diff"], -reverse["mean_diff"])
    np.testing.assert_allclose(forward["pval"], reverse["pval"])
    np.testing.assert_allclose(forward["padj"], reverse["padj"])
    if "ci_lower" in forward:
        np.testing.assert_allclose(forward["ci_lower"], -reverse["ci_upper"])
        np.testing.assert_allclose(forward["ci_upper"], -reverse["ci_lower"])


def test_explicit_paired_contrast_keeps_mouse_pairs_when_shuffled():
    prop_df = pd.DataFrame(
        {"T": [0.2, 0.3, 0.4, 0.5, 0.55, 0.7], "B": [0.8, 0.7, 0.6, 0.5, 0.45, 0.3]},
        index=["m1_L", "m2_L", "m3_L", "m1_R", "m2_R", "m3_R"],
    )
    condition = pd.Series(["L"] * 3 + ["R"] * 3, index=prop_df.index)
    pair = pd.Series(["m1", "m2", "m3"] * 2, index=prop_df.index)
    results = []
    for contrast, seed in [(("L", "R"), 1), (("R", "L"), 2)]:
        frame = prop_df.sample(frac=1, random_state=seed)
        results.append(
            run_statistical_test(
                frame,
                condition_col="side",
                test_method="clr-paired-t-test",
                sample_to_cond=condition.reindex(frame.index),
                sample_to_pair=pair,
                contrast=contrast,
            )
            .set_index("cell_type")
            .sort_index()
        )
    forward, reverse = results
    assert set(forward["n_pairs"]) == {3}
    np.testing.assert_allclose(forward["mean_diff"], -reverse["mean_diff"])
    np.testing.assert_allclose(forward["pval"], reverse["pval"])
    np.testing.assert_allclose(forward["ci_lower"], -reverse["ci_upper"])


@pytest.mark.parametrize("contrast", [("A", "missing"), ("A", "A"), ("", "B")])
def test_explicit_contrast_rejects_invalid_or_unobserved_conditions(contrast):
    frame = pd.DataFrame({"T": [0.2, 0.4], "B": [0.8, 0.6]}, index=["s1", "s2"])
    condition = pd.Series(["A", "B"], index=frame.index)
    with pytest.raises(ValueError, match="contrast"):
        run_statistical_test(frame, "condition", "clr-t-test", condition, contrast=contrast)


def test_explicit_contrast_does_not_silently_remove_third_condition():
    frame = pd.DataFrame({"T": [0.2, 0.4, 0.6], "B": [0.8, 0.6, 0.4]})
    condition = pd.Series(["A", "B", "C"])
    with pytest.raises(ValueError, match="subset the input explicitly"):
        run_statistical_test(frame, "condition", "clr-t-test", condition, contrast=("A", "B"))


def test_workflow_alluvial_uses_equal_sample_means_and_explicit_order(monkeypatch):
    from scLucid.analysis.proportion import pseudobulk

    rows = []
    samples = [("a1", "A", 90, 10), ("a2", "A", 1, 9), ("b1", "B", 4, 16), ("b2", "B", 6, 14)]
    for sample, condition, n_t, n_b in samples:
        rows.extend(
            {"sample": sample, "condition": condition, "cell_type": cell_type}
            for cell_type in ["T"] * n_t + ["B"] * n_b
        )
    adata = AnnData(np.ones((len(rows), 1)), obs=pd.DataFrame(rows))
    adata = adata[np.random.default_rng(12).permutation(adata.n_obs)].copy()
    plotted = []
    monkeypatch.setattr(
        pseudobulk,
        "plot_celltype_alluvial",
        lambda group_props, **kwargs: plotted.append(group_props.copy()),
    )
    config = ProportionConfig(
        celltype_col="cell_type",
        sample_col="sample",
        condition_col="condition",
        contrast=("B", "A"),
        auto_configure=False,
        test_method="clr-t-test",
        plot_types=["alluvial"],
    )
    _, stats = celltype_proportion_analysis(adata, config)
    assert len(plotted) == 1
    assert list(plotted[0].index) == ["B", "A"]
    assert plotted[0].loc["A", "T"] == pytest.approx(0.5)
    np.testing.assert_allclose(plotted[0].sum(axis=1), 1.0)
    assert set(stats["direction"]) == {"A - B"}
    assert adata.uns["sclucid"]["proportion"]["design"]["contrast_source"] == "explicit"


def test_deseq2_proportion_backend_returns_standard_columns():
    pytest.importorskip("pydeseq2")
    count_df = pd.DataFrame(
        {
            "T": [40, 42, 38, 180, 176, 184],
            "B": [180, 176, 184, 40, 42, 38],
        },
        index=["a1", "a2", "a3", "b1", "b2", "b3"],
    )
    sample_to_cond = pd.Series(["A", "A", "A", "B", "B", "B"], index=count_df.index)

    result = run_statistical_test(
        count_df,
        condition_col="condition",
        test_method="deseq2",
        sample_to_cond=sample_to_cond,
        multiple_testing_correction=None,
    )

    assert set(result["cell_type"]) == {"T", "B"}
    assert {"log2fc", "statistic", "pval", "padj", "direction", "method"}.issubset(
        result.columns
    )
    assert set(result["method"]) == {"deseq2"}
    assert result[result["cell_type"] == "T"]["log2fc"].iloc[0] > 0


def test_two_group_statistics_use_condition2_minus_condition1_direction():
    count_df = pd.DataFrame(
        {"T": [0.2, 0.3, 0.8, 0.9]},
        index=["s1", "s2", "s3", "s4"],
    )
    sample_to_cond = pd.Series(["A", "A", "B", "B"], index=count_df.index)

    result = run_statistical_test(
        count_df,
        condition_col="condition",
        test_method="t-test",
        sample_to_cond=sample_to_cond,
        multiple_testing_correction=None,
        legacy_exploratory=True,
    )

    row = result.iloc[0]
    assert row["condition1"] == "A"
    assert row["condition2"] == "B"
    assert row["direction"] == "B - A"
    assert row["mean_diff"] == pytest.approx(0.6)
    assert row["inference_level"] == "exploratory_legacy_proportion"
    assert row["claim_level"] == "exploratory_hypothesis_generation"
    assert row["model_type"] == "raw_proportion_legacy_test"
    assert bool(row["valid_for_publication_inference"]) is False
    assert "compositional" in row["compositional_data_warning"]


def test_clr_ttest_reports_compositional_effect_ci_and_fdr():
    prop_df = pd.DataFrame(
        {
            "T": [0.7, 0.65, 0.2, 0.25],
            "B": [0.2, 0.25, 0.6, 0.55],
            "NK": [0.1, 0.1, 0.2, 0.2],
        },
        index=["a1", "a2", "b1", "b2"],
    )
    sample_to_cond = pd.Series(["A", "A", "B", "B"], index=prop_df.index)

    clr = composition_transform(prop_df, pseudocount=0.01)
    result = run_statistical_test(
        prop_df,
        condition_col="condition",
        test_method="clr-t-test",
        sample_to_cond=sample_to_cond,
        composition_pseudocount=0.01,
    )

    assert clr.mean(axis=1).abs().max() < 1e-10
    assert {"effect_size", "ci_lower", "ci_upper", "padj", "inference_level"}.issubset(
        result.columns
    )
    assert set(result["method"]) == {"clr-t-test"}
    assert set(result["inference_level"]) == {"sample_level"}
    assert set(result["claim_level"]) == {"sample_level_clr_compositional_inference"}
    assert set(result["model_type"]) == {"sample_level_clr_test"}


def test_composition_transform_closes_count_input():
    count_df = pd.DataFrame({"T": [10, 5], "B": [30, 15], "NK": [10, 30]})

    clr = composition_transform(count_df, pseudocount=0.01)
    expected = composition_transform(
        count_df.div(count_df.sum(axis=1), axis=0),
        pseudocount=0.01,
    )

    pd.testing.assert_frame_equal(clr, expected)
    assert clr.mean(axis=1).abs().max() < 1e-10


def test_composition_transform_keeps_closed_proportions():
    prop_df = pd.DataFrame({"T": [0.2, 0.5], "B": [0.3, 0.25], "NK": [0.5, 0.25]})

    clr = composition_transform(prop_df, pseudocount=0.01)
    manual = np.log(prop_df + 0.01)
    manual = manual.sub(manual.mean(axis=1), axis=0)

    pd.testing.assert_frame_equal(clr, manual)


def test_composition_transform_converts_percent_input():
    percent_df = pd.DataFrame({"T": [20.0, 50.0], "B": [30.0, 25.0], "NK": [50.0, 25.0]})
    prop_df = percent_df / 100.0

    clr = composition_transform(percent_df, pseudocount=0.01)
    expected = composition_transform(prop_df, pseudocount=0.01)

    pd.testing.assert_frame_equal(clr, expected)


def test_composition_transform_closes_subcomposition_input():
    sub_df = pd.DataFrame({"T": [0.2, 0.1], "B": [0.3, 0.2], "NK": [0.1, 0.2]})

    clr = composition_transform(sub_df, pseudocount=0.01)
    expected = composition_transform(sub_df.div(sub_df.sum(axis=1), axis=0), pseudocount=0.01)

    pd.testing.assert_frame_equal(clr, expected)


def test_composition_transform_rejects_negative_values():
    with pytest.raises(ValueError, match="non-negative"):
        composition_transform(pd.DataFrame({"T": [0.5], "B": [-0.1]}))


def test_pseudobulk_single_replicate_proportion_marked_descriptive():
    adata = AnnData(X=np.ones((6, 1)))
    adata.obs["sample"] = ["s1", "s1", "s1", "s2", "s2", "s2"]
    adata.obs["condition"] = ["A", "A", "A", "B", "B", "B"]
    adata.obs["cell_type"] = ["T", "T", "B", "T", "B", "B"]

    cfg = ProportionConfig(
        celltype_col="cell_type",
        sample_col="sample",
        condition_col="condition",
        test_method="clr-t-test",
        auto_configure=True,
        plot_types=[],
    )
    _, stat_df = celltype_proportion_analysis(adata, cfg)

    assert not stat_df.empty
    assert set(stat_df["inference_level"]) == {"descriptive_sample_level"}
    assert set(stat_df["claim_level"]) == {"descriptive_effect_size_only"}
    assert not stat_df["valid_for_publication_inference"].any()
    assert stat_df["pval"].isna().all()


def test_chi_square_returns_global_pvalue_and_celltype_contributions():
    count_df = pd.DataFrame(
        {"T": [10, 12, 2, 3], "B": [2, 1, 10, 12]},
        index=["s1", "s2", "s3", "s4"],
    )
    sample_to_cond = pd.Series(["A", "A", "B", "B"], index=count_df.index)

    result = run_statistical_test(
        count_df,
        condition_col="condition",
        test_method="chi-square",
        sample_to_cond=sample_to_cond,
        multiple_testing_correction=None,
    )

    assert set(result["cell_type"]) == {"T", "B"}
    assert {"overall_pval", "method_note", "observed_A", "expected_A"}.issubset(result.columns)
    assert set(result["claim_level"]) == {"exploratory_global_composition_screen"}
    assert set(result["model_type"]) == {"global_chi_square_contingency_contribution"}
    assert result["statistic"].gt(0).all()


def test_run_statistical_test_kruskal():
    count_df = pd.DataFrame(
        {
            "T": [0.1, 0.2, 0.8, 0.9, 0.4, 0.5],
            "B": [0.6, 0.5, 0.2, 0.1, 0.3, 0.2],
        },
        index=["s1", "s2", "s3", "s4", "s5", "s6"],
    )
    sample_to_cond = pd.Series(
        ["A", "A", "B", "B", "C", "C"],
        index=count_df.index,
    )

    result = run_statistical_test(
        count_df,
        condition_col="condition",
        test_method="kruskal",
        sample_to_cond=sample_to_cond,
        legacy_exploratory=True,
    )

    assert set(result["cell_type"]) == {"T", "B"}
    assert {"statistic", "pval", "padj"}.issubset(result.columns)


def test_pseudobulk_kruskal_uses_sample_level_metadata():
    adata = AnnData(X=np.ones((6, 1)))
    adata.obs["sample"] = ["s1", "s1", "s2", "s2", "s3", "s3"]
    adata.obs["condition"] = ["A", "A", "B", "B", "C", "C"]
    adata.obs["cell_type"] = ["T", "B", "T", "T", "B", "B"]

    cfg = ProportionConfig(
        celltype_col="cell_type",
        sample_col="sample",
        condition_col="condition",
        test_method="kruskal",
        auto_configure=True,
        legacy_exploratory=True,
        plot_types=[],
    )

    prop_df, stat_df = celltype_proportion_analysis(adata, cfg)

    assert list(prop_df.index) == ["s1", "s2", "s3"]
    assert not stat_df.empty
    assert set(stat_df["cell_type"]) == {"T", "B"}


def test_recommend_sccoda_reference_selects_stable_abundant_cell_type():
    from scLucid.analysis.proportion.sccoda import recommend_sccoda_reference

    count_df = pd.DataFrame(
        {
            "Stable": [500, 520, 480, 510],
            "Rare": [10, 15, 8, 12],
            "Variable": [100, 300, 50, 250],
        },
        index=["s1", "s2", "s3", "s4"],
    )

    ref, diag = recommend_sccoda_reference(count_df)

    assert ref == "Stable"
    assert {"mean_frac", "cv"}.issubset(diag.columns)
    assert diag.loc["Stable", "mean_frac"] > diag.loc["Rare", "mean_frac"]


def test_ancom_like_clr_test_returns_expected_columns_and_tags():
    count_df = pd.DataFrame(
        {
            "T": [70, 65, 20, 25],
            "B": [20, 25, 60, 55],
            "NK": [10, 10, 20, 20],
        },
        index=["a1", "a2", "b1", "b2"],
    )
    metadata_df = pd.DataFrame(
        {
            "sample": ["a1", "a2", "b1", "b2"],
            "condition": ["A", "A", "B", "B"],
        }
    )

    result = _run_ancom_like_clr_test(
        count_df,
        metadata_df,
        condition_col="condition",
        sample_col="sample",
    )

    assert set(result["cell_type"]) == {"T", "B", "NK"}
    assert {"pval", "padj", "w_statistic", "significant", "method"}.issubset(result.columns)
    assert set(result["method"]) == {"ancom-like-clr"}
    assert set(result["inference_level"]) == {"sample_level"}
    assert set(result["claim_level"]) == {"ancom_like_clr_heuristic"}
    assert "ANCOM-BC" in result["proportion_review_note"].iloc[0]


def test_raw_proportion_tests_require_legacy_exploratory_flag():
    count_df = pd.DataFrame(
        {"T": [0.2, 0.3, 0.8, 0.9]},
        index=["s1", "s2", "s3", "s4"],
    )
    sample_to_cond = pd.Series(["A", "A", "B", "B"], index=count_df.index)

    with pytest.raises(ValueError, match="legacy_exploratory=True"):
        run_statistical_test(
            count_df,
            condition_col="condition",
            test_method="t-test",
            sample_to_cond=sample_to_cond,
        )

    result = run_statistical_test(
        count_df,
        condition_col="condition",
        test_method="t-test",
        sample_to_cond=sample_to_cond,
        legacy_exploratory=True,
    )
    assert not result.empty
    assert set(result["inference_level"]) == {"exploratory_legacy_proportion"}
    assert "compositional" in result["compositional_data_warning"].iloc[0]


def test_pseudobulk_two_group_plots_use_sample_level_metadata():
    adata = AnnData(X=np.ones((8, 1)))
    adata.obs["sample"] = ["s1", "s1", "s2", "s2", "s3", "s3", "s4", "s4"]
    adata.obs["condition"] = ["A", "A", "A", "A", "B", "B", "B", "B"]
    adata.obs["patient"] = ["p1", "p1", "p2", "p2", "p1", "p1", "p2", "p2"]
    adata.obs["cell_type"] = ["T", "B", "T", "T", "B", "B", "T", "B"]

    cfg = ProportionConfig(
        celltype_col="cell_type",
        sample_col="sample",
        condition_col="condition",
        pairing_col="patient",
        test_method="t-test",
        auto_configure=False,
        legacy_exploratory=True,
        plot_types=["box", "diff", "shift", "paired_shift", "composition_pca", "clr_heatmap"],
    )

    prop_df, stat_df = celltype_proportion_analysis(adata, cfg)

    assert list(prop_df.index) == ["s1", "s2", "s3", "s4"]
    assert "effect_size_cohens_d" in stat_df.columns


def test_proportion_rejects_sample_condition_conflicts():
    """A sample may not be silently assigned the first of several conditions."""
    adata = AnnData(X=np.ones((8, 1)))
    adata.obs["sample"] = ["s1"] * 4 + ["s2"] * 4
    adata.obs["condition"] = ["A", "A", "B", "B"] + ["B"] * 4
    adata.obs["cell_type"] = ["T", "B"] * 4
    cfg = ProportionConfig(
        celltype_col="cell_type",
        sample_col="sample",
        condition_col="condition",
        plot_types=[],
    )

    with pytest.raises(ValueError, match="conflicting sample mappings"):
        celltype_proportion_analysis(adata, cfg)


def test_proportion_paired_design_counts_complete_experimental_units():
    rows = []
    for donor_index, donor in enumerate(["p1", "p2", "p3"]):
        for condition in ["pre", "post"]:
            sample = f"{donor}_{condition}"
            t_cells = 2 + donor_index + (3 if condition == "post" else 0)
            b_cells = 8 - t_cells
            for cell_type in ["T"] * t_cells + ["B"] * b_cells:
                rows.append(
                    {
                        "sample": sample,
                        "condition": condition,
                        "patient": donor,
                        "cell_type": cell_type,
                    }
                )
    adata = AnnData(X=np.ones((len(rows), 1)), obs=pd.DataFrame(rows))
    cfg = ProportionConfig(
        celltype_col="cell_type",
        sample_col="sample",
        condition_col="condition",
        experimental_unit_col="patient",
        pairing_col="patient",
        test_method="clr-paired-t-test",
        auto_configure=False,
        plot_types=[],
    )

    _, stat_df = celltype_proportion_analysis(adata, cfg)

    design = adata.uns["sclucid"]["proportion"]["design"]
    assert design["experimental_unit_col"] == "patient"
    assert design["n_complete_pairs"] == 3
    assert design["replicate_basis"] == "complete_pairs"
    assert set(stat_df["n_complete_pairs"]) == {3}
    assert stat_df["valid_for_publication_inference"].all()


def test_proportion_rejects_pair_column_that_does_not_identify_repeated_units():
    rows = []
    for donor in ["p1", "p2", "p3"]:
        for condition in ["pre", "post"]:
            for cell_type in ["T", "T", "B", "B"]:
                rows.append(
                    {
                        "sample": f"{donor}_{condition}",
                        "condition": condition,
                        "patient": donor,
                        "shared_pair": "all_patients",
                        "cell_type": cell_type,
                    }
                )
    adata = AnnData(X=np.ones((len(rows), 1)), obs=pd.DataFrame(rows))
    config = ProportionConfig(
        celltype_col="cell_type",
        sample_col="sample",
        condition_col="condition",
        experimental_unit_col="patient",
        pairing_col="shared_pair",
        test_method="clr-paired-t-test",
        auto_configure=False,
        plot_types=[],
    )

    with pytest.raises(ValueError, match="must uniquely identify"):
        celltype_proportion_analysis(adata, config)


def test_proportion_does_not_promote_legacy_raw_test_to_formal_inference():
    adata = AnnData(X=np.ones((16, 1)))
    adata.obs["sample"] = np.repeat(["a1", "a2", "b1", "b2"], 4)
    adata.obs["condition"] = adata.obs["sample"].map(
        {"a1": "A", "a2": "A", "b1": "B", "b2": "B"}
    )
    adata.obs["cell_type"] = ["T", "T", "B", "B"] * 4
    cfg = ProportionConfig(
        celltype_col="cell_type",
        sample_col="sample",
        condition_col="condition",
        test_method="t-test",
        auto_configure=False,
        legacy_exploratory=True,
        plot_types=[],
    )

    _, stat_df = celltype_proportion_analysis(adata, cfg)

    assert set(stat_df["inference_level"]) == {"exploratory_legacy_proportion"}
    assert not stat_df["valid_for_publication_inference"].any()


def test_proportion_rejects_condition_batch_confounding():
    adata = AnnData(X=np.ones((16, 1)))
    adata.obs["sample"] = np.repeat(["a1", "a2", "b1", "b2"], 4)
    adata.obs["condition"] = adata.obs["sample"].map(
        {"a1": "A", "a2": "A", "b1": "B", "b2": "B"}
    )
    adata.obs["batch"] = adata.obs["condition"].map({"A": "batch1", "B": "batch2"})
    adata.obs["cell_type"] = ["T", "T", "B", "B"] * 4
    cfg = ProportionConfig(
        celltype_col="cell_type",
        sample_col="sample",
        condition_col="condition",
        batch_col="batch",
        test_method="clr-ols",
        auto_configure=False,
        plot_types=[],
    )

    with pytest.raises(ValueError, match="rank deficient"):
        celltype_proportion_analysis(adata, cfg)


def test_proportion_rejects_missing_values_in_configured_covariate():
    adata = AnnData(X=np.ones((16, 1)))
    adata.obs["sample"] = np.repeat(["a1", "a2", "b1", "b2"], 4)
    adata.obs["condition"] = adata.obs["sample"].map(
        {"a1": "A", "a2": "A", "b1": "B", "b2": "B"}
    )
    adata.obs["batch"] = adata.obs["sample"].map(
        {"a1": "batch1", "a2": None, "b1": "batch1", "b2": "batch2"}
    )
    adata.obs["cell_type"] = ["T", "T", "B", "B"] * 4
    config = ProportionConfig(
        celltype_col="cell_type",
        sample_col="sample",
        condition_col="condition",
        batch_col="batch",
        test_method="clr-ols",
        auto_configure=False,
        plot_types=[],
    )

    with pytest.raises(ValueError, match="complete non-empty metadata in 'batch'"):
        celltype_proportion_analysis(adata, config)


def test_ancom_like_clr_allows_unpaired_two_condition_design():
    adata = AnnData(X=np.ones((24, 1)))
    adata.obs["sample"] = np.repeat(["a1", "a2", "a3", "b1", "b2", "b3"], 4)
    adata.obs["condition"] = adata.obs["sample"].map(
        {"a1": "A", "a2": "A", "a3": "A", "b1": "B", "b2": "B", "b3": "B"}
    )
    adata.obs["cell_type"] = ["T", "T", "B", "B"] * 6
    config = ProportionConfig(
        celltype_col="cell_type",
        sample_col="sample",
        condition_col="condition",
        test_method="ancom-like-clr",
        auto_configure=False,
        plot_types=[],
    )

    _, results = celltype_proportion_analysis(adata, config)

    assert not results.empty
    assert set(results["method"]) == {"ancom-like-clr"}
    assert not results["valid_for_publication_inference"].any()
