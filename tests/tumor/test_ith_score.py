"""Tests for the Ma 2019 malignant-cell ITH score implementation."""

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData

from scLucid.tumor import calculate_malignant_ith_scores


def make_adata(coords_by_sample, malignant_by_sample, extra_labels=None):
    """Build an AnnData with explicit PC coordinates and labels."""
    obs_rows = []
    coords = []
    for sample, pts in coords_by_sample.items():
        malignant = malignant_by_sample[sample]
        labels = extra_labels[sample] if extra_labels else None
        for i, pt in enumerate(pts):
            obs_rows.append(
                {
                    "sample": sample,
                    "is_malignant": bool(malignant[i]),
                    "cell_class": ("malignant" if malignant[i] else "t_cell")
                    if labels is None
                    else labels[i],
                }
            )
            coords.append(pt)
    obs = pd.DataFrame(obs_rows)
    obs.index = [f"cell{i}" for i in range(len(obs))]
    adata = AnnData(np.ones((len(obs), 2)), obs=obs)
    matrix = np.asarray(coords, dtype=float)
    # Geometry tests use a plane embedded in three-dimensional PC space.
    if matrix.shape[1] < 3:
        matrix = np.pad(matrix, ((0, 0), (0, 3 - matrix.shape[1])))
    adata.obsm["X_pca"] = matrix
    return adata


def test_exact_value_on_known_geometry():
    # Square corners (0,0),(2,0),(0,2),(2,2): centroid (1,1), all distances sqrt(2).
    adata = make_adata(
        {"s1": [(0, 0), (2, 0), (0, 2), (2, 2)] * 10},
        {"s1": [True] * 40},
    )
    out = calculate_malignant_ith_scores(
        adata, sample_key="sample", malignant_key="is_malignant", n_pcs=3,
        min_cells=5,
    )
    assert len(out) == 1
    row = out.iloc[0]
    assert row["status"] == "ok"
    assert row["n_malignant_cells"] == 40
    assert row["n_used"] == 40
    assert row["n_outliers_excluded"] == 0
    assert row["ith_score"] == pytest.approx(np.sqrt(2.0))


def test_ma2019_all_three_pc_outlier_and_prefilter_centroid():
    pts = [(0.0, 0.0, 0.0)] * 30 + [(100.0, 100.0, 100.0)]
    adata = make_adata({"s1": pts}, {"s1": [True] * 31})
    out = calculate_malignant_ith_scores(
        adata, sample_key="sample", malignant_key="is_malignant", n_pcs=3,
        min_cells=5,
    )
    row = out.iloc[0]
    assert row["n_outliers_excluded"] == 1
    assert row["n_used"] == 30

    # Analytic oracle: centroid=(100/31,)*3. A refitted centroid would give zero.
    assert row["ith_score"] == pytest.approx(np.sqrt(3) * 100 / 31)
    assert row["ith_score_unfiltered"] == pytest.approx(np.sqrt(3) * 6000 / 31**2)
    assert out.attrs["outlier_cell_ids"] == ["cell30"]


def test_per_sample_grouping_and_non_malignant_exclusion():
    adata = make_adata(
        {
            "s1": [(0, 0), (2, 0), (0, 2), (2, 2)] * 5 + [(50, 50)] * 5,
            "s2": [(0, 0), (4, 0), (0, 4), (4, 4)] * 5,
        },
        {
            # last five cells of s1 are non-malignant
            "s1": [True] * 20 + [False] * 5,
            "s2": [True] * 20,
        },
    )
    out = calculate_malignant_ith_scores(
        adata, sample_key="sample", malignant_key="is_malignant", n_pcs=3,
        min_cells=5,
    )
    assert set(out["sample"]) == {"s1", "s2"}
    assert out.loc[out["sample"] == "s1", "n_malignant_cells"].iloc[0] == 20
    assert out.loc[out["sample"] == "s1", "ith_score"].iloc[0] == pytest.approx(
        np.sqrt(2.0)
    )
    assert out.loc[out["sample"] == "s2", "ith_score"].iloc[0] == pytest.approx(
        2.0 * np.sqrt(2.0)
    )


def test_label_based_malignant_selection():
    adata = make_adata(
        {"s1": [(0, 0), (2, 0), (0, 2), (2, 2)] * 2 + [(50, 50)] * 4},
        {"s1": [True] * 8 + [False] * 4},
    )
    out = calculate_malignant_ith_scores(
        adata,
        sample_key="sample",
        malignant_key="cell_class",
        malignant_labels=["malignant"],
        n_pcs=3,
        min_cells=5,
    )
    assert out.iloc[0]["n_malignant_cells"] == 8
    assert out.iloc[0]["ith_score"] == pytest.approx(np.sqrt(2.0))


def test_missing_representation_fails_closed():
    adata = make_adata({"s1": [(0, 0)] * 40}, {"s1": [True] * 40})
    del adata.obsm["X_pca"]
    with pytest.raises(KeyError, match="X_pca"):
        calculate_malignant_ith_scores(
            adata, sample_key="sample", malignant_key="is_malignant"
        )


def test_excess_n_pcs_fails_closed():
    adata = make_adata({"s1": [(0, 0)] * 40}, {"s1": [True] * 40})
    with pytest.raises(ValueError, match="n_pcs"):
        calculate_malignant_ith_scores(
            adata, sample_key="sample", malignant_key="is_malignant", n_pcs=30
        )


def test_non_boolean_malignant_key_requires_labels():
    adata = make_adata({"s1": [(0, 0)] * 40}, {"s1": [True] * 40})
    with pytest.raises(ValueError, match="malignant_labels"):
        calculate_malignant_ith_scores(
            adata, sample_key="sample", malignant_key="cell_class", n_pcs=3
        )


def test_small_samples_retained_as_non_estimable():
    adata = make_adata(
        {
            "tiny": [(0, 0), (1, 1)],
            "ok": [(0, 0), (2, 0), (0, 2), (2, 2)] * 10,
        },
        {"tiny": [True, True], "ok": [True] * 40},
    )
    out = calculate_malignant_ith_scores(
        adata, sample_key="sample", malignant_key="is_malignant", n_pcs=3,
        min_cells=30,
    )
    tiny = out.loc[out["sample"] == "tiny"].iloc[0]
    assert np.isnan(tiny["ith_score"])
    assert "non_estimable" in tiny["status"]
    assert out.loc[out["sample"] == "ok", "ith_score"].iloc[0] == pytest.approx(
        np.sqrt(2.0)
    )


def test_input_is_not_mutated_and_provenance_recorded():
    adata = make_adata(
        {"s1": [(0, 0), (2, 0), (0, 2), (2, 2)] * 10},
        {"s1": [True] * 40},
    )
    obs_before = adata.obs.copy()
    out = calculate_malignant_ith_scores(
        adata, sample_key="sample", malignant_key="is_malignant", n_pcs=3,
        min_cells=5,
    )
    pd.testing.assert_frame_equal(adata.obs, obs_before)
    assert "Ma 2019" in out.attrs["references"][0]
    assert "centroid" in out.attrs["method"]


@pytest.mark.parametrize("outlier", [(100, 0, 0), (100, 100, 0), (0, 0, 0, 100)])
def test_ma_rule_does_not_trim_only_one_two_or_fourth_pc_outliers(outlier):
    pts = [tuple(0 for _ in outlier)] * 30 + [outlier]
    adata = make_adata({"s": pts}, {"s": [True] * 31})
    result = calculate_malignant_ith_scores(
        adata, sample_key="sample", malignant_key="is_malignant", n_pcs=len(outlier),
    )
    assert result.iloc[0]["n_outliers_excluded"] == 0
    assert result.iloc[0]["ith_score"] == result.iloc[0]["ith_score_unfiltered"]
    legacy = calculate_malignant_ith_scores(
        adata, sample_key="sample", malignant_key="is_malignant", n_pcs=len(outlier),
        outlier_method="distance_sd",
    )
    assert legacy.iloc[0]["n_outliers_excluded"] == 1
    assert legacy.attrs["parameters"]["outlier_method"] == "distance_sd"


@pytest.mark.parametrize("min_cells,outlier_sd,n_used", [(31, 3.0, 30), (2, 0.1, 0)])
def test_post_outlier_cell_threshold_cannot_return_ok(min_cells, outlier_sd, n_used):
    adata = make_adata(
        {"s": [(0, 0, 0)] * 30 + [(100, 100, 100)]}, {"s": [True] * 31}
    )
    result = calculate_malignant_ith_scores(
        adata, sample_key="sample", malignant_key="is_malignant", n_pcs=3,
        min_cells=min_cells, outlier_sd=outlier_sd,
    )
    row = result.iloc[0]
    assert row["n_used"] == n_used
    assert row["status"].startswith("non_estimable:")
    assert np.isnan(row["ith_score"])
    assert np.isfinite(row["ith_score_unfiltered"])


@pytest.mark.parametrize("n_finite", [0, 1, 29, 30])
def test_nonfinite_exclusion_rechecks_minimum_and_records_cells(n_finite):
    pts = [(0, 0, 0)] * n_finite + [(np.nan, np.inf, 0)] * (31 - n_finite)
    adata = make_adata({"s": pts}, {"s": [True] * 31})
    result = calculate_malignant_ith_scores(
        adata, sample_key="sample", malignant_key="is_malignant", n_pcs=3,
    )
    row = result.iloc[0]
    assert row["n_nonfinite_excluded"] == 31 - n_finite
    assert row["n_finite_cells"] == row["n_used"] == n_finite
    assert result.attrs["nonfinite_cell_ids"] == [f"cell{i}" for i in range(n_finite, 31)]
    if n_finite < 30:
        assert row["status"].startswith("non_estimable:")
        assert np.isnan(row["ith_score"])
    else:
        assert row["status"] == "ok"
        assert row["ith_score"] == 0


def test_nullable_metadata_and_zero_malignant_sample_are_audited():
    adata = make_adata({"s": [(0, 0)] * 7}, {"s": [True] * 7})
    adata.obs["sample"] = pd.array(["s", "s", "s", "empty", "unknown", None, None], dtype="string")
    adata.obs["is_malignant"] = pd.array([True, True, None, False, None, True, None], dtype="boolean")
    result = calculate_malignant_ith_scores(
        adata, sample_key="sample", malignant_key="is_malignant", n_pcs=3, min_cells=2,
    )
    rows = result.set_index("sample")
    assert set(rows.index) == {"s", "empty", "unknown"}
    assert rows.loc["s", "n_missing_malignant_labels"] == 1
    assert rows.loc["s", "n_malignant_cells"] == 2
    assert rows.loc["s", "status"] == "ok"
    assert rows.loc["empty", "n_malignant_cells"] == 0
    assert rows.loc["unknown", "n_missing_malignant_labels"] == 1
    assert rows.loc["empty", "status"].startswith("non_estimable:")
    assert result.attrs["n_missing_sample"] == 2
    assert result.attrs["n_missing_malignant_label"] == 3
    assert result.attrs["n_cells_excluded_na"] == 4  # Union, not double counting.


@pytest.mark.parametrize("storage", ["dense", "sparse", "dataframe"])
def test_representation_storage_and_ignored_trailing_dimensions(storage):
    from scipy.sparse import csr_matrix

    adata = make_adata({"s": [(-1, 0, 0), (1, 0, 0)]}, {"s": [True, True]})
    coords = np.column_stack([adata.obsm["X_pca"], [np.nan, np.inf]])
    if storage == "sparse":
        coords = csr_matrix(coords)
    elif storage == "dataframe":
        coords = pd.DataFrame(coords, index=adata.obs_names)
    adata.obsm["X_pca"] = coords
    result = calculate_malignant_ith_scores(
        adata, sample_key="sample", malignant_key="is_malignant", n_pcs=3, min_cells=2,
    )
    assert result.iloc[0]["ith_score"] == 1
    assert result.iloc[0]["n_nonfinite_excluded"] == 0


@pytest.mark.parametrize("parameter,value", [
    ("n_pcs", 0), ("n_pcs", -1), ("n_pcs", 2.5), ("n_pcs", True),
    ("n_pcs", 2), ("min_cells", 0), ("min_cells", 1), ("min_cells", 2.5),
    ("min_cells", False), ("outlier_sd", 0), ("outlier_sd", -1),
    ("outlier_sd", np.nan), ("outlier_sd", np.inf), ("outlier_sd", True),
    ("outlier_method", "unknown"), ("malignant_labels", "malignant"),
    ("malignant_labels", []), ("malignant_labels", [None]),
])
def test_invalid_parameters_fail_closed(parameter, value):
    adata = make_adata({"s": [(0, 0)] * 40}, {"s": [True] * 40})
    kwargs = {"n_pcs": 3, parameter: value}
    with pytest.raises(ValueError, match=parameter):
        calculate_malignant_ith_scores(
            adata, sample_key="sample", malignant_key="is_malignant", **kwargs,
        )


def test_no_trimming_sensitivity_and_translation_scaling():
    adata = make_adata({"s": [(-1, 0), (1, 0)]}, {"s": [True, True]})
    before = adata.obsm["X_pca"].copy()
    for scale in [1, 3]:
        adata.obsm["X_pca"] = scale * before + 20
        result = calculate_malignant_ith_scores(
            adata, sample_key="sample", malignant_key="is_malignant", n_pcs=2,
            min_cells=2, outlier_method="none",
        )
        assert result.iloc[0]["ith_score"] == pytest.approx(scale)
        assert result.iloc[0]["ith_score"] == result.iloc[0]["ith_score_unfiltered"]
        np.testing.assert_array_equal(adata.obsm["X_pca"], scale * before + 20)


def test_empty_result_has_stable_columns_and_provenance():
    adata = make_adata({"s": [(0, 0)]}, {"s": [True]})
    adata.obs["sample"] = None
    for subset in [adata, adata[:0].copy()]:
        result = calculate_malignant_ith_scores(
            subset, sample_key="sample", malignant_key="is_malignant", n_pcs=3,
        )
        assert result.empty
        assert {"sample", "ith_score", "status", "n_nonfinite_excluded"} <= set(result.columns)
        assert result.attrs["method_version"] == "2"
        assert len(result.attrs["references"]) == 1


def test_explicit_boolean_labels_are_honored():
    adata = make_adata({"s": [(-1, 0), (1, 0), (100, 0)]}, {"s": [False, False, True]})
    result = calculate_malignant_ith_scores(
        adata, sample_key="sample", malignant_key="is_malignant", malignant_labels=[False],
        n_pcs=3, min_cells=2,
    )
    assert result.iloc[0]["ith_score"] == 1


def test_boolean_categorical_with_missing_value_and_only_true_category():
    adata = make_adata({"s": [(-1, 0), (1, 0), (100, 0)]}, {"s": [True] * 3})
    adata.obs["is_malignant"] = pd.Categorical([True, True, None])
    result = calculate_malignant_ith_scores(
        adata, sample_key="sample", malignant_key="is_malignant", n_pcs=3, min_cells=2,
    )
    assert result.iloc[0]["ith_score"] == 1
    assert result.iloc[0]["n_missing_malignant_labels"] == 1


@pytest.mark.parametrize("bad_coords", [
    np.array([["a", "b", "c"], ["d", "e", "f"]]),
    np.array([[1j, 0, 0], [0, 0, 0]]),
    np.array([[1e308, 0, 0], [-1e308, 0, 0]]),
])
def test_invalid_or_overflowing_representation_cannot_produce_valid_score(bad_coords):
    adata = make_adata({"s": [(0, 0), (1, 1)]}, {"s": [True, True]})
    adata.obsm["X_pca"] = bad_coords
    with pytest.raises(ValueError, match="[Rr]epresentation"):
        calculate_malignant_ith_scores(
            adata, sample_key="sample", malignant_key="is_malignant", n_pcs=3, min_cells=2,
        )
