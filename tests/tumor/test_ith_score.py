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
    adata.obsm["X_pca"] = np.asarray(coords, dtype=float)
    return adata


def test_exact_value_on_known_geometry():
    # Square corners (0,0),(2,0),(0,2),(2,2): centroid (1,1), all distances sqrt(2).
    adata = make_adata(
        {"s1": [(0, 0), (2, 0), (0, 2), (2, 2)] * 10},
        {"s1": [True] * 40},
    )
    out = calculate_malignant_ith_scores(
        adata, sample_key="sample", malignant_key="is_malignant", n_pcs=2,
        min_cells=5,
    )
    assert len(out) == 1
    row = out.iloc[0]
    assert row["status"] == "ok"
    assert row["n_malignant_cells"] == 40
    assert row["n_used"] == 40
    assert row["n_outliers_excluded"] == 0
    assert row["ith_score"] == pytest.approx(np.sqrt(2.0))


def test_outliers_beyond_3sd_are_excluded_before_averaging():
    tight = [(0.01 * i, 0.01 * (i % 3)) for i in range(30)]
    pts = tight + [(100.0, 100.0)]
    adata = make_adata({"s1": pts}, {"s1": [True] * 31})
    out = calculate_malignant_ith_scores(
        adata, sample_key="sample", malignant_key="is_malignant", n_pcs=2,
        min_cells=5,
    )
    row = out.iloc[0]
    assert row["n_outliers_excluded"] == 1
    assert row["n_used"] == 30

    X = np.asarray(tight)
    centroid_all = np.asarray(pts).mean(axis=0)
    distances = np.linalg.norm(np.asarray(pts) - centroid_all, axis=1)
    keep = np.abs(distances - distances.mean()) <= 3.0 * distances.std(ddof=1)
    assert row["ith_score"] == pytest.approx(distances[keep].mean())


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
        adata, sample_key="sample", malignant_key="is_malignant", n_pcs=2,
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
        n_pcs=2,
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
            adata, sample_key="sample", malignant_key="cell_class", n_pcs=2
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
        adata, sample_key="sample", malignant_key="is_malignant", n_pcs=2,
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
        adata, sample_key="sample", malignant_key="is_malignant", n_pcs=2,
        min_cells=5,
    )
    pd.testing.assert_frame_equal(adata.obs, obs_before)
    assert "Ma 2019" in out.attrs["references"][0]
    assert "centroid" in out.attrs["method"]
