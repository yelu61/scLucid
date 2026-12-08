"""Native CNV scores retain the current fit's cell identities at handoff."""

from copy import deepcopy

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData
from scipy import sparse

from scLucid.tumor.cnv.infercnv import CNVAnalyzer, infer_cnv


def cells(*, coordinates=True):
    rng = np.random.default_rng(17)
    counts = rng.poisson(8, size=(110, 60)).astype(float)
    counts[60:, :30] += rng.poisson(12, size=(50, 30))
    var = pd.DataFrame(index=[f"gene_{i}" for i in range(60)])
    if coordinates:
        var["chromosome"] = ["1"] * 30 + ["2"] * 30
        var["start"] = np.arange(60)
        var["end"] = np.arange(1, 61)
    data = AnnData(
        -np.ones_like(counts),
        obs=pd.DataFrame(
            {"cell_type": ["reference"] * 60 + ["query"] * 50},
            index=[f"cell_{i}" for i in range(110)],
        ),
        var=var,
    )
    data.layers["counts"] = sparse.csr_matrix(counts)
    data.uns["existing"] = {"retain": "original"}
    return data


def analyzer():
    return CNVAnalyzer(layer="counts", window_size=11)


def assert_unchanged(data, original):
    pd.testing.assert_frame_equal(data.obs, original.obs)
    pd.testing.assert_frame_equal(data.var, original.var)
    np.testing.assert_array_equal(data.X, original.X)
    assert (data.layers["counts"] != original.layers["counts"]).nnz == 0
    assert data.uns == original.uns
    assert not data.obsm


@pytest.mark.parametrize("coordinates", [True, False])
def test_first_fit_scores_are_indexed_by_cells_and_survive_public_handoff(coordinates):
    data = cells(coordinates=coordinates)
    original = data.copy()
    fitted = analyzer().fit(data, reference_cells="reference")

    pd.testing.assert_index_equal(fitted.chromosome_scores_.index, data.obs_names)
    pd.testing.assert_index_equal(fitted.tumor_scores_.index, data.obs_names)
    assert np.isfinite(fitted.chromosome_scores_.to_numpy()).all()
    assert np.isfinite(fitted.tumor_scores_.to_numpy()).all()
    assert fitted.tumor_scores_.gt(0).any()
    result = infer_cnv(
        data,
        reference_cells="reference",
        layer="counts",
        window_size=11,
        copy=True,
        predict_aneuploid=False,
    )
    assert result.obs.cnv_score.notna().all()
    np.testing.assert_allclose(result.obs.cnv_score, fitted.tumor_scores_)
    for column in fitted.chromosome_scores_:
        np.testing.assert_allclose(result.obs[column], fitted.chromosome_scores_[column])
    assert_unchanged(data, original)


@pytest.mark.parametrize("n_cells", [110, 100])
def test_refit_replaces_cell_index_and_matches_a_fresh_analyzer(n_cells):
    initial = cells()
    next_data = initial[:n_cells][::-1].copy()
    next_data.obs_names = [f"new_{i}" for i in range(n_cells)]
    initial_snapshot, next_snapshot = initial.copy(), next_data.copy()
    fitted = analyzer().fit(initial, reference_cells="reference")
    previous_scores = deepcopy(fitted.tumor_scores_)

    fitted.fit(next_data, reference_cells="reference")

    pd.testing.assert_index_equal(fitted.chromosome_scores_.index, next_data.obs_names)
    pd.testing.assert_index_equal(fitted.tumor_scores_.index, next_data.obs_names)
    assert np.isfinite(fitted.tumor_scores_).all()
    fresh = analyzer().fit(next_data, reference_cells="reference")
    pd.testing.assert_series_equal(fitted.tumor_scores_, fresh.tumor_scores_)
    pd.testing.assert_frame_equal(fitted.chromosome_scores_, fresh.chromosome_scores_)
    assert not fitted.tumor_scores_.index.equals(previous_scores.index)
    assert_unchanged(initial, initial_snapshot)
    assert_unchanged(next_data, next_snapshot)
