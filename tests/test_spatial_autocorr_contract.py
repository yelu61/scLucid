"""Numerical contracts for the spatial autocorrelation primitives."""

import numpy as np
import pytest
from anndata import AnnData
from scipy import sparse

from scLucid.tools.spatial import SpatialAutocorrConfig, compute_spatial_autocorr
from scLucid.tools.spatial.autocorr import _geary_c


@pytest.mark.parametrize("as_sparse", [False, True])
def test_geary_c_matches_hand_calculated_weighted_graph(as_sparse):
    # S0=10; sum(w_ij * (x_i-x_j)^2)=31; sum((x-mean(x))^2)=14/3.
    # C=(n-1)/(2*S0) * 31/(14/3) = 93/140.
    weights = np.array([[0, 2, 0], [1, 0, 3], [0, 4, 0]], dtype=float)
    if as_sparse:
        weights = sparse.csr_matrix(weights)
    assert _geary_c(np.array([0.0, 1.0, 3.0]), weights) == pytest.approx(93 / 140)


def test_geary_public_route_preserves_sparse_graph(monkeypatch):
    weights = sparse.csr_matrix([[0.0, 1.0, 0.0], [1.0, 0.0, 1.0], [0.0, 1.0, 0.0]])
    adata = AnnData(np.zeros((3, 1)))
    adata.obsp["spatial_connectivities"] = weights.copy()
    original_data = adata.obsp["spatial_connectivities"].data.copy()

    def reject_dense(*args, **kwargs):
        raise AssertionError("Geary's C must retain sparse graph storage")

    monkeypatch.setattr(sparse.csr_matrix, "toarray", reject_dense)
    result = compute_spatial_autocorr(
        adata, np.array([0.0, 1.0, 2.0]), config=SpatialAutocorrConfig(mode="geary")
    )
    assert result["geary_c"] == pytest.approx(0.5)
    assert result["inference_level"] == "exploratory_spatial"
    np.testing.assert_array_equal(adata.obsp["spatial_connectivities"].data, original_data)


@pytest.mark.parametrize("no_edges", [False, True])
def test_geary_undefined_statistic_remains_missing(no_edges):
    weights = sparse.csr_matrix((3, 3)) if no_edges else sparse.csr_matrix(np.ones((3, 3)))
    values = np.arange(3, dtype=float) if no_edges else np.ones(3)
    assert np.isnan(_geary_c(values, weights))
