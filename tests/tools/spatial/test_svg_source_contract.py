"""SVG detection honors its selected coordinates and implemented method."""

from copy import deepcopy

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData

from scLucid.tools.spatial import (
    SpatialNeighborsConfig,
    SVGConfig,
    build_spatial_neighbors,
    find_spatially_variable_genes,
)


def _data():
    data = AnnData(
        np.column_stack([np.arange(12.0), np.tile([0.0, 1.0, 2.0], 4)]),
        var=pd.DataFrame(index=["gradient", "repeated"]),
    )
    data.obsm["alternate"] = np.column_stack(
        [np.array([0, 5, 2, 9, 6, 1, 8, 3, 10, 7, 4, 11]), np.zeros(12)]
    )
    data.uns["source"] = {"keep": "unchanged"}
    return data


@pytest.mark.parametrize("method", ["pearsonr", "prost"])
def test_unimplemented_svg_method_is_rejected_before_any_writes(method):
    data = _data()
    data.obsm["spatial"] = data.obsm["alternate"].copy()
    before_obs, before_var, before_uns = data.obs.copy(), data.var.copy(), deepcopy(data.uns)
    original_x = data.X
    with pytest.raises(NotImplementedError, match=method):
        find_spatially_variable_genes(data, SVGConfig(method=method, spatial_key="alternate"))
    assert not data.obsp
    assert data.uns == before_uns
    pd.testing.assert_frame_equal(data.obs, before_obs)
    pd.testing.assert_frame_equal(data.var, before_var)
    assert data.X is original_x


@pytest.mark.parametrize("has_default_coordinates", [False, True])
def test_svg_builds_graph_from_explicit_spatial_key(has_default_coordinates):
    data = _data()
    if has_default_coordinates:
        data.obsm["spatial"] = np.column_stack([np.arange(12), np.zeros(12)])
    original_x = data.X.copy()
    expected = AnnData(obs=data.obs.copy())
    expected.obsm["alternate"] = data.obsm["alternate"].copy()
    build_spatial_neighbors(expected, SpatialNeighborsConfig(spatial_key="alternate"))

    result = find_spatially_variable_genes(
        data, SVGConfig(spatial_key="alternate", n_permutations=19)
    )

    assert set(result.method) == {"moran_i"}
    assert result.pval.between(1 / 20, 1).all()
    assert "spatially_variable" in data.var
    assert data.uns["spatial_neighbors"]["params"]["spatial_key"] == "alternate"
    assert (data.obsp["spatial_connectivities"] != expected.obsp["spatial_connectivities"]).nnz == 0
    assert data.uns["source"] == {"keep": "unchanged"}
    np.testing.assert_array_equal(data.X, original_x)
