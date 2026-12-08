"""Neighbor counts and section isolation for spatial graphs."""

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData

from scLucid.tools.spatial import SpatialNeighborsConfig, build_spatial_neighbors


def _adata(coords):
    coords = np.asarray(coords)
    adata = AnnData(np.zeros((len(coords), 1)))
    adata.obsm["spatial"] = coords
    return adata


def test_knn_k_counts_nonself_neighbors_before_union_symmetrization():
    adata = _adata([[0, 0], [1, 0], [4, 0], [10, 0]])
    build_spatial_neighbors(adata, SpatialNeighborsConfig(n_neigh=2))
    # Directed neighbors are 0->{1,2}, 1->{0,2}, 2->{0,1}, 3->{1,2}.
    expected = np.array([[0, 1, 1, 0], [1, 0, 1, 1], [1, 1, 0, 1], [0, 1, 1, 0]])
    np.testing.assert_array_equal(adata.obsp["spatial_connectivities"].toarray(), expected)
    np.testing.assert_array_equal(adata.obsp["spatial_distances"].diagonal(), 0)
    np.testing.assert_array_equal(adata.obsm["spatial"], [[0, 0], [1, 0], [4, 0], [10, 0]])


def test_duplicate_coordinates_keep_zero_distance_nonself_neighbors():
    adata = _adata(np.zeros((4, 2)))
    build_spatial_neighbors(adata, SpatialNeighborsConfig(n_neigh=3))
    np.testing.assert_array_equal(
        adata.obsp["spatial_connectivities"].toarray(), np.ones((4, 4)) - np.eye(4)
    )
    assert adata.obsp["spatial_distances"].sum() == 0


@pytest.mark.parametrize("method", ["knn", "radius"])
def test_overlapping_sections_never_connect(method):
    adata = _adata([[0, 0], [0, 0], [1, 0], [1, 0], [2, 0], [2, 0]])
    adata.obs["section"] = pd.Categorical(["a", "b", "a", "b", "a", "b"])
    config = SpatialNeighborsConfig(method=method, n_neigh=1, radius=1.1)
    build_spatial_neighbors(adata, config, section_key="section")
    graph = adata.obsp["spatial_connectivities"].toarray()
    sections = adata.obs["section"].to_numpy()
    assert graph[sections[:, None] != sections[None, :]].sum() == 0
    assert graph.sum() == 8
    np.testing.assert_array_equal(graph.diagonal(), 0)
    np.testing.assert_array_equal(graph, graph.T)
    assert adata.uns[config.key_added]["params"]["section_key"] == "section"


@pytest.mark.parametrize(
    "coords",
    [
        np.empty((0, 2)),
        [[0, 0]],
        [[0], [1]],
        [[0, np.nan], [1, 0]],
        [[0, np.inf], [1, 0]],
        [["bad", "x"], ["y", "z"]],
    ],
)
def test_invalid_coordinates_rejected_before_graph_write(coords):
    adata = _adata(coords)
    with pytest.raises(ValueError, match="coordinates|observations"):
        build_spatial_neighbors(adata, SpatialNeighborsConfig(n_neigh=1))
    assert "spatial_connectivities" not in adata.obsp


def test_missing_coordinate_key_rejected():
    adata = AnnData(np.zeros((3, 1)))
    with pytest.raises(KeyError, match="spatial"):
        build_spatial_neighbors(adata, SpatialNeighborsConfig(n_neigh=1))


@pytest.mark.parametrize("section", [["a", None, "a", "b"], ["a", " ", "a", "b"]])
def test_incomplete_section_metadata_rejected(section):
    adata = _adata([[0, 0], [1, 0], [2, 0], [3, 0]])
    adata.obs["section"] = section
    with pytest.raises(ValueError, match="section"):
        build_spatial_neighbors(adata, SpatialNeighborsConfig(n_neigh=1), section_key="section")
    assert "spatial_connectivities" not in adata.obsp


def test_missing_section_key_rejected():
    adata = _adata([[0, 0], [1, 0]])
    with pytest.raises(KeyError, match="section"):
        build_spatial_neighbors(adata, SpatialNeighborsConfig(n_neigh=1), section_key="section")


@pytest.mark.parametrize("method", ["knn", "radius"])
def test_singleton_section_rejected_without_partial_graph(method):
    adata = _adata([[0, 0], [1, 0], [2, 0], [3, 0]])
    adata.obs["section"] = ["a", "a", "a", "b"]
    with pytest.raises(ValueError, match="section.*b"):
        build_spatial_neighbors(
            adata, SpatialNeighborsConfig(method=method, n_neigh=1, radius=1), section_key="section"
        )
    assert "spatial_connectivities" not in adata.obsp


@pytest.mark.parametrize("section_key", [None, "section"])
def test_k_not_silently_reduced_for_small_input(section_key):
    adata = _adata([[0, 0], [1, 0], [2, 0], [3, 0]])
    adata.obs["section"] = ["a", "a", "b", "b"]
    with pytest.raises(ValueError, match="n_neigh"):
        build_spatial_neighbors(adata, SpatialNeighborsConfig(n_neigh=4), section_key=section_key)


@pytest.mark.parametrize("radius", [0, np.nan, np.inf])
def test_radius_must_be_finite_positive(radius):
    adata = _adata([[0, 0], [1, 0]])
    # model_copy intentionally exercises runtime validation after a config update.
    config = SpatialNeighborsConfig(method="radius", radius=1).model_copy(update={"radius": radius})
    with pytest.raises(ValueError, match="radius"):
        build_spatial_neighbors(adata, config)


@pytest.mark.parametrize("k", [0, -1, 1.5, True])
def test_invalid_k_rejected_at_runtime(k):
    adata = _adata([[0, 0], [1, 0], [2, 0]])
    config = SpatialNeighborsConfig().model_copy(update={"n_neigh": k})
    with pytest.raises(ValueError, match="n_neigh"):
        build_spatial_neighbors(adata, config)
