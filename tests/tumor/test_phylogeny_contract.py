"""Distance-tree oracles and explicit source selection, without lineage claims."""

from copy import deepcopy

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData
from scipy import sparse

from scLucid.tumor.evolution.phylogeny import PhylogenyBuilder, build_phylogenetic_tree


def leaf_distances(tree):
    """Recover patristic distances by paths, independently of tree construction."""
    paths = {}

    def visit(node, path):
        path = {**path, node["id"]: 0.0}
        if not node["children"]:
            paths[node["label"]] = path
            return
        for child, key in zip(node["children"], ["branch_length_i", "branch_length_j"]):
            visit(child, {ancestor: distance + node[key] for ancestor, distance in path.items()})

    visit(tree, {})
    labels = list(paths)
    return pd.DataFrame(
        [
            [
                min(paths[a][node] + paths[b][node] for node in paths[a].keys() & paths[b].keys())
                for b in labels
            ]
            for a in labels
        ],
        index=labels,
        columns=labels,
    )


@pytest.mark.parametrize("n", [4, 5])
def test_neighbor_joining_recovers_independent_additive_tree(n):
    # Underlying weighted edges: A--2--U--3--V--2--W--2--D,
    # B--3--U, C--4--V, E--1--W. The tree's display root is arbitrary.
    distances = np.array(
        [[0, 5, 9, 9, 8], [5, 0, 10, 10, 9], [9, 10, 0, 8, 7], [9, 10, 8, 0, 3], [8, 9, 7, 3, 0]],
        dtype=float,
    )[:n, :n]
    labels = list("ABCDE")[:n]
    expected = pd.DataFrame(distances, index=labels, columns=labels)
    tree = PhylogenyBuilder()._neighbor_joining(expected)
    actual = leaf_distances(tree).loc[labels, labels]
    np.testing.assert_allclose(actual, expected, atol=1e-12)


def test_upgma_recovers_independent_ultrametric_tree():
    expected = pd.DataFrame(
        [[0, 8, 8, 8, 8], [8, 0, 2, 8, 8], [8, 2, 0, 8, 8], [8, 8, 8, 0, 4], [8, 8, 8, 4, 0]],
        index=list("ABCDE"),
        columns=list("ABCDE"),
        dtype=float,
    )
    tree = PhylogenyBuilder(method="upgma")._upgma(expected)
    np.testing.assert_allclose(leaf_distances(tree).loc[expected.index, expected.columns], expected)


def data():
    return AnnData(
        sparse.csr_matrix([[1.0, 2], [2, 3], [8, 9], [9, 10]]),
        obs=pd.DataFrame({"clone_id": ["A", "A", "B", "B"]}, index=list("abcd")),
    )


def test_requested_variants_never_fall_back_and_prior_state_is_preserved():
    obj = data()
    builder = PhylogenyBuilder()
    before = deepcopy(builder.build_phylogenetic_tree(obj))
    with pytest.raises(ValueError, match="variant"):
        builder.build_phylogenetic_tree(obj, use_variants=True, variant_key="absent")
    assert builder.tree_ == before


def test_public_variant_tree_records_source_and_preserves_input():
    obj = data()
    obj.obsm["measured_variants"] = np.array([[0.0, 0], [0, 0], [1, 0], [1, 0]])
    original = obj.copy()
    tree = build_phylogenetic_tree(obj, use_variants=True, variant_key="measured_variants")
    assert leaf_distances(tree).loc["A", "B"] == pytest.approx(1)
    assert tree["audit"]["data_source"] == "obsm:measured_variants"
    assert tree["audit"]["inference_level"] == "descriptive_distance_tree"
    assert tree["audit"]["scientific_validation"] == "NOT_EVALUATED"
    assert tree["audit"]["lineage_verified"] is False
    pd.testing.assert_frame_equal(obj.obs, original.obs)
    np.testing.assert_array_equal(obj.X.toarray(), original.X.toarray())
    assert not obj.uns


@pytest.mark.parametrize(
    "kwargs",
    [
        {"use_variants": True},
        {"variant_key": "unused"},
        {"use_variants": "yes"},
        {"method": "ml"},
        {"distance_metric": "invented_metric"},
    ],
)
def test_invalid_methods_and_sources_are_explicit(kwargs):
    with pytest.raises((ValueError, KeyError)):
        build_phylogenetic_tree(data(), **kwargs)


@pytest.mark.parametrize("values", [np.nan, np.inf, 1 + 2j])
def test_nonfinite_or_complex_source_is_rejected(values):
    obj = data()
    obj.obsm["v"] = np.full((4, 2), values)
    with pytest.raises(ValueError, match="finite|real"):
        build_phylogenetic_tree(obj, use_variants=True, variant_key="v")
