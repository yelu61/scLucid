"""Identity, graph-distance and permutation contracts for the native MST prototype."""

from copy import deepcopy

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData
from scipy import sparse
from statsmodels.stats.multitest import multipletests

from scLucid.tools.pyMonocle3 import (
    CellDataSet,
    create_cds_from_scanpy,
    export_to_scanpy,
    graph_test,
    learn_graph,
    new_cell_data_set,
    order_cells,
)


def _cds(coords=None, expression=None):
    coords = np.asarray(coords if coords is not None else [[0, 0], [1, 0], [4, 0], [10, 0]], float)
    if expression is None:
        expression = np.array([np.arange(len(coords)), np.ones(len(coords))])
    result = new_cell_data_set(
        expression,
        cell_metadata=pd.DataFrame(index=[f"c{i}" for i in range(len(coords))]),
        gene_metadata=pd.DataFrame(index=[f"g{i}" for i in range(expression.shape[0])]),
    )
    result.reducedDims["UMAP"] = coords
    return result


def test_dataframe_expression_reorders_metadata_by_actual_ids_without_mutating_input():
    expression = pd.DataFrame([[10, 20], [30, 40]], index=["G1", "G2"], columns=["a", "b"])
    cells = pd.DataFrame({"unit": ["B", "A"]}, index=["b", "a"])
    genes = pd.DataFrame({"description": ["second", "first"]}, index=["G2", "G1"])
    cds = new_cell_data_set(expression, cells, genes)
    assert cds.cell_metadata.unit.to_dict() == {"a": "A", "b": "B"}
    assert cds.gene_metadata.description.to_dict() == {"G1": "first", "G2": "second"}
    assert cells.index.tolist() == ["b", "a"] and genes.index.tolist() == ["G2", "G1"]
    cds.expression_data[0, 0] = 99
    assert expression.iloc[0, 0] == 10


@pytest.mark.parametrize("kind", ["mismatch", "duplicate", "missing", "collision"])
def test_invalid_expression_metadata_identity_never_silently_relabels(kind):
    expression = pd.DataFrame([[10, 20]], index=["G"], columns=["a", "b"])
    index = {
        "mismatch": ["a", "other"],
        "duplicate": ["a", "a"],
        "missing": ["a", None],
        "collision": [1, "1"],
    }[kind]
    with pytest.raises(ValueError):
        new_cell_data_set(expression, cell_metadata=pd.DataFrame(index=index))


@pytest.mark.parametrize("sparse_input", [False, True])
def test_numpy_and_sparse_preserve_explicit_metadata_and_own_the_data(sparse_input):
    expression = np.arange(6).reshape(2, 3)
    if sparse_input:
        expression = sparse.csr_matrix(expression)
    cells = pd.DataFrame({"unit": ["A", "B", "C"]}, index=["z", "x", "y"])
    cds = new_cell_data_set(expression, cells, pd.DataFrame(index=["a", "b"]))
    assert cds.cell_metadata.index.tolist() == ["z", "x", "y"]
    assert sparse.issparse(cds.expression_data) == sparse_input
    cds.expression_data[0, 1] = 99
    cds.cell_metadata.loc["z", "unit"] = "changed"
    assert expression[0, 1] == 1 and cells.loc["z", "unit"] == "A"


def test_scanpy_sparse_conversions_never_densify_or_alias(monkeypatch):
    data = AnnData(sparse.csr_matrix(np.arange(8).reshape(4, 2)))

    def forbidden(*args, **kwargs):
        pytest.fail("sparse conversion densified the expression matrix")

    monkeypatch.setattr(sparse.csr_matrix, "toarray", forbidden)
    monkeypatch.setattr(sparse.csc_matrix, "toarray", forbidden)
    cds = create_cds_from_scanpy(data)
    exported = export_to_scanpy(cds)
    exported.X[0, 1] = 999
    exported.obs["new"] = "value"
    assert data.X[0, 1] == 1 and cds.expression_data[1, 0] == 1
    assert "new" not in cds.cell_metadata and "new" not in data.obs


def test_direct_constructor_metadata_and_nested_copy_are_owned():
    cell_meta = pd.DataFrame(index=range(3))
    cds = CellDataSet(np.ones((2, 3)), cell_meta, pd.DataFrame(index=["a", "b"]))
    assert cell_meta.index.tolist() == [0, 1, 2]
    assert cds.cell_metadata.index.tolist() == [0, 1, 2]
    cds.principal_graph = {"nested": {"matrix": sparse.eye(3, format="csr"), "roots": [0]}}
    cds.preprocessing_params = {"nested": {"values": np.array([1, 2])}}
    copied = cds.copy()
    copied.principal_graph["nested"]["matrix"][0, 0] = 9
    copied.principal_graph["nested"]["roots"].append(1)
    copied.preprocessing_params["nested"]["values"][0] = 9
    assert cds.principal_graph["nested"]["matrix"][0, 0] == 1
    assert cds.principal_graph["nested"]["roots"] == [0]
    assert cds.preprocessing_params["nested"]["values"][0] == 1


@pytest.mark.parametrize("factory", ["direct", "numpy", "dataframe", "scanpy"])
@pytest.mark.parametrize("changed", ["source", "cds", "copy", "export"])
def test_nested_metadata_and_attrs_are_isolated_across_all_boundaries(factory, changed):
    cells = pd.DataFrame(
        {"provenance": [{"reviewers": ["original"]}, {"reviewers": ["second"]}]},
        index=["c0", "c1"],
    )
    genes = pd.DataFrame({"aliases": [["original"]]}, index=["g0"])
    cells.attrs["audit"] = {"versions": [1]}
    genes.attrs["audit"] = {"versions": [1]}
    expression = np.array([[1.0, 2.0]])
    if factory == "direct":
        cds = CellDataSet(expression, cells, genes)
    elif factory == "numpy":
        cds = new_cell_data_set(expression, cells, genes)
    elif factory == "dataframe":
        cds = new_cell_data_set(
            pd.DataFrame(expression, index=genes.index, columns=cells.index), cells, genes
        )
    else:
        source = AnnData(X=expression.T, obs=cells, var=genes)
        cells, genes = source.obs, source.var
        cds = create_cds_from_scanpy(source)
    copied = cds.copy()
    exported = export_to_scanpy(cds)
    owners = {
        "source": (cells, genes),
        "cds": (cds.cell_metadata, cds.gene_metadata),
        "copy": (copied.cell_metadata, copied.gene_metadata),
        "export": (exported.obs, exported.var),
    }
    changed_cells, changed_genes = owners[changed]
    changed_cells.at["c0", "provenance"]["reviewers"].append(changed)
    changed_genes.at["g0", "aliases"].append(changed)
    changed_cells.attrs["audit"]["versions"].append(2)
    changed_genes.attrs["audit"]["versions"].append(2)
    for name, (cell_metadata, gene_metadata) in owners.items():
        expected = ["original", changed] if name == changed else ["original"]
        assert cell_metadata.at["c0", "provenance"]["reviewers"] == expected
        assert gene_metadata.at["g0", "aliases"] == expected
        expected_versions = [1, 2] if name == changed else [1]
        assert cell_metadata.attrs["audit"]["versions"] == expected_versions
        assert gene_metadata.attrs["audit"]["versions"] == expected_versions


def test_scanpy_export_aligns_labels_before_ann_data_stringifies_numeric_ids():
    cds = new_cell_data_set(
        np.arange(6).reshape(2, 3),
        pd.DataFrame(index=[30, 10, 20]),
        pd.DataFrame(index=["a", "b"]),
    )
    cds.clusters = pd.Series(["A", "B", "C"], index=[10, 20, 30])
    cds.partitions = pd.Series(["P1", "P2", "P3"], index=[10, 20, 30])
    cds.reducedDims["UMAP"] = pd.DataFrame([[1, 0], [2, 0], [3, 0]], index=[10, 20, 30])
    exported = export_to_scanpy(cds)
    assert exported.obs_names.tolist() == ["30", "10", "20"]
    assert exported.obs.monocle_clusters.tolist() == ["C", "A", "B"]
    assert exported.obs.monocle_partitions.tolist() == ["P3", "P1", "P2"]
    np.testing.assert_array_equal(exported.obsm["X_UMAP"][:, 0], [3, 1, 2])
    assert cds.cell_metadata.index.tolist() == [30, 10, 20]


def test_scanpy_export_rejects_inexact_cluster_ids():
    cds = _cds()
    cds.clusters = pd.Series(["A"] * 4, index=["c0", "c1", "c2", "unknown"])
    with pytest.raises(ValueError, match="IDs"):
        export_to_scanpy(cds)


def test_k_counts_nonself_neighbors_and_keeps_zero_length_edges():
    cds = _cds()
    learn_graph(cds, k=1)
    assert len(cds.principal_graph["edge_list"]) == 3
    np.testing.assert_array_equal(cds.principal_graph["adj_matrix"].diagonal(), 0)
    tied = _cds([[0, 0], [0, 0], [1, 0]])
    learn_graph(tied, k=2)
    assert len(tied.principal_graph["edge_list"]) == 2
    assert tied.principal_graph["connectivities"].nnz == 4
    order_cells(tied, root_cells="c0")
    np.testing.assert_array_equal(tied.cell_metadata.pseudotime, [0, 0, 1])
    assert any(length == 0 for _, _, length in tied.principal_graph["edge_list"])


def test_partition_series_aligns_by_id_keeps_singletons_and_unrooted_components():
    cds = _cds([[0, 0], [1, 0], [10, 0], [11, 0], [50, 0]])
    cds.partitions = pd.Series(["solo", "B", "A", "B", "A"], index=["c4", "c3", "c0", "c2", "c1"])
    original = cds.partitions.copy()
    learn_graph(cds, k=10)
    assert len(cds.principal_graph["partition_graphs"]) == 3
    assert cds.principal_graph["partition_graphs"]["solo"]["n_nodes"] == 1
    order_cells(cds, root_cells="c0")
    np.testing.assert_allclose(cds.cell_metadata.pseudotime.iloc[:2], [0, 1])
    assert cds.cell_metadata.pseudotime.iloc[2:].isna().all()
    assert cds.cell_metadata.pseudotime_status.iloc[2:].eq("unreachable").all()
    assert cds.principal_graph["root_audit"]["root_cell_ids"] == ["c0"]
    assert cds.principal_graph["root_audit"]["n_unreachable"] == 3
    pd.testing.assert_series_equal(cds.partitions, original)


def test_knn_disconnection_is_preserved_and_multiple_roots_cover_separate_components():
    cds = learn_graph(_cds([[0, 0], [1, 0], [10, 0], [11, 0]]), k=1)
    assert cds.principal_graph["audit"]["n_components"] == 2
    order_cells(cds, root_cells=["c0"])
    assert cds.cell_metadata.pseudotime.iloc[2:].isna().all()
    order_cells(cds, root_cells=["c0", "c2"])
    np.testing.assert_array_equal(cds.cell_metadata.pseudotime, [0, 1, 0, 1])


def test_singleton_graph_keeps_cell_and_non_estimable_gene_rows():
    cds = learn_graph(_cds([[0, 0]]), k=10)
    assert cds.principal_graph["audit"]["n_cells"] == 1
    assert cds.principal_graph["audit"]["n_edges"] == 0
    order_cells(cds, root_cells=[0])
    assert cds.cell_metadata.pseudotime.tolist() == [0]
    results = graph_test(cds, n_tests=9)
    assert len(results) == 2
    assert results.status.eq("non_estimable").all()
    assert results.pval.isna().all() and results.qval.isna().all()
    assert results.n_permutations_performed.eq(0).all()


def test_mst_orientation_does_not_drop_lower_triangle_edges(monkeypatch):
    def lower(matrix):
        return sparse.csr_matrix(([1.0, 3.0, 6.0], ([1, 2, 3], [0, 1, 2])), shape=matrix.shape)

    monkeypatch.setattr("scLucid.tools.pyMonocle3.trajectory.minimum_spanning_tree", lower)
    cds = learn_graph(_cds(), k=1)
    assert len(cds.principal_graph["edge_list"]) == 3
    order_cells(cds, root_cells="c0")
    np.testing.assert_allclose(cds.cell_metadata.pseudotime, [0, 1, 4, 10])


@pytest.mark.parametrize(
    "kwargs",
    [
        {"prune_graph": True},
        {"close_loop": True},
        {"use_labels": True},
        {"minimal_branch_len": 2},
        {"euclidean_distance_ratio": 2},
        {"geodesic_distance_ratio": 2},
        {"prune_tol": 0.1},
    ],
)
def test_unimplemented_graph_options_fail_before_mutation(kwargs):
    cds = _cds()
    with pytest.raises(NotImplementedError):
        learn_graph(cds, **kwargs)
    assert cds.principal_graph is None


@pytest.mark.parametrize(
    "bad", ["missing_index", "missing_label", "duplicate_index", "coords", "k", "missing_partition"]
)
def test_graph_validation_is_atomic(bad):
    cds = _cds()
    kwargs = {}
    if bad == "missing_index":
        cds.partitions = pd.Series(["A"] * 4, index=["c0", "c1", "c2", "other"])
    elif bad == "missing_label":
        cds.partitions = pd.Series(["A", None, "B", "B"], index=cds.cell_metadata.index)
    elif bad == "duplicate_index":
        cds.partitions = pd.Series(["A"] * 4, index=["c0"] * 4)
    elif bad == "coords":
        cds.reducedDims["UMAP"][0, 0] = np.nan
    elif bad == "k":
        kwargs["k"] = True
    else:
        kwargs["partition_cells_by"] = "absent"
    with pytest.raises(ValueError):
        learn_graph(cds, **kwargs)
    assert cds.principal_graph is None


@pytest.mark.parametrize("root", [None, [], [0, 0], -1, 4, True, [1.5], ["unknown"]])
def test_roots_must_be_explicit_valid_unique_cells(root):
    cds = learn_graph(_cds(), k=1)
    with pytest.raises(ValueError):
        order_cells(cds, root_cells=root)
    assert "pseudotime" not in cds.cell_metadata


@pytest.mark.parametrize(
    "kwargs",
    [
        {"root_pr_nodes": [0]},
        {"root_state": 0},
        {"cell_selection": "cluster"},
        {"reduction_method": "PCA"},
    ],
)
def test_unsupported_roots_and_graph_reduction_changes_are_rejected(kwargs):
    cds = learn_graph(_cds(), k=1)
    with pytest.raises((ValueError, NotImplementedError)):
        order_cells(cds, root_cells="c0", **kwargs)
    assert "pseudotime" not in cds.cell_metadata


def test_root_cluster_series_is_aligned_and_resolution_is_audited():
    cds = learn_graph(_cds(), k=1)
    cds.clusters = pd.Series(["root", "other", "root", "other"], index=["c3", "c1", "c2", "c0"])
    order_cells(cds, root_cells="root")
    assert cds.cell_metadata.loc[["c2", "c3"], "pseudotime"].eq(0).all()
    assert cds.principal_graph["root_audit"]["root_source"] == "cluster"


def test_reordered_cells_cannot_consume_the_old_graph():
    cds = learn_graph(_cds(), k=1)
    cds.cell_metadata = cds.cell_metadata.iloc[::-1]
    with pytest.raises(ValueError, match="identit|cell"):
        order_cells(cds, root_cells="c0")


@pytest.mark.parametrize("alternative", ["two-sided", "greater", "less"])
def test_gene_family_real_permutations_and_bh_match_independent_oracle(alternative):
    expression = np.array([[0, 0, 1, 3], [0, 2, 0, 2], [1, 1, 1, 1], [0, np.nan, 1, 2]])
    cds = learn_graph(_cds(expression=expression), k=1)
    original = cds.copy()
    result = graph_test(cds, n_tests=17, random_state=5, alternative=alternative)
    assert result.gene.tolist() == ["g0", "g1", "g2", "g3"]
    W = np.array([[0, 1, 0, 0], [1, 0, 1, 0], [0, 1, 0, 1], [0, 0, 1, 0]], float)

    def moran(x):
        z = x - x.mean()
        return len(x) / W.sum() * (z @ W @ z) / (z @ z)

    expected = []
    for x in expression[:2]:
        statistic = moran(x)
        rng = np.random.default_rng(5)
        draws = [moran(rng.permutation(x)) for _ in range(17)]
        if alternative == "two-sided":
            b = sum(abs(draw + 1 / 3) >= abs(statistic + 1 / 3) - 1e-12 for draw in draws)
        elif alternative == "greater":
            b = sum(draw >= statistic - 1e-12 for draw in draws)
        else:
            b = sum(draw <= statistic + 1e-12 for draw in draws)
        expected.append((b + 1) / 18)
    np.testing.assert_allclose(result.pval.iloc[:2], expected)
    np.testing.assert_allclose(result.qval.iloc[:2], multipletests(expected, method="fdr_bh")[1])
    assert result.n_permutations_performed.tolist() == [17, 17, 0, 0]
    assert result.loc[2:, "morans_i"].isna().all() and result.loc[2:, "pval"].isna().all()
    assert result.attrs["n_declared_genes"] == 4 and result.attrs["n_tested_genes"] == 2
    np.testing.assert_array_equal(cds.expression_data, original.expression_data)
    pd.testing.assert_frame_equal(cds.cell_metadata, original.cell_metadata)
    np.testing.assert_array_equal(
        cds.principal_graph["adj_matrix"].data, original.principal_graph["adj_matrix"].data
    )


@pytest.mark.parametrize(
    "bad", ["negative", "nonfinite", "self_loop", "asymmetric", "connectivity"]
)
def test_graph_consumers_reject_invalid_edges_before_mutation(bad):
    cds = learn_graph(_cds(), k=1)
    distances = cds.principal_graph["adj_matrix"]
    if bad == "negative":
        distances[0, 1] = -1
    elif bad == "nonfinite":
        distances[0, 1] = np.inf
    elif bad == "self_loop":
        distances[0, 0] = 1
    elif bad == "asymmetric":
        distances[0, 1] = 10
    else:
        cds.principal_graph["connectivities"][0, 1] = 2
    with pytest.raises(ValueError):
        order_cells(cds, root_cells=[0])
    with pytest.raises(ValueError):
        graph_test(cds, n_tests=1)
    assert "pseudotime" not in cds.cell_metadata


def test_principal_graph_gene_test_does_not_silently_fall_back_to_knn():
    cds = _cds()
    with pytest.raises(ValueError, match="No principal graph"):
        graph_test(cds, n_tests=1)


def test_sparse_gene_testing_densifies_only_one_gene_at_a_time(monkeypatch):
    cds = learn_graph(_cds(expression=sparse.csr_matrix([[0, 0, 1, 3], [1, 1, 1, 1]])), k=1)
    original = sparse.csr_matrix.toarray

    def checked(matrix, *args, **kwargs):
        assert matrix.shape[0] == 1, "whole expression matrix was densified"
        return original(matrix, *args, **kwargs)

    monkeypatch.setattr(sparse.csr_matrix, "toarray", checked)
    result = graph_test(cds, n_tests=3)
    assert len(result) == 2 and result.n_permutations_performed.sum() == 3


def test_knn_gene_test_has_no_self_loops_and_uses_declared_reduction():
    cds = _cds()
    result = graph_test(cds, neighbor_graph="knn", reduction_method="UMAP", k=1, n_tests=0)
    assert result.attrs["n_edges"] == 3
    assert result.loc[result.gene == "g0", "morans_i"].iloc[0] == pytest.approx(1 / 3)
    assert result.pval.isna().all()
    assert cds.principal_graph is None


@pytest.mark.parametrize(
    "kwargs",
    [
        {"cores": 2},
        {"n_tests": True},
        {"n_tests": -1},
        {"random_state": True},
        {"alternative": "unknown"},
        {"neighbor_graph": "wrong"},
        {"neighbor_graph": "knn"},
    ],
)
def test_invalid_test_options_fail_explicitly(kwargs):
    cds = learn_graph(_cds(), k=1)
    with pytest.raises((ValueError, NotImplementedError)):
        graph_test(cds, **kwargs)


def test_learning_and_permutations_do_not_touch_global_rng():
    before = deepcopy(np.random.get_state())
    cds = learn_graph(_cds(), k=1, random_seed=7)
    graph_test(cds, n_tests=5, random_state=17)
    after = np.random.get_state()
    assert before[0] == after[0] and before[2:] == after[2:]
    np.testing.assert_array_equal(before[1], after[1])
