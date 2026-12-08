"""Native kNN/MST geometry and graph association, not R Monocle3 or lineage inference."""

from __future__ import annotations

import logging
from numbers import Integral

import numpy as np
import pandas as pd
from anndata import AnnData
from scipy import sparse as sp
from scipy.sparse.csgraph import connected_components, dijkstra, minimum_spanning_tree
from sklearn.neighbors import NearestNeighbors
from statsmodels.stats.multitest import multipletests

from ..spatial.autocorr import compute_spatial_autocorr
from ..spatial.config import SpatialAutocorrConfig
from .core import CellDataSet, _align_metadata, _validate_ids

log = logging.getLogger(__name__)


def _integer(value, name, minimum=0):
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, Integral) or value < minimum:
        raise ValueError(f"{name} must be an integer >= {minimum}")
    return int(value)


def _validate_cds(cds):
    if not isinstance(cds, CellDataSet):
        raise ValueError("cds must be a CellDataSet")
    _validate_ids(cds.cell_metadata.index, "Cell")
    _validate_ids(cds.gene_metadata.index, "Gene")
    if len(cds.cell_metadata) != cds.n_cells or len(cds.gene_metadata) != cds.n_genes:
        raise ValueError("Expression dimensions and metadata identities differ")
    if not cds.cell_metadata.columns.is_unique or not cds.gene_metadata.columns.is_unique:
        raise ValueError("Metadata columns must be unique")


def _aligned_labels(cds, labels, name):
    if not isinstance(labels, pd.Series):
        raise ValueError(f"{name} must be an indexed Series")
    frame = _align_metadata(labels.to_frame(name), cds.cell_metadata.index, name)
    result = frame[name]
    _validate_ids(pd.Index(result.unique()), f"{name} labels")
    return result


def _embedding(cds, reduction_method):
    if not isinstance(reduction_method, str) or reduction_method not in cds.reducedDims:
        raise ValueError("Declare an existing reduction_method")
    coordinates = cds.reducedDims[reduction_method]
    if isinstance(coordinates, pd.DataFrame):
        coordinates = _align_metadata(coordinates, cds.cell_metadata.index, "Reduction").to_numpy()
    coordinates = np.asarray(coordinates)
    if (
        coordinates.ndim != 2
        or coordinates.shape[0] != cds.n_cells
        or coordinates.shape[1] < 1
        or coordinates.dtype.kind not in "iuf"
        or not np.isfinite(coordinates).all()
    ):
        raise ValueError("Reduction coordinates must be finite real values aligned with all cells")
    return coordinates


def _partition_labels(cds, key):
    if key is None:
        return np.full(cds.n_cells, "all", dtype=object), "explicit_single_partition"
    if not isinstance(key, str) or not key.strip():
        raise ValueError("partition_cells_by must be None or a nonempty column name")
    if key in cds.cell_metadata:
        labels = _aligned_labels(cds, cds.cell_metadata[key], "partition")
        return labels.to_numpy(), f"cell_metadata/{key}"
    if key != "partition":
        raise ValueError(f"Declared partition column {key!r} is missing")
    if cds.partitions is not None:
        labels = _aligned_labels(cds, cds.partitions, "partition")
        return labels.to_numpy(), "partitions"
    return np.full(cds.n_cells, "all", dtype=object), "single_partition_no_assignments"


def _knn_edges(coordinates, k):
    """Return unique undirected edges, including distinct cells at distance zero."""
    n = len(coordinates)
    effective_k = min(k, n - 1)
    if not effective_k:
        return [], 0
    neighbors = NearestNeighbors(n_neighbors=effective_k).fit(coordinates)
    # Query fitted data without X: sklearn removes the observation itself.
    distances, indices = neighbors.kneighbors()
    edges = {}
    for left, (right_indices, lengths) in enumerate(zip(indices, distances)):
        for right, length in zip(right_indices, lengths):
            pair = tuple(sorted((left, int(right))))
            if not np.isfinite(length):
                raise ValueError("Euclidean edge lengths are not finite")
            edges[pair] = float(length)
    return [(left, right, length) for (left, right), length in sorted(edges.items())], effective_k


def _matrices(edges, n):
    rows, columns, lengths = [], [], []
    for left, right, length in edges:
        rows.extend([left, right])
        columns.extend([right, left])
        lengths.extend([length, length])
    # Keep explicit stored zero lengths; they are genuine non-self edges.
    distances = sp.csr_matrix((lengths, (rows, columns)), shape=(n, n), dtype=float)
    connectivity = sp.csr_matrix((np.ones(len(rows)), (rows, columns)), shape=(n, n), dtype=float)
    return distances, connectivity


def _graph(cds, reduction_method=None):
    graph = cds.principal_graph
    if not isinstance(graph, dict) or "adj_matrix" not in graph:
        raise ValueError("No principal graph found; run learn_graph first")
    if "cell_ids" not in graph or not pd.Index(graph["cell_ids"]).equals(cds.cell_metadata.index):
        raise ValueError(
            "Graph cell identities must exactly match metadata in order; rebuild legacy graphs"
        )
    recorded = graph.get("reduction_method")
    if not isinstance(recorded, str) or not recorded:
        raise ValueError("Graph must record its reduction_method")
    if reduction_method is not None and reduction_method != recorded:
        raise ValueError("Requested reduction_method differs from the learned graph")
    raw = graph["adj_matrix"]
    if not sp.issparse(raw):
        raise ValueError("Graph distances must be sparse to preserve explicit zero-length edges")
    values = raw.data
    if (
        raw.shape != (cds.n_cells, cds.n_cells)
        or values.dtype.kind not in "iuf"
        or not np.isfinite(values).all()
        or (values < 0).any()
        or np.any(raw.diagonal() != 0)
    ):
        raise ValueError("Graph distances must be finite, nonnegative and have a zero diagonal")
    distances = raw.tocsr(copy=True)
    if (distances != distances.T).nnz:
        raise ValueError("Graph distances must be symmetric")
    entries = distances.tocoo()
    nonself = entries.row != entries.col
    structure = sp.csr_matrix(
        (np.ones(nonself.sum()), (entries.row[nonself], entries.col[nonself])),
        shape=distances.shape,
    )
    connectivity = graph.get("connectivities", structure)
    if (
        not sp.issparse(connectivity)
        or connectivity.shape != distances.shape
        or np.any(connectivity.diagonal() != 0)
        or np.any(connectivity.data != 1)
        or (connectivity != structure).nnz
        or (connectivity != connectivity.T).nnz
    ):
        raise ValueError("Graph binary connectivity must match all stored distance edges")
    return graph, distances, connectivity.tocsr(copy=True)


def learn_graph(
    cds: CellDataSet,
    reduction_method: str = "UMAP",
    partition_cells_by: str | None = "partition",
    k: int = 10,
    use_labels: bool = False,
    close_loop: bool = False,
    prune_graph: bool = False,
    minimal_branch_len: int = 10,
    euclidean_distance_ratio: float = 1.0,
    geodesic_distance_ratio: float = 1.0,
    prune_tol: float = 1e-6,
    random_seed: int = 42,
) -> CellDataSet:
    """Build an undirected minimum spanning forest over each partition's kNN graph.

    This is a deterministic cell-level MST prototype, not Monocle3 principal-graph
    fitting. k counts non-self neighbors and is explicitly capped at n_partition-1;
    requested/effective k and singleton/disconnected coverage are recorded.
    Distinct cells with coincident coordinates retain zero-length edges.

    Loop closure, label-guided fitting and pruning are unimplemented and rejected.
    Their historical tuning parameters only accept the inert defaults. random_seed
    is validated and retained for compatibility; this deterministic method draws
    no random numbers and does not alter the global RNG.
    """
    _validate_cds(cds)
    k = _integer(k, "k", 1)
    random_seed = _integer(random_seed, "random_seed")
    for name, value in (
        ("use_labels", use_labels),
        ("close_loop", close_loop),
        ("prune_graph", prune_graph),
    ):
        if not isinstance(value, (bool, np.bool_)):
            raise ValueError(f"{name} must be boolean")
        if value:
            raise NotImplementedError(f"{name} is not implemented by the native MST prototype")
    for name, value, default in (
        ("minimal_branch_len", minimal_branch_len, 10),
        ("euclidean_distance_ratio", euclidean_distance_ratio, 1.0),
        ("geodesic_distance_ratio", geodesic_distance_ratio, 1.0),
        ("prune_tol", prune_tol, 1e-6),
    ):
        if isinstance(value, (bool, np.bool_)) or value != default:
            raise NotImplementedError(f"{name} only accepts its inert legacy default")
    coordinates = _embedding(cds, reduction_method)
    labels, partition_source = _partition_labels(cds, partition_cells_by)
    all_edges, parts = [], {}
    for label in pd.unique(labels):
        positions = np.flatnonzero(labels == label)
        candidates, effective_k = _knn_edges(coordinates[positions], k)
        distances, connectivity = _matrices(candidates, len(positions))
        # SciPy treats zero as absent during MST selection. Use the smallest
        # positive float for selection only, then restore exact original lengths.
        selection_weights = distances.copy()
        selection_weights.data[selection_weights.data == 0] = np.nextafter(0.0, 1.0)
        mst = minimum_spanning_tree(selection_weights).tocoo()
        selected = {}
        for left, right in zip(mst.row, mst.col):
            edge = tuple(sorted((int(left), int(right))))
            selected[edge] = float(distances[left, right])
        local_edges = [(left, right, length) for (left, right), length in sorted(selected.items())]
        stored_mst = sp.csr_matrix(
            (
                [length for _, _, length in local_edges],
                ([left for left, _, _ in local_edges], [right for _, right, _ in local_edges]),
            ),
            shape=distances.shape,
        )
        global_edges = [
            (int(positions[left]), int(positions[right]), length)
            for left, right, length in local_edges
        ]
        components = connected_components(connectivity, directed=False, return_labels=False)
        parts[label] = {
            "mst": stored_mst,
            "edges": global_edges,
            "n_nodes": len(positions),
            "indices": positions,
            "requested_k": k,
            "effective_k": effective_k,
            "n_components": int(components),
            "status": "singleton" if len(positions) == 1 else "ok",
        }
        all_edges.extend(global_edges)
    distances, connectivity = _matrices(all_edges, cds.n_cells)
    graph = {
        "cell_ids": cds.cell_metadata.index.tolist(),
        "partitions": labels.copy(),
        "reduction_method": reduction_method,
        "partition_source": partition_source,
        "partition_graphs": parts,
        "edge_list": all_edges,
        "node_positions": {i: row.copy() for i, row in enumerate(coordinates)},
        "adj_matrix": distances,
        "connectivities": connectivity,
        "audit": {
            "method": "partition_knn_minimum_spanning_forest",
            "requested_k": k,
            "k_policy": "min(requested_k, partition_size - 1)",
            "n_cells": cds.n_cells,
            "n_edges": len(all_edges),
            "n_components": int(
                connected_components(connectivity, directed=False, return_labels=False)
            ),
            "n_isolates": int(np.count_nonzero(np.asarray(connectivity.sum(axis=1)).ravel() == 0)),
            "random_seed": random_seed,
            "randomness_used": False,
            "zero_distance_policy": "preserve_exact_distance_and_separate_connectivity",
            "scientific_validation": "NOT_EVALUATED",
            "claim_boundary": "Embedding geometry only; not R Monocle3, lineage or elapsed time.",
        },
    }
    cds.principal_graph = graph
    # Previous root distances cannot remain attached to a newly learned graph.
    cds.cell_metadata = cds.cell_metadata.drop(
        columns=["pseudotime", "pseudotime_status"], errors="ignore"
    ).copy()
    return cds


def _roots(cds, root_cells):
    if root_cells is None:
        raise ValueError("root_cells must explicitly declare the starting cells")
    if isinstance(root_cells, str):
        if root_cells in cds.cell_metadata.index:
            return [int(cds.cell_metadata.index.get_loc(root_cells))], "cell"
        for source, labels in (("cluster", cds.clusters), ("partition", cds.partitions)):
            if labels is not None:
                aligned = _aligned_labels(cds, labels, source)
                selected = np.flatnonzero(aligned.astype(str).to_numpy() == root_cells)
                if len(selected):
                    return selected.tolist(), source
        raise ValueError(f"root_cells={root_cells!r} matches no cell, cluster or partition")
    if isinstance(root_cells, Integral) and not isinstance(root_cells, (bool, np.bool_)):
        root_cells = [root_cells]
    if not isinstance(root_cells, (list, tuple, np.ndarray)) or len(root_cells) == 0:
        raise ValueError("root_cells must contain explicit unique cell names or integer indices")
    if all(isinstance(value, str) for value in root_cells):
        if any(value not in cds.cell_metadata.index for value in root_cells):
            raise ValueError("root_cells contains an unknown cell name")
        roots = [int(cds.cell_metadata.index.get_loc(value)) for value in root_cells]
    else:
        roots = [_integer(value, "root_cells index") for value in root_cells]
    if len(set(roots)) != len(roots) or any(root >= cds.n_cells for root in roots):
        raise ValueError("root_cells indices must be unique and in range")
    return roots, "cells"


def order_cells(
    cds: CellDataSet,
    reduction_method: str | None = None,
    root_cells=None,
    root_pr_nodes=None,
    cell_selection: str = "cell",
    root_state=None,
    verbose: bool = False,
) -> CellDataSet:
    """Store graph distance from explicitly chosen roots, with unreachable cells missing.

    reduction_method=None uses only the graph's recorded reduction. A string root
    resolves first as a cell ID, then an indexed cluster/partition label; the
    resolution and resulting root IDs are recorded. Lists name exact cells or
    integer positions. Principal-node/state rooting is not implemented.
    """
    _validate_cds(cds)
    if root_pr_nodes is not None or root_state is not None or cell_selection != "cell":
        raise NotImplementedError(
            "Only explicit root_cells are supported by the native MST prototype"
        )
    if not isinstance(verbose, (bool, np.bool_)):
        raise ValueError("verbose must be boolean")
    graph, distances, connectivity = _graph(cds, reduction_method)
    roots, source = _roots(cds, root_cells)
    pseudotime = np.min(dijkstra(distances, directed=False, indices=roots), axis=0)
    reachable = np.isfinite(pseudotime)
    pseudotime[~reachable] = np.nan
    metadata = cds.cell_metadata.copy(deep=True)
    metadata["pseudotime"] = pseudotime
    metadata["pseudotime_status"] = np.where(reachable, "reachable", "unreachable")
    updated = dict(graph)
    updated["root_audit"] = {
        "root_indices": roots,
        "root_cell_ids": [str(cds.cell_metadata.index[i]) for i in roots],
        "root_source": source,
        "reduction_method": graph["reduction_method"],
        "n_reachable": int(reachable.sum()),
        "n_unreachable": int((~reachable).sum()),
        "n_components": int(
            connected_components(connectivity, directed=False, return_labels=False)
        ),
        "distance_unit": "path length in the declared embedding",
        "scientific_validation": "NOT_EVALUATED",
    }
    cds.cell_metadata, cds.principal_graph = metadata, updated
    if verbose:
        log.info("Root distances measured for %d/%d cells", reachable.sum(), cds.n_cells)
    return cds


def graph_test(
    cds: CellDataSet,
    neighbor_graph: str = "principal_graph",
    k: int = 25,
    n_tests: int = 100,
    cores: int = 1,
    *,
    random_state: int = 42,
    alternative: str = "two-sided",
    reduction_method: str | None = None,
) -> pd.DataFrame:
    """Test every declared gene on a fixed binary graph with real Monte Carlo permutations.

    The null permutes each gene over all cells, including isolates/disconnected
    components. This unverified exchangeability assumption is not patient-level
    inference. NaN/Inf gene vectors and constant genes retain non-estimable rows.
    BH includes all finite P-values from this declared gene family. No gene is
    selected using its observed statistic. Sparse expression is read one gene at
    a time; neither the input expression nor graph is modified.

    n_tests is the actual requested permutation count; zero yields descriptive
    statistics without P-values. Only cores=1 is supported. The kNN branch
    requires an explicit reduction_method and caps k at n_cells-1.
    """
    _validate_cds(cds)
    k = _integer(k, "k", 1)
    n_tests = _integer(n_tests, "n_tests")
    random_state = _integer(random_state, "random_state")
    cores = _integer(cores, "cores", 1)
    if cores != 1:
        raise NotImplementedError("graph_test currently supports cores=1 only")
    if neighbor_graph not in ("principal_graph", "knn"):
        raise ValueError("neighbor_graph must be principal_graph or knn")
    config = SpatialAutocorrConfig(
        mode="moran", n_permutations=n_tests, random_state=random_state, alternative=alternative
    )
    effective_k = None
    if neighbor_graph == "principal_graph":
        graph, _, weights = _graph(cds, reduction_method)
        reduction_method = graph["reduction_method"]
    else:
        if reduction_method is None:
            raise ValueError("The knn branch requires an explicit reduction_method")
        edges, effective_k = _knn_edges(_embedding(cds, reduction_method), k)
        _, weights = _matrices(edges, cds.n_cells)
    graph_data = AnnData(obs=pd.DataFrame(index=cds.cell_metadata.index.astype(str)))
    graph_data.obsp["spatial_connectivities"] = weights
    expression = cds.expression_data
    if sp.issparse(expression):
        expression = expression.tocsr(copy=False)
    elif not isinstance(expression, np.ndarray):
        raise ValueError("expression_data must be a numeric array or sparse matrix")
    if expression.dtype.kind not in "iuf":
        raise ValueError("expression_data must have a real numeric dtype")
    rows = []
    for index, gene in enumerate(cds.gene_metadata.index):
        vector = (
            expression[index : index + 1].toarray().ravel()
            if sp.issparse(expression)
            else expression[index]
        )
        finite = np.isfinite(vector)
        if finite.all():
            evidence = compute_spatial_autocorr(graph_data, vector, config)
        else:
            evidence = {
                "moran_i": np.nan,
                "pval": np.nan,
                "n_permutations": n_tests,
                "n_permutations_performed": 0,
                "random_state": random_state,
                "alternative": alternative,
                "null_center": -1 / (cds.n_cells - 1) if cds.n_cells > 1 else np.nan,
                "n_observations": cds.n_cells,
                "status": "non_estimable",
                "reason": "nonfinite_values",
            }
        evidence.pop("mode", None)
        evidence["morans_i"] = evidence.pop("moran_i")
        rows.append(
            {
                "gene": str(gene),
                **evidence,
                "n_finite": int(finite.sum()),
                "inference_level": "exploratory_graph_autocorrelation",
                "valid_for_publication_inference": False,
            }
        )
    result = pd.DataFrame(rows)
    result["reason"] = result["reason"].astype("string")
    result["qval"] = np.nan
    tested = np.isfinite(result.pval)
    if tested.any():
        result.loc[tested, "qval"] = multipletests(result.loc[tested, "pval"], method="fdr_bh")[1]
    result.attrs = {
        "neighbor_graph": neighbor_graph,
        "reduction_method": reduction_method,
        "graph_weights": "binary_undirected_union_no_self_loops",
        "requested_k": k,
        "effective_k": effective_k,
        "n_edges": int(weights.nnz // 2),
        "n_cells": cds.n_cells,
        "n_declared_genes": cds.n_genes,
        "n_tested_genes": int(tested.sum()),
        "n_estimable_genes": int(result.status.eq("ok").sum()),
        "n_permutations": n_tests,
        "n_permutations_performed": int(result.n_permutations_performed.sum()),
        "random_state": random_state,
        "alternative": alternative,
        "seed_policy": "same seed reset for each gene",
        "multiplicity": "BH over all finite declared gene tests",
        "null_model": "Global exchangeability over all cells, including disconnected components and isolates; not independently verified.",
        "scientific_validation": "NOT_EVALUATED",
        "claim_boundary": "Graph-associated expression, not lineage, elapsed time, causal regulation or patient-level differential expression.",
    }
    return result


def choose_graph_segments(cds: CellDataSet, start_cells: list[int], end_cells: list[int]):
    """Return graph paths between explicit in-range cells; reject unreachable requests."""
    _validate_cds(cds)
    _, adjacency, _ = _graph(cds)
    starts, _ = _roots(cds, start_cells)
    ends, _ = _roots(cds, end_cells)
    segments = []
    for start in starts:
        distances, predecessors = dijkstra(
            adjacency, directed=False, indices=start, return_predecessors=True
        )
        for end in ends:
            if not np.isfinite(distances[end]):
                raise ValueError("Requested graph segment endpoints are disconnected")
            current = end
            while current != start:
                previous = int(predecessors[current])
                segments.append((previous, current))
                current = previous
    return segments
