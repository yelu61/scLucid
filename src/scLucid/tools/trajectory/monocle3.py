"""Real R Monocle3 trajectories with explicit source, population and root declarations.

Pseudotime is a native graph distance, not physical time or patient-level inference.
The R backend remains optional; importing this module does not start R.
"""

from __future__ import annotations

import csv
import json
from copy import deepcopy
from numbers import Integral, Real
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmwrite
from scipy.sparse.csgraph import connected_components, dijkstra

_DEFAULTS = {
    "num_dim": 15,
    "norm_method": "log",
    "pseudo_count": 1.0,
    "scaling": True,
    "umap_metric": "cosine",
    "umap_min_dist": 0.1,
    "umap_n_neighbors": 15,
    "umap_n_epochs": 200,
    "cluster_k": 15,
    "cluster_method": "leiden",
    "cluster_num_iter": 2,
    "partition_qval": 0.05,
    "cluster_weight": False,
    "cluster_resolution": 0.01,
    "use_partition": True,
    "close_loop": False,
    "ncenter": 20,
    "graph_nn_k": 15,
    "prune_graph": True,
    "minimal_branch_len": 5,
    "graph_maxiter": 10,
    "graph_eps": 1e-5,
    "L1_gamma": 0.5,
    "L1_sigma": 0.01,
    "graph_scale": False,
    "euclidean_distance_ratio": 1.0,
    "geodesic_distance_ratio": 1 / 3,
    "orthogonal_proj_tip": False,
}
_PACKAGES = (
    "monocle3",
    "Matrix",
    "jsonlite",
    "uwot",
    "igraph",
    "leidenbase",
    "RcppAnnoy",
    "irlba",
    "SingleCellExperiment",
    "SummarizedExperiment",
)


def execute_trajectory(**kwargs):
    # The shared runtime owns process isolation, fingerprints and atomic completion.
    from ._runtime import execute_trajectory as execute

    return execute(**kwargs)


def _text(value, name):
    if not isinstance(value, str) or not value.strip() or any(c in value for c in "\x00\r\n\t"):
        raise ValueError(f"{name} must be a nonempty string without control delimiters")


def _ids(values, name):
    values = list(values)
    for value in values:
        _text(value, name)
    if not values or len(values) != len(set(values)):
        raise ValueError(f"{name} must be nonempty and unique")
    return values


def _integer(value, name, minimum=1):
    if (
        isinstance(value, (bool, np.bool_))
        or not isinstance(value, Integral)
        or not minimum <= value <= 2147483647
    ):
        raise ValueError(f"{name} must be an integer in [{minimum}, 2147483647]")
    return int(value)


def monocle3_parameters():
    """Return detached algorithm defaults for review; no source or root is selected.

    The supported route is log-normalized PCA, 2D UMAP and Leiden. All R workers
    are fixed to one. Defaults are engineering starting points, not scientific tuning.
    """
    return deepcopy(_DEFAULTS)


def validate_monocle3_config(config):
    """Validate an exact complete parameter dictionary without reading data or R."""
    if not isinstance(config, dict) or set(config) != set(_DEFAULTS):
        raise ValueError(f"config requires exactly {sorted(_DEFAULTS)}")
    result = deepcopy(config)
    for key in (
        "scaling",
        "cluster_weight",
        "use_partition",
        "close_loop",
        "prune_graph",
        "graph_scale",
        "orthogonal_proj_tip",
    ):
        if type(config[key]) is not bool:
            raise ValueError(f"{key} must be a literal boolean")
    for key in ("num_dim", "umap_n_neighbors", "cluster_k", "ncenter", "graph_nn_k"):
        result[key] = _integer(config[key], key, 2)
    for key in ("umap_n_epochs", "cluster_num_iter", "minimal_branch_len", "graph_maxiter"):
        result[key] = _integer(config[key], key)
    for key in (
        "pseudo_count",
        "umap_min_dist",
        "partition_qval",
        "cluster_resolution",
        "graph_eps",
        "L1_gamma",
        "L1_sigma",
        "euclidean_distance_ratio",
        "geodesic_distance_ratio",
    ):
        value = config[key]
        if (
            isinstance(value, (bool, np.bool_))
            or not isinstance(value, Real)
            or not np.isfinite(value)
            or value < 0
            or (value == 0 and key != "umap_min_dist")
        ):
            raise ValueError(
                f"{key} must be a finite {'nonnegative' if key == 'umap_min_dist' else 'positive'} number"
            )
        result[key] = float(value)
    if result["umap_min_dist"] > 1 or result["partition_qval"] > 1:
        raise ValueError("umap_min_dist and partition_qval must not exceed 1")
    if config["norm_method"] != "log" or config["cluster_method"] != "leiden":
        raise ValueError("Only the explicit log/PCA/UMAP/Leiden route is supported")
    if not isinstance(config["umap_metric"], str) or config["umap_metric"] not in {
        "cosine",
        "euclidean",
    }:
        raise ValueError("umap_metric must be cosine or euclidean")
    if not config["close_loop"] and any(
        result[k] != _DEFAULTS[k] for k in ("euclidean_distance_ratio", "geodesic_distance_ratio")
    ):
        raise ValueError("Loop thresholds may only change when close_loop=True")
    if (
        not config["prune_graph"]
        and result["minimal_branch_len"] != _DEFAULTS["minimal_branch_len"]
    ):
        raise ValueError("minimal_branch_len may only change when prune_graph=True")
    return result


def _input(adata, *, layer, genes, root_cells, sample_key, unit_key, config):
    if not isinstance(adata, ad.AnnData) or adata.isbacked:
        raise ValueError("An in-memory AnnData is required")
    cell_ids = _ids(adata.obs_names, "cell IDs")
    _ids(adata.var_names, "gene IDs")
    if not adata.obs.columns.is_unique:
        raise ValueError("obs columns must be unique")
    for key in (sample_key, unit_key):
        _text(key, "sample/unit key")
        if key not in adata.obs:
            raise ValueError(f"Missing sample/unit metadata {key}")
        for value in adata.obs[key]:
            _text(value, key)
    metadata = pd.DataFrame(
        {
            "cell_id": cell_ids,
            "sample": adata.obs[sample_key].to_numpy(copy=True),
            "unit": adata.obs[unit_key].to_numpy(copy=True),
        }
    )
    if (metadata.groupby("sample", sort=False)["unit"].nunique() != 1).any():
        raise ValueError("Each sample must map to exactly one independent unit")
    if not isinstance(genes, list) or not isinstance(root_cells, list):
        raise ValueError("genes and root_cells must be explicit lists")
    genes = _ids(genes, "selected genes")
    root_cells = _ids(root_cells, "root_cells")
    if not set(genes).issubset(adata.var_names) or not set(root_cells).issubset(cell_ids):
        raise ValueError("Every declared gene and root cell must be present")
    if layer is None:
        matrix = adata.X
    else:
        _text(layer, "layer")
        if layer not in adata.layers:
            raise ValueError(f"Missing declared counts layer {layer}")
        matrix = adata.layers[layer]
    if matrix is None:
        raise ValueError("Declared source contains no matrix")
    chosen = adata.var_names.get_indexer(genes)
    matrix = matrix[:, chosen]
    values = matrix.data if sparse.issparse(matrix) else np.asarray(matrix)
    if (
        values.dtype.kind not in "iuf"
        or not np.isfinite(values).all()
        or (values < 0).any()
        or not np.allclose(values, np.rint(values), rtol=0, atol=1e-8)
    ):
        raise ValueError("Monocle3 source must contain finite nonnegative integer-like counts")
    matrix = sparse.csr_matrix(matrix, dtype=np.float64, copy=True)
    matrix.sum_duplicates()
    if np.any(np.asarray(matrix.sum(axis=1)).ravel() <= 0):
        raise ValueError("Selected genes leave zero-library cells; no cells are silently filtered")
    # Exact per-column extrema avoid cancellation for large nearly equal counts.
    if np.any(matrix.max(axis=0).toarray().ravel() == matrix.min(axis=0).toarray().ravel()):
        raise ValueError("Selected genes include zero-variance genes; declare a revised gene set")
    n, p = matrix.shape
    if config["num_dim"] >= min(n, p):
        raise ValueError(
            "num_dim must be below both selected gene and cell counts; no silent PCA capping"
        )
    if any(config[k] >= n for k in ("umap_n_neighbors", "cluster_k", "ncenter", "graph_nn_k")):
        raise ValueError("Neighbor counts and ncenter must be below the cell count")
    backend_cells = [f"c{i:09d}" for i in range(1, n + 1)]
    backend_genes = [f"g{i:09d}" for i in range(1, p + 1)]
    metadata.insert(0, "backend_cell_id", backend_cells)
    gene_map = pd.DataFrame({"backend_gene_id": backend_genes, "gene_id": genes})
    return matrix, metadata, gene_map


def _table(path, columns):
    if not path.is_file() or path.is_symlink():
        raise ValueError(f"Missing regular native output: {path.name}")
    with path.open(newline="", encoding="utf-8") as stream:
        header = next(csv.reader(stream), [])
    if len(header) != len(set(header)) or set(header) != set(columns):
        raise ValueError(f"Invalid native {path.name} columns")
    return pd.read_csv(path, keep_default_na=False, dtype=str)


def _numeric(frame, columns, *, infinity=False):
    for column in columns:
        try:
            values = pd.to_numeric(frame[column], errors="raise").to_numpy(dtype=float)
        except (TypeError, ValueError) as exc:
            raise ValueError(f"Invalid numeric native {column}") from exc
        if (
            np.isnan(values).any()
            or np.isneginf(values).any()
            or (not infinity and not np.isfinite(values).all())
        ):
            raise ValueError(f"Nonfinite native {column}")
        frame[column] = values


def _json(path):
    if not path.is_file() or path.is_symlink():
        raise ValueError(f"Missing regular native output: {path.name}")
    value = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(value, dict):
        raise ValueError(f"{path.name} must contain an object")
    return value


def _collect(run_dir, parameters, metadata):
    native = run_dir / "native"
    cells = _table(
        native / "cells.csv",
        ["cell_id", "dim1", "dim2", "cluster", "partition", "pseudotime", "closest_principal_node"],
    )
    ids = metadata.backend_cell_id.tolist()
    if set(_ids(cells.cell_id, "native cell IDs")) != set(ids):
        raise ValueError("Native cell coverage differs from the complete declared input")
    cells = cells.set_index("cell_id").loc[ids].reset_index()
    _numeric(cells, ["dim1", "dim2"])
    _numeric(cells, ["pseudotime"], infinity=True)
    if (cells.pseudotime < 0).any():
        raise ValueError("Native pseudotime must be nonnegative")
    for key in ("cluster", "partition"):
        for value in cells[key]:
            _text(value, key)
    nodes = _table(native / "nodes.csv", ["node_id", "dim1", "dim2"])
    node_ids = _ids(nodes.node_id, "native graph nodes")
    if set(node_ids).intersection(ids) or not set(cells.closest_principal_node).issubset(node_ids):
        raise ValueError("Native closest-node references are invalid")
    _numeric(nodes, ["dim1", "dim2"])
    edges = _table(native / "edges.csv", ["source", "target", "native_weight", "euclidean_length"])
    projected = _table(native / "projected_edges.csv", ["source", "target", "weight"])
    _numeric(edges, ["native_weight", "euclidean_length"])
    _numeric(projected, ["weight"])
    all_ids = ids + node_ids
    matrices = []
    for table, vertices, weight in (
        (edges, node_ids, "native_weight"),
        (projected, all_ids, "weight"),
    ):
        pairs = [tuple(sorted(pair)) for pair in zip(table.source, table.target)]
        if (
            len(pairs) != len(set(pairs))
            or any(a == b for a, b in pairs)
            or not set(table.source).union(table.target).issubset(vertices)
            or (table[weight] < 0).any()
        ):
            raise ValueError("Invalid native graph endpoints, duplicate edges, or weights")
        index = {value: i for i, value in enumerate(vertices)}
        row = [index[value] for value in table.source]
        col = [index[value] for value in table.target]
        values = table[weight].tolist()
        matrices.append(
            sparse.csr_matrix(
                (values + values, (row + col, col + row)), shape=(len(vertices), len(vertices))
            )
        )
    if set(projected.source).union(projected.target) != set(all_ids):
        raise ValueError("Projected graph must cover every cell and principal node")
    positions = nodes.set_index("node_id")[["dim1", "dim2"]]
    lengths = np.linalg.norm(
        positions.loc[edges.source].to_numpy() - positions.loc[edges.target].to_numpy(), axis=1
    )
    if not np.allclose(lengths, edges.euclidean_length, rtol=1e-7, atol=1e-8):
        raise ValueError("Native principal edge lengths disagree with node coordinates")
    roots = _json(native / "roots.json")
    if set(roots) != {
        "requested_root_cells",
        "root_principal_nodes",
        "effective_root_anchor_cells",
    }:
        raise ValueError("Invalid native root declaration")
    for key in roots:
        if not isinstance(roots[key], list) or not roots[key]:
            raise ValueError("Native root declarations must be nonempty lists")
    requested = parameters["backend_root_cells"]
    if (
        roots["requested_root_cells"] != requested
        or set(roots["root_principal_nodes"])
        != set(cells.set_index("cell_id").loc[requested, "closest_principal_node"])
        or len(roots["root_principal_nodes"]) != len(set(roots["root_principal_nodes"]))
    ):
        raise ValueError("Native roots do not match the declared cells and their mapped nodes")
    anchors = roots["effective_root_anchor_cells"]
    if not set(anchors).issubset(ids) or len(anchors) != len(roots["root_principal_nodes"]):
        raise ValueError("Native root anchors are invalid")
    coordinates = cells[["dim1", "dim2"]].to_numpy()
    for node, anchor in zip(roots["root_principal_nodes"], anchors):
        distances = np.linalg.norm(coordinates - positions.loc[node].to_numpy(), axis=1)
        if not np.isclose(distances[ids.index(anchor)], distances.min(), rtol=1e-7, atol=1e-8):
            raise ValueError("Native root anchor is not nearest its declared principal root")
    reconstructed = np.min(
        dijkstra(matrices[1], directed=False, indices=[ids.index(anchor) for anchor in anchors]),
        axis=0,
    )[: len(ids)]
    if not np.allclose(reconstructed, cells.pseudotime.to_numpy(), rtol=1e-7, atol=1e-8):
        raise ValueError("Native pseudotime disagrees with projected graph distances")
    audit = _json(native / "audit.json")
    finite = np.isfinite(cells.pseudotime)
    if (
        audit.get("method") != "R_monocle3"
        or audit.get("config") != parameters["config"]
        or audit.get("random_state") != parameters["random_state"]
        or audit.get("n_cells") != len(ids)
        or audit.get("n_genes") != len(parameters["genes"])
        or audit.get("n_finite_pseudotime") != int(finite.sum())
    ):
        raise ValueError("Native audit disagrees with requested parameters or actual coverage")
    archive = native / "native_archive"
    if not archive.is_dir() or archive.is_symlink() or not (archive / "cds_object.rds").is_file():
        raise ValueError("Complete native model archive is required")
    restore = dict(zip(ids, metadata.cell_id))
    node_restore = {node: f"M3_{node}" for node in node_ids}
    cells["pseudotime_finite"] = finite
    cells["pseudotime_status"] = np.where(
        finite, "root_connected", "unreachable_from_declared_roots"
    )
    cells.loc[~finite, "pseudotime"] = np.nan
    cells["is_requested_root"] = cells.cell_id.isin(requested)
    cells["is_root_anchor"] = cells.cell_id.isin(anchors)
    cells["cell_id"] = cells.cell_id.map(restore)
    cells["closest_principal_node"] = cells.closest_principal_node.map(node_restore)
    cells["sample"] = metadata["sample"].to_numpy()
    cells["unit"] = metadata["unit"].to_numpy()
    _, components = connected_components(matrices[0], directed=False)
    nodes["degree"] = np.diff(matrices[0].indptr)
    nodes["graph_component"] = components + 1
    nodes["is_root"] = nodes.node_id.isin(roots["root_principal_nodes"])
    nodes["node_id"] = nodes.node_id.map(node_restore)
    for key in ("source", "target"):
        edges[key] = edges[key].map(node_restore)
        projected[f"{key}_kind"] = np.where(projected[key].isin(ids), "cell", "principal_node")
        projected[f"{key}_id"] = projected[key].map(restore | node_restore)
    projected = projected[["source_kind", "source_id", "target_kind", "target_id", "weight"]]
    roots = {
        "requested_root_cells": [restore[v] for v in requested],
        "root_principal_nodes": [node_restore[v] for v in roots["root_principal_nodes"]],
        "effective_root_anchor_cells": [restore[v] for v in anchors],
        "root_semantics": "requested cells map to principal nodes; native distances start at nearest cells to those nodes",
    }
    audit.update(
        scientific_validation="NOT_EVALUATED",
        parameters=deepcopy(parameters),
        native_pseudotime_reconstructed=True,
        n_unreachable=int((~finite).sum()),
        source_and_root_provenance_status="caller_declared_not_independently_verified",
        interpretation="descriptive graph pseudotime; not physical time, lineage proof, or patient-level inference",
    )
    coverage = (
        cells.groupby(["sample", "unit"], sort=False, observed=True)
        .agg(n_cells=("cell_id", "size"), n_defined_pseudotime=("pseudotime_finite", "sum"))
        .reset_index()
    )
    coverage["n_unreachable"] = coverage.n_cells - coverage.n_defined_pseudotime
    coverage["status"] = np.where(
        coverage.n_defined_pseudotime == coverage.n_cells,
        "measured",
        np.where(coverage.n_defined_pseudotime == 0, "unreachable", "partial"),
    )
    coverage["denominator"] = "all_declared_cells_in_sample"
    return {
        "cells": cells,
        "embedding": cells[["cell_id", "dim1", "dim2", "cluster", "sample", "unit"]].copy(),
        "nodes": nodes,
        "edges": edges,
        "projected_edges": projected,
        "roots": roots,
        "audit": audit,
        "coverage": coverage,
    }


def run_monocle3_trajectory(
    adata,
    *,
    layer,
    genes,
    root_cells,
    sample_key,
    unit_key,
    expression_provenance,
    root_provenance,
    population_provenance,
    config,
    random_state,
    output_dir,
    rscript="Rscript",
    timeout=600,
):
    """Fit real R Monocle3 without altering input, filtering cells, or choosing roots.

    ``layer=None`` explicitly selects X; raw is never selected. All declared genes
    must vary and leave nonzero libraries. Unreachable cells retain NaN pseudotime
    with an explicit status. An explicit root cell need not itself have time zero.
    """
    config = validate_monocle3_config(config)
    random_state = _integer(random_state, "random_state", 0)
    for key, value in (
        ("expression_provenance", expression_provenance),
        ("root_provenance", root_provenance),
        ("population_provenance", population_provenance),
    ):
        _text(value, key)
    matrix, metadata, gene_map = _input(
        adata,
        layer=layer,
        genes=genes,
        root_cells=root_cells,
        sample_key=sample_key,
        unit_key=unit_key,
        config=config,
    )
    forward = dict(zip(metadata.cell_id, metadata.backend_cell_id))
    parameters = dict(
        layer=layer,
        genes=list(genes),
        root_cells=list(root_cells),
        backend_root_cells=[forward[cell] for cell in root_cells],
        sample_key=sample_key,
        unit_key=unit_key,
        expression_provenance=expression_provenance,
        root_provenance=root_provenance,
        population_provenance=population_provenance,
        config=config,
        random_state=random_state,
    )

    def prepare(run_dir):
        metadata.to_csv(run_dir / "inputs/cells.tsv", sep="\t", index=False)
        gene_map.to_csv(run_dir / "inputs/genes.tsv", sep="\t", index=False)
        mmwrite(run_dir / "inputs/matrix.mtx", matrix.T, field="real", symmetry="general")

    return execute_trajectory(
        method="monocle3",
        parameters=parameters,
        output_dir=output_dir,
        rscript=rscript,
        packages=_PACKAGES,
        script=Path(__file__).with_suffix(".R"),
        prepare=prepare,
        collect=lambda path: _collect(path, parameters, metadata),
        timeout=timeout,
    )
