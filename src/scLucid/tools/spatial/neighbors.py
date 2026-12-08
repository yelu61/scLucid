"""Spatial neighbor graph construction."""

from __future__ import annotations

from typing import Optional

import numpy as np
import scipy.sparse as sp
from anndata import AnnData
from sklearn.neighbors import NearestNeighbors, radius_neighbors_graph

from .config import SpatialNeighborsConfig


def build_spatial_neighbors(
    adata: AnnData,
    config: Optional[SpatialNeighborsConfig] = None,
    *,
    section_key: Optional[str] = None,
) -> AnnData:
    """Build a spatial neighbor graph from ``adata.obsm[spatial_key]``.

    Parameters
    ----------
    adata
        AnnData with spatial coordinates.
    config
        Neighbor configuration. ``n_neigh`` counts non-self neighbors before
        union symmetrization, which may increase a row's final degree.
    section_key
        Optional complete section identifiers in ``adata.obs``. Graphs are
        built independently within sections, even when coordinates overlap.
        Each section requires at least two observations and, for kNN, strictly
        more observations than ``n_neigh``; k is never silently reduced.

    Returns
    -------
    AnnData
        ``adata`` with ``obsp["spatial_connectivities"]`` and
        ``obsp["spatial_distances"]`` populated.
    """
    if config is None:
        config = SpatialNeighborsConfig()

    if config.spatial_key not in adata.obsm:
        raise KeyError(f"Spatial coordinates '{config.spatial_key}' not found in adata.obsm")
    coords = np.asarray(adata.obsm[config.spatial_key])
    if coords.ndim != 2 or coords.shape[0] != adata.n_obs or coords.shape[1] < 2:
        raise ValueError("Spatial coordinates must have shape (n_observations, >=2)")
    if coords.dtype.kind not in "iuf" or not np.isfinite(coords[:, :2]).all():
        raise ValueError("Spatial coordinates must be finite numeric x/y values")
    coords = coords[:, :2].astype(float, copy=False)
    n = adata.n_obs
    if n < 2:
        raise ValueError("At least two observations are required for a spatial graph")
    if config.method == "knn":
        if (
            isinstance(config.n_neigh, (bool, np.bool_))
            or not isinstance(config.n_neigh, (int, np.integer))
            or config.n_neigh < 1
        ):
            raise ValueError("n_neigh must be a positive integer")
    elif config.method == "radius":
        if config.radius is None or not np.isfinite(config.radius) or config.radius <= 0:
            raise ValueError("radius method requires a finite radius > 0")
    else:
        raise ValueError(f"Unknown spatial neighbor method: {config.method}")

    if section_key is None:
        sections = [("all", np.arange(n))]
    else:
        if not isinstance(section_key, str) or not section_key.strip():
            raise ValueError("section_key must name a complete section column")
        if section_key not in adata.obs:
            raise KeyError(f"Section key '{section_key}' not found in adata.obs")
        labels = adata.obs[section_key]
        if labels.isna().any() or labels.astype(str).str.strip().eq("").any():
            raise ValueError("Complete nonempty section identifiers are required")
        sections = list(labels.groupby(labels, sort=False, observed=True).indices.items())

    # Validate all sections before computing or writing any graph.
    for label, positions in sections:
        if len(positions) < 2:
            raise ValueError(f"Spatial section {label!r} needs at least two observations")
        if config.method == "knn" and config.n_neigh >= len(positions):
            raise ValueError(
                f"n_neigh={config.n_neigh} requires more observations in section {label!r}; "
                f"found {len(positions)}"
            )

    rows, columns, distances = [], [], []
    for _, positions in sections:
        positions = np.asarray(positions)
        block = coords[positions]
        if config.method == "knn":
            nbrs = NearestNeighbors(n_neighbors=config.n_neigh, metric="euclidean").fit(block)
            # Querying fitted data without X excludes the observation itself,
            # including when distinct observations have identical coordinates.
            block_distances, indices = nbrs.kneighbors()
            rows.append(np.repeat(positions, config.n_neigh))
            columns.append(positions[indices.ravel()])
            distances.append(block_distances.ravel())
        else:
            graph = radius_neighbors_graph(
                block, radius=config.radius, mode="distance", include_self=False
            ).tocoo()
            rows.append(positions[graph.row])
            columns.append(positions[graph.col])
            distances.append(graph.data)

    row_idx, col_idx = np.concatenate(rows), np.concatenate(columns)
    data = np.concatenate(distances)
    dist_mat = sp.csr_matrix((data, (row_idx, col_idx)), shape=(n, n))
    # Zero-distance edges between different observations remain connected.
    conn_mat = sp.csr_matrix((np.ones(len(data)), (row_idx, col_idx)), shape=(n, n))

    # Symmetrize
    conn_mat = conn_mat.maximum(conn_mat.T)
    dist_mat = dist_mat.maximum(dist_mat.T)
    conn_mat.setdiag(0)
    conn_mat.eliminate_zeros()
    dist_mat.setdiag(0)
    dist_mat.eliminate_zeros()

    adata.obsp["spatial_connectivities"] = conn_mat
    adata.obsp["spatial_distances"] = dist_mat
    adata.uns[config.key_added] = {
        "params": {**config.to_dict(), "section_key": section_key},
        "n_sections": len(sections),
        "n_neighbors_total": int(conn_mat.sum()),
    }

    return adata
