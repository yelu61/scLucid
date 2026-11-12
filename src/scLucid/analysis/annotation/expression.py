"""Explicit, read-only expression selection for annotation evidence."""

from __future__ import annotations

import numpy as np
import pandas as pd
from anndata import AnnData
from scipy import sparse


def resolve_annotation_expression(
    adata: AnnData, *, layer: str | None = None, use_raw: bool = False
) -> AnnData:
    """Select one expression source without copying or densifying its matrix.

    ``layer=None, use_raw=False`` explicitly selects ``X``. Requesting a layer
    or ``raw`` never falls back to another source. The caller must select
    unintegrated, nonnegative log1p-normalized expression with the desired gene
    universe; finite/nonnegative values alone do not establish that provenance.
    ``raw`` preserves its full gene universe even when ``X`` contains only HVGs.

    The returned AnnData owns its obs/var metadata and has no attached raw or
    layers, preventing downstream Scanpy defaults from changing the source.
    Its matrix is shared with the input and must be treated as read-only.
    Backed and lazy matrices are rejected rather than silently materialized.
    """
    if layer is not None and use_raw:
        raise ValueError("Choose either layer or use_raw=True, not both.")
    if use_raw:
        if adata.raw is None:
            raise ValueError("use_raw=True requires adata.raw; no fallback is allowed.")
        matrix, var = adata.raw.X, adata.raw.var
    elif layer is not None:
        if layer not in adata.layers:
            raise ValueError(
                f"Annotation expression layer '{layer}' not found; no fallback is allowed."
            )
        matrix, var = adata.layers[layer], adata.var
    else:
        matrix, var = adata.X, adata.var

    for name, ids in (("cell", adata.obs_names), ("feature", var.index)):
        if (
            len(ids) == 0
            or ids.has_duplicates
            or any(pd.isna(value) or not str(value).strip() for value in ids)
        ):
            raise ValueError(f"Annotation requires nonempty, unique {name} IDs.")
    if not isinstance(matrix, np.ndarray) and not sparse.issparse(matrix):
        raise ValueError("Annotation requires an in-memory dense or sparse expression matrix.")
    values = matrix.data if sparse.issparse(matrix) else matrix
    if not np.issubdtype(values.dtype, np.number) or np.iscomplexobj(values):
        raise ValueError("Annotation expression must contain real numeric values.")
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError(
            "Annotation expression must be finite and nonnegative; select log1p-normalized expression."
        )
    return AnnData(X=matrix, obs=adata.obs.copy(), var=var.copy())


def validate_annotation_cluster_ids(adata: AnnData, cluster_key: str) -> None:
    """Reject missing labels and labels that collide when serialized as strings."""
    if cluster_key not in adata.obs:
        raise KeyError(f"'{cluster_key}' not found in adata.obs.")
    labels = adata.obs[cluster_key]
    if labels.isna().any() or labels.astype(str).str.strip().eq("").any():
        raise ValueError(f"Annotation cluster IDs in '{cluster_key}' must be nonmissing and nonempty.")
    if labels.nunique() != labels.astype(str).nunique():
        raise ValueError(f"Annotation cluster IDs in '{cluster_key}' collide after string conversion.")
