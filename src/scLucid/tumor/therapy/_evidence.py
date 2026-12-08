"""Shared read-only expression and coverage rules for descriptive evidence."""

import numpy as np
from anndata import AnnData
from scipy import sparse


def validate_expression(adata):
    if not isinstance(adata, AnnData):
        raise ValueError("Expression input must be AnnData")
    if not adata.obs_names.is_unique or not adata.var_names.is_unique:
        raise ValueError("Expression evidence requires unique cell and gene identifiers")
    matrix = adata.X
    if getattr(matrix, "dtype", None) is None or matrix.dtype.kind not in "fiu":
        raise ValueError("Expression evidence requires real numeric, non-boolean input")
    values = matrix.data if sparse.issparse(matrix) else np.asarray(matrix)
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError("Expression evidence requires finite nonnegative expression")


def gene_score(adata, genes):
    """Mean only measured requested genes; no measured genes means unknown."""
    if (
        not isinstance(genes, (list, tuple))
        or any(not isinstance(g, str) or not g.strip() for g in genes)
        or len(set(genes)) != len(genes)
    ):
        raise ValueError("Signature genes must be a unique list of nonempty strings")
    measured = [g for g in genes if g in adata.var_names]
    coverage = {
        "requested_genes": list(genes),
        "measured_genes": measured,
        "missing_genes": [g for g in genes if g not in adata.var_names],
        "n_requested": len(genes),
        "n_measured": len(measured),
    }
    if measured and adata.n_obs:
        score = np.asarray(adata[:, measured].X.mean(axis=1)).reshape(-1)
        if not np.isfinite(score).all():
            raise ValueError("Expression mean is not finite")
    else:
        score = np.full(adata.n_obs, np.nan)
    return score, coverage


def evidence_attrs(claim):
    return {
        "evidence_level": "exploratory",
        "analysis_unit": "cell",
        "expression_source": "X",
        "normalization_verified": False,
        "scientific_validation": "NOT_EVALUATED",
        "claim_boundary": claim,
    }
