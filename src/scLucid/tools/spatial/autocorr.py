"""Spatial autocorrelation statistics (Moran's I, Geary's c)."""

from __future__ import annotations

from typing import Any, Literal, Optional

import numpy as np
import pandas as pd
from anndata import AnnData
from scipy import sparse as sp

from .config import SpatialAutocorrConfig, SpatialNeighborsConfig
from .neighbors import build_spatial_neighbors


def _moran_i(values: np.ndarray, weights: sp.spmatrix) -> tuple[float, float]:
    """Compute Moran's I; the second tuple item is a legacy NaN placeholder."""
    n = len(values)
    z = values - np.mean(values)
    z = np.asarray(z).ravel()

    W = weights.astype(float)
    if sp.issparse(W):
        num = float(z @ (W @ z))
        S0 = float(W.sum())
    else:
        num = float(z @ W @ z)
        S0 = float(np.asarray(W).sum())

    denom = float(np.sum(z**2))
    if denom == 0 or S0 == 0:
        return np.nan, np.nan

    I = (n / S0) * (num / denom)
    return I, np.nan


def _geary_c(values: np.ndarray, weights: sp.spmatrix) -> float:
    """Compute C = (n-1)/(2*S0) * sum(w_ij*(x_i-x_j)^2)/sum((x-mean)^2)."""
    n = len(values)
    z = np.asarray(values, dtype=float).ravel()

    W = weights.astype(float)
    S0 = float(W.sum())
    if S0 == 0:
        return np.nan

    denom = float(np.sum((z - z.mean()) ** 2))
    if denom == 0:
        return np.nan

    if sp.issparse(W):
        # Only edges contribute; avoid allocating an n-by-n distance matrix.
        edges = W.tocoo(copy=False)
        num = float(np.dot(edges.data, (z[edges.row] - z[edges.col]) ** 2))
    else:
        diff = z[:, None] - z[None, :]
        num = float(np.sum(np.asarray(W) * diff**2))

    return ((n - 1) / (2 * S0)) * (num / denom)


def _validate_values(adata: AnnData, values: np.ndarray) -> np.ndarray:
    if isinstance(values, pd.Series):
        if not values.index.is_unique or not adata.obs_names.is_unique:
            raise ValueError("Series values and obs_names must have unique observation identities")
        if not values.index.equals(adata.obs_names):
            raise ValueError("Series values index must exactly match adata.obs_names in order")
    vector = np.asarray(values)
    if vector.ndim != 1 or len(vector) != adata.n_obs:
        raise ValueError("values must be one-dimensional with length equal to adata.n_obs")
    if vector.dtype.kind not in "biuf" or not np.isfinite(vector).all():
        raise ValueError("values must contain only finite real numeric values")
    return vector.astype(float, copy=False)


def _validate_weights(weights: Any, n: int) -> None:
    if weights.shape != (n, n):
        raise ValueError("Spatial graph weights must have shape (n_observations, n_observations)")
    values = weights.data if sp.issparse(weights) else np.asarray(weights)
    if values.dtype.kind not in "biuf" or not np.isfinite(values).all():
        raise ValueError("Spatial graph weights must contain only finite real numeric values")
    if (values < 0).any():
        raise ValueError("Spatial graph weights must be nonnegative")
    if np.any(weights.diagonal() != 0):
        raise ValueError("Spatial graph weights must have a zero diagonal (no self loops)")
    if not np.isfinite(float(weights.sum())):
        raise ValueError("Spatial graph weights must have a finite total weight")


def compute_spatial_autocorr(
    adata: AnnData,
    values: np.ndarray,
    config: Optional[SpatialAutocorrConfig] = None,
) -> dict[str, Any]:
    """Compute spatial autocorrelation within one section without changing input.

    The null randomly assigns the observed values to this section's locations,
    keeping the supplied weights fixed. Section partitioning and missing-value
    exclusion belong to the caller; values here must be complete. Weights are
    used as supplied, without row standardization or dropping isolated nodes.

    Parameters
    ----------
    adata
        AnnData with a spatial neighbor graph already built, or with spatial
        coordinates from which neighbors will be built.
    values
        Finite one-dimensional numeric values aligned with ``adata.obs_names``.
        A Series must have exactly the same unique index in the same order.
    config
        Configuration including reproducible random seed and statistic-tail
        alternative. ``greater`` means larger I or C, so positive spatial
        association uses ``greater`` for Moran and ``less`` for Geary.

    Returns:
    -------
    dict
        Statistic, optional Monte Carlo p-value, and execution metadata.
        Two-sided tests use absolute distance from the fixed null expectation
        (-1/(n-1) for Moran; 1 for Geary). P-values include ties and use the
        conservative (b+1)/(B+1) correction. Undefined statistics retain NaN
        p-values and perform no permutations. ``n_permutations`` retains the
        requested count; ``n_permutations_performed`` records actual execution.
    """
    if config is None:
        config = SpatialAutocorrConfig()
    else:
        # Pydantic model_copy(update=...) bypasses field validation.
        config = SpatialAutocorrConfig.model_validate(config.model_dump(warnings=False))

    values = _validate_values(adata, values)
    n = len(values)
    W = adata.obsp.get("spatial_connectivities")
    if W is not None:
        _validate_weights(W, n)

    statistic_key = "moran_i" if config.mode == "moran" else "geary_c"
    center = (-1 / (n - 1) if n > 1 else np.nan) if config.mode == "moran" else 1.0
    result = {
        statistic_key: np.nan,
        "pval": np.nan,
        "mode": config.mode,
        "n_permutations": config.n_permutations,
        "n_permutations_performed": 0,
        "random_state": config.random_state,
        "alternative": config.alternative,
        "null_center": center,
        "n_observations": n,
        "status": "non_estimable",
        "reason": None,
        "inference_level": "exploratory_spatial",
        "valid_for_publication_inference": False,
    }
    if n < 2:
        result["reason"] = "insufficient_observations"
        return result

    if W is None:
        if config.spatial_key not in adata.obsm:
            raise KeyError(f"Spatial coordinates '{config.spatial_key}' not found in adata.obsm")
        # Build only on owned metadata: expression, layers and raw are not copied.
        graph_data = AnnData(obs=adata.obs.copy())
        graph_data.obsm[config.spatial_key] = adata.obsm[config.spatial_key].copy()
        build_spatial_neighbors(graph_data, SpatialNeighborsConfig(spatial_key=config.spatial_key))
        W = graph_data.obsp["spatial_connectivities"]
        _validate_weights(W, n)
    if float(W.sum()) == 0:
        result["reason"] = "no_edges"
        return result
    if np.all(values == values[0]):
        result["reason"] = "constant_values"
        return result

    statistic = (
        (lambda vector: _moran_i(vector, W)[0])
        if config.mode == "moran"
        else (lambda vector: _geary_c(vector, W))
    )
    observed = statistic(values)
    if not np.isfinite(observed):
        result["reason"] = "nonfinite_statistic"
        return result
    result[statistic_key] = observed
    result["status"] = "ok"

    if config.n_permutations > 0:
        rng = np.random.default_rng(config.random_state)
        extreme = 0
        # Account only for floating-point roundoff when deciding statistic ties.
        tolerance = 100 * np.finfo(float).eps * max(1.0, abs(observed), abs(center))
        for _ in range(config.n_permutations):
            simulated = statistic(rng.permutation(values))
            if not np.isfinite(simulated):
                raise ValueError("Spatial permutation produced a nonfinite statistic")
            if config.alternative == "two-sided":
                extreme += abs(simulated - center) >= abs(observed - center) - tolerance
            elif config.alternative == "greater":
                extreme += simulated >= observed - tolerance
            else:
                extreme += simulated <= observed + tolerance
        result["pval"] = float((extreme + 1) / (config.n_permutations + 1))
        result["n_permutations_performed"] = config.n_permutations
    return result


def compute_moran_i(
    adata: AnnData,
    values: np.ndarray,
    n_permutations: int = 0,
    *,
    random_state: int = 42,
    alternative: Literal["two-sided", "greater", "less"] = "two-sided",
) -> dict[str, Any]:
    """Convenience wrapper for Moran's I."""
    config = SpatialAutocorrConfig(
        mode="moran",
        n_permutations=n_permutations,
        random_state=random_state,
        alternative=alternative,
    )
    return compute_spatial_autocorr(adata, values, config=config)
