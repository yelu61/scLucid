"""Auditable within-section organization of prespecified observation features."""

from __future__ import annotations

from numbers import Real

import numpy as np
import pandas as pd
from anndata import AnnData
from scipy import sparse
from scipy.sparse.csgraph import connected_components

from .autocorr import compute_spatial_autocorr
from .config import SpatialAutocorrConfig, SpatialNeighborsConfig
from .neighbors import build_spatial_neighbors

_PARAMETERS = {
    "features",
    "section_key",
    "sample_key",
    "unit_key",
    "spatial_key",
    "coordinate_unit",
    "graph",
    "mode",
    "n_permutations",
    "random_state",
    "alternative",
    "missing_policy",
    "min_observations",
    "max_missing_fraction",
    "feature_provenance",
}
_EDGE_COLUMNS = ["unit", "sample", "section", "source", "target", "distance", "weight"]


def _nonempty(value):
    return isinstance(value, str) and bool(value.strip())


def _integer(value, minimum):
    return (
        isinstance(value, (int, np.integer))
        and not isinstance(value, (bool, np.bool_))
        and value >= minimum
    )


def _real(value):
    return isinstance(value, Real) and not isinstance(value, (bool, np.bool_))


def _validate_parameters(parameters: dict) -> None:
    """Shared direct/API planner validation; no coercion or inferred settings."""
    if not isinstance(parameters, dict) or set(parameters) != _PARAMETERS:
        raise ValueError(
            f"Spatial organization requires exactly these parameters: {sorted(_PARAMETERS)}"
        )
    p = parameters
    features = p["features"]
    if (
        not isinstance(features, (list, tuple))
        or not features
        or any(not _nonempty(name) for name in features)
        or len(set(features)) != len(features)
    ):
        raise ValueError("features must be a nonempty list of unique obs column names")
    for name in ("section_key", "sample_key", "unit_key", "spatial_key", "coordinate_unit"):
        if not _nonempty(p[name]):
            raise ValueError(f"{name} must be a nonempty string")
    provenance = p["feature_provenance"]
    if (
        not isinstance(provenance, dict)
        or set(provenance) != set(features)
        or any(not _nonempty(value) for value in provenance.values())
    ):
        raise ValueError(
            "feature_provenance must map every feature exactly to a nonempty declaration"
        )
    graph = p["graph"]
    if not isinstance(graph, dict) or set(graph) != {"method", "n_neigh", "radius"}:
        raise ValueError("graph requires exactly method, n_neigh and radius")
    if graph["method"] == "knn":
        if not _integer(graph["n_neigh"], 1) or graph["radius"] is not None:
            raise ValueError("knn requires positive integer n_neigh and radius=None")
    elif graph["method"] == "radius":
        radius = graph["radius"]
        if (
            graph["n_neigh"] is not None
            or not _real(radius)
            or not np.isfinite(radius)
            or radius <= 0
        ):
            raise ValueError("radius requires finite radius>0 and n_neigh=None")
    else:
        raise ValueError("graph method must be knn or radius")
    for name, choices in (
        ("mode", ("moran", "geary")),
        ("alternative", ("two-sided", "greater", "less")),
        ("missing_policy", ("error", "omit")),
    ):
        if not isinstance(p[name], str) or p[name] not in choices:
            raise ValueError(f"{name} must be one of {choices}")
    for name, minimum in (("n_permutations", 0), ("random_state", 0), ("min_observations", 3)):
        if not _integer(p[name], minimum):
            raise ValueError(f"{name} must be an integer >= {minimum}")
    fraction = p["max_missing_fraction"]
    if not _real(fraction) or not np.isfinite(fraction) or not 0 <= fraction <= 1:
        raise ValueError("max_missing_fraction must be finite in [0, 1]")


def _identifiers(values, name):
    """Preserve complete IDs while refusing ambiguous stringification."""
    result, seen = [], {}
    for value in values:
        if isinstance(value, (bool, np.bool_)) or not isinstance(value, (str, Real)):
            raise ValueError(f"{name} identifiers must be nonempty strings or finite numbers")
        if pd.isna(value) or (not isinstance(value, str) and not np.isfinite(value)):
            raise ValueError(f"{name} identifiers cannot be missing or infinite")
        label = str(value)
        if not label.strip():
            raise ValueError(f"{name} identifiers cannot be empty")
        original = ("string" if isinstance(value, str) else "numeric", value)
        if label in seen and seen[label] != original:
            raise ValueError(f"{name} identifiers collide after stringification: {label!r}")
        seen[label] = original
        result.append(label)
    return np.asarray(result, dtype=object)


def _graph_metrics(weights):
    n = weights.shape[0]
    degrees = np.asarray(weights.sum(axis=1)).ravel()
    return {
        "n_nodes": int(n),
        "n_edges": int(weights.nnz // 2),
        "n_isolates": int(np.count_nonzero(degrees == 0)),
        "n_components": (
            int(connected_components(weights, directed=False, return_labels=False)) if n else 0
        ),
    }


def _bh(pvalues):
    """BH for the finite members of the declared section-by-feature family."""
    adjusted = np.full(len(pvalues), np.nan)
    positions = np.flatnonzero(np.isfinite(pvalues))
    if len(positions):
        order = np.argsort(pvalues[positions], kind="stable")
        ranked = pvalues[positions][order] * len(positions) / np.arange(1, len(positions) + 1)
        adjusted[positions[order]] = np.minimum(1, np.minimum.accumulate(ranked[::-1])[::-1])
    return adjusted


def summarize_spatial_organization(
    adata: AnnData,
    *,
    features,
    section_key,
    sample_key,
    unit_key,
    spatial_key,
    coordinate_unit,
    graph,
    mode,
    n_permutations,
    random_state,
    alternative,
    missing_policy,
    min_observations,
    max_missing_fraction,
    feature_provenance,
) -> dict:
    """Describe spatial autocorrelation separately for every sample/section.

    All design parameters are explicit. ``features`` names numeric ``obs`` columns;
    ``feature_provenance`` maps each to its prespecified definition/source/scale
    declaration, which this function records but cannot independently verify.
    Each (sample, section) must represent one registered coordinate frame; a sample
    belongs to exactly one independent unit. Distinct fields of view with local
    coordinates must have distinct section IDs even within the same tissue section.

    Graphs use binary symmetric union edges, without self-loops. ``graph`` has
    exactly method/n_neigh/radius; set the unused parameter to None. Missing values
    are either rejected or omitted using an induced subgraph of the original
    geometry graph. Isolates remain in centering and permutations. Exchangeability
    is assumed across the retained observations of each section (including separate
    components), not asserted by the data. No cross-section permutation or patient
    P-value combination is performed. BH spans all finite section-by-feature tests.

    Return ``table``, ``sections``, ``units`` and canonical undirected ``edges``
    DataFrames plus a JSON-compatible ``audit``. Non-estimable section/features
    remain as rows with missing statistics. No expression matrix is read or copied,
    and the input object is never modified. Results remain exploratory and require
    design review; they do not establish patient consistency, niches or contact.
    """
    parameters = {name: value for name, value in locals().items() if name != "adata"}
    _validate_parameters(parameters)
    if not isinstance(adata, AnnData) or not adata.n_obs:
        raise ValueError("adata must be a nonempty AnnData")
    if not adata.obs.columns.is_unique:
        raise ValueError("obs column names must be unique")
    required = set(features) | {section_key, sample_key, unit_key}
    absent = required - set(adata.obs.columns)
    if absent:
        raise ValueError(f"Missing obs columns: {sorted(absent)}")
    cell_ids = _identifiers(adata.obs_names, "cell")
    if len(set(cell_ids)) != len(cell_ids):
        raise ValueError("cell identifiers must be unique")
    labels = {
        "sample": _identifiers(adata.obs[sample_key], sample_key),
        "section": _identifiers(adata.obs[section_key], section_key),
        "unit": _identifiers(adata.obs[unit_key], unit_key),
    }
    metadata = pd.DataFrame(labels, index=cell_ids)
    if metadata.groupby("sample", sort=False).unit.nunique().gt(1).any():
        raise ValueError("Each sample must map to exactly one independent unit")
    if spatial_key not in adata.obsm:
        raise ValueError(f"Missing spatial coordinates obsm[{spatial_key!r}]")
    coords = np.asarray(adata.obsm[spatial_key])
    if (
        coords.shape != (adata.n_obs, 2)
        or coords.dtype.kind not in "iuf"
        or not np.isfinite(coords).all()
    ):
        raise ValueError(
            "Spatial coordinates must be finite real values with exact shape (n_obs, 2)"
        )
    values = {}
    for name in features:
        series = adata.obs[name]
        if (
            not pd.api.types.is_numeric_dtype(series.dtype)
            or pd.api.types.is_bool_dtype(series.dtype)
            or pd.api.types.is_complex_dtype(series.dtype)
        ):
            raise ValueError(f"Feature {name!r} must have a real numeric dtype")
        vector = series.to_numpy(dtype=float, na_value=np.nan)
        if np.isinf(vector).any():
            raise ValueError(f"Feature {name!r} contains infinite values")
        if missing_policy == "error" and np.isnan(vector).any():
            raise ValueError(
                f"Feature {name!r} contains missing values under missing_policy='error'"
            )
        values[name] = vector

    neighbor_config = SpatialNeighborsConfig(
        spatial_key=spatial_key,
        method=graph["method"],
        n_neigh=int(graph["n_neigh"]) if graph["method"] == "knn" else 1,
        radius=float(graph["radius"]) if graph["method"] == "radius" else None,
    )
    autocorr_config = SpatialAutocorrConfig(
        mode=mode,
        n_permutations=int(n_permutations),
        random_state=int(random_state),
        alternative=alternative,
    )
    rows, sections, edges = [], [], []
    for (sample, section), positions in metadata.groupby(
        ["sample", "section"], sort=False
    ).indices.items():
        positions = np.asarray(positions)
        n = len(positions)
        ids = cell_ids[positions]
        identity = {"unit": labels["unit"][positions[0]], "sample": sample, "section": section}
        weights = sparse.csr_matrix((n, n), dtype=float)
        graph_reason = None
        if n < 2:
            graph_reason = "insufficient_observations"
        elif graph["method"] == "knn" and graph["n_neigh"] >= n:
            graph_reason = "insufficient_neighbors"
        else:
            private = AnnData(obs=pd.DataFrame(index=ids))
            private.obsm[spatial_key] = coords[positions]
            build_spatial_neighbors(private, neighbor_config)
            weights = private.obsp["spatial_connectivities"]
            upper = sparse.triu(weights, k=1).tocoo()
            distances = private.obsp["spatial_distances"]
            for left, right in zip(upper.row, upper.col):
                edges.append(
                    {
                        **identity,
                        "source": ids[left],
                        "target": ids[right],
                        "distance": float(distances[left, right]),
                        "weight": 1.0,
                    }
                )
        metrics = _graph_metrics(weights)
        section_reason = (
            "insufficient_observations"
            if n < min_observations
            else graph_reason or ("no_edges" if metrics["n_edges"] == 0 else None)
        )
        start = len(rows)
        for feature in features:
            vector = values[feature][positions]
            keep = np.isfinite(vector)
            retained = vector[keep]
            induced = weights[keep][:, keep]
            feature_metrics = _graph_metrics(induced)
            missing_fraction = float(np.count_nonzero(~keep) / n)
            reason = section_reason
            if reason is None:
                if missing_fraction > max_missing_fraction:
                    reason = "excess_missingness"
                elif len(retained) < min_observations:
                    reason = "insufficient_observations"
                elif feature_metrics["n_edges"] == 0:
                    reason = "no_edges"
                elif np.all(retained == retained[0]):
                    reason = "constant_feature"
            statistic, pval, performed = np.nan, np.nan, 0
            if reason is None:
                private = AnnData(obs=pd.DataFrame(index=ids[keep]))
                private.obsp["spatial_connectivities"] = induced
                result = compute_spatial_autocorr(private, retained, autocorr_config)
                reason = result.get("reason") if result.get("status") == "non_estimable" else None
                statistic = float(result["moran_i" if mode == "moran" else "geary_c"])
                pval = float(result["pval"])
                performed = int(result["n_permutations_performed"])
            rows.append(
                {
                    **identity,
                    "feature": feature,
                    "statistic": statistic,
                    "pval": pval,
                    "pvals_adj": np.nan,
                    "mode": mode,
                    "n_observations": n,
                    "n_feature_observations": int(keep.sum()),
                    "n_missing": int((~keep).sum()),
                    "missing_fraction": missing_fraction,
                    "coverage": float(keep.mean()),
                    **feature_metrics,
                    "n_permutations": int(n_permutations),
                    "n_permutations_performed": performed,
                    "eligible": reason is None,
                    "status": "ok" if reason is None else "non_estimable",
                    "reason": reason,
                    "inference_level": "exploratory_within_section",
                    "valid_for_publication_inference": False,
                }
            )
        sections.append(
            {
                **identity,
                "n_observations": n,
                **metrics,
                "n_duplicate_coordinates": int(n - len(np.unique(coords[positions], axis=0))),
                "n_features": len(features),
                "n_eligible_tests": sum(row["eligible"] for row in rows[start:]),
                "status": "ok" if section_reason is None else "non_estimable",
                "reason": section_reason,
            }
        )

    table = pd.DataFrame(rows)
    table["reason"] = table["reason"].astype("string")
    table["pvals_adj"] = _bh(table.pval.to_numpy())
    section_table = pd.DataFrame(sections)
    section_table["reason"] = section_table["reason"].astype("string")
    unit_rows = []
    for unit, grouped in section_table.groupby("unit", sort=False):
        unit_rows.append(
            {
                "unit": unit,
                "n_samples": int(grouped["sample"].nunique()),
                "n_sections": len(grouped),
                "n_observations": int(grouped.n_observations.sum()),
                "n_eligible_sections": int(grouped.n_eligible_tests.gt(0).sum()),
                "n_eligible_tests": int(grouped.n_eligible_tests.sum()),
                "status": "ok" if grouped.n_eligible_tests.gt(0).any() else "non_estimable",
                "inference_level": "descriptive_coverage_only",
                "valid_for_publication_inference": False,
            }
        )
    audit = {
        "schema_version": "spatial_organization_v1",
        "scientific_validation": "NOT_EVALUATED",
        "review_required": True,
        "inference_level": "exploratory_within_section",
        "valid_for_publication_inference": False,
        "feature_provenance": dict(feature_provenance),
        "feature_provenance_status": "declared_not_verified",
        "features": list(features),
        "section_key": section_key,
        "sample_key": sample_key,
        "unit_key": unit_key,
        "spatial_key": spatial_key,
        "coordinate_unit": coordinate_unit,
        "coordinate_frame": "Each sample/section must be one registered coordinate frame; local fields require separate section IDs.",
        "graph": {
            "method": graph["method"],
            "n_neigh": int(graph["n_neigh"]) if graph["n_neigh"] is not None else None,
            "radius": float(graph["radius"]) if graph["radius"] is not None else None,
        },
        "graph_weights": "binary_undirected_union_no_self_loops",
        "edge_table_scope": "original_geometry_graph_before_feature_missingness",
        "isolate_policy": "retain",
        "missing_policy": missing_policy,
        "missing_graph_policy": "induced_subgraph_no_rebuild",
        "min_observations": int(min_observations),
        "max_missing_fraction": float(max_missing_fraction),
        "mode": mode,
        "n_permutations": int(n_permutations),
        "random_state": int(random_state),
        "alternative": alternative,
        "null_model": "Feature values are exchangeable over all retained observations within each section, including isolates and disconnected components; assumption not verified.",
        "permutation_seed_policy": "Same declared seed reset for each section/feature; no cross-section permutation.",
        "multiplicity": {
            "method": "BH",
            "scope": "all_finite_section_by_feature_pvalues_in_task",
            "n_declared": len(table),
            "n_tested": int(table.pval.notna().sum()),
            "n_non_estimable": int((~table.eligible).sum()),
        },
        "n_observations": adata.n_obs,
        "n_sections": len(section_table),
        "n_samples": int(metadata["sample"].nunique()),
        "n_units": len(unit_rows),
        "status_counts": {
            str(key): int(count) for key, count in table.status.value_counts().items()
        },
        "reason_counts": {
            str(key): int(count) for key, count in table.reason.dropna().value_counts().items()
        },
        "claim_boundary": [
            "Within-section exploratory organization of prespecified obs features only.",
            "Multiple sections or fields are not independent patients; unit output is descriptive coverage only.",
            "No patient-level comparison or P-value combination, niche discovery, direct contact, signalling or causal inference.",
            "A nonsignificant result does not establish absence of spatial organization.",
            "Feature definitions, coordinate registration and within-section exchangeability require independent review.",
        ],
    }
    return {
        "table": table,
        "sections": section_table,
        "units": pd.DataFrame(unit_rows),
        "edges": pd.DataFrame(edges, columns=_EDGE_COLUMNS),
        "audit": audit,
    }
