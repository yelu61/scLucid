"""Explicit, identity-preserving access to the installed R Slingshot backend."""

from __future__ import annotations

import json
from collections.abc import Mapping
from copy import deepcopy
from numbers import Integral, Real
from pathlib import Path

import numpy as np
import pandas as pd

from ...utils._table_io import write_table


def slingshot_parameters() -> dict:
    """Return the complete bridge defaults; 100 curve points avoid size-dependent defaults.

    These are explicit algorithm choices, not parameters selected for accuracy.
    Only hard cluster labels, the native Slingshot distance, and spline smoothing
    are supported. No sampling/clinical time is supplied to the backend.
    """
    return {
        "dist.method": "slingshot",
        "use.median": False,
        "omega": False,
        "omega_scale": 1.5,
        "shrink": True,
        "extend": "y",
        "reweight": True,
        "reassign": True,
        "thresh": 0.001,
        "maxit": 15,
        "stretch": 2.0,
        "approx_points": 100,
        "smoother": "smooth.spline",
        "shrink.method": "cosine",
        "allow.breaks": True,
        "df": 5.0,
        "tol": 0.0001,
    }


def _real(value, name, *, minimum=0, maximum=None, strict_minimum=False):
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, Real) or not np.isfinite(value):
        raise ValueError(f"{name} must be a finite real number")
    if (
        value < minimum
        or (strict_minimum and value == minimum)
        or (maximum is not None and value > maximum)
    ):
        raise ValueError(f"{name} is outside its supported range")
    return float(value)


def _integer(value, name, minimum=0):
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, Integral) or value < minimum:
        raise ValueError(f"{name} must be an integer >= {minimum}")
    return int(value)


def validate_slingshot_config(config) -> dict:
    """Reject partial, unknown or inactive options; return JSON-safe validated values."""
    if not isinstance(config, Mapping) or set(config) != set(slingshot_parameters()):
        raise ValueError("Slingshot config must contain exactly the declared algorithm parameters")
    result = dict(config)
    for name in ("use.median", "reweight", "reassign", "allow.breaks"):
        if not isinstance(result[name], (bool, np.bool_)):
            raise ValueError(f"config {name} must be boolean")
        result[name] = bool(result[name])
    for name in ("omega", "shrink"):
        value = result[name]
        result[name] = (
            bool(value)
            if isinstance(value, (bool, np.bool_))
            else _real(value, name, maximum=1 if name == "shrink" else None)
        )
    for name in ("omega_scale", "thresh", "tol"):
        result[name] = _real(result[name], name, strict_minimum=True)
    result["stretch"] = _real(result["stretch"], "stretch")
    result["df"] = _real(result["df"], "df", minimum=1, strict_minimum=True)
    result["maxit"] = _integer(result["maxit"], "maxit", 1)
    result["approx_points"] = _integer(result["approx_points"], "approx_points", 2)
    for name, allowed in {
        "dist.method": {"slingshot"},
        "smoother": {"smooth.spline"},
        "extend": {"y", "n", "pc1"},
        "shrink.method": {
            "cosine",
            "gaussian",
            "epanechnikov",
            "rectangular",
            "triangular",
            "biweight",
            "optcosine",
            "tricube",
            "density",
        },
    }.items():
        if not isinstance(result[name], str) or result[name] not in allowed:
            raise ValueError(f"Unsupported config {name}: {result[name]!r}")
    return result


def _labels(values, name, *, unique=False):
    labels, typed, seen, seen_tokens = [], [], {}, {}
    for value in values:
        if (
            not isinstance(value, (str, Real))
            or isinstance(value, (bool, np.bool_))
            or pd.isna(value)
            or not str(value).strip()
            or (not isinstance(value, str) and not np.isfinite(value))
        ):
            raise ValueError(f"{name} must contain complete scalar identifiers")
        text = str(value)
        token = ("text" if isinstance(value, str) else "number", value)
        if (text in seen and (seen[text] != token or unique)) or (
            token in seen_tokens and (seen_tokens[token] != text or unique)
        ):
            raise ValueError(f"{name} contains duplicate or colliding identifiers")
        seen[text] = token
        seen_tokens[token] = text
        labels.append(text)
        typed.append(token)
    if not labels and unique:
        raise ValueError(f"{name} must not be empty")
    return labels, typed


def _owned_frame(frame):
    copied = frame.copy(deep=True)
    for position, dtype in enumerate(frame.dtypes):
        if pd.api.types.is_object_dtype(dtype):
            copied.isetitem(
                position,
                pd.Series(
                    [deepcopy(value) for value in frame.iloc[:, position]],
                    index=frame.index,
                    dtype=object,
                ),
            )
    copied.attrs = deepcopy(frame.attrs)
    return copied


def run_slingshot_trajectory(
    embedding,
    metadata,
    *,
    cell_id,
    coordinate_columns,
    cluster_key,
    sample_key,
    unit_key,
    root_region_cells,
    start_cluster,
    end_clusters,
    representation_provenance,
    cluster_provenance,
    root_provenance,
    population_provenance,
    config,
    random_state,
    output_dir,
    rscript="Rscript",
    timeout=600,
):
    """Fit Slingshot to explicit coordinates and hard labels, preserving all lineages.

    Both inputs require a unique cell_id column and exactly the same typed IDs
    with the same textual representation. Numerical aliases such as 1/1.0 or
    0.0/-0.0 cannot identify different cells, samples, units or clusters.
    Metadata is reordered by those identities. All sample/unit/cluster assignments
    must be complete, and one sample can belong to only one unit. This is a joint
    geometry fit, not independent-unit inference or a clinical model.

    The nonempty root region must be a subset of the explicitly chosen start
    cluster. Slingshot constrains that cluster, not individual root cells; both
    sets and this distinction are retained. Missing/automatic roots are rejected.
    No lineage is removed or averaged, and zero-membership pseudotimes stay NA.
    Native convergence is unknown because the backend does not expose its status.
    """
    config = validate_slingshot_config(config)
    random_state = _integer(random_state, "random_state")
    if random_state > np.iinfo(np.int32).max:
        raise ValueError("random_state must fit R's integer seed range")
    fields = [cell_id, cluster_key, sample_key, unit_key]
    if any(not isinstance(value, str) or not value.strip() for value in fields) or len(
        set(fields)
    ) != len(fields):
        raise ValueError(
            "cell_id/cluster_key/sample_key/unit_key must be distinct explicit field names"
        )
    if (
        not isinstance(coordinate_columns, (list, tuple))
        or not coordinate_columns
        or any(not isinstance(value, str) or not value.strip() for value in coordinate_columns)
        or len(set(coordinate_columns)) != len(coordinate_columns)
        or cell_id in coordinate_columns
        or set(coordinate_columns) & {"cell_id", "lineage", "curve_order", "stored_point_index"}
    ):
        raise ValueError("coordinate_columns must be unique explicit coordinate field names")
    for frame, name, required in (
        (embedding, "embedding", [cell_id, *coordinate_columns]),
        (metadata, "metadata", fields),
    ):
        if (
            not isinstance(frame, pd.DataFrame)
            or not frame.columns.is_unique
            or set(required) - set(frame)
        ):
            raise ValueError(f"{name} requires unique columns and all declared fields")
    ids, typed_ids = _labels(embedding[cell_id], "embedding cell IDs", unique=True)
    metadata_ids, typed_metadata = _labels(metadata[cell_id], "metadata cell IDs", unique=True)
    if len(ids) < 3 or dict(zip(typed_ids, ids)) != dict(zip(typed_metadata, metadata_ids)):
        raise ValueError(
            "At least three cells and exact embedding/metadata cell identities are required"
        )
    positions = {value: i for i, value in enumerate(typed_metadata)}
    cells = _owned_frame(metadata.iloc[[positions[value] for value in typed_ids]]).reset_index(
        drop=True
    )
    coords = embedding.loc[:, coordinate_columns]
    for name in coordinate_columns:
        vector = coords[name].to_numpy()
        if vector.dtype.kind not in "iuf" or not np.isfinite(vector).all():
            raise ValueError("Coordinates must contain finite real numeric values")
    clusters, typed_clusters = _labels(cells[cluster_key], "cluster labels")
    samples, _ = _labels(cells[sample_key], "sample IDs")
    units, _ = _labels(cells[unit_key], "unit IDs")
    if "-1" in clusters:
        raise ValueError("The reserved Slingshot -1 unassigned cluster label is unsupported")
    if (
        pd.DataFrame({"sample": samples, "unit": units})
        .groupby("sample")
        .unit.nunique()
        .gt(1)
        .any()
    ):
        raise ValueError("Each sample must map to exactly one independent unit")
    root_label, root_token = _labels([start_cluster], "start_cluster", unique=True)
    if root_token[0] not in typed_clusters or root_label[0] not in clusters:
        raise ValueError("start_cluster must exist in the declared hard labels")
    if not isinstance(end_clusters, list):
        raise ValueError("end_clusters must be an explicit list, which may be empty")
    end_labels, end_tokens = _labels(end_clusters, "end_clusters", unique=bool(end_clusters))
    if (
        set(end_tokens) - set(typed_clusters)
        or set(end_labels) - set(clusters)
        or root_token[0] in end_tokens
    ):
        raise ValueError("end_clusters must exist and differ from the start cluster")
    if not isinstance(root_region_cells, (list, tuple)):
        raise ValueError("root_region_cells must be an explicit nonempty cell list")
    roots, root_ids = _labels(root_region_cells, "root_region_cells", unique=True)
    start_cells = [identifier for identifier, label in zip(ids, clusters) if label == root_label[0]]
    if set(root_ids) - set(typed_ids) or set(roots) - set(start_cells):
        raise ValueError("root_region_cells must be a complete subset of start_cluster cells")
    provenance = dict(
        representation=representation_provenance,
        clusters=cluster_provenance,
        root=root_provenance,
        population=population_provenance,
    )
    if any(not isinstance(value, str) or not value.strip() for value in provenance.values()):
        raise ValueError(
            "Every representation/cluster/root/population provenance must be nonempty text"
        )
    canonical = dict(
        cell_id=ids,
        sample=samples,
        unit=units,
        cluster=clusters,
        root_region_selected=[value in set(roots) for value in ids],
    )
    canonical_sources = dict(cell_id=cell_id, sample=sample_key, unit=unit_key, cluster=cluster_key)
    for name, values in canonical.items():
        if name in cells and name != canonical_sources.get(name):
            existing = cells[name].tolist()
            if existing != values:
                raise ValueError(
                    f"Existing metadata column {name!r} conflicts with the declared source"
                )
        cells[name] = values
    result_embedding = pd.DataFrame({"cell_id": ids})
    for name in coordinate_columns:
        result_embedding[name] = coords[name].to_numpy(copy=True)
    native_ids = [f"cell_{i:08d}" for i in range(len(ids))]
    native_to_cell = dict(zip(native_ids, ids))
    cluster_names = list(dict.fromkeys(clusters))
    cluster_to_native = {name: f"cluster_{i:06d}" for i, name in enumerate(cluster_names)}
    native_to_cluster = {value: key for key, value in cluster_to_native.items()}
    parameters = {
        "method": "slingshot",
        "config": config,
        "random_state": random_state,
        "native_start_cluster": cluster_to_native[root_label[0]],
        "native_end_clusters": [cluster_to_native[value] for value in end_labels],
        "coordinate_columns": list(coordinate_columns),
        "cell_id": cell_id,
        "cluster_key": cluster_key,
        "sample_key": sample_key,
        "unit_key": unit_key,
        "root_region_cells": roots,
        "start_cluster": root_label[0],
        "end_clusters": end_labels,
        "provenance": provenance,
        "provenance_verified": False,
        "times": None,
        "reducedDim": None,
    }

    def prepare(run_dir):
        inputs = run_dir / "inputs"
        matrix = pd.DataFrame(
            coords.to_numpy(copy=True), columns=[f"d{i}" for i in range(len(coordinate_columns))]
        )
        matrix.insert(0, "cell_id", native_ids)
        matrix.to_csv(inputs / "embedding.csv", index=False)
        pd.DataFrame(
            {"cell_id": native_ids, "cluster": [cluster_to_native[value] for value in clusters]}
        ).to_csv(inputs / "metadata.csv", index=False)
        write_table(inputs / "source_metadata.json", cells)
        write_table(inputs / "source_embedding.json", result_embedding)
        (inputs / "id_map.json").write_text(
            json.dumps(
                {"cells": native_to_cell, "clusters": native_to_cluster},
                ensure_ascii=False,
                indent=2,
            ),
            encoding="utf-8",
        )

    def collect(run_dir):
        native = run_dir / "native"
        state = json.loads((native / "audit.json").read_text(encoding="utf-8"))
        if state.get("all_starts_explicit") is not True or set(state["actual_start_clusters"]) != {
            parameters["native_start_cluster"]
        }:
            raise ValueError("Backend selected an undeclared automatic start cluster")
        tables = {
            name: pd.read_csv(native / f"{name}.csv")
            for name in ("cell_lineage", "lineage_paths", "curve_geometry", "mst_edges")
        }
        long = tables["cell_lineage"]
        paths = tables["lineage_paths"]
        lineage_ids = list(dict.fromkeys(paths.lineage))
        if not lineage_ids:
            raise ValueError("Backend returned no lineage paths")
        expected = {(identifier, lineage) for identifier in native_ids for lineage in lineage_ids}
        if (
            long.duplicated(["cell_id", "lineage"]).any()
            or set(zip(long.cell_id, long.lineage)) != expected
        ):
            raise ValueError("Backend did not return the complete cell by lineage rectangle")
        weights = long.curve_weight.to_numpy()
        pseudotime = long.pseudotime.to_numpy()
        if (
            not np.isfinite(weights).all()
            or (weights < 0).any()
            or (weights > 1).any()
            or np.isinf(pseudotime).any()
            or not np.array_equal(np.isnan(pseudotime), weights == 0)
            or not np.array_equal(long.native_membership.to_numpy(), weights > 0)
            or not np.array_equal(long.pseudotime_defined.to_numpy(), np.isfinite(pseudotime))
        ):
            raise ValueError("Backend weights, membership and missing pseudotime disagree")
        long["cell_id"] = long.cell_id.map(native_to_cell)
        if long.cell_id.isna().any() or set(paths.cluster) - set(native_to_cluster):
            raise ValueError("Backend returned unknown cell or cluster identities")
        paths["cluster"] = paths.cluster.map(native_to_cluster)
        edges = tables["mst_edges"]
        for name in ("source_cluster", "target_cluster"):
            if set(edges[name]) - set(native_to_cluster):
                raise ValueError("Backend returned an unknown MST cluster")
            edges[name] = edges[name].map(native_to_cluster)
        geometry = tables["curve_geometry"]
        geometry.rename(
            columns={f"d{i}": name for i, name in enumerate(coordinate_columns)}, inplace=True
        )
        if not np.isfinite(geometry.loc[:, coordinate_columns].to_numpy()).all():
            raise ValueError("Backend curve geometry is nonfinite")
        coverage_input = long.merge(
            cells[["cell_id", "sample", "unit"]], on="cell_id", how="left", validate="many_to_one"
        )
        coverage = (
            coverage_input.groupby(["sample", "unit", "lineage"], sort=False)
            .agg(
                n_cells=("cell_id", "size"),
                n_defined_pseudotime=("pseudotime_defined", "sum"),
                n_native_membership=("native_membership", "sum"),
            )
            .reset_index()
        )
        coverage["n_not_assigned"] = coverage.n_cells - coverage.n_native_membership
        coverage["status"] = np.select(
            [
                coverage.n_defined_pseudotime.eq(coverage.n_cells),
                coverage.n_defined_pseudotime.eq(0),
            ],
            ["measured", "unassigned"],
            default="partial",
        )
        coverage.attrs = {
            "denominator": "All input cells within each sample/unit, repeated for every actual lineage",
            "shared_membership": "Cells shared by lineages are retained in each lineage and are not independent replicates",
            "inference_level": "descriptive_lineage_coverage",
            "scientific_validation": "NOT_EVALUATED",
        }
        audit = {
            "method": "slingshot",
            "parameters": deepcopy(parameters),
            "root_region_cells": roots,
            "start_cluster": root_label[0],
            "start_cluster_cells": start_cells,
            "root_constraint": "Native start_cluster constraint; selected root cells are provenance, not per-cell zero-distance constraints",
            "root_region_equals_start_cluster": set(roots) == set(start_cells),
            "actual_start_clusters": [
                native_to_cluster[value] for value in state["actual_start_clusters"]
            ],
            "actual_end_clusters": [
                native_to_cluster[value] for value in state["actual_end_clusters"]
            ],
            "native_parameters": state["native_parameters"],
            "n_cells": len(ids),
            "n_samples": len(set(samples)),
            "n_units": len(set(units)),
            "n_lineages": len(lineage_ids),
            "n_cell_lineage_rows": len(long),
            "n_pseudotime_defined": int(np.isfinite(pseudotime).sum()),
            "n_pseudotime_na": int(np.isnan(pseudotime).sum()),
            "n_cells_with_no_membership": int(
                long.groupby("cell_id").native_membership.sum().eq(0).sum()
            ),
            "n_cells_with_multiple_memberships": int(
                long.groupby("cell_id").native_membership.sum().gt(1).sum()
            ),
            "convergence_status": "not_exposed_by_backend",
            "iterations_performed": None,
            "has_converged": None,
            "weight_semantics": "Native non-normalized curve membership weights; not branch probabilities",
            "missing_policy": "Zero-membership pseudotime remains NA; no projection or scalar average replaces it",
            "provenance": provenance,
            "provenance_verified": False,
            "inference_level": "exploratory_embedding_trajectory",
            "scientific_validation": "NOT_EVALUATED",
            "valid_for_publication_inference": False,
            "claim_boundary": "Shared coordinate geometry with supplied clusters/root/end constraints; not verified lineage, elapsed time, independent-unit or treatment inference",
        }
        return {
            "cells": cells,
            "embedding": result_embedding,
            **tables,
            "coverage": coverage,
            "audit": audit,
        }

    from ._runtime import execute_trajectory

    return execute_trajectory(
        method="slingshot",
        parameters=parameters,
        output_dir=output_dir,
        rscript=rscript,
        packages=["slingshot", "jsonlite", "igraph", "Matrix"],
        script=Path(__file__).with_suffix(".R"),
        prepare=prepare,
        collect=collect,
        timeout=timeout,
    )
