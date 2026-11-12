"""Parent-restricted marker refinement with conservative coarse-label fallback."""

from __future__ import annotations

import math
import pandas as pd

from ...utils import sanitize_for_hdf5
from .expression import resolve_annotation_expression, validate_annotation_cluster_ids


def hierarchical_marker_evidence(
    adata, cluster_key, manager, scorer, *, layer, use_raw, method, options
):
    """Walk the marker tree; compare only sibling candidates in each parent population.

    Cell states/programs/tumor evidence never enter the identity tree. Leaves
    lacking a comparable cluster retain their last supported ancestor. No obs
    labels are applied by this function.
    """
    validate_annotation_cluster_ids(adata, cluster_key)
    # Within-parent contrasts are weaker than broad lineage contrasts. Keep
    # their optional thresholds explicit and recorded at every scoring stage.
    stage_options = dict(options)
    refinement_options = {}
    for key in ("min_confidence", "min_score_margin"):
        value = stage_options.pop(f"refinement_{key}", None)
        if value is not None:
            if not math.isfinite(value) or not 0 <= value <= 1:
                raise ValueError(f"refinement_{key} must be finite and between 0 and 1")
            refinement_options[key] = value
    expression = resolve_annotation_expression(adata, layer=layer, use_raw=use_raw)
    cells = {
        name: cell
        for name, cell in manager.CELLS.items()
        if cell.markers
        and cell.metadata.get("kind", "cell_type") == "cell_type"
        and cell.metadata.get("use_for_global_annotation", True)
    }
    children = {}
    for name, cell in cells.items():
        ancestor = cell.parent
        seen = {name}
        while ancestor is not None and ancestor.name not in cells:
            if ancestor.name in seen:
                raise ValueError("Cycle in marker hierarchy")
            seen.add(ancestor.name)
            ancestor = ancestor.parent
        parent = ancestor.name if ancestor else None
        if parent == name:
            raise ValueError("Cycle in marker hierarchy")
        children.setdefault(parent, []).append(name)
    parents = {child: parent for parent, names in children.items() for child in names}
    for name in cells:
        seen = set()
        current = name
        while current is not None:
            if current in seen:
                raise ValueError("Cycle in marker hierarchy")
            seen.add(current)
            current = parents.get(current)
    groups = expression.obs[cluster_key].astype(str)
    records = {
        cluster: {
            "cluster": cluster,
            "n_cells": int((groups == cluster).sum()),
            "marker_label": "Unknown",
            "marker_confidence": 0.0,
            "lineage_label": "Unknown",
            "lineage_confidence": float("nan"),
            "subtype_confidence": float("nan"),
            "subtype_label": "Unknown",
            "annotation_path": "",
            "refinement_status": "no_supported_root",
            "needs_review": True,
            "evidence_family": "marker",
        }
        for cluster in groups.unique()
    }
    queue = [(None, list(records), ())]
    tables = {suffix: [] for suffix in ["marker_table", "candidates", "sample_markers"]}
    stages = []
    stage_params = {}
    while queue:
        parent, clusters, path = queue.pop(0)
        labels = children.get(parent, [])
        if not labels or not clusters:
            continue
        if parent is not None and parent in path[:-1]:
            raise ValueError("Cycle in marker hierarchy")
        # No within-parent comparison exists: retain a coarse label, not a
        # forced subtype from comparison against unrelated lineages.
        if len(clusters) < 2:
            for cluster in clusters:
                records[cluster]["refinement_status"] = "no_within_parent_comparator"
            continue
        selected = expression[groups.isin(clusters)].copy()
        subset_manager = manager.select_cells(labels, include_children=False)
        result = scorer(
            selected,
            cluster_key,
            subset_manager,
            method=method,
            use_raw=False,
            layer=None,
            key_added="hierarchy_stage",
            **(stage_options | (refinement_options if parent is not None else {})),
        )
        result = result.copy()
        result["comparison_parent"] = parent or "all"
        result["depth"] = len(path)
        stages.append(result)
        ns = selected.uns["sclucid"]["analysis"]["annotation"]
        stage_params[str(len(stages) - 1)] = {
            "comparison_parent": parent or "all",
            "depth": len(path),
            "scorer": ns.get("hierarchy_stage_params", {}),
        }
        for suffix in tables:
            table = ns.get(f"hierarchy_stage_{suffix}")
            if isinstance(table, pd.DataFrame) and not table.empty:
                table = table.copy()
                table["comparison_parent"] = parent or "all"
                table["depth"] = len(path)
                tables[suffix].append(table)
        accepted = {}
        for row in result.to_dict("records"):
            cluster, label = row["cluster"], row["marker_label"]
            if label == "Unknown":
                records[cluster]["refinement_status"] = (
                    "retained_parent" if parent else "no_supported_root"
                )
                continue
            previous_lineage = records[cluster]["lineage_label"]
            records[cluster].update(row)
            records[cluster]["lineage_label"] = (
                label
                if parent is None or cells[label].metadata.get("granularity") == "lineage"
                else previous_lineage
            )
            if records[cluster]["lineage_label"] != previous_lineage:
                records[cluster]["lineage_confidence"] = row["marker_confidence"]
            records[cluster]["subtype_label"] = (
                label if label != records[cluster]["lineage_label"] else "Unknown"
            )
            records[cluster]["subtype_confidence"] = (
                row["marker_confidence"]
                if records[cluster]["subtype_label"] != "Unknown"
                else float("nan")
            )
            records[cluster]["annotation_path"] = " > ".join((*path, label))
            records[cluster]["refinement_status"] = "supported_candidate"
            accepted.setdefault(label, []).append(cluster)
        for label, assigned in accepted.items():
            queue.append((label, assigned, (*path, label)))
    result = pd.DataFrame(records.values())
    # Source score is an evidence score, including after coarse-label fallback.
    result["confidence_basis"] = "uncalibrated_hierarchical_marker_score"
    ns = adata.uns.setdefault("sclucid", {}).setdefault("analysis", {}).setdefault("annotation", {})
    ns["hierarchical_marker_evidence"] = sanitize_for_hdf5(result)
    ns["hierarchical_marker_stages"] = sanitize_for_hdf5(
        pd.concat(stages, ignore_index=True) if stages else pd.DataFrame()
    )
    for suffix, frames in tables.items():
        ns[f"hierarchical_marker_{suffix}"] = sanitize_for_hdf5(
            pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
        )
    ns["hierarchical_marker_params"] = sanitize_for_hdf5(
        {
            "method": method,
            "layer": layer,
            "use_raw": use_raw,
            "comparison": "cluster_vs_other_clusters_in_same_parent",
            "tree": {name: children.get(name, []) for name in cells},
            "roots": children.get(None, []),
            "options": options,
            "stages": stage_params,
            "score_is_probability": False,
        }
    )
    return result
