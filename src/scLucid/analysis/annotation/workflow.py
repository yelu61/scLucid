"""High-level annotation workflows and quality evaluation."""

from __future__ import annotations

import logging
from importlib.metadata import version
from pathlib import Path
from typing import Any, Dict, Optional, Union

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from anndata import AnnData

from ...utils import Manager, get_marker_manager, sanitize_for_hdf5
from ..config import AnnotationConfig
from ..scoring import score_by_gene_sets
from .cluster import annotate_clusters
from .expression import resolve_annotation_expression
from .reference import (
    _build_celltypist_cluster_mapping,
    _combine_marker_and_celltypist_mappings,
    _get_celltypist_label_series,
    run_celltypist,
)
from .scoring import score_cell_types
from .utils import (
    _build_modular_annotation_label,
    _collect_state_signatures,
    _label_matches_target_lineage,
    _map_compartments,
    _rename_score_columns_for_manager,
    _resolve_annotation_manager,
    _state_applies_to_cell,
)

log = logging.getLogger(__name__)


def _collect_marker_score_evidence(
    adata: AnnData,
    cluster_key: str,
    annotation_key: str,
    score_columns: Optional[list[str]] = None,
) -> Dict[str, Dict[str, Any]]:
    """Summarize marker-score evidence per cluster when score columns exist."""
    score_cols = [col for col in (score_columns or []) if col in adata.obs]
    if (
        not score_cols
        or cluster_key not in adata.obs.columns
        or annotation_key not in adata.obs.columns
    ):
        return {}

    means = adata.obs.groupby(cluster_key)[score_cols].mean()
    evidence: Dict[str, Dict[str, Any]] = {}
    for cluster in means.index:
        cluster_str = str(cluster)
        assigned_labels = adata.obs.loc[
            adata.obs[cluster_key].astype(str) == cluster_str, annotation_key
        ].astype(str)
        if assigned_labels.empty:
            continue
        assigned_label = assigned_labels.value_counts().index[0]
        assigned_score_col = f"{assigned_label}_score"
        row = means.loc[cluster]

        top_score_col = row.idxmax()
        top_label = top_score_col[:-6] if top_score_col.endswith("_score") else top_score_col
        top_score = float(row[top_score_col])
        assigned_score = (
            float(row[assigned_score_col]) if assigned_score_col in row.index else np.nan
        )

        if assigned_score_col in row.index:
            best_other = row.drop(labels=[assigned_score_col], errors="ignore").max()
            best_other = float(best_other) if pd.notna(best_other) else 0.0
            margin = assigned_score - best_other
            confidence = np.nan  # Uncalibrated marker scores are not probabilities.
        else:
            margin = np.nan
            confidence = np.nan

        evidence[cluster_str] = {
            "assigned_label": assigned_label,
            "top_marker_label": top_label,
            "top_marker_score": top_score,
            "assigned_marker_score": assigned_score,
            "marker_margin": float(margin) if pd.notna(margin) else np.nan,
            "marker_confidence": float(confidence) if pd.notna(confidence) else np.nan,
        }
    return evidence


def _build_annotation_evidence_summary(
    adata: AnnData,
    cluster_key: str,
    annotation_key: str,
    *,
    params: Optional[Dict[str, Any]] = None,
) -> pd.DataFrame:
    """Build a unified cluster-level evidence summary for annotation outputs."""
    if cluster_key not in adata.obs.columns:
        raise KeyError(f"'{cluster_key}' not found in adata.obs.")
    if annotation_key not in adata.obs.columns:
        raise KeyError(f"'{annotation_key}' not found in adata.obs.")

    cluster_series = adata.obs[cluster_key].astype(str)
    annotation_series = adata.obs[annotation_key].astype(str)
    marker_columns = sorted({
        column
        for item in (params or {}).get("annotation_evidence", {}).values()
        for column in item.get("score_columns", [])
    })
    marker_evidence = _collect_marker_score_evidence(
        adata, cluster_key, annotation_key, marker_columns
    )

    celltypist_mapping: Dict[str, str] = {}
    celltypist_stats: Dict[str, Dict[str, float]] = {}
    if (
        "celltypist_majority_voting" in adata.obs.columns
        or "celltypist_predicted_labels" in adata.obs.columns
    ):
        try:
            celltypist_mapping, celltypist_stats = _build_celltypist_cluster_mapping(
                adata,
                cluster_key,
                min_confidence=0.0,
            )
        except Exception:
            celltypist_mapping, celltypist_stats = {}, {}

    hybrid_audit = {}
    if params is not None:
        hybrid_audit = {str(k): v for k, v in params.get("hybrid_audit", {}).items()}

    rows = []
    for cluster in sorted(cluster_series.unique(), key=str):
        mask = cluster_series == str(cluster)
        cluster_labels = annotation_series.loc[mask]
        label_counts = cluster_labels.value_counts()
        assigned_label = str(label_counts.index[0]) if not label_counts.empty else "Unknown"
        label_purity = (
            float(label_counts.iloc[0] / max(1, label_counts.sum()))
            if not label_counts.empty
            else 0.0
        )

        cluster_marker = marker_evidence.get(str(cluster), {})
        celltypist_label = celltypist_mapping.get(str(cluster), "Unknown")
        ct_stats = celltypist_stats.get(str(cluster), {})
        ct_mean_conf = float(ct_stats.get("mean_conf_score", np.nan))
        ct_majority_fraction = float(ct_stats.get("majority_fraction", np.nan))
        ct_agreement = (
            float(celltypist_label == assigned_label) if celltypist_label != "Unknown" else np.nan
        )

        # Purity is deterministic after cluster-wide label assignment and is
        # not annotation accuracy. Preserve source metrics without averaging
        # them into a synthetic probability.
        marker_conf = np.nan
        annotation_confidence = np.nan
        evidence_sources = []
        if pd.notna(cluster_marker.get("assigned_marker_score", np.nan)):
            evidence_sources.append("marker_scores")
        if pd.notna(ct_mean_conf) or pd.notna(ct_majority_fraction):
            evidence_sources.append("celltypist")

        hybrid_info = hybrid_audit.get(str(cluster), {})
        rows.append(
            {
                "cluster": str(cluster),
                "assigned_label": assigned_label,
                "n_cells": int(mask.sum()),
                "label_purity": label_purity,
                "marker_label": cluster_marker.get("top_marker_label"),
                "assigned_marker_score": cluster_marker.get("assigned_marker_score"),
                "marker_margin": cluster_marker.get("marker_margin"),
                "marker_confidence": marker_conf,
                "celltypist_label": None if celltypist_label == "Unknown" else celltypist_label,
                "celltypist_mean_confidence": ct_mean_conf,
                "celltypist_majority_fraction": ct_majority_fraction,
                "celltypist_agreement": ct_agreement,
                "hybrid_decision": hybrid_info.get("decision"),
                "annotation_confidence": annotation_confidence,
                "annotation_confidence_reason": "uncalibrated_sources_reported_separately",
                "evidence_sources": ",".join(evidence_sources),
            }
        )

    return pd.DataFrame(rows)


def _store_annotation_evidence_summary(
    adata: AnnData,
    cluster_key: str,
    annotation_key: str,
    *,
    params: Optional[Dict[str, Any]] = None,
) -> pd.DataFrame:
    """Persist source metrics; legacy aggregate confidence is uncalibrated/NaN."""
    summary_df = _build_annotation_evidence_summary(
        adata,
        cluster_key,
        annotation_key,
        params=params,
    )
    annotation_ns = (
        adata.uns.setdefault("sclucid", {}).setdefault("analysis", {}).setdefault("annotation", {})
    )
    annotation_ns[f"{annotation_key}_evidence"] = sanitize_for_hdf5(summary_df)
    annotation_ns[f"{annotation_key}_evidence_params"] = sanitize_for_hdf5(
        {
            "cluster_key": cluster_key,
            "annotation_key": annotation_key,
            "n_clusters": int(summary_df.shape[0]),
            "columns": summary_df.columns.tolist(),
            "confidence_semantics": "source_specific_scores_not_annotation_probability",
        }
    )

    cluster_conf_map = summary_df.set_index("cluster")["annotation_confidence"].to_dict()
    adata.obs[f"{annotation_key}_cluster_confidence"] = (
        adata.obs[cluster_key].astype(str).map(cluster_conf_map).astype(float)
    )
    if (params or {}).get("method") != "celltypist":
        adata.obs[f"{annotation_key}_confidence"] = adata.obs[
            f"{annotation_key}_cluster_confidence"
        ]
    return summary_df


def _resolve_subtype_parents(
    manager: Manager,
    parent_names: set[str],
    *,
    explicit_map: Optional[Dict[str, str]],
    target_lineage: Optional[str],
) -> Dict[str, str]:
    """Resolve original marker ancestry before restricting a Manager.

    An explicit map is authoritative. Otherwise use parent_lineage metadata
    or the nearest ancestor matching an exact parent label. Only an otherwise
    unscoped custom file may inherit an explicit target_lineage; known metadata
    or ancestry must never be overridden by that convenience.
    """
    resolved = {}
    for name, cell in manager.CELLS.items():
        if explicit_map is not None:
            parent = explicit_map.get(name)
        elif "parent_lineage" in cell.metadata:
            parent = cell.metadata["parent_lineage"]
        else:
            ancestor = cell.parent
            parent = None
            while ancestor is not None:
                if ancestor.name in parent_names:
                    parent = ancestor.name
                    break
                ancestor = ancestor.parent
            if parent is None and cell.parent is None and name not in parent_names:
                parent = target_lineage
        if isinstance(parent, str) and parent in parent_names and name != parent:
            resolved[name] = parent
    return resolved


def run_lineage_state_annotation(
    adata: AnnData,
    config: AnnotationConfig,
) -> AnnData:
    """
    Hierarchical annotation workflow:
    lineage -> optional subtype -> optional state/program -> modular display label.

    Subtypes require an explicit subtype_parent_map, parent_lineage metadata,
    or matching marker ancestry. A custom file without parent metadata may be
    scoped by an exact target_lineage; other unresolved candidates are excluded.
    """
    use_raw = config.use_raw
    expression = resolve_annotation_expression(
        adata, layer=config.expression_layer, use_raw=use_raw
    )
    annotation_ns = (
        adata.uns.setdefault("sclucid", {}).setdefault("analysis", {}).setdefault("annotation", {})
    )

    lineage_mgr = _resolve_annotation_manager(
        species=config.marker_species,
        tissue=config.marker_tissue,
        marker_config=config.lineage_marker_config,
        view="lineage_annotation",
    )
    lineage_mgr.intersect_with(expression)

    if config.run_scoring:
        adata = score_cell_types(
            adata,
            marker_config=lineage_mgr,
            use_raw=use_raw,
            layer=config.expression_layer,
            score_name_suffix="_score",
        )

    adata = annotate_clusters(
        adata,
        cluster_key=config.cluster_key,
        marker_config=lineage_mgr,
        method=config.marker_method,
        key_added=config.lineage_key,
        min_score=config.min_confidence,
        min_score_margin=config.min_score_margin,
        layer=config.expression_layer,
        use_raw=use_raw,
        plot=False,
    )
    _rename_score_columns_for_manager(adata, lineage_mgr, "_lineage_module")

    subtype_values = pd.Series("Not_applicable", index=adata.obs_names, dtype="object")
    lineage_labels = adata.obs[config.lineage_key].astype(str)
    target_mask = _label_matches_target_lineage(
        adata.obs[config.lineage_key], config.target_lineage
    ) & ~lineage_labels.isin(["Unknown", "Not_applicable", "nan", ""])


    if config.subtype_marker_config:
        subtype_mgr = _resolve_annotation_manager(
            species=config.marker_species,
            tissue=config.marker_tissue,
            marker_config=config.subtype_marker_config,
            view="subtype_annotation",
        )
        subtype_parents = _resolve_subtype_parents(
            subtype_mgr, set(lineage_mgr.CELLS),
            explicit_map=config.subtype_parent_map,
            target_lineage=config.target_lineage,
        )
        subtype_mgr.intersect_with(expression)
        subtype_values.loc[target_mask] = "Unknown"
        parent_audit = {}
        for name in subtype_mgr.CELLS:
            column = f"{name}_subtype_module"
            if column in adata.obs:
                adata.obs[column] = np.nan
        # Each accepted parent supplies its own comparison background, even
        # when no single target_lineage was requested.
        for parent in lineage_labels.loc[target_mask].unique():
            parent_mask = target_mask & lineage_labels.eq(parent)
            candidate_names = [
                name for name, mapped_parent in subtype_parents.items()
                if mapped_parent == parent and subtype_mgr.CELLS[name].markers
            ]
            candidate_mgr = subtype_mgr.select_cells(candidate_names, include_children=False)
            if not candidate_names:
                parent_audit[str(parent)] = {
                    "reason": "no_eligible_subtypes",
                    "n_cells": int(parent_mask.sum()),
                    "candidate_names": [],
                }
                continue
            subset = AnnData(
                X=expression[parent_mask.to_numpy()].X,
                obs=adata.obs.loc[parent_mask].copy(),
                var=expression.var.copy(),
            )
            n_clusters = subset.obs[config.cluster_key].nunique()
            if n_clusters < 2:
                parent_audit[str(parent)] = {
                    "reason": "no_within_parent_comparison",
                    "n_cells": subset.n_obs,
                    "n_clusters": n_clusters,
                }
                continue
            if config.run_scoring:
                subset = score_cell_types(
                    subset, marker_config=candidate_mgr, use_raw=False, layer=None,
                    score_name_suffix="_score",
                )
            subset = annotate_clusters(
                subset, cluster_key=config.cluster_key, marker_config=candidate_mgr,
                method=config.marker_method, key_added=config.subtype_key,
                min_score=config.min_confidence, min_score_margin=config.min_score_margin,
                use_raw=False, layer=None, plot=False,
            )
            subtype_values.loc[parent_mask] = subset.obs[config.subtype_key].astype(str)
            _rename_score_columns_for_manager(subset, candidate_mgr, "_subtype_module")
            for name in candidate_mgr.CELLS:
                column = f"{name}_subtype_module"
                if column in subset.obs:
                    if column not in adata.obs:
                        adata.obs[column] = np.nan
                    adata.obs.loc[parent_mask, column] = subset.obs[column]
            parent_audit[str(parent)] = subset.uns["sclucid"]["analysis"]["annotation"].get(
                f"{config.subtype_key}_params", {}
            )
        annotation_ns[f"{config.subtype_key}_resolved_parent_map"] = sanitize_for_hdf5(subtype_parents)
        annotation_ns[f"{config.subtype_key}_parent_evidence"] = sanitize_for_hdf5(parent_audit)
    adata.obs[config.subtype_key] = pd.Categorical(subtype_values)

    state_values = pd.Series("Not_applicable", index=adata.obs_names, dtype="object")
    state_confidence = pd.Series(np.nan, index=adata.obs_names, dtype=float)
    signatures, state_metadata = _collect_state_signatures(config)

    if signatures:
        adata = score_by_gene_sets(
            adata,
            signatures,
            use_raw=use_raw,
            layer=config.expression_layer,
            score_name_suffix=config.state_score_suffix,
            preserve_missing=True,
            min_genes_required=1,
        )
        state_score_cols = [
            f"{name}{config.state_score_suffix}"
            for name in signatures
            if f"{name}{config.state_score_suffix}" in adata.obs.columns
        ]
        if state_score_cols:
            state_score_df = adata.obs[state_score_cols].copy()
            lineage_labels = adata.obs[config.lineage_key].astype(str)
            subtype_labels = adata.obs[config.subtype_key].astype(str)

            scoped_score_df = state_score_df.copy()
            for state_name in signatures:
                score_col = f"{state_name}{config.state_score_suffix}"
                if score_col not in scoped_score_df.columns:
                    continue
                allowed_mask = [
                    _state_applies_to_cell(
                        state_metadata.get(state_name),
                        lineage_label=lin,
                        subtype_label=sub,
                    )
                    for lin, sub in zip(lineage_labels, subtype_labels)
                ]
                scoped_score_df.loc[
                    ~pd.Series(allowed_mask, index=scoped_score_df.index), score_col
                ] = -np.inf

            winner_cols = scoped_score_df.idxmax(axis=1)
            state_values = winner_cols.str.replace(config.state_score_suffix, "", regex=False)

            top1 = scoped_score_df.max(axis=1)
            top2 = scoped_score_df.apply(
                lambda row: (
                    row.replace(-np.inf, np.nan).nlargest(2).iloc[-1]
                    if row.replace(-np.inf, np.nan).dropna().shape[0] > 1
                    else row.replace(-np.inf, np.nan).fillna(0).iloc[0]
                ),
                axis=1,
            )
            state_confidence = (top1 - top2).astype(float)
            valid_top_state = top1.replace(-np.inf, np.nan).notna() & (
                top1.astype(float) >= float(config.min_state_score)
            )
            state_values = state_values.where(valid_top_state, "Not_applicable")
            state_confidence = state_confidence.where(valid_top_state, np.nan)
            state_values = state_values.where(target_mask, "Not_applicable")
            state_confidence = state_confidence.where(target_mask, np.nan)

    adata.obs[config.state_key] = pd.Categorical(state_values)
    adata.obs[f"{config.state_key}_confidence"] = state_confidence

    if config.nomenclature_style == "modular":
        final_labels = _build_modular_annotation_label(
            adata.obs[config.lineage_key],
            adata.obs[config.subtype_key],
            adata.obs[config.state_key],
        )
    else:
        final_labels = adata.obs[config.subtype_key].astype(str)
        final_labels = final_labels.where(
            ~final_labels.isin(["Unknown", "Not_applicable"]),
            adata.obs[config.lineage_key].astype(str),
        )

    adata.obs[config.key_added] = pd.Categorical(final_labels)
    adata.obs[config.annotation_basis_key] = pd.Categorical(
        np.where(
            adata.obs[config.state_key].astype(str).isin(["Unknown", "Not_applicable"]),
            "lineage+subtype",
            "lineage+subtype+state",
        )
    )

    annotation_ns[f"{config.key_added}_hierarchical_params"] = sanitize_for_hdf5(
        {
            "cluster_key": config.cluster_key,
            "expression_layer": config.expression_layer,
            "use_raw": config.use_raw,
            "subtype_comparison": "within_accepted_parent",
            "lineage_key": config.lineage_key,
            "subtype_key": config.subtype_key,
            "state_key": config.state_key,
            "target_lineage": config.target_lineage,
            "lineage_marker_config": config.lineage_marker_config,
            "subtype_marker_config": config.subtype_marker_config,
            "subtype_parent_map": config.subtype_parent_map,
            "marker_states": config.marker_states,
            "state_marker_config": config.state_marker_config,
            "state_signature_names": config.state_signature_names,
            "state_signature_categories": config.state_signature_categories,
            "nomenclature_style": config.nomenclature_style,
        }
    )
    annotation_ns[f"{config.key_added}_state_signatures"] = sanitize_for_hdf5(
        {name: len(genes) for name, genes in signatures.items()}
    )
    annotation_ns[f"{config.key_added}_state_metadata"] = sanitize_for_hdf5(state_metadata)

    return adata


def evaluate_annotation(
    adata: AnnData,
    cluster_key: str,
    annotation_key: str,
    marker_config: Union[str, Manager],
    plot: bool = True,
    save_path: Optional[str] = None,
) -> pd.DataFrame:
    """
    Evaluate annotation quality: marker coverage, specificity, confidence.

    Enhancements:
    - Guard against empty DE results or missing columns.
    - Stable plotting and parameter trace saved to .uns.
    """
    if isinstance(marker_config, str):
        mgr = Manager(marker_config)
    elif isinstance(marker_config, Manager):
        mgr = marker_config
    else:
        raise TypeError("marker_config must be a file path or Manager instance.")
    if not mgr.CELLS:
        log.warning("Marker manager has no cell types. Evaluation may be uninformative.")

    # Ensure cluster_key exists/categorical
    if cluster_key not in adata.obs.columns:
        raise KeyError(f"'{cluster_key}' not found in adata.obs.")
    if not pd.api.types.is_categorical_dtype(adata.obs[cluster_key]):
        adata.obs[cluster_key] = adata.obs[cluster_key].astype("category")

    mgr.intersect_with(adata)
    sc.tl.rank_genes_groups(
        adata,
        groupby=cluster_key,
        method="wilcoxon",
        key_added=f"rank_genes_{cluster_key}",
    )
    results = []

    categories = list(adata.obs[cluster_key].cat.categories)
    for cluster in categories:
        de_genes = sc.get.rank_genes_groups_df(
            adata, key=f"rank_genes_{cluster_key}", group=cluster
        )
        if de_genes.empty or "pvals_adj" not in de_genes.columns or "names" not in de_genes.columns:
            log.warning(f"No DE genes or required columns missing for cluster '{cluster}'.")
            continue
        sig_genes = set(de_genes.loc[de_genes["pvals_adj"] < 0.05, "names"].astype(str))
        sig_gene_by_upper = {gene.upper(): gene for gene in sig_genes}

        # Determine assigned type
        cluster_mask = adata.obs[cluster_key] == cluster
        if not cluster_mask.any() or annotation_key not in adata.obs.columns:
            continue
        assigned_series = adata.obs.loc[cluster_mask, annotation_key].astype(str)
        if assigned_series.empty:
            continue
        assigned_type = assigned_series.value_counts().index[0]
        if assigned_type == "Unknown" or assigned_type not in mgr.CELLS:
            continue

        expected_markers = {str(marker).upper() for marker in mgr[assigned_type].markers}
        found_marker_keys = set(sig_gene_by_upper) & expected_markers
        found_markers = {sig_gene_by_upper[key] for key in found_marker_keys}
        marker_coverage = len(found_markers) / len(expected_markers) if expected_markers else 0.0

        all_other_markers = {
            str(m).upper() for t, c in mgr.CELLS.items() if t != assigned_type for m in c.markers
        }
        exclusive_markers = expected_markers - all_other_markers
        found_exclusive_keys = found_marker_keys & exclusive_markers
        found_exclusive_markers = {sig_gene_by_upper[key] for key in found_exclusive_keys}
        if exclusive_markers:
            specificity = len(found_exclusive_markers) / len(exclusive_markers)
            specificity_reason = "exclusive_marker_support"
            specificity_for_confidence = specificity
        else:
            specificity = np.nan
            specificity_reason = "no_exclusive_markers_available"
            specificity_for_confidence = 0.5

        confidence = 0.6 * marker_coverage + 0.4 * specificity_for_confidence
        results.append(
            {
                "cluster": cluster,
                "cell_type": assigned_type,
                "marker_coverage": marker_coverage,
                "marker_specificity": specificity,
                "marker_specificity_reason": specificity_reason,
                "annotation_confidence": confidence,
                "found_markers": ", ".join(sorted(found_markers)) if found_markers else "",
                "exclusive_found_markers": (
                    ", ".join(sorted(found_exclusive_markers)) if found_exclusive_markers else ""
                ),
                "expected_markers": len(expected_markers),
                "detected_markers": len(found_markers),
                "exclusive_expected_markers": len(exclusive_markers),
                "exclusive_detected_markers": len(found_exclusive_markers),
            }
        )

    results_df = pd.DataFrame(results)
    if plot:
        if not results_df.empty:
            results_df = results_df.sort_values("annotation_confidence")
            plt.figure(figsize=(12, 8))
            plt.barh(
                results_df["cluster"].astype(str) + " (" + results_df["cell_type"] + ")",
                results_df["annotation_confidence"],
                color="skyblue",
            )
            plt.xlabel("Annotation Confidence Score")
            plt.ylabel("Cluster (Cell Type)")
            plt.title("Annotation Confidence by Cluster")
            plt.xlim(0, 1.0)
            plt.tight_layout()
            if save_path:
                plt.savefig(f"{save_path}_confidence.png", dpi=300)
            plt.show()
        else:
            log.info("No evaluation results to plot (empty results).")

    adata.uns.setdefault("sclucid", {}).setdefault("analysis", {}).setdefault("annotation", {})
    adata.uns["sclucid"]["analysis"]["annotation"][f"{annotation_key}_evaluation"] = results_df
    # Save params
    eval_params = sanitize_for_hdf5(
        {
            "cluster_key": cluster_key,
            "annotation_key": annotation_key,
            "scanpy_version": version("scanpy"),
            "n_types_in_manager": len(getattr(mgr, "CELLS", {})),
        }
    )
    adata.uns["sclucid"]["analysis"]["annotation"][
        f"{annotation_key}_evaluation_params"
    ] = eval_params
    return results_df


def run_annotation(
    adata: AnnData,
    config: AnnotationConfig,
) -> AnnData:
    """
    Full annotation workflow: scoring -> auto annotation -> results in .obs/.uns.
    """
    if config.final_method == "hierarchical":
        adata = run_lineage_state_annotation(adata, config)
        _store_annotation_evidence_summary(
            adata,
            config.cluster_key,
            config.key_added,
            params=(
                adata.uns.get("sclucid", {})
                .get("analysis", {})
                .get("annotation", {})
                .get(f"{config.key_added}_hierarchical_params", {})
            ),
        )
        adata.obs["cell_compartment"] = _map_compartments(
            adata.obs[config.key_added],
            compartment_map=config.compartment_map,
        )
        adata.uns.setdefault("sclucid", {}).setdefault("analysis", {}).setdefault("annotation", {})
        adata.uns["sclucid"]["analysis"]["annotation"]["workflow_config"] = sanitize_for_hdf5(
            config.to_dict()
        )
        return adata

    use_raw = config.use_raw
    expression = resolve_annotation_expression(
        adata, layer=config.expression_layer, use_raw=use_raw
    )
    if config.lineage_marker_config is not None:
        mgr = Manager(config.lineage_marker_config, case_sensitive=True)
    else:
        mgr = get_marker_manager(
            species=config.marker_species,
            tissue=config.marker_tissue,
            states=config.marker_states,
        )
    mgr.intersect_with(expression)

    if config.run_celltypist or config.final_method in {"celltypist", "hybrid"}:
        celltypist_kwargs = {"model": config.celltypist_model}
        if config.celltypist_model == "auto":
            celltypist_kwargs["tissue"] = config.marker_tissue
        adata = run_celltypist(adata, **celltypist_kwargs)

    if config.run_scoring and config.final_method != "celltypist":
        # Use only the explicitly configured expression source.
        adata = score_cell_types(
            adata, marker_config=mgr, use_raw=use_raw, layer=config.expression_layer
        )

    params_for_summary: Dict[str, Any] = {}
    if config.final_method in {"max_score", "enrichment", "combined"}:
        adata = annotate_clusters(
            adata,
            cluster_key=config.cluster_key,
            marker_config=mgr,
            method=config.final_method,
            key_added=config.key_added,
            min_score=config.min_confidence,
            min_score_margin=config.min_score_margin,
            layer=config.expression_layer,
            use_raw=use_raw,
            plot=config.plot,
        )
        params_for_summary = (
            adata.uns.get("sclucid", {})
            .get("analysis", {})
            .get("annotation", {})
            .get(f"{config.key_added}_params", {})
        )
    elif config.final_method == "celltypist":
        labels, confidences, label_key = _get_celltypist_label_series(adata)
        final_labels = labels.where(
            confidences >= config.celltypist_confidence_threshold, "Unknown"
        )
        adata.obs[config.key_added] = pd.Categorical(final_labels)
        adata.obs[f"{config.key_added}_confidence"] = confidences.astype(float)
        adata.uns.setdefault("sclucid", {}).setdefault("analysis", {}).setdefault("annotation", {})
        adata.uns["sclucid"]["analysis"]["annotation"][f"{config.key_added}_params"] = (
            sanitize_for_hdf5(
                {
                    "method": "celltypist",
                    "label_source": label_key,
                    "confidence_threshold": config.celltypist_confidence_threshold,
                }
            )
        )
        params_for_summary = (
            adata.uns.get("sclucid", {})
            .get("analysis", {})
            .get("annotation", {})
            .get(f"{config.key_added}_params", {})
        )
    elif config.final_method == "hybrid":
        marker_key = f"{config.key_added}_marker"
        adata = annotate_clusters(
            adata,
            cluster_key=config.cluster_key,
            marker_config=mgr,
            method=config.marker_method,
            key_added=marker_key,
            min_score=config.min_confidence,
            min_score_margin=config.min_score_margin,
            layer=config.expression_layer,
            use_raw=use_raw,
            plot=False,
        )
        marker_params = (
            adata.uns.get("sclucid", {})
            .get("analysis", {})
            .get("annotation", {})
            .get(f"{marker_key}_params", {})
        )
        marker_mapping = {str(k): str(v) for k, v in marker_params.get("mapping", {}).items()}
        celltypist_mapping, celltypist_stats = _build_celltypist_cluster_mapping(
            adata,
            config.cluster_key,
            min_confidence=config.celltypist_confidence_threshold,
        )
        final_mapping, hybrid_audit = _combine_marker_and_celltypist_mappings(
            marker_mapping,
            celltypist_mapping,
            celltypist_stats,
            min_celltypist_confidence=config.celltypist_confidence_threshold,
        )
        cluster_codes = adata.obs[config.cluster_key].astype(str)
        adata.obs[config.key_added] = pd.Categorical(
            cluster_codes.map(final_mapping).fillna("Unknown")
        )
        adata.uns.setdefault("sclucid", {}).setdefault("analysis", {}).setdefault("annotation", {})
        adata.uns["sclucid"]["analysis"]["annotation"][f"{config.key_added}_params"] = (
            sanitize_for_hdf5(
                {
                    "method": "hybrid",
                    "marker_method": config.marker_method,
                    "confidence_threshold": config.celltypist_confidence_threshold,
                    "mapping": final_mapping,
                    "hybrid_audit": hybrid_audit,
                }
            )
        )
        params_for_summary = (
            adata.uns.get("sclucid", {})
            .get("analysis", {})
            .get("annotation", {})
            .get(f"{config.key_added}_params", {})
        )
        if config.plot:
            if "X_umap" not in adata.obsm:
                sc.tl.umap(adata)
            sc.pl.umap(adata, color=[config.cluster_key, marker_key, config.key_added], wspace=0.4)
    else:
        raise ValueError(f"Unknown annotation method: {config.final_method}")

    _store_annotation_evidence_summary(
        adata,
        config.cluster_key,
        config.key_added,
        params=params_for_summary,
    )

    # Map annotated labels to broad compartments for tumor-aware analysis
    adata.obs["cell_compartment"] = _map_compartments(
        adata.obs[config.key_added],
        compartment_map=config.compartment_map,
    )

    if config.report and config.save_dir:
        from ..plotting import export_annotation_report

        report_path = Path(config.save_dir) / f"{config.key_added}_annotation_report.png"
        try:
            export_annotation_report(
                adata,
                annotation_key=config.key_added,
                cluster_key=config.cluster_key,
                save=str(report_path),
                export_formats=("png", "pdf"),
                write_sidecars=True,
                show=False,
            )
        except Exception as exc:
            log.warning(f"Failed to export annotation report: {exc}")

    adata.uns.setdefault("sclucid", {}).setdefault("analysis", {}).setdefault("annotation", {})
    adata.uns["sclucid"]["analysis"]["annotation"]["workflow_config"] = sanitize_for_hdf5(
        config.to_dict()
    )
    return adata
