"""Cluster-level marker annotation helpers."""

from __future__ import annotations

import logging
from copy import deepcopy
from importlib.metadata import version
from typing import Literal, Optional, Union

import numpy as np
import pandas as pd
import scanpy as sc
from anndata import AnnData
from scipy.stats import wilcoxon

from ...utils import Manager, sanitize_for_hdf5
from .expression import resolve_annotation_expression

log = logging.getLogger(__name__)


def _benjamini_hochberg(pvalues: pd.Series) -> pd.Series:
    """Apply Benjamini-Hochberg FDR correction to a Series of p-values."""
    p = pvalues.copy()
    n = len(p)
    if n == 0:
        return p
    sorted_idx = p.argsort().values
    sorted_p = p.iloc[sorted_idx].values
    adjusted = sorted_p * n / np.arange(1, n + 1)
    # enforce monotonicity from the bottom up
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    adjusted = np.clip(adjusted, 0.0, 1.0)
    fdr = pd.Series(np.nan, index=p.index)
    fdr.iloc[sorted_idx] = adjusted
    return fdr


def annotate_clusters(
    adata: AnnData,
    cluster_key: str,
    marker_config: Union[str, Manager],
    method: Literal["max_score", "enrichment", "combined"] = "max_score",
    use_raw: bool = False,
    key_added: Optional[str] = None,
    min_confidence: float = 0.3,
    confidence_key: Optional[str] = None,
    min_score: float = 0.1,
    significance_threshold: float = 0.05,
    min_score_margin: float = 0.0,
    n_genes: int = 100,
    score_weight: float = 0.6,
    enrichment_weight: float = 0.4,
    plot: bool = False,
    copy: bool = False,
    *,
    layer: Optional[str] = None,
) -> AnnData:
    """
    Assign cell type labels to clusters using various evidence.

    Enhancements:
    - Robust to missing score columns and non-categorical cluster keys.
    - Stable Unknown handling and category order preservation.
    - Parameter trace including scanpy version and marker stats.
    - Every backend requires positive evidence, ``min_score``, and a unique
      winner separated by ``min_score_margin`` in that backend's score units.
      Exact ties remain Unknown even when the margin threshold is zero.
    - ``layer=None, use_raw=False`` selects X explicitly. All paths validate
      the selected nonnegative expression source, including score-only annotation;
      callers with scaled X must select a log-normalized layer or raw explicitly.
    """
    if copy:
        adata = adata.copy()
    if key_added is None:
        key_added = f"{cluster_key}_annotated"

    if isinstance(marker_config, str):
        mgr = Manager(marker_config)
    elif isinstance(marker_config, Manager):
        mgr = deepcopy(marker_config)
    else:
        raise TypeError("marker_config must be a file path or Manager instance.")
    expression = resolve_annotation_expression(adata, layer=layer, use_raw=use_raw)
    mgr.intersect_with(expression)

    # Ensure categorical
    if cluster_key not in adata.obs.columns:
        raise KeyError(f"'{cluster_key}' not found in adata.obs.")
    if not isinstance(adata.obs[cluster_key].dtype, pd.CategoricalDtype):
        adata.obs[cluster_key] = adata.obs[cluster_key].astype("category")

    for name, value in (("min_score", min_score), ("min_score_margin", min_score_margin)):
        if not np.isfinite(value) or value < 0:
            raise ValueError(f"{name} must be finite and nonnegative.")
    if method == "combined" and (
        not np.isfinite([score_weight, enrichment_weight]).all()
        or min(score_weight, enrichment_weight) < 0
        or score_weight + enrichment_weight <= 0
    ):
        raise ValueError("Combined weights must be finite, nonnegative, and have a positive sum.")

    # Ignore unrelated programs and stale scores for types without retained markers.
    active_types = {name: cell for name, cell in mgr.CELLS.items() if cell.markers}
    score_cols = [f"{name}_score" for name in active_types if f"{name}_score" in adata.obs]
    categories = list(adata.obs[cluster_key].cat.categories)

    def select_candidate(scores, *, positive_support=None):
        finite_scores = {name: float(value) for name, value in scores.items() if np.isfinite(value)}
        details = {"candidate_scores": finite_scores, "assigned_label": "Unknown"}
        if not finite_scores:
            details["reason"] = "no_markers" if not active_types else "no_finite_scores"
            return "Unknown", details
        ranked = sorted(finite_scores, key=finite_scores.get, reverse=True)
        best = ranked[0]
        best_score = finite_scores[best]
        runner_up = finite_scores[ranked[1]] if len(ranked) > 1 else 0.0
        margin = best_score - runner_up
        details.update(
            candidate_label=best,
            best_score=best_score,
            runner_up_score=runner_up,
            margin=margin,
        )
        supported = positive_support is None or positive_support.get(best, False)
        if best_score <= 0 or not supported:
            reason = "no_positive_evidence"
        elif best_score < min_score:
            reason = "below_min_score"
        elif margin <= 0 or margin < min_score_margin:
            reason = "ambiguous_margin"
        else:
            reason = "accepted"
            details["assigned_label"] = best
        details["reason"] = reason
        return details["assigned_label"], details

    def score_means():
        if not score_cols and active_types:
            raise RuntimeError(
                "No active marker *_score columns found. Please run score_cell_types first."
            )
        return adata.obs.groupby(cluster_key, observed=False)[score_cols].mean()

    def rank_marker_genes():
        rgg_key = f"rank_genes_{cluster_key}"
        base_rgg_key = rgg_key
        counter = 1
        while rgg_key in adata.uns:
            rgg_key = f"{base_rgg_key}_{counter}"
            counter += 1
        expression.obs[cluster_key] = adata.obs[cluster_key].copy()
        sc.tl.rank_genes_groups(
            expression,
            groupby=cluster_key,
            method="wilcoxon",
            use_raw=False,
            key_added=rgg_key,
        )
        adata.uns[rgg_key] = expression.uns[rgg_key]
        return sc.get.rank_genes_groups_df(expression, group=None, key=rgg_key), rgg_key

    def enrichment_for_cluster(markers_df, cluster):
        cluster_markers = markers_df.loc[markers_df["group"].astype(str) == str(cluster)]
        # Ranked results may contain depleted/zero genes; these are not positive evidence.
        if "scores" in cluster_markers:
            cluster_markers = cluster_markers.loc[cluster_markers["scores"] > 0]
        elif "logfoldchanges" in cluster_markers:
            cluster_markers = cluster_markers.loc[cluster_markers["logfoldchanges"] > 0]
        genes = set(cluster_markers["names"].head(n_genes).astype(str))
        if not mgr.case_sensitive:
            genes = {gene.upper() for gene in genes}
        overlaps = {name: sorted(genes & set(cell.markers)) for name, cell in active_types.items()}
        scores = {
            name: len(overlaps[name]) / len(cell.markers) for name, cell in active_types.items()
        }
        return scores, overlaps

    mapping, annotation_evidence = {}, {}
    if method == "max_score":
        means = score_means()
        global_medians = adata.obs[score_cols].median()
        for cluster in categories:
            scores = {
                name: means.loc[cluster, f"{name}_score"]
                for name in active_types
                if f"{name}_score" in means
            }
            assigned, details = select_candidate(scores)
            cluster_scores = adata.obs.loc[adata.obs[cluster_key] == cluster, score_cols]
            pvals = {}
            for col in score_cols:
                values = cluster_scores[col].dropna()
                pvals[col] = 1.0
                if len(values) < 2:
                    continue
                try:
                    diff = values - global_medians[col]
                    if diff.nunique() > 1:
                        _, p = wilcoxon(diff, zero_method="zsplit", alternative="greater")
                        pvals[col] = float(p) if np.isfinite(p) else 1.0
                except ValueError:
                    pass
            fdr = _benjamini_hochberg(pd.Series(pvals, dtype=float))
            if assigned != "Unknown" and fdr[f"{assigned}_score"] > significance_threshold:
                assigned = "Unknown"
                details.update(assigned_label=assigned, reason="not_significant")
            details.update(pvalues=pvals, fdr=fdr.to_dict(), score_columns=score_cols)
            mapping[str(cluster)], annotation_evidence[str(cluster)] = assigned, details
    elif method in {"enrichment", "combined"}:
        means = score_means() if method == "combined" else None
        # With no usable markers, ranking cannot add evidence and may fail on tiny inputs.
        markers_df, rgg_key = rank_marker_genes() if active_types else (None, "")
        for cluster in categories:
            overlap_scores, overlaps = (
                enrichment_for_cluster(markers_df, cluster) if active_types else ({}, {})
            )
            scores = overlap_scores
            support = {name: value > 0 for name, value in overlap_scores.items()}
            raw_scores = {}
            if method == "combined":
                raw_scores = {
                    name: (
                        float(means.loc[cluster, f"{name}_score"])
                        if f"{name}_score" in means
                        else 0.0
                    )
                    for name in active_types
                }
                scores = {
                    name: score_weight * raw_scores[name] + enrichment_weight * overlap_scores[name]
                    for name in active_types
                }
                support = {
                    name: (score_weight > 0 and raw_scores[name] > 0)
                    or (enrichment_weight > 0 and overlap_scores[name] > 0)
                    for name in active_types
                }
            assigned, details = select_candidate(scores, positive_support=support)
            details.update(
                overlap_scores=overlap_scores,
                matched_markers=overlaps,
                rank_genes_key=rgg_key,
            )
            if method == "combined":
                details.update(marker_scores=raw_scores, score_columns=score_cols)
            mapping[str(cluster)], annotation_evidence[str(cluster)] = assigned, details
    else:
        raise ValueError(f"Unknown annotation method: {method}")

    # Assign labels
    cluster_codes = adata.obs[cluster_key].astype(str)
    assigned = cluster_codes.map(mapping)
    assigned = assigned.fillna("Unknown")
    adata.obs[key_added] = pd.Categorical(assigned)

    # Save and optional plot
    adata.uns.setdefault("sclucid", {}).setdefault("analysis", {}).setdefault("annotation", {})
    params_dict = sanitize_for_hdf5(
        {
            "method": method,
            "expression_source": "raw" if use_raw else (f"layers[{layer!r}]" if layer else "X"),
            "use_raw": use_raw,
            "layer": layer,
            "n_genes": n_genes,
            "min_score": min_score,
            "significance_threshold": significance_threshold,
            "min_score_margin": min_score_margin,
            "score_weight": score_weight,
            "enrichment_weight": enrichment_weight,
            "mapping": mapping,
            "scanpy_version": version("scanpy"),
            "n_markers": {k: len(v.markers) for k, v in getattr(mgr, "CELLS", {}).items()},
            "annotation_evidence": annotation_evidence,
            "max_score_evidence": annotation_evidence if method == "max_score" else {},
        }
    )
    adata.uns["sclucid"]["analysis"]["annotation"][f"{key_added}_params"] = params_dict
    if plot:
        if "X_umap" not in adata.obsm:
            sc.tl.umap(adata)
        sc.pl.umap(adata, color=[cluster_key, key_added], wspace=0.4)
    return adata
