"""Native cluster-versus-rest marker evidence; scores are not probabilities.

Inspired by marker AUROC/detection annotation in HNOCA (He et al., 2024).
This is an independently implemented evidence backend, not a reproduction of
either paper's complete Snapseed workflow. Only one feature is densified at a
time. The comparison population is explicit, including during refinement.
"""

from __future__ import annotations

import hashlib
import json

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import rankdata

from ...utils import sanitize_for_hdf5
from .expression import resolve_annotation_expression


def marker_auroc_evidence(
    adata,
    cluster_key,
    manager,
    *,
    layer,
    use_raw,
    min_overlap,
    min_confidence,
    min_score_margin,
    min_marker_coverage,
    min_detection,
    min_auc,
    marker_summary,
    sample_col,
    parent_key,
    candidate_parents,
    key_added,
    consensus=False,
    min_support_fraction=0.5,
    negative_penalty=0.25,
):
    """Return cluster candidates and retain gene/candidate/sample evidence in uns."""
    if marker_summary not in {"max", "mean"}:
        raise ValueError("marker_summary must be 'max' or 'mean'")
    for name, value in {
        "min_confidence": min_confidence,
        "min_score_margin": min_score_margin,
        "min_marker_coverage": min_marker_coverage,
        "min_detection": min_detection,
        "min_auc": min_auc,
        "min_support_fraction": min_support_fraction,
        "negative_penalty": negative_penalty,
    }.items():
        if not np.isfinite(value) or not 0 <= value <= 1:
            raise ValueError(f"{name} must be finite and between 0 and 1")
    if min_overlap < 1:
        raise ValueError("min_overlap must be >= 1")
    for key in [cluster_key, sample_col, parent_key]:
        if key is not None and (key not in adata.obs or adata.obs[key].isna().any()):
            raise ValueError(f"Missing or incomplete observation column: {key}")
    if bool(parent_key) != (candidate_parents is not None):
        raise ValueError("parent_key and candidate_parents must be supplied together")
    expression = resolve_annotation_expression(adata, layer=layer, use_raw=use_raw)
    groups = adata.obs[cluster_key].astype(str).to_numpy()
    parents = adata.obs[parent_key].astype(str).to_numpy() if parent_key else None
    samples = adata.obs[sample_col].astype(str).to_numpy() if sample_col else None
    if parents is not None:
        if adata.obs.groupby(cluster_key, observed=True)[parent_key].nunique().gt(1).any():
            raise ValueError("Each cluster must have exactly one parent lineage")
        missing = set(manager.CELLS) - set(candidate_parents)
        if missing:
            raise ValueError(f"Missing candidate parent definitions: {sorted(missing)}")

    # Keep original marker sets for coverage and provenance; never intersect the manager in place.
    definitions = {
        str(label): {
            "positive": list(dict.fromkeys(cell.markers)),
            "negative": list(dict.fromkeys(cell.negative_markers)),
        }
        for label, cell in manager.CELLS.items()
    }
    original_definitions = definitions
    names = expression.var_names
    if not manager.case_sensitive:
        folded = names.str.upper()
        if folded.has_duplicates:
            raise ValueError("Ambiguous feature IDs under case-insensitive marker matching")
        lookup = dict(zip(folded, names))
        definitions = {
            label: {
                role: list(dict.fromkeys(lookup.get(g.upper(), g) for g in genes))
                for role, genes in entry.items()
            }
            for label, entry in definitions.items()
        }
    features = sorted(
        {g for item in definitions.values() for gs in item.values() for g in gs if g in names}
    )
    X = expression.X.tocsc() if sparse.issparse(expression.X) else expression.X
    gene_rows, sample_rows = [], []
    unique_groups = list(pd.unique(groups))

    def metrics(values, inside):
        n_in, n_out = int(inside.sum()), int((~inside).sum())
        if not n_in or not n_out:
            return np.nan, np.nan, np.nan, np.nan
        ranks = rankdata(values, method="average")
        auc = (ranks[inside].sum() - n_in * (n_in + 1) / 2) / (n_in * n_out)
        return (
            float(auc),
            float((values[inside] > 0).mean()),
            float((values[~inside] > 0).mean()),
            float(values[inside].mean() - values[~inside].mean()),
        )

    for gene in features:
        column = X[:, names.get_loc(gene)]
        values = column.toarray().ravel() if sparse.issparse(column) else np.asarray(column).ravel()
        for cluster in unique_groups:
            inside = groups == cluster
            parent = str(parents[inside][0]) if parent_key else "all"
            background = parents == parent if parent_key else np.ones(adata.n_obs, dtype=bool)
            auc, pct_in, pct_out, delta = metrics(values[background], inside[background])
            gene_rows.append(
                {
                    "cluster": cluster,
                    "gene": gene,
                    "parent": parent,
                    "auroc": auc,
                    "pct_in": pct_in,
                    "pct_out": pct_out,
                    "delta_pct": pct_in - pct_out,
                    "mean_log1p_difference": delta,
                    "n_in": int(inside.sum()),
                    "n_out": int((background & ~inside).sum()),
                }
            )
            if samples is not None:
                for sample in pd.unique(samples[inside]):
                    selected = background & (samples == sample)
                    a, pi, po, _ = metrics(values[selected], inside[selected])
                    sample_rows.append(
                        {
                            "cluster": cluster,
                            "gene": gene,
                            "sample": str(sample),
                            "parent": parent,
                            "auroc": a,
                            "pct_in": pi,
                            "pct_out": po,
                            "n_in": int((selected & inside).sum()),
                            "n_out": int((selected & ~inside).sum()),
                        }
                    )
    gene_table = pd.DataFrame(
        gene_rows,
        columns=[
            "cluster",
            "gene",
            "parent",
            "auroc",
            "pct_in",
            "pct_out",
            "delta_pct",
            "mean_log1p_difference",
            "n_in",
            "n_out",
        ],
    )
    sample_table = pd.DataFrame(
        sample_rows,
        columns=[
            "cluster",
            "gene",
            "sample",
            "parent",
            "auroc",
            "pct_in",
            "pct_out",
            "n_in",
            "n_out",
        ],
    )
    candidates, winners = [], []
    invalid = {"Unknown", "Ambiguous", "Mixed", "Not_applicable", "nan", "None", ""}
    for cluster in unique_groups:
        table = gene_table[gene_table.cluster == cluster].set_index("gene")
        inside = groups == cluster
        parent = str(parents[inside][0]) if parent_key else "all"
        current = []
        for label, definition in definitions.items():
            allowed = not parent_key or (
                parent not in invalid and candidate_parents[label] == parent
            )
            present = [g for g in definition["positive"] if g in table.index]
            positive = table.loc[present]
            supporting = positive.index[
                (positive.auroc > min_auc)
                & (positive.pct_in >= min_detection)
                & (positive.delta_pct > 0)
            ].tolist()
            neg = table.loc[[g for g in definition["negative"] if g in table.index]]
            conflicts = neg.index[
                (neg.auroc > min_auc) & (neg.pct_in >= min_detection) & (neg.delta_pct > 0)
            ].tolist()
            coverage = len(present) / max(1, len(definition["positive"]))
            auc = positive.auroc.agg(marker_summary) if len(positive) else np.nan
            detection = positive.pct_in.agg(marker_summary) if len(positive) else np.nan
            score = (
                float((auc + detection) / 2) if pd.notna(auc) and pd.notna(detection) else np.nan
            )
            support_fraction = len(supporting) / max(1, len(definition["positive"]))
            positive_score, negative_score = np.nan, np.nan
            if consensus:
                # Missing/uninformative genes contribute zero, rather than
                # letting one shared marker stand in for a complete signature.
                # Neither score nor eligibility depends on competing labels.
                positive_score = float(
                    ((2 * positive.auroc - 1).clip(0, 1) * positive.pct_in).fillna(0).sum()
                    / max(1, len(definition["positive"]))
                )
                negative_score = float(
                    ((2 * neg.auroc - 1).clip(0, 1) * neg.pct_in).fillna(0).sum()
                    / max(1, len(definition["negative"]))
                )
                score = max(0.0, positive_score - negative_penalty * negative_score)
            reason = "eligible"
            if not allowed:
                reason = "parent_not_supported"
            elif not len(positive) or positive.auroc.isna().all():
                reason = "no_comparable_marker_evidence"
            elif coverage < min_marker_coverage:
                reason = "low_marker_coverage"
            elif len(supporting) < min_overlap:
                reason = "insufficient_supporting_markers"
            elif consensus and support_fraction < min_support_fraction:
                reason = "insufficient_support_fraction"
            elif conflicts and not consensus:
                reason = "negative_marker_conflict"
            elif score < min_confidence:
                reason = "below_score_threshold"
            row = {
                "cluster": cluster,
                "candidate_label": label,
                "parent": parent,
                "score": score,
                "auroc": auc,
                "detection": detection,
                "marker_coverage": coverage,
                "n_present_markers": len(present),
                "n_expected_markers": len(definition["positive"]),
                "n_supporting_markers": len(supporting),
                "support_fraction": support_fraction,
                "positive_evidence_score": positive_score,
                "negative_evidence_score": negative_score,
                "matched_markers": ", ".join(supporting),
                "missing_markers": ", ".join(g for g in definition["positive"] if g not in present),
                "negative_markers_hit": ", ".join(conflicts),
                "n_negative_hits": len(conflicts),
                "eligible": reason == "eligible",
                "reason": reason,
                "evidence_family": "marker",
            }
            candidates.append(row)
            current.append(row)
        ranked = sorted(
            [r for r in current if r["eligible"]], key=lambda r: (-r["score"], r["candidate_label"])
        )
        winner = ranked[0] if ranked else None
        second = ranked[1] if len(ranked) > 1 else None
        margin = (
            winner["score"] - second["score"] if second else (winner["score"] if winner else np.nan)
        )
        accepted = (
            winner is not None
            and margin >= min_score_margin
            and (second is None or not np.isclose(margin, 0))
        )
        # Retain the best rejected candidate for inspection without turning it into a label.
        best = winner or next(
            iter(
                sorted([r for r in current if np.isfinite(r["score"])], key=lambda r: -r["score"])
            ),
            {},
        )
        row = {
            "cluster": cluster,
            "n_cells": int(inside.sum()),
            "marker_label": winner["candidate_label"] if accepted else "Unknown",
            "marker_confidence": winner["score"] if accepted else 0.0,
            "marker_score": best.get("score", np.nan),
            "marker_score_margin": margin,
            "marker_coverage": best.get("marker_coverage", 0.0),
            "marker_overlap": best.get("n_supporting_markers", 0),
            "matched_markers": best.get("matched_markers", ""),
            "negative_markers_hit": best.get("negative_markers_hit", ""),
            "n_negative_hits": best.get("n_negative_hits", 0),
            "runner_up_marker_label": second["candidate_label"] if second else "",
            "runner_up_marker_confidence": second["score"] if second else np.nan,
            "marker_decision": "supported_candidate"
            if accepted
            else ("ambiguous_margin" if winner else "insufficient_evidence"),
            "evidence_family": "marker",
            "confidence_basis": "uncalibrated_auroc_consensus_score"
            if consensus else "uncalibrated_auroc_detection_score",
            "parent": parent,
            "needs_review": True,
        }
        if samples is not None:
            counts = pd.Series(samples[inside]).value_counts()
            row.update(
                n_samples=int(len(counts)),
                dominant_sample_fraction=float(counts.iloc[0] / inside.sum()),
            )
        winners.append(row)
    result = pd.DataFrame(winners)
    ns = adata.uns.setdefault("sclucid", {}).setdefault("analysis", {}).setdefault("annotation", {})
    ns[key_added] = sanitize_for_hdf5(result)
    ns[f"{key_added}_marker_table"] = sanitize_for_hdf5(gene_table)
    ns[f"{key_added}_candidates"] = sanitize_for_hdf5(pd.DataFrame(candidates))
    ns[f"{key_added}_sample_markers"] = sanitize_for_hdf5(sample_table)
    ns[f"{key_added}_params"] = sanitize_for_hdf5(
        {
            "method": "auroc_consensus" if consensus else "auroc_detection",
            "implementation_version": 1,
            "case_sensitive": manager.case_sensitive,
            "layer": layer,
            "use_raw": use_raw,
            "expression_semantics": "caller_supplied_nonnegative_log1p",
            "cluster_key": cluster_key,
            "parent_key": parent_key,
            "candidate_parents": candidate_parents or {},
            "sample_col": sample_col,
            "marker_summary": marker_summary,
            "min_overlap": min_overlap,
            "min_confidence": min_confidence,
            "min_score_margin": min_score_margin,
            "min_marker_coverage": min_marker_coverage,
            "min_detection": min_detection,
            "min_auc": min_auc,
            "min_support_fraction": min_support_fraction if consensus else 0.0,
            "negative_penalty": negative_penalty if consensus else 0.0,
            "support_fraction_denominator": "expected_positive_markers",
            "score_formula": "max(0, mean_expected_positive(clip(2*auroc-1,0,1)*pct_in) - negative_penalty*mean_expected_negative(clip(2*auroc-1,0,1)*pct_in)); missing=0"
            if consensus else "(aggregated_auroc + aggregated_detection) / 2",
            "negative_marker_policy": "bounded_soft_penalty" if consensus else "any_hit_veto",
            "marker_sha256": hashlib.sha256(
                json.dumps(original_definitions, sort_keys=True).encode()
            ).hexdigest(),
            "evidence_family": "marker",
            "score_is_probability": False,
        }
    )
    return result
