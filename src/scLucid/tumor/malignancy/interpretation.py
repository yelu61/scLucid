"""Malignancy interpretation bridge for the analysis workflow.

This module keeps malignancy calls evidence-first: epithelial/tumor annotation,
tumor-context marker evidence, optional CNV burden, and optional malignancy
signature scores are combined into reviewable calls rather than treated as a
single ground truth label.
"""

from __future__ import annotations

import logging
import re
from collections.abc import Sequence
from numbers import Real

import numpy as np
import pandas as pd
from anndata import AnnData

from ...utils import Manager, get_marker_manager, sanitize_for_hdf5

__all__ = ["run_malignancy_interpretation", "apply_malignancy_review"]

log = logging.getLogger(__name__)


def apply_malignancy_review(
    adata: AnnData,
    review: pd.DataFrame,
    *,
    sample_key: str,
    cluster_key: str,
    key_added: str = "malignancy_status",
) -> pd.DataFrame:
    """Apply human-reviewed sample-by-cluster decisions, without classifying cells.

    Every observed sample/cluster needs exactly one row with ``status`` and a
    nonempty ``evidence_note``. Statuses are malignant, non_malignant, uncertain.
    Mixed groups should remain uncertain or be subclustered before review.
    Validation is atomic; biological truth remains the reviewer's responsibility.
    AnnData views are rejected to avoid implicit expression copies.
    """
    from ...analysis.annotation.manual_review import (
        _group_keys,
        _key,
        _stage_review_namespace,
        _validate_review_cells,
    )

    _validate_review_cells(adata)
    sample_key = _key(sample_key, "sample_key")
    cluster_key = _key(cluster_key, "cluster_key")
    key_added = _key(key_added, "key_added")
    keys = [sample_key, cluster_key]
    fields = ["status", "evidence_note"]
    outputs = [key_added, f"{key_added}_evidence"]
    if len(set(keys)) != len(keys) or set(keys) & (set(fields) | set(outputs)):
        raise ValueError("Sample, cluster, review and output keys must be distinct")
    if not isinstance(review, pd.DataFrame):
        raise TypeError("review must be a DataFrame")
    assignments = _group_keys(adata.obs, keys, "AnnData")
    normalized_keys = _group_keys(review, keys, "Review")
    if not set(fields).issubset(review):
        raise ValueError(f"Review requires complete columns: {[*keys, *fields]}")
    if not all(
        isinstance(value, str) and value.strip() for value in review[fields].to_numpy().ravel()
    ):
        raise ValueError("Review status and evidence_note must be nonempty strings")
    table = review[[*keys, *fields]].copy(deep=True)
    table[keys] = normalized_keys
    allowed = ["malignant", "non_malignant", "uncertain"]
    if not table["status"].isin(allowed).all():
        raise ValueError(f"Review status must be one of {allowed}")
    if table.duplicated(keys).any():
        raise ValueError("Duplicate sample/cluster decisions")
    if set(map(tuple, assignments.to_numpy())) != set(map(tuple, table[keys].to_numpy())):
        raise ValueError("Review must cover exactly the observed sample/cluster combinations")
    staged_uns, namespace = _stage_review_namespace(adata, ("sclucid", "tumor"))
    matched = assignments.merge(table, on=keys, how="left", validate="many_to_one", sort=False)
    updated = adata.obs.copy(deep=True)
    updated[key_added] = pd.Categorical(matched["status"].to_numpy(), categories=allowed)
    updated[f"{key_added}_evidence"] = matched["evidence_note"].to_numpy()
    namespace[f"{key_added}_review"] = {
        "source": "manual_review",
        "sample_key": sample_key,
        "cluster_key": cluster_key,
        "table": table.copy(),
        "claim_boundary": "Reviewed interpretation; not a validated classifier",
        "scientific_validation": "NOT_EVALUATED",
    }
    adata.obs = updated
    adata.uns = staged_uns
    return table


NORMAL_COMPARTMENT_TERMS = (
    "immune",
    "t cell",
    "b cell",
    "nk",
    "myeloid",
    "monocyte",
    "macrophage",
    "dendritic",
    "neutrophil",
    "mast",
    "plasma",
    "endothelial",
    "fibroblast",
    "stromal",
    "pericyte",
    "smooth muscle",
)

TUMOR_COMPARTMENT_TERMS = (
    "tumor",
    "malignant",
    "cancer",
    "carcinoma",
    "epithelial",
    "ductal",
    "squamous",
    "adenocarcinoma",
)


def run_malignancy_interpretation(
    adata: AnnData,
    *,
    annotation_key: str = "cell_type_auto",
    cluster_key: str | None = None,
    species: str = "human",
    cancer_type: str | None = None,
    marker_manager: Manager | None = None,
    layer: str | None = None,
    use_raw: bool = False,
    run_cnv: bool = False,
    cnv_score_key: str | None = None,
    cnv_key_added: str = "analysis_cnv",
    cnv_layer: str | None = None,
    reference_labels: Sequence[str] | None = None,
    run_malignancy_score: bool = True,
    malignancy_score_key: str = "analysis_malignancy",
    precomputed_signature_key: str | None = None,
    key_added: str = "malignancy_call",
    score_key: str = "malignancy_interpretation_score",
    threshold: float = 0.55,
    suspect_threshold: float = 0.35,
) -> pd.DataFrame:
    """Combine explicitly requested evidence into heuristic candidates for review.

    ``layer=None, use_raw=False`` selects X for marker/signature expression;
    a named layer or raw never falls back. Select nonnegative, unintegrated
    log1p-normalized expression with the intended gene universe. CNV generation
    independently selects raw counts from ``cnv_layer`` (None selects X).

    Existing CNV/signature scores are read only through ``cnv_score_key`` and
    ``precomputed_signature_key``. Run flags authorize generation when no
    external key is supplied. ``malignancy_score_key`` is solely an output name.
    Annotation and marker evidence are always requested. Any missing requested
    evidence leaves that cell's combined score NaN and call unresolved; weights
    are never redistributed to available evidence. Positive calls also require
    positive non-annotation evidence. All calls require human review and are
    neither validated malignancy labels nor calibrated probabilities.

    Return the group review table. Publish generated score columns, candidate
    columns and source audit metadata only after computation completes; backend
    intermediates remain isolated. Invalid explicit inputs raise before writes.
    """
    from ...analysis.annotation.expression import resolve_annotation_expression

    if adata.is_view:
        raise ValueError(
            "Malignancy interpretation cannot mutate an AnnData view; copy it explicitly first"
        )
    for name, flag in (
        ("use_raw", use_raw),
        ("run_cnv", run_cnv),
        ("run_malignancy_score", run_malignancy_score),
    ):
        if not isinstance(flag, (bool, np.bool_)):
            raise ValueError(f"{name} must be bool, not a truthy value")
    if not 0 <= suspect_threshold <= threshold <= 1:
        raise ValueError("thresholds must satisfy 0 <= suspect_threshold <= threshold <= 1")
    for name in (annotation_key, cluster_key):
        if name is not None and name not in adata.obs:
            raise KeyError(f"'{name}' not found in adata.obs.")
    for name in (annotation_key, cluster_key):
        if name is not None:
            labels = adata.obs[name]
            if labels.isna().any() or labels.astype(str).str.strip().eq("").any():
                raise ValueError(f"'{name}' must contain nonmissing, nonempty labels")
            if labels.nunique() != labels.astype(str).nunique():
                raise ValueError(f"'{name}' labels collide after string conversion")
    expression = resolve_annotation_expression(adata, layer=layer, use_raw=use_raw)
    expression_source = "raw" if use_raw else (f"layer:{layer}" if layer is not None else "X")
    cnv_requested = cnv_score_key is not None or run_cnv
    signature_requested = precomputed_signature_key is not None or run_malignancy_score
    cnv_generated = cnv_score_key is None and run_cnv
    signature_generated = precomputed_signature_key is None and run_malignancy_score
    cnv_key = (
        cnv_score_key
        if cnv_score_key is not None
        else (f"{cnv_key_added}_score" if run_cnv else None)
    )
    mal_key = (
        precomputed_signature_key
        if precomputed_signature_key is not None
        else (malignancy_score_key if run_malignancy_score else None)
    )
    outputs = [
        score_key,
        key_added,
        f"{key_added}_confidence",
        f"{key_added}_basis",
        f"{key_added}_evidence_complete",
        f"{key_added}_needs_review",
    ]
    if cnv_generated:
        outputs.append(cnv_key)
    if signature_generated:
        outputs.append(mal_key)
    inputs = {annotation_key, cluster_key, cnv_score_key, precomputed_signature_key} - {None}
    if (
        any(not isinstance(key, str) or not key.strip() for key in outputs)
        or len(set(outputs)) != len(outputs)
        or inputs.intersection(outputs)
    ):
        raise ValueError(
            "Output keys must be nonempty, distinct, and not overwrite evidence inputs"
        )
    # Validate explicit scores and source selectors before invoking a backend.
    external_cnv = _read_external_score(adata, cnv_score_key, "CNV")
    external_signature = _read_external_score(adata, precomputed_signature_key, "signature")
    cnv_expression = None
    if cnv_generated:
        cnv_expression = resolve_annotation_expression(adata, layer=cnv_layer)
        values = cnv_expression.X.data if hasattr(cnv_expression.X, "tocsr") else cnv_expression.X
        if not np.allclose(values, np.round(values), rtol=0, atol=1e-8):
            raise ValueError(
                "CNV expression must contain integer-valued raw counts; select cnv_layer explicitly"
            )
    sclucid_ns = dict(adata.uns.get("sclucid", {}))
    analysis_ns = dict(sclucid_ns.get("analysis", {}))
    malignancy_ns = dict(analysis_ns.get("malignancy", {}))

    labels = adata.obs[annotation_key].astype(str)
    annotation_prior = labels.map(_annotation_malignancy_prior).astype(float)
    normal_prior = labels.map(_annotation_normal_prior).astype(float)
    marker_score, marker_audit = _score_tumor_marker_context(
        expression,
        marker_manager=marker_manager,
        species=species,
        cancer_type=cancer_type,
        expression_source=expression_source,
    )
    cnv_score, cnv_audit = _resolve_or_run_cnv(
        adata,
        expression=cnv_expression,
        external_score=external_cnv,
        run_cnv=run_cnv,
        cnv_score_key=cnv_score_key,
        cnv_key_added=cnv_key_added,
        annotation_key=annotation_key,
        reference_labels=reference_labels,
        expression_source=f"layer:{cnv_layer}" if cnv_layer is not None else "X",
    )
    signature_score, signature_audit = _resolve_or_run_malignancy_score(
        expression,
        external_score=external_signature,
        precomputed_signature_key=precomputed_signature_key,
        run_malignancy_score=run_malignancy_score,
        malignancy_score_key=malignancy_score_key,
        cancer_type=cancer_type,
        expression_source=expression_source,
    )
    parts = [
        ("annotation_prior", annotation_prior, 0.15),
        ("tumor_marker_score", marker_score, 0.20),
    ]
    if cnv_requested:
        parts.append(("cnv_score", cnv_score, 0.40))
    if signature_requested:
        parts.append(("malignancy_signature_score", signature_score, 0.25))
    evidence = pd.DataFrame({name: values for name, values, _ in parts}, index=adata.obs_names)
    complete = evidence.notna().all(axis=1)
    total_weight = sum(weight for _, _, weight in parts)
    combined = (sum(values * weight for _, values, weight in parts) / total_weight).clip(0, 1)
    positive_evidence = evidence.drop(columns="annotation_prior").gt(0).any(axis=1)
    calls = pd.Series("unresolved", index=adata.obs_names, dtype=object)
    calls.loc[complete & positive_evidence & (combined >= threshold)] = "malignant"
    calls.loc[
        complete & positive_evidence & (combined >= suspect_threshold) & (combined < threshold)
    ] = "suspect_malignant"
    calls.loc[complete & (combined < suspect_threshold) & (normal_prior >= 0.5)] = "non_malignant"
    confidence = _call_confidence(
        combined, calls, threshold=threshold, suspect_threshold=suspect_threshold
    )
    evidence["evidence_complete"] = complete
    evidence["needs_review"] = True
    evidence["combined_score"] = combined

    prepared_obs = adata.obs.copy()
    if cnv_generated:
        prepared_obs[cnv_key] = cnv_score
    if signature_generated:
        prepared_obs[mal_key] = signature_score
    prepared_obs[score_key] = combined
    prepared_obs[key_added] = pd.Categorical(
        calls, categories=["malignant", "suspect_malignant", "non_malignant", "unresolved"]
    )
    prepared_obs[f"{key_added}_confidence"] = confidence
    prepared_obs[f"{key_added}_evidence_complete"] = complete
    prepared_obs[f"{key_added}_needs_review"] = True
    prepared_obs[f"{key_added}_basis"] = pd.Categorical(
        _build_basis_labels(
            annotation_prior=annotation_prior,
            normal_prior=normal_prior,
            cnv_score=cnv_score if cnv_requested else None,
            tumor_marker_score=marker_score,
            malignancy_score=signature_score if signature_requested else None,
        )
    )
    # Group summaries are built from staged metadata, not partially written input.
    summary_data = AnnData(obs=prepared_obs)
    summary_df = _build_malignancy_review_table(
        summary_data,
        annotation_key=annotation_key,
        cluster_key=cluster_key,
        key_added=key_added,
        score_key=score_key,
    )
    interpretation_summary = {
        "available": True,
        "annotation_key": annotation_key,
        "cluster_key": cluster_key,
        "call_key": key_added,
        "score_key": score_key,
        "cnv_score_key": cnv_key,
        "malignancy_score_key": mal_key,
        "threshold": float(threshold),
        "suspect_threshold": float(suspect_threshold),
        "n_malignant": int(calls.eq("malignant").sum()),
        "n_suspect_malignant": int(calls.eq("suspect_malignant").sum()),
        "n_non_malignant": int(calls.eq("non_malignant").sum()),
        "n_unresolved": int(calls.eq("unresolved").sum()),
        "n_evidence_complete": int(complete.sum()),
        "n_evidence_incomplete": int((~complete).sum()),
        "mean_score": float(combined.mean()) if combined.notna().any() else None,
        "review_required": True,
        "evidence_sources": [name for name, _, _ in parts],
        "evidence_level": "heuristic",
        "scientific_validation": "NOT_EVALUATED",
        "confidence_semantics": "uncalibrated heuristic threshold margin; not a probability",
        "claim_boundary": "Candidates for review; neither malignant truth nor independently validated tumor purity",
        "missing_evidence_policy": "any_missing_requested_source_is_unresolved; fixed_weights",
    }
    interpretation_summary.update(_summarize_malignancy_purity(calls, evidence_complete=complete))
    malignancy_ns.update(
        {
            "malignancy_interpretation_table": summary_df,
            "malignancy_interpretation_evidence": evidence,
            "malignancy_interpretation_sources": sanitize_for_hdf5(
                {
                    "annotation_prior": _evidence_audit(
                        annotation_prior,
                        requested=True,
                        source_key=annotation_key,
                        origin="annotation_prior",
                    ),
                    "tumor_marker_score": marker_audit,
                    "cnv_score": cnv_audit,
                    "malignancy_signature_score": signature_audit,
                }
            ),
            "malignancy_interpretation_summary": sanitize_for_hdf5(interpretation_summary),
            "malignancy_interpretation_params": sanitize_for_hdf5(
                {
                    "species": species,
                    "cancer_type": cancer_type,
                    "run_cnv": bool(run_cnv),
                    "reference_labels": list(reference_labels or []),
                    "run_malignancy_score": bool(run_malignancy_score),
                    "layer": layer,
                    "use_raw": use_raw,
                    "expression_source": expression_source,
                    "cnv_layer": cnv_layer,
                    "precomputed_signature_key": precomputed_signature_key,
                    "weights": {name: weight for name, _, weight in parts},
                }
            ),
        }
    )
    analysis_ns["malignancy"] = malignancy_ns
    sclucid_ns["analysis"] = analysis_ns
    updated_uns = dict(adata.uns)
    updated_uns["sclucid"] = sclucid_ns
    adata.obs = prepared_obs
    adata.uns = updated_uns
    return summary_df


def _missing(index: pd.Index) -> pd.Series:
    return pd.Series(np.nan, index=index, dtype=float)


def _read_external_score(adata: AnnData, key: str | None, role: str) -> pd.Series | None:
    if key is None:
        return None
    if not isinstance(key, str) or not key.strip() or key not in adata.obs:
        raise KeyError(f"Requested {role} score '{key}' not found in adata.obs")
    return _normalize_series(adata.obs[key])


def _evidence_audit(values: pd.Series, *, requested: bool, reason: str = "", **metadata) -> dict:
    count = int(values.notna().sum())
    status = (
        "disabled"
        if not requested
        else ("available" if count == len(values) else ("partial" if count else "unavailable"))
    )
    return {
        "requested": bool(requested),
        "status": status,
        "n_available": count,
        "n_missing": int(len(values) - count),
        "reason": reason
        or ("missing_or_nonestimable_values" if requested and count < len(values) else ""),
        **metadata,
    }


def _resolve_or_run_cnv(
    adata: AnnData,
    *,
    expression: AnnData | None,
    external_score: pd.Series | None,
    run_cnv: bool,
    cnv_score_key: str | None,
    cnv_key_added: str,
    annotation_key: str,
    reference_labels: Sequence[str] | None,
    expression_source: str,
) -> tuple[pd.Series, dict]:
    if external_score is not None:
        return external_score, _evidence_audit(
            external_score,
            requested=True,
            source_key=cnv_score_key,
            origin="precomputed",
            normalization="unit_interval_or_cohort_minmax",
        )
    values = _missing(adata.obs_names)
    if not run_cnv:
        return values, _evidence_audit(values, requested=False, origin="disabled")
    if isinstance(reference_labels, str):
        raise ValueError("reference_labels must be a sequence of labels, not a string")
    refs = (
        list(reference_labels)
        if reference_labels is not None
        else _infer_reference_labels(adata.obs[annotation_key])
    )
    available = set(adata.obs[annotation_key].astype(str))
    if any(str(label) not in available for label in refs):
        raise ValueError("Requested CNV reference labels were not found in annotations")
    refs = list(dict.fromkeys(str(label) for label in refs))
    reason = "no_reference_labels" if not refs else ""
    if refs:
        from ..cnv.infercnv import infer_cnv

        working = expression
        # A shared private layer makes the explicit count source authoritative,
        # including low-UMI matrices that a value-based heuristic would reject.
        working.layers["_sclucid_cnv_counts"] = working.X
        try:
            infer_cnv(
                working,
                reference_cells=refs,
                reference_key=annotation_key,
                key_added=cnv_key_added,
                layer="_sclucid_cnv_counts",
            )
            if f"{cnv_key_added}_score" not in working.obs:
                raise ValueError("CNV backend did not produce its requested score column")
            values = _normalize_series(working.obs[f"{cnv_key_added}_score"])
        except Exception as exc:
            reason = f"CNV generation failed: {type(exc).__name__}: {exc}"
            log.warning(reason)
    return values, _evidence_audit(
        values,
        requested=True,
        reason=reason,
        source_key=f"{cnv_key_added}_score",
        origin="generated",
        expression_source=expression_source,
        reference_labels=refs,
        reference_origin="explicit" if reference_labels is not None else "annotation_inferred",
        normalization="unit_interval_or_cohort_minmax",
    )


def _resolve_or_run_malignancy_score(
    adata: AnnData,
    *,
    external_score: pd.Series | None,
    precomputed_signature_key: str | None,
    run_malignancy_score: bool,
    malignancy_score_key: str,
    cancer_type: str | None,
    expression_source: str,
) -> tuple[pd.Series, dict]:
    if external_score is not None:
        return external_score, _evidence_audit(
            external_score,
            requested=True,
            source_key=precomputed_signature_key,
            origin="precomputed",
            normalization="unit_interval_or_cohort_minmax",
        )
    values = _missing(adata.obs_names)
    if not run_malignancy_score:
        return values, _evidence_audit(values, requested=False, origin="disabled")
    from .scoring import MalignancyScorer, score_malignancy

    scorer = MalignancyScorer(cancer_type=cancer_type)
    requested = {
        name: list(getattr(scorer, name))
        for name in ("proliferation_genes", "oncogene_genes", "tumor_suppressor_genes")
    }
    measured = {
        name: [gene for gene in genes if gene in adata.var_names]
        for name, genes in requested.items()
    }
    missing = [name for name, genes in measured.items() if not genes]
    reason = f"unmeasured_signature_components: {', '.join(missing)}" if missing else ""
    if not missing:
        working = adata
        try:
            score_malignancy(working, key_added=malignancy_score_key, cancer_type=cancer_type)
            if malignancy_score_key not in working.obs:
                raise ValueError("Signature backend did not produce its requested score column")
            values = _normalize_series(working.obs[malignancy_score_key])
        except Exception as exc:
            reason = f"Signature generation failed: {type(exc).__name__}: {exc}"
            log.warning(reason)
    return values, _evidence_audit(
        values,
        requested=True,
        reason=reason,
        source_key=malignancy_score_key,
        origin="generated",
        expression_source=expression_source,
        requested_genes=requested,
        measured_genes=measured,
        missing_genes={
            name: [gene for gene in genes if gene not in adata.var_names]
            for name, genes in requested.items()
        },
        normalization="unit_interval_or_cohort_minmax",
    )


def _score_tumor_marker_context(
    adata: AnnData,
    *,
    marker_manager: Manager | None,
    species: str,
    cancer_type: str | None,
    expression_source: str,
) -> tuple[pd.Series, dict]:
    values = _missing(adata.obs_names)
    requested = []
    markers = []
    feature_mapping = {}
    case_sensitive = True
    reason = ""
    try:
        mgr = (
            marker_manager
            if marker_manager is not None
            else get_marker_manager(
                species=species, cancer_type=cancer_type, view="tumor_interpretation"
            )
        )
        for cell in getattr(mgr, "CELLS", {}).values():
            if (getattr(cell, "metadata", {}) or {}).get(
                "use_for_malignancy_interpretation"
            ) is not False:
                markers.extend(str(g) for g in getattr(cell, "markers", []) or [])
        requested = list(dict.fromkeys(markers))
        case_sensitive = bool(getattr(mgr, "case_sensitive", True))
    except Exception as exc:
        reason = f"Tumor marker evidence unavailable: {type(exc).__name__}: {exc}"
        log.warning(reason)
    if not reason:
        if case_sensitive:
            feature_mapping = {gene: gene for gene in requested if gene in adata.var_names}
        else:
            folded = adata.var_names.str.upper()
            if folded.has_duplicates:
                raise ValueError("Ambiguous case-insensitive feature IDs for tumor marker matching")
            lookup = dict(zip(folded, adata.var_names))
            feature_mapping = {
                gene: lookup[gene.upper()] for gene in requested if gene.upper() in lookup
            }
        markers = list(dict.fromkeys(feature_mapping.values()))
        if markers:
            # Reduce sparse expression before materializing the per-cell vector.
            means = np.asarray(adata[:, markers].X.mean(axis=1)).reshape(-1)
            values = _normalize_series(pd.Series(means, index=adata.obs_names))
        else:
            reason = "no_measured_tumor_markers"
    return values, _evidence_audit(
        values,
        requested=True,
        reason=reason,
        origin="marker_expression",
        requested_genes=requested,
        measured_genes=markers,
        missing_genes=[gene for gene in requested if gene not in feature_mapping],
        feature_mapping=feature_mapping,
        case_sensitive=case_sensitive,
        expression_source=expression_source,
        normalization="unit_interval_or_cohort_minmax",
    )


def _annotation_malignancy_prior(label: str) -> float:
    text = str(label).lower()
    if any(term in text for term in ("immune", "endothelial", "fibroblast", "stromal")):
        return 0.0
    if any(term in text for term in TUMOR_COMPARTMENT_TERMS):
        return 0.65
    return 0.1


def _annotation_normal_prior(label: str) -> float:
    text = re.sub(r"[_\s-]+", " ", str(label).lower()).strip()
    return (
        1.0
        if any(
            re.search(r"\b" + re.escape(term) + r"s?\b", text) for term in NORMAL_COMPARTMENT_TERMS
        )
        else 0.0
    )


def _infer_reference_labels(labels: pd.Series) -> list[str]:
    unique = labels.astype(str).dropna().unique().tolist()
    return [
        label
        for label in unique
        if _annotation_normal_prior(label) >= 0.5 and _annotation_malignancy_prior(label) == 0.0
    ]


def _normalize_series(values: pd.Series) -> pd.Series:
    if (
        pd.api.types.is_datetime64_any_dtype(values.dtype)
        or pd.api.types.is_timedelta64_dtype(values.dtype)
        or any(
            not isinstance(value, Real) or isinstance(value, (bool, np.bool_))
            for value in values.dropna()
        )
    ):
        raise ValueError("Evidence scores must contain real numeric values")
    numeric = pd.to_numeric(values, errors="raise").astype(float)
    if np.isinf(numeric.to_numpy()).any():
        raise ValueError("Evidence scores must not contain infinite values")
    if numeric.notna().sum() == 0:
        return _missing(values.index)
    min_value = float(numeric.min())
    max_value = float(numeric.max())
    if min_value >= 0.0 and max_value <= 1.0:
        return numeric.clip(lower=0.0, upper=1.0)
    if np.isclose(max_value, min_value):
        return _missing(values.index)
    return (numeric - min_value) / (max_value - min_value)


def _call_confidence(
    scores: pd.Series,
    calls: pd.Series,
    *,
    threshold: float,
    suspect_threshold: float,
) -> pd.Series:
    confidence = pd.Series(np.nan, index=scores.index, dtype=float)
    malignant = calls == "malignant"
    suspect = calls == "suspect_malignant"
    non_malignant = calls == "non_malignant"
    confidence.loc[malignant] = (scores.loc[malignant] - threshold) / max(1e-6, 1 - threshold)
    confidence.loc[suspect] = 1.0 - (
        (scores.loc[suspect] - suspect_threshold).abs() / max(1e-6, threshold - suspect_threshold)
    )
    confidence.loc[non_malignant] = 1.0 - (scores.loc[non_malignant] / max(1e-6, suspect_threshold))
    return confidence.clip(lower=0.0, upper=1.0)


def _build_basis_labels(
    *,
    annotation_prior: pd.Series,
    normal_prior: pd.Series,
    cnv_score: pd.Series | None,
    tumor_marker_score: pd.Series,
    malignancy_score: pd.Series | None,
) -> pd.Series:
    labels = []
    for cell in annotation_prior.index:
        evidence = []
        if normal_prior.loc[cell] >= 0.5:
            evidence.append("normal_annotation")
        if annotation_prior.loc[cell] >= 0.5:
            evidence.append("tumor_annotation")
        if cnv_score is not None and cnv_score.loc[cell] >= 0.5:
            evidence.append("cnv_high")
        if tumor_marker_score.loc[cell] >= 0.5:
            evidence.append("tumor_marker_high")
        if malignancy_score is not None and malignancy_score.loc[cell] >= 0.5:
            evidence.append("malignancy_signature_high")
        labels.append("+".join(evidence) if evidence else "weak_evidence")
    return pd.Series(labels, index=annotation_prior.index)


def _build_malignancy_review_table(
    adata: AnnData,
    *,
    annotation_key: str,
    cluster_key: str | None,
    key_added: str,
    score_key: str,
) -> pd.DataFrame:
    group_key = cluster_key if cluster_key and cluster_key in adata.obs.columns else annotation_key
    rows = []
    for group, obs in adata.obs.groupby(group_key, observed=True):
        calls = obs[key_added].astype(str)
        labels = obs[annotation_key].astype(str)
        rows.append(
            {
                "group": str(group),
                "n_cells": int(obs.shape[0]),
                "dominant_annotation": labels.value_counts().index[0] if not labels.empty else "",
                "mean_score": float(pd.to_numeric(obs[score_key], errors="coerce").mean()),
                "malignant_fraction": float((calls == "malignant").mean()),
                "suspect_fraction": float((calls == "suspect_malignant").mean()),
                "non_malignant_fraction": float((calls == "non_malignant").mean()),
                "unresolved_fraction": float((calls == "unresolved").mean()),
                "dominant_call": calls.value_counts().index[0] if not calls.empty else "unresolved",
                "evidence_complete_fraction": float(obs[f"{key_added}_evidence_complete"].mean()),
                "needs_review": True,
            }
        )
    return pd.DataFrame(rows)


def _summarize_malignancy_purity(
    calls: pd.Series, *, evidence_complete: pd.Series, low_purity_threshold: float = 0.10
) -> dict[str, object]:
    total = int(calls.shape[0])
    if total == 0:
        malignant_fraction = 0.0
        suspect_or_malignant_fraction = 0.0
    else:
        malignant_fraction = float((calls == "malignant").sum() / total)
        suspect_or_malignant_fraction = float(
            ((calls == "malignant") | (calls == "suspect_malignant")).sum() / total
        )
    interpretable = bool(total > 0 and evidence_complete.all() and calls.ne("unresolved").all())
    low_purity = bool(interpretable and suspect_or_malignant_fraction < low_purity_threshold)
    return {
        "n_cells_evaluated": total,
        "malignant_fraction": malignant_fraction,
        "suspect_or_malignant_fraction": suspect_or_malignant_fraction,
        "tumor_purity_estimate": suspect_or_malignant_fraction,
        "tumor_purity_estimate_semantics": "descriptive heuristic candidate fraction, not validated tumor purity",
        "purity_assessment_status": (
            "heuristic_candidate_summary" if interpretable else "insufficient_evidence"
        ),
        "low_tumor_purity_threshold": float(low_purity_threshold),
        "low_tumor_purity_warning": low_purity,
        "purity_message": (
            "Tumor purity not assessed: incomplete evidence or unresolved candidates."
            if not interpretable
            else (
                "Low heuristic malignant/suspect candidate fraction; requires review."
                if low_purity
                else "Heuristic malignant/suspect candidate fraction is above the review threshold."
            )
        ),
    }
