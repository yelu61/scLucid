"""Manual workflow review finalization helpers.

These helpers bridge low-level API usage and the workflow-layer contract. They
are intended for advanced notebooks or project scripts that execute individual
steps manually but still need the same review-summary handoff as standard
workflows.

It also provides hash-bound QC review records (`qc_review_candidate` /
`approve_qc_review` / `require_qc_review`): approval is bound to the exact
flags, configuration, metadata, and retained cells, so changing thresholds or
re-filtering automatically invalidates an earlier approval.
"""

from __future__ import annotations

import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, Optional, Sequence, Union

import pandas as pd
from anndata import AnnData

from .contracts import normalize_review_summary, validate_review_summary_schema
from .helpers import _policy_input_fingerprint
from .storage import export_review_summary, save_result


def _config_to_dict(config: Any) -> Optional[Dict[str, Any]]:
    if config is None:
        return None
    if isinstance(config, dict):
        return dict(config)
    if hasattr(config, "to_dict"):
        return config.to_dict()
    if hasattr(config, "model_dump"):
        return config.model_dump(mode="json")
    return {"repr": repr(config)}


def finalize_manual_review_summary(
    adata: AnnData,
    *,
    module: str,
    workflow_name: str,
    steps: Sequence[str],
    config: Any,
    summary: Optional[Dict[str, Any]] = None,
    save_dir: Optional[Union[str, Path]] = None,
    warnings: Optional[Sequence[str]] = None,
    title: Optional[str] = None,
) -> Dict[str, Any]:
    """Finalize a manual workflow path with the standard scLucid review contract.

    Parameters
    ----------
    adata
        AnnData object to annotate with ``adata.uns["sclucid"][module]``.
    module
        Module namespace, such as ``"qc"`` or ``"preprocess"``.
    workflow_name
        Stable workflow name for this manual path.
    steps
        Ordered step identifiers executed manually.
    config
        Config object or dict used for the manual path.
    summary
        Module-specific review payload to wrap in the standard review envelope.
    save_dir
        Optional directory for JSON/Markdown sidecars.
    warnings
        Optional review warnings to place in the standard envelope.
    title
        Optional Markdown title for sidecar export.

    Returns
    -------
    dict
        Normalized review summary stored under
        ``adata.uns["sclucid"][module]["review_summary"]``.
    """

    config_dict = _config_to_dict(config)
    steps_executed = list(steps)
    review_summary = normalize_review_summary(
        summary or {},
        module=module,
        workflow_name=workflow_name,
        adata=adata,
        steps_executed=steps_executed,
        config=config_dict,
        warnings=list(warnings or []),
    )
    validate_review_summary_schema(review_summary, module=module, raise_on_error=True)

    if config_dict is not None:
        save_result(adata, module, "workflow_config", config_dict)
    save_result(adata, module, "steps_executed", steps_executed)
    save_result(adata, module, "review_summary", review_summary)
    module_ns = adata.uns["sclucid"][module]
    review_summary = module_ns["review_summary"]

    if save_dir is not None:
        export_review_summary(
            review_summary,
            save_dir=save_dir,
            module=module,
            title=title,
            adata=adata,
        )
        review_summary = module_ns["review_summary"]

    return review_summary


__all__ = ["finalize_manual_review_summary"]


# ---------------------------------------------------------------------------
# Hash-bound QC review records
# ---------------------------------------------------------------------------

_QC_METRIC_COLS = ("n_genes_by_counts", "total_counts", "pct_counts_mt")
_QC_GENE_ID_COLS = ("gene_ids", "gene_symbols")


def _digest(value: Any) -> str:
    return hashlib.sha256(
        json.dumps(value, sort_keys=True, ensure_ascii=False, allow_nan=False).encode()
    ).hexdigest()


def _frame_digest(frame: pd.DataFrame) -> str:
    """Digest stable across categorical conversion, row order, and H5AD round trips."""
    if not frame.index.is_unique:
        raise ValueError("Review signatures require unique cell/feature identifiers.")
    normalized = frame.sort_index().astype("string").fillna("<NA>")
    payload = pd.util.hash_pandas_object(normalized, index=True).to_numpy().tobytes()
    return hashlib.sha256(json.dumps(list(normalized.columns)).encode() + payload).hexdigest()


def _qc_retained_signature(obj: AnnData, columns: Sequence[str]) -> str:
    if not set(columns).issubset(obj.obs):
        raise ValueError("Saved QC review columns are missing; rerun QC review.")
    gene_columns = [c for c in _QC_GENE_ID_COLS if c in obj.var]
    return _digest(_policy_input_fingerprint(obj, obs_keys=columns, var_keys=gene_columns))


def qc_review_candidate(
    before: AnnData,
    after: AnnData,
    *,
    criteria: Sequence[str],
    config: Any = None,
    metadata_sha256: Optional[str] = None,
    sample_key: Optional[str] = None,
    metadata_cols: Optional[Sequence[str]] = None,
) -> Dict[str, Any]:
    """Build a review candidate binding current flags, config, and retained cells.

    Parameters
    ----------
    before, after
        AnnData before and after filtering. ``after`` must equal ``before``
        restricted to cells where none of ``criteria`` is True.
    criteria
        Boolean ``obs`` flag columns whose any-True marks removal.
    config
        Config object(s) or dict recorded with the candidate.
    metadata_sha256
        Digest of the source sample manifest, if one governs the input.
    sample_key, metadata_cols
        Optional identity columns to include in the review signature.
    """
    criteria = list(criteria)
    if not criteria or len(criteria) != len(set(criteria)):
        raise ValueError("QC criteria must be nonempty and unique.")
    if not set(criteria).issubset(before.obs):
        raise ValueError("QC flags are missing; rerun marking and filtering.")
    flags = before.obs[criteria]
    if flags.isna().any().any() or not all(
        pd.api.types.is_bool_dtype(flags[c]) for c in criteria
    ):
        raise ValueError("QC filtering flags must be complete booleans.")
    expected_cells = before.obs_names[~flags.any(axis=1)]
    if not after.obs_names.equals(expected_cells) or not after.var_names.equals(before.var_names):
        raise ValueError("Retained cells/genes do not match the current QC flags; rerun filtering.")

    identity_cols = [c for c in [sample_key, *(metadata_cols or [])] if c and c in before.obs]
    columns = sorted(
        set(criteria)
        | set(identity_cols)
        | {c for c in _QC_METRIC_COLS if c in before.obs}
        | {c for c in before.obs if "doublet" in c.lower()}
    )
    retained_signature = _qc_retained_signature(after, columns)
    expected_signature = _qc_retained_signature(before[expected_cells, :], columns)
    if retained_signature != expected_signature:
        raise ValueError(
            "Retained counts or metadata differ from the input subset; rerun filtering."
        )
    # Outlier flags belong to a threshold decision, not the fixed pre-filter
    # input. The source signature also binds counts, metadata and doublet results.
    source_columns = [c for c in columns if c not in criteria or "doublet" in c.lower()]
    payload: Dict[str, Any] = {
        "schema_version": 2,
        "criteria": criteria,
        "config": _config_to_dict(config),
        "metadata_sha256": metadata_sha256,
        "input_obs_sha256": _frame_digest(before.obs[columns]),
        "retained_signature": retained_signature,
        "n_input_cells": int(before.n_obs),
        "n_retained_cells": int(after.n_obs),
        "n_genes": int(after.n_vars),
        "obs_columns": columns,
        "source_columns": source_columns,
        "source_signature": _qc_retained_signature(before, source_columns),
        "source_config": before.uns.get("notebook_project", {}).get("qc_input_config", {}),
    }
    return {**payload, "review_hash": _digest(payload), "status": "pending_review"}


def approve_qc_review(
    candidate: Dict[str, Any], *, reviewed_hash: str, reviewer: str, reason: str
) -> Dict[str, Any]:
    """Approve a review candidate; the hash must match the current candidate."""
    if (
        reviewed_hash != candidate["review_hash"]
        or not str(reviewer).strip()
        or not str(reason).strip()
    ):
        raise ValueError(
            "QC review required: inspect current retention/flags, then provide "
            "the displayed review hash, reviewer and reason before saving cleaned counts."
        )
    return {
        **candidate,
        "status": "reviewed",
        "reviewer": str(reviewer).strip(),
        "reason": str(reason).strip(),
        "approved_at_utc": datetime.now(timezone.utc).isoformat(),
    }


def require_qc_review(
    obj: AnnData,
    *,
    current_input: Optional[AnnData] = None,
    current_cleaned: Optional[AnnData] = None,
) -> Dict[str, Any]:
    """Verify a cleaned object still matches its approved QC review.

    Use on the full-gene cleaned checkpoint before normalization/HVG; raises if
    the review is missing, incomplete, or the retained cells/metadata changed
    after approval. At a notebook boundary, pass the current pre-filter and
    cleaned checkpoints to reject a downstream object from an older QC decision.
    Fingerprints are checked at these boundaries, not after every operation.
    """
    review = obj.uns.get("qc_review", {})
    if review.get("status") != "reviewed" or not review.get("reviewer") or not review.get("reason"):
        raise ValueError(
            "Cleaned counts lack a completed QC review; rerun the QC review/save cell."
        )
    if review.get("schema_version") != 2:
        raise ValueError("QC review predates count/source binding; rerun the QC review/save cell.")
    if _qc_retained_signature(obj, list(review["obs_columns"])) != review.get("retained_signature"):
        raise ValueError("Cleaned cells/features/QC metadata changed after review; review again.")
    if current_input is not None:
        source_config = current_input.uns.get("notebook_project", {}).get("qc_input_config", {})
        if (
            _qc_retained_signature(current_input, list(review["source_columns"]))
            != review.get("source_signature")
            or source_config != review.get("source_config", {})
        ):
            raise ValueError(
                "QC input changed; cleaned/downstream checkpoint is stale. Rerun QC review."
            )
    if current_cleaned is not None:
        latest = require_qc_review(current_cleaned, current_input=current_input)
        if latest.get("review_hash") != review.get("review_hash"):
            raise ValueError(
                "QC decision changed; downstream checkpoint is stale. Rerun preprocessing."
            )
    return review


__all__ = [
    "finalize_manual_review_summary",
    "qc_review_candidate",
    "approve_qc_review",
    "require_qc_review",
]
