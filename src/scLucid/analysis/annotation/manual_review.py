"""Strict application of explicit human annotation decisions."""

from __future__ import annotations

import pandas as pd
from anndata import AnnData

__all__ = ["apply_annotation_review"]


def _key(value, name):
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{name} must be a nonempty string")
    return value


def _group_keys(frame, keys, source):
    if not frame.columns.is_unique or not set(keys).issubset(frame.columns):
        raise ValueError(f"{source} requires unique columns and all declared grouping keys")
    selected = frame[keys]
    if any(not pd.api.types.is_scalar(value) for value in selected.to_numpy().ravel()):
        raise ValueError(f"{source} grouping keys must be scalar values")
    if selected.isna().any().any():
        raise ValueError(f"{source} grouping keys must be nonmissing")
    normalized = selected.astype(str)
    for key in keys:
        if normalized[key].str.strip().eq("").any():
            raise ValueError(f"{source} grouping keys must be nonempty")
        if selected[key].nunique() != normalized[key].nunique():
            raise ValueError(f"{source} grouping keys collide after string conversion")
    return normalized


def _validate_review_cells(adata):
    if adata.is_view:
        raise ValueError(
            "Review application requires an owned AnnData, not a view; copy it explicitly"
        )
    identifiers = adata.obs_names
    if (
        adata.n_obs == 0
        or not identifiers.is_unique
        or any(
            not pd.api.types.is_scalar(value) or pd.isna(value) or not str(value).strip()
            for value in identifiers
        )
        or not identifiers.astype(str).is_unique
    ):
        raise ValueError("Nonempty cells with unique nonempty identifiers are required")


def _stage_review_namespace(adata, keys):
    """Copy the result namespace path without copying unrelated data or metadata."""
    staged = dict(adata.uns)
    namespace = staged
    for key in keys:
        previous = namespace.get(key, {})
        if not isinstance(previous, dict):
            raise ValueError("Review result namespaces must be dictionaries")
        namespace[key] = dict(previous)
        namespace = namespace[key]
    return staged, namespace


def apply_annotation_review(
    adata: AnnData,
    review: pd.DataFrame,
    *,
    cluster_key: str,
    sample_key: str | None = None,
    key_added: str = "cell_type_reviewed",
    lineage_col: str | None = None,
) -> pd.DataFrame:
    """Apply a complete explicit review without generating or approving candidates.

    ``review`` needs the declared sample/cluster columns plus ``label``,
    ``status`` (``accepted`` or ``uncertain``) and a nonempty ``evidence_note``.
    Each observed grouping combination must have exactly one decision. With
    ``sample_key=None``, decisions apply to the declared clusters across samples.
    Identifiers may be numeric but may not collide after conversion to strings.

    Validation precedes mutation; AnnData views are rejected to avoid implicit
    expression copies. The function writes ``key_added``,
    ``{key_added}_status`` and ``{key_added}_evidence`` to ``obs``. Uncertain
    labels retain their explicit uncertain status. A declared ``lineage_col``
    additionally supplies ``{key_added}_lineage``; no lineage or compartment is
    inferred. Reapplying the same key without lineage removes its old lineage
    column. Expression, layers and unrelated metadata are unchanged.

    The normalized review table is returned and retained under
    ``uns['sclucid']['analysis']['annotation'][f'{key_added}_review']``. Accepted
    means accepted by the supplied reviewer, not independently validated truth.
    """
    _validate_review_cells(adata)
    cluster_key = _key(cluster_key, "cluster_key")
    key_added = _key(key_added, "key_added")
    keys = [cluster_key]
    if sample_key is not None:
        keys.insert(0, _key(sample_key, "sample_key"))
    if len(set(keys)) != len(keys):
        raise ValueError("Sample and cluster keys must be distinct")
    fields = ["label", "status", "evidence_note"]
    if lineage_col is not None:
        lineage_col = _key(lineage_col, "lineage_col")
        if lineage_col in fields:
            raise ValueError("The declared lineage column must be distinct from review fields")
        fields.append(lineage_col)
    if set(keys) & set(fields):
        raise ValueError("Grouping keys must be distinct from review fields")
    outputs = [key_added, f"{key_added}_status", f"{key_added}_evidence"]
    if lineage_col is not None:
        outputs.append(f"{key_added}_lineage")
    if (set(outputs) | {f"{key_added}_lineage"}) & set(keys):
        raise ValueError("Output columns must be distinct from grouping keys")
    if not isinstance(review, pd.DataFrame):
        raise TypeError("review must be a DataFrame")
    assignments = _group_keys(adata.obs, keys, "AnnData")
    normalized_keys = _group_keys(review, keys, "Review")
    if not set(fields).issubset(review):
        raise ValueError(f"Review requires complete columns: {[*keys, *fields]}")
    if not all(
        isinstance(value, str) and value.strip() for value in review[fields].to_numpy().ravel()
    ):
        raise ValueError("Review label, status, evidence_note and lineage must be nonempty strings")
    table = review[[*keys, *fields]].copy(deep=True)
    table[keys] = normalized_keys
    statuses = ["accepted", "uncertain"]
    if not table.status.isin(statuses).all():
        raise ValueError(f"Review status must be one of {statuses}")
    if table.duplicated(keys).any():
        raise ValueError("Duplicate annotation review decisions")
    if set(map(tuple, assignments.to_numpy())) != set(map(tuple, table[keys].to_numpy())):
        raise ValueError("Review must cover exactly the observed grouping combinations")

    staged_uns, namespace = _stage_review_namespace(adata, ("sclucid", "analysis", "annotation"))
    matched = assignments.merge(table, on=keys, how="left", validate="many_to_one", sort=False)
    updated = adata.obs.drop(columns=[f"{key_added}_lineage"], errors="ignore").copy(deep=True)
    updated[key_added] = pd.Categorical(matched.label.to_numpy())
    updated[f"{key_added}_status"] = pd.Categorical(matched.status.to_numpy(), categories=statuses)
    updated[f"{key_added}_evidence"] = matched.evidence_note.to_numpy()
    if lineage_col is not None:
        updated[f"{key_added}_lineage"] = pd.Categorical(matched[lineage_col].to_numpy())
    record = {
        "source": "manual_review",
        "schema_version": "annotation_review_v1",
        "sample_key": sample_key if sample_key is not None else "",
        "cluster_key": cluster_key,
        "lineage_col": lineage_col if lineage_col is not None else "",
        "applied_columns": outputs,
        "table": table.copy(deep=True),
        "claim_boundary": "Explicit reviewed identity interpretation; not a validated classifier",
        "scientific_validation": "NOT_EVALUATED",
    }
    namespace[f"{key_added}_review"] = record
    adata.obs = updated
    adata.uns = staged_uns
    return table
