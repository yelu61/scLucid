"""Apply supplied human reviews and publish cell tables without copying expression."""

from __future__ import annotations

import pandas as pd
from anndata import AnnData


def _options(parameters, *, malignancy=False):
    for name in ["cluster_key", "key_added"]:
        value = parameters.get(name)
        if not isinstance(value, str) or not value.strip():
            raise ValueError(f"Declare a nonempty {name}")
    sample_key = parameters.get("sample_key")
    if sample_key is not None or malignancy:
        if not isinstance(sample_key, str) or not sample_key.strip():
            raise ValueError("Declare a nonempty sample_key")
    lineage = parameters.get("lineage_col")
    if lineage is not None and (not isinstance(lineage, str) or not lineage.strip()):
        raise ValueError("Declare a nonempty lineage_col or None")
    keys = [parameters["cluster_key"]] + ([sample_key] if sample_key is not None else [])
    columns = [parameters["key_added"]]
    if not malignancy:
        columns.append(f"{parameters['key_added']}_status")
    columns.append(f"{parameters['key_added']}_evidence")
    if lineage is not None:
        columns.append(f"{parameters['key_added']}_lineage")
    if len(set(keys)) != len(keys) or set(columns) & set(keys):
        raise ValueError("Grouping and output columns must be distinct")
    if "cell_id" in columns:
        raise ValueError("cell_id is reserved for immutable cell identifiers")
    return keys, columns


def _require_new_columns(data, columns):
    collisions = sorted(set(columns) & set(data.obs.columns))
    if collisions:
        raise ValueError(
            f"Review adapters require new output columns; already present: {collisions}"
        )


def _working_data(data, review, keys):
    if (
        data.n_obs == 0
        or not data.obs_names.is_unique
        or any(pd.isna(value) or not str(value).strip() for value in data.obs_names)
    ):
        raise ValueError("Review requires nonempty cells with unique identifiers")
    if not isinstance(review, pd.DataFrame):
        raise TypeError("review must be a DataFrame")
    if not {"status", "evidence_note"}.issubset(review) or not all(
        isinstance(value, str) and value.strip()
        for value in review[["status", "evidence_note"]].to_numpy().ravel()
    ):
        raise ValueError("Review status and evidence_note must be explicit nonempty strings")
    for name, frame in [("AnnData", data.obs), ("Review", review)]:
        if not frame.columns.is_unique or not set(keys).issubset(frame.columns):
            raise ValueError(f"{name} needs unique columns and all declared grouping keys")
        values = frame[keys]
        if (
            values.isna().any().any()
            or values.astype(str).apply(lambda column: column.str.strip().eq("")).any().any()
        ):
            raise ValueError(f"{name} grouping keys must be nonempty and nonmissing")
        if any(values[key].nunique() != values[key].astype(str).nunique() for key in keys):
            raise ValueError(f"{name} grouping keys collide after string conversion")
    if "cell_id" in data.obs and data.obs.cell_id.tolist() != data.obs_names.tolist():
        raise ValueError("Existing cell_id values disagree with observation identifiers")
    # Owning functions mutate obs/uns. An obs-only copy protects the supplied
    # data and never reads or duplicates X, layers, embeddings or raw counts.
    return AnnData(obs=data.obs.copy(deep=True))


def _result(working, review, *, columns, parameters, status_key, kind):
    annotations = working.obs.drop(columns="cell_id", errors="ignore").copy(deep=True)
    annotations.insert(0, "cell_id", working.obs_names.to_numpy(copy=True))
    annotations = annotations.reset_index(drop=True)
    counts = working.obs[status_key].value_counts()
    return {
        "annotations": annotations,
        "review": review,
        "audit": {
            "source": "manual_review",
            "review_kind": kind,
            "parameters": parameters,
            "applied_columns": columns,
            "n_cells": int(working.n_obs),
            "n_decisions": int(len(review)),
            "status_counts": {str(status): int(count) for status, count in counts.items() if count},
            "claim_boundary": "Supplied reviewed interpretation; no automatic classification or validation",
            "scientific_validation": "NOT_EVALUATED",
        },
    }


def _identity_review(data, review, *, sample_key, cluster_key, key_added, lineage_col=None):
    from ..analysis.annotation.manual_review import apply_annotation_review

    parameters = dict(
        sample_key=sample_key, cluster_key=cluster_key, key_added=key_added, lineage_col=lineage_col
    )
    keys, columns = _options(parameters)
    # The owning function invalidates this key's old lineage on reapplication,
    # so even an omitted lineage must not collide with original observations.
    _require_new_columns(data, [*columns, f"{key_added}_lineage"])
    working = _working_data(data, review, keys)
    normalized = apply_annotation_review(working, review, **parameters)
    return _result(
        working,
        normalized,
        columns=columns,
        parameters=parameters,
        status_key=f"{key_added}_status",
        kind="identity",
    )


def _malignancy_review(data, review, *, sample_key, cluster_key, key_added):
    from ..tumor.malignancy.interpretation import apply_malignancy_review

    parameters = dict(sample_key=sample_key, cluster_key=cluster_key, key_added=key_added)
    keys, columns = _options(parameters, malignancy=True)
    _require_new_columns(data, columns)
    working = _working_data(data, review, keys)
    normalized = apply_malignancy_review(working, review, **parameters)
    return _result(
        working,
        normalized,
        columns=columns,
        parameters=parameters,
        status_key=key_added,
        kind="malignancy",
    )


def identity_adapters(builder):
    """Declare separate review application nodes; evidence generation remains separate."""
    definitions = [
        (
            "identity_review",
            "Q01",
            _identity_review,
            "Explicit accepted/uncertain identity review; no inferred lineage or malignancy.",
        ),
        (
            "malignancy_review",
            "Q02",
            _malignancy_review,
            "Explicit sample-by-cluster malignant/non_malignant/uncertain review; not a validated classifier.",
        ),
    ]
    return {
        name: builder(
            [question],
            {"data": "h5ad", "review": "table"},
            {"annotations": "cell_annotations", "review": "table", "audit": "json"},
            function,
            [limitation],
            obs_only=True,
            parameter_validator=lambda parameters, name=name: _options(
                parameters, malignancy=name == "malignancy_review"
            ),
        )
        for name, question, function, limitation in definitions
    }
