"""Explicit index-specimen handoff from fixed measurements to outcome models."""

from __future__ import annotations

import json
from copy import deepcopy
from numbers import Real

import numpy as np
import pandas as pd


def _text(value):
    return isinstance(value, str) and bool(value.strip())


def _validate_parameters(**parameters):
    """Validate the shared direct/planner contract without inspecting input tables."""
    expected = {
        "sample_key",
        "unit_key",
        "index_sample_key",
        "population_key",
        "feature_specs",
        "clinical_columns",
        "alignment",
        "index_definition",
        "measurement",
    }
    if set(parameters) != expected:
        raise ValueError(f"Declare exactly the cohort parameters: {sorted(expected)}")
    p = parameters
    for key in ("sample_key", "unit_key", "index_sample_key", "index_definition"):
        if not _text(p[key]):
            raise ValueError(f"{key} must be nonempty text")
    if p["sample_key"] == p["unit_key"] or p["index_sample_key"] == p["unit_key"]:
        raise ValueError("Sample and independent unit keys must be distinct")
    if p["population_key"] is not None and (
        not _text(p["population_key"])
        or p["population_key"] in {p["sample_key"], p["unit_key"], p["index_sample_key"]}
    ):
        raise ValueError("population_key must be None or a distinct nonempty column name")
    if p["alignment"] != "exact":
        raise ValueError("alignment must be 'exact'; implicit cohort intersections are unsupported")
    if not isinstance(p["clinical_columns"], list) or any(
        not _text(c) for c in p["clinical_columns"]
    ):
        raise ValueError("clinical_columns must explicitly list column names")
    if len(set(p["clinical_columns"])) != len(p["clinical_columns"]):
        raise ValueError("clinical_columns must be unique")
    keys = {p["sample_key"], p["unit_key"], p["index_sample_key"], p["population_key"]}
    if set(p["clinical_columns"]) & keys:
        raise ValueError("clinical_columns must not include identifier or population keys")
    specs = p["feature_specs"]
    if not isinstance(specs, list) or not specs:
        raise ValueError("feature_specs must be a nonempty list")
    names = []
    for spec in specs:
        if not isinstance(spec, dict) or set(spec) != {"name", "value_col", "population"}:
            raise ValueError("Each feature specification requires name, value_col and population")
        if not _text(spec["name"]) or not _text(spec["value_col"]):
            raise ValueError("Feature names and value columns must be nonempty strings")
        if spec["name"] in keys | set(p["clinical_columns"]) or spec["value_col"] in keys:
            raise ValueError("Features cannot overwrite identifiers or clinical columns")
        if p["population_key"] is None:
            if spec["population"] is not None:
                raise ValueError("population must be None when population_key=None")
        else:
            _ids([spec["population"]], "population")
        names.append(spec["name"])
    if len(set(names)) != len(names):
        raise ValueError("Feature output names must be unique")
    measurement = p["measurement"]
    if (
        not isinstance(measurement, dict)
        or set(measurement) != {"definition", "origin", "evaluation_role"}
        or not _text(measurement.get("definition"))
        or measurement.get("origin") not in ("external_fixed", "frozen_discovery")
        or measurement.get("evaluation_role") not in ("development", "independent_evaluation")
    ):
        raise ValueError(
            "measurement must be the exact Q06 definition/origin/evaluation_role declaration"
        )


def _ids(values, name):
    labels, seen = [], {}
    for value in values:
        if (
            not isinstance(value, (str, Real))
            or isinstance(value, (bool, np.bool_))
            or pd.isna(value)
            or (not isinstance(value, str) and not np.isfinite(value))
        ):
            raise ValueError(f"{name} identifiers must be complete strings or finite numbers")
        label = str(value)
        if not label.strip():
            raise ValueError(f"{name} identifiers must be nonempty")
        original = ("string" if isinstance(value, str) else "numeric", value)
        if label in seen and seen[label] != original:
            raise ValueError(f"{name} identifiers collide after stringification: {label!r}")
        seen[label] = original
        labels.append(label)
    return labels


def _frame(value, required, name):
    if not isinstance(value, pd.DataFrame) or value.empty or not value.columns.is_unique:
        raise ValueError(f"{name} must be a nonempty table with unique columns")
    if any(not _text(column) for column in value.columns):
        raise ValueError(f"{name} column names must be nonempty strings")
    if not set(required).issubset(value.columns):
        raise ValueError(f"{name} is missing columns: {sorted(set(required) - set(value.columns))}")
    return value.copy(deep=True).reset_index(drop=True)


def _numeric(series, name, *, missing=True):
    if (
        not pd.api.types.is_numeric_dtype(series.dtype)
        or pd.api.types.is_bool_dtype(series.dtype)
        or pd.api.types.is_complex_dtype(series.dtype)
    ):
        raise ValueError(f"{name} must have a real numeric dtype")
    result = series.to_numpy(dtype=float, na_value=np.nan)
    if np.isinf(result).any() or (not missing and np.isnan(result).any()):
        raise ValueError(f"{name} cannot contain infinite or disallowed missing values")
    return result


def _source_contract(table, coverage, measurement, sample_key, unit_key, population_key, specs):
    actual = deepcopy(table.attrs.get("measurement"))
    if actual is not None:
        try:
            json.dumps(actual, allow_nan=False)
        except (ValueError, TypeError) as exc:
            raise ValueError(
                "Source measurement must contain JSON-compatible finite metadata"
            ) from exc
        if not isinstance(actual, dict):
            raise ValueError("Source measurement must be an object")
        if any(not _text(key) for key in actual):
            raise ValueError("Source measurement keys must be nonempty strings")
    program = actual is not None and any(
        key in actual for key in ("definition_id", "feature_definition", "feature_cols", "kind")
    )
    if not program:
        if {"definition_id", "feature_definition"} & set(table.columns) or any(
            isinstance(column, str) and column.startswith("usage::") for column in table.columns
        ):
            raise ValueError("Program identifiers require actual program measurement and coverage")
        if measurement["origin"] != "external_fixed" or coverage is not None:
            raise ValueError(
                "Frozen program measurement requires bound source metadata and coverage"
            )
        if actual is not None and actual != measurement:
            raise ValueError("Source measurement declaration cannot change")
        return actual, False
    required = {
        "kind",
        "definition_id",
        "feature_definition",
        "feature_cols",
        "sample_col",
        "experimental_unit_col",
        "feature_scale",
        "evaluation_role",
        "reference_manifest_sha256",
    }
    if (
        not required.issubset(actual)
        or actual["kind"] != "program_sample_features"
        or actual["feature_scale"] != "program_usage_fraction"
        or actual["sample_col"] != sample_key
        or actual["experimental_unit_col"] != unit_key
        or population_key is not None
        or measurement["origin"] != "frozen_discovery"
        or measurement["evaluation_role"] != actual["evaluation_role"]
        or coverage is None
    ):
        raise ValueError(
            "Program measurement identity/role/coverage does not match the declaration"
        )
    for field in ("definition_id", "feature_definition", "reference_manifest_sha256"):
        if not _text(actual[field]):
            raise ValueError(f"Program measurement is missing {field}")
    for field, digest in actual.items():
        if field.endswith("_sha256") and (
            not isinstance(digest, str)
            or len(digest) != 64
            or any(character not in "0123456789abcdefABCDEF" for character in digest)
        ):
            raise ValueError(
                f"Program measurement {field} must be a 64-character hexadecimal sha256"
            )
    if (
        not isinstance(actual["feature_cols"], list)
        or any(not _text(x) for x in actual["feature_cols"])
        or len(set(actual["feature_cols"])) != len(actual["feature_cols"])
        or any(spec["value_col"] not in actual["feature_cols"] for spec in specs)
    ):
        raise ValueError("Feature columns must belong to the actual frozen measurement")
    if actual["evaluation_role"] == "independent_evaluation" and (
        actual.get("discovery_roles_recorded") is not True
        or actual.get("independence_status") != "disjoint_declared_identifiers"
        or any(actual.get(key) != [] for key in ("unit_overlap", "sample_overlap", "cell_overlap"))
    ):
        raise ValueError(
            "Independent evaluation requires the existing audited disjoint-identifier state"
        )
    if actual["evaluation_role"] == "independent_evaluation":
        for field in ("discovery_patient_ids", "query_patient_ids"):
            identifiers = actual.get(field)
            if (
                not isinstance(identifiers, list)
                or any(not _text(value) for value in identifiers)
                or len(set(identifiers)) != len(identifiers)
                or (field == "discovery_patient_ids" and not identifiers)
            ):
                raise ValueError(f"Independent evaluation requires complete unique {field}")
        _ids(
            [*table[unit_key], *actual["query_patient_ids"], *actual["discovery_patient_ids"]],
            "patient",
        )
        if set(actual["discovery_patient_ids"]) & set(actual["query_patient_ids"]):
            raise ValueError("Independent evaluation has actual discovery/query patient overlap")
    for field in ("definition_id", "feature_definition"):
        if (
            field not in table
            or table[field].isna().any()
            or not table[field].eq(actual[field]).all()
        ):
            raise ValueError(f"Source table has inconsistent {field}")
    return actual, True


def _validate_program_coverage(frame, actual, sample_key, unit_key):
    """Check retained coverage evidence without treating source status as validation."""
    if any(not _text(value) for value in frame.source_status):
        raise ValueError("Program coverage source_status must be complete nonempty text")
    counts = {}
    for field in ("n_input", "n_selected", "n_valid", "n_excluded", "n_missing_label"):
        if field not in frame:
            continue
        values = _numeric(frame[field], field, missing=False)
        if (values < 0).any() or not np.equal(values, np.floor(values)).all():
            raise ValueError(f"Program coverage {field} must be nonnegative integers")
        counts[field] = values
    if (counts["n_valid"] > counts["n_selected"]).any() or (
        counts["n_selected"] > counts["n_input"]
    ).any():
        raise ValueError("Program coverage requires n_valid <= n_selected <= n_input")
    if "n_excluded" in counts and not np.array_equal(
        counts["n_excluded"], counts["n_selected"] - counts["n_valid"]
    ):
        raise ValueError("Program coverage n_excluded must equal n_selected minus n_valid")
    if (
        "n_missing_label" in counts
        and (counts["n_missing_label"] > counts["n_input"] - counts["n_selected"]).any()
    ):
        raise ValueError("Program coverage n_missing_label exceeds unselected input cells")
    if frame.groupby(sample_key)[["n_input", "n_selected"]].nunique().gt(1).any().any():
        raise ValueError("Program coverage specimen counts must agree across programs")
    fractions = {}
    for field in ("valid_fraction", "gene_coverage", "spectrum_coverage"):
        values = _numeric(frame[field], field)
        if ((values < 0) | (values > 1 + 1e-10)).any():
            raise ValueError(f"Program coverage {field} must lie in [0, 1] or be missing")
        fractions[field] = values
    expected = np.divide(
        counts["n_valid"],
        counts["n_selected"],
        out=np.full(len(frame), np.nan),
        where=counts["n_selected"] > 0,
    )
    if not np.allclose(
        fractions["valid_fraction"], expected, rtol=1e-12, atol=1e-12, equal_nan=True
    ):
        raise ValueError("Program coverage valid_fraction must match n_valid / n_selected")
    usable = frame.status.eq("ok").to_numpy()
    if (
        (usable & (counts["n_valid"] == 0)).any()
        or any((usable & ~np.isfinite(values)).any() for values in fractions.values())
        or (usable & ~np.isfinite(frame.mean_usage_fraction.to_numpy())).any()
    ):
        raise ValueError(
            "Program coverage status=ok requires valid cells and complete finite coverage/value"
        )
    if actual["evaluation_role"] == "independent_evaluation":
        selected_units = set(frame.loc[counts["n_selected"] > 0, unit_key])
        if selected_units != set(actual["query_patient_ids"]):
            raise ValueError(
                "Actual query_patient_ids must match the patients with selected source cells"
            )


def prepare_outcome_cohort(
    table,
    clinical,
    *,
    sample_key,
    unit_key,
    index_sample_key,
    population_key,
    feature_specs,
    clinical_columns,
    alignment,
    index_definition,
    measurement,
    coverage=None,
):
    """Select one explicitly declared index sample per unit without pooling visits.

    ``clinical`` contains one unique unit and one index sample per row. Unit sets
    must match the source exactly. Unavailable index samples/populations/features
    remain missing; other visits never substitute for them. ``feature_specs`` maps
    each output name to an explicit source value column and population (None for
    ungrouped tables). Generic inputs require complete boolean ``eligible`` and
    integer ``n_cells`` fields, as emitted by Q06 ``sample_summary``.

    Frozen-program tables additionally require their actual measurement attrs and
    the exact program coverage table. Each usage column is checked against the
    declared feature columns and its sample/program coverage value and definition.
    This checks consistency, not cryptographic artifact authenticity; the scheduler
    owns producer/hash binding. No clinical missingness is imputed or filtered here.

    Returns cohort/selection/coverage tables and a JSON audit. The cohort contains
    only unit, index sample, declared clinical columns and selected feature names.
    Its attrs preserve the review declaration, original actual measurement and index
    definition separately. No model is fitted and no input is modified.
    """
    parameters = {
        name: value
        for name, value in locals().items()
        if name not in {"table", "clinical", "coverage"}
    }
    _validate_parameters(**parameters)
    source = _frame(
        table,
        [
            sample_key,
            unit_key,
            *([population_key] if population_key else []),
            *[spec["value_col"] for spec in feature_specs],
        ],
        "table",
    )
    patients = _frame(clinical, [unit_key, index_sample_key, *clinical_columns], "clinical")
    actual, is_program = _source_contract(
        table, coverage, measurement, sample_key, unit_key, population_key, feature_specs
    )
    # Validate identifiers jointly across inputs, before conversion can hide a collision.
    units = _ids([*source[unit_key], *patients[unit_key]], unit_key)
    source[unit_key], patients[unit_key] = units[: len(source)], units[len(source) :]
    samples = _ids([*source[sample_key], *patients[index_sample_key]], sample_key)
    source[sample_key], patients[index_sample_key] = samples[: len(source)], samples[len(source) :]
    if patients[unit_key].duplicated().any() or patients[index_sample_key].duplicated().any():
        raise ValueError("clinical requires one unique index sample for each unique unit")
    if source.groupby(sample_key)[unit_key].nunique().gt(1).any():
        raise ValueError("Every source sample must map to exactly one unit")
    if set(source[unit_key]) != set(patients[unit_key]):
        raise ValueError("Source and clinical unit sets must match exactly")
    sample_units = source[[sample_key, unit_key]].drop_duplicates().set_index(sample_key)[unit_key]
    for unit, sample in patients[[unit_key, index_sample_key]].itertuples(index=False, name=None):
        if sample in sample_units.index and sample_units.loc[sample] != unit:
            raise ValueError("Declared index sample belongs to a different unit")
    spec_populations = [spec["population"] for spec in feature_specs]
    if population_key:
        populations = _ids([*source[population_key], *spec_populations], population_key)
        source[population_key] = populations[: len(source)]
        spec_populations = populations[len(source) :]
    group_keys = [sample_key, *([population_key] if population_key else [])]
    if source.duplicated(group_keys).any():
        raise ValueError(
            "Source sample/population rows must be unique; automatic pooling is forbidden"
        )
    for name in {spec["value_col"] for spec in feature_specs}:
        source[name] = _numeric(source[name], name)

    bound_coverage = None
    if is_program:
        bound_coverage = _frame(
            coverage,
            [
                sample_key,
                unit_key,
                "program_id",
                "definition_id",
                "feature_definition",
                "mean_usage_fraction",
                "status",
                "reason",
                "source_status",
                "n_input",
                "n_selected",
                "n_valid",
                "valid_fraction",
                "gene_coverage",
                "spectrum_coverage",
            ],
            "program coverage",
        )
        for key, other in ((sample_key, table[sample_key]), (unit_key, table[unit_key])):
            combined = _ids([*other, *bound_coverage[key]], key)
            bound_coverage[key] = combined[len(other) :]
        bound_coverage["program_id"] = _ids(bound_coverage["program_id"], "program_id")
        if bound_coverage.duplicated([sample_key, "program_id"]).any():
            raise ValueError("Program coverage requires one row per sample/program")
        if set(bound_coverage[sample_key]) != set(source[sample_key]):
            raise ValueError("Program coverage must cover exactly the source samples")
        if any(
            sample_units.loc[sample] != unit
            for sample, unit in bound_coverage[[sample_key, unit_key]].itertuples(
                index=False, name=None
            )
        ):
            raise ValueError("Program coverage sample/unit mapping conflicts with the source")
        for field in ("definition_id", "feature_definition"):
            if (
                bound_coverage[field].isna().any()
                or not bound_coverage[field].eq(actual[field]).all()
            ):
                raise ValueError(f"Program coverage has inconsistent {field}")
        if not bound_coverage.status.isin(["ok", "review", "non_estimable"]).all():
            raise ValueError("Program coverage status is invalid")
        bound_coverage["mean_usage_fraction"] = _numeric(
            bound_coverage.mean_usage_fraction, "mean_usage_fraction"
        )
        if (
            (bound_coverage.mean_usage_fraction < 0)
            | (bound_coverage.mean_usage_fraction > 1 + 1e-10)
        ).any():
            raise ValueError("Program mean_usage_fraction must retain its [0, 1] scale")
        _validate_program_coverage(bound_coverage, actual, sample_key, unit_key)
        for spec in feature_specs:
            value_col = spec["value_col"]
            matches = bound_coverage.loc[
                bound_coverage.program_id.map(lambda x: f"usage::{x}") == value_col
            ]
            if set(matches[sample_key]) != set(source[sample_key]):
                raise ValueError(f"Missing exact program coverage for {value_col}")
            right = (
                matches.set_index(sample_key)
                .loc[source[sample_key], "mean_usage_fraction"]
                .to_numpy()
            )
            left = source[value_col].to_numpy()
            if not np.array_equal(left, right, equal_nan=True):
                raise ValueError(f"Program coverage values disagree with {value_col}")
        bound_coverage = bound_coverage.set_index([sample_key, "program_id"], drop=False)
    else:
        if not {"eligible", "n_cells"}.issubset(source):
            raise ValueError("Generic sample summaries require eligible and n_cells coverage")
        if not pd.api.types.is_bool_dtype(source.eligible.dtype) or source.eligible.isna().any():
            raise ValueError("Source eligible must be complete boolean values")
        counts = _numeric(source.n_cells, "n_cells", missing=False)
        if (counts < 0).any() or not np.equal(counts, np.floor(counts)).all():
            raise ValueError("Source n_cells must be nonnegative integers")
        if ((counts == 0) & source.eligible.to_numpy()).any():
            raise ValueError("An eligible source measurement requires positive n_cells")

    index_samples = patients.set_index(unit_key)[index_sample_key].to_dict()
    selection = []
    for sample, block in source.groupby(sample_key, sort=False):
        unit = block[unit_key].iloc[0]
        selected = sample == index_samples[unit]
        selection.append(
            {
                "unit": unit,
                "sample": sample,
                "index_sample": index_samples[unit],
                "source_present": True,
                "selected": selected,
                "n_source_rows": len(block),
                "status": "selected" if selected else "excluded",
                "reason": None if selected else "not_index_sample",
            }
        )
    for unit, sample in index_samples.items():
        if sample not in sample_units.index:
            selection.append(
                {
                    "unit": unit,
                    "sample": sample,
                    "index_sample": sample,
                    "source_present": False,
                    "selected": False,
                    "n_source_rows": 0,
                    "status": "excluded",
                    "reason": "missing_index_sample",
                }
            )

    cohort = patients[[unit_key, index_sample_key, *clinical_columns]].copy()
    coverage_rows = []
    for spec, population in zip(feature_specs, spec_populations):
        output = []
        for unit, sample in patients[[unit_key, index_sample_key]].itertuples(
            index=False, name=None
        ):
            candidates = source.loc[source[sample_key].eq(sample)]
            reason = "missing_index_sample" if candidates.empty else None
            if population_key and not candidates.empty:
                candidates = candidates.loc[candidates[population_key].eq(population)]
                if candidates.empty:
                    reason = "missing_population"
            extra, value = {}, np.nan
            if reason is None:
                row = candidates.iloc[0]
                raw_value = row[spec["value_col"]]
                if is_program:
                    program_id = spec["value_col"][len("usage::") :]
                    details = bound_coverage.loc[(sample, program_id)]
                    extra = {f"source_{key}": value for key, value in details.items()}
                    if details["status"] != "ok":
                        reason = (
                            details["reason"] if _text(details["reason"]) else "source_ineligible"
                        )
                else:
                    extra = {
                        "source_eligible": bool(row.eligible),
                        "source_n_cells": int(row.n_cells),
                    }
                    if not row.eligible:
                        reason = "source_ineligible"
                if reason is None and not np.isfinite(raw_value):
                    reason = "missing_feature_value"
                if reason is None:
                    value = float(raw_value)
            output.append(value)
            coverage_rows.append(
                {
                    "unit": unit,
                    "sample": sample,
                    "feature": spec["name"],
                    "value_col": spec["value_col"],
                    "population": population,
                    "value": value,
                    "eligible": reason is None,
                    "status": "ok" if reason is None else "excluded",
                    "reason": reason,
                    **extra,
                }
            )
        cohort[spec["name"]] = output
    selected_table, coverage_table = pd.DataFrame(selection), pd.DataFrame(coverage_rows)
    for frame in (selected_table, coverage_table):
        frame["reason"] = frame["reason"].astype("string")
    coverage_table["population"] = coverage_table["population"].astype("string")
    retained = {
        "measurement": deepcopy(measurement),
        "source_measurement": actual,
        "index_definition": index_definition,
    }
    cohort.attrs = deepcopy(retained)
    audit = {
        **deepcopy(retained),
        "schema_version": "outcome_cohort_v1",
        "alignment": alignment,
        "sample_key": sample_key,
        "unit_key": unit_key,
        "index_sample_key": index_sample_key,
        "population_key": population_key,
        "feature_specs": deepcopy(feature_specs),
        "clinical_columns": list(clinical_columns),
        "n_units": len(cohort),
        "n_source_samples": len(sample_units),
        "n_index_samples_missing": int((~selected_table.source_present).sum()),
        "n_non_index_samples": int(selected_table.reason.eq("not_index_sample").sum()),
        "clinical_missing_counts": {key: int(cohort[key].isna().sum()) for key in clinical_columns},
        "status_counts": {
            str(key): int(value) for key, value in coverage_table.status.value_counts().items()
        },
        "reason_counts": {
            str(key): int(value)
            for key, value in coverage_table.reason.dropna().value_counts().items()
        },
        "source_kind": "program_sample_features" if is_program else "sample_summary",
        "scientific_validation": "NOT_EVALUATED",
        "review_required": True,
        "inference_level": "measurement_handoff_only",
        "valid_for_publication_inference": False,
        "claim_boundary": [
            "Index samples are declared, not selected or averaged using outcomes or measurements.",
            "Missing features and clinical values are retained; model-specific exclusions are not performed here.",
            "Source measurement declarations and disjoint identifiers do not establish clinical validity or outcome-free selection.",
            "Artifact hash and producer binding belong to the caller; this function checks table consistency only.",
        ],
    }
    return {
        "cohort": cohort,
        "selection": selected_table,
        "coverage": coverage_table,
        "audit": audit,
    }
