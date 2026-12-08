"""Pure numeric evaluation of declared candidates without method selection.

The reference defines the complete denominator. Source identities, provenance,
representation and supervision are declarations, not independently verified facts.
No statistical inference or evidence of biological accuracy is inferred here.
"""

from __future__ import annotations

import hashlib
import json
from copy import deepcopy
from decimal import Decimal, localcontext
from fractions import Fraction

import numpy as np
import pandas as pd

_REFERENCE = ["observation_id", "sample_id", "unit_id", "reference_value", "reference_status"]
_PREDICTIONS = [
    "candidate_id",
    "component_id",
    "observation_id",
    "prediction_value",
    "eligible",
    "source_status",
    "source_reason",
]
_CANDIDATES = [
    "candidate_id",
    "execution_status",
    "source_identity",
    "representation_id",
    "supervision_id",
    "quantity_id",
    "scale_id",
    "value_unit",
]
_COMPONENTS = ["candidate_id", "component_id", "component_kind"]
_COUNTS = [
    "n_expected",
    "n_units",
    "n_samples",
    "n_reference_defined",
    "n_reference_missing",
    "n_prediction_defined",
    "n_prediction_eligible_defined",
    "n_prediction_na",
    "n_missing_prediction_rows",
    "n_ineligible",
    "n_paired",
]
_EXECUTION = {"COMPLETED", "FAILED", "BLOCKED", "NOT_APPLICABLE"}


def _text(value):
    return isinstance(value, str) and bool(value.strip())


def _exact_dict(value, keys, name):
    if not isinstance(value, dict) or set(value) != set(keys):
        raise ValueError(f"{name} must declare exactly {sorted(keys)}")


def _validate_parameters(*, reference_contract, metric_specs, comparison_design):
    """Validate explicit evaluation settings without executing a candidate."""
    _exact_dict(
        reference_contract,
        {"target_id", "reference_kind", "quantity_id", "scale_id", "value_unit", "provenance"},
        "reference_contract",
    )
    if any(not _text(value) for value in reference_contract.values()):
        raise ValueError("reference_contract fields must be nonempty strings")
    if reference_contract["reference_kind"] not in {
        "synthetic_order",
        "external_fixed",
        "unavailable",
    }:
        raise ValueError("Unsupported reference_kind")
    _exact_dict(comparison_design, {"mode", "comparability"}, "comparison_design")
    if any(not _text(value) for value in comparison_design.values()):
        raise ValueError("comparison_design fields must be nonempty strings")
    if comparison_design["mode"] not in {"within_unit", "across_units"}:
        raise ValueError("mode must be within_unit or across_units")
    if comparison_design["comparability"] not in {"matched", "mixed_descriptive"}:
        raise ValueError("comparability must be matched or mixed_descriptive")
    if not isinstance(metric_specs, list) or not metric_specs:
        raise ValueError("metric_specs must be an explicit nonempty list")
    names = []
    for spec in metric_specs:
        _exact_dict(spec, {"name", "min_pairs"}, "metric specification")
        if not _text(spec["name"]) or spec["name"] not in {"signed_spearman", "mae", "rmse"}:
            raise ValueError("Unsupported numeric metric")
        minimum = 3 if spec["name"] == "signed_spearman" else 1
        if type(spec["min_pairs"]) is not int or spec["min_pairs"] < minimum:
            raise ValueError(f"{spec['name']} min_pairs must be an integer >= {minimum}")
        names.append(spec["name"])
    if len(names) != len(set(names)):
        raise ValueError("metric_specs must not contain duplicate names")


def _frame(value, columns, name):
    if (
        not isinstance(value, pd.DataFrame)
        or not value.columns.is_unique
        or set(value.columns) != set(columns)
    ):
        raise ValueError(f"{name} requires exactly the unique columns {columns}")
    return value.loc[:, columns].copy(deep=True).reset_index(drop=True)


def _strings(frame, columns, name):
    for column in columns:
        if not frame[column].map(_text).all():
            raise ValueError(f"{name}.{column} must contain nonempty string identities/labels")


def _numeric(series, name):
    if (
        not (
            pd.api.types.is_numeric_dtype(series.dtype)
            or pd.api.types.is_object_dtype(series.dtype)
        )
        or pd.api.types.is_bool_dtype(series.dtype)
        or pd.api.types.is_complex_dtype(series.dtype)
    ):
        raise ValueError(f"{name} must contain real numeric values, never boolean/date/complex")
    values = []
    for value in series:
        if value is None or value is pd.NA:
            values.append(np.nan)
        elif isinstance(value, (bool, np.bool_)) or not isinstance(
            value, (int, float, np.integer, np.floating)
        ):
            raise ValueError(f"{name} must contain real integer/float values or missing values")
        elif isinstance(value, (int, np.integer)):
            values.append(int(value))
        else:
            if np.isinf(value):
                raise ValueError(f"{name} values must be finite or missing")
            converted = float(value)
            if np.isfinite(value) and value.as_integer_ratio() != converted.as_integer_ratio():
                raise ValueError(f"{name} floating precision exceeds the lossless scalar contract")
            values.append(converted)
    # Preserve integers and floats as separate scalar types through joins and
    # concatenation. Their differences can be smaller than a float64 ULP.
    return pd.array(values, dtype=object)


def _exact_ranks(values):
    """Average tied ranks without coercing Python integers to floating point."""
    ordered = sorted(range(len(values)), key=values.__getitem__)
    ranks = np.empty(len(values), dtype=float)
    first = 0
    while first < len(ordered):
        last = first + 1
        while last < len(ordered) and values[ordered[last]] == values[ordered[first]]:
            last += 1
        ranks[ordered[first:last]] = (first + 1 + last) / 2
        first = last
    return ranks


def _validate_reference(reference, *, reference_contract, comparison_design):
    """Return an owned canonical reference; planners may call this before any fit.

    Parameter dictionaries are validated here as well, using a minimal metric
    declaration solely to reuse the same metadata validation as the full helper.
    """
    _validate_parameters(
        reference_contract=reference_contract,
        metric_specs=[{"name": "mae", "min_pairs": 1}],
        comparison_design=comparison_design,
    )
    frame = _frame(reference, _REFERENCE, "reference")
    _strings(frame, ["observation_id", "sample_id", "unit_id", "reference_status"], "reference")
    if frame.observation_id.duplicated().any():
        raise ValueError("reference observation_id must be unique")
    if frame.groupby("sample_id").unit_id.nunique().gt(1).any():
        raise ValueError("Each reference sample must map to exactly one independent unit")
    if not frame.reference_status.isin(["available", "unavailable"]).all():
        raise ValueError("reference_status must be available or unavailable")
    frame["reference_value"] = _numeric(frame.reference_value, "reference_value")
    if not np.array_equal(frame.reference_status.eq("available"), frame.reference_value.notna()):
        raise ValueError(
            "reference available status must match finite values; unavailable must be NA"
        )
    if (
        reference_contract["reference_kind"] == "unavailable"
        and frame.reference_value.notna().any()
    ):
        raise ValueError("An unavailable reference_kind requires all reference values to be NA")
    if comparison_design["mode"] == "across_units" and frame.unit_id.duplicated().any():
        raise ValueError(
            "across_units requires exactly one observation per unit; no implicit averaging"
        )
    return frame


def _validate_inputs(reference, predictions, candidates, components, options):
    _validate_parameters(**options)
    ref = _validate_reference(
        reference,
        reference_contract=options["reference_contract"],
        comparison_design=options["comparison_design"],
    )
    pred = _frame(predictions, _PREDICTIONS, "predictions")
    cand = _frame(candidates, _CANDIDATES, "candidates")
    comp = _frame(components, _COMPONENTS, "components")
    _strings(cand, _CANDIDATES, "candidates")
    _strings(comp, _COMPONENTS, "components")
    _strings(
        pred, ["candidate_id", "component_id", "observation_id", "source_status"], "predictions"
    )
    if not pred.source_reason.map(lambda value: isinstance(value, str)).all():
        raise ValueError("source_reason must contain strings; an empty reason is allowed")
    if cand.empty or cand.candidate_id.duplicated().any():
        raise ValueError("candidates must declare unique candidate IDs and cannot be empty")
    if not cand.execution_status.isin(_EXECUTION).all():
        raise ValueError("Unsupported candidate execution_status")
    if comp.duplicated(["candidate_id", "component_id"]).any():
        raise ValueError("components require unique candidate/component identities")
    if pred.duplicated(["candidate_id", "component_id", "observation_id"]).any():
        raise ValueError("predictions require unique candidate/component/observation identities")
    if not set(comp.candidate_id).issubset(cand.candidate_id):
        raise ValueError("components contain an unknown candidate")
    if not set(zip(pred.candidate_id, pred.component_id)).issubset(
        set(zip(comp.candidate_id, comp.component_id))
    ):
        raise ValueError("predictions contain an unknown candidate/component")
    if not set(pred.observation_id).issubset(ref.observation_id):
        raise ValueError("predictions contain an unknown observation")
    if not pred.eligible.map(lambda value: isinstance(value, (bool, np.bool_))).all():
        raise ValueError("eligible must contain complete boolean values")
    pred["eligible"] = pred.eligible.astype(bool)
    pred["prediction_value"] = _numeric(pred.prediction_value, "prediction_value")
    successful = set(cand.loc[cand.execution_status.eq("COMPLETED"), "candidate_id"])
    if not set(pred.candidate_id).issubset(successful):
        raise ValueError("Noncompleted candidates cannot supply predictions")
    if options["comparison_design"]["comparability"] == "matched":
        if cand.representation_id.nunique() != 1 or cand.supervision_id.nunique() != 1:
            raise ValueError(
                "matched comparison requires identical representation and supervision declarations"
            )
    if any(spec["name"] in {"mae", "rmse"} for spec in options["metric_specs"]):
        for name in ["quantity_id", "scale_id", "value_unit"]:
            if not cand[name].eq(options["reference_contract"][name]).all():
                raise ValueError(
                    "MAE/RMSE require the same quantity, scale and unit as the reference"
                )
    return ref, pred, cand, comp


def _measure(block, spec, counts, unavailable):
    if unavailable:
        return np.nan, unavailable
    if counts["n_expected"] == 0:
        return np.nan, "empty_reference"
    if counts["n_reference_defined"] == 0:
        return np.nan, "reference_unavailable"
    if counts["n_paired"] < spec["min_pairs"]:
        return np.nan, "insufficient_pairs"
    pairs = block.loc[block.paired]
    truth, prediction = pairs.reference_value, pairs.prediction_value
    if spec["name"] == "signed_spearman":
        if truth.nunique() < 2:
            return np.nan, "constant_reference"
        if prediction.nunique() < 2:
            return np.nan, "constant_prediction"
        value = float(
            np.corrcoef(_exact_ranks(truth.tolist()), _exact_ranks(prediction.tolist()))[0, 1]
        )
    else:
        errors = [
            abs(Fraction(p) - Fraction(t)) for p, t in zip(prediction.tolist(), truth.tolist())
        ]
        try:
            if spec["name"] == "mae":
                value = float(sum(errors, Fraction(0)) / len(errors))
            else:
                mean_square = sum((error * error for error in errors), Fraction(0)) / len(errors)
                # Squaring a representable error may overflow a float. Only the
                # final RMSE is converted; high precision avoids that overflow.
                with localcontext() as context:
                    context.prec = 80
                    value = float(
                        (Decimal(mean_square.numerator) / Decimal(mean_square.denominator)).sqrt()
                    )
        except OverflowError:
            return np.nan, "numeric_out_of_range"
        if value == 0 and any(errors):
            return np.nan, "numeric_out_of_range"
    if not np.isfinite(value):
        return np.nan, "numeric_out_of_range"
    return value, "ok" if counts["n_paired"] == counts["n_expected"] else "partial"


def evaluate_numeric_candidates(
    reference,
    predictions,
    candidates,
    components,
    *,
    reference_contract,
    metric_specs,
    comparison_design,
):
    """Evaluate all declared components against one complete reference roster.

    Inputs use exact normalized schemas. ``within_unit`` retains a separate row
    per independent unit; ``across_units`` requires one observation per unit and
    produces a single descriptive scope. No pooled-cell summary, scalar lineage
    reduction, reorientation, fitted calibration, winner, confidence interval or
    p-value is produced. Finite ineligible values remain visible but are excluded
    from paired metrics. Missing rows are retained with explicit provenance.

    Returned ``metrics``, ``coverage`` and ``observations`` tables retain all
    candidates/components and the complete reference denominator. A failed or
    component-less result has unknown prediction coverage, never measured zero.
    An empty reference has a single unassigned-unit placeholder, not an invented
    biological unit. ``audit`` records declarations and computation limitations.
    """
    options = dict(
        reference_contract=reference_contract,
        metric_specs=metric_specs,
        comparison_design=comparison_design,
    )
    ref, pred, cand, comp = _validate_inputs(
        reference, predictions, candidates, components, options
    )
    observations, coverages, metrics = [], [], []
    mode = comparison_design["mode"]
    for candidate in cand.to_dict(orient="records"):
        cid = candidate["candidate_id"]
        declared = comp.loc[comp.candidate_id.eq(cid)].to_dict(orient="records")
        for component in declared or [{"component_id": None, "component_kind": None}]:
            component_id = component["component_id"]
            common = {
                **candidate,
                "component_id": component_id,
                "component_kind": component["component_kind"],
                "target_id": reference_contract["target_id"],
                "mode": mode,
                "comparability": comparison_design["comparability"],
            }
            unavailable = (
                candidate["execution_status"].lower()
                if candidate["execution_status"] != "COMPLETED"
                else ("no_components" if component_id is None else "")
            )
            selected = pred.loc[pred.candidate_id.eq(cid) & pred.component_id.eq(component_id)]
            block = ref.merge(
                selected.drop(columns=["candidate_id", "component_id"]),
                on="observation_id",
                how="left",
                validate="one_to_one",
                indicator=True,
            )
            block["prediction_row_present"] = block.pop("_merge").eq("both")
            block["eligible"] = pd.array(block.eligible, dtype="boolean")
            block["source_status"] = block.source_status.where(block.prediction_row_present, None)
            block["source_reason"] = block.source_reason.where(block.prediction_row_present, None)
            present = block.prediction_row_present.to_numpy()
            finite = block.prediction_value.notna().to_numpy()
            eligible = block.eligible.fillna(False).to_numpy(dtype=bool)
            block["paired"] = block.reference_value.notna() & present & finite & eligible
            block["prediction_status"] = np.select(
                [~present, ~eligible, ~finite],
                ["missing_prediction_row", "source_ineligible", "prediction_na"],
                default="available",
            )
            if unavailable:
                block["prediction_status"] = unavailable
            for name, value in common.items():
                block[name] = value
            block["reference_value"] = block.reference_value.astype(object)
            block["prediction_value"] = block.prediction_value.astype(object)
            observations.append(block)
            groups = (
                [(None, block)]
                if mode == "across_units" or block.empty
                else list(block.groupby("unit_id", sort=True, observed=True))
            )
            for unit_id, group in groups:
                measured = group.prediction_row_present
                finite = group.prediction_value.notna().to_numpy()
                eligible = group.eligible.fillna(False).to_numpy(dtype=bool)
                counts = dict(
                    n_expected=len(group),
                    n_units=group.unit_id.nunique(),
                    n_samples=group.sample_id.nunique(),
                    n_reference_defined=int(group.reference_value.notna().sum()),
                    n_reference_missing=int(group.reference_value.isna().sum()),
                    n_prediction_defined=int(finite.sum()),
                    n_prediction_eligible_defined=int((finite & eligible).sum()),
                    n_prediction_na=int((measured & ~finite).sum()),
                    n_missing_prediction_rows=int((~measured).sum()),
                    n_ineligible=int((measured & ~eligible).sum()),
                    n_paired=int(group.paired.sum()),
                )
                if unavailable:
                    for key in _COUNTS[5:]:
                        counts[key] = np.nan
                shared = {**common, "unit_id": unit_id, **counts}
                status = unavailable or (
                    "empty_reference"
                    if not len(group)
                    else ("complete" if counts["n_paired"] == len(group) else "partial")
                )
                coverages.append({**shared, "status": status})
                for spec in metric_specs:
                    value, status = _measure(group, spec, counts, unavailable)
                    metrics.append(
                        {
                            **shared,
                            "metric": spec["name"],
                            "min_pairs": spec["min_pairs"],
                            "value": value,
                            "status": status,
                            "reason": "" if status in {"ok", "partial"} else status,
                        }
                    )
    result = {
        "metrics": pd.DataFrame(metrics),
        "coverage": pd.DataFrame(coverages),
        "observations": pd.concat(observations, ignore_index=True),
    }
    # Explicit nullable text prevents an all-NA identifier/status column from
    # becoming an inferred floating-point column after table JSON round-trip.
    text_columns = set(_CANDIDATES + _COMPONENTS) | {
        "observation_id",
        "sample_id",
        "unit_id",
        "reference_status",
        "source_status",
        "source_reason",
        "prediction_status",
        "target_id",
        "mode",
        "comparability",
        "metric",
        "status",
        "reason",
    }
    for frame in result.values():
        for column in text_columns.intersection(frame.columns):
            frame[column] = pd.array(frame[column], dtype="string")
    # Nullable integer counts preserve unknown coverage when saved and read back.
    for name in ["metrics", "coverage"]:
        for column in _COUNTS:
            result[name][column] = pd.array(result[name][column], dtype="Int64")
    canonical = ref.sort_values("observation_id").to_dict(orient="records")
    for row in canonical:
        if pd.isna(row["reference_value"]):
            row["reference_value"] = None
    result["audit"] = {
        "schema_version": "numeric_candidate_evaluation_v1",
        **deepcopy(options),
        "reference_content_sha256": hashlib.sha256(
            json.dumps(canonical, sort_keys=True, allow_nan=False).encode()
        ).hexdigest(),
        "candidates": cand.to_dict(orient="records"),
        "components": comp.to_dict(orient="records"),
        "source_identity_status": "caller_declared_not_independently_verified",
        "reference_freeze_status": "content_fingerprinted; prior_freeze_and_nonleakage_not_verified",
        "scientific_validation": "NOT_EVALUATED",
        "valid_for_publication_inference": False,
        "inference_level": "descriptive_numeric_evaluation",
        "denominator": "complete_reference_roster_per_candidate_component_and_declared_scope",
        "coverage_counts": "n_prediction_defined includes finite ineligible values; n_paired excludes them; missingness counts can overlap",
        "missing_policy": "retain_rows_and_reasons; never_impute_or_inner_join",
        "component_policy": "retain_every_declared_component; no_selection_averaging_or_rank_reversal",
        "limitations": [
            "Declarations do not prove independent source provenance or absence of training overlap.",
            "No confidence intervals, p-values, winner or biological validity assessment.",
            "Different representation or supervision remains mixed_descriptive.",
            "Unit identifiers alone do not establish independent sampling.",
        ],
    }
    return result
