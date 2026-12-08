"""Outcome-free patient features and portable, fixed logistic prediction.

No parameter is learned, imputed, selected or calibrated here. Unit exclusion
checks concern declared identifiers; they do not verify undisclosed development
data, patient aliases, measurement provenance or clinical applicability.
"""

from __future__ import annotations

import hashlib
import json
from copy import deepcopy
from math import fsum
from numbers import Real

import numpy as np
import pandas as pd
import scipy
from scipy.special import expit

_FEATURE_PARAMETERS = {
    "sample_key",
    "unit_key",
    "population_key",
    "feature_specs",
    "index_definition",
    "measurement",
}
_MEASUREMENT_FIELDS = {
    "definition",
    "version",
    "source",
    "origin",
    "unit_namespace",
    "prediction_time",
    "feature_timing",
}
_MODEL_FIELDS = {
    "schema_version",
    "model_id",
    "version",
    "source",
    "intended_use",
    "unit_namespace",
    "measurement_id",
    "index_definition",
    "outcome",
    "features",
    "intercept",
    "baseline_probability",
    "development_roles",
}
_ROLES = (
    "feature_discovery",
    "preprocessing",
    "model_fitting",
    "hyperparameter_tuning",
    "probability_calibration",
    "threshold_selection",
    "model_selection",
)
_PREDICTION_COLUMNS = [
    "unit_id",
    "sample_id",
    "probability",
    "baseline_probability",
    "eligible",
    "source_status",
    "source_reason",
]
_FEATURE_SCHEMA = "prediction_features_v1"
_PREDICTION_SCHEMA = "frozen_logistic_prediction_v1"
_CLAIM = (
    "Fixed declared predictor and measurement; identifiers, timing, development roles "
    "and applicability are declarations, not independently verified clinical validity"
)
_PROGRAM_SOURCE_FIELDS = {
    "definition_id",
    "feature_definition",
    "feature_cols",
    "reference_manifest_sha256",
    "discovery_roles_recorded",
    "discovery_patient_ids",
    "query_patient_ids",
    "unit_overlap",
    "sample_overlap",
    "cell_overlap",
}
_SOURCE_ENVELOPES = {"measurement", "source_measurement", "evaluation", "provenance"}
_SOURCE_DECLARATION_FIELDS = (
    _SOURCE_ENVELOPES | _MEASUREMENT_FIELDS | _PROGRAM_SOURCE_FIELDS | {"kind", "evaluation_role"}
)


def _text(value):
    return isinstance(value, str) and bool(value.strip())


def _missing(value):
    return (
        value is None
        or value is pd.NA
        or (isinstance(value, (float, np.floating)) and np.isnan(value))
    )


def _canonical(value):
    """Encode numeric types and finite floating values exactly across table roundtrips."""
    if _missing(value):
        return ["missing"]
    if isinstance(value, (bool, np.bool_)):
        return ["bool", bool(value)]
    if isinstance(value, (int, np.integer)):
        return ["int", str(int(value))]
    if isinstance(value, (float, np.floating)):
        if not np.isfinite(value):
            raise ValueError("Infinite values cannot enter prediction content hashes")
        converted = float(value)
        if value.as_integer_ratio() != converted.as_integer_ratio():
            raise ValueError("Prediction content exceeds supported float64 precision")
        return ["float", converted.hex()]
    if isinstance(value, str):
        return ["str", value]
    if isinstance(value, dict):
        if any(not isinstance(key, str) for key in value):
            raise ValueError("Prediction audit keys must be strings")
        return ["dict", [[key, _canonical(value[key])] for key in sorted(value)]]
    if isinstance(value, (list, tuple)):
        return ["list", [_canonical(item) for item in value]]
    raise ValueError(f"Unsupported prediction content type: {type(value).__name__}")


def _digest(value):
    return hashlib.sha256(
        json.dumps(
            _canonical(value), ensure_ascii=False, separators=(",", ":"), allow_nan=False
        ).encode()
    ).hexdigest()


def _frame_digest(frame):
    """Bind ordered columns and typed row values; canonical identities live in columns."""
    if not isinstance(frame, pd.DataFrame) or not frame.columns.is_unique:
        raise ValueError("Bound output must be a DataFrame with unique columns")
    return _digest(
        {
            "columns": frame.columns.tolist(),
            "rows": [list(row) for row in frame.itertuples(index=False, name=None)],
        }
    )


def _exact(value, keys, name):
    if not isinstance(value, dict) or set(value) != set(keys):
        raise ValueError(f"{name} requires exactly {sorted(keys)}")


def _string_values(values, name, *, unique=False):
    items = list(values)
    if any(not _text(value) for value in items) or (unique and len(set(items)) != len(items)):
        raise ValueError(
            f"{name} requires complete nonempty string identifiers"
            + (" without duplicates" if unique else "")
        )


def _number(value, name, *, missing=False):
    if missing and _missing(value):
        return np.nan
    if isinstance(value, (bool, np.bool_)) or not isinstance(
        value, (int, float, np.integer, np.floating)
    ):
        raise ValueError(
            f"{name} must contain real numeric values" + (" or missing values" if missing else "")
        )
    try:
        converted = float(value)
    except (ValueError, OverflowError) as exc:
        raise ValueError(f"{name} is outside finite float64 range") from exc
    if not np.isfinite(converted):
        raise ValueError(f"{name} must be finite" + (" or missing" if missing else ""))
    if isinstance(value, (int, np.integer)):
        exact = int(converted) == int(value)
    else:
        exact = value.as_integer_ratio() == converted.as_integer_ratio()
    if not exact:
        raise ValueError(f"{name} must be exactly representable as float64")
    return converted


def _table(value, columns, name, *, empty=True):
    if (
        not isinstance(value, pd.DataFrame)
        or not value.columns.is_unique
        or set(value.columns) != set(columns)
        or (not empty and value.empty)
    ):
        raise ValueError(
            f"{name} requires exactly columns {columns}"
            + (" and at least one row" if not empty else "")
        )
    result = value.loc[:, columns].copy(deep=True).reset_index(drop=True)
    result.attrs = {}
    return result


def _validate_source_declarations(declarations, measurement):
    """Refuse explicit incompatible evidence instead of replacing it by a declaration."""
    if not isinstance(declarations, dict) or set(declarations) - _SOURCE_DECLARATION_FIELDS:
        raise ValueError("Source declarations must contain recognized provenance fields")
    try:
        json.dumps(declarations, allow_nan=False)
        _digest(declarations)
    except (ValueError, TypeError) as exc:
        raise ValueError("Source declarations must contain finite JSON metadata") from exc
    for key in _SOURCE_ENVELOPES & set(declarations):
        if declarations[key] is not None and not isinstance(declarations[key], dict):
            raise ValueError(f"Source {key} must be a metadata object or null")

    def inspect(value):
        if isinstance(value, (list, tuple)):
            for item in value:
                inspect(item)
        elif isinstance(value, dict):
            if any(not _text(key) for key in value):
                raise ValueError("Source declaration keys must be nonempty strings")
            if _PROGRAM_SOURCE_FIELDS & set(value) or value.get("kind") in (
                "program_sample_features",
                "program_projection",
                "program_reference",
                "program_fit",
            ):
                raise ValueError(
                    "Program/discovery source transport is unsupported by frozen prediction"
                )
            if "origin" in value and value["origin"] != "external_fixed":
                raise ValueError("Source measurement origin must remain external_fixed")
            if "evaluation_role" in value and value["evaluation_role"] != "independent_evaluation":
                raise ValueError(
                    "Source development/discovery or unknown evaluation role cannot be relabelled"
                )
            for item in value.values():
                inspect(item)

    inspect(declarations)
    actual_measurements = [declarations]
    actual_measurements.extend(
        declarations[key]
        for key in ("measurement", "source_measurement")
        if isinstance(declarations.get(key), dict)
    )
    for actual in actual_measurements:
        for key in set(actual) & set(measurement):
            if actual[key] != measurement[key]:
                raise ValueError(
                    f"Source measurement {key} cannot change in the prediction declaration"
                )


def _validate_feature_parameters(parameters):
    """Shared planner/direct validation without reading a cohort or any outcome."""
    _exact(parameters, _FEATURE_PARAMETERS, "Prediction feature parameters")
    for key in ("sample_key", "unit_key", "index_definition"):
        if not _text(parameters[key]):
            raise ValueError(f"{key} must be nonempty text")
    selectors = [parameters["sample_key"], parameters["unit_key"]]
    population = parameters["population_key"]
    if population is not None:
        if not _text(population):
            raise ValueError("population_key must be None or nonempty text")
        selectors.append(population)
    if len(set(selectors)) != len(selectors) or set(selectors) & {"eligible", "n_cells"}:
        raise ValueError("Metadata selectors must be distinct and not coverage columns")
    specs = parameters["feature_specs"]
    if not isinstance(specs, list) or not specs:
        raise ValueError("feature_specs must be a nonempty list")
    names = []
    for spec in specs:
        _exact(spec, {"name", "value_col", "population"}, "Feature specification")
        if not _text(spec["name"]) or not _text(spec["value_col"]):
            raise ValueError("Feature names and source columns must be nonempty text")
        if spec["value_col"] in {"definition_id", "feature_definition"} or spec[
            "value_col"
        ].startswith("usage::"):
            raise ValueError(
                "Program/discovered feature transport is unsupported by frozen prediction"
            )
        if spec["name"] in {"unit_id", "sample_id"} or spec["value_col"] in set(selectors) | {
            "eligible",
            "n_cells",
        }:
            raise ValueError("Feature columns must not overwrite identity or coverage columns")
        if (population is None and spec["population"] is not None) or (
            population is not None and not _text(spec["population"])
        ):
            raise ValueError("Feature population must match the explicit population_key contract")
        names.append(spec["name"])
    if len(set(names)) != len(names):
        raise ValueError("Prepared feature names must be unique")
    measurement = parameters["measurement"]
    _exact(measurement, _MEASUREMENT_FIELDS, "measurement")
    if any(not _text(value) for value in measurement.values()):
        raise ValueError("measurement fields must be nonempty text")
    if (
        measurement["origin"] != "external_fixed"
        or measurement["feature_timing"] != "known_at_index"
    ):
        raise ValueError("Prediction requires external_fixed measurements known_at_index")


def _measurement_id(parameters):
    """Identify the complete fixed feature recipe independently of cohort membership."""
    _validate_feature_parameters(parameters)
    return _digest({"schema_version": "prediction_measurement_v1", **parameters})


def prepare_prediction_features(
    table,
    roster,
    *,
    sample_key,
    unit_key,
    population_key,
    feature_specs,
    index_definition,
    measurement,
):
    """Prepare one outcome-free row per declared patient and explicit index sample.

    Source columns are restricted to the declared selectors, feature values and
    eligible/n_cells. The exact roster contains unit_id/index_sample_id, including
    units without any source rows. No visit substitution or implicit intersection
    occurs. Missing and ineligible features remain unavailable. Source feature
    values must be real, finite or missing and losslessly representable in float64.
    Relevant source metadata is retained and hashed. Explicit conflicting source
    measurement or discovery provenance cannot be overwritten by external_fixed;
    discovered-program transport requires a separate supported handoff.
    """
    parameters = {
        key: deepcopy(value) for key, value in locals().items() if key not in {"table", "roster"}
    }
    _validate_feature_parameters(parameters)
    value_columns = list(dict.fromkeys(spec["value_col"] for spec in feature_specs))
    selectors = [sample_key, unit_key, *([population_key] if population_key else [])]
    source = _table(
        table, [*selectors, *value_columns, "eligible", "n_cells"], "Source feature table"
    )
    source_declarations = deepcopy(
        {key: value for key, value in table.attrs.items() if key in _SOURCE_DECLARATION_FIELDS}
    )
    _validate_source_declarations(source_declarations, measurement)
    patients = _table(roster, ["unit_id", "index_sample_id"], "Prediction roster", empty=False)
    for column in selectors:
        _string_values(source[column], column)
    for column in patients:
        _string_values(patients[column], f"roster.{column}", unique=True)
    if set(source[unit_key]) - set(patients.unit_id):
        raise ValueError("Source units must all belong to the complete prediction roster")
    if source.groupby(sample_key, observed=True)[unit_key].nunique().gt(1).any():
        raise ValueError("Each sample must belong to exactly one unit")
    group_keys = [sample_key, *([population_key] if population_key else [])]
    if source.duplicated(group_keys).any():
        raise ValueError("Source sample/population rows must be unique; no automatic pooling")
    if any(not isinstance(value, (bool, np.bool_)) for value in source.eligible):
        raise ValueError("Source eligible must contain complete boolean values")
    counts = []
    for value in source.n_cells:
        if (
            isinstance(value, (bool, np.bool_))
            or not isinstance(value, Real)
            or not np.isfinite(value)
            or value < 0
            or int(value) != value
            or value > np.iinfo(np.int64).max
        ):
            raise ValueError("Source n_cells must contain nonnegative int64 cell counts")
        counts.append(int(value))
    source["n_cells"] = pd.array(counts, dtype="Int64")
    if any(flag and count == 0 for flag, count in zip(source.eligible, counts)):
        raise ValueError("An eligible source measurement requires positive n_cells")
    for column in value_columns:
        source[column] = [
            _number(value, f"Source feature {column}", missing=True) for value in source[column]
        ]
    sample_units = (
        source[[sample_key, unit_key]].drop_duplicates().set_index(sample_key)[unit_key].to_dict()
    )
    for patient in patients.itertuples(index=False):
        if (
            patient.index_sample_id in sample_units
            and sample_units[patient.index_sample_id] != patient.unit_id
        ):
            raise ValueError("Declared index sample belongs to a different unit")
    index_by_unit = dict(zip(patients.unit_id, patients.index_sample_id))
    selection = []
    for sample, unit in sample_units.items():
        is_index = sample == index_by_unit[unit]
        selection.append(
            {
                "unit_id": unit,
                "sample_id": sample,
                "index_sample_id": index_by_unit[unit],
                "is_index": is_index,
                "source_present": True,
                "status": "selected" if is_index else "excluded",
                "reason": None if is_index else "not_index_sample",
            }
        )
    for patient in patients.itertuples(index=False):
        if patient.index_sample_id not in sample_units:
            selection.append(
                {
                    "unit_id": patient.unit_id,
                    "sample_id": patient.index_sample_id,
                    "index_sample_id": patient.index_sample_id,
                    "is_index": True,
                    "source_present": False,
                    "status": "excluded",
                    "reason": "missing_index_sample",
                }
            )
    predictors = patients.rename(columns={"index_sample_id": "sample_id"}).copy()
    coverage = []
    for spec in feature_specs:
        output = []
        for patient in patients.itertuples(index=False):
            sample = patient.index_sample_id
            selected = source.loc[source[sample_key].eq(sample)]
            reason = "missing_index_sample" if selected.empty else None
            if population_key and reason is None:
                selected = selected.loc[selected[population_key].eq(spec["population"])]
                if selected.empty:
                    reason = "missing_population"
            value, source_value, count, source_eligible = np.nan, np.nan, pd.NA, pd.NA
            if reason is None:
                row = selected.iloc[0]
                count, source_eligible, source_value = (
                    int(row.n_cells),
                    bool(row.eligible),
                    float(row[spec["value_col"]]),
                )
                if not source_eligible:
                    reason = "source_ineligible"
                elif np.isnan(source_value):
                    reason = "missing_feature_value"
                else:
                    value = source_value
            output.append(value)
            coverage.append(
                {
                    "unit_id": patient.unit_id,
                    "sample_id": sample,
                    "feature": spec["name"],
                    "value_col": spec["value_col"],
                    "population": spec["population"],
                    "value": value,
                    "source_value": source_value,
                    "n_cells": count,
                    "source_eligible": source_eligible,
                    "eligible": reason is None,
                    "status": "ok" if reason is None else "excluded",
                    "reason": reason,
                }
            )
        predictors[spec["name"]] = np.asarray(output, dtype=float)
    selection = pd.DataFrame(selection)
    coverage = pd.DataFrame(coverage)
    for frame in (selection, coverage):
        frame["reason"] = frame.reason.astype("string")
    coverage["population"] = coverage.population.astype("string")
    coverage["n_cells"] = coverage.n_cells.astype("Int64")
    coverage["source_eligible"] = coverage.source_eligible.astype("boolean")
    audit = {
        "schema_version": _FEATURE_SCHEMA,
        "parameters": parameters,
        "measurement_id": _measurement_id(parameters),
        "roster": predictors[["unit_id", "sample_id"]].to_dict(orient="records"),
        "source_sha256": _frame_digest(table),
        "source_declarations": source_declarations,
        "source_declarations_sha256": _digest(source_declarations),
        "roster_sha256": _frame_digest(roster),
        "predictors_sha256": _frame_digest(predictors),
        "selection_sha256": _frame_digest(selection),
        "coverage_sha256": _frame_digest(coverage),
        "n_units": len(predictors),
        "n_source_samples": len(sample_units),
        "feature_names": [spec["name"] for spec in feature_specs],
        "scientific_validation": "NOT_EVALUATED",
        "claim_boundary": _CLAIM,
    }
    audit["feature_preparation_id"] = _digest(audit)
    return {"predictors": predictors, "selection": selection, "coverage": coverage, "audit": audit}


def _verify_feature_audit(audit):
    if (
        not isinstance(audit, dict)
        or audit.get("schema_version") != _FEATURE_SCHEMA
        or audit.get("scientific_validation") != "NOT_EVALUATED"
    ):
        raise ValueError("Requires a prediction feature preparation audit")
    if audit.get("feature_preparation_id") != _digest(
        {key: value for key, value in audit.items() if key != "feature_preparation_id"}
    ):
        raise ValueError("Feature preparation audit content hash does not match")
    parameters = audit.get("parameters")
    _validate_feature_parameters(parameters)
    declarations = audit.get("source_declarations")
    _validate_source_declarations(declarations, parameters["measurement"])
    if audit.get("source_declarations_sha256") != _digest(declarations):
        raise ValueError("Feature preparation source declarations hash does not match")
    if audit.get("measurement_id") != _measurement_id(parameters):
        raise ValueError("Feature preparation measurement binding does not match")
    names = [spec["name"] for spec in parameters["feature_specs"]]
    if audit.get("feature_names") != names:
        raise ValueError("Feature preparation names do not match its definition")
    roster = audit.get("roster")
    if not isinstance(roster, list) or not roster:
        raise ValueError("Preparation audit requires its complete unit/sample roster")
    for row in roster:
        _exact(row, {"unit_id", "sample_id"}, "Prepared roster row")
    for key in ("unit_id", "sample_id"):
        _string_values([row[key] for row in roster], f"audit.roster.{key}", unique=True)
    if audit.get("n_units") != len(roster):
        raise ValueError("Preparation audit unit count does not match roster")
    return parameters


def _validate_model_parameters(model):
    """Validate a portable frozen model; never load pickles or run callbacks."""
    _exact(model, _MODEL_FIELDS, "Frozen logistic model")
    if model["schema_version"] != "frozen_logistic_v1":
        raise ValueError("Requires frozen_logistic_v1")
    for key in (
        "model_id",
        "version",
        "source",
        "intended_use",
        "unit_namespace",
        "index_definition",
    ):
        if not _text(model[key]):
            raise ValueError(f"model.{key} must be nonempty text")
    identity = model["measurement_id"]
    if (
        not isinstance(identity, str)
        or len(identity) != 64
        or any(char not in "0123456789abcdef" for char in identity)
    ):
        raise ValueError("model.measurement_id must be a sha256 identity")
    _exact(model["outcome"], {"definition", "positive_definition", "window"}, "Model outcome")
    if any(not _text(value) for value in model["outcome"].values()):
        raise ValueError("Model outcome fields must be nonempty text")
    features = model["features"]
    if not isinstance(features, list) or not features:
        raise ValueError("Model features must be a nonempty fixed list")
    names = []
    for feature in features:
        _exact(feature, {"name", "coefficient", "center", "scale"}, "Model feature")
        if not _text(feature["name"]) or feature["name"] in {"unit_id", "sample_id"}:
            raise ValueError("Model feature names must be nonempty and distinct from identifiers")
        names.append(feature["name"])
        for key in ("coefficient", "center", "scale"):
            value = _number(feature[key], f"Model feature {key}")
            if key == "scale" and value <= 0:
                raise ValueError("Model feature scale must be positive")
    if len(set(names)) != len(names):
        raise ValueError("Model feature names must be unique")
    _number(model["intercept"], "Model intercept")
    baseline = _number(model["baseline_probability"], "Model baseline_probability")
    if not 0 <= baseline <= 1:
        raise ValueError("Model baseline_probability must lie in [0, 1]")
    roles = model["development_roles"]
    _exact(roles, _ROLES, "Model development_roles")
    for role in _ROLES:
        declaration = roles[role]
        _exact(declaration, {"status", "unit_ids", "source"}, f"Development role {role}")
        if (
            not isinstance(declaration["status"], str)
            or declaration["status"] not in {"recorded", "not_used", "unknown"}
            or not _text(declaration["source"])
        ):
            raise ValueError(f"Development role {role} requires status and a source explanation")
        units = declaration["unit_ids"]
        if not isinstance(units, list):
            raise ValueError("Development unit_ids must be explicit lists")
        _string_values(units, f"development_roles.{role}.unit_ids", unique=True)
        if bool(units) != (declaration["status"] == "recorded"):
            raise ValueError(
                "Recorded roles require nonempty unit IDs; unknown/not_used roles require empty lists"
            )
    try:
        json.dumps(model, allow_nan=False)
    except (ValueError, TypeError) as exc:
        raise ValueError("Frozen model must contain finite portable JSON values") from exc


def _development_checks(model, roster):
    units = sorted(
        {unit for role in _ROLES for unit in model["development_roles"][role]["unit_ids"]}
    )
    overlap = sorted(set(units) & {row["unit_id"] for row in roster})
    if overlap:
        raise ValueError(f"Known development/evaluation unit overlap: {overlap}")
    return {
        "roles": deepcopy(model["development_roles"]),
        "known_development_unit_ids": units,
        "overlap_unit_ids": overlap,
        "unknown_roles": [
            role for role in _ROLES if model["development_roles"][role]["status"] == "unknown"
        ],
    }


def _model_linkage(model, feature_audit):
    parameters = _verify_feature_audit(feature_audit)
    _validate_model_parameters(model)
    if model["measurement_id"] != feature_audit["measurement_id"]:
        raise ValueError("Frozen model measurement_id does not match prepared features")
    if model["unit_namespace"] != parameters["measurement"]["unit_namespace"]:
        raise ValueError("Model and measurements require the same unit namespace")
    if model["index_definition"] != parameters["index_definition"]:
        raise ValueError("Model and feature index definitions disagree")
    if [feature["name"] for feature in model["features"]] != feature_audit["feature_names"]:
        raise ValueError("Model features must exactly match the complete prepared feature order")
    return parameters, _development_checks(model, feature_audit["roster"])


def predict_frozen_logistic(predictors, audit, model):
    """Apply only the frozen standardization, linear rule and scipy.special.expit.

    Every declared patient is retained. Missing features yield missing model
    probabilities, without replacing them by the fixed baseline probability.
    All known development roles exclude overlapping patients before prediction,
    including patients with no usable measurements. Unknown roles are explicitly
    unverified and must not enter independent evaluation. Finite extreme logits
    may map to 0 or 1; arithmetic overflow remains unavailable, never clipped.
    The declared development incidence baseline may be any value in [0, 1];
    endpoint values are retained exactly, without changing model probabilities.
    """
    parameters, development = _model_linkage(model, audit)
    names = audit["feature_names"]
    frame = _table(predictors, ["unit_id", "sample_id", *names], "Prepared predictors", empty=False)
    if _frame_digest(predictors) != audit.get("predictors_sha256"):
        raise ValueError("Prepared predictor content hash does not match its audit")
    if frame[["unit_id", "sample_id"]].to_dict(orient="records") != audit["roster"]:
        raise ValueError("Prepared predictor rows do not match the complete audited roster")
    for name in names:
        frame[name] = [
            _number(value, f"Prepared feature {name}", missing=True) for value in frame[name]
        ]
    frozen = json.loads(json.dumps(model, allow_nan=False))
    coefficients = np.asarray(
        [feature["coefficient"] for feature in frozen["features"]], dtype=float
    )
    centers = np.asarray([feature["center"] for feature in frozen["features"]], dtype=float)
    scales = np.asarray([feature["scale"] for feature in frozen["features"]], dtype=float)
    rows = []
    for index, row in frame.iterrows():
        values = frame.loc[index, names].to_numpy(dtype=float)
        absent = np.isnan(values)
        probability, status, reason = np.nan, "missing_features", ""
        if absent.any():
            reason = "Missing prepared features: " + json.dumps(
                [name for name, missing in zip(names, absent) if missing], ensure_ascii=False
            )
        else:
            with np.errstate(over="ignore", invalid="ignore", divide="ignore", under="ignore"):
                standardized = (values - centers) / scales
                contributions = standardized * coefficients
            try:
                # Sum the intercept with the individual contributions: adding it
                # after an already rounded partial sum can erase a finite logit.
                linear_predictor = fsum([frozen["intercept"], *contributions])
            except (OverflowError, ValueError):
                linear_predictor = np.nan
            if (
                not np.isfinite(standardized).all()
                or not np.isfinite(contributions).all()
                or not np.isfinite(linear_predictor)
            ):
                status, reason = (
                    "numeric_out_of_range",
                    "Fixed linear predictor exceeded finite float64 arithmetic",
                )
            else:
                probability, status = float(expit(linear_predictor)), "measured"
        rows.append(
            [
                row.unit_id,
                row.sample_id,
                probability,
                float(frozen["baseline_probability"]),
                status == "measured",
                status,
                reason,
            ]
        )
    predictions = pd.DataFrame(rows, columns=_PREDICTION_COLUMNS)
    output_audit = {
        "schema_version": _PREDICTION_SCHEMA,
        "parameters": deepcopy(parameters),
        "measurement_id": audit["measurement_id"],
        "feature_preparation_id": audit["feature_preparation_id"],
        "feature_preparation_audit": deepcopy(audit),
        "model_sha256": _digest(frozen),
        "predictions_sha256": _frame_digest(predictions),
        "roster": deepcopy(audit["roster"]),
        "development_checks": development,
        "independence_status": (
            "unverified" if development["unknown_roles"] else "disjoint_declared_identifiers"
        ),
        "n_units": len(predictions),
        "n_predicted": int(predictions.eligible.sum()),
        "algorithm": "scipy.special.expit(math.fsum([intercept, coefficient * (feature-center)/scale, ...])); float64 terms; no fitting or imputation",
        "runtime_versions": {
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "pandas": pd.__version__,
        },
        "scientific_validation": "NOT_EVALUATED",
        "claim_boundary": _CLAIM,
    }
    output_audit["prediction_id"] = _digest(output_audit)
    return {"predictions": predictions, "model": frozen, "audit": output_audit}


def _verify_predictions(predictions, model, audit):
    """Check the complete sealed numerical/identity handoff without refitting or mutation."""
    if (
        not isinstance(audit, dict)
        or audit.get("schema_version") != _PREDICTION_SCHEMA
        or audit.get("scientific_validation") != "NOT_EVALUATED"
    ):
        raise ValueError("Requires a frozen logistic prediction audit")
    if audit.get("prediction_id") != _digest(
        {key: value for key, value in audit.items() if key != "prediction_id"}
    ):
        raise ValueError("Prediction audit content hash does not match")
    parameters, development = _model_linkage(model, audit.get("feature_preparation_audit"))
    preparation = audit["feature_preparation_audit"]
    for key, expected in {
        "parameters": parameters,
        "measurement_id": preparation["measurement_id"],
        "feature_preparation_id": preparation["feature_preparation_id"],
        "roster": preparation["roster"],
        "development_checks": development,
        "independence_status": (
            "unverified" if development["unknown_roles"] else "disjoint_declared_identifiers"
        ),
    }.items():
        if audit.get(key) != expected:
            raise ValueError(f"Prediction audit binding disagrees: {key}")
    if audit.get("model_sha256") != _digest(model) or audit.get(
        "predictions_sha256"
    ) != _frame_digest(predictions):
        raise ValueError("Prediction/model content hash does not match the sealed audit")
    frame = _table(predictions, _PREDICTION_COLUMNS, "Frozen predictions", empty=False)
    if frame[["unit_id", "sample_id"]].to_dict(orient="records") != audit["roster"]:
        raise ValueError("Predictions must preserve the complete audited patient/sample roster")
    for row in frame.itertuples(index=False):
        baseline = _number(row.baseline_probability, "Prediction baseline_probability")
        if baseline != model["baseline_probability"]:
            raise ValueError("Prediction baseline probability differs from the frozen model")
        if not isinstance(row.eligible, (bool, np.bool_)) or not isinstance(row.source_reason, str):
            raise ValueError("Predictions require boolean eligibility and textual reasons")
        if row.source_status not in {"measured", "missing_features", "numeric_out_of_range"}:
            raise ValueError("Unknown prediction source status")
        value = _number(row.probability, "Prediction probability", missing=True)
        if row.eligible:
            if (
                row.source_status != "measured"
                or row.source_reason
                or not np.isfinite(value)
                or not 0 <= value <= 1
            ):
                raise ValueError(
                    "Eligible predictions require finite probability in [0,1] and measured status"
                )
        elif row.source_status == "measured" or not row.source_reason or not np.isnan(value):
            raise ValueError(
                "Unavailable predictions require missing probability and explicit status/reason"
            )
    if audit.get("n_units") != len(frame) or audit.get("n_predicted") != int(frame.eligible.sum()):
        raise ValueError("Prediction audit coverage does not match the complete table")
