"""Frozen logistic prediction never fits, drops patients or borrows development units."""

import json
from copy import deepcopy
from importlib import import_module
from itertools import permutations

import numpy as np
import pandas as pd
import pytest

from scLucid.utils._table_io import read_table, write_table


@pytest.fixture(scope="module")
def api():
    return import_module("scLucid.analysis.prediction")


def inputs():
    table = pd.DataFrame(
        {
            "sample": ["s1", "s1", "later", "s2", "s3", "s4"],
            "patient": ["p1", "p1", "p1", "p2", "p3", "p4"],
            "population": ["T", "B", "T", "B", "T", "T"],
            "score": [2.0, 17.0, 99.0, 4.0, np.nan, 8.0],
            "eligible": [True, True, True, True, True, False],
            "n_cells": [10, 10, 12, 9, 4, 1],
        }
    )
    roster = pd.DataFrame(
        {
            "unit_id": ["p1", "p2", "p3", "p4", "p5"],
            "index_sample_id": ["s1", "s2", "s3", "s4", "s5"],
        }
    )
    parameters = {
        "sample_key": "sample",
        "unit_key": "patient",
        "population_key": "population",
        "feature_specs": [{"name": "T_score", "value_col": "score", "population": "T"}],
        "index_definition": "explicit baseline v1",
        "measurement": {
            "definition": "fixed score",
            "version": "1",
            "source": "synthetic",
            "origin": "external_fixed",
            "unit_namespace": "patient-global-v1",
            "prediction_time": "baseline",
            "feature_timing": "known_at_index",
        },
    }
    return table, roster, parameters


def model_for(prepared):
    roles = {
        role: {
            "status": "not_used",
            "unit_ids": [],
            "source": "Not used in this frozen synthetic model",
        }
        for role in [
            "feature_discovery",
            "preprocessing",
            "model_fitting",
            "hyperparameter_tuning",
            "probability_calibration",
            "threshold_selection",
            "model_selection",
        ]
    }
    roles["model_fitting"] = {
        "status": "recorded",
        "unit_ids": ["train1", "train2"],
        "source": "Declared synthetic development roster",
    }
    return {
        "schema_version": "frozen_logistic_v1",
        "model_id": "fixed-demo",
        "version": "1",
        "source": "Fixed synthetic coefficients, no model fitting here",
        "intended_use": "Engineering demonstration only",
        "unit_namespace": "patient-global-v1",
        "measurement_id": prepared["audit"]["measurement_id"],
        "index_definition": "explicit baseline v1",
        "outcome": {
            "definition": "binary endpoint",
            "positive_definition": "event=1",
            "window": "index to day30",
        },
        "features": [{"name": "T_score", "coefficient": 1.5, "center": 1.0, "scale": 2.0}],
        "intercept": -0.25,
        "baseline_probability": 0.4,
        "development_roles": roles,
    }


def test_complete_roster_index_selection_coverage_and_owned_outputs(api):
    table, roster, parameters = inputs()
    before = table.copy(deep=True), roster.copy(deep=True), deepcopy(parameters)
    result = api.prepare_prediction_features(table, roster, **parameters)
    assert set(result) == {"predictors", "selection", "coverage", "audit"}
    frame = result["predictors"]
    assert frame.columns.tolist() == ["unit_id", "sample_id", "T_score"]
    assert frame.unit_id.tolist() == roster.unit_id.tolist()
    assert frame.T_score.iloc[0] == 2 and frame.T_score.iloc[1:].isna().all()
    coverage = result["coverage"].set_index("unit_id")
    assert coverage.loc["p2", "reason"] == "missing_population"
    assert coverage.loc["p3", "reason"] == "missing_feature_value"
    assert coverage.loc["p4", "reason"] == "source_ineligible"
    assert coverage.loc["p5", "reason"] == "missing_index_sample"
    assert result["selection"].set_index("sample_id").loc["later", "reason"] == "not_index_sample"
    assert not result["selection"].set_index("sample_id").loc["s5", "source_present"]
    assert result["audit"]["measurement_id"] == api._measurement_id(parameters)
    pd.testing.assert_frame_equal(table, before[0])
    pd.testing.assert_frame_equal(roster, before[1])
    assert parameters == before[2]
    result["audit"]["parameters"]["measurement"]["source"] = "changed"
    assert parameters == before[2]


def test_measurement_identity_excludes_patients_but_binds_definition(api):
    table, roster, parameters = inputs()
    first = api.prepare_prediction_features(table, roster, **parameters)
    table.loc[0, "score"] = 3.0
    second = api.prepare_prediction_features(table, roster, **parameters)
    assert first["audit"]["measurement_id"] == second["audit"]["measurement_id"]
    assert first["audit"]["feature_preparation_id"] != second["audit"]["feature_preparation_id"]
    changed = deepcopy(parameters)
    changed["measurement"]["version"] = "2"
    assert api._measurement_id(parameters) != api._measurement_id(changed)


@pytest.mark.parametrize(
    "issue",
    [
        "extra_source",
        "extra_roster",
        "duplicate_sample",
        "duplicate_unit",
        "unknown_unit",
        "sample_unit_conflict",
        "wrong_index_unit",
        "numeric_id",
        "missing_eligible",
        "zero_eligible_count",
    ],
)
def test_identity_and_outcome_isolation_are_fail_closed(api, issue):
    table, roster, parameters = inputs()
    if issue == "extra_source":
        table["outcome"] = 1
    elif issue == "extra_roster":
        roster["outcome"] = 1
    elif issue == "duplicate_sample":
        table = pd.concat([table, table.iloc[[0]]], ignore_index=True)
    elif issue == "duplicate_unit":
        roster = pd.concat([roster, roster.iloc[[0]]], ignore_index=True)
    elif issue == "unknown_unit":
        table.loc[0, "patient"] = "outside"
    elif issue == "sample_unit_conflict":
        table.loc[1, "patient"] = "p2"
    elif issue == "wrong_index_unit":
        roster.loc[0, "index_sample_id"] = "s3"
        roster.loc[2, "index_sample_id"] = "different"
    elif issue == "numeric_id":
        table.loc[0, "patient"] = 1
    elif issue == "missing_eligible":
        table["eligible"] = table.eligible.astype("boolean")
        table.loc[0, "eligible"] = None
    else:
        table.loc[0, "n_cells"] = 0
    original = table.copy(deep=True), roster.copy(deep=True)
    with pytest.raises(ValueError):
        api.prepare_prediction_features(table, roster, **parameters)
    pd.testing.assert_frame_equal(table, original[0])
    pd.testing.assert_frame_equal(roster, original[1])


@pytest.mark.parametrize(
    "bad",
    [
        True,
        "2",
        complex(2),
        np.inf,
        -np.inf,
        pd.Timestamp("2020-01-01"),
        pd.Timedelta("1d"),
        2**53 + 1,
    ],
)
def test_feature_numeric_contract_rejects_ambiguous_or_lossy_values(api, bad):
    table, roster, parameters = inputs()
    table["score"] = pd.Series([bad] * len(table), dtype=object)
    with pytest.raises(ValueError):
        api.prepare_prediction_features(table, roster, **parameters)


def test_empty_source_retains_every_declared_patient(api):
    table, roster, parameters = inputs()
    result = api.prepare_prediction_features(table.iloc[:0], roster, **parameters)
    assert len(result["predictors"]) == 5
    assert result["predictors"].T_score.isna().all()
    assert result["coverage"].reason.eq("missing_index_sample").all()


def test_actual_expit_oracle_missing_patients_and_input_immutability(api):
    table, roster, parameters = inputs()
    prepared = api.prepare_prediction_features(table, roster, **parameters)
    model = model_for(prepared)
    original = deepcopy(prepared), deepcopy(model)
    output = api.predict_frozen_logistic(prepared["predictors"], prepared["audit"], model)
    assert set(output) == {"predictions", "model", "audit"}
    predictions = output["predictions"]
    assert predictions.unit_id.tolist() == roster.unit_id.tolist()
    assert predictions.probability.iloc[0] == pytest.approx(1 / (1 + np.exp(-0.5)))
    assert predictions.probability.iloc[1:].isna().all()
    assert predictions.eligible.tolist() == [True, False, False, False, False]
    assert predictions.baseline_probability.eq(0.4).all()
    assert predictions.source_status.tolist() == ["measured"] + ["missing_features"] * 4
    assert output["audit"]["independence_status"] == "disjoint_declared_identifiers"
    assert output["audit"]["scientific_validation"] == "NOT_EVALUATED"
    api._verify_predictions(predictions, output["model"], output["audit"])
    pd.testing.assert_frame_equal(prepared["predictors"], original[0]["predictors"])
    assert prepared["audit"] == original[0]["audit"] and model == original[1]
    output["model"]["features"][0]["coefficient"] = 100
    output["audit"]["parameters"]["measurement"]["version"] = "changed"
    assert model == original[1] and prepared["audit"] == original[0]["audit"]


@pytest.mark.parametrize(
    "role",
    [
        "feature_discovery",
        "preprocessing",
        "model_fitting",
        "hyperparameter_tuning",
        "probability_calibration",
        "threshold_selection",
        "model_selection",
    ],
)
def test_every_development_role_excludes_even_an_unmeasured_patient(api, role):
    table, roster, parameters = inputs()
    prepared = api.prepare_prediction_features(table, roster, **parameters)
    model = model_for(prepared)
    model["development_roles"][role] = {
        "status": "recorded",
        "unit_ids": ["p5"],
        "source": "Known overlap",
    }
    with pytest.raises(ValueError, match="overlap"):
        api.predict_frozen_logistic(prepared["predictors"], prepared["audit"], model)


def test_unknown_role_can_predict_but_is_explicitly_unverified(api):
    table, roster, parameters = inputs()
    prepared = api.prepare_prediction_features(table, roster, **parameters)
    model = model_for(prepared)
    model["development_roles"]["preprocessing"] = {
        "status": "unknown",
        "unit_ids": [],
        "source": "No available development roster",
    }
    result = api.predict_frozen_logistic(prepared["predictors"], prepared["audit"], model)
    assert result["audit"]["independence_status"] == "unverified"
    assert result["audit"]["development_checks"]["unknown_roles"] == ["preprocessing"]
    api._verify_predictions(result["predictions"], result["model"], result["audit"])


@pytest.mark.parametrize(
    "issue",
    [
        "namespace",
        "measurement",
        "index",
        "feature_name",
        "duplicate_feature",
        "missing_role",
        "used_empty_role",
        "zero_scale",
        "coefficient_bool",
        "infinite_intercept",
        "baseline_outside",
        "extra_model",
        "outcome_extra",
    ],
)
def test_frozen_model_schema_and_measurement_linkage(api, issue):
    table, roster, parameters = inputs()
    prepared = api.prepare_prediction_features(table, roster, **parameters)
    model = model_for(prepared)
    if issue == "namespace":
        model["unit_namespace"] = "another_namespace"
    elif issue == "measurement":
        model["measurement_id"] = "0" * 64
    elif issue == "index":
        model["index_definition"] = "after outcome"
    elif issue == "feature_name":
        model["features"][0]["name"] = "other"
    elif issue == "duplicate_feature":
        model["features"].append(deepcopy(model["features"][0]))
    elif issue == "missing_role":
        model["development_roles"].pop("preprocessing")
    elif issue == "used_empty_role":
        model["development_roles"]["model_fitting"]["unit_ids"] = []
    elif issue == "zero_scale":
        model["features"][0]["scale"] = 0
    elif issue == "coefficient_bool":
        model["features"][0]["coefficient"] = True
    elif issue == "infinite_intercept":
        model["intercept"] = np.inf
    elif issue == "baseline_outside":
        model["baseline_probability"] = -0.1
    elif issue == "extra_model":
        model["fit"] = "forbidden"
    else:
        model["outcome"]["column"] = "response"
    with pytest.raises(ValueError):
        api.predict_frozen_logistic(prepared["predictors"], prepared["audit"], model)


@pytest.mark.parametrize("baseline", [0.0, 1.0])
def test_observed_development_incidence_endpoints_remain_exact(api, tmp_path, baseline):
    table, roster, parameters = inputs()
    prepared = api.prepare_prediction_features(table, roster, **parameters)
    model = model_for(prepared)
    model["baseline_probability"] = baseline
    result = api.predict_frozen_logistic(prepared["predictors"], prepared["audit"], model)
    assert result["model"]["baseline_probability"] == baseline
    assert result["predictions"].baseline_probability.eq(baseline).all()
    assert result["predictions"].probability.iloc[0] == pytest.approx(1 / (1 + np.exp(-0.5)))
    assert result["predictions"].probability.iloc[1:].isna().all()
    write_table(tmp_path / "predictions.json", result["predictions"])
    api._verify_predictions(
        read_table(tmp_path / "predictions.json"),
        json.loads(json.dumps(result["model"])),
        json.loads(json.dumps(result["audit"])),
    )


@pytest.mark.parametrize("baseline", [True, -0.01, 1.01, np.inf, np.nan])
def test_baseline_incidence_still_requires_finite_real_probability(api, baseline):
    table, roster, parameters = inputs()
    prepared = api.prepare_prediction_features(table, roster, **parameters)
    model = model_for(prepared)
    model["baseline_probability"] = baseline
    with pytest.raises(ValueError, match="baseline_probability"):
        api.predict_frozen_logistic(prepared["predictors"], prepared["audit"], model)


@pytest.mark.parametrize("status", [[], {"recorded": True}])
def test_development_role_status_rejects_nontext_with_clear_validation(api, status):
    table, roster, parameters = inputs()
    prepared = api.prepare_prediction_features(table, roster, **parameters)
    model = model_for(prepared)
    model["development_roles"]["model_fitting"]["status"] = status
    with pytest.raises(ValueError, match="Development role"):
        api.predict_frozen_logistic(prepared["predictors"], prepared["audit"], model)


def test_explicit_manual_rule_needs_no_invented_development_patients(api):
    table, roster, parameters = inputs()
    prepared = api.prepare_prediction_features(table, roster, **parameters)
    model = model_for(prepared)
    model["development_roles"]["model_fitting"] = {
        "status": "not_used",
        "unit_ids": [],
        "source": "Hand-specified synthetic rule; no fitting performed",
    }
    result = api.predict_frozen_logistic(prepared["predictors"], prepared["audit"], model)
    assert result["audit"]["development_checks"]["known_development_unit_ids"] == []
    assert result["audit"]["independence_status"] == "disjoint_declared_identifiers"


def test_exact_roundtrip_and_tamper_are_distinct_from_new_evaluation(api, tmp_path):
    table, roster, parameters = inputs()
    prepared = api.prepare_prediction_features(table, roster, **parameters)
    model = model_for(prepared)
    write_table(tmp_path / "features.json", prepared["predictors"])
    result = api.predict_frozen_logistic(
        read_table(tmp_path / "features.json"),
        json.loads(json.dumps(prepared["audit"])),
        json.loads(json.dumps(model)),
    )
    write_table(tmp_path / "predictions.json", result["predictions"])
    reread = read_table(tmp_path / "predictions.json")
    audit = json.loads(json.dumps(result["audit"]))
    api._verify_predictions(reread, result["model"], audit)
    changed = reread.copy()
    changed.loc[0, "probability"] = np.nextafter(changed.loc[0, "probability"], 1)
    with pytest.raises(ValueError, match="hash|content|bind"):
        api._verify_predictions(changed, result["model"], audit)
    changed_features = prepared["predictors"].copy()
    changed_features.loc[0, "T_score"] = 9
    with pytest.raises(ValueError, match="hash|content|bind"):
        api.predict_frozen_logistic(changed_features, prepared["audit"], model)
    wrong = deepcopy(audit)
    wrong["independence_status"] = "verified"
    with pytest.raises(ValueError):
        api._verify_predictions(reread, result["model"], wrong)


def test_extreme_finite_logits_use_stable_expit_and_overflow_is_unavailable(api):
    table, roster, parameters = inputs()
    table.loc[0, "score"] = 1000
    prepared = api.prepare_prediction_features(table, roster, **parameters)
    model = model_for(prepared)
    result = api.predict_frozen_logistic(prepared["predictors"], prepared["audit"], model)
    assert result["predictions"].probability.iloc[0] == 1
    assert result["predictions"].eligible.iloc[0]
    model["features"][0]["coefficient"] = 1e308
    result = api.predict_frozen_logistic(prepared["predictors"], prepared["audit"], model)
    assert pd.isna(result["predictions"].probability.iloc[0])
    assert result["predictions"].source_status.iloc[0] == "numeric_out_of_range"
    api._verify_predictions(result["predictions"], result["model"], result["audit"])


@pytest.mark.parametrize("order", list(permutations(["a", "b", "c"])))
@pytest.mark.parametrize("intercept", [0.0, -1e16])
def test_fixed_linear_predictor_retains_cancellation_and_feature_order_invariance(
    api, order, intercept
):
    table, roster, parameters = inputs()
    table = table.drop(columns="score").assign(a=1e16, b=1.0, c=-1e16 if intercept == 0 else 0.0)
    parameters["feature_specs"] = [
        dict(name=name, value_col=name, population="T") for name in order
    ]
    prepared = api.prepare_prediction_features(table, roster, **parameters)
    model = model_for(prepared)
    model["intercept"] = intercept
    model["features"] = [dict(name=name, coefficient=1.0, center=0.0, scale=1.0) for name in order]
    original = prepared["predictors"].copy(deep=True), deepcopy(model)
    result = api.predict_frozen_logistic(prepared["predictors"], prepared["audit"], model)
    # Both declared expressions are exactly 1, independently of feature order:
    # 1e16 + 1 - 1e16, or intercept -1e16 + 1e16 + 1 + 0.
    assert result["predictions"].probability.iloc[0] == pytest.approx(
        1 / (1 + np.exp(-1)), abs=1e-15
    )
    assert result["predictions"].eligible.iloc[0]
    api._verify_predictions(result["predictions"], result["model"], result["audit"])
    pd.testing.assert_frame_equal(prepared["predictors"], original[0])
    assert model == original[1]


def test_finite_individual_contributions_with_overflowing_sum_remain_unavailable(api):
    table, roster, parameters = inputs()
    table = table.drop(columns="score").assign(a=1e308, b=1e308)
    parameters["feature_specs"] = [
        dict(name=name, value_col=name, population="T") for name in ["a", "b"]
    ]
    prepared = api.prepare_prediction_features(table, roster, **parameters)
    model = model_for(prepared)
    model["features"] = [
        dict(name=name, coefficient=1.0, center=0.0, scale=1.0) for name in ["a", "b"]
    ]
    result = api.predict_frozen_logistic(prepared["predictors"], prepared["audit"], model)
    first = result["predictions"].iloc[0]
    assert not first.eligible and pd.isna(first.probability)
    assert first.source_status == "numeric_out_of_range"
    api._verify_predictions(result["predictions"], result["model"], result["audit"])


@pytest.mark.parametrize(
    "declarations",
    [
        {"measurement": {"origin": "frozen_discovery", "evaluation_role": "discovery_reuse"}},
        {"measurement": {"origin": "external_fixed", "evaluation_role": "development"}},
        {"evaluation": {"evaluation_role": "discovery_reuse"}},
        {"source_measurement": {"kind": "program_sample_features"}},
        {"measurement": {"definition_id": "learned-reference"}},
        {"measurement": {"feature_definition": "learned-program"}},
        {"measurement": {"feature_cols": ["score"]}},
        {"reference_manifest_sha256": "a" * 64},
        {"provenance": {"upstream": {"origin": "frozen_discovery"}}},
        {"provenance": {"upstream": ({"origin": "frozen_discovery"},)}},
        {"measurement": {"definition": "different actual measurement"}},
        {"measurement": {"unit_namespace": "different actual patients"}},
        {"measurement": {"prediction_time": "after outcome"}},
    ],
)
def test_explicit_source_provenance_cannot_be_relabelled_external_fixed(api, declarations):
    table, roster, parameters = inputs()
    table.attrs = deepcopy(declarations)
    original = deepcopy(table.attrs)
    with pytest.raises(ValueError, match="[Ss]ource|[Pp]rogram|[Mm]easurement|[Dd]iscovery"):
        api.prepare_prediction_features(table, roster, **parameters)
    assert table.attrs == original


def test_program_usage_column_cannot_hide_unsupported_discovered_feature_transport(api):
    table, roster, parameters = inputs()
    table = table.rename(columns={"score": "usage::P1"})
    parameters["feature_specs"][0]["value_col"] = "usage::P1"
    with pytest.raises(ValueError, match="[Pp]rogram|[Dd]iscover"):
        api.prepare_prediction_features(table, roster, **parameters)


@pytest.mark.parametrize("declaration", ["external_fixed", {"origin": np.nan}, {"origin": np.inf}])
def test_relevant_source_metadata_requires_finite_json_objects(api, declaration):
    table, roster, parameters = inputs()
    table.attrs["measurement"] = declaration
    with pytest.raises(ValueError, match="[Ss]ource|[Mm]easurement"):
        api.prepare_prediction_features(table, roster, **parameters)


def test_source_declarations_are_owned_hashed_and_preserved_through_prediction(api):
    table, roster, parameters = inputs()
    table.attrs = {
        "measurement": deepcopy(parameters["measurement"]),
        "evaluation": {"evaluation_role": "independent_evaluation"},
        "provenance": {"source": "immutable external measurement", "version": "v1"},
        "plot_color": "blue",
    }
    before = deepcopy(table.attrs)
    prepared = api.prepare_prediction_features(table, roster, **parameters)
    expected = {key: before[key] for key in ("measurement", "evaluation", "provenance")}
    assert prepared["audit"]["source_declarations"] == expected
    assert prepared["audit"]["source_declarations_sha256"] == api._digest(expected)
    result = api.predict_frozen_logistic(
        prepared["predictors"], json.loads(json.dumps(prepared["audit"])), model_for(prepared)
    )
    assert result["audit"]["feature_preparation_audit"]["source_declarations"] == expected
    table.attrs["provenance"]["version"] = "v2"
    changed = api.prepare_prediction_features(table, roster, **parameters)
    assert changed["audit"]["source_sha256"] == prepared["audit"]["source_sha256"]
    assert (
        changed["audit"]["source_declarations_sha256"]
        != prepared["audit"]["source_declarations_sha256"]
    )
    assert changed["audit"]["feature_preparation_id"] != prepared["audit"]["feature_preparation_id"]
    assert changed["audit"]["measurement_id"] == prepared["audit"]["measurement_id"]
    prepared["audit"]["source_declarations"]["measurement"]["version"] = "other"
    assert table.attrs["measurement"]["version"] == before["measurement"]["version"]
    with pytest.raises(ValueError, match="hash"):
        api.predict_frozen_logistic(prepared["predictors"], prepared["audit"], model_for(prepared))
