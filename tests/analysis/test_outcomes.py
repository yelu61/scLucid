"""Patient-level outcome inference, checked against independent numerical oracles."""

import json
from copy import deepcopy
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from scipy.optimize import minimize_scalar
from scipy.stats import norm

from scLucid.analysis.outcomes import _validate_parameters, analyze_outcomes


def parameters(kind="continuous", **changes):
    outcome = {
        "continuous": dict(kind="continuous", column="y", definition="synthetic endpoint"),
        "binary": dict(
            kind="binary",
            column="y",
            definition="synthetic endpoint",
            positive_definition="event observed",
        ),
        "survival": dict(
            kind="survival",
            time="time",
            event="event",
            time_unit="days",
            time_origin="baseline collection",
            event_definition="synthetic failure",
            censoring_rule="last observation",
            ties="efron",
        ),
    }[kind]
    return (
        dict(
            unit_key="patient",
            features=["x"],
            outcome=outcome,
            covariates={"numeric": [], "categorical": {}},
            feature_scales={"x": 1.0},
            min_units=3,
            min_events=1,
            missing_policy="complete_case",
            family_id="declared_family",
            measurement_timing={
                "features": "known_at_index",
                "covariates": "known_at_index",
                "index_definition": "baseline collection",
                "outcome_window": "after collection",
            },
            maxiter=200,
            tolerance=1e-8,
        )
        | changes
    )


def frame(**columns):
    n = len(next(iter(columns.values())))
    return pd.DataFrame({"patient": [f"p{i}" for i in range(n)], **columns})


def run(data, kind="continuous", **changes):
    return analyze_outcomes(data, **parameters(kind, **changes))


def test_ols_hc3_matches_hand_sandwich_and_preserves_input():
    data = frame(x=[0, 1, 2, 3, 4, 5], z=[0, 2, 1, 4, 3, 7], y=[1, 3, 2, 7, 5, 8])
    original = data.copy(deep=True)
    config = parameters(covariates={"numeric": ["z"], "categorical": {}}, feature_scales={"x": 2.0})
    config_before = deepcopy(config)
    result = analyze_outcomes(data, **config)
    row = result["table"].iloc[0]
    X = np.column_stack([np.ones(len(data)), data.x, data.z])
    inverse = np.linalg.inv(X.T @ X)
    beta = inverse @ X.T @ data.y.to_numpy()
    residual = data.y.to_numpy() - X @ beta
    hat = np.einsum("ij,jk,ik->i", X, inverse, X)
    covariance = inverse @ X.T @ np.diag((residual / (1 - hat)) ** 2) @ X @ inverse
    effect = 2 * beta[1]
    se = 2 * np.sqrt(covariance[1, 1])
    assert row.status == "ok"
    assert row.effect == pytest.approx(effect)
    assert row.standard_error == pytest.approx(se)
    assert row.pvalue == pytest.approx(2 * norm.sf(abs(effect / se)))
    np.testing.assert_allclose([row.ci_low, row.ci_high], effect + norm.ppf([0.025, 0.975]) * se)
    pd.testing.assert_frame_equal(data, original)
    assert config == config_before
    assert result["audit"]["scientific_validation"] == "NOT_EVALUATED"
    assert result["participants"].included.all()


def test_logistic_balanced_oracle_and_event_reversal():
    data = frame(x=np.repeat([-2.0, -1.0, 1.0, 2.0], 2), y=np.tile([0, 1], 4))
    row = run(data, "binary")["table"].iloc[0]
    assert row.status == "ok"
    assert row.coefficient == pytest.approx(0, abs=1e-12)
    assert row.standard_error == pytest.approx(np.sqrt(0.2))
    assert row.effect == pytest.approx(1)
    np.testing.assert_allclose(
        [row.ci_low, row.ci_high], np.exp(norm.ppf([0.025, 0.975]) * np.sqrt(0.2))
    )
    data.y = [0, 0, 0, 1, 0, 1, 1, 1]
    first = run(data, "binary")["table"].iloc[0]
    data.y = 1 - data.y
    reversed_row = run(data, "binary")["table"].iloc[0]
    assert first.status == reversed_row.status == "ok"
    assert first.effect * reversed_row.effect == pytest.approx(1)
    assert first.pvalue == pytest.approx(reversed_row.pvalue)


def test_cox_analytic_partial_likelihood_oracle():
    row = run(frame(x=[0.0, 5.0, 1.0], time=[1.0, 2.0, 3.0], event=[1, 1, 1]), "survival")[
        "table"
    ].iloc[0]
    assert row.status == "ok"
    assert row.coefficient == pytest.approx(0, abs=1e-12)
    assert row.standard_error == pytest.approx(np.sqrt(3 / 26))
    assert row.effect == pytest.approx(1)
    assert row.pvalue == pytest.approx(1)


@pytest.mark.parametrize(
    "x,y",
    [
        ([-5, -4, -3, -2, -1, 1, 2, 3, 4, 5], [0] * 5 + [1] * 5),
        ([-2, -1, 0, 0, 1, 2], [0, 0, 0, 1, 1, 1]),
    ],
)
def test_complete_and_quasi_separation_never_return_wald_inference(x, y):
    row = run(frame(x=x, y=y), "binary")["table"].iloc[0]
    assert row.status == "non_estimable"
    assert row.reason == "separation"
    assert pd.isna(row.effect) and pd.isna(row.pvalue) and pd.isna(row.pvalue_adj)


@pytest.mark.parametrize(
    "x,time,event,reason",
    [
        (list(range(8)), list(range(1, 9)), [1] * 8, "monotone_likelihood"),
        ([3.0, 0, 0, 0], [1.0, 2.0, 3.0, 4.0], [0, 1, 1, 0], "risk_set_rank_deficient"),
        ([0.0, 1, 2, 3], [1.0, 2.0, 3.0, 4.0], [0] * 4, "insufficient_events"),
    ],
)
def test_cox_degenerate_designs_preserve_missing_inference(x, time, event, reason):
    row = run(frame(x=x, time=time, event=event), "survival")["table"].iloc[0]
    assert row.status == "non_estimable"
    assert row.reason == reason
    assert pd.isna(row.pvalue) and pd.isna(row.effect)


def test_complete_declared_family_missing_patients_and_all_failure():
    data = frame(x=[0.0, 1, 2, 3, 4, 5], constant=[1.0] * 6, y=[1, 3, 2, 7, 5, 8])
    data.loc[0, "x"] = np.nan
    result = run(data, features=["x", "constant"], feature_scales={"x": 1.0, "constant": 1.0})
    table = result["table"].set_index("feature")
    assert len(table) == 2
    assert table.loc["constant", "status"] == "non_estimable"
    assert pd.isna(table.loc["constant", "pvalue_adj"])
    assert table.loc["x", "pvalue_adj"] == pytest.approx(min(1.0, 2 * table.loc["x", "pvalue"]))
    participants = result["participants"]
    assert len(participants) == 12
    excluded = participants.loc[~participants.included]
    assert excluded.unit_id.tolist() == ["p0"]
    assert excluded.exclusion_reason.str.contains("x").all()
    failed = run(data, features=["constant"], feature_scales={"constant": 1.0})
    assert len(failed["table"]) == 1 and failed["table"].pvalue_adj.isna().all()
    with pytest.raises(ValueError, match="missing"):
        run(data, missing_policy="error")


@pytest.mark.parametrize("ids", [["p", "p", "q"], [1, "1", "q"], ["", "p", "q"]])
def test_duplicate_or_ambiguous_units_rejected(ids):
    data = frame(x=[0.0, 1, 2], y=[1.0, 0, 3])
    data.patient = ids
    with pytest.raises(ValueError, match="unit"):
        run(data)


def test_parameters_reject_unknown_fields_and_nonliteral_timing():
    config = parameters()
    assert _validate_parameters(**config) == config
    config["outcome"]["unrequested"] = True
    with pytest.raises(ValueError, match="outcome"):
        _validate_parameters(**config)
    config = parameters()
    config["measurement_timing"]["features"] = "measured_later"
    with pytest.raises(ValueError, match="measurement_timing"):
        _validate_parameters(**config)


def _partial_likelihood(beta, x, time, event, ties):
    """Independent scalar likelihood, score, information with explicit risk sums."""
    likelihood, score, information = 0.0, 0.0, 0.0
    for failure_time in sorted(set(time[event == 1])):
        failure = (time == failure_time) & (event == 1)
        risk = time >= failure_time
        failures = int(failure.sum())
        likelihood += beta * x[failure].sum()
        score += x[failure].sum()
        for index in range(failures):
            removed = index / failures if ties == "efron" else 0.0
            terms = [
                np.sum(np.exp(beta * x[risk]) * x[risk] ** power)
                - removed * np.sum(np.exp(beta * x[failure]) * x[failure] ** power)
                for power in range(3)
            ]
            likelihood -= np.log(terms[0])
            score -= terms[1] / terms[0]
            information += terms[2] / terms[0] - (terms[1] / terms[0]) ** 2
    return likelihood, score, information


@pytest.mark.parametrize("ties", ["efron", "breslow"])
@pytest.mark.parametrize("offset", [0.0, 1e8])
def test_cox_censoring_and_ties_match_independent_risk_set_oracle(ties, offset):
    data = frame(
        x=[0.0, 2, 4, -1, 3, 1, 0, 5],
        time=[1.0, 1, 2, 3, 4, 4, 5, 6],
        event=[1, 1, 0, 1, 1, 0, 1, 0],
    )
    original = data.copy(deep=True)
    config = parameters("survival", feature_scales={"x": 2.0})
    config["outcome"]["ties"] = ties
    x, time, event = (data[key].to_numpy() for key in ["x", "time", "event"])
    fit = minimize_scalar(
        lambda beta: -_partial_likelihood(beta, x, time, event, ties)[0],
        bounds=(-3, 3),
        method="bounded",
        options={"xatol": 1e-12},
    )
    beta = fit.x
    _, score, information = _partial_likelihood(beta, x, time, event, ties)
    assert abs(score) < 1e-6
    data.x += offset
    original.x += offset
    row = analyze_outcomes(data, **config)["table"].iloc[0]
    assert row.status == "ok"
    assert row.n_events == 5 and row.n_nonevents == 3
    assert row.coefficient == pytest.approx(2 * beta, abs=1e-7)
    assert row.standard_error == pytest.approx(2 / np.sqrt(information), rel=1e-7)
    np.testing.assert_allclose(
        [row.ci_low, row.ci_high],
        np.exp(2 * beta + norm.ppf([0.025, 0.975]) * 2 / np.sqrt(information)),
        rtol=1e-7,
    )
    reordered = analyze_outcomes(data.iloc[::-1], **config)["table"].iloc[0]
    assert reordered.effect == pytest.approx(row.effect)
    pd.testing.assert_frame_equal(data, original)


@pytest.mark.parametrize("ties", ["efron", "breslow"])
def test_cox_tied_failures_force_equal_maximum_for_monotone_direction(ties):
    config = parameters("survival")
    config["outcome"]["ties"] = ties
    # Tied failures are BOTH risk-set maxima: a monotone direction exists.
    separated = frame(x=[3.0, 3, 2, 1, 0], time=[1.0, 1, 2, 3, 4], event=[1, 1, 0, 0, 0])
    row = analyze_outcomes(separated, **config)["table"].iloc[0]
    assert row.reason == "monotone_likelihood"
    # Tied failures at opposite extremes cannot both attain a strict maximum.
    overlap = frame(x=[-3.0, 3, 2, 1, 0], time=[1.0, 1, 2, 3, 4], event=[1, 1, 0, 0, 0])
    row = analyze_outcomes(overlap, **config)["table"].iloc[0]
    assert row.status == "ok"
    fit = minimize_scalar(
        lambda beta: -_partial_likelihood(
            beta, overlap.x.to_numpy(), overlap.time.to_numpy(), overlap.event.to_numpy(), ties
        )[0],
        bounds=(-3, 3),
        method="bounded",
    )
    assert row.coefficient == pytest.approx(fit.x, abs=1e-5)


def test_categorical_adjustment_changes_confounding_and_preserves_fixed_design():
    data = frame(
        x=[0.0, 1, 2, 1, 3, 4, 5, 6],
        group=["a"] * 4 + ["b"] * 4,
        y=[1.0, 0, 3, 2, 10, 12, 11, 13],
    )
    unadjusted = run(data)["table"].iloc[0]
    adjusted = run(data, covariates={"numeric": [], "categorical": {"group": ["a", "b"]}})
    row = adjusted["table"].iloc[0]
    X = np.column_stack([np.ones(8), data.x, data.group.eq("b").astype(float)])
    expected = np.linalg.lstsq(X, data.y, rcond=None)[0][1]
    assert row.status == "ok"
    assert row.effect == pytest.approx(expected)
    assert abs(row.effect - unadjusted.effect) > 1
    absent = run(data, covariates={"numeric": [], "categorical": {"group": ["a", "b", "absent"]}})
    assert absent["table"].iloc[0].reason == "rank_deficient"


def test_logistic_multivariable_separation_is_not_checked_only_on_focal_feature():
    data = frame(x=[0.0, 1, 2, 0, 1, 2], z=[-3.0, -2, -1, 1, 2, 3], y=[0, 0, 0, 1, 1, 1])
    row = run(data, "binary", covariates={"numeric": ["z"], "categorical": {}})["table"].iloc[0]
    assert row.reason == "separation"


@pytest.mark.parametrize("kind", ["binary", "survival"])
def test_iteration_exhaustion_never_returns_inference(kind):
    rng = np.random.default_rng(123)
    x = rng.normal(size=60)
    if kind == "binary":
        data = frame(x=x, y=rng.binomial(1, 1 / (1 + np.exp(-x))))
    else:
        data = frame(x=x, time=rng.exponential(np.exp(-x)), event=rng.binomial(1, 0.8, len(x)))
    row = run(data, kind, maxiter=1)["table"].iloc[0]
    assert row.reason == "nonconverged"
    assert pd.isna(row.pvalue) and pd.isna(row.effect)


@pytest.mark.parametrize(
    "changes",
    [
        {"features": []},
        {"features": ["x", "x"]},
        {"features": "x"},
        {"feature_scales": {"x": True}},
        {"feature_scales": {"x": np.inf}},
        {"feature_scales": {"x": 1.0, "z": 1.0}},
        {"min_units": True},
        {"min_units": 2},
        {"min_events": 0},
        {"maxiter": 0},
        {"tolerance": np.nan},
        {"covariates": {"numeric": ["x"], "categorical": {}}},
        {"covariates": {"numeric": [], "categorical": {"z": ["a", "a"]}}},
    ],
)
def test_invalid_parameter_contracts_rejected(changes):
    with pytest.raises(ValueError):
        _validate_parameters(**parameters(**changes))


@pytest.mark.parametrize(
    "fault",
    [
        "infinity",
        "string_numeric",
        "boolean",
        "duplicate_column",
        "binary_coding",
        "negative_time",
        "undeclared_category",
    ],
)
def test_malformed_cohort_rejected_before_fitting(fault):
    data = frame(x=[0.0, 1, 2, 3], y=[0.0, 1, 0, 1])
    config = parameters()
    if fault == "infinity":
        data.loc[0, "x"] = np.inf
    elif fault == "string_numeric":
        data.x = data.x.astype(str)
    elif fault == "boolean":
        data.x = [True, False, True, False]
    elif fault == "duplicate_column":
        data = pd.concat([data, data[["x"]]], axis=1)
    elif fault == "binary_coding":
        config = parameters("binary")
        data.loc[0, "y"] = 2
    elif fault == "negative_time":
        config = parameters("survival")
        data["time"] = [-1.0, 1, 2, 3]
        data["event"] = data.y
    else:
        config = parameters(covariates={"numeric": [], "categorical": {"z": ["a", "b"]}})
        data["z"] = ["a", "b", "c", "a"]
    with pytest.raises(ValueError):
        analyze_outcomes(data, **config)


def test_hc3_is_invariant_to_outcome_unit_scaling_and_audit_is_json_safe():
    data = frame(x=[0.0, 1, 2, 3, 4, 5], y=[1.0, 3, 2, 7, 5, 8])
    reference = run(data)["table"].iloc[0]
    data.y *= 1e-10
    result = run(data)
    row = result["table"].iloc[0]
    assert row.status == "ok"
    assert row.effect == pytest.approx(reference.effect * 1e-10, rel=1e-8, abs=0)
    assert row.pvalue == pytest.approx(reference.pvalue)
    json.dumps(result["audit"], allow_nan=False)


def test_missing_covariates_exclude_patient_from_each_feature_without_mutation():
    data = frame(
        x=[0.0, 1, 2, 3, 4, 5],
        other=[1.0, 4, 2, 3, 6, 7],
        z=[0.0, 1, np.nan, 3, 1, 2],
        y=[1.0, 3, 2, 7, 5, 8],
    )
    original = data.copy(deep=True)
    result = run(
        data,
        features=["x", "other"],
        feature_scales={"x": 1.0, "other": 1.0},
        covariates={"numeric": ["z"], "categorical": {}},
    )
    excluded = result["participants"].loc[lambda table: ~table.included]
    assert excluded.unit_id.tolist() == ["p2", "p2"]
    assert excluded.exclusion_reason.eq("missing:z").all()
    pd.testing.assert_frame_equal(data, original)


@pytest.mark.parametrize(
    "kind,data,changes,reason",
    [
        ("continuous", frame(x=[0.0, 1, 2], y=[1.0, 2, 4]), {"min_units": 4}, "insufficient_units"),
        ("continuous", frame(x=[0.0, 1, 2, 3], y=[1.0, 3, 5, 7]), {}, "zero_residual_variance"),
        ("continuous", frame(x=[0.0, 0, 0, 1], y=[1.0, 2, 3, 4]), {}, "hc3_undefined_leverage"),
        ("binary", frame(x=[0.0, 1, 2, 3], y=[0, 0, 0, 0]), {}, "insufficient_events"),
        ("binary", frame(x=[0.0, 1, 2, 3], y=[1, 1, 1, 1]), {}, "insufficient_nonevents"),
    ],
)
def test_degenerate_models_have_complete_na_rows_and_serializable_audit(
    kind, data, changes, reason
):
    result = run(data, kind, **changes)
    row = result["table"].iloc[0]
    assert row.status == "non_estimable" and row.reason == reason
    assert (
        row[
            ["effect", "ci_low", "ci_high", "coefficient", "standard_error", "pvalue", "pvalue_adj"]
        ]
        .isna()
        .all()
    )
    assert len(result["participants"]) == len(data)
    json.dumps(result["audit"], allow_nan=False)


def test_failed_lp_is_not_interpreted_as_no_separation(monkeypatch):
    import scLucid.analysis.outcomes as outcomes

    monkeypatch.setattr(
        outcomes, "linprog", lambda *args, **kwargs: SimpleNamespace(status=4, x=None)
    )
    data = frame(x=np.repeat([-2.0, -1.0, 1.0, 2.0], 2), y=np.tile([0, 1], 4))
    row = run(data, "binary")["table"].iloc[0]
    assert row.reason == "separation_check_failed"
    assert pd.isna(row.effect) and pd.isna(row.pvalue)


@pytest.mark.parametrize("changes", [{"outcome": {"kind": []}}, {"missing_policy": []}])
def test_malformed_structural_types_raise_value_error(changes):
    with pytest.raises(ValueError):
        _validate_parameters(**parameters(**changes))


def test_feature_increment_does_not_change_pvalue_or_fit_and_rows_keep_declared_order():
    data = frame(x=[0.0, 1, 2, 3, 4, 5], other=[4.0, 2, 5, 1, 8, 7], y=[1.0, 3, 2, 7, 5, 8])
    first = run(data)["table"].iloc[0]
    result = run(data, features=["other", "x"], feature_scales={"other": 1.0, "x": 10.0})
    assert result["table"].feature.tolist() == ["other", "x"]
    second = result["table"].iloc[1]
    assert second.effect == pytest.approx(10 * first.effect)
    assert second.pvalue == pytest.approx(first.pvalue)


def test_residual_degrees_of_freedom_and_all_missing_feature_are_explicit():
    data = frame(x=[0.0, 1, 2], z=[1.0, 0, 1], absent=[np.nan] * 3, y=[1.0, 2, 4])
    result = run(
        data,
        features=["x", "absent"],
        feature_scales={"x": 1.0, "absent": 1.0},
        covariates={"numeric": ["z"], "categorical": {}},
    )
    assert result["table"].reason.tolist() == ["insufficient_residual_df", "insufficient_units"]
    assert result["table"].pvalue_adj.isna().all()
    assert result["audit"]["n_features_declared"] == 2
    assert result["audit"]["n_features_estimable"] == 0
    json.dumps(result["audit"], allow_nan=False)


def test_survival_origin_must_match_the_declared_measurement_index_exactly():
    config = parameters("survival")
    config["outcome"]["time_origin"] = "diagnosis before baseline collection"
    with pytest.raises(ValueError, match="time_origin.*index_definition"):
        _validate_parameters(**config)


@pytest.mark.parametrize("kind,offset", [("continuous", 1e8), ("binary", 1e6), ("survival", 1e8)])
def test_predictor_translation_preserves_effect_and_confidence_interval(kind, offset):
    if kind == "continuous":
        data = frame(x=[0.0, 1, 2, 3, 4, 5], y=[1.0, 3, 2, 7, 5, 8])
    elif kind == "binary":
        data = frame(x=np.repeat([-2.0, -1.0, 1.0, 2.0], 2), y=np.tile([0, 1], 4))
    else:
        data = frame(x=[0.0, 5.0, 1.0], time=[1.0, 2.0, 3.0], event=[1, 1, 1])
    original = run(data, kind)["table"].iloc[0]
    data.x += offset
    result = run(data, kind)
    translated = result["table"].iloc[0]
    assert original.status == translated.status == "ok"
    for column in ["coefficient", "standard_error", "effect", "ci_low", "ci_high", "pvalue"]:
        assert translated[column] == pytest.approx(original[column], rel=1e-9, abs=1e-12)
    assert "computational_column_centers" in result["audit"]["fits"]["x"]


@pytest.mark.parametrize("ties", ["efron", "breslow"])
def test_cox_small_feature_increment_with_baseline_translation(ties):
    config = parameters("survival", feature_scales={"x": 1e-6})
    config["outcome"]["ties"] = ties
    data = frame(x=[100.0, 100.000005, 100.000001], time=[1.0, 2.0, 3.0], event=[1, 1, 1])
    row = analyze_outcomes(data, **config)["table"].iloc[0]
    assert row.status == "ok"
    assert row.coefficient == pytest.approx(0, abs=1e-8)
    assert row.standard_error == pytest.approx(np.sqrt(3 / 26), rel=1e-8)


def test_large_response_translation_preserves_ols_slope_and_hc3():
    data = frame(x=[0.0, 1, 2, 3, 4, 5], y=[1.0, 3, 2, 7, 5, 8])
    first = run(data)["table"].iloc[0]
    data.y += 1e15
    result = run(data)
    second = result["table"].iloc[0]
    assert second.status == "ok"
    for column in ["effect", "standard_error", "ci_low", "ci_high", "pvalue"]:
        assert second[column] == pytest.approx(first[column], rel=1e-12, abs=1e-12)
    assert result["audit"]["fits"]["x"]["computational_outcome_center"] > 1e14


def test_numeric_covariate_translation_preserves_adjustment_and_categorical_reference():
    data = frame(
        x=[0.0, 1, 2, 3, 4, 5, 6, 7],
        z=[0.0, 2, 1, 4, 3, 7, 3, 4],
        group=["a", "b"] * 4,
        y=[1.0, 3, 2, 7, 5, 8, 9, 6],
    )
    config = parameters(covariates={"numeric": ["z"], "categorical": {"group": ["a", "b"]}})
    expected = analyze_outcomes(data, **config)["table"].iloc[0]
    data.z += 1e8
    result = analyze_outcomes(data, **config)
    row = result["table"].iloc[0]
    assert row.status == "ok"
    assert row.effect == pytest.approx(expected.effect, rel=1e-12)
    assert row.standard_error == pytest.approx(expected.standard_error, rel=1e-12)
    diagnostic = result["audit"]["fits"]["x"]
    assert diagnostic["design_columns"][-1]["reference"] == "a"
    assert diagnostic["computational_column_centers"][-1] == 0
    assert diagnostic["computational_column_centers"][2] > 1e7
