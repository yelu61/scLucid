"""Frozen binary evaluation against arithmetic and resampling oracles."""

from copy import deepcopy
from itertools import product

import numpy as np
import pandas as pd
import pytest

from scLucid.analysis.prediction_evaluation import (
    _validate_evaluation_parameters,
    evaluate_frozen_binary,
)


def inputs(probabilities=(0.1, 0.8, 0.4, 0.6), outcomes=(0, 1, 0, 1), *, roles=None, baseline=0.3):
    from scLucid.analysis.prediction import (
        predict_frozen_logistic,
        prepare_prediction_features,
    )

    p = np.asarray(probabilities, dtype=float)
    x = np.full(len(p), np.nan)
    interior = (p > 0) & (p < 1)
    x[interior] = np.log(p[interior] / (1 - p[interior]))
    x[p == 0] = -1000
    x[p == 1] = 1000
    table = pd.DataFrame(
        dict(
            sample=[f"s{i}" for i in range(len(p))],
            patient=[f"p{i}" for i in range(len(p))],
            x=x,
            eligible=np.isfinite(x),
            n_cells=10,
        )
    )
    prepared = prepare_prediction_features(
        table,
        pd.DataFrame(dict(unit_id=table.patient, index_sample_id=table["sample"])),
        sample_key="sample",
        unit_key="patient",
        population_key=None,
        feature_specs=[dict(name="x", value_col="x", population=None)],
        index_definition="baseline v1",
        measurement=dict(
            definition="fixed synthetic log odds",
            version="1",
            source="synthetic fixture",
            origin="external_fixed",
            unit_namespace="synthetic-patient-v1",
            prediction_time="baseline",
            feature_timing="known_at_index",
        ),
    )
    development = {
        role: dict(status="not_used", unit_ids=[], source="synthetic fixed model")
        for role in (
            "feature_discovery",
            "preprocessing",
            "model_fitting",
            "hyperparameter_tuning",
            "probability_calibration",
            "threshold_selection",
            "model_selection",
        )
    }
    development["model_fitting"] = dict(
        status="recorded", unit_ids=["train1", "train2"], source="synthetic training roster"
    )
    development.update(roles or {})
    model = dict(
        schema_version="frozen_logistic_v1",
        model_id="synthetic_fixed_model",
        version="1",
        source="synthetic fixed parameters",
        intended_use="engineering evaluation only",
        unit_namespace="synthetic-patient-v1",
        measurement_id=prepared["audit"]["measurement_id"],
        index_definition="baseline v1",
        outcome=dict(
            definition="synthetic binary endpoint",
            positive_definition="observed synthetic event",
            window="after baseline",
        ),
        features=[dict(name="x", coefficient=1.0, center=0.0, scale=1.0)],
        intercept=0.0,
        baseline_probability=baseline,
        development_roles=development,
    )
    predicted = predict_frozen_logistic(prepared["predictors"], prepared["audit"], model)
    endpoints = pd.DataFrame(dict(unit_id=table.patient, outcome=list(outcomes)))
    plan = dict(
        evaluation_id="synthetic_evaluation",
        definition="frozen model on declared independent synthetic units",
        outcome=deepcopy(model["outcome"]),
        unit_namespace=model["unit_namespace"],
        index_definition=model["index_definition"],
        prediction_time="baseline",
        thresholds=[0.0, 0.5, 1.0],
        calibration_bins=[0.0, 0.25, 0.5, 0.75, 1.0],
        min_units=2,
        min_events=1,
        bootstrap=dict(
            n_resamples=0,
            random_state=42,
            confidence_level=0.95,
            min_valid_resamples=0,
            method="percentile",
        ),
    )
    return predicted, endpoints, plan


def evaluate(predicted, endpoints, plan):
    return evaluate_frozen_binary(
        predicted["predictions"],
        predicted["model"],
        predicted["audit"],
        endpoints,
        evaluation_plan=plan,
    )


def metric(result, name, predictor="model"):
    return result["metrics"].set_index(["predictor", "metric"]).loc[(predictor, name)]


def test_metrics_match_independent_arithmetic_and_preserve_inputs():
    predicted, endpoints, plan = inputs()
    before = deepcopy((predicted, endpoints, plan))
    result = evaluate(predicted, endpoints.iloc[::-1], plan)
    p = predicted["predictions"].probability.to_numpy()
    y = endpoints.outcome.to_numpy()
    auc = np.mean([float(a > b) + 0.5 * (a == b) for a in p[y == 1] for b in p[y == 0]])
    assert metric(result, "auroc").value == pytest.approx(auc)
    assert metric(result, "average_precision").value == pytest.approx(1.0)
    assert metric(result, "brier").value == pytest.approx(np.mean((y - p) ** 2))
    assert metric(result, "log_loss").value == pytest.approx(
        -np.mean(y * np.log(p) + (1 - y) * np.log1p(-p))
    )
    assert metric(result, "calibration_bias").value == pytest.approx(p.mean() - y.mean())
    for name in result["metrics"].metric.unique():
        assert metric(result, name, "difference").value == pytest.approx(
            metric(result, name).value - metric(result, name, "baseline").value
        )
    assert result["bootstrap"].empty
    assert result["metrics"].ci_lower.isna().all()
    assert set(result["metrics"].ci_status) == {"disabled"}
    assert result["audit"]["scientific_validation"] == "NOT_EVALUATED"
    pd.testing.assert_frame_equal(predicted["predictions"], before[0]["predictions"])
    assert predicted["model"] == before[0]["model"]
    assert predicted["audit"] == before[0]["audit"]
    pd.testing.assert_frame_equal(endpoints, before[1])
    assert plan == before[2]


def test_audit_records_actual_metric_backend_versions():
    import sklearn

    predicted, endpoints, plan = inputs()
    result = evaluate(predicted, endpoints, plan)
    assert result["audit"]["runtime_versions"] == {
        "numpy": np.__version__,
        "pandas": pd.__version__,
        "scikit-learn": sklearn.__version__,
    }


@pytest.mark.parametrize("baseline", [0.0, 1.0])
def test_frozen_endpoint_baseline_uses_native_clipping_and_fixed_bins(baseline):
    predicted, endpoints, plan = inputs(baseline=baseline)
    result = evaluate(predicted, endpoints, plan)
    eps = np.finfo(np.float64).eps
    clipped = np.clip(baseline, eps, 1 - eps)
    y = endpoints.outcome.to_numpy()
    assert metric(result, "log_loss", "baseline").value == pytest.approx(
        -np.mean(y * np.log(clipped) + (1 - y) * np.log1p(-clipped))
    )
    assert metric(result, "brier", "baseline").value == pytest.approx(np.mean((y - baseline) ** 2))
    assert metric(result, "auroc", "baseline").value == 0.5
    bins = result["calibration"].query("predictor == 'baseline'")
    assert bins["count"].tolist() == ([4, 0, 0, 0] if baseline == 0 else [0, 0, 0, 4])


def test_missing_roster_and_baseline_use_same_matched_cohort():
    predicted, endpoints, plan = inputs((0.1, 0.8, np.nan, 0.6), (0, 1, 1, np.nan))
    result = evaluate(predicted, endpoints, plan)
    ledger = result["participants"].set_index("unit_id")
    assert list(ledger.index) == ["p0", "p1", "p2", "p3"]
    assert ledger.included.tolist() == [True, True, False, False]
    assert "missing_features" in ledger.loc["p2", "exclusion_reason"]
    assert "missing_outcome" in ledger.loc["p3", "exclusion_reason"]
    assert set(result["metrics"].n_units) == {2}
    assert metric(result, "event_rate", "baseline").value == 0.5
    assert metric(result, "brier", "baseline").value == pytest.approx((0.3**2 + 0.7**2) / 2)
    assert result["audit"]["n_roster_units"] == 4
    assert result["audit"]["n_included_units"] == 2


def test_threshold_equality_endpoints_and_complete_calibration_bins():
    predicted, endpoints, plan = inputs((0.0, 0.5, 1.0, 0.5), (0, 0, 1, 1))
    result = evaluate(predicted, endpoints, plan)
    thresholds = result["thresholds"].set_index(["predictor", "threshold", "metric"])
    for name, value in dict(tp=2, tn=1, fp=1, fn=0).items():
        assert thresholds.loc[("model", 0.5, name), "value"] == value
    assert thresholds.loc[("model", 0.5, "sensitivity"), "value"] == 1
    assert thresholds.loc[("model", 0.5, "specificity"), "value"] == 0.5
    assert thresholds.loc[("model", 0.0, "npv"), "denominator"] == 0
    assert np.isnan(thresholds.loc[("model", 0.0, "npv"), "value"])
    assert thresholds.loc[("model", 0.0, "npv"), "reason"] == "zero_denominator"
    bins = result["calibration"].query("predictor == 'model'")
    assert bins["count"].tolist() == [1, 0, 2, 1]
    assert bins.event_fraction.tolist()[2:] == [0.5, 1.0]
    assert bins.iloc[1].status == "empty"
    assert np.isnan(bins.iloc[1].mean_probability)
    assert bins.right_inclusive.tolist() == [False, False, False, True]
    assert len(result["calibration"]) == 8
    eps = np.finfo(np.float64).eps
    p = np.clip(predicted["predictions"].probability.to_numpy(), eps, 1 - eps)
    y = endpoints.outcome.to_numpy()
    assert metric(result, "log_loss").value == pytest.approx(
        -np.mean(y * np.log(p) + (1 - y) * np.log1p(-p))
    )
    assert result["audit"]["log_loss_clip_epsilon"] == eps


def test_single_class_rank_na_but_proper_error_defined_and_constant_is_not_perfect():
    predicted, endpoints, plan = inputs((0.4, 0.4, 0.4), (1, 1, 1))
    result = evaluate(predicted, endpoints, plan)
    for name in ("auroc", "average_precision"):
        assert np.isnan(metric(result, name).value)
        assert metric(result, name).reason == "insufficient_class_support"
    assert metric(result, "brier").value == pytest.approx(0.36)
    endpoints.outcome = [0, 0, 1]
    result = evaluate(predicted, endpoints, plan)
    assert metric(result, "auroc").value == 0.5
    assert metric(result, "average_precision").value == pytest.approx(1 / 3)
    plan["min_events"] = 2
    result = evaluate(predicted, endpoints, plan)
    assert metric(result, "auroc").status == "non_estimable"
    assert metric(result, "brier").status == "ok"


def test_average_precision_and_auroc_use_ties_as_grouped_rank_information():
    predicted, endpoints, plan = inputs((0.5, 0.5, 0.3, 0.8), (1, 0, 1, 0))
    result = evaluate(predicted, endpoints, plan)
    p = predicted["predictions"].probability.to_numpy()
    y = endpoints.outcome.to_numpy()
    expected_ap = sum(
        np.sum(y[p == value]) / np.sum(y) * np.mean(y[p >= value]) for value in np.unique(p)
    )
    expected_auc = np.mean([float(a > b) + 0.5 * (a == b) for a in p[y == 1] for b in p[y == 0]])
    assert metric(result, "average_precision").value == pytest.approx(expected_ap)
    assert metric(result, "auroc").value == pytest.approx(expected_auc)


def test_evaluation_outputs_own_their_nested_metadata_and_participant_values():
    predicted, endpoints, plan = inputs()
    before = deepcopy((predicted, endpoints, plan))
    result = evaluate(predicted, endpoints, plan)
    result["participants"].loc[0, "probability"] = 0.99
    result["audit"]["evaluation_plan"]["outcome"]["definition"] = "changed"
    result["audit"]["evaluation_plan"]["bootstrap"]["random_state"] = 999
    assert predicted["audit"] == before[0]["audit"]
    assert predicted["model"] == before[0]["model"]
    pd.testing.assert_frame_equal(predicted["predictions"], before[0]["predictions"])
    pd.testing.assert_frame_equal(endpoints, before[1])
    assert plan == before[2]


def test_empty_and_small_matched_cohorts_are_explicit_without_fabricated_bootstrap():
    predicted, endpoints, plan = inputs((np.nan, np.nan), (0, 1))
    plan["bootstrap"].update(n_resamples=5, min_valid_resamples=2)
    result = evaluate(predicted, endpoints, plan)
    assert result["metrics"].value.isna().all()
    assert set(result["metrics"].reason) == {"insufficient_units"}
    assert result["bootstrap"].empty
    assert result["audit"]["n_resamples_performed"] == 0
    assert result["calibration"]["count"].sum() == 0
    predicted, endpoints, plan = inputs((0.5, np.nan), (0, 1))
    result = evaluate(predicted, endpoints, plan)
    assert result["metrics"].value.isna().all()


def test_iid_paired_bootstrap_matches_exhaustive_oracle(monkeypatch):
    import scLucid.analysis.prediction_evaluation as module

    predicted, endpoints, plan = inputs((0.2, 0.4, 0.8), (0, 0, 1))
    draws = list(product(range(3), repeat=3))

    class EnumeratedDraws:
        def __init__(self):
            self.draws = iter(draws)

        def integers(self, low, high, size):
            assert (low, high, size) == (0, 3, 3)
            return np.array(next(self.draws))

    monkeypatch.setattr(module.np.random, "default_rng", lambda seed: EnumeratedDraws())
    plan["bootstrap"].update(n_resamples=27, min_valid_resamples=18, confidence_level=0.8)
    result = evaluate(predicted, endpoints, plan)
    ledger = result["bootstrap"]
    auc = ledger.query("scope == 'global' and metric == 'auroc'")
    assert len(auc) == 27
    assert (auc.model_status == "non_estimable").sum() == 9
    assert metric(result, "auroc").n_bootstrap_valid == 18
    prevalence = ledger.query("scope == 'global' and metric == 'event_rate'")
    assert np.var(prevalence.model_value) == pytest.approx(2 / 27)
    assert (prevalence.difference_value == 0).all()
    values = []
    p = predicted["predictions"].probability.to_numpy()
    y = endpoints.outcome.to_numpy()
    for replicate, draw in enumerate(draws):
        ix = np.array(draw)
        delta = np.mean((y[ix] - p[ix]) ** 2) - np.mean((y[ix] - 0.3) ** 2)
        values.append(delta)
        row = ledger.query(
            "replicate == @replicate and scope == 'global' and metric == 'brier'"
        ).iloc[0]
        assert row.difference_value == pytest.approx(delta)
        threshold = ledger.query(
            "replicate == @replicate and scope == 'threshold' and threshold == 0.5 and metric == 'tp'"
        ).iloc[0]
        assert threshold.model_value == np.sum((y[ix] == 1) & (p[ix] >= 0.5))
    actual = metric(result, "brier", "difference")
    np.testing.assert_allclose([actual.ci_lower, actual.ci_upper], np.quantile(values, [0.1, 0.9]))
    plan["bootstrap"]["min_valid_resamples"] = 19
    result = evaluate(predicted, endpoints, plan)
    assert metric(result, "auroc").ci_status == "insufficient_valid_resamples"
    assert np.isnan(metric(result, "auroc").ci_lower)


@pytest.mark.parametrize("resamples", [0, 19])
def test_seed_reproducibility_and_output_hashes_survive_exact_table_roundtrip(tmp_path, resamples):
    from scLucid.analysis.prediction import _digest, _frame_digest
    from scLucid.utils._table_io import read_table, write_table

    predicted, endpoints, plan = inputs()
    plan["bootstrap"].update(n_resamples=resamples, min_valid_resamples=5)
    first = evaluate(predicted, endpoints, plan)
    second = evaluate(predicted, endpoints, plan)
    for name in ("metrics", "thresholds", "calibration", "participants", "bootstrap"):
        pd.testing.assert_frame_equal(first[name], second[name])
        path = tmp_path / f"{name}.json"
        write_table(path, first[name])
        restored = read_table(path)
        assert _frame_digest(restored) == first["audit"]["output_hashes"][name]
    unsigned = dict(first["audit"])
    assert unsigned.pop("evaluation_result_id") == _digest(unsigned)


@pytest.mark.parametrize("bad", [True, False, "0", "1", 2, -1, np.inf, -np.inf, [], {}])
def test_invalid_outcomes_rejected(bad):
    predicted, endpoints, plan = inputs()
    endpoints["outcome"] = endpoints.outcome.astype(object)
    endpoints.at[0, "outcome"] = bad
    with pytest.raises((ValueError, TypeError), match="outcome"):
        evaluate(predicted, endpoints, plan)


@pytest.mark.parametrize(
    "change", ["missing_unit", "extra_unit", "duplicate_unit", "extra_column", "duplicate_columns"]
)
def test_outcome_roster_schema_is_exact(change):
    predicted, endpoints, plan = inputs()
    if change == "missing_unit":
        endpoints = endpoints.iloc[:-1]
    elif change == "extra_unit":
        endpoints.loc[len(endpoints)] = ["unregistered", 0]
    elif change == "duplicate_unit":
        endpoints.loc[0, "unit_id"] = endpoints.loc[1, "unit_id"]
    elif change == "extra_column":
        endpoints["other"] = 1
    else:
        endpoints.columns = ["unit_id", "unit_id"]
    with pytest.raises((ValueError, TypeError)):
        evaluate(predicted, endpoints, plan)


@pytest.mark.parametrize(
    "key,value",
    [
        ("extra", "x"),
        ("thresholds", [0.5, 0.5]),
        ("thresholds", [True]),
        ("thresholds", []),
        ("thresholds", [np.nan]),
        ("thresholds", [-0.1]),
        ("calibration_bins", [0, 0.5, 0.5, 1]),
        ("calibration_bins", [0.1, 1]),
        ("calibration_bins", [0, 0.9]),
        ("min_units", True),
        ("min_units", 1),
        ("min_events", 0),
        ("prediction_time", ""),
    ],
)
def test_plan_validation_is_strict(key, value):
    _, _, plan = inputs()
    plan[key] = value
    with pytest.raises((ValueError, TypeError)):
        _validate_evaluation_parameters(plan)


@pytest.mark.parametrize(
    "key,value",
    [
        ("n_resamples", True),
        ("n_resamples", -1),
        ("random_state", -1),
        ("confidence_level", 1),
        ("min_valid_resamples", -1),
        ("method", "stratified"),
        ("extra", 1),
    ],
)
def test_bootstrap_plan_validation_is_strict(key, value):
    _, _, plan = inputs()
    plan["bootstrap"][key] = value
    with pytest.raises((ValueError, TypeError)):
        _validate_evaluation_parameters(plan)


@pytest.mark.parametrize(
    "key", ["unit_namespace", "index_definition", "prediction_time", "outcome"]
)
def test_plan_must_match_frozen_measurement_and_outcome(key):
    predicted, endpoints, plan = inputs()
    if key == "outcome":
        plan[key]["window"] = "another outcome window"
    else:
        plan[key] = "different definition"
    with pytest.raises(ValueError, match="match|different|mismatch"):
        evaluate(predicted, endpoints, plan)


def test_unknown_roles_cannot_be_called_independent():
    predicted, endpoints, plan = inputs(
        roles={"model_selection": dict(status="unknown", unit_ids=[], source="not documented")}
    )
    assert predicted["audit"]["independence_status"] == "unverified"
    with pytest.raises(ValueError, match="independen|unknown"):
        evaluate(predicted, endpoints, plan)


def test_known_development_overlap_including_missing_outcome_is_rejected():
    with pytest.raises(ValueError, match="overlap|development"):
        predicted, endpoints, plan = inputs(
            outcomes=(0, 1, 0, np.nan),
            roles={
                "threshold_selection": dict(
                    status="recorded", unit_ids=["p3"], source="known development"
                )
            },
        )
        evaluate(predicted, endpoints, plan)


@pytest.mark.parametrize("changed", ["predictions", "model", "audit"])
def test_upstream_binding_tamper_is_rejected(changed):
    predicted, endpoints, plan = inputs()
    if changed == "predictions":
        predicted[changed].loc[0, "probability"] += 0.01
    elif changed == "model":
        predicted[changed]["intercept"] += 0.01
    else:
        predicted[changed]["roster"][0]["sample_id"] = "other"
    with pytest.raises(ValueError):
        evaluate(predicted, endpoints, plan)
