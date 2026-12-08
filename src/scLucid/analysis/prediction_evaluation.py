"""Independent-unit evaluation of an already frozen binary probability model.

This module performs no model fitting, probability recalibration, cutoff selection,
or outcome-dependent participant selection. Bootstrap intervals condition on the
frozen model and the declared iid biological-unit sampling design.
"""

from __future__ import annotations

from copy import deepcopy

import numpy as np
import pandas as pd
import sklearn
from sklearn.metrics import average_precision_score, brier_score_loss, log_loss, roc_auc_score

_METRICS = (
    "auroc",
    "average_precision",
    "brier",
    "log_loss",
    "event_rate",
    "mean_probability",
    "calibration_bias",
)
_THRESHOLD_METRICS = (
    "tp",
    "tn",
    "fp",
    "fn",
    "sensitivity",
    "specificity",
    "ppv",
    "npv",
    "accuracy",
)
_PREDICTORS = ("model", "baseline", "difference")
_BOOTSTRAP_COLUMNS = [
    "replicate",
    "scope",
    "threshold",
    "metric",
    "model_value",
    "baseline_value",
    "difference_value",
    "model_status",
    "baseline_status",
    "difference_status",
    "model_reason",
    "baseline_reason",
    "difference_reason",
    "n_units",
    "n_events",
    "n_nonevents",
]
_EPS = float(np.finfo(np.float64).eps)


def _exact(value, fields, name):
    if not isinstance(value, dict) or set(value) != set(fields):
        raise ValueError(f"{name} must contain exactly {sorted(fields)}")


def _text(value, name):
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{name} must be a nonempty string")


def _integer(value, minimum, name):
    if type(value) is not int or value < minimum:
        raise ValueError(f"{name} must be an integer >= {minimum}")


def _real(value, name):
    if type(value) not in (float, int) or not np.isfinite(value):
        raise ValueError(f"{name} must be a finite real number, not boolean")


def _validate_evaluation_parameters(evaluation_plan):
    """Validate a complete prespecified evaluation plan, without accessing data."""
    plan = evaluation_plan
    _exact(
        plan,
        {
            "evaluation_id",
            "definition",
            "outcome",
            "unit_namespace",
            "index_definition",
            "prediction_time",
            "thresholds",
            "calibration_bins",
            "min_units",
            "min_events",
            "bootstrap",
        },
        "evaluation_plan",
    )
    for key in (
        "evaluation_id",
        "definition",
        "unit_namespace",
        "index_definition",
        "prediction_time",
    ):
        _text(plan[key], key)
    _exact(plan["outcome"], {"definition", "positive_definition", "window"}, "outcome")
    for key, value in plan["outcome"].items():
        _text(value, f"outcome.{key}")
    for key in ("thresholds", "calibration_bins"):
        values = plan[key]
        if not isinstance(values, list) or not values:
            raise ValueError(f"{key} must be a nonempty list")
        for value in values:
            _real(value, key)
            if not 0 <= value <= 1:
                raise ValueError(f"{key} values must lie in [0, 1]")
        if len(set(values)) != len(values):
            raise ValueError(f"{key} must have unique values")
    bins = plan["calibration_bins"]
    if len(bins) < 2 or bins[0] != 0 or bins[-1] != 1:
        raise ValueError("calibration_bins must start at 0 and end at 1")
    if any(a >= b for a, b in zip(bins, bins[1:])):
        raise ValueError("calibration_bins must be strictly increasing")
    _integer(plan["min_units"], 2, "min_units")
    _integer(plan["min_events"], 1, "min_events")
    boot = plan["bootstrap"]
    _exact(
        boot,
        {"n_resamples", "random_state", "confidence_level", "min_valid_resamples", "method"},
        "bootstrap",
    )
    _integer(boot["n_resamples"], 0, "bootstrap.n_resamples")
    _integer(boot["random_state"], 0, "bootstrap.random_state")
    _integer(boot["min_valid_resamples"], 0, "bootstrap.min_valid_resamples")
    _real(boot["confidence_level"], "bootstrap.confidence_level")
    if not 0 < boot["confidence_level"] < 1:
        raise ValueError("bootstrap.confidence_level must lie strictly between 0 and 1")
    if boot["method"] != "percentile":
        raise ValueError("bootstrap.method must be percentile")
    if boot["n_resamples"] and not 1 <= boot["min_valid_resamples"] <= boot["n_resamples"]:
        raise ValueError("bootstrap.min_valid_resamples must lie in 1..n_resamples when enabled")


def _outcome_values(outcomes, unit_ids):
    if (
        not isinstance(outcomes, pd.DataFrame)
        or not outcomes.columns.is_unique
        or set(outcomes.columns) != {"unit_id", "outcome"}
    ):
        raise ValueError("outcomes must have exactly unique unit_id and outcome columns")
    ids = outcomes["unit_id"].tolist()
    if any(not isinstance(value, str) or not value.strip() for value in ids):
        raise ValueError("outcomes unit_id values must be nonempty strings")
    if len(set(ids)) != len(ids) or set(ids) != set(unit_ids):
        raise ValueError("outcomes unit_id roster must exactly match all prediction units")
    result = []
    for value in outcomes["outcome"].tolist():
        if value is None or value is pd.NA:
            result.append(np.nan)
        elif isinstance(value, (bool, np.bool_)) or not isinstance(
            value, (int, float, np.integer, np.floating)
        ):
            raise ValueError("outcome must be numeric 0/1 or missing, not boolean or string")
        elif np.isnan(value):
            result.append(np.nan)
        elif not np.isfinite(value) or value not in (0, 1):
            raise ValueError("outcome must be numeric 0/1 or missing")
        else:
            result.append(float(value))
    return pd.Series(result, index=ids, dtype=float).loc[unit_ids].to_numpy()


def _score(y, probability, plan):
    """Return value/reason pairs, with class support separate from proper errors."""
    if len(y) < plan["min_units"]:
        return dict.fromkeys(_METRICS, (np.nan, "insufficient_units"))
    enough_classes = min(np.sum(y == 1), np.sum(y == 0)) >= plan["min_events"]
    event_rate = float(np.mean(y))
    mean_probability = float(np.mean(probability))
    result = {
        "brier": (float(brier_score_loss(y, probability, pos_label=1)), ""),
        "log_loss": (
            float(log_loss(y, np.clip(probability, _EPS, 1 - _EPS), labels=[0, 1])),
            "",
        ),
        "event_rate": (event_rate, ""),
        "mean_probability": (mean_probability, ""),
        "calibration_bias": (mean_probability - event_rate, ""),
    }
    if enough_classes:
        result["auroc"] = (float(roc_auc_score(y, probability)), "")
        result["average_precision"] = (float(average_precision_score(y, probability)), "")
    else:
        for metric in ("auroc", "average_precision"):
            result[metric] = (np.nan, "insufficient_class_support")
    return result


def _threshold_score(y, probability, threshold, plan):
    called = probability >= threshold
    event = y == 1
    tp, tn = int(np.sum(called & event)), int(np.sum(~called & ~event))
    fp, fn = int(np.sum(called & ~event)), int(np.sum(~called & event))
    values = {key: (float(value), "") for key, value in dict(tp=tp, tn=tn, fp=fp, fn=fn).items()}
    denominators = {key: len(y) for key in values}
    for name, numerator, denominator in (
        ("sensitivity", tp, tp + fn),
        ("specificity", tn, tn + fp),
        ("ppv", tp, tp + fp),
        ("npv", tn, tn + fn),
        ("accuracy", tp + tn, len(y)),
    ):
        denominators[name] = denominator
        if denominator == 0:
            values[name] = (np.nan, "zero_denominator")
        elif len(y) < plan["min_units"]:
            values[name] = (np.nan, "insufficient_units")
        else:
            values[name] = (float(numerator / denominator), "")
    return values, denominators


def _paired(model, baseline):
    result = {"model": model, "baseline": baseline, "difference": {}}
    for key, (value, reason) in model.items():
        baseline_value, baseline_reason = baseline[key]
        if not reason and not baseline_reason:
            result["difference"][key] = (float(value - baseline_value), "")
        else:
            reasons = sorted({r for r in (reason, baseline_reason) if r})
            result["difference"][key] = (np.nan, ";".join(reasons))
    return result


def _support(y):
    return dict(n_units=len(y), n_events=int(np.sum(y == 1)), n_nonevents=int(np.sum(y == 0)))


def _rows(scores, metric_names, support, **extra):
    rows = []
    for predictor in _PREDICTORS:
        for metric in metric_names:
            value, reason = scores[predictor][metric]
            rows.append(
                dict(
                    predictor=predictor,
                    metric=metric,
                    value=value,
                    status="non_estimable" if reason else "ok",
                    reason=reason,
                    **support,
                    **extra,
                )
            )
    return rows


def _bootstrap_rows(replicate, scope, threshold, scores, metric_names, support):
    rows = []
    for metric in metric_names:
        row = dict(replicate=replicate, scope=scope, threshold=threshold, metric=metric, **support)
        for predictor in _PREDICTORS:
            value, reason = scores[predictor][metric]
            row[f"{predictor}_value"] = value
            row[f"{predictor}_status"] = "non_estimable" if reason else "ok"
            row[f"{predictor}_reason"] = reason
        rows.append(row)
    return rows


def _intervals(rows, bootstrap, plan, scope):
    boot_plan = plan["bootstrap"]
    alpha = (1 - boot_plan["confidence_level"]) / 2
    for row in rows:
        selected = bootstrap.loc[(bootstrap.scope == scope) & (bootstrap.metric == row["metric"])]
        if scope == "threshold":
            selected = selected.loc[selected.threshold == row["threshold"]]
        values = selected[f"{row['predictor']}_value"].to_numpy(dtype=float)
        values = values[np.isfinite(values)]
        row.update(ci_lower=np.nan, ci_upper=np.nan, n_bootstrap_valid=len(values))
        if boot_plan["n_resamples"] == 0:
            row["ci_status"] = "disabled"
        elif row["status"] != "ok":
            row["ci_status"] = "estimate_unavailable"
        elif len(values) < boot_plan["min_valid_resamples"]:
            row["ci_status"] = "insufficient_valid_resamples"
        else:
            lo, hi = np.quantile(values, [alpha, 1 - alpha], method="linear")
            row.update(ci_lower=float(lo), ci_upper=float(hi), ci_status="ok")


def _calibration(y, probabilities, bins):
    rows = []
    for predictor, probability in probabilities.items():
        for index, (lower, upper) in enumerate(zip(bins, bins[1:])):
            last = index == len(bins) - 2
            selected = (probability >= lower) & (
                (probability <= upper) if last else (probability < upper)
            )
            count = int(np.sum(selected))
            rows.append(
                dict(
                    predictor=predictor,
                    bin_index=index,
                    lower=float(lower),
                    upper=float(upper),
                    right_inclusive=last,
                    count=count,
                    mean_probability=float(np.mean(probability[selected])) if count else np.nan,
                    event_fraction=float(np.mean(y[selected])) if count else np.nan,
                    status="measured" if count else "empty",
                )
            )
    return pd.DataFrame(rows)


def evaluate_frozen_binary(predictions, model, prediction_audit, outcomes, *, evaluation_plan):
    """Evaluate bound frozen binary probabilities on declared independent units.

    All roster units survive in ``participants``. The model and its fixed training
    baseline use exactly the same eligible, observed-outcome cohort. Differences
    are model minus baseline; lower Brier/log loss is better, so there is no
    implicit common direction or winner. Empty bins and undefined statistics are
    retained. Independent identity/timing declarations are not independently
    verified by this function.

    Returns a dictionary of five tables (metrics, thresholds, calibration,
    participants, bootstrap) and a content-bound audit dictionary. Counts describe
    the matched cohort even below minimum inferential support. Nonempty bins are
    descriptive, with no additional undeclared per-bin minimum. Bootstrap
    percentile intervals use only defined resamples and expose their counts;
    they condition on the frozen model, not model-development uncertainty.
    """
    from .prediction import _digest, _frame_digest, _verify_predictions

    _validate_evaluation_parameters(evaluation_plan)
    _verify_predictions(predictions, model, prediction_audit)
    if prediction_audit["independence_status"] != "disjoint_declared_identifiers":
        raise ValueError(
            "Independent evaluation requires disjoint declared identifiers and no unknown roles"
        )
    roster = predictions["unit_id"].tolist()
    # Check all roster units before excluding any missing measurement or outcome.
    development = model["development_roles"]
    if any(role["status"] == "unknown" for role in development.values()):
        raise ValueError("Independent evaluation rejects unknown development roles")
    known_ids = {unit for role in development.values() for unit in role["unit_ids"]}
    if known_ids.intersection(roster):
        raise ValueError(
            "Independent evaluation rejects development overlap in the complete roster"
        )
    for key in ("outcome", "unit_namespace", "index_definition"):
        if evaluation_plan[key] != model[key]:
            raise ValueError(f"evaluation_plan.{key} must match the frozen model")
    if (
        evaluation_plan["prediction_time"]
        != prediction_audit["parameters"]["measurement"]["prediction_time"]
    ):
        raise ValueError("evaluation_plan.prediction_time must match the frozen measurement")
    plan = deepcopy(evaluation_plan)
    outcome = _outcome_values(outcomes, roster)
    participants = predictions.copy(deep=True).reset_index(drop=True)
    participants["outcome"] = outcome
    included = predictions["eligible"].to_numpy(dtype=bool) & np.isfinite(outcome)
    participants["included"] = included
    reasons = []
    for eligible, status, value in zip(predictions.eligible, predictions.source_status, outcome):
        reasons.append(
            ";".join(
                ([str(status)] if not eligible else [])
                + (["missing_outcome"] if np.isnan(value) else [])
            )
        )
    participants["exclusion_reason"] = reasons
    y = outcome[included].astype(np.int64)
    probability = predictions["probability"].to_numpy(dtype=float)[included]
    baseline = predictions["baseline_probability"].to_numpy(dtype=float)[included]
    support = _support(y)
    scores = _paired(_score(y, probability, plan), _score(y, baseline, plan))
    metrics = _rows(scores, _METRICS, support)
    thresholds = []
    for threshold in plan["thresholds"]:
        model_scores, model_denominators = _threshold_score(y, probability, threshold, plan)
        baseline_scores, baseline_denominators = _threshold_score(y, baseline, threshold, plan)
        rows = _rows(
            _paired(model_scores, baseline_scores),
            _THRESHOLD_METRICS,
            support,
            threshold=float(threshold),
        )
        for row in rows:
            denominators = {"model": model_denominators, "baseline": baseline_denominators}
            row["denominator"] = (
                float(denominators[row["predictor"]][row["metric"]])
                if row["predictor"] != "difference"
                else np.nan
            )
        thresholds.extend(rows)
    boot_rows = []
    performed = plan["bootstrap"]["n_resamples"] if len(y) else 0
    rng = np.random.default_rng(plan["bootstrap"]["random_state"])
    for replicate in range(performed):
        index = rng.integers(0, len(y), size=len(y))
        ry, rp, rb = y[index], probability[index], baseline[index]
        counts = _support(ry)
        scores = _paired(_score(ry, rp, plan), _score(ry, rb, plan))
        boot_rows.extend(_bootstrap_rows(replicate, "global", np.nan, scores, _METRICS, counts))
        for threshold in plan["thresholds"]:
            scores = _paired(
                _threshold_score(ry, rp, threshold, plan)[0],
                _threshold_score(ry, rb, threshold, plan)[0],
            )
            boot_rows.extend(
                _bootstrap_rows(
                    replicate, "threshold", float(threshold), scores, _THRESHOLD_METRICS, counts
                )
            )
    bootstrap = pd.DataFrame(boot_rows, columns=_BOOTSTRAP_COLUMNS)
    _intervals(metrics, bootstrap, plan, "global")
    _intervals(thresholds, bootstrap, plan, "threshold")
    result = dict(
        metrics=pd.DataFrame(metrics),
        thresholds=pd.DataFrame(thresholds),
        calibration=_calibration(
            y, {"model": probability, "baseline": baseline}, plan["calibration_bins"]
        ),
        participants=participants,
        bootstrap=bootstrap,
    )
    audit = dict(
        schema_version="binary_prediction_evaluation_v1",
        evaluation_plan=plan,
        prediction_id=prediction_audit["prediction_id"],
        model_sha256=prediction_audit["model_sha256"],
        predictions_sha256=prediction_audit["predictions_sha256"],
        prediction_audit_sha256=_digest(prediction_audit),
        outcomes_sha256=_frame_digest(outcomes),
        output_hashes={name: _frame_digest(table) for name, table in result.items()},
        n_roster_units=len(roster),
        n_included_units=len(y),
        n_excluded_units=len(roster) - len(y),
        n_source_unavailable=int((~predictions["eligible"]).sum()),
        n_missing_outcome=int(np.isnan(outcome).sum()),
        n_events=support["n_events"],
        n_nonevents=support["n_nonevents"],
        denominator="same eligible model prediction and observed outcome units for model and baseline",
        threshold_rule="probability >= threshold",
        bin_rule="left closed, right open; final bin includes probability 1",
        calibration_bias_definition="mean_probability minus event_rate",
        difference_definition="model minus fixed training baseline",
        log_loss_clip_epsilon=_EPS,
        n_resamples_requested=plan["bootstrap"]["n_resamples"],
        n_resamples_performed=performed,
        bootstrap_sampling="iid independent-unit indices with replacement; shared model/baseline/threshold indices; not outcome stratified",
        bootstrap_interval="percentile of defined resamples, conditional on frozen model; no development uncertainty",
        quantile_method="linear",
        metric_family=list(_METRICS),
        threshold_metric_family=list(_THRESHOLD_METRICS),
        runtime_versions={
            "numpy": np.__version__,
            "pandas": pd.__version__,
            "scikit-learn": sklearn.__version__,
        },
        independence_status=prediction_audit["independence_status"],
        declaration_limit="identifier completeness, timing, prior outcome-free choices, and iid target-population sampling are caller declarations, not independently verified",
        scientific_validation="NOT_EVALUATED",
    )
    audit["evaluation_result_id"] = _digest(audit)
    result["audit"] = audit
    return result
