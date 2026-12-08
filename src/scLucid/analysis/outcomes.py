"""Prespecified, adjusted patient-level associations; never predictor evaluation.

Each focal feature is fitted separately with the same declared covariates. A
failed fit remains in the declared multiplicity family and in the result table.
Measurement timing is a caller declaration, not independent temporal validation.
"""

from __future__ import annotations

import warnings
from copy import deepcopy
from numbers import Integral, Real

import numpy as np
import pandas as pd
from scipy.optimize import linprog
from scipy.stats import norm

__all__ = ["analyze_outcomes"]

_OUTCOMES = {
    "continuous": {"kind", "column", "definition"},
    "binary": {"kind", "column", "definition", "positive_definition"},
    "survival": {
        "kind",
        "time",
        "event",
        "time_unit",
        "time_origin",
        "event_definition",
        "censoring_rule",
        "ties",
    },
}
_TIMING = {"features", "covariates", "index_definition", "outcome_window"}
_RANK_TOL = 1e-10


def _text(value, name):
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{name} must be a nonempty string")


def _names(value, name, *, empty=False):
    if not isinstance(value, list) or (not value and not empty):
        raise ValueError(f"{name} must be an explicit {'possibly empty ' if empty else ''}list")
    for item in value:
        _text(item, name)
    if len(value) != len(set(value)):
        raise ValueError(f"{name} must be unique")


def _positive(value, name):
    if (
        isinstance(value, (bool, np.bool_))
        or not isinstance(value, Real)
        or not np.isfinite(float(value))
        or float(value) <= 0
    ):
        raise ValueError(f"{name} must be a finite positive number")


def _exact(value, keys, name):
    if not isinstance(value, dict) or set(value) != keys:
        raise ValueError(f"{name} requires exactly {sorted(keys)}")


def _validate_parameters(
    *,
    unit_key,
    features,
    outcome,
    covariates,
    feature_scales,
    min_units,
    min_events,
    missing_policy,
    family_id,
    measurement_timing,
    maxiter,
    tolerance,
):
    """Validate the complete reusable task contract without inspecting cohort data.

    Returns a detached dictionary suitable for ``analyze_outcomes(**parameters)``.
    Categorical levels are ordered distinct strings, with the reference first.
    Confidence intervals are fixed at 95%; all models use normal Wald inference.
    """
    _text(unit_key, "unit_key")
    _text(family_id, "family_id")
    _names(features, "features")
    if (
        not isinstance(outcome, dict)
        or not isinstance(outcome.get("kind"), str)
        or outcome["kind"] not in _OUTCOMES
    ):
        raise ValueError("outcome.kind must be continuous, binary, or survival")
    kind = outcome["kind"]
    _exact(outcome, _OUTCOMES[kind], "outcome")
    for key, value in outcome.items():
        _text(value, f"outcome.{key}")
    if kind == "survival" and outcome["ties"] not in {"efron", "breslow"}:
        raise ValueError("outcome.ties must be efron or breslow")
    _exact(covariates, {"numeric", "categorical"}, "covariates")
    _names(covariates["numeric"], "numeric covariates", empty=True)
    if not isinstance(covariates["categorical"], dict):
        raise ValueError("categorical covariates must map columns to ordered levels")
    for column, levels in covariates["categorical"].items():
        _text(column, "categorical covariate")
        _names(levels, f"levels for {column}")
        if len(levels) < 2:
            raise ValueError(f"Declare at least two levels for categorical covariate {column}")
    outcome_columns = (
        [outcome["time"], outcome["event"]] if kind == "survival" else [outcome["column"]]
    )
    roles = [
        unit_key,
        *features,
        *covariates["numeric"],
        *covariates["categorical"],
        *outcome_columns,
    ]
    if len(roles) != len(set(roles)):
        raise ValueError("unit, features, covariates, and outcome columns must be distinct")
    _exact(feature_scales, set(features), "feature_scales")
    for feature, scale in feature_scales.items():
        _positive(scale, f"feature_scales.{feature}")
    for name, value, minimum in [
        ("min_units", min_units, 3),
        ("min_events", min_events, 1),
        ("maxiter", maxiter, 1),
    ]:
        if (
            isinstance(value, (bool, np.bool_))
            or not isinstance(value, Integral)
            or value < minimum
        ):
            raise ValueError(f"{name} must be an integer >= {minimum}")
    if not isinstance(missing_policy, str) or missing_policy not in {"complete_case", "error"}:
        raise ValueError("missing_policy must be complete_case or error")
    _positive(tolerance, "tolerance")
    _exact(measurement_timing, _TIMING, "measurement_timing")
    for key, value in measurement_timing.items():
        _text(value, f"measurement_timing.{key}")
    if any(measurement_timing[key] != "known_at_index" for key in ["features", "covariates"]):
        raise ValueError("measurement_timing features and covariates must be known_at_index")
    if kind == "survival" and outcome["time_origin"] != measurement_timing["index_definition"]:
        raise ValueError(
            "outcome.time_origin must exactly match measurement_timing.index_definition"
        )
    return deepcopy(
        dict(
            unit_key=unit_key,
            features=features,
            outcome=outcome,
            covariates=covariates,
            feature_scales={key: float(value) for key, value in feature_scales.items()},
            min_units=int(min_units),
            min_events=int(min_events),
            missing_policy=missing_policy,
            family_id=family_id,
            measurement_timing=measurement_timing,
            maxiter=int(maxiter),
            tolerance=float(tolerance),
        )
    )


def _cohort_data(cohort, parameters):
    if not isinstance(cohort, pd.DataFrame) or not cohort.columns.is_unique:
        raise ValueError("cohort must be a DataFrame with unique columns")
    p = parameters
    outcome = p["outcome"]
    outcomes = (
        [outcome["time"], outcome["event"]]
        if outcome["kind"] == "survival"
        else [outcome["column"]]
    )
    numeric = [*p["features"], *p["covariates"]["numeric"], *outcomes]
    categorical = p["covariates"]["categorical"]
    required = [p["unit_key"], *numeric, *categorical]
    missing = set(required) - set(cohort.columns)
    if missing:
        raise ValueError(f"Missing cohort columns: {sorted(missing)}")
    data = cohort.loc[:, required].copy(deep=True).reset_index(drop=True)
    ids = data[p["unit_key"]]
    if ids.isna().any() or any(
        isinstance(value, (bool, np.bool_))
        or not isinstance(value, (str, Real))
        or (isinstance(value, Real) and not np.isfinite(value))
        or not str(value).strip()
        for value in ids
    ):
        raise ValueError("Each unit must have a finite, nonempty scalar identifier")
    if ids.duplicated().any() or ids.astype(str).duplicated().any():
        raise ValueError("Duplicate unit identifiers or unit stringification collisions")
    ids = ids.astype(str).to_numpy()
    for column in numeric:
        observed = data[column].dropna()
        if any(
            not isinstance(value, Real) or isinstance(value, (bool, np.bool_)) for value in observed
        ):
            raise ValueError(
                f"{column} must be numeric; implicit string/boolean coding is not supported"
            )
        data[column] = data[column].to_numpy(dtype=float, na_value=np.nan)
        if np.isinf(data[column]).any():
            raise ValueError(f"{column} must contain finite values or explicit missing values")
    for column, levels in categorical.items():
        observed = data[column].dropna()
        if any(not isinstance(value, str) or value not in levels for value in observed):
            raise ValueError(f"{column} contains an undeclared categorical level")
    if outcome["kind"] in {"binary", "survival"}:
        key = outcome["column"] if outcome["kind"] == "binary" else outcome["event"]
        if not data[key].dropna().isin([0.0, 1.0]).all():
            raise ValueError(f"{key} must be explicitly coded 0/1")
    if outcome["kind"] == "survival" and (data[outcome["time"]].dropna() <= 0).any():
        raise ValueError("Survival time must be positive relative to the declared index")
    if p["missing_policy"] == "error" and data.isna().any().any():
        raise ValueError("Selected cohort columns contain missing values")
    return data, ids, outcomes


class _FitError(Exception):
    def __init__(self, reason):
        self.reason = reason
        super().__init__(reason)


def _full_rank(matrix):
    if matrix.shape[0] < matrix.shape[1] or not np.isfinite(matrix).all():
        return False
    singular = np.linalg.svd(matrix, compute_uv=False)
    return bool(len(singular) and singular[0] > 0 and singular[-1] > _RANK_TOL * singular[0])


def _recession_direction(contrasts):
    """Detect a nonzero nonnegative margin, not an unidentifiable zero direction.

    Row scaling is positive and therefore preserves the cone. Feasibility of
    ``A d >= 0, sum(A d) >= 1`` detects complete OR quasi separation. Numerical
    solver failure is an unresolved fit, never evidence that the cone is empty.
    """
    norms = np.linalg.norm(contrasts, axis=1)
    matrix = contrasts[norms > 0] / norms[norms > 0, None]
    if not len(matrix):
        return False
    solution = linprog(
        np.zeros(matrix.shape[1]),
        A_ub=np.vstack([-matrix, -matrix.sum(axis=0)]),
        b_ub=np.r_[np.zeros(len(matrix)), -1.0],
        bounds=[(None, None)] * matrix.shape[1],
        method="highs",
        options={"primal_feasibility_tolerance": 1e-9, "dual_feasibility_tolerance": 1e-9},
    )
    if solution.status == 2:
        return False
    if solution.status != 0 or solution.x is None:
        raise _FitError("separation_check_failed")
    margins = matrix @ solution.x
    if not np.isfinite(margins).all() or margins.min() < -1e-7 or margins.sum() < 1 - 1e-7:
        raise _FitError("separation_check_failed")
    return True


def _risk_contrasts(matrix, times, events):
    """Event minus every member of its risk set, including same-time censoring.

    For Breslow, every tied-event denominator is the full risk sum. An Efron
    denominator has positive weights 1-l/d on tied failures (l=0,...,d-1), and
    weight 1 on other at-risk patients. Its limiting maximum is consequently the
    same risk-set maximum. A nondecreasing likelihood direction requires EVERY
    tied failure to attain that maximum; comparisons between tied failures force
    equality. Strictness of at least one contrast identifies monotone likelihood.
    A zero direction instead means missing risk-set information.
    """
    return np.concatenate(
        [matrix[i : i + 1] - matrix[times >= times[i]] for i in np.flatnonzero(events)], axis=0
    )


def _design(data, feature, p):
    columns = []
    names = []
    if p["outcome"]["kind"] != "survival":
        columns.append(np.ones(len(data)))
        names.append({"role": "intercept"})
    focal = len(columns)
    columns.append(data[feature].to_numpy(dtype=float))
    names.append({"role": "feature", "column": feature})
    for column in p["covariates"]["numeric"]:
        columns.append(data[column].to_numpy(dtype=float))
        names.append({"role": "numeric_covariate", "column": column})
    for column, levels in p["covariates"]["categorical"].items():
        for level in levels[1:]:
            columns.append(data[column].eq(level).to_numpy(dtype=float))
            names.append(
                {
                    "role": "categorical_covariate",
                    "column": column,
                    "level": level,
                    "reference": levels[0],
                }
            )
    matrix = np.column_stack(columns)
    # A change of numeric origin must not dominate conditioning. Center numeric
    # columns at their range midpoint; split the sum to avoid overflow. Intercept
    # and categorical reference coding stay unchanged. This reparameterizes the
    # intercept (OLS/Logit) or baseline hazard (Cox), never the reported slopes.
    centers = np.zeros(matrix.shape[1])
    if len(data):
        for index, name in enumerate(names):
            if name["role"] in {"feature", "numeric_covariate"}:
                centers[index] = matrix[:, index].min() / 2 + matrix[:, index].max() / 2
        matrix = matrix - centers
    scales = np.max(np.abs(matrix), axis=0) if len(data) else np.ones(matrix.shape[1])
    scales[scales == 0] = 1
    return matrix / scales, scales, centers, focal, names


def _information_ok(information):
    if not np.isfinite(information).all():
        return False
    eigenvalues = np.linalg.eigvalsh((information + information.T) / 2)
    return bool(
        np.all(np.diag(information) > 0)
        and eigenvalues[-1] > 0
        and eigenvalues[0] > eigenvalues[-1] * 1e-12
    )


def _fit(matrix, y, events, p, diagnostics):
    import statsmodels.api as sm
    from statsmodels.duration.hazard_regression import PHReg

    kind = p["outcome"]["kind"]
    # Cox identification concerns differences within risk sets, not an arbitrary
    # numeric origin. Its stricter risk-set rank check is performed below.
    if kind != "survival" and not _full_rank(matrix):
        raise _FitError("rank_deficient")
    if kind == "continuous":
        if len(y) <= matrix.shape[1]:
            raise _FitError("insufficient_residual_df")
        orthogonal, _ = np.linalg.qr(matrix, mode="reduced")
        leverage = np.sum(orthogonal**2, axis=1)
        diagnostics["maximum_leverage"] = float(leverage.max())
        if np.any(1 - leverage <= 1e-10):
            raise _FitError("hc3_undefined_leverage")
        outcome_center = float(y.min() / 2 + y.max() / 2)
        diagnostics["computational_outcome_center"] = outcome_center
        centered_y = y - outcome_center
        model = sm.OLS(centered_y, matrix, missing="raise")
        result = model.fit(cov_type="HC3", use_t=False)
        outcome_scale = np.max(np.abs(centered_y))
        if (
            outcome_scale == 0
            or np.linalg.norm(result.resid / outcome_scale) <= np.finfo(float).eps * len(y) * 10
        ):
            raise _FitError("zero_residual_variance")
        diagnostics["convergence_check"] = "closed_form"
    else:
        if kind == "binary":
            if _recession_direction((2 * y - 1)[:, None] * matrix):
                raise _FitError("separation")
            model = sm.Logit(y, matrix, missing="raise")
        else:
            contrasts = _risk_contrasts(matrix, y, events)
            if not _full_rank(contrasts):
                raise _FitError("risk_set_rank_deficient")
            if _recession_direction(contrasts):
                raise _FitError("monotone_likelihood")
            model = PHReg(y, matrix, status=events, ties=p["outcome"]["ties"], missing="raise")
        iterations = []
        result = model.fit(
            method="newton",
            maxiter=p["maxiter"],
            tol=p["tolerance"],
            disp=False,
            callback=lambda coefficients: iterations.append(1),
        )
        diagnostics["iterations_observed"] = len(iterations)
        if kind == "binary" and not result.mle_retvals.get("converged", False):
            raise _FitError("nonconverged")
        score = model.score(result.params)
        normalized_score = float(np.max(np.abs(score)) / len(y))
        diagnostics["normalized_score_max"] = (
            normalized_score if np.isfinite(normalized_score) else None
        )
        if not np.isfinite(normalized_score) or normalized_score > p["tolerance"]:
            raise _FitError("nonconverged")
        if not _information_ok(-model.hessian(result.params)):
            raise _FitError("singular_information")
        diagnostics["convergence_check"] = "score_information_and_warnings"
    covariance = result.cov_params()
    if not np.isfinite(result.params).all() or not _information_ok(covariance):
        raise _FitError("invalid_covariance")
    return result.params, covariance


def _bh_declared(table):
    valid = table.pvalue.notna().to_numpy()
    pvalues = table.pvalue.fillna(1.0).to_numpy()
    order = np.argsort(pvalues, kind="stable")
    ordered = pvalues[order] * len(pvalues) / np.arange(1, len(pvalues) + 1)
    adjusted = np.empty(len(pvalues))
    adjusted[order] = np.minimum(1.0, np.minimum.accumulate(ordered[::-1])[::-1])
    adjusted[~valid] = np.nan
    return adjusted


def analyze_outcomes(
    cohort,
    *,
    unit_key,
    features,
    outcome,
    covariates,
    feature_scales,
    min_units,
    min_events,
    missing_policy,
    family_id,
    measurement_timing,
    maxiter,
    tolerance,
):
    """Associate each declared numeric feature with one patient-level endpoint.

    One independent unit per input row is mandatory. Numeric data, 0/1 outcomes,
    and categorical levels must be explicitly encoded. Complete-case exclusion
    is per feature, using that feature, the outcome, and ALL declared covariates.
    ``min_events`` applies to both binary classes or to observed survival events.
    Survival times must be positive and time_origin must exactly match the
    measurement index; both remain unverified declarations. This API supports
    static baseline covariates and right censoring only, without entry, strata,
    or time-varying effects. Risk-set validation uses O(n_units**2 * n_parameters)
    memory in the worst case and is intended for patient-level cohorts.

    Returns ``table``, ``participants`` (canonical unit IDs), and JSON-safe
    ``audit``. Participant ``included`` denotes complete-case eligibility, not
    successful model estimation. Effects and 95% CIs refer to the declared feature increment;
    ``coefficient``/``standard_error`` remain on the linear/log-odds/log-hazard
    scale. Unestimable rows contain NA inference. BH uses all declared features,
    internally assigning failed tests p=1 but preserving their public p/q as NA.
    No penalized fallback, predictor validation, or causal interpretation occurs.
    """
    p = _validate_parameters(
        unit_key=unit_key,
        features=features,
        outcome=outcome,
        covariates=covariates,
        feature_scales=feature_scales,
        min_units=min_units,
        min_events=min_events,
        missing_policy=missing_policy,
        family_id=family_id,
        measurement_timing=measurement_timing,
        maxiter=maxiter,
        tolerance=tolerance,
    )
    data, ids, outcome_columns = _cohort_data(cohort, p)
    kind = p["outcome"]["kind"]
    effect_type = {
        "continuous": "mean_difference",
        "binary": "odds_ratio",
        "survival": "hazard_ratio",
    }[kind]
    model_name = {"continuous": "ols_hc3", "binary": "logit", "survival": "cox_ph"}[kind]
    shared = [*p["covariates"]["numeric"], *p["covariates"]["categorical"], *outcome_columns]
    records, participation, fit_diagnostics = [], [], {}
    for feature in p["features"]:
        selected = [feature, *shared]
        missing = data[selected].isna()
        included = ~missing.any(axis=1).to_numpy()
        for index, unit in enumerate(ids):
            absent = [column for column in selected if missing.at[index, column]]
            participation.append(
                dict(
                    unit_id=unit,
                    feature=feature,
                    included=bool(included[index]),
                    exclusion_reason="missing:" + ",".join(absent) if absent else "",
                )
            )
        complete = data.loc[included]
        matrix, scales, centers, focal, design_columns = _design(complete, feature, p)
        y = complete[outcome_columns[0]].to_numpy(dtype=float)
        events = (
            complete[p["outcome"]["event"]].to_numpy(dtype=float)
            if kind == "survival"
            else y if kind == "binary" else None
        )
        n_events = int(events.sum()) if events is not None else None
        n_nonevents = int(len(events) - n_events) if events is not None else None
        row = dict(
            feature=feature,
            model=model_name,
            effect_type=effect_type,
            effect=np.nan,
            ci_low=np.nan,
            ci_high=np.nan,
            coefficient=np.nan,
            standard_error=np.nan,
            pvalue=np.nan,
            n_units=len(complete),
            n_events=n_events,
            n_nonevents=n_nonevents,
            n_parameters=matrix.shape[1],
            df_resid=len(complete) - matrix.shape[1] if kind == "continuous" else np.nan,
            status="non_estimable",
            reason="",
            feature_scale=p["feature_scales"][feature],
            family_id=p["family_id"],
            scientific_validation="NOT_EVALUATED",
        )
        diagnostics = {
            "design_columns": design_columns,
            "computational_column_centers": centers.tolist(),
            "computational_column_scales": scales.tolist(),
            "warnings": [],
        }
        fit_diagnostics[feature] = diagnostics
        caught = []
        try:
            if len(complete) < p["min_units"]:
                raise _FitError("insufficient_units")
            if events is not None and n_events < p["min_events"]:
                raise _FitError("insufficient_events")
            if kind == "binary" and n_nonevents < p["min_events"]:
                raise _FitError("insufficient_nonevents")
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                with np.errstate(over="raise", divide="raise", invalid="raise"):
                    beta, covariance = _fit(matrix, y, events, p, diagnostics)
            diagnostics["warnings"] = [f"{type(w.message).__name__}: {w.message}" for w in caught]
            fatal = [
                w
                for w in caught
                if isinstance(w.message, RuntimeWarning)
                or type(w.message).__name__
                in {"ConvergenceWarning", "PerfectSeparationWarning", "HessianInversionWarning"}
            ]
            if fatal:
                raise _FitError("nonconverged")
            multiplier = p["feature_scales"][feature] / scales[focal]
            coefficient = float(beta[focal] * multiplier)
            se = float(np.sqrt(covariance[focal, focal]) * multiplier)
            if not np.isfinite([coefficient, se]).all() or se <= 0:
                raise _FitError("invalid_standard_error")
            interval = coefficient + norm.ppf([0.025, 0.975]) * se
            values = np.r_[coefficient, interval]
            if kind != "continuous":
                with np.errstate(over="raise", under="raise", invalid="raise"):
                    values = np.exp(values)
            if not np.isfinite(values).all():
                raise _FitError("nonfinite_confidence_interval")
            row.update(
                effect=float(values[0]),
                ci_low=float(values[1]),
                ci_high=float(values[2]),
                coefficient=coefficient,
                standard_error=se,
                pvalue=float(2 * norm.sf(abs(coefficient / se))),
                status="ok",
            )
        except _FitError as exc:
            row["reason"] = exc.reason
        except (np.linalg.LinAlgError, FloatingPointError, ValueError, OverflowError) as exc:
            row["reason"] = "numerical_failure"
            diagnostics["failure"] = f"{type(exc).__name__}: {exc}"
        finally:
            diagnostics["warnings"] = [f"{type(w.message).__name__}: {w.message}" for w in caught]
            diagnostics["status"] = row["status"]
            diagnostics["reason"] = row["reason"]
        records.append(row)
    table = pd.DataFrame(records)
    table["pvalue_adj"] = _bh_declared(table)
    from importlib.metadata import version

    audit = dict(
        parameters=p,
        unit_key=p["unit_key"],
        n_units_input=len(data),
        n_features_declared=len(p["features"]),
        n_features_estimable=int(table.status.eq("ok").sum()),
        family_id=p["family_id"],
        multiplicity="BH over all declared features; failed tests occupy p=1 internally and retain public NA",
        confidence_level=0.95,
        inference_distribution="normal",
        covariance_method="HC3" if kind == "continuous" else "observed_information",
        numerical_checks={
            "relative_design_rank_tolerance": _RANK_TOL,
            "relative_positive_definite_tolerance": 1e-12,
            "minimum_hc3_leverage_complement": 1e-10,
            "separation_lp_solver": "scipy.linprog/highs",
            "lp_primal_dual_feasibility_tolerance": 1e-9,
            "optimizer": "closed_form" if kind == "continuous" else "newton",
            "score_check": "maximum absolute score / n_included <= tolerance",
            "numeric_reparameterization": "range-midpoint centering then max-absolute rescaling; categorical reference coding unchanged; continuous response centered; slopes returned per original-unit increment",
        },
        timing_verification="caller_declared_not_independently_verified",
        scientific_validation="NOT_EVALUATED",
        inference_scope="adjusted_association_not_prediction_or_causation",
        design_assumptions="independent units; correct functional form; for Cox proportional hazards and conditionally independent censoring are not independently verified",
        fits=fit_diagnostics,
        backend_versions={
            name: version(name) for name in ["numpy", "pandas", "scipy", "statsmodels"]
        },
    )
    return dict(
        table=table,
        participants=pd.DataFrame(
            participation, columns=["unit_id", "feature", "included", "exclusion_reason"]
        ),
        audit=audit,
    )
