"""Frozen binary prediction, independent outcomes and auditable Q18 evaluation.

PYTHONPATH=src python examples/02_key_api/research_prediction.py --output-dir /tmp/q18-demo

The directory must not exist. No H5AD, model optimizer, training procedure,
threshold search or calibration fitting is used. The only estimated development
quantity is incidence from eight separately declared synthetic labels. Fixed
logistic coefficients are engineering constants, not a trained clinical model.
All models and evaluation variants are written before outcomes are evaluated.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from copy import deepcopy
from pathlib import Path

import numpy as np
import pandas as pd

from scLucid.research import (
    evaluate_method_candidates,
    plan_method_competition,
    read_method_competition,
    read_method_evaluation,
    read_research_run,
    read_task_output,
    revise_research,
    run_method_candidates,
    run_research,
)
from scLucid.utils._table_io import write_table

LIMIT = "Synthetic engineering validation of frozen predictions, not clinical accuracy, biological validation or model selection"
CANDIDATES = ("constant", "fixed_logistic")
ROLES = (
    "feature_discovery",
    "preprocessing",
    "model_fitting",
    "hyperparameter_tuning",
    "probability_calibration",
    "threshold_selection",
    "model_selection",
)


def synthetic_inputs():
    units = [f"p{i:02d}" for i in range(16)]
    samples = [f"s{i:02d}" for i in range(16)]
    table = pd.DataFrame(
        {
            "sample": samples[:15],
            "patient": units[:15],
            "x1": np.linspace(-1.5, 1.5, 16)[:15],
            "x2": np.resize(np.array([-1.0, 0.0, 1.0, 0.0]), 16)[:15],
            "eligible": [True] * 14 + [False],
            "n_cells": [10] * 14 + [1],
        }
    )
    roster = pd.DataFrame({"unit_id": units, "index_sample_id": samples})
    outcomes = pd.DataFrame(
        {
            "unit_id": units,
            "outcome": [
                0.0,
                0.0,
                1.0,
                0.0,
                0.0,
                1.0,
                0.0,
                1.0,
                0.0,
                1.0,
                1.0,
                0.0,
                1.0,
                np.nan,
                1.0,
                0.0,
            ],
        }
    )
    development = pd.DataFrame(
        {"unit_id": [f"dev{i:02d}" for i in range(8)], "outcome": [0, 1, 0, 0, 1, 0, 1, 0]}
    )
    return table, roster, outcomes, development


def feature_parameters():
    return {
        "sample_key": "sample",
        "unit_key": "patient",
        "population_key": None,
        "feature_specs": [
            {"name": key, "value_col": key, "population": None} for key in ["x1", "x2"]
        ],
        "index_definition": "prespecified synthetic baseline specimen v1",
        "measurement": {
            "definition": "two externally fixed synthetic baseline measurements",
            "version": "1",
            "source": "research_prediction.py synthetic_inputs; no outcome-derived features",
            "origin": "external_fixed",
            "unit_namespace": "q18-demo-patient-v1",
            "prediction_time": "baseline",
            "feature_timing": "known_at_index",
        },
    }


def frozen_model(name, measurement_id, development):
    incidence = float(development.outcome.mean())
    roles = {
        role: {
            "status": "not_used",
            "unit_ids": [],
            "source": "Predeclared engineering constants; no selection using any unit labels",
        }
        for role in ROLES
    }
    roles["model_fitting"] = {
        "status": "recorded",
        "unit_ids": development.unit_id.tolist(),
        "source": "development_labels.json: only fixed incidence estimated as 3/8; logistic slopes/centers/scales are hand-declared engineering constants, no optimizer fit",
    }
    model = {
        "schema_version": "frozen_logistic_v1",
        "model_id": name,
        "version": "1",
        "source": "Frozen engineering model; independent development labels estimate incidence only",
        "intended_use": LIMIT,
        "unit_namespace": "q18-demo-patient-v1",
        "measurement_id": measurement_id,
        "index_definition": feature_parameters()["index_definition"],
        "outcome": {
            "definition": "synthetic binary event",
            "positive_definition": "recorded event equals one",
            "window": "baseline to synthetic day30",
        },
        "features": [
            {"name": "x1", "coefficient": 0.8, "center": 0.2, "scale": 1.2},
            {"name": "x2", "coefficient": -0.45, "center": -0.1, "scale": 0.8},
        ],
        "intercept": -0.35,
        "baseline_probability": incidence,
        "development_roles": roles,
    }
    if name == "constant":
        model["intercept"] = float(np.log(incidence / (1 - incidence)))
        for feature in model["features"]:
            feature["coefficient"] = 0.0
    return model


def evaluation_plan(model, revised=False):
    return {
        "evaluation_id": "q18-demo-prespecified",
        "definition": "Held-separate synthetic outcomes after predictor freezing",
        "outcome": deepcopy(model["outcome"]),
        "unit_namespace": model["unit_namespace"],
        "index_definition": model["index_definition"],
        "prediction_time": "baseline",
        "thresholds": [0.25, 0.5, 0.75] if revised else [0.0, 0.5, 1.0],
        "calibration_bins": [0.0, 0.25, 0.5, 0.75, 1.0],
        "min_units": 4,
        "min_events": 1,
        "bootstrap": {
            "n_resamples": 64,
            "random_state": 20261202,
            "confidence_level": 0.9,
            "min_valid_resamples": 32,
            "method": "percentile",
        },
    }


def workflow(output, name, model, *, evaluate=False, revised=False):
    review = {
        "status": "accepted_with_limits",
        "evidence": "Frozen synthetic inputs, roles and rules before outcome evaluation",
        "limitations": [
            LIMIT,
            "Declared roles and timing do not prove independent biological identities",
        ],
    }
    spec = {
        "schema_version": "research-v0.2",
        "catalog_version": "rq-v2-draft",
        "research": {
            "entry": "R-custom",
            "question": "How does a frozen probability model behave on explicitly independent synthetic units?",
            "intended_use": "exploratory",
            "alternatives": ["Fixed development-incidence prediction"],
            "unanswered": ["Clinical transport", "Independent biological validation"],
            "requires_malignancy": False,
        },
        "inputs": {
            key: {
                "path": str(output / filename),
                "kind": kind,
                "provenance": {
                    "source": "Frozen synthetic fixture",
                    "evidence_role": "engineering_simulation",
                },
            }
            for key, filename, kind in [
                ("measurements", "measurements.json", "table"),
                ("roster", "roster.json", "table"),
                ("model", f"{name}_model.json", "json"),
            ]
        },
        "tasks": [
            {
                "id": "features",
                "adapter": "prediction_features",
                "question_ids": ["Q18"],
                "inputs": {"table": {"input": "measurements"}, "roster": {"input": "roster"}},
                "parameters": feature_parameters(),
                "review": deepcopy(review),
            },
            {
                "id": "prediction",
                "adapter": "frozen_logistic_prediction",
                "question_ids": ["Q18"],
                "inputs": {
                    "predictors": {"task": "features", "output": "predictors"},
                    "audit": {"task": "features", "output": "audit"},
                    "model": {"input": "model"},
                },
                "parameters": {},
                "review": deepcopy(review),
            },
        ],
    }
    if evaluate:
        spec["inputs"]["outcomes"] = {
            "path": str(output / "outcomes.json"),
            "kind": "table",
            "provenance": {
                "source": "Separate synthetic evaluation outcome roster",
                "evidence_role": "engineering_simulation",
            },
        }
        spec["tasks"].append(
            {
                "id": "evaluation",
                "adapter": "binary_prediction_evaluation",
                "question_ids": ["Q18"],
                "inputs": {
                    "predictions": {"task": "prediction", "output": "predictions"},
                    "model": {"task": "prediction", "output": "model"},
                    "prediction_audit": {"task": "prediction", "output": "audit"},
                    "outcomes": {"input": "outcomes"},
                },
                "parameters": {"evaluation_plan": evaluation_plan(model, revised)},
                "review": deepcopy(review),
            }
        )
    return spec


def competition_spec(output, models):
    candidates = []
    for name in CANDIDATES:
        candidates.append(
            {
                "id": name,
                "role": "baseline" if name == "constant" else "challenger",
                "applicability": "eligible",
                "reason": "Frozen engineering rule; no estimator training or outcome-dependent selection",
                "workflow": workflow(output, name, models[name]),
                "outputs": {
                    "task": "prediction",
                    "values_port": "predictions",
                    "identities_port": "predictions",
                    "observation_key": "unit_id",
                    "sample_key": "sample_id",
                    "unit_key": "unit_id",
                    "value_key": "probability",
                    "eligibility": {"column": "eligible", "allowed_values": [True]},
                    "components": None,
                    "single_component_id": "binary_probability",
                },
                "method": {
                    "method_id": name,
                    "implementation_provenance": "scLucid frozen_logistic_prediction using fixed portable parameters",
                    "adoption_evidence": "Engineering demonstration only; no comparative clinical adoption claim",
                    "maintenance_evidence": "Local source fingerprint and tested portable contract",
                    "representation_id": "same_two_baseline_features",
                    "supervision_id": "prespecified_rules_and_disjoint_incidence_labels",
                    "quantity_id": "binary_event_value",
                    "scale_id": "unit_interval",
                    "value_unit": "dimensionless",
                    "known_training_unit_ids": models[name]["development_roles"]["model_fitting"][
                        "unit_ids"
                    ],
                },
            }
        )
    return {
        "schema_version": "method-competition-v0.1",
        "question": {
            "research_entry": "R-custom",
            "question": "Prespecified frozen probability candidates and complete unit coverage",
            "estimand": "Probability error against observed binary outcomes; RMSE squared equals Brier on the same pairs",
            "population": "Sixteen synthetic independent units with one fixed index specimen",
            "data_role": "engineering_simulation",
            "limitations": [
                LIMIT,
                "Generic probability error/rank metrics do not replace the full Q18 binary evaluator",
            ],
        },
        "reference": {
            "path": str(output / "reference.json"),
            "provenance": "Held-separate synthetic binary outcomes, never passed to prediction tasks",
            "contract": {
                "target_id": "binary_event",
                "reference_kind": "external_fixed",
                "quantity_id": "binary_event_value",
                "scale_id": "unit_interval",
                "value_unit": "dimensionless",
                "provenance": "Fixed engineering event labels; not clinical truth",
            },
        },
        "candidates": candidates,
        "evaluation": {
            "metrics": [
                {"name": "signed_spearman", "min_pairs": 3},
                {"name": "rmse", "min_pairs": 3},
            ],
            "mode": "across_units",
            "comparability": "matched",
        },
    }


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def fingerprint(path):
    raw = path.read_bytes()
    return {"sha256": hashlib.sha256(raw).hexdigest(), "bytes": len(raw)}


def prepare_inputs(output):
    from scLucid.analysis.prediction import prepare_prediction_features

    output = Path(output).expanduser().resolve()
    output.mkdir(parents=True, exist_ok=False)
    table, roster, outcomes, development = synthetic_inputs()
    prepared = prepare_prediction_features(table, roster, **feature_parameters())
    for name, frame in [
        ("measurements", table),
        ("roster", roster),
        ("development_labels", development),
    ]:
        write_table(output / f"{name}.json", frame, index=False)
    models = {
        name: frozen_model(name, prepared["audit"]["measurement_id"], development)
        for name in CANDIDATES
    }
    for name, model in models.items():
        write_json(output / f"{name}_model.json", model)
    designs = {
        "competition": competition_spec(output, models),
        "evaluation": {
            name: workflow(output, name, model, evaluate=True) for name, model in models.items()
        },
        "threshold_revision": {
            name: workflow(output, name, model, evaluate=True, revised=True)
            for name, model in models.items()
        },
    }
    write_json(output / "prespecified_designs.json", designs)
    write_json(
        output / "NOFIT.json",
        {
            "estimator_training_executed": False,
            "baseline_incidence_computed": True,
            "development_units": development.unit_id.tolist(),
            "development_event_count": int(development.outcome.sum()),
            "fixed_incidence": float(development.outcome.mean()),
            "coefficient_origin": "Manual engineering constants, not trained parameters",
            "scientific_validation": "NOT_EVALUATED",
        },
    )
    # Truth files are separate and written only after every model and decision is frozen.
    write_table(output / "outcomes.json", outcomes, index=False)
    reference = pd.DataFrame(
        {
            "observation_id": roster.unit_id,
            "sample_id": roster.index_sample_id,
            "unit_id": roster.unit_id,
            "reference_value": outcomes.outcome,
            "reference_status": np.where(outcomes.outcome.notna(), "available", "unavailable"),
        }
    )
    write_table(output / "reference.json", reference, index=False)
    write_json(
        output / "freeze_manifest.json",
        {p.name: fingerprint(p) for p in sorted(output.iterdir()) if p.is_file()},
    )
    return designs


def binary_oracle(y, p):
    """Independent arithmetic; no calls to scikit-learn metric implementations."""
    y, p = np.asarray(y), np.asarray(p)
    eps = np.finfo(float).eps
    clipped = np.clip(p, eps, 1 - eps)
    if (y == 1).any() and (y == 0).any():
        auc = float(np.mean([float(a > b) + 0.5 * (a == b) for a in p[y == 1] for b in p[y == 0]]))
        total_events, previous_recall, ap = int(y.sum()), 0.0, 0.0
        for threshold in sorted(set(p), reverse=True):
            selected = p >= threshold
            hits = int(y[selected].sum())
            recall = hits / total_events
            ap += (recall - previous_recall) * hits / int(selected.sum())
            previous_recall = recall
    else:
        auc, ap = np.nan, np.nan
    return {
        "auroc": auc,
        "average_precision": float(ap),
        "brier": float(np.mean((y - p) ** 2)),
        "log_loss": float(-np.mean(y * np.log(clipped) + (1 - y) * np.log1p(-clipped))),
        "event_rate": float(y.mean()),
        "mean_probability": float(p.mean()),
        "calibration_bias": float(p.mean() - y.mean()),
    }


def verify_evaluation(outputs, model, plan, outcomes):
    prediction = outputs["prediction"]["predictions"]
    feature_frame = outputs["features"]["predictors"]
    values = feature_frame[[f["name"] for f in model["features"]]].to_numpy(dtype=float)
    z = np.full(len(values), model["intercept"])
    for j, feature in enumerate(model["features"]):
        z += (values[:, j] - feature["center"]) / feature["scale"] * feature["coefficient"]
    finite = np.isfinite(values).all(axis=1)
    np.testing.assert_allclose(
        prediction.loc[finite, "probability"], 1 / (1 + np.exp(-z[finite])), rtol=1e-14, atol=1e-14
    )
    assert prediction.loc[~finite, "probability"].isna().all()
    assert prediction.eligible.sum() == 14
    result = outputs["evaluation"]
    participants = result["participants"]
    assert len(participants) == 16 and participants.included.sum() == 13
    assert participants.unit_id.tolist() == [f"p{i:02d}" for i in range(16)]
    exclusions = participants.set_index("unit_id").exclusion_reason
    assert exclusions["p13"] == "missing_outcome"
    assert exclusions["p14"] == exclusions["p15"] == "missing_features"
    coverage = outputs["features"]["coverage"]
    assert set(coverage.loc[coverage.unit_id.eq("p14"), "reason"]) == {"source_ineligible"}
    assert set(coverage.loc[coverage.unit_id.eq("p15"), "reason"]) == {"missing_index_sample"}
    truth = outcomes.set_index("unit_id").loc[prediction.unit_id, "outcome"].to_numpy()
    included = finite & np.isfinite(truth)
    y, p = truth[included], prediction.probability.to_numpy()[included]
    baseline = np.full(len(y), model["baseline_probability"])
    expected = {"model": binary_oracle(y, p), "baseline": binary_oracle(y, baseline)}
    expected["difference"] = {
        key: expected["model"][key] - expected["baseline"][key] for key in expected["model"]
    }
    metrics = result["metrics"].set_index(["predictor", "metric"])
    for name, scores in expected.items():
        for metric, value in scores.items():
            np.testing.assert_allclose(metrics.loc[(name, metric), "value"], value, atol=1e-12)
    thresholds = result["thresholds"].set_index(["predictor", "threshold", "metric"])
    for predictor, probs in [("model", p), ("baseline", baseline)]:
        for threshold in plan["thresholds"]:
            called = probs >= threshold
            counts = {
                "tp": int(np.sum(called & (y == 1))),
                "tn": int(np.sum(~called & (y == 0))),
                "fp": int(np.sum(called & (y == 0))),
                "fn": int(np.sum(~called & (y == 1))),
            }
            for name, count in counts.items():
                assert thresholds.loc[(predictor, threshold, name), "value"] == count
            for rate, numerator, denominator in [
                ("sensitivity", counts["tp"], counts["tp"] + counts["fn"]),
                ("specificity", counts["tn"], counts["tn"] + counts["fp"]),
                ("ppv", counts["tp"], counts["tp"] + counts["fp"]),
                ("npv", counts["tn"], counts["tn"] + counts["fn"]),
                ("accuracy", counts["tp"] + counts["tn"], len(y)),
            ]:
                row = thresholds.loc[(predictor, threshold, rate)]
                assert row.denominator == denominator
                if denominator:
                    np.testing.assert_allclose(row.value, numerator / denominator)
                else:
                    assert pd.isna(row.value) and row.reason == "zero_denominator"
        bins = (
            result["calibration"]
            .loc[result["calibration"].predictor.eq(predictor)]
            .sort_values("bin_index")
        )
        for j, row in enumerate(bins.itertuples(index=False)):
            lo, hi = plan["calibration_bins"][j : j + 2]
            selected = (probs >= lo) & ((probs <= hi) if j == len(bins) - 1 else (probs < hi))
            assert row.count == selected.sum()
            if selected.any():
                np.testing.assert_allclose(
                    [row.mean_probability, row.event_fraction],
                    [probs[selected].mean(), y[selected].mean()],
                )
            else:
                assert row.status == "empty" and pd.isna(row.mean_probability)
    rng = np.random.default_rng(plan["bootstrap"]["random_state"])
    deltas, valid_aucs = [], 0
    bootstrap = result["bootstrap"]
    for replicate in range(plan["bootstrap"]["n_resamples"]):
        ix = rng.integers(0, len(y), size=len(y))
        delta = np.mean((y[ix] - p[ix]) ** 2) - np.mean((y[ix] - baseline[ix]) ** 2)
        deltas.append(delta)
        valid_aucs += int(np.unique(y[ix]).size == 2)
        row = bootstrap.loc[
            bootstrap.replicate.eq(replicate)
            & bootstrap.scope.eq("global")
            & bootstrap.metric.eq("brier")
        ].iloc[0]
        np.testing.assert_allclose(row.difference_value, delta, atol=1e-12)
    ci = np.quantile(deltas, [0.05, 0.95])
    np.testing.assert_allclose(
        metrics.loc[("difference", "brier"), ["ci_lower", "ci_upper"]].astype(float), ci, atol=1e-12
    )
    assert metrics.loc[("model", "auroc"), "n_bootstrap_valid"] == valid_aucs
    assert metrics.loc[("difference", "brier"), "n_bootstrap_valid"] == 64
    return {
        "oracle_pass": True,
        "n_prediction_available": int(finite.sum()),
        "n_evaluation_included": int(included.sum()),
        **expected["model"],
        "excluded_unit_reasons": exclusions.loc[["p13", "p14", "p15"]].to_dict(),
        "bootstrap_valid_auroc": valid_aucs,
    }


def remember(directories, history):
    for directory in directories:
        for path in directory.rglob("*"):
            if path.is_file():
                value = fingerprint(path)
                assert path not in history or history[path] == value
                history[path] = value


def read_run(store, run, history, source_digest):
    saved = read_research_run(store, run["run_id"])
    assert saved["execution_status"] == "COMPLETED"
    assert saved["implementation"]["source_digest"] == source_digest
    outputs = {
        task: {
            port: read_task_output(store, saved["run_id"], task, port) for port in entry["outputs"]
        }
        for task, entry in saved["tasks"].items()
    }
    remember(
        [
            store / "runs" / saved["run_id"],
            *(store / node["path"] for node in saved["nodes"].values()),
        ],
        history,
    )
    return outputs


def run_demo(output):
    output = Path(output).expanduser()
    if output.exists() or output.is_symlink():
        raise FileExistsError("--output-dir must not exist")
    output = output.resolve()
    designs = prepare_inputs(output)
    sources = {p: fingerprint(p) for p in output.iterdir() if p.is_file()}
    script_source = fingerprint(Path(__file__).resolve())
    store, history = output / "store", {}
    plan = plan_method_competition(designs["competition"], store)
    write_json(output / "competition_plan.json", plan)
    if not plan["eligible"]:
        raise RuntimeError(f"Frozen competition blocked: {plan['checks']}")
    first = run_method_candidates(designs["competition"], store)
    repeated = run_method_candidates(designs["competition"], store)
    source_digest = first["frozen"]["implementation"]["source_digest"]
    for record in [first, repeated]:
        assert record["frozen"]["implementation"]["source_digest"] == source_digest
        assert read_method_competition(store, record["competition_id"]) == record
        remember([store / "competitions" / record["competition_id"]], history)
        for candidate in record["candidates"].values():
            assert candidate["status"] == "COMPLETED"
            read_run(
                store, read_research_run(store, candidate["run"]["run_id"]), history, source_digest
            )
    repeat_reuse = {
        name: {
            task: node["reused"]
            for task, node in read_research_run(store, item["run"]["run_id"])["nodes"].items()
        }
        for name, item in repeated["candidates"].items()
    }
    assert all(all(nodes.values()) for nodes in repeat_reuse.values())
    generic = evaluate_method_candidates(store, first["competition_id"])
    reread = read_method_evaluation(
        store, first["competition_id"], generic["record"]["evaluation_id"]
    )
    assert reread["record"] == generic["record"]
    for port in generic["record"]["outputs"]:
        if isinstance(generic[port], pd.DataFrame):
            pd.testing.assert_frame_equal(generic[port], reread[port])
        else:
            assert generic[port] == reread[port]
    assert evaluate_method_candidates(store, first["competition_id"])["reused"]
    remember([store / "method_evaluations" / generic["record"]["evaluation_id"]], history)
    _, _, outcomes, _ = synthetic_inputs()
    summaries = {}
    for name in CANDIDATES:
        parent_run = first["candidates"][name]["run"]["run_id"]
        evaluated_spec = revise_research(
            store,
            parent_run,
            designs["evaluation"][name],
            rationale="Execute the already frozen independent-outcome evaluation after prediction artifacts exist",
            decisions=[
                "Outcomes enter evaluation only",
                "Keep model, measurements, baseline and all decisions frozen",
            ],
        )
        write_json(output / f"{name}_evaluation_spec.json", evaluated_spec)
        sources[output / f"{name}_evaluation_spec.json"] = fingerprint(
            output / f"{name}_evaluation_spec.json"
        )
        evaluated = run_research(evaluated_spec, store)
        assert evaluated["parent_run"]["run_id"] == parent_run
        assert (
            evaluated["nodes"]["features"]["reused"] and evaluated["nodes"]["prediction"]["reused"]
        )
        outputs = read_run(store, evaluated, history, source_digest)
        model = outputs["prediction"]["model"]
        oracle = verify_evaluation(outputs, model, evaluation_plan(model), outcomes)
        repeated_run = run_research(evaluated_spec, store)
        repeated_outputs = read_run(store, repeated_run, history, source_digest)
        assert all(node["reused"] for node in repeated_run["nodes"].values())
        pd.testing.assert_frame_equal(
            outputs["prediction"]["predictions"], repeated_outputs["prediction"]["predictions"]
        )
        revised_spec = revise_research(
            store,
            evaluated["run_id"],
            designs["threshold_revision"][name],
            rationale="Apply the prespecified threshold-only reporting sensitivity",
            decisions=[
                "Thresholds were frozen before evaluating outcomes",
                "No cutoff selection, retraining or recalibration",
                "Keep all patients and prior history",
            ],
        )
        write_json(output / f"{name}_threshold_revision_spec.json", revised_spec)
        sources[output / f"{name}_threshold_revision_spec.json"] = fingerprint(
            output / f"{name}_threshold_revision_spec.json"
        )
        revised = run_research(revised_spec, store)
        revised_outputs = read_run(store, revised, history, source_digest)
        assert revised["parent_run"]["run_id"] == evaluated["run_id"]
        reuse = {task: node["reused"] for task, node in revised["nodes"].items()}
        assert reuse == {"features": True, "prediction": True, "evaluation": False}
        verify_evaluation(revised_outputs, model, evaluation_plan(model, revised=True), outcomes)
        pd.testing.assert_frame_equal(
            outputs["prediction"]["predictions"], revised_outputs["prediction"]["predictions"]
        )
        rmse = (
            generic["metrics"]
            .loc[generic["metrics"].candidate_id.eq(name) & generic["metrics"].metric.eq("rmse")]
            .iloc[0]
        )
        assert rmse.n_expected == 16 and rmse.n_paired == 13
        np.testing.assert_allclose(rmse.value**2, oracle["brier"], atol=1e-12)
        summaries[name] = {
            **oracle,
            "evaluation_run_id": evaluated["run_id"],
            "repeat_run_id": repeated_run["run_id"],
            "threshold_revision_run_id": revised["run_id"],
            "repeat_all_reused": True,
            "threshold_revision_reused": reuse,
            "prediction_reused_when_adding_evaluation": True,
            "ports_read": sum(
                sum(len(x) for x in o.values())
                for o in [outputs, repeated_outputs, revised_outputs]
            ),
        }
    assert all(fingerprint(p) == value for p, value in sources.items())
    assert all(fingerprint(p) == value for p, value in history.items())
    assert fingerprint(Path(__file__).resolve()) == script_source
    write_json(
        output / "historical_hashes.json",
        {str(p.relative_to(output)): value for p, value in history.items()},
    )
    summary = {
        "scientific_validation": "NOT_EVALUATED",
        "claim_boundary": LIMIT,
        "n_expected_units": 16,
        "n_matched_units": 13,
        "no_winner": True,
        "no_h5ad": not any(output.rglob("*.h5ad")),
        "estimator_training_executed": False,
        "sources_unchanged": True,
        "history_unchanged": True,
        "source_digest": source_digest,
        "script_source": script_source,
        "sources": {str(p.relative_to(output)): value for p, value in sources.items()},
        "competition_id": first["competition_id"],
        "competition_repeat_id": repeated["competition_id"],
        "generic_evaluation_id": generic["record"]["evaluation_id"],
        "competition_repeat_reuse": repeat_reuse,
        "generic_metric_boundary": "RMSE squared equals Brier on the same complete pairs; generic ranking/error does not replace binary discrimination/calibration/threshold evaluation",
        "candidates": summaries,
    }
    write_json(output / "demo_summary.json", summary)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    try:
        summary = run_demo(args.output_dir)
    except FileExistsError as exc:
        parser.error(str(exc))
    print(
        json.dumps(
            {
                "summary": str(args.output_dir.resolve() / "demo_summary.json"),
                "n_expected": summary["n_expected_units"],
                "n_matched": summary["n_matched_units"],
                "no_winner": True,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
