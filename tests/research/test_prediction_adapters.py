"""Frozen Q18 predictors cannot consume evaluation truth or mixed artifacts."""

import json
from copy import deepcopy
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from scLucid.research import plan_research, read_task_output, revise_research, run_research
from scLucid.research.adapters import ADAPTERS
from scLucid.research.store import file_record
from scLucid.utils._table_io import read_table, write_table


def tasks():
    return {
        "features": {
            "adapter": "prediction_features",
            "inputs": {"table": {"input": "measurements"}, "roster": {"input": "roster"}},
        },
        "prediction": {
            "adapter": "frozen_logistic_prediction",
            "inputs": {
                "predictors": {"task": "features", "output": "predictors"},
                "audit": {"task": "features", "output": "audit"},
                "model": {"input": "model"},
            },
        },
        "evaluation": {
            "adapter": "binary_prediction_evaluation",
            "inputs": {
                "predictions": {"task": "prediction", "output": "predictions"},
                "model": {"task": "prediction", "output": "model"},
                "prediction_audit": {"task": "prediction", "output": "audit"},
                "outcomes": {"input": "outcomes"},
            },
        },
    }


def sources():
    return {
        name: {"sha256": str(i) * 64, "parents": {}}
        for i, name in enumerate(["measurements", "roster", "model", "outcomes"])
    }


def test_q18_registers_frozen_prediction_and_binary_evaluation_ports():
    features, prediction, evaluation = [
        ADAPTERS[name]
        for name in [
            "prediction_features",
            "frozen_logistic_prediction",
            "binary_prediction_evaluation",
        ]
    ]
    assert features.questions == prediction.questions == evaluation.questions == ("Q18",)
    assert set(features.outputs) == {"predictors", "selection", "coverage", "audit"}
    assert set(prediction.outputs) == {"predictions", "model", "audit"}
    assert set(evaluation.outputs) == {
        "metrics",
        "thresholds",
        "calibration",
        "participants",
        "bootstrap",
        "audit",
    }
    assert "scikit-learn" in evaluation.distributions


def test_bound_prediction_evaluation_has_no_outcome_ancestor_and_does_not_mutate():
    from scLucid.research.prediction_adapters import validate_prediction_bindings

    graph = tasks()
    before = deepcopy(graph)
    for task in graph.values():
        validate_prediction_bindings(task, graph, sources(), None)
    assert graph == before


@pytest.mark.parametrize(
    "stage,port",
    [
        ("prediction", "predictors"),
        ("prediction", "audit"),
        ("evaluation", "predictions"),
        ("evaluation", "model"),
        ("evaluation", "prediction_audit"),
    ],
)
def test_q18_rejects_external_substituted_bound_ports(stage, port):
    from scLucid.research.prediction_adapters import validate_prediction_bindings

    graph = tasks()
    graph[stage]["inputs"][port] = {"input": "model"}
    with pytest.raises(ValueError, match="producer|ports"):
        validate_prediction_bindings(graph[stage], graph, sources(), None)


@pytest.mark.parametrize("source", ["measurements", "roster", "model"])
def test_outcome_file_alias_cannot_feed_predictor(source):
    from scLucid.research.prediction_adapters import validate_prediction_bindings

    graph, inputs = tasks(), sources()
    inputs[source]["sha256"] = inputs["outcomes"]["sha256"]
    with pytest.raises(ValueError, match="outcome|Outcome"):
        validate_prediction_bindings(graph["evaluation"], graph, inputs, None)


def test_outcome_ancestry_cannot_feed_predictor(monkeypatch):
    from scLucid.research.prediction_adapters import validate_prediction_bindings

    graph, inputs = tasks(), sources()
    inputs["measurements"]["parents"] = {"joined_clinical_source": "a" * 64}
    monkeypatch.setattr(
        "scLucid.research.inputs.InputRegistry.resolve",
        lambda self, key: {"sha256": inputs["outcomes"]["sha256"], "parents": {}},
    )
    with pytest.raises(ValueError, match="outcome|Outcome"):
        validate_prediction_bindings(graph["evaluation"], graph, inputs, "/tmp/q18-audit")


def test_truth_requires_explicit_external_input_not_an_analysis_output():
    from scLucid.research.prediction_adapters import validate_prediction_bindings

    graph = tasks()
    graph["evaluation"]["inputs"]["outcomes"] = {"task": "features", "output": "predictors"}
    with pytest.raises(ValueError, match="outcomes"):
        validate_prediction_bindings(graph["evaluation"], graph, sources(), None)


@pytest.fixture
def study(tmp_path):
    from scLucid.analysis.prediction import prepare_prediction_features

    table = pd.DataFrame(
        {
            "sample": ["s0", "s1", "s2", "s3", "later", "s5"],
            "patient": [f"u{i}" for i in range(6)],
            "a": [-1.0, 1.0, 0.3, 0.1, 8.0, 1.5],
            "b": [0.2, 0.4, 0.1, 1.0, 8.0, 2.0],
            "eligible": [True] * 5 + [False],
            "n_cells": [10] * 5 + [1],
        }
    )
    roster = pd.DataFrame(
        {"unit_id": [f"u{i}" for i in range(6)], "index_sample_id": [f"s{i}" for i in range(6)]}
    )
    outcome = {
        "definition": "Synthetic binary event",
        "positive_definition": "event=1",
        "window": "index to day30",
    }
    parameters = dict(
        sample_key="sample",
        unit_key="patient",
        population_key=None,
        feature_specs=[dict(name=k, value_col=k, population=None) for k in ["a", "b"]],
        index_definition="Prespecified baseline specimen",
        measurement=dict(
            definition="Fixed synthetic measurements",
            version="1",
            source="Engineering fixture",
            origin="external_fixed",
            unit_namespace="study-patient",
            prediction_time="baseline",
            feature_timing="known_at_index",
        ),
    )
    prepared = prepare_prediction_features(table, roster, **parameters)
    model = dict(
        schema_version="frozen_logistic_v1",
        model_id="fixture",
        version="1",
        source="Fixed arithmetic fixture; no biological fitting",
        intended_use="Engineering only",
        unit_namespace="study-patient",
        measurement_id=prepared["audit"]["measurement_id"],
        index_definition=parameters["index_definition"],
        outcome=outcome,
        features=[
            dict(name=k, coefficient=v, center=0.0, scale=1.0) for k, v in [("a", 1.0), ("b", -0.5)]
        ],
        intercept=-0.2,
        baseline_probability=0.5,
        development_roles={
            role: dict(
                status="not_used",
                unit_ids=[],
                source="Prespecified synthetic rule; no data-driven development",
            )
            for role in [
                "feature_discovery",
                "preprocessing",
                "model_fitting",
                "hyperparameter_tuning",
                "probability_calibration",
                "threshold_selection",
                "model_selection",
            ]
        },
    )
    outcomes = pd.DataFrame(
        {"unit_id": roster.unit_id, "outcome": [0.0, 1.0, 0.0, np.nan, 1.0, 0.0]}
    )
    for name, frame in [("measurements", table), ("roster", roster), ("outcomes", outcomes)]:
        write_table(tmp_path / f"{name}.json", frame, index=False)
    (tmp_path / "model.json").write_text(json.dumps(model, allow_nan=False))
    graph = tasks()
    review = dict(
        status="accepted_with_limits",
        evidence="Frozen independent-unit fixture",
        limitations=["Engineering simulation, no clinical validity"],
    )
    plan = dict(
        evaluation_id="binary-fixture",
        definition="Prespecified independent binary check",
        outcome=outcome,
        unit_namespace="study-patient",
        index_definition=parameters["index_definition"],
        prediction_time="baseline",
        thresholds=[0.5],
        calibration_bins=[0.0, 0.25, 0.5, 0.75, 1.0],
        min_units=2,
        min_events=1,
        bootstrap=dict(
            n_resamples=20,
            random_state=20261202,
            confidence_level=0.95,
            min_valid_resamples=8,
            method="percentile",
        ),
    )
    for name, task in graph.items():
        task.update(id=name, question_ids=["Q18"], review=deepcopy(review), parameters={})
    graph["features"]["parameters"] = parameters
    graph["evaluation"]["parameters"] = {"evaluation_plan": plan}
    spec = dict(
        schema_version="research-v0.2",
        catalog_version="rq-v2-draft",
        research=dict(
            entry="R08",
            question="How do frozen probabilities perform?",
            intended_use="exploratory",
            alternatives=["Coverage and model mismatch"],
            unanswered=["Clinical validity"],
            requires_malignancy=False,
        ),
        inputs={
            name: dict(
                path=str(tmp_path / f"{name}.json"),
                kind=kind,
                provenance=dict(source="Synthetic fixture", evidence_role="engineering"),
            )
            for name, kind in [
                ("measurements", "table"),
                ("roster", "table"),
                ("outcomes", "table"),
                ("model", "json"),
            ]
        },
        tasks=list(graph.values()),
    )
    return spec, tmp_path / "store"


def test_q18_plan_is_read_only_and_requires_explicit_dependencies(study):
    spec, store = study
    spec["tasks"].reverse()
    result = plan_research(spec, store)
    assert result["eligible"], result
    assert result["order"] == ["features", "prediction", "evaluation"]
    assert not store.exists()


def test_actual_binary_workflow_repeat_and_threshold_revision(study):
    spec, store = study
    original = {name: file_record(value["path"]) for name, value in spec["inputs"].items()}
    revised = deepcopy(spec)
    revised["tasks"][2]["parameters"]["evaluation_plan"]["thresholds"] = [0.25, 0.5]
    first = run_research(spec, store)
    assert first["execution_status"] == "COMPLETED", first
    assert first["feedback"]["research_status"] == "REVIEW_REQUIRED"
    assert first["feedback"]["actions"]
    for tid, task in first["tasks"].items():
        for port in task["outputs"]:
            read_task_output(store, first["run_id"], tid, port)
    predictions = read_task_output(store, first["run_id"], "prediction", "predictions")
    assert len(predictions) == 6 and predictions.eligible.sum() == 4
    participants = read_task_output(store, first["run_id"], "evaluation", "participants")
    assert len(participants) == 6 and participants.included.sum() == 3
    second = run_research(spec, store)
    assert all(node["reused"] for node in second["nodes"].values())
    declaration = revise_research(
        store,
        first["run_id"],
        revised,
        rationale="Predeclared threshold sensitivity",
        decisions=["Keep original model and probabilities frozen"],
    )
    third = run_research(declaration, store)
    assert third["execution_status"] == "COMPLETED", third
    assert {tid: node["reused"] for tid, node in third["nodes"].items()} == {
        "features": True,
        "prediction": True,
        "evaluation": False,
    }
    assert all(
        file_record(spec["inputs"][name]["path"]) == value for name, value in original.items()
    )


@pytest.mark.parametrize("changed", ["outcomes", "model"])
def test_outcome_or_model_revision_recomputes_only_its_descendants(study, changed):
    spec, store = study
    first = run_research(spec, store)
    assert first["execution_status"] == "COMPLETED", first
    updated = deepcopy(spec)
    source = Path(spec["inputs"][changed]["path"])
    replacement = source.with_name(f"new_{changed}.json")
    if changed == "outcomes":
        table = read_table(source)
        table.loc[0, "outcome"] = 1.0
        write_table(replacement, table, index=False)
    else:
        model = json.loads(source.read_text())
        model["intercept"] = -0.4
        model["version"] = "2"
        replacement.write_text(json.dumps(model, allow_nan=False))
    updated["inputs"][changed]["path"] = str(replacement)
    second = run_research(updated, store)
    assert second["execution_status"] == "COMPLETED", second
    assert {tid: node["reused"] for tid, node in second["nodes"].items()} == {
        "features": True,
        "prediction": changed == "outcomes",
        "evaluation": False,
    }


def test_q18_real_plan_rejects_an_outcome_file_alias_before_any_execution(study):
    spec, store = study
    spec["inputs"]["measurements"]["path"] = spec["inputs"]["outcomes"]["path"]
    result = plan_research(spec, store)
    assert not result["eligible"]
    assert any("outcome ancestry" in check.get("detail", "") for check in result["checks"])
    assert not store.exists()


@pytest.mark.parametrize("registered", [False, True])
def test_real_registered_transitive_outcome_ancestry_is_rejected_without_writes(study, registered):
    from scLucid.research import InputRegistry

    spec, store = study
    registry = InputRegistry(store)
    truth = registry.register_file(**spec["inputs"]["outcomes"])
    intermediate_path = store.parent / "clinical_export.json"
    intermediate_path.write_text('{"description":"derived from outcomes"}')
    intermediate = registry.register_file(
        intermediate_path,
        kind="json",
        provenance={"source": "Clinical export", "evidence_role": "engineering"},
        parents={"truth": truth["key"]},
    )
    spec["inputs"]["measurements"]["parents"] = {"export": intermediate["key"]}
    if registered:
        measurement = registry.register_file(**spec["inputs"]["measurements"])
        spec["inputs"]["measurements"] = {"reference": measurement["key"]}
    before = {str(p.relative_to(store)): file_record(p) for p in store.rglob("*") if p.is_file()}
    result = plan_research(spec, store)
    assert not result["eligible"]
    assert any("outcome ancestry" in check.get("detail", "") for check in result["checks"])
    assert before == {
        str(p.relative_to(store)): file_record(p) for p in store.rglob("*") if p.is_file()
    }
    assert not (store / "runs").exists()
