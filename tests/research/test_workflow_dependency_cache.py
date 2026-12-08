"""Adding an evaluator cannot alter an already frozen predictor's software scope."""

import json
from copy import deepcopy
from dataclasses import replace

import pytest

from scLucid.research import read_task_output, run_research
from scLucid.research.adapters import ADAPTERS, _adapter
from scLucid.research.store import IntegrityError
from tests.research.test_prediction_adapters import study as study


def _node_implementation(root, run, task):
    path = root / run["nodes"][task]["path"] / "manifest.json"
    return json.loads(path.read_text())["payload"]["parameters"]["implementation"]


def test_adding_actual_q18_evaluation_reuses_frozen_feature_and_prediction_nodes(study):
    specification, root = study
    prediction_only = deepcopy(specification)
    prediction_only["tasks"] = prediction_only["tasks"][:2]
    prediction_only["inputs"].pop("outcomes")
    first = run_research(prediction_only, root)
    history = (root / "runs" / first["run_id"] / "run.json").read_bytes()
    second = run_research(specification, root)
    assert second["execution_status"] == "COMPLETED"
    assert {name: node["reused"] for name, node in second["nodes"].items()} == {
        "features": True,
        "prediction": True,
        "evaluation": False,
    }
    assert "scikit-learn" not in first["implementation"]["software"]
    assert "scikit-learn" in second["implementation"]["software"]
    for task in ("features", "prediction"):
        assert _node_implementation(root, first, task) == _node_implementation(root, second, task)
        assert "scikit-learn" not in _node_implementation(root, second, task)["software"]
    assert "scikit-learn" in _node_implementation(root, second, "evaluation")["software"]
    assert history == (root / "runs" / first["run_id"] / "run.json").read_bytes()
    for task, state in second["tasks"].items():
        for port in state["outputs"]:
            read_task_output(root, second["run_id"], task, port)


def test_dependency_version_change_recomputes_only_user_and_downstream(study, monkeypatch):
    from scLucid.research import runner

    specification, root = study

    def consume(data):
        return {"audit": {"upstream_prediction_id": data["prediction_id"]}}

    monkeypatch.setitem(
        ADAPTERS,
        "test_evaluation_consumer",
        _adapter(["Q18"], {"data": "json"}, {"audit": "json"}, consume, ["Engineering only"]),
    )
    specification["tasks"].append(
        {
            "id": "consumer",
            "adapter": "test_evaluation_consumer",
            "question_ids": ["Q18"],
            "inputs": {"data": {"task": "evaluation", "output": "audit"}},
            "parameters": {},
            "review": deepcopy(specification["tasks"][0]["review"]),
        }
    )
    original_version = runner.version
    state = {"version": original_version("scikit-learn")}
    monkeypatch.setattr(
        runner,
        "version",
        lambda name: state["version"] if name == "scikit-learn" else original_version(name),
    )
    first = run_research(specification, root)
    repeated = run_research(specification, root)
    assert all(node["reused"] for node in repeated["nodes"].values())
    state["version"] += "+simulated-changed-build"
    changed = run_research(specification, root)
    assert {name: node["reused"] for name, node in changed["nodes"].items()} == {
        "features": True,
        "prediction": True,
        "evaluation": False,
        "consumer": False,
    }
    assert first["implementation"]["software"] != changed["implementation"]["software"]
    assert _node_implementation(root, first, "consumer") == _node_implementation(
        root, changed, "consumer"
    )  # Its parent artifact changes, not its own software dependency.


def test_full_run_implementation_is_still_rechecked_after_execution(study, monkeypatch):
    from scLucid.research import runner

    specification, root = study
    original_version = runner.version
    state = {"version": original_version("scikit-learn")}
    monkeypatch.setattr(
        runner,
        "version",
        lambda name: state["version"] if name == "scikit-learn" else original_version(name),
    )
    adapter = ADAPTERS["binary_prediction_evaluation"]

    def evaluation(predictions, model, prediction_audit, outcomes, *, evaluation_plan):
        result = adapter.function(
            predictions,
            model,
            prediction_audit,
            outcomes,
            evaluation_plan=evaluation_plan,
        )
        state["version"] += "+changed-during-execution"
        return result

    monkeypatch.setitem(
        ADAPTERS, "binary_prediction_evaluation", replace(adapter, function=evaluation)
    )
    failed = run_research(specification, root, return_failed=True)
    assert failed["execution_status"] == "FAILED"
    assert "Implementation changed during execution" in failed["error"]["message"]
    assert failed["implementation"]["software"]["scikit-learn"] == original_version("scikit-learn")


@pytest.mark.parametrize("changed", ["source", "software"])
def test_task_scopes_cannot_mix_distinct_initial_implementation_snapshots(
    study, monkeypatch, changed
):
    from scLucid.research import runner

    specification, root = study
    implementation = runner._implementation

    def drift(distributions=()):
        result = implementation(distributions)
        if not distributions:  # The feature scope is sampled after the full union.
            if changed == "source":
                result["source_digest"] = "0" * 64
            else:
                result["software"]["numpy"] += "+changed-during-snapshot"
        return result

    monkeypatch.setattr(runner, "_implementation", drift)
    with pytest.raises(IntegrityError, match="resolving task software scopes"):
        run_research(specification, root)
    assert not root.exists()
