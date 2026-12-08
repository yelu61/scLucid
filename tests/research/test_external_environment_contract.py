"""Task-local external backend identity must bind cache and successful publication."""

import json
import os
from copy import deepcopy

import pytest

from scLucid.research import get_catalog, plan_research, run_research
from scLucid.research.adapters import ADAPTERS, _adapter
from scLucid.research.store import ArtifactStore, IntegrityError


@pytest.fixture
def external_study(tmp_path, monkeypatch):
    state = {"build": "build-A", "failure": False, "change_during": False, "calls": []}
    source = tmp_path / "source.json"
    source.write_text('{"value": 3}')

    def probe(parameters):
        state["calls"].append(deepcopy(parameters))
        if state["failure"]:
            raise RuntimeError("external backend unavailable")
        return {"backend": parameters["backend"], "content_sha256": state["build"]}

    def external(data, *, backend, label):
        if state["change_during"]:
            state["build"] = "changed-during-execution"
        return {"result": {"value": data["value"] + 1, "label": label}}

    def local(data, *, label):
        return {"result": {"value": data["value"] + 1, "label": label}}

    monkeypatch.setitem(
        ADAPTERS,
        "test_external",
        _adapter(
            ["Q09"],
            {"data": "json"},
            {"result": "json"},
            external,
            ["Synthetic runtime fixture only"],
            environment_probe=probe,
        ),
    )
    monkeypatch.setitem(
        ADAPTERS,
        "test_local",
        _adapter(["Q09"], {"data": "json"}, {"result": "json"}, local, ["Synthetic only"]),
    )

    def task(tid, adapter, binding, parameters):
        return {
            "id": tid,
            "adapter": adapter,
            "question_ids": ["Q09"],
            "inputs": {"data": binding},
            "parameters": parameters,
            "review": {
                "status": "accepted_with_limits",
                "evidence": "Synthetic execution contract",
                "limitations": ["No biological inference"],
            },
        }

    specification = {
        "schema_version": "research-v0.2",
        "catalog_version": "rq-v2-draft",
        "research": {
            "entry": "R-custom",
            "question": "Does backend identity bind the affected task?",
            "intended_use": "exploratory",
            "alternatives": ["Stale backend"],
            "unanswered": ["Scientific validation"],
            "requires_malignancy": False,
        },
        "inputs": {
            "source": {
                "path": str(source),
                "kind": "json",
                "provenance": {"source": "synthetic", "evidence_role": "engineering"},
            }
        },
        "tasks": [
            task(
                "external",
                "test_external",
                {"input": "source"},
                {"backend": "synthetic-engine", "label": "external"},
            ),
            task(
                "dependent",
                "test_local",
                {"task": "external", "output": "result"},
                {"label": "dependent"},
            ),
            task("unrelated", "test_local", {"input": "source"}, {"label": "unrelated"}),
        ],
    }
    return specification, tmp_path / "store", state


def _latest_failure(root):
    records = [json.loads(path.read_text()) for path in root.glob("runs/*/run.json")]
    return next(record for record in records if record["execution_status"] == "FAILED")


def test_catalog_and_plan_describe_probe_without_executing_it(external_study):
    spec, root, state = external_study
    description = ADAPTERS["test_external"].describe()
    assert description["requires_environment_probe"] is True
    assert ADAPTERS["test_local"].describe()["requires_environment_probe"] is False
    get_catalog()
    assert plan_research(spec, root)["eligible"]
    assert state["calls"] == [] and not root.exists()


def test_backend_change_invalidates_only_its_task_and_dependents(external_study):
    spec, root, state = external_study
    original = deepcopy(spec)
    first = run_research(spec, root)
    first_bytes = (root / "runs" / first["run_id"] / "run.json").read_bytes()
    second = run_research(spec, root)
    assert all(node["reused"] for node in second["nodes"].values())
    identity = {"backend": "synthetic-engine", "content_sha256": "build-A"}
    assert first["external_environments"] == {"external": identity}
    assert first["tasks"]["external"]["external_environment"] == identity
    node_path = root / first["nodes"]["external"]["path"]
    assert json.loads((node_path / "task.json").read_text())["external_environment"] == identity
    payload = json.loads((node_path / "manifest.json").read_text())["payload"]
    assert payload["parameters"]["external_environment"] == identity
    state["build"] = "build-B"
    third = run_research(spec, root)
    assert not third["nodes"]["external"]["reused"]
    assert not third["nodes"]["dependent"]["reused"]
    assert third["nodes"]["unrelated"]["reused"]
    assert first_bytes == (root / "runs" / first["run_id"] / "run.json").read_bytes()
    assert spec == original


def test_probe_failure_never_reads_existing_cache(external_study, monkeypatch):
    spec, root, state = external_study
    run_research(spec, root)
    state["failure"] = True

    def forbidden(*args, **kwargs):
        pytest.fail("A failed environment probe must not reach cached artifacts")

    monkeypatch.setattr(ArtifactStore, "_verify", forbidden)
    with pytest.raises(IntegrityError, match="external.*environment|environment.*external"):
        run_research(spec, root)
    failed = _latest_failure(root)
    assert failed["nodes"] == {}
    assert failed["tasks"]["external"]["status"] == "FAILED"


@pytest.mark.parametrize("tree", [False, True])
def test_backend_change_during_execution_does_not_publish_node(external_study, monkeypatch, tree):
    from dataclasses import replace

    spec, root, state = external_study
    if tree:
        adapter = ADAPTERS["test_external"]

        def workspace(data, *, backend, label, _output_root):
            return adapter.function(data, backend=backend, label=label)

        monkeypatch.setitem(
            ADAPTERS,
            "test_external",
            replace(
                adapter,
                function=workspace,
                uses_workspace=True,
            ),
        )
    state["change_during"] = True
    with pytest.raises(IntegrityError, match="[Ee]xternal.*changed|[Ee]nvironment.*changed"):
        run_research(spec, root)
    failed = _latest_failure(root)
    assert failed["nodes"] == {}
    assert not any(row["kind"].startswith("task:") for row in ArtifactStore(root).inventory())
    assert not list((root / "objects").glob(".pending-*"))


@pytest.mark.parametrize(
    "identity",
    [
        None,
        {},
        [],
        {"build": float("nan")},
        {1: "bad-key"},
        {"nested": {False: "bad-key"}},
        {"build": object()},
    ],
)
def test_invalid_probe_identity_fails_closed(external_study, monkeypatch, identity):
    from dataclasses import replace

    spec, root, _ = external_study
    monkeypatch.setitem(
        ADAPTERS,
        "test_external",
        replace(
            ADAPTERS["test_external"],
            environment_probe=lambda parameters: identity,
        ),
    )
    with pytest.raises(IntegrityError, match="environment"):
        run_research(spec, root)
    assert _latest_failure(root)["nodes"] == {}


def test_no_probe_preserves_task_payload_and_cache_behavior(external_study):
    spec, root, state = external_study
    spec["tasks"] = [spec["tasks"][-1]]
    first = run_research(spec, root)
    repeat = run_research(spec, root)
    assert repeat["nodes"]["unrelated"]["reused"]
    assert state["calls"] == []
    assert first["external_environments"] == {}
    assert "external_environment" not in first["tasks"]["unrelated"]
    node_path = root / first["nodes"]["unrelated"]["path"]
    payload = json.loads((node_path / "manifest.json").read_text())["payload"]
    assert "external_environment" not in payload["parameters"]


def test_identity_comparison_preserves_json_scalar_types(external_study, monkeypatch):
    from dataclasses import replace

    spec, root, _ = external_study
    identity = {"version": True}
    original = ADAPTERS["test_external"]

    def changed(data, *, backend, label):
        identity["version"] = 1  # Python considers True == 1; JSON identities differ.
        return original.function(data, backend=backend, label=label)

    monkeypatch.setitem(
        ADAPTERS,
        "test_external",
        replace(
            original,
            function=changed,
            environment_probe=lambda parameters: identity,
        ),
    )
    with pytest.raises(IntegrityError, match="environment.*changed"):
        run_research(spec, root)
    assert _latest_failure(root)["nodes"] == {}


def test_later_probe_failure_retains_prior_identity_and_original_error(external_study, monkeypatch):
    from dataclasses import replace

    spec, root, _ = external_study
    later = deepcopy(spec["tasks"][0])
    later["id"] = "later"
    later["parameters"]["label"] = "later"
    spec["tasks"].append(later)

    def probe(parameters):
        if parameters["label"] == "later":
            raise OSError("backend executable absent")
        parameters["label"] = "mutated probe-local declaration"
        return {"build": "recorded-before-failure"}

    original = deepcopy(spec)
    monkeypatch.setitem(
        ADAPTERS,
        "test_external",
        replace(
            ADAPTERS["test_external"],
            environment_probe=probe,
        ),
    )
    with pytest.raises(IntegrityError, match="later"):
        run_research(spec, root)
    failed = _latest_failure(root)
    assert failed["external_environments"] == {"external": {"build": "recorded-before-failure"}}
    assert failed["tasks"]["later"]["environment_error"] == {
        "type": "OSError",
        "message": "backend executable absent",
    }
    assert failed["nodes"] == {} and failed["inputs"] == {}
    assert failed["specification"] == original and spec == original


def test_backend_change_after_its_task_is_detected_before_run_completion(
    external_study, monkeypatch
):
    from dataclasses import replace

    spec, root, state = external_study
    original = ADAPTERS["test_local"]

    def later_change(data, *, label):
        state["build"] = "changed-after-external-task"
        return original.function(data, label=label)

    monkeypatch.setitem(ADAPTERS, "test_local", replace(original, function=later_change))
    with pytest.raises(IntegrityError, match="run_completion"):
        run_research(spec, root)
    failed = _latest_failure(root)
    assert failed["tasks"]["external"]["environment_verification"] == {
        "status": "FAILED",
        "phase": "run_completion",
    }
    assert (
        failed["tasks"]["external"]["observed_external_environment"]["content_sha256"]
        == state["build"]
    )


def test_backend_change_while_reusing_cache_is_not_recorded_as_success(external_study, monkeypatch):
    spec, root, state = external_study
    first = run_research(spec, root)
    original_verify = ArtifactStore._verify

    def changed_during_read(store, path, payload):
        result = original_verify(store, path, payload)
        if payload["kind"] == "task:test_external":
            state["build"] = "changed-during-cache-read"
        return result

    monkeypatch.setattr(ArtifactStore, "_verify", changed_during_read)
    with pytest.raises(IntegrityError, match="after_materialization"):
        run_research(spec, root)
    failed = _latest_failure(root)
    assert failed["nodes"] == {}
    assert first["execution_status"] == "COMPLETED"


def test_r_source_content_is_part_of_implementation_identity(tmp_path, monkeypatch):
    from scLucid.research import runner

    package = tmp_path / "package"
    (package / "research").mkdir(parents=True)
    (package / "tools" / "trajectory").mkdir(parents=True)
    fake_runner = package / "research" / "runner.py"
    fake_runner.write_text("# fixture\n")
    script = package / "tools" / "trajectory" / "run.R"
    script.write_text("value <- 1\n")
    monkeypatch.setattr(runner, "__file__", str(fake_runner))
    first = runner._implementation()
    assert "tools/trajectory/run.R" in first["source_files"]
    before = script.stat()
    script.write_text("value <- 2\n")
    os.utime(script, ns=(before.st_atime_ns, before.st_mtime_ns))
    second = runner._implementation()
    assert first["source_digest"] != second["source_digest"]
