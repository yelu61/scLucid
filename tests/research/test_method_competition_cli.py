"""Real CLI dispatch preserves statuses, frozen history and read-only evaluation."""

import json

import pytest

from scLucid.research import __main__ as cli
from scLucid.research import competition
from tests.research.test_method_competition import study as study


def _write_spec(store, specification):
    path = store.parent / "competition-spec.json"
    path.write_text(json.dumps(specification, allow_nan=False), encoding="utf-8")
    return path


def _invoke(capsys, *arguments):
    status = cli.main([str(argument) for argument in arguments])
    captured = capsys.readouterr()
    assert not captured.err

    def invalid_constant(value):
        raise AssertionError(f"CLI emitted nonstandard JSON value: {value}")

    return status, json.loads(captured.out, parse_constant=invalid_constant)


def test_cli_plan_run_show_and_frozen_evaluation_reuse(study, capsys, monkeypatch):
    spec, store, calls, source, reference = study
    path = _write_spec(store, spec)
    status, plan = _invoke(capsys, "competition-plan", path, "--store", store)
    assert status == 0 and plan["eligible"]
    assert not store.exists() and not calls

    status, record = _invoke(capsys, "competition-run", path, "--store", store)
    assert status == 0 and record["execution_status"] == "COMPLETED"
    assert record["scientific_validation"] == "NOT_EVALUATED"
    cid = record["competition_id"]
    status, repeated = _invoke(capsys, "competition-run", path, "--store", store)
    assert status == 0 and repeated["competition_id"] != cid
    assert all(
        state["costs"]["cache_mode"] == "reused" for state in repeated["candidates"].values()
    )
    assert len(calls) == 2

    source.unlink()
    reference.unlink()
    status, loaded = _invoke(capsys, "competition-show", cid, "--store", store)
    assert status == 0 and loaded == record

    def forbidden(*args, **kwargs):
        pytest.fail("CLI evaluation/readback must not execute candidate workflows")

    monkeypatch.setattr(competition, "run_research", forbidden)
    monkeypatch.setattr(cli, "run_research", forbidden)
    monkeypatch.setattr(cli, "run_method_candidates", forbidden)
    status, evaluated = _invoke(capsys, "competition-evaluate", cid, "--store", store)
    assert status == 0 and evaluated["execution_status"] == "COMPLETED"
    assert evaluated["reused"] is False
    eid = evaluated["evaluation_id"]
    status, cached = _invoke(capsys, "competition-evaluate", cid, "--store", store)
    assert status == 0 and cached["reused"] is True
    assert cached["evaluation_id"] == eid and len(calls) == 2
    status, restored = _invoke(capsys, "evaluation-show", cid, eid, "--store", store)
    assert status == 0
    assert restored == {key: value for key, value in evaluated.items() if key != "reused"}
    status, historical = _invoke(capsys, "competition-show", cid, "--store", store)
    assert status == 0 and historical == record


def test_cli_blocked_plan_returns_json_and_status_two_without_execution(study, capsys):
    spec, store, calls, _, _ = study
    spec["evaluation"]["metrics"] = [{"name": "unknown_metric", "min_pairs": 1}]
    status, plan = _invoke(capsys, "competition-plan", _write_spec(store, spec), "--store", store)
    assert status == 2 and plan["eligible"] is False
    assert any(check["status"] == "BLOCKED" for check in plan["checks"])
    assert not calls and not store.exists()


@pytest.mark.parametrize("failure", ["FAILED", "BLOCKED"])
def test_cli_candidate_failure_or_block_returns_one_but_saved_id_remains_readable(
    study, capsys, failure
):
    spec, store, calls, _, _ = study
    parameters = spec["candidates"][1]["workflow"]["tasks"][0]["parameters"]
    if failure == "FAILED":
        parameters["fail"] = True
    else:
        parameters["unknown_parameter"] = True
    status, record = _invoke(capsys, "competition-run", _write_spec(store, spec), "--store", store)
    assert status == 1
    assert record["execution_status"] == "COMPLETED"
    assert record["candidates"]["baseline"]["status"] == "COMPLETED"
    assert record["candidates"]["challenger"]["status"] == failure
    assert len(calls) == (2 if failure == "FAILED" else 1)
    status, restored = _invoke(
        capsys, "competition-show", record["competition_id"], "--store", store
    )
    assert status == 0 and restored == record


def test_cli_not_applicable_candidate_alone_is_not_execution_failure(study, capsys):
    spec, store, calls, _, _ = study
    spec["candidates"][1].update(
        applicability="not_applicable",
        reason="No applicable assay; declared before execution",
        workflow=None,
        outputs=None,
    )
    status, record = _invoke(capsys, "competition-run", _write_spec(store, spec), "--store", store)
    assert status == 0 and record["execution_status"] == "COMPLETED"
    assert record["candidates"]["baseline"]["status"] == "COMPLETED"
    assert record["candidates"]["challenger"]["status"] == "NOT_APPLICABLE"
    assert len(calls) == 1
