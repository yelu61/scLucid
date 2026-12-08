"""Freeze actual backend content before any candidate, not only package versions."""

import json
from copy import deepcopy
from dataclasses import replace

import pytest

from scLucid.research import competition, read_research_run
from scLucid.research.adapters import ADAPTERS
from scLucid.research.store import IntegrityError, file_record, write_json
from tests.research.test_method_competition import study as study


@pytest.fixture
def backend(study, monkeypatch):
    identity = {"version": "unchanged", "source_sha256": "a" * 64}
    probes = []

    def probe(parameters):
        probes.append(parameters["offset"])
        return dict(identity)

    monkeypatch.setitem(
        ADAPTERS, "test_competition", replace(ADAPTERS["test_competition"], environment_probe=probe)
    )
    return identity, probes


def test_backend_is_frozen_before_fits_and_history_does_not_probe(study, backend, monkeypatch):
    spec, store, calls, source, reference = study
    identity, probes = backend
    assert competition.plan_method_competition(spec, store)["eligible"]
    assert not probes and not calls
    record = competition.run_method_candidates(spec, store)
    frozen = record["frozen"]["candidate_external_environments"]
    assert frozen == {cid: {"measure": identity} for cid in ("baseline", "challenger")}
    for state in record["candidates"].values():
        run = read_research_run(store, state["run"]["run_id"])
        assert run["external_environments"] == {"measure": identity}
    source.unlink()
    reference.unlink()

    def forbidden(parameters):
        pytest.fail("Historical reading must not probe installed backends")

    monkeypatch.setitem(
        ADAPTERS,
        "test_competition",
        replace(ADAPTERS["test_competition"], environment_probe=forbidden),
    )
    assert competition.read_method_competition(store, record["competition_id"]) == record


def test_same_version_backend_drift_between_candidates_invalidates_comparison(
    study, backend, monkeypatch
):
    spec, store, calls, _, _ = study
    identity, _ = backend
    original = competition.run_research

    def change_after_fit(*args, **kwargs):
        run = original(*args, **kwargs)
        identity["source_sha256"] = "b" * 64
        return run

    monkeypatch.setattr(competition, "run_research", change_after_fit)
    record = competition.run_method_candidates(spec, store)
    assert record["execution_status"] == "INVALIDATED"
    assert record["candidates"]["baseline"]["status"] == "COMPLETED"
    assert record["candidates"]["challenger"]["status"] == "BLOCKED"
    assert len(calls) == 1


def test_backend_drift_restored_after_fit_still_rejects_changed_run(study, backend, monkeypatch):
    spec, store, calls, _, _ = study
    identity, _ = backend
    original = competition.run_research

    def temporarily_changed_fit(*args, **kwargs):
        identity["source_sha256"] = "b" * 64
        run = original(*args, **kwargs)
        identity["source_sha256"] = "a" * 64
        return run

    monkeypatch.setattr(competition, "run_research", temporarily_changed_fit)
    record = competition.run_method_candidates(spec, store)
    assert record["execution_status"] == "INVALIDATED"
    assert record["candidates"]["challenger"]["status"] == "BLOCKED"
    assert len(calls) == 1


def test_unavailable_candidate_backend_is_blocked_without_losing_other_candidate(
    study, monkeypatch
):
    spec, store, calls, _, _ = study

    def probe(parameters):
        if parameters["offset"] == 0:
            raise RuntimeError("Candidate backend unavailable")
        return {"backend": "available"}

    monkeypatch.setitem(
        ADAPTERS, "test_competition", replace(ADAPTERS["test_competition"], environment_probe=probe)
    )
    record = competition.run_method_candidates(spec, store)
    assert record["execution_status"] == "COMPLETED"
    assert record["candidates"]["baseline"]["status"] == "BLOCKED"
    assert record["candidates"]["challenger"]["status"] == "COMPLETED"
    assert calls == [(1.0, False)]


def test_partial_initial_probe_failure_retains_history_and_other_candidate(study, monkeypatch):
    spec, store, calls, source, reference = study
    later = deepcopy(spec["candidates"][0]["workflow"]["tasks"][0])
    later["id"] = "second"
    later["parameters"]["offset"] = 9.0
    spec["candidates"][0]["workflow"]["tasks"].append(later)
    original_spec = deepcopy(spec)
    state = {"running": False, "fail_once": True}
    identity = {"source_sha256": "a" * 64, "nested": {"version": "unchanged"}}
    probes_before_fits = []

    def probe(parameters):
        if not state["running"]:
            probes_before_fits.append(parameters["offset"])
        if state["running"] and state["fail_once"] and parameters["offset"] == 9.0:
            state["fail_once"] = False
            raise RuntimeError("Transient second initial probe failure")
        return identity

    monkeypatch.setitem(
        ADAPTERS, "test_competition", replace(ADAPTERS["test_competition"], environment_probe=probe)
    )
    original = competition.run_research

    def run_with_transient_probe_failure(*args, **kwargs):
        # Every candidate/task backend was frozen before any workflow starts.
        assert {0.0, 9.0, 1.0}.issubset(probes_before_fits)
        state["running"] = True
        try:
            return original(*args, **kwargs)
        finally:
            state["running"] = False

    monkeypatch.setattr(competition, "run_research", run_with_transient_probe_failure)
    record = competition.run_method_candidates(spec, store)
    assert record["execution_status"] == "COMPLETED"
    assert record["candidates"]["baseline"]["status"] == "FAILED"
    assert record["candidates"]["challenger"]["status"] == "COMPLETED"
    assert calls == [(1.0, False)] and spec == original_spec
    assert record["frozen"]["candidate_external_environments"]["baseline"] == {
        "measure": identity,
        "second": identity,
    }
    failed = read_research_run(store, record["candidates"]["baseline"]["run"]["run_id"])
    assert failed["external_environments"] == {"measure": identity}
    assert failed["inputs"] == {} and failed["nodes"] == {}
    assert failed["tasks"]["second"]["environment_error"] == {
        "type": "RuntimeError",
        "message": "Transient second initial probe failure",
    }
    source.unlink()
    reference.unlink()

    def forbidden(parameters):
        pytest.fail("Reading partial failure history must not probe installed backends")

    monkeypatch.setitem(
        ADAPTERS,
        "test_competition",
        replace(ADAPTERS["test_competition"], environment_probe=forbidden),
    )
    assert competition.read_method_competition(store, record["competition_id"]) == record


def test_history_rejects_backend_mismatch_even_with_updated_receipt(study, backend):
    spec, store, _, _, _ = study
    record = competition.run_method_candidates(spec, store)
    directory = store / "competitions" / record["competition_id"]
    record["frozen"]["candidate_external_environments"]["baseline"]["measure"]["source_sha256"] = (
        "b" * 64
    )
    write_json(directory / "competition.json", record)
    # Exercise semantic run binding after the ordinary file-integrity check.
    receipt = json.loads((directory / "receipt.json").read_text())
    receipt["files"]["competition.json"] = file_record(directory / "competition.json")
    write_json(directory / "receipt.json", receipt)
    with pytest.raises(IntegrityError, match="backend identity differs"):
        competition.read_method_competition(store, record["competition_id"])
