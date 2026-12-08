"""Frozen candidate ledgers, independent failures, reuse and complete history."""

from copy import deepcopy

import pandas as pd
import pytest

from scLucid.research import InputRegistry, competition, read_research_run
from scLucid.research.adapters import ADAPTERS, _adapter
from scLucid.research.store import IntegrityError, file_record
from scLucid.utils._table_io import write_table


@pytest.fixture
def study(tmp_path, monkeypatch):
    calls = []
    source = tmp_path / "source.json"
    source_table = pd.DataFrame(
        {
            "observation_id": [f"o{i}" for i in range(6)],
            "sample_id": [f"s{i // 3}" for i in range(6)],
            "unit_id": [f"u{i // 3}" for i in range(6)],
            "signal": [0.0, 1.0, 2.0, 0.0, 1.0, 2.0],
        }
    )
    write_table(source, source_table)
    reference = tmp_path / "reference.json"
    write_table(
        reference,
        source_table.rename(columns={"signal": "reference_value"}).assign(
            reference_status="available"
        ),
    )

    def calculate(data, *, offset, fail):
        calls.append((offset, fail))
        if fail:
            raise ValueError("Deliberate candidate failure")
        return {
            "values": data[["observation_id"]].assign(score=data.signal + offset),
            "identities": data[["observation_id", "sample_id", "unit_id"]].copy(),
            "unselected": pd.DataFrame({"diagnostic": [17]}),
        }

    monkeypatch.setitem(
        ADAPTERS,
        "test_competition",
        _adapter(
            ["Q09"],
            {"data": "table"},
            {"values": "table", "identities": "table", "unselected": "table"},
            calculate,
            ["Synthetic execution test; no biological accuracy"],
        ),
    )
    workflow = {
        "schema_version": "research-v0.2",
        "catalog_version": "rq-v2-draft",
        "research": {
            "entry": "R-custom",
            "question": "Compare fixed numeric summaries",
            "intended_use": "exploratory",
            "alternatives": ["Finite simulation"],
            "unanswered": ["Biological accuracy"],
            "requires_malignancy": False,
        },
        "inputs": {
            "data": {
                "path": str(source),
                "kind": "table",
                "provenance": {"source": "synthetic", "evidence_role": "engineering"},
            }
        },
        "tasks": [
            {
                "id": "measure",
                "adapter": "test_competition",
                "question_ids": ["Q09"],
                "inputs": {"data": {"input": "data"}},
                "parameters": {"offset": 0.0, "fail": False},
                "review": {
                    "status": "accepted_with_limits",
                    "evidence": "Fixture",
                    "limitations": ["No biological accuracy"],
                },
            }
        ],
    }
    method = {
        "method_id": "fixed-offset",
        "implementation_provenance": "fixture function",
        "adoption_evidence": "not evaluated",
        "maintenance_evidence": "fixture only",
        "representation_id": "fixed-score",
        "supervision_id": "none",
        "quantity_id": "score",
        "scale_id": "linear",
        "value_unit": "arbitrary",
        "known_training_unit_ids": [],
    }
    outputs = {
        "task": "measure",
        "values_port": "values",
        "identities_port": "identities",
        "observation_key": "observation_id",
        "sample_key": "sample_id",
        "unit_key": "unit_id",
        "value_key": "score",
        "eligibility": None,
        "components": None,
        "single_component_id": "score",
    }
    baseline = {
        "id": "baseline",
        "role": "baseline",
        "applicability": "eligible",
        "reason": "Prespecified baseline",
        "workflow": workflow,
        "outputs": outputs,
        "method": method,
    }
    challenger = deepcopy(baseline)
    challenger.update(id="challenger", role="challenger", reason="Prespecified alternative")
    challenger["workflow"]["tasks"][0]["parameters"]["offset"] = 1.0
    specification = {
        "schema_version": "method-competition-v0.1",
        "question": {
            "research_entry": "R-custom",
            "question": "Compare fixed numeric summaries",
            "estimand": "Order and offset of fixed observations",
            "population": "Six synthetic observations",
            "data_role": "engineering_simulation",
            "limitations": ["No external accuracy"],
        },
        "reference": {
            "path": str(reference),
            "provenance": "Synthetic held-aside reference",
            "contract": {
                "target_id": "fixture-target",
                "reference_kind": "synthetic_order",
                "quantity_id": "score",
                "scale_id": "linear",
                "value_unit": "arbitrary",
                "provenance": "Known simulated values",
            },
        },
        "candidates": [baseline, challenger],
        "evaluation": {
            "metrics": [{"name": "signed_spearman", "min_pairs": 3}],
            "mode": "within_unit",
            "comparability": "matched",
        },
    }
    return specification, tmp_path / "store", calls, source, reference


def test_plan_is_read_only_and_preserves_declarations(study):
    spec, store, calls, _, _ = study
    original = deepcopy(spec)
    plan = competition.plan_method_competition(spec, store)
    assert plan["eligible"]
    assert set(plan["candidates"]) == {"baseline", "challenger"}
    assert spec == original and not calls and not store.exists()


@pytest.mark.parametrize(
    "fault",
    [
        "extra",
        "baseline",
        "duplicate",
        "unknown_port",
        "wrong_task",
        "null_eligibility",
        "metrics",
        "across_units",
        "nonjson",
    ],
)
def test_invalid_declaration_blocks_before_run(study, fault):
    spec, store, calls, _, _ = study
    if fault == "extra":
        spec["extra"] = "typo"
    elif fault == "baseline":
        spec["candidates"][0]["role"] = "challenger"
    elif fault == "duplicate":
        spec["candidates"][1]["id"] = "baseline"
    elif fault == "unknown_port":
        spec["candidates"][0]["outputs"]["values_port"] = "absent"
    elif fault == "wrong_task":
        spec["candidates"][0]["outputs"]["task"] = "absent"
    elif fault == "null_eligibility":
        spec["candidates"][0]["outputs"]["eligibility"] = {
            "column": "eligible",
            "allowed_values": [None],
        }
    elif fault == "metrics":
        spec["evaluation"]["metrics"] = [{"name": "arbitrary_callback", "min_pairs": 1}]
    elif fault == "across_units":
        spec["evaluation"]["mode"] = "across_units"
    else:
        spec["candidates"][0]["method"]["implementation_provenance"] = {1: "non-string key"}
    plan = competition.plan_method_competition(spec, store)
    assert not plan["eligible"]
    with pytest.raises(ValueError, match="Eligibility|declaration|blocked"):
        competition.run_method_candidates(spec, store)
    assert not calls and not store.exists()


@pytest.mark.parametrize("allowed", [[1, 1.0], [0.0, -0.0]])
def test_equivalent_numeric_eligibility_states_block_before_execution(study, allowed):
    spec, store, calls, _, _ = study
    spec["candidates"][0]["outputs"]["eligibility"] = {
        "column": "status",
        "allowed_values": allowed,
    }
    original = deepcopy(spec)
    plan = competition.plan_method_competition(spec, store)
    assert not plan["eligible"]
    with pytest.raises(ValueError, match="Eligibility|blocked"):
        competition.run_method_candidates(spec, store)
    assert spec == original and not calls and not store.exists()


@pytest.mark.parametrize(
    "allowed,expected",
    [
        ([True, 1], [True, True, True, False, False, False]),
        ([False, 0], [False, False, False, False, True, True]),
        (["1", 1], [False, True, True, True, False, False]),
    ],
)
def test_distinct_eligibility_types_agree_between_plan_and_evaluation(study, allowed, expected):
    from scLucid.research.competition_evaluation import _normalise_outputs
    from scLucid.utils._table_io import read_table

    spec, store, calls, source, reference_path = study
    binding = spec["candidates"][0]["outputs"]
    binding["eligibility"] = {"column": "status", "allowed_values": allowed}
    original = deepcopy(spec)
    assert competition.plan_method_competition(spec, store)["eligible"]
    source_table = read_table(source)
    outputs = {
        "values": source_table[["observation_id"]].assign(
            score=source_table.signal,
            status=pd.Series([True, 1, 1.0, "1", False, 0], dtype=object),
        ),
        "identities": source_table[["observation_id", "sample_id", "unit_id"]],
    }
    predictions, _, _ = _normalise_outputs("baseline", binding, outputs, read_table(reference_path))
    assert predictions.eligible.tolist() == expected
    assert spec == original and not calls and not store.exists()


def test_failed_blocked_and_not_applicable_candidates_all_retained(study):
    spec, store, calls, _, _ = study
    spec["candidates"][0]["workflow"]["tasks"][0]["parameters"]["fail"] = True
    blocked = deepcopy(spec["candidates"][1])
    blocked["id"] = "blocked"
    blocked["workflow"]["tasks"][0]["parameters"]["typo"] = True
    skipped = deepcopy(spec["candidates"][1])
    skipped.update(
        id="unavailable",
        applicability="not_applicable",
        reason="No matching assay",
        workflow=None,
        outputs=None,
    )
    spec["candidates"].extend([blocked, skipped])
    record = competition.run_method_candidates(spec, store)
    assert record["execution_status"] == "COMPLETED"
    assert {key: value["status"] for key, value in record["candidates"].items()} == {
        "baseline": "FAILED",
        "challenger": "COMPLETED",
        "blocked": "BLOCKED",
        "unavailable": "NOT_APPLICABLE",
    }
    assert calls == [(0.0, True), (1.0, False)]
    for cid in ("baseline", "challenger"):
        binding = record["candidates"][cid]["run"]
        original = read_research_run(store, binding["run_id"])
        assert original["specification"] == next(
            c["workflow"] for c in spec["candidates"] if c["id"] == cid
        )
        assert (
            file_record(store / "runs" / binding["run_id"] / "run.json")["sha256"]
            == binding["sha256"]
        )
        assert record["candidates"][cid]["costs"]["elapsed_seconds"] >= 0
    assert record["candidates"]["blocked"]["costs"]["elapsed_seconds"] is None
    assert competition.read_method_competition(store, record["competition_id"]) == record


def test_exact_repeat_reuses_shared_store_and_freezes_reference_bytes(study):
    spec, store, calls, source, reference = study
    original = deepcopy(spec)
    source_before = source.read_bytes()
    reference_before = reference.read_bytes()
    first = competition.run_method_candidates(spec, store)
    historical = {
        path: path.read_bytes()
        for path in (store / "competitions" / first["competition_id"]).rglob("*")
        if path.is_file()
    }
    second = competition.run_method_candidates(spec, store)
    assert first["competition_id"] != second["competition_id"] and len(calls) == 2
    assert all(
        candidate["costs"]["cache_mode"] == "reused" for candidate in second["candidates"].values()
    )
    assert all(
        candidate["costs"]["peak_rss"] is None for candidate in second["candidates"].values()
    )
    assert source.read_bytes() == source_before and reference.read_bytes() == reference_before
    assert (
        store / "competitions" / first["competition_id"] / "reference.json"
    ).read_bytes() == reference_before
    assert spec == original and all(
        path.read_bytes() == value for path, value in historical.items()
    )


def test_identical_candidate_workflows_share_nodes_within_one_competition(study):
    spec, store, calls, _, _ = study
    spec["candidates"][1]["workflow"] = deepcopy(spec["candidates"][0]["workflow"])
    record = competition.run_method_candidates(spec, store)
    assert len(calls) == 1
    assert record["candidates"]["baseline"]["costs"]["cache_mode"] == "cold"
    assert record["candidates"]["challenger"]["costs"]["cache_mode"] == "reused"


def test_standard_sample_summary_adapter_executes_actual_numerical_workflow(study):
    import anndata as ad
    import numpy as np

    from scLucid.research import read_task_output
    from scLucid.utils._table_io import read_table

    spec, store, calls, source, reference = study
    table = read_table(source)
    data = ad.AnnData(
        np.ones((len(table), 1)),
        obs=table.set_index("observation_id").assign(population="all"),
    )
    expression = source.with_suffix(".h5ad")
    data.write_h5ad(expression)
    write_table(
        reference,
        pd.DataFrame(
            {
                "observation_id": ["s0", "s1"],
                "sample_id": ["s0", "s1"],
                "unit_id": ["u0", "u1"],
                "reference_value": [1.0, 1.0],
                "reference_status": ["available", "available"],
            }
        ),
    )
    spec["evaluation"].update(metrics=[{"name": "mae", "min_pairs": 1}], mode="across_units")
    for index, candidate in enumerate(spec["candidates"]):
        candidate["workflow"]["inputs"]["data"].update(path=str(expression), kind="h5ad")
        task = candidate["workflow"]["tasks"][0]
        task.update(
            adapter="sample_summary",
            question_ids=["Q06"],
            parameters={
                "score_keys": ["signal"],
                "sample_col": "sample_id",
                "groupby": "population",
                "metadata_cols": ["unit_id"],
                "min_cells": index + 1,
            },
        )
        task["review"]["measurement"] = {
            "definition": "Synthetic precomputed score v1",
            "origin": "external_fixed",
            "evaluation_role": "development",
        }
        candidate["outputs"].update(
            values_port="table",
            identities_port="table",
            observation_key="sample_id",
            value_key="signal",
            eligibility={"column": "eligible", "allowed_values": [True]},
        )
    before = expression.read_bytes()
    record = competition.run_method_candidates(spec, store)
    assert record["execution_status"] == "COMPLETED" and not calls
    for candidate in record["candidates"].values():
        assert candidate["status"] == "COMPLETED"
        values = read_task_output(store, candidate["run"]["run_id"], "measure", "table")
        assert values.signal.tolist() == [1.0, 1.0]
        assert values.n_cells.tolist() == [3, 3]
    assert expression.read_bytes() == before
    assert not list(store.rglob("*.h5ad"))


def test_all_failed_candidates_still_have_readable_complete_driver_history(study):
    spec, store, calls, _, _ = study
    for candidate in spec["candidates"]:
        candidate["workflow"]["tasks"][0]["parameters"]["fail"] = True
    record = competition.run_method_candidates(spec, store)
    assert record["execution_status"] == "COMPLETED"
    assert all(state["status"] == "FAILED" for state in record["candidates"].values())
    assert len(calls) == 2
    assert competition.read_method_competition(store, record["competition_id"]) == record


@pytest.mark.parametrize("target", ["reference", "input", "source"])
def test_drift_invalidates_and_blocks_remaining_candidates(study, monkeypatch, target):
    spec, store, calls, source, reference = study
    real_run = competition.run_research

    def run_then_mutate(*args, **kwargs):
        record = real_run(*args, **kwargs)
        if target == "reference":
            reference.write_bytes(reference.read_bytes() + b" ")
        elif target == "input":
            source.write_bytes(source.read_bytes() + b" ")
        else:
            original = competition._implementation
            monkeypatch.setattr(
                competition,
                "_implementation",
                lambda *args, **kwargs: {**original(*args, **kwargs), "source_digest": "changed"},
            )
        return record

    monkeypatch.setattr(competition, "run_research", run_then_mutate)
    record = competition.run_method_candidates(spec, store)
    assert record["execution_status"] == "INVALIDATED"
    assert record["candidates"]["challenger"]["status"] == "BLOCKED"
    assert len(calls) == 1
    assert record["error"]
    assert (
        competition.read_method_competition(store, record["competition_id"])["execution_status"]
        == "INVALIDATED"
    )


def test_history_needs_no_original_inputs_or_backend(study, monkeypatch):
    spec, store, _, source, reference = study
    record = competition.run_method_candidates(spec, store)
    source.unlink()
    reference.unlink()
    monkeypatch.setattr(
        competition, "run_research", lambda *a, **kw: pytest.fail("History refitted")
    )
    monkeypatch.setattr(
        competition,
        "_implementation",
        lambda *a, **kw: pytest.fail("History probed current software"),
    )
    assert competition.read_method_competition(store, record["competition_id"]) == record


@pytest.mark.parametrize("target", ["direct", "parent", "grandparent"])
@pytest.mark.parametrize("artifact", ["reference.json", "manifest.json"])
def test_history_verifies_local_input_reference_parent_closure(study, target, artifact):
    spec, store, _, source, reference = study
    registry = InputRegistry(store)
    grandparent_source = source.with_name("grandparent.txt")
    grandparent_source.write_text("Frozen upstream evidence")
    grandparent = registry.register_file(
        grandparent_source,
        kind="text",
        provenance={"source": "upstream", "evidence_role": "engineering"},
    )
    parent_source = source.with_name("parent.txt")
    parent_source.write_text("Frozen derived evidence")
    parent = registry.register_file(
        parent_source,
        kind="text",
        provenance={"source": "derived", "evidence_role": "engineering"},
        parents={"upstream": grandparent["key"]},
    )
    bound = registry.register_file(
        source,
        kind="table",
        provenance={"source": "candidate data", "evidence_role": "engineering"},
        parents={"derived": parent["key"]},
    )
    for candidate in spec["candidates"]:
        candidate["workflow"]["inputs"]["data"] = {"reference": bound["key"]}
    record = competition.run_method_candidates(spec, store)
    for original in [source, reference, parent_source, grandparent_source]:
        original.unlink()
    relocated = store.with_name("relocated-store")
    store.rename(relocated)
    assert competition.read_method_competition(relocated, record["competition_id"]) == record
    key = {"direct": bound["key"], "parent": parent["key"], "grandparent": grandparent["key"]}[
        target
    ]
    (relocated / "objects" / key / artifact).write_text('{"corrupt": true}')
    with pytest.raises(IntegrityError):
        competition.read_method_competition(relocated, record["competition_id"])


@pytest.mark.parametrize("artifact", ["reference.json", "manifest.json"])
def test_history_verifies_newly_registered_direct_input_reference(study, artifact):
    spec, store, _, source, reference = study
    record = competition.run_method_candidates(spec, store)
    assert not record["frozen"]["ancestors"]["baseline"]
    run = read_research_run(store, record["candidates"]["baseline"]["run"]["run_id"])
    key = run["inputs"]["data"]["key"]
    source.unlink()
    reference.unlink()
    assert competition.read_method_competition(store, record["competition_id"]) == record
    (store / "objects" / key / artifact).write_text('{"corrupt": true}')
    with pytest.raises(IntegrityError):
        competition.read_method_competition(store, record["competition_id"])


@pytest.mark.parametrize(
    "target", ["reference", "report", "extra", "empty_directory", "run", "selected", "unselected"]
)
def test_reader_verifies_all_files_and_all_outputs(study, target):
    spec, store, _, _, _ = study
    record = competition.run_method_candidates(spec, store)
    directory = store / "competitions" / record["competition_id"]
    if target == "empty_directory":
        (directory / "unexpected").mkdir()
        with pytest.raises(IntegrityError):
            competition.read_method_competition(store, record["competition_id"])
        return
    if target in {"reference", "report", "extra"}:
        path = (
            directory
            / {"reference": "reference.json", "report": "report.md", "extra": "extra.txt"}[target]
        )
    else:
        run_id = record["candidates"]["baseline"]["run"]["run_id"]
        run = read_research_run(store, run_id)
        path = (
            store / "runs" / run_id / "run.json"
            if target == "run"
            else store
            / run["tasks"]["measure"]["outputs"][
                "unselected" if target == "unselected" else "values"
            ]["path"]
        )
    path.write_text("tampered")
    with pytest.raises(IntegrityError):
        competition.read_method_competition(store, record["competition_id"])


def test_run_must_bind_actual_inputs_even_if_the_external_bytes_are_restored(study, monkeypatch):
    spec, store, calls, source, _ = study
    real_run = competition.run_research
    original = source.read_bytes()

    def replace_only_during_run(*args, **kwargs):
        source.write_bytes(original + b" ")
        try:
            return real_run(*args, **kwargs)
        finally:
            source.write_bytes(original)

    monkeypatch.setattr(competition, "run_research", replace_only_during_run)
    record = competition.run_method_candidates(spec, store)
    assert record["execution_status"] == "INVALIDATED"
    assert record["candidates"]["challenger"]["status"] == "BLOCKED"
    assert len(calls) == 1


def test_drift_during_initial_snapshot_never_creates_unreadable_history(study, monkeypatch):
    spec, store, calls, _, reference = study
    original = competition.plan_method_competition

    def plan_then_change(*args, **kwargs):
        result = original(*args, **kwargs)
        reference.write_bytes(reference.read_bytes() + b" ")
        return result

    monkeypatch.setattr(competition, "plan_method_competition", plan_then_change)
    with pytest.raises(IntegrityError, match="Reference|reference"):
        competition.run_method_candidates(spec, store)
    assert not calls and not (store / "competitions").exists()


def test_independent_evaluation_blocks_known_training_overlap_including_unavailable(study):
    spec, store, _, _, reference = study
    from scLucid.utils._table_io import read_table

    table = read_table(reference)
    table.loc[table.unit_id == "u0", "reference_value"] = float("nan")
    table.loc[table.unit_id == "u0", "reference_status"] = "unavailable"
    write_table(reference, table)
    spec["question"]["data_role"] = "declared_independent_evaluation"
    spec["candidates"][0]["method"]["known_training_unit_ids"] = ["u0"]
    assert not competition.plan_method_competition(spec, store)["eligible"]


@pytest.mark.parametrize("ancestor_kind", ["file", "directory"])
def test_independent_reference_leakage_checked_through_registered_ancestry(study, ancestor_kind):
    spec, store, _, source, reference = study
    registry = InputRegistry(store)
    if ancestor_kind == "file":
        leaked = registry.register_file(
            reference,
            kind="table",
            provenance={"source": "copied truth", "evidence_role": "training"},
        )
    else:
        directory = reference.parent / "weights"
        directory.mkdir()
        (directory / "truth-copy.json").write_bytes(reference.read_bytes())
        leaked = registry.register_directory(
            directory,
            kind="program_reference",
            provenance={"source": "training", "evidence_role": "reference"},
        )
    bound = registry.register_file(
        source,
        kind="table",
        provenance={"source": "derived", "evidence_role": "analysis"},
        parents={"training": leaked["key"]},
    )
    spec["candidates"][0]["workflow"]["inputs"]["data"] = {"reference": bound["key"]}
    spec["question"]["data_role"] = "declared_independent_evaluation"
    plan = competition.plan_method_competition(spec, store)
    assert not plan["eligible"]
    assert any(
        "reference" in str(check).lower()
        for check in plan["checks"]
        if check["status"] == "BLOCKED"
    )


def test_reader_rejects_invalid_ids_and_competition_symlinks(study):
    spec, store, _, _, _ = study
    record = competition.run_method_candidates(spec, store)
    with pytest.raises((ValueError, IntegrityError)):
        competition.read_method_competition(store, "../escape")
    original = store / "competitions" / record["competition_id"]
    link = store / "competitions" / "linked"
    link.symlink_to(original, target_is_directory=True)
    with pytest.raises(IntegrityError):
        competition.read_method_competition(store, "linked")
