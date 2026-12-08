"""Frozen source bindings, eligibility and complete native components in evaluation."""

from copy import deepcopy

import pandas as pd
import pytest

from scLucid.research.competition_evaluation import _normalise_outputs
from tests.research.test_method_competition import study as _study

study = _study


@pytest.fixture
def binding():
    return {
        "task": "fit",
        "values_port": "values",
        "identities_port": "cells",
        "observation_key": "cell",
        "sample_key": "sample",
        "unit_key": "patient",
        "value_key": "time",
        "eligibility": {"column": "status", "allowed_values": [True]},
        "components": {
            "column": "lineage",
            "inventory_port": "paths",
            "inventory_column": "lineage",
        },
        "single_component_id": None,
    }


@pytest.fixture
def tables():
    reference = pd.DataFrame(
        {
            "observation_id": list("abc"),
            "sample_id": ["s"] * 3,
            "unit_id": ["u"] * 3,
            "reference_value": [0.0, 1.0, 2.0],
            "reference_status": ["available"] * 3,
        }
    )
    outputs = {
        "values": pd.DataFrame(
            {
                "cell": list("abc"),
                "time": [0.0, 1.0, 2.0],
                "status": pd.Series([True, 1, None], dtype=object),
                "lineage": ["L1"] * 3,
            }
        ),
        "cells": pd.DataFrame({"cell": list("cba"), "sample": ["s"] * 3, "patient": ["u"] * 3}),
        "paths": pd.DataFrame({"lineage": ["L1", "L1", "L2"]}),
    }
    return reference, outputs


def test_inventory_keeps_absent_lineage_and_eligibility_is_type_strict(binding, tables):
    reference, outputs = tables
    before = deepcopy(outputs)
    predictions, components, audit = _normalise_outputs("candidate", binding, outputs, reference)
    assert components.component_id.tolist() == ["L1", "L2"]
    assert predictions.eligible.tolist() == [True, False, False]
    assert predictions.prediction_value.tolist() == [0.0, 1.0, 2.0]
    assert predictions.observation_id.tolist() == list("abc")
    for name in outputs:
        pd.testing.assert_frame_equal(outputs[name], before[name])
    assert audit["component_inventory_source"] == "paths"


@pytest.mark.parametrize(
    "fault",
    [
        "patient",
        "sample",
        "unknown",
        "duplicate_identity",
        "missing_identity",
        "unknown_lineage",
        "duplicate_value",
    ],
)
def test_ambiguous_or_conflicting_output_binding_fails(binding, tables, fault):
    reference, outputs = tables
    if fault in {"patient", "sample"}:
        outputs["cells"].loc[0, fault] = "other"
    elif fault == "unknown":
        outputs["values"].loc[0, "cell"] = "outside"
    elif fault == "duplicate_identity":
        outputs["cells"] = pd.concat([outputs["cells"], outputs["cells"].iloc[:1]])
    elif fault == "missing_identity":
        outputs["cells"] = outputs["cells"].iloc[:2]
    elif fault == "unknown_lineage":
        outputs["values"].loc[0, "lineage"] = "not-declared"
    else:
        outputs["values"] = pd.concat([outputs["values"], outputs["values"].iloc[:1]])
    with pytest.raises(ValueError):
        _normalise_outputs("candidate", binding, outputs, reference)


def test_missing_value_rows_keep_inventory_and_do_not_invent_zero(binding, tables):
    reference, outputs = tables
    outputs["values"] = outputs["values"].iloc[:0]
    predictions, components, _ = _normalise_outputs("candidate", binding, outputs, reference)
    assert predictions.empty and components.component_id.tolist() == ["L1", "L2"]


@pytest.mark.parametrize("allowed", [[None], [float("nan")], [[1]], [True, True]])
def test_missing_or_malformed_eligibility_cannot_be_accepted(binding, tables, allowed):
    binding["eligibility"]["allowed_values"] = allowed
    with pytest.raises(ValueError):
        _normalise_outputs("candidate", binding, tables[1], tables[0])


def test_scalar_output_retains_float_values_and_source_attrs(binding, tables):
    reference, outputs = tables
    binding.update(components=None, single_component_id="native", eligibility=None)
    outputs["values"] = outputs["values"].drop(columns="lineage")
    outputs["values"].attrs = {"measurement": {"definition": "frozen_v1"}}
    predictions, components, audit = _normalise_outputs("candidate", binding, outputs, reference)
    assert components.component_id.tolist() == ["native"]
    assert predictions.eligible.all()
    assert audit["values_attributes"] == outputs["values"].attrs
    audit["values_attributes"]["measurement"]["definition"] = "changed"
    assert outputs["values"].attrs["measurement"]["definition"] == "frozen_v1"


@pytest.mark.parametrize("dtype", ["Int64", "UInt64", "Float64"])
def test_normalization_preserves_nullable_numeric_dtype_and_exact_integers(binding, tables, dtype):
    reference, outputs = tables
    values = [2**60, pd.NA, 2**60 + 2] if dtype != "Float64" else [0.0, pd.NA, 2.0]
    outputs["values"]["time"] = pd.Series(values, dtype=dtype)
    predictions, _, _ = _normalise_outputs("candidate", binding, outputs, reference)
    pd.testing.assert_series_equal(
        predictions.prediction_value, outputs["values"].time, check_names=False
    )


def test_frozen_evaluation_uses_snapshot_without_refit_and_reuses_verified_files(
    study, monkeypatch
):
    from scLucid.research import competition
    from scLucid.research.competition_evaluation import (
        evaluate_method_candidates,
        read_method_evaluation,
    )

    spec, store, calls, source, reference = study
    spec["evaluation"]["metrics"].append({"name": "mae", "min_pairs": 1})
    record = competition.run_method_candidates(spec, store)
    source.unlink()
    reference.unlink()
    monkeypatch.setattr(
        competition, "run_research", lambda *a, **kw: pytest.fail("Evaluation must not refit")
    )
    result = evaluate_method_candidates(store, record["competition_id"])
    assert not result["reused"] and len(calls) == 2
    metrics = result["metrics"]
    assert len(metrics) == 8 and metrics.n_expected.eq(3).all()
    assert metrics.query("candidate_id == 'baseline' and metric == 'mae'").value.eq(0).all()
    assert metrics.query("candidate_id == 'challenger' and metric == 'mae'").value.eq(1).all()
    assert result["costs"].elapsed_seconds.notna().all()
    assert result["feedback"]["selection_status"] == "not_performed"
    eid = result["record"]["evaluation_id"]
    history = {p: p.read_bytes() for p in store.rglob("*") if p.is_file()}
    repeated = evaluate_method_candidates(store, record["competition_id"])
    assert repeated["reused"] and repeated["record"]["evaluation_id"] == eid
    assert all(p.read_bytes() == content for p, content in history.items())
    moved = store.with_name("moved")
    store.rename(moved)
    loaded = read_method_evaluation(moved, record["competition_id"], eid)
    for name in ("metrics", "coverage", "observations", "candidate_status", "costs"):
        pd.testing.assert_frame_equal(loaded[name], result[name])


def test_failed_and_not_applicable_candidates_keep_unknown_coverage(study):
    from scLucid.research import competition
    from scLucid.research.competition_evaluation import evaluate_method_candidates

    spec, store, _, _, _ = study
    spec["candidates"][0]["workflow"]["tasks"][0]["parameters"]["fail"] = True
    skipped = deepcopy(spec["candidates"][1])
    skipped.update(
        id="not_applicable",
        applicability="not_applicable",
        reason="No applicable assay",
        workflow=None,
        outputs=None,
    )
    spec["candidates"].append(skipped)
    record = competition.run_method_candidates(spec, store)
    result = evaluate_method_candidates(store, record["competition_id"])
    assert len(result["metrics"]) == 6
    unavailable = result["metrics"].query("candidate_id != 'challenger'")
    assert unavailable.n_expected.eq(3).all()
    assert unavailable.n_prediction_defined.isna().all() and unavailable.value.isna().all()
    assert len(result["feedback"]["actions"]) == 2


@pytest.mark.parametrize("target", ["metrics", "extra_directory", "unselected_candidate_output"])
def test_evaluation_reader_rejects_changed_results_or_source_artifacts(study, target):
    from scLucid.research import competition, read_research_run
    from scLucid.research.competition_evaluation import (
        evaluate_method_candidates,
        read_method_evaluation,
    )
    from scLucid.research.store import IntegrityError

    spec, store, _, _, _ = study
    record = competition.run_method_candidates(spec, store)
    result = evaluate_method_candidates(store, record["competition_id"])
    directory = store / "method_evaluations" / result["record"]["evaluation_id"]
    if target == "metrics":
        (directory / "metrics.json").write_text("{}")
    elif target == "extra_directory":
        (directory / "unregistered").mkdir()
    else:
        run = read_research_run(store, record["candidates"]["baseline"]["run"]["run_id"])
        (store / run["tasks"]["measure"]["outputs"]["unselected"]["path"]).write_text("{}")
    with pytest.raises(IntegrityError):
        read_method_evaluation(store, record["competition_id"], result["record"]["evaluation_id"])


def test_new_metric_declaration_reuses_computations_without_redefining_history(study):
    from scLucid.research import competition
    from scLucid.research.competition_evaluation import evaluate_method_candidates

    spec, store, calls, _, _ = study
    first = competition.run_method_candidates(spec, store)
    baseline = evaluate_method_candidates(store, first["competition_id"])
    revised = deepcopy(spec)
    revised["evaluation"]["metrics"] = [{"name": "rmse", "min_pairs": 1}]
    second = competition.run_method_candidates(revised, store)
    result = evaluate_method_candidates(store, second["competition_id"])
    assert len(calls) == 2 and result["metrics"].metric.eq("rmse").all()
    assert baseline["metrics"].metric.eq("signed_spearman").all()
    assert all(state["costs"]["cache_mode"] == "reused" for state in second["candidates"].values())


def test_evaluator_drift_during_serialization_does_not_seal_success(study, monkeypatch):
    from scLucid.research import competition
    from scLucid.research import competition_evaluation as evaluation
    from scLucid.research.store import IntegrityError

    spec, store, _, _, _ = study
    record = competition.run_method_candidates(spec, store)
    original_write = evaluation.write_table
    original_implementation = evaluation._implementation

    def change_after_write(*args, **kwargs):
        original_write(*args, **kwargs)
        monkeypatch.setattr(
            evaluation,
            "_implementation",
            lambda: {**original_implementation(), "source_digest": "changed-during-serialization"},
        )

    monkeypatch.setattr(evaluation, "write_table", change_after_write)
    with pytest.raises(IntegrityError, match="changed"):
        evaluation.evaluate_method_candidates(store, record["competition_id"])
    assert not list((store / "method_evaluations").glob("*/receipt.json"))


def test_interrupted_evaluation_can_retry_without_a_partial_final_directory(study, monkeypatch):
    from scLucid.research import competition
    from scLucid.research import competition_evaluation as evaluation

    spec, store, _, _, _ = study
    record = competition.run_method_candidates(spec, store)
    original_write = evaluation.write_table
    written = []

    def interrupted_write(*args, **kwargs):
        written.append(args[0])
        if len(written) == 2:
            raise OSError("Transient storage interruption")
        return original_write(*args, **kwargs)

    monkeypatch.setattr(evaluation, "write_table", interrupted_write)
    with pytest.raises(OSError, match="Transient"):
        evaluation.evaluate_method_candidates(store, record["competition_id"])
    assert not list((store / "method_evaluations").glob("eval-*"))
    monkeypatch.setattr(evaluation, "write_table", original_write)
    result = evaluation.evaluate_method_candidates(store, record["competition_id"])
    assert result["record"]["execution_status"] == "COMPLETED"
    assert not result["reused"]
    assert evaluation.evaluate_method_candidates(store, record["competition_id"])["reused"]


def test_float_challenger_does_not_change_exact_integer_baseline(study, monkeypatch):
    from scLucid.research import competition
    from scLucid.research.adapters import ADAPTERS, _adapter
    from scLucid.research.competition_evaluation import evaluate_method_candidates
    from scLucid.utils._table_io import read_table, write_table

    spec, store, _, source, reference = study
    frame = read_table(source)
    exact = [2**53, 2**53 + 1, 2**53 + 2] * 2
    frame["signal"] = pd.Series(exact, dtype="int64")
    write_table(source, frame)
    write_table(
        reference,
        frame.rename(columns={"signal": "reference_value"}).assign(reference_status="available"),
    )

    def native_values(data, *, offset, fail):
        return {
            "values": data[["observation_id"]].assign(
                score=data.signal.copy() if offset == 0 else [0.0, 1.0, 2.0] * 2
            ),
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
            native_values,
            ["Synthetic exact-value regression"],
        ),
    )
    record = competition.run_method_candidates(spec, store)
    result = evaluate_method_candidates(store, record["competition_id"])
    baseline = result["metrics"].query("candidate_id == 'baseline'")
    assert baseline.value.tolist() == pytest.approx([1.0, 1.0])
    observations = result["observations"].query("candidate_id == 'baseline'")
    assert observations.prediction_value.tolist() == exact
    assert observations.reference_value.tolist() == exact


def test_all_failed_candidates_roundtrip_full_unknown_denominators(study):
    from scLucid.research import competition
    from scLucid.research.competition_evaluation import evaluate_method_candidates

    spec, store, _, _, _ = study
    for candidate in spec["candidates"]:
        candidate["workflow"]["tasks"][0]["parameters"]["fail"] = True
    record = competition.run_method_candidates(spec, store)
    result = evaluate_method_candidates(store, record["competition_id"])
    assert set(result["candidate_status"].status) == {"FAILED"}
    assert len(result["observations"]) == 12
    assert result["coverage"].n_expected.tolist() == [3] * 4
    assert result["coverage"].n_prediction_defined.isna().all()
    assert result["metrics"].value.isna().all()


def test_invalidated_competition_keeps_history_but_cannot_be_evaluated(study, monkeypatch):
    from scLucid.research import competition
    from scLucid.research.competition_evaluation import evaluate_method_candidates

    spec, store, _, source, _ = study
    original_run = competition.run_research

    def mutate_after_candidate(*args, **kwargs):
        record = original_run(*args, **kwargs)
        source.write_text(source.read_text() + "\n")
        return record

    monkeypatch.setattr(competition, "run_research", mutate_after_candidate)
    record = competition.run_method_candidates(spec, store)
    assert record["execution_status"] == "INVALIDATED"
    assert competition.read_method_competition(store, record["competition_id"]) == record
    with pytest.raises(ValueError, match="invalidated"):
        evaluate_method_candidates(store, record["competition_id"])
    assert not (store / "method_evaluations").exists()
