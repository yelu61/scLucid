"""Real regulator methods preserve the fixed profile estimand and unavailable truth."""

import hashlib
import importlib.util
import json
import runpy
import sys
from copy import deepcopy
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from scLucid.research import (
    plan_method_competition,
    read_method_competition,
    read_method_evaluation,
    read_research_run,
    read_task_output,
)

EXAMPLE = Path(__file__).resolve().parents[2] / "examples/02_key_api/research_regulators.py"


@pytest.fixture(scope="module")
def example():
    return runpy.run_path(str(EXAMPLE))


def test_fixture_freezes_full_roster_signed_resources_and_unavailable_truth(example):
    data, resource, samples, reference = example["synthetic_inputs"]()
    assert data.n_obs == 34 and data.n_vars == 14
    assert len(samples) == samples.unit_id.nunique() == 6
    assert len(reference) == 12 and reference.observation_id.is_unique
    assert reference.reference_status.eq("unavailable").all()
    assert reference.reference_value.isna().all()
    assert set(reference.sample_id) == set(samples.sample_id)
    assert set(resource.source) == {"TF_A", "TF_B", "TF_border", "unit_id"}
    assert resource.weight.gt(0).any() and resource.weight.lt(0).any()
    assert not data.obs.sample_id.isin(["s_missing", "s_empty"]).any()
    assert data.obs.population.eq("Uncertain").sum() == 2
    assert "MISSING" not in data.var_names and "sample_id" in data.var_names
    assert data[:, "G_ZERO"].layers["log1p"].nnz == 0
    assert not np.array_equal(data.X.toarray(), data.layers["log1p"].toarray())
    for row in reference.itertuples(index=False):
        assert row.observation_id in {
            example["observation_id"](row.sample_id, population) for population in ["A", "B"]
        }
    assert example["score_column"]("unit_id") != "unit_id"
    again = example["synthetic_inputs"]()
    pd.testing.assert_frame_equal(samples, again[2])
    np.testing.assert_array_equal(
        data.layers["log1p"].toarray(), again[0].layers["log1p"].toarray()
    )


def test_prespecified_revision_changes_only_method_target_coverage(example, tmp_path):
    output = tmp_path / "demo"
    designs = example["prepare_inputs"](output)
    assert designs["initial"] == designs["repeat"]
    changed = deepcopy(designs["coverage_revision"])
    for candidate in changed["candidates"]:
        task = candidate["workflow"]["tasks"][1]
        assert task["parameters"]["min_targets"] == 4
        task["parameters"]["min_targets"] = 3
    assert changed == designs["initial"]
    assert designs["initial"]["evaluation"]["comparability"] == "mixed_descriptive"
    for candidate in designs["initial"]["candidates"]:
        tasks = candidate["workflow"]["tasks"]
        assert [task["adapter"] for task in tasks] == [
            "regulator_profiles",
            "regulator_activity",
            "score_comparison",
        ]
        assert all(
            tasks[1]["inputs"][port] == {"task": "profiles", "output": port}
            for port in ["profiles", "observations", "genes", "audit"]
        )
        assert tasks[2]["parameters"]["experimental_unit_col"] == "unit_id"
        assert tasks[2]["parameters"]["pairing_col"] == "unit_id"
        assert tasks[2]["parameters"]["sample_col"] == "observation_id"
        assert "reference.json" not in str(candidate["workflow"])
    for label, spec in designs.items():
        assert json.loads((output / f"{label}_spec.json").read_text()) == spec
        assert plan_method_competition(spec, output / "store")["eligible"]
    assert not (output / "store").exists()


@pytest.mark.skipif(
    importlib.util.find_spec("decoupler") is None, reason="Optional decoupler unavailable"
)
def test_real_regulator_competition_and_patient_comparison(example, tmp_path, monkeypatch):
    output = tmp_path / "demo"
    monkeypatch.setattr(sys, "argv", [str(EXAMPLE), "--output-dir", str(output)])
    example["main"]()
    summary = json.loads((output / "demo_summary.json").read_text())
    assert summary["scientific_validation"] == "NOT_EVALUATED"
    assert summary["sources_unchanged"] and summary["history_unchanged"]
    assert not summary["reference_truth_available"] and summary["no_winner"]
    assert summary["script_source"]["sha256"] == hashlib.sha256(EXAMPLE.read_bytes()).hexdigest()
    assert summary["fixture"] == {
        "cells": 34,
        "samples": 6,
        "units": 6,
        "effective_paired_units": 4,
        "populations": 2,
        "genes": 14,
        "regulators": 4,
        "reference_rows": 12,
    }
    store = output / "store"
    activities = {}
    for label, info in summary["competitions"].items():
        record = read_method_competition(store, info["competition_id"])
        evaluation = read_method_evaluation(store, info["competition_id"], info["evaluation_id"])
        assert info["evaluation_repeat_reused"]
        assert info["task_ports_read"] == 22 and info["evaluation_ports_read"] == 7
        assert len(evaluation["metrics"]) == 48
        assert evaluation["metrics"].value.isna().all()
        assert evaluation["metrics"].status.eq("reference_unavailable").all()
        assert evaluation["metrics"].n_expected.eq(2).all()
        assert len(evaluation["observations"]) == 96
        assert evaluation["record"]["selection_status"] == "not_performed"
        activities[label] = {}
        for method, state in record["candidates"].items():
            run = read_research_run(store, state["run"]["run_id"])
            assert run["execution_status"] == "COMPLETED"
            outputs = {
                task: {
                    port: read_task_output(store, run["run_id"], task, port)
                    for port in entry["outputs"]
                }
                for task, entry in run["tasks"].items()
            }
            assert sum(map(len, outputs.values())) == 11
            assert len(outputs["activity"]["table"]) == 48
            assert len(outputs["profiles"]["observations"]) == 12
            assert len(outputs["profiles"]["genes"]) == 14
            activities[label][method] = outputs["activity"]["table"]
            assert outputs["comparison"]["table"].shape[0] == 4
            assert set(outputs["comparison"]["table"].n_pairs).issubset({0, 4})
            assert info["nodes_reused"][method] == {
                task: node["reused"] for task, node in run["nodes"].items()
            }
    for method in ["ulm", "mlm"]:
        pd.testing.assert_frame_equal(activities["initial"][method], activities["repeat"][method])
        initial = activities["initial"][method]
        revised = activities["coverage_revision"][method]
        assert initial.loc[initial.regulator_id.eq("TF_border"), "eligible"].sum() == 8
        assert not revised.loc[revised.regulator_id.eq("TF_border"), "eligible"].any()
        assert summary["competitions"]["repeat"]["nodes_reused"][method] == {
            "profiles": True,
            "activity": True,
            "comparison": True,
        }
        assert summary["competitions"]["coverage_revision"]["nodes_reused"][method] == {
            "profiles": True,
            "activity": False,
            "comparison": False,
        }
    assert summary["competitions"]["initial"]["nodes_reused"]["ulm"] == {
        "profiles": False,
        "activity": False,
        "comparison": False,
    }
    assert summary["competitions"]["initial"]["nodes_reused"]["mlm"] == {
        "profiles": True,
        "activity": False,
        "comparison": False,
    }
    for filename in ["sources", "historical_hashes"]:
        identities = (
            summary["sources"]
            if filename == "sources"
            else json.loads((output / "historical_hashes.json").read_text())
        )
        for name, identity in identities.items():
            raw = (output / name).read_bytes()
            assert identity == {"sha256": hashlib.sha256(raw).hexdigest(), "bytes": len(raw)}
    assert not list(store.rglob("*.h5ad"))


def test_existing_directory_is_rejected_unchanged(example, tmp_path, monkeypatch):
    sentinel = tmp_path / "keep.txt"
    sentinel.write_text("retain")
    monkeypatch.setattr(sys, "argv", [str(EXAMPLE), "--output-dir", str(tmp_path)])
    with pytest.raises(SystemExit) as error:
        example["main"]()
    assert error.value.code == 2
    assert list(tmp_path.iterdir()) == [sentinel] and sentinel.read_text() == "retain"
