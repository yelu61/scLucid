"""Frozen Q18 example separates prediction inputs from evaluation outcomes."""

import json
import runpy
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

EXAMPLE = Path(__file__).resolve().parents[2] / "examples/02_key_api/research_prediction.py"


@pytest.fixture(scope="module")
def example():
    return runpy.run_path(str(EXAMPLE))


def test_fixture_separates_truth_and_preserves_all_units(example):
    table, roster, outcomes, development = example["synthetic_inputs"]()
    assert len(roster) == len(outcomes) == 16
    assert len(development) == 8 and development.outcome.sum() == 3
    assert not set(roster.unit_id) & set(development.unit_id)
    assert "outcome" not in table and set(roster) == {"unit_id", "index_sample_id"}
    assert len(table) == 15 and table.eligible.sum() == 14
    assert outcomes.outcome.isna().sum() == 1
    pd.testing.assert_frame_equal(table, example["synthetic_inputs"]()[0])


def test_independent_binary_oracle_handles_ties_and_proper_error(example):
    metrics = example["binary_oracle"](np.array([0, 1, 0, 1]), np.array([0.1, 0.8, 0.4, 0.6]))
    assert metrics["auroc"] == 1 and metrics["average_precision"] == 1
    assert metrics["brier"] == pytest.approx(0.0925)
    assert metrics["log_loss"] == pytest.approx(-np.mean(np.log([0.9, 0.8, 0.6, 0.6])))
    tied = example["binary_oracle"](np.array([0, 0, 1]), np.full(3, 0.375))
    assert tied["auroc"] == 0.5 and tied["average_precision"] == pytest.approx(1 / 3)


def test_models_plans_and_truth_isolation_are_frozen_before_execution(example, tmp_path):
    output = tmp_path / "demo"
    designs = example["prepare_inputs"](output)
    assert not (output / "store").exists()
    assert not list(output.glob("*.h5ad"))
    for candidate in designs["competition"]["candidates"]:
        assert set(candidate["workflow"]["inputs"]) == {"measurements", "roster", "model"}
        assert "outcomes.json" not in str(candidate["workflow"])
        assert "reference.json" not in str(candidate["workflow"])
        label = candidate["id"]
        model = json.loads((output / f"{label}_model.json").read_text())
        assert model["baseline_probability"] == 0.375
        assert model["development_roles"]["model_fitting"]["unit_ids"] == [
            f"dev{i:02d}" for i in range(8)
        ]
        assert designs["evaluation"][label]["tasks"][-1]["parameters"]["evaluation_plan"][
            "thresholds"
        ] == [0.0, 0.5, 1.0]
        assert designs["threshold_revision"][label]["tasks"][-1]["parameters"]["evaluation_plan"][
            "thresholds"
        ] == [0.25, 0.5, 0.75]
    assert json.loads((output / "NOFIT.json").read_text())["estimator_training_executed"] is False


def test_public_example_executes_freeze_repeat_revision_and_oracles(example, tmp_path):
    output = tmp_path / "demo"
    summary = example["run_demo"](output)
    assert summary["n_expected_units"] == 16 and summary["n_matched_units"] == 13
    assert summary["sources_unchanged"] and summary["history_unchanged"]
    assert summary["no_winner"] and summary["scientific_validation"] == "NOT_EVALUATED"
    assert summary["no_h5ad"] and summary["estimator_training_executed"] is False
    for info in summary["candidates"].values():
        assert info["repeat_all_reused"]
        assert info["threshold_revision_reused"] == {
            "features": True,
            "prediction": True,
            "evaluation": False,
        }
        assert info["prediction_reused_when_adding_evaluation"]
        assert info["n_prediction_available"] == 14
        assert info["n_evaluation_included"] == 13
        assert info["oracle_pass"] and info["ports_read"] == 39
    assert all(all(nodes.values()) for nodes in summary["competition_repeat_reuse"].values())


def test_existing_directory_is_rejected_without_writes(example, tmp_path):
    sentinel = tmp_path / "keep.txt"
    sentinel.write_text("retain")
    with pytest.raises(FileExistsError):
        example["run_demo"](tmp_path)
    assert list(tmp_path.iterdir()) == [sentinel]
