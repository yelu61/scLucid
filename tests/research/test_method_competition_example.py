"""The fixed-score policy demo keeps reference truth and failure declarations explicit."""

import runpy
from copy import deepcopy
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from scLucid.research import plan_method_competition
from scLucid.research.adapters import ADAPTERS

EXAMPLE = Path(__file__).resolve().parents[2] / "examples/02_key_api/research_method_competition.py"


@pytest.fixture(scope="module")
def example():
    return runpy.run_path(str(EXAMPLE))


def test_generated_reference_is_separate_with_complete_independent_units(example):
    data, reference = example["synthetic_inputs"]()
    assert data.shape == (41, 1)
    assert list(data.obs) == ["sample_id", "unit_id", "population", "score"]
    assert not data.uns and not data.obsm and data.raw is None
    assert data.obs.groupby("sample_id", observed=True).size().tolist() == [2, 3, 6, 6, 6, 6, 6, 6]
    assert len(reference) == 8 and reference.unit_id.is_unique
    assert reference.observation_id.equals(reference.sample_id)
    assert reference.reference_status.eq("available").all()
    assert np.isfinite(data.obs.score).all()
    again, second_reference = example["synthetic_inputs"]()
    pd.testing.assert_frame_equal(data.obs, again.obs)
    pd.testing.assert_frame_equal(reference, second_reference)


def test_complete_schema_freezes_all_declarations_before_execution(example, tmp_path):
    output = tmp_path / "demo"
    designs = example["prepare_inputs"](output)
    assert set(designs) == {"initial", "repeat", "metrics_revision"}
    assert {path.name for path in output.iterdir()} == {
        "cells.h5ad",
        "reference.json",
        "predeclared_design.json",
        "initial_spec.json",
        "repeat_spec.json",
        "metrics_revision_spec.json",
    }
    spec = designs["initial"]
    assert spec["question"]["data_role"] == "engineering_simulation"
    assert spec["evaluation"]["mode"] == "across_units"
    assert [candidate["id"] for candidate in spec["candidates"]] == [
        "baseline",
        "missing_score",
        "strict",
        "not_applicable",
    ]
    for candidate in spec["candidates"][:3]:
        assert set(candidate["workflow"]["inputs"]) == {"cells"}
        assert "reference.json" not in str(candidate["workflow"])
        assert candidate["outputs"]["eligibility"] == {
            "column": "eligible",
            "allowed_values": [True],
        }
    absent = spec["candidates"][3]
    assert absent["applicability"] == "not_applicable"
    assert absent["workflow"] is None and absent["outputs"] is None
    assert designs["repeat"] == spec
    changed = deepcopy(designs["metrics_revision"])
    assert changed["evaluation"]["metrics"][1] == {"name": "mae", "min_pairs": 7}
    changed["evaluation"]["metrics"][1]["min_pairs"] = 1
    assert changed == spec
    plan = plan_method_competition(spec, output / "store")
    assert plan["eligible"] and not (output / "store").exists()
    assert plan["candidates"]["missing_score"]["status"] == "ELIGIBLE"
    assert plan["candidates"]["not_applicable"]["status"] == "NOT_APPLICABLE"


def test_real_summary_policy_retains_roster_and_masks_low_coverage(example, tmp_path):
    data, _ = example["synthetic_inputs"]()
    spec = example["specification"](tmp_path)
    results = {}
    for candidate in spec["candidates"][:3]:
        parameters = candidate["workflow"]["tasks"][0]["parameters"]
        if candidate["id"] == "missing_score":
            with pytest.raises(KeyError, match="missing_score"):
                ADAPTERS["sample_summary"].function(data, **parameters)
        else:
            results[candidate["id"]] = ADAPTERS["sample_summary"].function(data, **parameters)[
                "table"
            ]
    assert len(results["baseline"]) == len(results["strict"]) == 8
    assert results["baseline"].score.notna().sum() == 8
    assert results["strict"].score.notna().sum() == 6
    assert results["strict"].eligible.tolist() == [False, False, True, True, True, True, True, True]
    pd.testing.assert_series_equal(
        results["baseline"].score.iloc[2:], results["strict"].score.iloc[2:]
    )


def test_existing_output_directory_is_rejected_without_modification(example, tmp_path, monkeypatch):
    sentinel = tmp_path / "keep.txt"
    sentinel.write_text("retain")
    monkeypatch.setattr("sys.argv", [str(EXAMPLE), "--output-dir", str(tmp_path)])
    with pytest.raises(SystemExit) as error:
        example["main"]()
    assert error.value.code == 2
    assert list(tmp_path.iterdir()) == [sentinel] and sentinel.read_text() == "retain"
