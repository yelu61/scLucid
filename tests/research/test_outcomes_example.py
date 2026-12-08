"""The synthetic Q06→Q17 example binds index samples and preserves failed hypotheses."""

import hashlib
import json
import runpy
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from scLucid.research import read_research_run, read_task_output

EXAMPLE = Path(__file__).resolve().parents[2] / "examples/02_key_api/research_outcomes.py"


def test_outcomes_example_runs_index_cohort_and_prespecified_scale_revision(tmp_path, monkeypatch):
    output = tmp_path / "demo"
    monkeypatch.setattr(sys, "argv", [str(EXAMPLE), "--output-dir", str(output)])
    runpy.run_path(str(EXAMPLE), run_name="__main__")
    summary = json.loads((output / "demo_summary.json").read_text())
    assert summary["scientific_validation"] == "NOT_EVALUATED"
    assert summary["original_sources_unchanged"] is True
    assert summary["historical_outputs_unchanged"] is True
    assert summary["n_patients"] == 48 and summary["n_source_samples"] == 96
    assert summary["n_signal_complete_case_patients"] == 41
    assert summary["n_declared_features_per_model"] == 4
    store = output / "store"
    runs = {
        name: read_research_run(store, record["run_id"]) for name, record in summary["runs"].items()
    }
    baseline, repeat, revision = (runs[name] for name in ["baseline", "repeat", "scale_revision"])
    assert set(baseline["tasks"]) == {"features", "cohort", "continuous", "binary", "survival"}
    assert not any(node["reused"] for node in baseline["nodes"].values())
    assert all(node["reused"] for node in repeat["nodes"].values())
    assert revision["parent_run"]["run_id"] == baseline["run_id"]
    assert {task for task, node in revision["nodes"].items() if node["reused"]} == {
        "features",
        "cohort",
    }
    outputs = {}
    for name, run in runs.items():
        assert run["execution_status"] == "COMPLETED"
        assert run["scientific_validation"] == "NOT_EVALUATED"
        outputs[name] = {
            task: {
                port: read_task_output(store, run["run_id"], task, port)
                for port in record["outputs"]
            }
            for task, record in run["tasks"].items()
        }
        cohort = outputs[name]["cohort"]["cohort"]
        assert len(cohort) == 48 and cohort.patient.is_unique
        assert cohort.index_sample.str.endswith("_visit_0").all()
        assert cohort.target_signal.isna().sum() == 6
        assert cohort.target_missing.isna().all()
        for task in ["continuous", "binary", "survival"]:
            results = outputs[name][task]["table"].set_index("feature")
            assert set(results.index) == {
                "target_signal",
                "target_constant",
                "target_missing",
                "target_separation",
            }
            assert results.loc["target_signal", "status"] == "ok"
            assert results.loc["target_signal", "n_units"] == 41
            assert np.isfinite(results.loc["target_signal", "effect"])
            assert results.loc["target_constant", "status"] == "non_estimable"
            assert results.loc["target_missing", "status"] == "non_estimable"
            assert results.loc[["target_constant", "target_missing"], "pvalue_adj"].isna().all()
            assert len(outputs[name][task]["participants"]) == 48 * 4
        binary = outputs[name]["binary"]["table"].set_index("feature")
        assert binary.loc["target_separation", "reason"] == "separation"
        assert pd.isna(binary.loc["target_separation", "effect"])
    for task, artifacts in outputs["baseline"].items():
        for port, value in artifacts.items():
            other = outputs["repeat"][task][port]
            if isinstance(value, pd.DataFrame):
                pd.testing.assert_frame_equal(value, other)
            else:
                assert value == other
    for task in ["continuous", "binary", "survival"]:
        first = outputs["baseline"][task]["table"].set_index("feature").loc["target_signal"]
        changed = outputs["scale_revision"][task]["table"].set_index("feature").loc["target_signal"]
        expected_effect = first.effect * 2 if task == "continuous" else first.effect**2
        assert changed.effect == pytest.approx(expected_effect)
        assert changed.pvalue == pytest.approx(first.pvalue)
    for name, expected in summary["sources"].items():
        content = (output / name).read_bytes()
        assert expected == {"sha256": hashlib.sha256(content).hexdigest(), "bytes": len(content)}
    saved = ad.read_h5ad(output / "synthetic_cells.h5ad")
    assert saved.obs.patient.nunique() == 48 and saved.obs["sample"].nunique() == 96
    assert not saved.uns
    assert not list(store.rglob("*.h5ad"))


def test_outcomes_example_refuses_existing_output(tmp_path, monkeypatch):
    sentinel = tmp_path / "keep.txt"
    sentinel.write_text("retain")
    monkeypatch.setattr(sys, "argv", [str(EXAMPLE), "--output-dir", str(tmp_path)])
    with pytest.raises(SystemExit) as error:
        runpy.run_path(str(EXAMPLE), run_name="__main__")
    assert error.value.code == 2
    assert sentinel.read_text() == "retain"
    assert list(tmp_path.iterdir()) == [sentinel]
