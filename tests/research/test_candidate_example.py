"""Run the maintained public candidate example through its real artifact handoffs."""

import json
import runpy
import sys
from pathlib import Path

import anndata as ad
import pandas as pd
import pytest

from scLucid.research import read_research_run, read_task_output

EXAMPLE = Path(__file__).resolve().parents[2] / "examples/02_key_api/research_candidates.py"


def test_candidate_example_executes_repeat_and_version_revision(tmp_path, monkeypatch):
    output = tmp_path / "demo"
    monkeypatch.setattr(sys, "argv", [str(EXAMPLE), "--output-dir", str(output)])
    runpy.run_path(str(EXAMPLE), run_name="__main__")
    summary = json.loads((output / "demo_summary.json").read_text())
    assert summary["scientific_validation"] == "NOT_EVALUATED"
    assert summary["original_sources_unchanged"] is True
    assert summary["cell_annotations_emitted"] is False
    assert summary["missing_marker_rows"] == 3
    store = output / "store"
    runs = {
        name: read_research_run(store, info["run_id"]) for name, info in summary["runs"].items()
    }
    assert set(runs) == {"baseline", "repeat", "resource_revision"}
    baseline, repeat, revision = (runs[name] for name in runs)
    assert not baseline["nodes"]["candidates"]["reused"]
    assert repeat["nodes"]["candidates"]["reused"]
    assert not revision["nodes"]["candidates"]["reused"]
    assert baseline["nodes"]["candidates"]["key"] == repeat["nodes"]["candidates"]["key"]
    assert baseline["nodes"]["candidates"]["key"] != revision["nodes"]["candidates"]["key"]
    assert revision["parent_run"]["run_id"] == baseline["run_id"]
    outputs = {}
    for name, run in runs.items():
        assert run["execution_status"] == "COMPLETED"
        assert run["scientific_validation"] == "NOT_EVALUATED"
        assert run["feedback"]["research_status"] == "REVIEW_REQUIRED"
        ports = run["tasks"]["candidates"]["outputs"]
        assert set(ports) == {
            "table",
            "genes",
            "candidates",
            "sample_markers",
            "coverage",
            "resource",
            "audit",
        }
        assert all(port["kind"] != "cell_annotations" for port in ports.values())
        outputs[name] = {
            port: read_task_output(store, run["run_id"], "candidates", port) for port in ports
        }
        result = outputs[name]
        assert result["table"].marker_label.tolist() == ["Type_A", "Type_B"]
        assert result["table"].needs_review.all()
        assert result["table"].status.eq("review_required").all()
        assert len(result["genes"]) == 8
        assert len(result["sample_markers"]) == 16
        assert len(result["candidates"]) == 6
        assert result["coverage"].status.eq("missing_gene").sum() == 3
        missing = result["candidates"].query("candidate_label == 'Unmeasured_candidate'")
        assert missing.marker_coverage.eq(0).all()
        assert missing.reason.eq("no_comparable_marker_evidence").all()
        audit = result["audit"]
        assert audit["source"]["kind"] == "layer"
        assert audit["source"]["layer"] == "log1p"
        assert audit["source"]["gene_ids"] == ["A1", "A2", "B1", "B2", "Housekeeping"]
        assert audit["expression_provenance_verified"] is False
        assert audit["native_parameters"]["method"] == "auroc_consensus"
        assert any(action["task_id"] == "candidates" for action in run["feedback"]["actions"])
    pd.testing.assert_frame_equal(outputs["baseline"]["table"], outputs["repeat"]["table"])
    pd.testing.assert_frame_equal(
        outputs["baseline"]["table"], outputs["resource_revision"]["table"]
    )
    assert (
        outputs["baseline"]["audit"]["resource_sha256"]
        != outputs["resource_revision"]["audit"]["resource_sha256"]
    )
    assert outputs["baseline"]["resource"]["version"] == "1"
    assert outputs["resource_revision"]["resource"]["version"] == "2"
    saved = ad.read_h5ad(output / "cells.h5ad")
    assert set(saved.obs) == {"cluster", "sample"}
    assert saved.uns == {}
    assert set(saved.layers) == {"counts", "log1p"}
    assert not list(store.rglob("*.h5ad"))


def test_candidate_example_refuses_existing_output(tmp_path, monkeypatch):
    sentinel = tmp_path / "retain.txt"
    sentinel.write_text("original")
    monkeypatch.setattr(sys, "argv", [str(EXAMPLE), "--output-dir", str(tmp_path)])
    with pytest.raises(SystemExit) as error:
        runpy.run_path(str(EXAMPLE), run_name="__main__")
    assert error.value.code == 2
    assert sentinel.read_text() == "original"
    assert list(tmp_path.iterdir()) == [sentinel]
