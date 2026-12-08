"""The public malignancy example preserves reviewed identity and missing evidence."""

import hashlib
import json
import runpy
import sys
from pathlib import Path

import anndata as ad
import pandas as pd
import pytest

from scLucid.research import read_research_run, read_task_output

EXAMPLE = Path(__file__).resolve().parents[2] / "examples/02_key_api/research_malignancy.py"


def test_malignancy_example_runs_real_cross_module_handoff(tmp_path, monkeypatch):
    output = tmp_path / "demo"
    monkeypatch.setattr(sys, "argv", [str(EXAMPLE), "--output-dir", str(output)])
    runpy.run_path(str(EXAMPLE), run_name="__main__")
    summary = json.loads((output / "demo_summary.json").read_text())
    assert summary["scientific_validation"] == "NOT_EVALUATED"
    assert summary["original_sources_unchanged"] is True
    assert summary["historical_outputs_unchanged"] is True
    assert summary["malignancy_annotations_emitted"] is False
    assert summary["baseline_complete_cells"] == 120
    assert summary["revision_complete_cells"] == 0
    assert summary["revision_unresolved_cells"] == 120
    assert summary["revision_purity_assessment_status"] == "insufficient_evidence"
    assert summary["revision_low_purity_warning"] is False
    original = (output / "cells.h5ad").read_bytes()
    source_hash = hashlib.sha256(original).hexdigest()
    store = output / "store"
    runs = {
        name: read_research_run(store, info["run_id"]) for name, info in summary["runs"].items()
    }
    first, repeated, revised = (runs[name] for name in ["baseline", "repeat", "resource_revision"])
    assert all(not node["reused"] for node in first["nodes"].values())
    assert all(node["reused"] for node in repeated["nodes"].values())
    assert revised["nodes"]["identity"]["reused"]
    assert not revised["nodes"]["malignancy"]["reused"]
    assert revised["parent_run"]["run_id"] == first["run_id"]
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
        annotations = outputs[name]["identity"]["annotations"]
        assert annotations.attrs["scLucid_annotations"]["source_h5ad"] == {
            "sha256": source_hash,
            "bytes": len(original),
        }
        assert annotations.identity_status.eq("accepted").all()
        assert set(annotations.identity) == {"T cell", "epithelial"}
        assert annotations.identity_evidence.str.contains("Synthetic").all()
        assert all(
            port["kind"] in {"table", "json"}
            for port in run["tasks"]["malignancy"]["outputs"].values()
        )
        assert any(
            action["task_id"] == "malignancy" and action["reason"] == "identity_review"
            for action in run["feedback"]["actions"]
        )
    pd.testing.assert_frame_equal(
        outputs["baseline"]["identity"]["annotations"],
        outputs["resource_revision"]["identity"]["annotations"],
    )
    saved = ad.read_h5ad(output / "cells.h5ad")
    assert set(saved.obs) == {"cluster", "sample"}
    assert not saved.uns
    assert set(saved.layers) == {"counts", "log1p"}
    assert saved.shape == (120, 100)
    assert {"chromosome", "start", "end"}.issubset(saved.var)
    assert not list(store.rglob("*.h5ad"))


def test_malignancy_example_refuses_existing_output(tmp_path, monkeypatch):
    sentinel = tmp_path / "keep.txt"
    sentinel.write_text("retain")
    monkeypatch.setattr(sys, "argv", [str(EXAMPLE), "--output-dir", str(tmp_path)])
    with pytest.raises(SystemExit) as error:
        runpy.run_path(str(EXAMPLE), run_name="__main__")
    assert error.value.code == 2
    assert sentinel.read_text() == "retain"
    assert list(tmp_path.iterdir()) == [sentinel]
