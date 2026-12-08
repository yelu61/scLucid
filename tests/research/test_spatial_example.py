"""The spatial example preserves section boundaries and descriptive patient units."""

import hashlib
import json
import runpy
import sys
from pathlib import Path

import anndata as ad
import pandas as pd
import pytest
from scipy import sparse

from scLucid.research import read_research_run, read_task_output

EXAMPLE = Path(__file__).resolve().parents[2] / "examples/02_key_api/research_spatial.py"


def test_spatial_example_runs_real_section_graph_and_empty_graph_revision(tmp_path, monkeypatch):
    output = tmp_path / "demo"
    monkeypatch.setattr(sys, "argv", [str(EXAMPLE), "--output-dir", str(output)])
    runpy.run_path(str(EXAMPLE), run_name="__main__")
    summary = json.loads((output / "demo_summary.json").read_text())
    assert summary["scientific_validation"] == "NOT_EVALUATED"
    assert summary["original_sources_unchanged"] is True
    assert summary["historical_outputs_unchanged"] is True
    assert summary["fixture"] == {
        "n_observations": 192,
        "n_sections": 12,
        "n_samples": 6,
        "n_units": 3,
    }
    assert summary["baseline_estimable_signal_sections"] == 12
    assert summary["revision_estimable_signal_sections"] == 0
    assert summary["baseline_n_edges"] > 0
    assert summary["revision_n_edges"] == 0
    store = output / "store"
    runs = {
        name: read_research_run(store, info["run_id"]) for name, info in summary["runs"].items()
    }
    first, repeat, revision = (runs[name] for name in ["baseline", "repeat", "graph_revision"])
    assert not first["nodes"]["organization"]["reused"]
    assert repeat["nodes"]["organization"]["reused"]
    assert not revision["nodes"]["organization"]["reused"]
    assert revision["parent_run"]["run_id"] == first["run_id"]
    outputs = {}
    for name, run in runs.items():
        assert run["execution_status"] == "COMPLETED"
        assert run["scientific_validation"] == "NOT_EVALUATED"
        assert set(run["tasks"]["organization"]["outputs"]) == {
            "table",
            "sections",
            "units",
            "edges",
            "audit",
        }
        outputs[name] = {
            port: read_task_output(store, run["run_id"], "organization", port)
            for port in run["tasks"]["organization"]["outputs"]
        }
        units = outputs[name]["units"]
        assert isinstance(units, pd.DataFrame)
        assert not any(
            column in {"pval", "pvalue", "p_value", "pvals", "pvals_adj", "q_value", "qval"}
            for column in units.columns
        )
    for port in ["table", "sections", "units", "edges"]:
        pd.testing.assert_frame_equal(outputs["baseline"][port], outputs["repeat"][port])
    assert outputs["baseline"]["audit"] == outputs["repeat"]["audit"]
    assert outputs["graph_revision"]["edges"].empty
    assert any(action["task_id"] == "organization" for action in revision["feedback"]["actions"])
    original = (output / "spatial_cells.h5ad").read_bytes()
    assert summary["source_h5ad"] == {
        "sha256": hashlib.sha256(original).hexdigest(),
        "bytes": len(original),
    }
    saved = ad.read_h5ad(output / "spatial_cells.h5ad")
    assert saved.shape == (192, 2000)
    assert sparse.issparse(saved.X)
    assert saved.obs.section.nunique() == 12
    assert saved.obs.groupby("patient", observed=True).section.nunique().eq(4).all()
    assert saved.obs.groupby("sample", observed=True).section.nunique().eq(2).all()
    assert not saved.obsp and not saved.uns
    assert not list(store.rglob("*.h5ad"))


def test_spatial_example_refuses_existing_output(tmp_path, monkeypatch):
    sentinel = tmp_path / "keep.txt"
    sentinel.write_text("retain")
    monkeypatch.setattr(sys, "argv", [str(EXAMPLE), "--output-dir", str(tmp_path)])
    with pytest.raises(SystemExit) as error:
        runpy.run_path(str(EXAMPLE), run_name="__main__")
    assert error.value.code == 2
    assert sentinel.read_text() == "retain"
    assert list(tmp_path.iterdir()) == [sentinel]
