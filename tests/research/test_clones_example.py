"""The Q01→Q10 demo keeps source-bound states, unknowns and sample-local clones."""

import hashlib
import json
import runpy
import sys
from copy import deepcopy
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from scLucid.research import plan_research, read_research_run, read_task_output
from scLucid.research.adapters import ADAPTERS

EXAMPLE = Path(__file__).resolve().parents[2] / "examples/02_key_api/research_clones.py"


@pytest.fixture(scope="module")
def example():
    return runpy.run_path(str(EXAMPLE))


def test_fixture_review_retains_uncertainty_and_patient_local_clone_names(example):
    data, review, samples, clones = example["synthetic_inputs"]()
    original = data.obs.copy(deep=True)
    assert data.n_obs == 41 and len(samples) == 7 and len(clones) == 6
    assert "state" not in data.obs and "state_status" not in data.obs
    assert set(clones.clone_id) == {"C1", "C2", "C_absent"}
    assert clones.groupby("unit_id").size().eq(3).all()
    assert set(
        samples.loc[samples.visit_id.eq("baseline") & samples.unit_id.eq("p1"), "sample_id"]
    ) == {"p1_pre", "p1_pre_b"}
    assert not data.obs["sample"].isin(["p1_missing", "p1_empty"]).any()
    assert not data.obs.clone.eq("C_absent").any()
    result = ADAPTERS["identity_review"].function(
        data, review, sample_key="sample", cluster_key="cluster", key_added="state"
    )
    annotations = result["annotations"]
    assert len(annotations) == 41
    assert annotations.state_status.eq("uncertain").sum() == 3
    assert annotations.clone_status.eq("uncertain").sum() == 3
    assert (
        annotations.loc[annotations.state_status.eq("uncertain"), "state"]
        .eq("Unresolved_state")
        .all()
    )
    assert (
        annotations.loc[annotations.clone_status.eq("uncertain"), "clone"]
        .eq("Unresolved_clone")
        .all()
    )
    pd.testing.assert_frame_equal(data.obs, original)
    assert not data.uns


def test_frozen_spec_selects_complete_state_trio_and_only_revises_contrast(example, tmp_path):
    output = tmp_path / "demo"
    spec, proposed = example["prepare_inputs"](output)
    assert spec["research"]["requires_malignancy"] is False
    assert [task["adapter"] for task in spec["tasks"]] == [
        "identity_review",
        "clone_state_summary",
        "clone_state_comparison",
    ]
    summary, comparison = spec["tasks"][1:]
    assert summary["parameters"]["annotation_columns"] == [
        "state",
        "state_status",
        "state_evidence",
    ]
    assert summary["parameters"]["states"] == ["S1", "S2", "S_absent"]
    assert summary["parameters"]["clone_provenance"]["evidence_type"] == "lineage_barcode"
    assert all(binding["task"] == "summary" for binding in comparison["inputs"].values())
    changed = deepcopy(proposed)
    assert changed["tasks"][2]["parameters"]["contrasts"][0]["sample_to"] == "p1_pre_b"
    changed["tasks"][2]["parameters"]["contrasts"][0]["sample_to"] = "p1_post"
    assert changed == spec
    assert json.loads((output / "research_spec.json").read_text()) == spec
    assert json.loads((output / "prespecified_revision.json").read_text()) == proposed
    assert plan_research(spec, output / "store")["eligible"]
    assert plan_research(proposed, output / "store")["eligible"]
    assert not (output / "store").exists()


def test_real_review_summary_comparison_and_contrast_revision(example, tmp_path, monkeypatch):
    output = tmp_path / "demo"
    monkeypatch.setattr(sys, "argv", [str(EXAMPLE), "--output-dir", str(output)])
    example["main"]()
    summary = json.loads((output / "demo_summary.json").read_text())
    assert summary["scientific_validation"] == "NOT_EVALUATED"
    assert summary["sources_unchanged"] and summary["history_unchanged"]
    assert summary["requires_malignancy"] is False
    assert summary["fixture"] == {"cells": 41, "samples": 7, "units": 2, "clones": 6, "states": 3}
    assert summary["baseline_p1_c1_js_distance"] == pytest.approx(1.0)
    assert summary["revision_p1_c1_js_distance"] == pytest.approx(np.sqrt(0.75 * np.log2(4 / 3)))
    store, outputs, runs = output / "store", {}, {}
    for label, info in summary["runs"].items():
        run = read_research_run(store, info["run_id"])
        runs[label] = run
        assert run["execution_status"] == "COMPLETED"
        assert info["task_ports_read"] == 13
        outputs[label] = {
            task_id: {
                port: read_task_output(store, run["run_id"], task_id, port)
                for port in task["outputs"]
            }
            for task_id, task in run["tasks"].items()
        }
        assert len(outputs[label]["summary"]["table"]) == 63
        assert len(outputs[label]["summary"]["association"]) == 7
        assert len(outputs[label]["comparison"]["table"]) == 36
        assert len(outputs[label]["comparison"]["clones"]) == 12
        annotations = outputs[label]["identity"]["annotations"]
        assert annotations.attrs["scLucid_annotations"]["source_h5ad"] == summary["source_h5ad"]
        assert any(action["task_id"] == "summary" for action in run["feedback"]["actions"])
    first, repeat, revision = (runs[key] for key in ["initial", "repeat", "contrast_revision"])
    assert all(not node["reused"] for node in first["nodes"].values())
    assert all(node["reused"] for node in repeat["nodes"].values())
    assert revision["nodes"]["identity"]["reused"] and revision["nodes"]["summary"]["reused"]
    assert not revision["nodes"]["comparison"]["reused"]
    assert revision["parent_run"]["run_id"] == first["run_id"]
    for task in ["identity", "summary"]:
        for port, value in outputs["initial"][task].items():
            other = outputs["contrast_revision"][task][port]
            if isinstance(value, pd.DataFrame):
                pd.testing.assert_frame_equal(value, other)
            else:
                assert value == other
    for path, identity in summary["sources"].items():
        raw = (output / path).read_bytes()
        assert identity == {"sha256": hashlib.sha256(raw).hexdigest(), "bytes": len(raw)}
    assert summary["source_digest"] == first["implementation"]["source_digest"]
    assert summary["script_source"]["sha256"] == hashlib.sha256(EXAMPLE.read_bytes()).hexdigest()
    history = json.loads((output / "historical_hashes.json").read_text())
    for path, identity in history.items():
        raw = (output / path).read_bytes()
        assert identity == {"sha256": hashlib.sha256(raw).hexdigest(), "bytes": len(raw)}
    source = ad.read_h5ad(output / "cells.h5ad")
    assert "state" not in source.obs and not source.uns
    assert not list(store.rglob("*.h5ad"))


def test_existing_output_directory_is_rejected_without_modification(example, tmp_path, monkeypatch):
    sentinel = tmp_path / "keep.txt"
    sentinel.write_text("retain")
    monkeypatch.setattr(sys, "argv", [str(EXAMPLE), "--output-dir", str(tmp_path)])
    with pytest.raises(SystemExit) as error:
        example["main"]()
    assert error.value.code == 2
    assert list(tmp_path.iterdir()) == [sentinel] and sentinel.read_text() == "retain"
