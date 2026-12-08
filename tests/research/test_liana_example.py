"""The real LIANA demo preserves sample denominators and unavailable truth."""

import hashlib
import importlib.util
import json
import runpy
import sys
from copy import deepcopy
from pathlib import Path

import anndata as ad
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

EXAMPLE = Path(__file__).resolve().parents[2] / "examples/02_key_api/research_liana.py"


@pytest.fixture(scope="module")
def example():
    return runpy.run_path(str(EXAMPLE))


def test_fixture_preserves_repeated_samples_missing_groups_and_no_reference_truth(example):
    data, resource, samples, reference = example["synthetic_inputs"]()
    assert data.n_obs == 48 and len(resource) == 5
    assert len(samples) == 6 and samples.unit_id.nunique() == 5
    assert samples.loc[samples.unit_id.eq("p1"), "sample_id"].tolist() == ["p1_a", "p1_b"]
    assert set(data.obs.loc[data.obs.sample_id.eq("p3_a"), "population"]) == {"A"}
    assert not data.obs.sample_id.isin(["p4_missing", "p5_empty"]).any()
    assert len(reference) == 60 and reference.observation_id.is_unique
    assert reference.reference_status.eq("unavailable").all()
    assert reference.reference_value.isna().all()
    assert set(reference.sample_id) == set(samples.sample_id)
    assert not np.array_equal(data.X.toarray(), data.layers["log1p"].toarray())
    assert "MISSING" not in data.var_names
    assert data[:, "LZERO"].layers["log1p"].nnz == 0
    expected = hashlib.sha256(
        json.dumps(
            ["p1_a", "A", "B", "L1_L2", "R1_R2"],
            ensure_ascii=False,
            separators=(",", ":"),
        ).encode()
    ).hexdigest()
    assert expected in set(reference.observation_id)
    assert example["observation_id"]("p1_a", "A", "B", "L1_L2", "R1_R2") == expected
    again = example["synthetic_inputs"]()
    pd.testing.assert_frame_equal(data.obs, again[0].obs)
    pd.testing.assert_frame_equal(reference, again[3])
    np.testing.assert_array_equal(
        data.layers["log1p"].toarray(), again[0].layers["log1p"].toarray()
    )


def test_specs_freeze_inputs_and_one_method_revision_before_execution(example, tmp_path):
    output = tmp_path / "demo"
    designs = example["prepare_inputs"](output)
    assert set(designs) == {"initial", "repeat", "coverage_revision"}
    assert designs["initial"] == designs["repeat"]
    changed = deepcopy(designs["coverage_revision"])
    assert changed["candidates"][0]["workflow"]["tasks"][0]["parameters"]["min_cells"] == 5
    changed["candidates"][0]["workflow"]["tasks"][0]["parameters"]["min_cells"] = 3
    assert changed == designs["initial"]
    spec = designs["initial"]
    assert spec["reference"]["contract"]["reference_kind"] == "unavailable"
    assert spec["evaluation"]["metrics"] == [{"name": "signed_spearman", "min_pairs": 3}]
    assert spec["evaluation"]["mode"] == "within_unit"
    assert [item["id"] for item in spec["candidates"]] == ["cellphonedb", "connectome"]
    assert not (output / "store").exists()
    for candidate in spec["candidates"]:
        workflow = candidate["workflow"]
        assert set(workflow["inputs"]) == {"cells", "resource", "samples"}
        assert "reference.json" not in str(workflow)
        parameters = workflow["tasks"][0]["parameters"]
        assert parameters["layer"] == "log1p"
        assert parameters["n_permutations"] == (9 if candidate["id"] == "cellphonedb" else 0)
    for name, frozen in designs.items():
        assert json.loads((output / f"{name}_spec.json").read_text()) == frozen
        assert plan_method_competition(frozen, output / "store")["eligible"]
    assert not (output / "store").exists()


@pytest.mark.skipif(
    importlib.util.find_spec("liana") is None, reason="Optional LIANA is unavailable"
)
def test_real_liana_example_reuses_and_revises_without_inventing_accuracy(tmp_path, monkeypatch):
    output = tmp_path / "demo"
    monkeypatch.setattr(sys, "argv", [str(EXAMPLE), "--output-dir", str(output)])
    runpy.run_path(str(EXAMPLE), run_name="__main__")
    summary = json.loads((output / "demo_summary.json").read_text())
    assert summary["scientific_validation"] == "NOT_EVALUATED"
    assert summary["sources_unchanged"] and summary["history_unchanged"]
    assert summary["reference_truth_available"] is False and summary["no_winner"]
    assert summary["fixture"] == {
        "cells": 48,
        "samples": 6,
        "units": 5,
        "resource_pairs": 5,
        "population_pairs": 2,
        "reference_rows": 60,
    }
    store, tables = output / "store", {}
    for label, info in summary["competitions"].items():
        record = read_method_competition(store, info["competition_id"])
        evaluation = read_method_evaluation(store, info["competition_id"], info["evaluation_id"])
        assert len(evaluation["observations"]) == 120
        assert len(evaluation["metrics"]) == 10 and evaluation["metrics"].value.isna().all()
        assert evaluation["metrics"].status.eq("reference_unavailable").all()
        assert evaluation["metrics"].n_reference_defined.eq(0).all()
        assert evaluation["record"]["selection_status"] == "not_performed"
        assert info["evaluation_repeat_reused"]
        assert info["task_ports_read"] == 12 and info["evaluation_ports_read"] == 7
        tables[label] = {}
        for method, state in record["candidates"].items():
            run = read_research_run(store, state["run"]["run_id"])
            assert run["execution_status"] == "COMPLETED"
            assert set(run["tasks"]["interactions"]["outputs"]) == {
                "table",
                "native",
                "samples",
                "units",
                "resource",
                "audit",
            }
            results = {
                port: read_task_output(store, run["run_id"], "interactions", port)
                for port in run["tasks"]["interactions"]["outputs"]
            }
            tables[label][method] = results["table"]
            assert len(results["table"]) == 60 and len(results["samples"]) == 6
            assert not any("pval" in column for column in results["units"].columns)
    for method in ["cellphonedb", "connectome"]:
        pd.testing.assert_frame_equal(tables["initial"][method], tables["repeat"][method])
    pd.testing.assert_frame_equal(
        tables["initial"]["connectome"], tables["coverage_revision"]["connectome"]
    )
    assert tables["initial"]["cellphonedb"].query("sample_id == 'p2_a'").eligible.any()
    assert (
        not tables["coverage_revision"]["cellphonedb"].query("sample_id == 'p2_a'").eligible.any()
    )
    assert summary["competitions"]["initial"]["nodes_reused"] == {
        "cellphonedb": False,
        "connectome": False,
    }
    assert summary["competitions"]["repeat"]["nodes_reused"] == {
        "cellphonedb": True,
        "connectome": True,
    }
    assert summary["competitions"]["coverage_revision"]["nodes_reused"] == {
        "cellphonedb": False,
        "connectome": True,
    }
    source = ad.read_h5ad(output / "cells.h5ad")
    assert source.shape[0] == 48 and not source.uns
    assert not list(store.rglob("*.h5ad"))
    for name, identity in summary["sources"].items():
        raw = (output / name).read_bytes()
        assert identity == {"sha256": hashlib.sha256(raw).hexdigest(), "bytes": len(raw)}


def test_existing_directory_is_rejected_without_changes(example, tmp_path, monkeypatch):
    sentinel = tmp_path / "keep.txt"
    sentinel.write_text("retain")
    monkeypatch.setattr(sys, "argv", [str(EXAMPLE), "--output-dir", str(tmp_path)])
    with pytest.raises(SystemExit) as error:
        example["main"]()
    assert error.value.code == 2
    assert list(tmp_path.iterdir()) == [sentinel] and sentinel.read_text() == "retain"
