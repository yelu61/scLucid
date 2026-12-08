"""Typed Q09 execution/feedback; real method checks live with owning functions."""

from copy import deepcopy

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from scLucid.research import get_catalog, plan_research, read_task_output, run_research
from scLucid.tools.trajectory.monocle3 import monocle3_parameters


def specification(tmp_path):
    path = tmp_path / "cells.h5ad"
    data = ad.AnnData(
        np.ones((40, 30)),
        obs=pd.DataFrame(
            {"sample_id": ["s1"] * 20 + ["s2"] * 20, "patient_id": ["p1"] * 20 + ["p2"] * 20},
            index=[f"c{i}" for i in range(40)],
        ),
        var=pd.DataFrame(index=[f"g{i}" for i in range(30)]),
    )
    data.layers["counts"] = data.X.copy()
    data.write_h5ad(path)
    return {
        "schema_version": "research-v0.2",
        "catalog_version": "rq-v2-draft",
        "research": {
            "entry": "R-custom",
            "question": "What geometry is supported?",
            "intended_use": "exploratory",
            "alternatives": ["No trajectory exists"],
            "unanswered": ["Lineage and elapsed time"],
            "requires_malignancy": False,
        },
        "inputs": {
            "data": {
                "path": str(path),
                "kind": "h5ad",
                "provenance": {
                    "source": "synthetic interface fixture",
                    "evidence_role": "engineering contract",
                },
            }
        },
        "tasks": [
            {
                "id": "trajectory",
                "adapter": "monocle3_trajectory",
                "question_ids": ["Q09"],
                "inputs": {"data": {"input": "data"}},
                "parameters": {
                    "expression_layer": "counts",
                    "genes": list(data.var_names),
                    "root_cells": ["c0"],
                    "sample_key": "sample_id",
                    "unit_key": "patient_id",
                    "config": monocle3_parameters(),
                    "expression_provenance": "synthetic counts",
                    "root_provenance": "frozen endpoint",
                    "population_provenance": "all fixture cells",
                    "random_state": 42,
                    "rscript": "declared-Rscript",
                },
                "review": {
                    "status": "accepted_with_limits",
                    "evidence": "fixture design",
                    "limitations": ["No biological evidence"],
                },
            }
        ],
    }


def test_catalog_declares_two_real_methods_without_environment_execution(tmp_path, monkeypatch):
    from scLucid.tools.trajectory import _runtime

    monkeypatch.setattr(
        _runtime,
        "trajectory_backend_environment",
        lambda **kwargs: pytest.fail("Catalog/planning must not run R"),
    )
    catalog = get_catalog()["adapters"]
    for name in ["monocle3_trajectory", "slingshot_trajectory"]:
        assert catalog[name]["question_ids"] == ["Q09"]
        assert catalog[name]["requires_environment_probe"] is True
        assert catalog[name]["outputs"]["model"] == "trajectory_run"
        assert catalog[name]["outputs"]["coverage"] == "table"
    assert plan_research(specification(tmp_path), tmp_path / "store")["eligible"]


@pytest.mark.parametrize(
    "fault",
    ["missing_provenance", "partial_config", "invalid_layer", "duplicate_roots", "negative_seed"],
)
def test_planning_rejects_undeclared_sources_or_inactive_options(tmp_path, fault):
    spec = specification(tmp_path)
    parameters = spec["tasks"][0]["parameters"]
    if fault == "missing_provenance":
        parameters.pop("root_provenance")
    elif fault == "partial_config":
        parameters["config"].pop("use_partition")
    elif fault == "invalid_layer":
        parameters["expression_layer"] = False
    elif fault == "duplicate_roots":
        parameters["root_cells"] = ["c0", "c0"]
    else:
        parameters["random_state"] = -1
    assert not plan_research(spec, tmp_path / "store")["eligible"]


def test_native_delegation_feedback_and_saved_model_ports(tmp_path, monkeypatch):
    from scLucid.tools.trajectory import _runtime, monocle3

    monkeypatch.setattr(
        _runtime,
        "trajectory_backend_environment",
        lambda **kwargs: {"version": "fixture", "packages": list(kwargs["packages"])},
    )
    calls = []

    def native(data, **kwargs):
        calls.append(deepcopy({key: value for key, value in kwargs.items() if key != "output_dir"}))
        directory = kwargs["output_dir"]
        directory.mkdir()
        (directory / "native-model.txt").write_text("fixture artifact, not a real R calculation")
        cells = pd.DataFrame(
            {"cell_id": list(data.obs_names), "pseudotime": [0.0] * 20 + [np.nan] * 20}
        )
        coverage = pd.DataFrame(
            {
                "sample": ["s1", "s2"],
                "unit": ["p1", "p2"],
                "n_cells": [20, 20],
                "n_defined_pseudotime": [20, 0],
                "n_unreachable": [0, 20],
                "status": ["measured", "unreachable"],
            }
        )
        return {
            "run_dir": directory,
            "cells": cells,
            "embedding": cells[["cell_id"]],
            "nodes": pd.DataFrame({"node_id": ["Y_1"]}),
            "edges": pd.DataFrame({"source": [], "target": []}),
            "projected_edges": pd.DataFrame({"source": [], "target": []}),
            "roots": {"requested_root_cells": ["c0"]},
            "coverage": coverage,
            "audit": {"scientific_validation": "NOT_EVALUATED"},
        }

    monkeypatch.setattr(monocle3, "run_monocle3_trajectory", native)
    spec = specification(tmp_path)
    store = tmp_path / "store"
    first = run_research(spec, store)
    repeated = run_research(spec, store)
    assert len(calls) == 1 and repeated["nodes"]["trajectory"]["reused"]
    assert calls[0]["layer"] == "counts" and calls[0]["root_cells"] == ["c0"]
    assert calls[0]["config"] == spec["tasks"][0]["parameters"]["config"]
    model = read_task_output(store, first["run_id"], "trajectory", "model")
    assert (model / "native-model.txt").is_file()
    cells = read_task_output(store, first["run_id"], "trajectory", "cells")
    assert cells.pseudotime.isna().sum() == 20
    assert any(
        action.get("output") == "coverage"
        and action["details"]["status_counts"]["unreachable"] == 1
        for action in first["feedback"]["actions"]
    )
    assert first["external_environments"]["trajectory"]["version"] == "fixture"


@pytest.mark.parametrize("unsafe", [None, "symlink", "fifo"])
def test_failed_native_task_preserves_diagnostics_without_publishing_results(
    tmp_path, monkeypatch, unsafe
):
    import os
    import subprocess

    from scLucid.research import read_research_run
    from scLucid.research.store import IntegrityError
    from scLucid.tools.trajectory import _runtime, monocle3

    monkeypatch.setattr(
        _runtime, "trajectory_backend_environment", lambda **kwargs: {"version": "failure-fixture"}
    )
    source = tmp_path / "protected.txt"
    source.write_text("do not change")

    def fail(data, **kwargs):
        directory = kwargs["output_dir"]
        directory.mkdir()
        (directory / "run.json").write_text('{"execution_status": "FAILED"}')
        (directory / "stderr.log").write_text("native singular matrix")
        if unsafe == "symlink":
            (directory / "unsafe").symlink_to(source)
        elif unsafe == "fifo":
            os.mkfifo(directory / "unsafe")
        try:
            raise subprocess.CalledProcessError(
                2, ["Rscript", "bridge.R"], output=b"started", stderr=b"native singular matrix"
            )
        except subprocess.CalledProcessError as exc:
            raise RuntimeError(f"native failed in {directory}") from exc

    monkeypatch.setattr(monocle3, "run_monocle3_trajectory", fail)
    store = tmp_path / "store"
    with pytest.raises(RuntimeError, match="native failed"):
        run_research(specification(tmp_path), store)
    run_id = next((store / "runs").iterdir()).name
    record = read_research_run(store, run_id)
    assert record["execution_status"] == "FAILED" and record["nodes"] == {}
    assert record["error"]["chain"][-1]["stderr"] == "native singular matrix"
    assert record["error"]["chain"][-1]["stdout"] == "started"
    assert record["error"]["chain"][-1]["returncode"] == 2
    task = record["tasks"]["trajectory"]
    assert task["status"] == "FAILED" and "outputs" not in task
    assert not list((store / "objects").glob(".pending-*"))
    assert source.read_text() == "do not change"
    if unsafe:
        assert "diagnostics" not in task
        assert task["diagnostic_error"]["type"] == "IntegrityError"
    else:
        path = store / task["diagnostics"]["path"]
        assert (path / "model/stderr.log").read_text() == "native singular matrix"
        moved = tmp_path / "moved-store"
        store.rename(moved)
        assert read_research_run(moved, run_id) == record
        (moved / task["diagnostics"]["path"] / "model/stderr.log").write_text("edited")
        with pytest.raises(IntegrityError, match="diagnostic"):
            read_research_run(moved, run_id)


def test_failure_before_any_output_still_records_underlying_error(tmp_path, monkeypatch):
    from scLucid.research import read_research_run
    from scLucid.tools.trajectory import _runtime, monocle3

    monkeypatch.setattr(
        _runtime, "trajectory_backend_environment", lambda **kwargs: {"version": "fixture"}
    )

    def fail(*args, **kwargs):
        raise ValueError("invalid source before staging")

    monkeypatch.setattr(monocle3, "run_monocle3_trajectory", fail)
    store = tmp_path / "store"
    with pytest.raises(ValueError, match="invalid source"):
        run_research(specification(tmp_path), store)
    run_id = next((store / "runs").iterdir()).name
    record = read_research_run(store, run_id)
    assert record["error"]["chain"] == [
        {"type": "ValueError", "message": "invalid source before staging"}
    ]
    assert "diagnostics" not in record["tasks"]["trajectory"]
