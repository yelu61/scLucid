"""The Q04 table and design audit must remain one source through Q07."""

import importlib.util
import json
from copy import deepcopy
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from scLucid.research import plan_research, read_task_output, revise_research, run_research
from scLucid.utils._table_io import write_table


@pytest.fixture(params=["cells", "counts"])
def de_study(tmp_path, request):
    # Exercise the maintained public example's real input/declaration; expected
    # source binding and cache invalidation below are independently asserted.
    path = Path(__file__).resolve().parents[2] / "examples/02_key_api/research_expression.py"
    loader = importlib.util.spec_from_file_location("expression_example", path)
    module = importlib.util.module_from_spec(loader)
    loader.loader.exec_module(module)
    cells, collection = tmp_path / "cells.h5ad", tmp_path / "collection.json"
    module.synthetic_data().write_h5ad(cells)
    collection.write_text(
        json.dumps(
            {
                "collection_id": "synthetic-axes-v1",
                "gene_sets": {"first": ["G0", "G1"], "rest": ["G2", "G3"]},
            }
        )
    )
    spec = module.specification(cells, collection)
    if request.param == "counts":
        data = module.synthetic_data()
        counts = (
            pd.DataFrame(data.layers["counts"], columns=data.var_names)
            .groupby(data.obs["sample"].to_numpy())
            .sum()
        )
        metadata = data.obs.groupby("sample", observed=True).first().reset_index()
        metadata["n_cells"] = data.obs.groupby("sample", observed=True).size().to_numpy()
        assert np.array_equal(metadata["n_cells"], np.full(8, 6))
        for name, table in [("counts", counts), ("metadata", metadata)]:
            path = tmp_path / f"{name}.json"
            write_table(path, table)
            spec["inputs"][name] = {
                "path": str(path),
                "kind": "table",
                "provenance": {
                    "source": "Explicit sums of the synthetic cells",
                    "evidence_role": "engineering fixture",
                },
            }
        spec["tasks"][0]["adapter"] = "pseudobulk_de_from_counts"
        spec["tasks"][0]["inputs"] = {name: {"input": name} for name in ["counts", "metadata"]}
        spec["tasks"][0]["parameters"]["config"]["layer"] = None
    return spec, tmp_path / "store"


def test_actual_de_enrichment_and_empty_revision_preserve_source(de_study):
    spec, root = de_study
    original = Path(spec["inputs"]["cells"]["path"]).read_bytes()
    first = run_research(spec, root)
    definition = read_task_output(root, first["run_id"], "enrichment", "definition")
    assert definition["genes"] == ["G0"]
    assert definition["background"] == [f"G{i}" for i in range(5)]
    table = read_task_output(root, first["run_id"], "enrichment", "table")
    assert table.inference_level.eq("sample_level").all()
    changed = deepcopy(spec)
    changed["tasks"][1]["parameters"]["min_abs_effect"] = 100
    revision = revise_research(
        root,
        first["run_id"],
        changed,
        rationale="Prespecified effect sensitivity",
        decisions=["Preserve the full source contrast and original estimates"],
    )
    revised = run_research(revision, root)
    assert revised["nodes"]["de"]["reused"]
    assert not revised["nodes"]["enrichment"]["reused"]
    audit = read_task_output(root, revised["run_id"], "enrichment", "audit")
    assert audit["status"] == "non_estimable" and audit["reason"] == "empty_selection"
    assert any(action["task_id"] == "enrichment" for action in revised["feedback"]["actions"])
    assert any(
        action.get("output") == "audit" and action["details"].get("reason") == "empty_selection"
        for action in revised["feedback"]["actions"]
    )
    assert read_task_output(root, first["run_id"], "enrichment", "definition")["genes"] == ["G0"]
    assert Path(spec["inputs"]["cells"]["path"]).read_bytes() == original


@pytest.mark.parametrize("fault", ["different_task", "wrong_port", "external_half"])
def test_de_table_design_mixed_bindings_fail_before_any_execution(de_study, fault):
    spec, root = de_study
    alternate = deepcopy(spec["tasks"][0])
    alternate["id"] = "other_de"
    spec["tasks"].insert(1, alternate)
    inputs = spec["tasks"][-1]["inputs"]
    if fault == "different_task":
        inputs["design"] = {"task": "other_de", "output": "design"}
    if fault == "wrong_port":
        inputs["design"] = {"task": "de", "output": "table"}
    if fault == "external_half":
        inputs["design"] = {"input": "collection"}
    plan = plan_research(spec, root)
    assert not plan["eligible"]
    assert any("same pseudobulk_de" in check.get("detail", "") for check in plan["checks"])
    assert not root.exists()


@pytest.mark.parametrize("port", ["table", "design"])
@pytest.mark.parametrize("binding", ["task", None, ["task"], 1, {"task": "de"}])
def test_malformed_de_binding_returns_blocked_plan(de_study, port, binding):
    spec, root = de_study
    spec["tasks"][-1]["inputs"][port] = binding
    plan = plan_research(spec, root)
    assert not plan["eligible"]
    assert not root.exists()
