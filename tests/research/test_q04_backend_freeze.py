"""Q04 workflow nodes and the competition freeze must resolve the same backend."""

import hashlib
import json
from copy import deepcopy
from dataclasses import replace
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from scLucid.analysis.differential_expression import _r_runtime
from scLucid.research import (
    IntegrityError,
    competition,
    read_research_run,
    read_task_output,
    run_research,
)
from scLucid.research.adapters import ADAPTERS
from scLucid.utils._table_io import write_table
from tests.analysis.test_pseudobulk_backends import paired_q04 as paired_q04
from tests.analysis.test_pseudobulk_backends import q04_rscript as q04_rscript
from tests.research.test_de_workflow import de_study as de_study
from tests.research.test_method_competition import study as study


@pytest.mark.parametrize("method", ["welch_logcpm", "linear_model_logcpm", "deseq2"])
def test_python_methods_never_probe_r(de_study, method, monkeypatch):
    spec, store = de_study
    spec["tasks"] = [spec["tasks"][0]]
    task = spec["tasks"][0]
    adapter = task["adapter"]
    task["parameters"]["config"].update(method=method, rscript="no-such-Rscript")
    monkeypatch.setitem(
        ADAPTERS,
        adapter,
        replace(ADAPTERS[adapter], environment_probe=lambda p: pytest.fail("unexpected R probe")),
    )
    expected = {"pydeseq2"} if method == "deseq2" else set()
    assert competition._distributions(spec) == expected
    assert competition._candidate_environments(spec) == {}
    if method == "deseq2":
        pytest.importorskip("pydeseq2")
    run = run_research(spec, store)
    assert run["external_environments"] == {}
    assert ("pydeseq2" in run["implementation"]["software"]) == (method == "deseq2")
    payload = json.loads((store / run["nodes"]["de"]["path"] / "manifest.json").read_text())
    params = payload["payload"]["parameters"]
    assert "external_environment" not in params
    assert ("pydeseq2" in params["implementation"]["software"]) == (method == "deseq2")


@pytest.mark.parametrize("method", ["edger_qlf", "limma_voom"])
def test_r_probe_receives_selected_method_and_executable(de_study, method, monkeypatch):
    spec, _ = de_study
    spec["tasks"][0]["parameters"]["config"].update(method=method, rscript="selected-R")
    seen = []

    def probe(method, *, rscript):
        seen.append((method, rscript))
        return {"method": method, "executable": rscript}

    monkeypatch.setattr(_r_runtime, "pseudobulk_backend_environment", probe)
    assert competition._distributions(spec) == set()
    assert competition._candidate_environments(spec) == {
        "de": {"method": method, "executable": "selected-R"}
    }
    assert seen == [(method, "selected-R")]


def _paired_competition(study, paired_q04):
    spec, store, _, _, reference = study
    counts, meta, config = paired_q04
    inputs = {}
    for name, table in [("counts", counts), ("metadata", meta)]:
        path = store.parent / f"{name}.json"
        write_table(path, table)
        inputs[name] = {
            "path": str(path),
            "kind": "table",
            "provenance": {"source": "synthetic pairs", "evidence_role": "engineering"},
        }
    # Freeze only. This fixture makes no claim of external truth for individual genes.
    write_table(
        reference,
        pd.DataFrame(
            dict(
                observation_id=counts.columns,
                sample_id="Post_vs_Pre",
                unit_id="all",
                reference_value=np.nan,
                reference_status="unavailable",
            )
        ),
    )
    spec["reference"]["contract"]["reference_kind"] = "unavailable"
    spec["question"].update(
        research_entry="R04", estimand="Paired log2 fold change", population="Synthetic pairs"
    )
    baseline, challenger = spec["candidates"]
    candidates = []
    for method in ["deseq2", "edger_qlf", "limma_voom"]:
        candidate = deepcopy(baseline if method == "deseq2" else challenger)
        candidate["id"] = method
        candidate["method"].update(method_id=method, quantity_id="log2fc", scale_id="log2")
        workflow = candidate["workflow"]
        workflow["research"]["entry"] = "R04"
        workflow["inputs"] = inputs
        workflow["tasks"][0].update(
            adapter="pseudobulk_de_from_counts",
            question_ids=["Q04"],
            inputs={key: {"input": key} for key in inputs},
            parameters={"config": {**config, "method": method}},
        )
        candidate["outputs"].update(
            values_port="table",
            identities_port="table",
            observation_key="gene",
            sample_key="contrast",
            unit_key="group",
            value_key="log2fc",
            single_component_id="log2fc",
        )
        candidates.append(candidate)
    spec["candidates"] = candidates
    return spec, store


def test_real_candidate_freeze_matches_run_and_node(
    study, paired_q04, q04_rscript, tmp_path, monkeypatch
):
    pytest.importorskip("pydeseq2")
    spec, store = _paired_competition(study, paired_q04)
    record = competition.run_method_candidates(spec, store)
    assert record["execution_status"] == "COMPLETED", record.get("error")
    assert record["scientific_validation"] == "NOT_EVALUATED"
    assert record["selection_status"] == "not_performed"
    frozen = record["frozen"]
    for method, candidate in record["candidates"].items():
        assert candidate["status"] == "COMPLETED", candidate["reason"]
        run = read_research_run(store, candidate["run"]["run_id"])
        table = read_task_output(store, run["run_id"], "measure", "table")
        assert table.method.eq(method).all() and table.n_samples_condition1.eq(8).all()
        software = frozen["candidate_implementations"][method]["software"]
        backend = frozen["candidate_external_environments"][method]
        assert backend == run["external_environments"]
        assert software == run["implementation"]["software"]
        node = store / run["nodes"]["measure"]["path"]
        params = json.loads((node / "manifest.json").read_text())["payload"]["parameters"]
        assert params["implementation"]["software"] == software
        if method == "deseq2":
            assert software["pydeseq2"] == version("pydeseq2")
            assert backend == {} and "external_environment" not in params
            continue
        assert "pydeseq2" not in software
        identity = backend["measure"]
        assert params["external_environment"] == identity
        assert identity["method"] == method
        assert identity["executable"] == str(Path(q04_rscript).resolve())
        for path, entry in [
            (Path(q04_rscript), identity["executable_record"]),
            (_r_runtime._SCRIPT, identity["script"]),
        ]:
            assert entry["sha256"] == hashlib.sha256(path.read_bytes()).hexdigest()
        for package in ["edgeR", "limma", "statmod"]:
            assert len(identity["packages"][package]["tree_sha256"]) == 64
        assert any(
            "edgeR" in path and len(entry["sha256"]) == 64
            for path, entry in identity["runtime_files"].items()
        )

    # Identical versions and an unchanged Python implementation cannot hide script drift.
    changed = tmp_path / _r_runtime._SCRIPT.name
    changed.write_bytes(_r_runtime._SCRIPT.read_bytes() + b"\n# changed\n")
    monkeypatch.setattr(_r_runtime, "_SCRIPT", changed)
    with pytest.raises(IntegrityError, match="Candidate backend changed after freeze: edger_qlf"):
        competition._recheck(record, store)
    assert competition.read_method_competition(store, record["competition_id"]) == record
