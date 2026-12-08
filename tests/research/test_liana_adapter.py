"""Q13 must retain real method provenance and complete per-sample evidence."""

from copy import deepcopy
from importlib.util import find_spec
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from scLucid.research import get_catalog, plan_research, read_task_output, run_research
from scLucid.research.adapters import ADAPTERS
from scLucid.utils._table_io import write_table


@pytest.fixture
def liana_study(tmp_path):
    obs = pd.DataFrame(
        {
            "sample": ["s1"] * 8 + ["s2"] * 8,
            "patient": ["p1"] * 16,
            "population": (["A"] * 4 + ["B"] * 4) * 2,
        },
        index=[f"c{i}" for i in range(16)],
    )
    values = np.array([[8.0, 2.0, 1.0, 1.0, 2.0]] * 4 + [[1.0, 1.0, 7.0, 3.0, 1.0]] * 4)
    data = ad.AnnData(
        sparse.csr_matrix(np.zeros((16, 5))),
        obs=obs,
        var=pd.DataFrame(index=["L1", "L2", "R1", "R2", "Noise"]),
    )
    data.layers["lognorm"] = sparse.csr_matrix(np.vstack([values, values]))
    data.write_h5ad(tmp_path / "data.h5ad")
    resource = pd.DataFrame({"ligand": ["L1_L2", "missing"], "receptor": ["R1_R2", "R1"]})
    samples = pd.DataFrame(
        {
            "sample_id": ["s1", "s2", "s3"],
            "unit_id": ["p1", "p1", "p2"],
            "status": ["observed", "observed", "missing"],
        }
    )
    write_table(tmp_path / "resource.json", resource, index=False)
    write_table(tmp_path / "samples.json", samples, index=False)
    parameters = {
        "method": "cellphonedb",
        "sample_key": "sample",
        "unit_key": "patient",
        "groupby": "population",
        "layer": "lognorm",
        "populations": ["A", "B"],
        "pairs": [{"source": "A", "target": "B"}],
        "expr_prop": 0.1,
        "min_cells": 3,
        "n_permutations": 9,
        "random_state": 17,
        "expression_provenance": {
            "definition": "Fixed engineered values",
            "normalization": "synthetic",
            "scale": "log1p",
            "species": "human",
            "gene_namespace": "symbol",
        },
        "resource_provenance": {
            "resource_id": "engineered",
            "version": "v1",
            "source": "synthetic",
            "species": "human",
            "gene_namespace": "symbol",
        },
    }
    spec = {
        "schema_version": "research-v0.2",
        "catalog_version": "rq-v2-draft",
        "research": {
            "entry": "R-custom",
            "question": "Which supplied LR candidates are evaluable in each sample?",
            "intended_use": "exploratory",
            "alternatives": ["RNA does not prove signaling"],
            "unanswered": ["Communication truth"],
            "requires_malignancy": False,
        },
        "inputs": {
            name: {
                "path": str(tmp_path / filename),
                "kind": kind,
                "provenance": {"source": "synthetic", "evidence_role": "engineering"},
            }
            for name, filename, kind in (
                ("data", "data.h5ad", "h5ad"),
                ("resource", "resource.json", "table"),
                ("samples", "samples.json", "table"),
            )
        },
        "tasks": [
            {
                "id": "lr",
                "adapter": "liana_interactions",
                "question_ids": ["Q13"],
                "inputs": {key: {"input": key} for key in ("data", "resource", "samples")},
                "parameters": parameters,
                "review": {
                    "status": "accepted_with_limits",
                    "evidence": "Synthetic resource contract",
                    "limitations": ["Expression candidates, not communication truth"],
                },
            }
        ],
    }
    return spec, tmp_path / "store"


def test_q13_catalog_declares_actual_liana_methods_and_full_ports():
    adapter = ADAPTERS["liana_interactions"]
    assert adapter.questions == ("Q13",)
    assert set(adapter.outputs) == {"table", "native", "samples", "units", "resource", "audit"}
    assert adapter.environment_probe is not None
    assert "liana" in adapter.distributions and not adapter.obs_only
    assert "liana_interactions" in get_catalog()["questions"]["Q13"]["adapters"]


def test_q13_plan_is_read_only_and_rejects_implicit_resource_scale(liana_study):
    spec, store = liana_study
    assert plan_research(spec, store)["eligible"]
    assert not store.exists()
    for field, value in (("n_permutations", 0), ("populations", []), ("expr_prop", True)):
        invalid = deepcopy(spec)
        invalid["tasks"][0]["parameters"][field] = value
        assert not plan_research(invalid, store)["eligible"]
    invalid = deepcopy(spec)
    invalid["tasks"][0]["parameters"]["expression_provenance"]["scale"] = "counts"
    assert not plan_research(invalid, store)["eligible"]


@pytest.mark.skipif(find_spec("liana") is None, reason="Optional LIANA backend not installed")
def test_real_q13_workflow_reuses_and_returns_missingness_feedback(liana_study):
    spec, store = liana_study
    sources = {key: Path(item["path"]).read_bytes() for key, item in spec["inputs"].items()}
    run = run_research(spec, store)
    assert run["execution_status"] == "COMPLETED"
    assert "lr" in run["external_environments"]
    table = read_task_output(store, run["run_id"], "lr", "table")
    assert len(table) == 6
    measured = table.loc[table.eligible]
    assert measured.score.tolist() == pytest.approx([2.5, 2.5])
    assert table.loc[~table.eligible, "score"].isna().all()
    assert run["feedback"]["research_status"] == "REVIEW_REQUIRED"
    assert run["feedback"]["actions"]
    for port in ADAPTERS["liana_interactions"].outputs:
        read_task_output(store, run["run_id"], "lr", port)
    repeated = run_research(spec, store)
    assert repeated["nodes"]["lr"]["reused"]
    assert all(
        Path(spec["inputs"][key]["path"]).read_bytes() == value for key, value in sources.items()
    )
    assert not list(store.rglob("*.h5ad"))
