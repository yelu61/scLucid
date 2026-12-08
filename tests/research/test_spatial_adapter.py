"""Q12 scheduling retains section units, explicit coordinates and result lineage."""

from copy import deepcopy

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from scLucid.research import (
    get_catalog,
    plan_research,
    read_research_run,
    read_task_output,
    run_research,
)
from scLucid.research.adapters import ADAPTERS


def parameters():
    return dict(
        features=["score"],
        section_key="section",
        sample_key="sample",
        unit_key="patient",
        spatial_key="xy",
        coordinate_unit="micrometre",
        graph={"method": "knn", "n_neigh": 2, "radius": None},
        mode="moran",
        n_permutations=19,
        random_state=7,
        alternative="two-sided",
        missing_policy="omit",
        min_observations=3,
        max_missing_fraction=0.25,
        feature_provenance={"score": "Synthetic fixed gradient v1"},
    )


def spec(path, params=None):
    return dict(
        schema_version="research-v0.2",
        catalog_version="rq-v2-draft",
        research=dict(
            entry="R06",
            question="Is a declared feature spatially structured within sections?",
            intended_use="exploratory",
            alternatives=["Sampling and spatial confounding"],
            unanswered=["Patient differences and mechanism"],
            requires_malignancy=False,
        ),
        inputs={
            "cells": dict(
                path=str(path),
                kind="h5ad",
                provenance={"source": "synthetic", "evidence_role": "engineering"},
            )
        },
        tasks=[
            dict(
                id="spatial",
                adapter="spatial_organization",
                question_ids=["Q12"],
                inputs={"data": {"input": "cells"}},
                parameters=params or parameters(),
                review={
                    "status": "accepted_with_limits",
                    "evidence": "Fixture design v1",
                    "limitations": ["Synthetic engineering only"],
                },
            )
        ],
    )


@pytest.fixture
def stored(tmp_path):
    data = ad.AnnData(
        np.ones((16, 5)),
        obs=pd.DataFrame(
            {
                "section": ["same"] * 8 + ["other"] * 8,
                "sample": ["s"] * 16,
                "patient": ["p"] * 16,
                "score": list(range(8)) * 2,
            },
            index=[f"c{i}" for i in range(16)],
        ),
    )
    data.layers["counts"] = data.X.copy()
    data.raw = data.copy()
    data.obsm["xy"] = np.tile(np.column_stack([np.arange(8), np.zeros(8)]), (2, 1))
    path = tmp_path / "cells.h5ad"
    data.write_h5ad(path)
    return path


def test_q12_catalog_declares_bounded_execution_and_metadata_access():
    entry = get_catalog()["questions"]["Q12"]
    assert entry["adapters"] == ["spatial_organization"]
    assert entry["scientific_validation"] == "NOT_EVALUATED"
    adapter = ADAPTERS["spatial_organization"]
    assert adapter.obs_only
    assert adapter.obsm_parameters == ("spatial_key",)
    assert "scikit-learn" in adapter.distributions
    assert set(adapter.outputs) == {"table", "sections", "units", "edges", "audit"}


@pytest.mark.parametrize(
    "key,value",
    [
        ("n_permutations", True),
        ("features", ["score", "score"]),
        ("spatial_key", ""),
        ("spatial_key", "/X"),
        ("graph", {"method": "knn", "n_neigh": 0, "radius": None}),
        ("feature_provenance", {}),
        ("coordinate_unit", ""),
        ("missing_policy", "impute"),
    ],
)
def test_bad_declared_contract_is_blocked_at_plan(stored, key, value):
    params = parameters()
    params[key] = value
    assert not plan_research(spec(stored, params))["eligible"]


def test_real_adapter_never_loads_expression_and_reuses_outputs(stored, tmp_path, monkeypatch):
    before = stored.read_bytes()
    declaration = spec(stored)
    original = deepcopy(declaration)
    monkeypatch.setattr(ad, "read_h5ad", lambda *a, **k: pytest.fail("Q12 loaded complete AnnData"))
    store = tmp_path / "store"
    first = run_research(declaration, store_root=store)
    second = run_research(declaration, store_root=store)
    assert first["execution_status"] == "COMPLETED", first.get("error")
    assert first["implementation"]["software"]["scikit-learn"]
    assert second["nodes"]["spatial"]["reused"]
    assert stored.read_bytes() == before and declaration == original
    assert not list(store.rglob("*.h5ad"))
    outputs = {
        port: read_task_output(store, first["run_id"], "spatial", port)
        for port in ADAPTERS["spatial_organization"].outputs
    }
    assert len(outputs["table"]) == 2
    assert len(outputs["units"]) == 1
    assert not outputs["table"].valid_for_publication_inference.any()
    assert first["feedback"]["research_status"] == "REVIEW_REQUIRED"


def test_selected_coordinate_key_is_required_without_fallback(stored, tmp_path):
    params = parameters()
    params["spatial_key"] = "missing"
    store = tmp_path / "store"
    with pytest.raises(KeyError, match="missing"):
        run_research(spec(stored, params), store_root=store)
    run_id = next((store / "runs").iterdir()).name
    run = read_research_run(store, run_id)
    assert run["execution_status"] == "FAILED"
    assert "missing" in run["error"]["message"]
    assert not run["tasks"]["spatial"].get("outputs")
