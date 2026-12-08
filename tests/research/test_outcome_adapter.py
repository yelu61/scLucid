"""Q17 consumes paired, provenance-bearing patient cohorts without promotion."""

import importlib.util
from copy import deepcopy
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from scLucid.research import get_catalog, plan_research, read_task_output, run_research
from scLucid.research.adapters import ADAPTERS
from scLucid.utils._table_io import read_table, write_table

MEASUREMENT = {
    "definition": "external fixed score v1",
    "origin": "external_fixed",
    "evaluation_role": "development",
}


def cohort_parameters():
    return dict(
        sample_key="sample",
        unit_key="patient",
        index_sample_key="index_sample",
        population_key="population",
        feature_specs=[{"name": "score", "value_col": "score", "population": "T"}],
        clinical_columns=["response", "age"],
        alignment="exact",
        index_definition="One prespecified baseline biopsy per patient",
        measurement=deepcopy(MEASUREMENT),
    )


def model_parameters():
    return dict(
        unit_key="patient",
        features=["score"],
        outcome={"kind": "continuous", "column": "response", "definition": "Synthetic trait"},
        covariates={"numeric": ["age"], "categorical": {}},
        feature_scales={"score": 1.0},
        min_units=5,
        min_events=1,
        missing_policy="complete_case",
        family_id="prespecified-score-v1",
        measurement_timing={
            "features": "known_at_index",
            "covariates": "known_at_index",
            "index_definition": cohort_parameters()["index_definition"],
            "outcome_window": "After baseline",
        },
        maxiter=200,
        tolerance=1e-7,
    )


def task(tid, adapter, inputs, parameters):
    return dict(
        id=tid,
        adapter=adapter,
        question_ids=["Q17"],
        inputs=inputs,
        parameters=parameters,
        review=dict(
            status="accepted_with_limits",
            evidence="Synthetic engineering fixture",
            limitations=["No scientific validation"],
            measurement=deepcopy(MEASUREMENT),
        ),
    )


@pytest.fixture
def declaration(tmp_path):
    rng = np.random.default_rng(4)
    n = 20
    x, age = rng.normal(size=(2, n))
    source = pd.DataFrame(
        {
            "patient": [f"p{i}" for i in range(n)],
            "sample": [f"s{i}" for i in range(n)],
            "population": "T",
            "score": x,
            "eligible": True,
            "n_cells": 25,
        }
    )
    clinical = pd.DataFrame(
        {
            "patient": source.patient,
            "index_sample": source["sample"],
            "response": 2 * x + 3 * age + rng.normal(size=n),
            "age": age,
        }
    )
    inputs = {}
    for name, value in [("features", source), ("clinical", clinical)]:
        path = tmp_path / f"{name}.json"
        write_table(path, value, index=False)
        inputs[name] = dict(
            path=str(path),
            kind="table",
            provenance={"source": "synthetic", "evidence_role": "engineering"},
        )
    return dict(
        schema_version="research-v0.2",
        catalog_version="rq-v2-draft",
        research=dict(
            entry="R08",
            question="Is baseline score associated with response?",
            intended_use="descriptive_association",
            alternatives=["Confounding"],
            unanswered=["Independent validation"],
            requires_malignancy=False,
        ),
        inputs=inputs,
        tasks=[
            task(
                "cohort",
                "outcome_cohort",
                {"table": {"input": "features"}, "clinical": {"input": "clinical"}},
                cohort_parameters(),
            ),
            task(
                "model",
                "outcome_association",
                {
                    "cohort": {"task": "cohort", "output": "cohort"},
                    "audit": {"task": "cohort", "output": "audit"},
                },
                model_parameters(),
            ),
        ],
    )


def test_q17_catalog_and_ports():
    assert set(get_catalog()["questions"]["Q17"]["adapters"]) == {
        "outcome_cohort",
        "program_outcome_cohort",
        "outcome_association",
    }
    assert "statsmodels" in ADAPTERS["outcome_association"].distributions


def test_real_cohort_model_handoff_reuses_and_retains_attributes(declaration, tmp_path):
    before = {k: open(v["path"], "rb").read() for k, v in declaration["inputs"].items()}
    store = tmp_path / "store"
    first = run_research(declaration, store_root=store)
    second = run_research(declaration, store_root=store)
    assert all(n["reused"] for n in second["nodes"].values())
    cohort = read_task_output(store, first["run_id"], "cohort", "cohort")
    assert cohort.attrs["measurement"] == MEASUREMENT
    table = read_task_output(store, first["run_id"], "model", "table")
    assert table.status.tolist() == ["ok"]
    assert table.n_units.tolist() == [20]
    assert first["implementation"]["software"]["statsmodels"]
    assert first["feedback"]["research_status"] == "REVIEW_REQUIRED"
    assert first["scientific_validation"] == "NOT_EVALUATED"
    assert before == {k: open(v["path"], "rb").read() for k, v in declaration["inputs"].items()}


@pytest.mark.parametrize(
    "change",
    [
        "no_review",
        "promote",
        "timing",
        "raw_cohort",
        "wrong_port",
        "cross_producer",
        "parameter_review",
        "missing_outcome",
        "missing_covariate",
    ],
)
def test_plan_blocks_unbound_or_promoted_outcomes(declaration, change):
    assert plan_research(declaration)["eligible"]
    model, cohort = declaration["tasks"][1], declaration["tasks"][0]
    if change == "no_review":
        del model["review"]["measurement"]
    elif change == "promote":
        model["review"]["measurement"]["evaluation_role"] = "independent_evaluation"
    elif change == "timing":
        model["parameters"]["measurement_timing"]["index_definition"] = "later visit"
    elif change == "raw_cohort":
        model["inputs"]["cohort"] = {"input": "clinical"}
    elif change == "wrong_port":
        model["inputs"]["cohort"]["output"] = "coverage"
    elif change == "cross_producer":
        other = deepcopy(cohort)
        other["id"] = "other"
        declaration["tasks"].append(other)
        model["inputs"]["audit"]["task"] = "other"
    elif change == "missing_outcome":
        cohort["parameters"]["clinical_columns"].remove("response")
    elif change == "missing_covariate":
        cohort["parameters"]["clinical_columns"].remove("age")
    else:
        cohort["parameters"]["measurement"]["definition"] = "different-score"
    plan = plan_research(declaration)
    assert not plan["eligible"], plan


def test_fixed_cohort_cannot_claim_frozen_program_provenance(declaration):
    for value in [
        declaration["tasks"][0]["parameters"],
        *[t["review"] for t in declaration["tasks"]],
    ]:
        value["measurement"]["origin"] = "frozen_discovery"
    assert not plan_research(declaration)["eligible"]


def test_model_specific_missingness_reaches_research_feedback(declaration, tmp_path):
    path = declaration["inputs"]["clinical"]["path"]
    clinical = read_table(path)
    clinical.loc[0, "age"] = np.nan
    write_table(path, clinical, index=False)
    run = run_research(declaration, store_root=tmp_path / "store")
    participants = run["tasks"]["model"]["summary"]["participants"]
    assert participants["excluded_rows"] == 1
    assert any(
        a["task_id"] == "model" and a.get("output") == "participants"
        for a in run["feedback"]["actions"]
    )


def program_declaration(tmp_path):
    location = Path(__file__).with_name("test_program_workflow.py")
    loader = importlib.util.spec_from_file_location("q17_program_fixture", location)
    module = importlib.util.module_from_spec(loader)
    loader.loader.exec_module(module)
    specification, _, _ = module.program_fixture(tmp_path)
    specification["tasks"] = specification["tasks"][:4]
    return specification


def append_program_cohort(specification, tmp_path, feature_column):
    measurement = deepcopy(specification["tasks"][-1]["review"]["measurement"])
    clinical = pd.DataFrame(
        {
            "patient_id": [f"p{i}" for i in range(2, 8)],
            "index_sample": [f"s{i}" for i in range(2, 8)],
            "response": [2.0, 8.0, 1.0, 3.0, 6.0, 4.0],
        }
    )
    path = tmp_path / "clinical.json"
    write_table(path, clinical, index=False)
    specification["inputs"]["clinical"] = dict(
        path=str(path),
        kind="table",
        provenance={"source": "synthetic", "evidence_role": "engineering"},
    )
    parameters = cohort_parameters()
    parameters.update(
        sample_key="sample_id",
        unit_key="patient_id",
        population_key=None,
        feature_specs=[{"name": "program", "value_col": feature_column, "population": None}],
        clinical_columns=["response"],
        measurement=measurement,
    )
    prepared = task(
        "cohort",
        "program_outcome_cohort",
        {
            "table": {"task": "measure", "output": "table"},
            "coverage": {"task": "measure", "output": "coverage"},
            "measurement_source": {"task": "measure", "output": "measurement"},
            "clinical": {"input": "clinical"},
        },
        parameters,
    )
    model = task(
        "model",
        "outcome_association",
        {
            "cohort": {"task": "cohort", "output": "cohort"},
            "audit": {"task": "cohort", "output": "audit"},
        },
        model_parameters(),
    )
    model["parameters"].update(
        unit_key="patient_id",
        features=["program"],
        feature_scales={"program": 0.1},
        covariates={"numeric": [], "categorical": {}},
    )
    for item in (prepared, model):
        item["review"]["measurement"] = deepcopy(measurement)
        item["review"]["malignancy"] = deepcopy(specification["tasks"][0]["review"]["malignancy"])
    specification["tasks"].extend([prepared, model])
    return specification


def test_real_frozen_program_handoff_preserves_actual_measurement_and_coverage(tmp_path):
    specification = program_declaration(tmp_path)
    store = tmp_path / "store"
    upstream = run_research(specification, store_root=store)
    source = read_task_output(store, upstream["run_id"], "measure", "table")
    column = next(c for c in source if c.startswith("usage::"))
    append_program_cohort(specification, tmp_path, column)
    run = run_research(specification, store_root=store)
    assert all(run["nodes"][tid]["reused"] for tid in ["discover", "freeze", "project", "measure"])
    cohort = read_task_output(store, run["run_id"], "cohort", "cohort")
    audit = read_task_output(store, run["run_id"], "model", "audit")
    assert cohort.attrs["source_measurement"] == source.attrs["measurement"]
    assert audit["cohort_preparation"]["source_measurement"] == source.attrs["measurement"]
    assert cohort.attrs["measurement"]["evaluation_role"] == "independent_evaluation"
    coverage = read_task_output(store, run["run_id"], "cohort", "coverage")
    assert len(coverage) == 6
    assert "source_definition_id" in coverage and "source_gene_coverage" in coverage
    result = read_task_output(store, run["run_id"], "model", "table")
    assert len(result) == 1 and result.scientific_validation.eq("NOT_EVALUATED").all()
    assert result.status.tolist() == ["ok"]
    assert result.n_units.tolist() == [6]


@pytest.mark.parametrize("change", ["external", "cross_producer", "wrong_port", "promote"])
def test_program_output_pairing_blocks_before_execution(tmp_path, change):
    specification = append_program_cohort(
        program_declaration(tmp_path), tmp_path, "usage::fixture:P1"
    )
    assert plan_research(specification)["eligible"]
    prepared = specification["tasks"][-2]
    if change == "external":
        prepared["inputs"]["coverage"] = {"input": "clinical"}
    elif change == "cross_producer":
        other = deepcopy(specification["tasks"][3])
        other["id"] = "measure2"
        specification["tasks"].append(other)
        prepared["inputs"]["coverage"]["task"] = "measure2"
    elif change == "wrong_port":
        prepared["inputs"]["coverage"]["output"] = "table"
    else:
        # All downstream declarations agree, but may not change the upstream role.
        for item in specification["tasks"][-2:]:
            item["review"]["measurement"]["evaluation_role"] = "development"
        prepared["parameters"]["measurement"]["evaluation_role"] = "development"
    assert not plan_research(specification)["eligible"]
