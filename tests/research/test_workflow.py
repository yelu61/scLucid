"""Contracts for composed questions, evidence feedback and immutable revisions."""

import json
from copy import deepcopy

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from scLucid.research import get_catalog, plan_research, revise_research, run_research
from scLucid.research.store import IntegrityError


@pytest.fixture
def study(tmp_path):
    rows = []
    for unit in range(6):
        for visit in range(2):
            for cell in range(8):
                rows.append(
                    dict(
                        sample=f"s{unit}_{visit}",
                        patient=f"p{unit}",
                        condition=["before", "after"][visit],
                        population="A" if cell < 3 + visit else "B",
                        score=unit / 10 + visit * (unit + 1) / 4 + cell / 10,
                    )
                )
    obj = ad.AnnData(np.ones((len(rows), 2)), obs=pd.DataFrame(rows))
    obj.obs_names = [f"c{i}" for i in range(len(rows))]
    obj.var_names = ["G1", "G2"]
    obj.layers["counts"] = obj.X.copy()
    path = tmp_path / "cells.h5ad"
    obj.write_h5ad(path)
    review = dict(
        status="accepted_with_limits",
        evidence="Synthetic design v1",
        limitations=["Engineering fixture; no biological validation"],
        measurement=dict(
            definition="Fixture obs score formula v1",
            origin="external_fixed",
            evaluation_role="development",
        ),
    )
    spec = dict(
        schema_version="research-v0.2",
        catalog_version="rq-v2-draft",
        research=dict(
            entry="R04",
            question="Which changes accompany treatment?",
            intended_use="descriptive_association",
            alternatives=["Sampling"],
            unanswered=["Causality"],
            requires_malignancy=False,
        ),
        inputs=dict(
            cells=dict(
                path=str(path),
                kind="h5ad",
                provenance=dict(source="synthetic", evidence_role="engineering"),
            )
        ),
        tasks=[
            dict(
                id="features",
                adapter="population_features",
                question_ids=["Q03", "Q06"],
                inputs=dict(data=dict(input="cells")),
                review=deepcopy(review),
                parameters=dict(
                    sample_col="sample",
                    population_col="population",
                    score_keys=["score"],
                    metadata_cols=["patient", "condition"],
                    min_cells=2,
                    pseudocount=0.5,
                    denominator="all fixture cells",
                ),
            ),
            dict(
                id="effects",
                adapter="population_comparison",
                question_ids=["Q03", "Q06"],
                inputs=dict(table=dict(task="features", output="table")),
                review=deepcopy(review),
                parameters=dict(
                    sample_col="sample",
                    population_col="population",
                    score_keys=["score"],
                    condition_col="condition",
                    experimental_unit_col="patient",
                    pairing_col="patient",
                    method="paired_t",
                    contrasts=[["before", "after"]],
                    min_samples_per_condition=3,
                ),
            ),
        ],
    )
    return spec, tmp_path / "store", obj


def test_catalog_distinguishes_functions_from_supported_tasks():
    catalog = get_catalog()
    assert len(catalog["questions"]) == 18
    assert len(catalog["research_entries"]) == 9
    assert catalog["questions"]["Q16"]["adapters"] == []
    assert catalog["questions"]["Q03"]["adapters"]
    catalog["questions"]["Q03"]["adapters"].clear()
    assert get_catalog()["questions"]["Q03"]["adapters"]


def test_dag_runs_out_of_order_and_roundtrips_joint_family(study):
    spec, root, obj = study
    spec["tasks"].reverse()
    before = deepcopy(spec)
    plan = plan_research(spec, root)
    assert plan["eligible"] and plan["order"] == ["features", "effects"]
    assert not root.exists()
    first = run_research(spec, root)
    assert spec == before
    assert first["execution_status"] == "COMPLETED"
    assert first["scientific_validation"] == "NOT_EVALUATED"
    assert first["feedback"]["research_status"] == "REVIEW_REQUIRED"
    assert first["feedback"]["question"] == spec["research"]["question"]
    assert first["tasks"]["effects"]["question_ids"] == ["Q03", "Q06"]
    from scLucid.analysis import build_population_features, compare_population_features

    expected = compare_population_features(
        build_population_features(obj, **spec["tasks"][1]["parameters"]),
        **spec["tasks"][0]["parameters"],
    )
    actual = pd.read_json(
        root / first["tasks"]["effects"]["outputs"]["table"]["path"], orient="table"
    )
    pd.testing.assert_frame_equal(actual, expected)
    historical = (root / "runs" / first["run_id"] / "run.json").read_bytes()
    second = run_research(spec, root)
    assert all(n["reused"] for n in second["nodes"].values())
    assert historical == (root / "runs" / first["run_id"] / "run.json").read_bytes()
    assert not list(root.rglob("*.h5ad"))


@pytest.mark.parametrize(
    "fault", ["cycle", "unknown_output", "kind", "parameter", "review", "unknown_q"]
)
def test_invalid_plans_never_create_store(study, fault):
    spec, root, _ = study
    if fault == "cycle":
        spec["tasks"][0]["inputs"]["data"] = dict(task="effects", output="table")
    elif fault == "unknown_output":
        spec["tasks"][1]["inputs"]["table"]["output"] = "absent"
    elif fault == "kind":
        spec["inputs"]["cells"]["kind"] = "json"
    elif fault == "parameter":
        spec["tasks"][0]["parameters"]["misspelled"] = 3
    elif fault == "review":
        spec["tasks"][0]["review"]["status"] = "pending"
    else:
        spec["tasks"][0]["question_ids"] = ["Q16"]
    plan = plan_research(spec, root)
    assert not plan["eligible"]
    with pytest.raises(ValueError, match="Eligibility"):
        run_research(spec, root)
    assert not root.exists()


def test_revision_links_review_and_only_invalidates_changed_dependents(study):
    spec, root, _ = study
    first = run_research(spec, root)
    changed = deepcopy(spec)
    changed["tasks"][1]["parameters"]["min_samples_per_condition"] = 4
    revised = revise_research(
        root,
        first["run_id"],
        changed,
        rationale="Assess declared coverage sensitivity",
        decisions=["Retain original estimates; do not select by p-value"],
    )
    second = run_research(revised, root)
    assert second["parent_run"]["run_id"] == first["run_id"]
    assert second["revision"]["decisions"]
    assert second["nodes"]["features"]["reused"]
    assert not second["nodes"]["effects"]["reused"]
    parent_path = root / "runs" / first["run_id"] / "run.json"
    parent_path.write_text(parent_path.read_text() + " ")
    with pytest.raises(IntegrityError):
        revise_research(root, first["run_id"], spec, rationale="Revisit", decisions=["Review"])


def test_failed_runtime_retains_diagnostics_and_completed_nodes(study):
    spec, root, _ = study
    spec["tasks"][1]["parameters"]["condition_col"] = "missing"
    with pytest.raises((ValueError, KeyError)):
        run_research(spec, root)
    record = json.loads(next(root.glob("runs/*/run.json")).read_text())
    assert record["execution_status"] == "FAILED"
    assert "features" in record["nodes"]
    assert record["tasks"]["effects"]["status"] == "FAILED"
    assert record["scientific_validation"] == "NOT_EVALUATED"


def test_return_failed_optin_returns_exact_sealed_run_and_keeps_default_raising(study):
    from scLucid.research import read_research_run

    spec, root, _ = study
    spec["tasks"][1]["parameters"]["condition_col"] = "missing"
    record = run_research(spec, root, return_failed=True)
    assert record["execution_status"] == "FAILED"
    assert record == read_research_run(root, record["run_id"])
    assert record["tasks"]["features"]["status"] == "COMPLETED"
    assert record["tasks"]["effects"]["status"] == "FAILED"
    with pytest.raises((ValueError, KeyError)):
        run_research(spec, root)


@pytest.mark.parametrize("flag", [None, 0, 1, "yes"])
def test_return_failed_flag_is_explicit_boolean_before_any_execution(study, flag):
    spec, root, _ = study
    with pytest.raises(ValueError, match="return_failed"):
        run_research(spec, root, return_failed=flag)
    assert not root.exists()


def test_corrupt_output_cannot_be_reused(study):
    spec, root, _ = study
    first = run_research(spec, root)
    path = root / first["tasks"]["effects"]["outputs"]["table"]["path"]
    path.write_text("{}")
    with pytest.raises(IntegrityError):
        run_research(spec, root)


@pytest.mark.parametrize("unit", [None, "", " ", False])
def test_explicit_units_cannot_silently_fall_back_to_specimens(study, unit):
    spec, root, _ = study
    spec["tasks"][1]["parameters"]["experimental_unit_col"] = unit
    plan = plan_research(spec, root)
    assert not plan["eligible"]
    assert not root.exists()


def test_unknown_coverage_never_enters_score_inference():
    from scLucid.research.adapters import _score_comparison

    table = pd.DataFrame(
        dict(
            sample=[f"s{i}" for i in range(6)],
            patient=[f"p{i}" for i in range(6)],
            condition=["A"] * 3 + ["B"] * 3,
            score=range(6),
            eligible=pd.array([True, True, pd.NA, True, True, True], dtype="boolean"),
        )
    )
    with pytest.raises(ValueError, match="coverage"):
        _score_comparison(
            table,
            score_keys=["score"],
            sample_col="sample",
            condition_col="condition",
            experimental_unit_col="patient",
            contrasts=[["A", "B"]],
            method="welch",
            min_samples_per_condition=3,
        )


def test_fixed_measurement_definition_cannot_change_during_handoff(study):
    spec, root, _ = study
    spec["tasks"][1]["review"]["measurement"]["definition"] = "different biological feature"
    assert not plan_research(spec, root)["eligible"]
    assert not root.exists()


def test_duplicate_cell_ids_fail_before_counting_and_pin_input(study):
    from scLucid.research import ArtifactStore

    spec, root, obj = study
    obj.obs_names = ["duplicate"] * obj.n_obs
    obj.write_h5ad(spec["inputs"]["cells"]["path"])
    with pytest.raises(ValueError, match="unique cell"):
        run_research(spec, root)
    refs = ArtifactStore(root).inventory()
    assert len(refs) == 1 and not refs[0]["cleanup_candidate"]


@pytest.mark.parametrize("seed", [None, True, -1, 1.5])
def test_stochastic_adapters_require_a_recorded_integer_seed(seed):
    from scLucid.research.adapters import ADAPTERS

    with pytest.raises(ValueError, match="random_state"):
        ADAPTERS["covariation"].validate(
            dict(
                unit_col="patient",
                feature_cols=["a", "b"],
                feature_definition="v1",
                feature_scale="program_score",
                min_units=6,
                n_bootstrap=20,
                random_state=seed,
            )
        )
