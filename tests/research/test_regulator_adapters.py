"""Q08 preserves bound profile inputs before real regulator computation."""

from copy import deepcopy
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from scLucid.research import plan_research, read_task_output, revise_research, run_research
from scLucid.research.adapters import ADAPTERS
from scLucid.research.annotations import write_annotations
from scLucid.research.store import IntegrityError, file_record
from scLucid.utils._table_io import read_table, write_table


def test_regulator_adapters_register_typed_ports():
    profile = ADAPTERS["regulator_profiles"]
    activity = ADAPTERS["regulator_activity"]
    assert profile.questions == activity.questions == ("Q08",)
    assert profile.outputs == {
        "profiles": "table",
        "observations": "table",
        "genes": "table",
        "audit": "json",
    }
    assert activity.inputs == {**profile.outputs, "resource": "table"}
    assert set(activity.outputs) == {
        "table",
        "sample_table",
        "observations",
        "regulators",
        "resource",
        "audit",
    }
    assert activity.environment_probe is not None
    assert "decoupler" in activity.distributions


def binding_task():
    return {
        "id": "activity",
        "adapter": "regulator_activity",
        "inputs": {
            **{
                port: {"task": "profiles", "output": port}
                for port in ("profiles", "observations", "genes", "audit")
            },
            "resource": {"input": "network"},
        },
    }


@pytest.mark.parametrize("fault", ["other_parent", "external", "wrong_port", "wrong_adapter"])
def test_activity_rejects_mixed_profile_handoffs(fault):
    from scLucid.research.regulator_adapters import validate_regulator_bindings

    task = binding_task()
    tasks = {
        "profiles": {"adapter": "regulator_profiles"},
        "other": {"adapter": "regulator_profiles"},
    }
    if fault == "other_parent":
        task["inputs"]["genes"]["task"] = "other"
    elif fault == "external":
        task["inputs"]["audit"] = {"input": "audit"}
    elif fault == "wrong_port":
        task["inputs"]["observations"]["output"] = "profiles"
    else:
        tasks["profiles"]["adapter"] = "sample_summary"
    with pytest.raises(ValueError, match="regulator_profiles"):
        validate_regulator_bindings(task, tasks)


def test_activity_accepts_exact_profile_handoff_without_mutation():
    from scLucid.research.regulator_adapters import validate_regulator_bindings

    task = binding_task()
    original = deepcopy(task)
    validate_regulator_bindings(task, {"profiles": {"adapter": "regulator_profiles"}})
    assert task == original


@pytest.fixture
def study(tmp_path):
    obs = pd.DataFrame(
        [(f"s{i}", f"u{i}", pop) for i in range(3) for pop in ("A", "B") for _ in range(3)],
        columns=["sample", "patient", "state"],
        index=[f"cell_{i}" for i in range(18)],
    )
    expression = np.random.default_rng(4).uniform(0.1, 4, (18, 10))
    expression[:, -1] = 0
    data = ad.AnnData(
        np.full_like(expression, 99), obs=obs, var=pd.DataFrame(index=[f"g{i}" for i in range(10)])
    )
    data.layers["log1p"] = expression
    data.write_h5ad(tmp_path / "cells.h5ad")
    roster = pd.DataFrame(
        [(f"s{i}", f"u{i}", "observed") for i in range(3)]
        + [("missing", "u3", "missing"), ("empty", "u4", "observed")],
        columns=["sample_id", "unit_id", "status"],
    )
    write_table(tmp_path / "samples.json", roster, index=False)
    resource = pd.DataFrame(
        [
            ("T1", "g0", 1.0),
            ("T1", "g1", -1.0),
            ("T1", "g2", 0.5),
            ("T2", "g1", 1.0),
            ("T2", "g3", -1.0),
            ("T2", "g4", 2.0),
            ("LOW", "g5", 1.0),
            ("LOW", "not_measured", -1.0),
        ],
        columns=["source", "target", "weight"],
    )
    write_table(tmp_path / "network.json", resource, index=False)
    review = dict(
        status="accepted_with_limits",
        evidence="Frozen engineering fixture",
        limitations=["No biological accuracy or causal regulation"],
    )
    spec = dict(
        schema_version="research-v0.2",
        catalog_version="rq-v2-draft",
        research=dict(
            entry="R05",
            question="Which fixed-prior activities differ by state?",
            intended_use="exploratory",
            alternatives=["Shared targets and coverage"],
            unanswered=["Causal regulation"],
            requires_malignancy=False,
        ),
        inputs={
            name: dict(
                path=str(tmp_path / filename),
                kind=kind,
                provenance=dict(source="synthetic", evidence_role="engineering"),
            )
            for name, filename, kind in [
                ("cells", "cells.h5ad", "h5ad"),
                ("samples", "samples.json", "table"),
                ("network", "network.json", "table"),
            ]
        },
        tasks=[
            dict(
                id="profiles",
                adapter="regulator_profiles",
                question_ids=["Q08"],
                inputs=dict(data=dict(input="cells"), samples=dict(input="samples")),
                parameters=dict(
                    sample_key="sample",
                    unit_key="patient",
                    groupby="state",
                    populations=["A", "B"],
                    layer="log1p",
                    min_cells=2,
                    expression_provenance=dict(
                        definition="fixed test expression",
                        normalization="synthetic already normalized",
                        scale="log1p",
                        species="human",
                        gene_namespace="synthetic",
                    ),
                    population_provenance=dict(
                        definition="prespecified states",
                        method="manual",
                        version="1",
                        source="fixture",
                        origin="external_fixed",
                    ),
                ),
                review=deepcopy(review),
            ),
            dict(
                **binding_task(),
                question_ids=["Q08"],
                parameters=dict(
                    method="ulm",
                    min_targets=2,
                    resource_provenance=dict(
                        resource_id="synthetic",
                        version="1",
                        source="fixed fixture",
                        species="human",
                        gene_namespace="synthetic",
                    ),
                ),
                review=deepcopy(review),
            ),
        ],
    )
    return spec, tmp_path / "store", data


def test_plan_is_read_only_and_checks_dependency_order(study, monkeypatch):
    spec, store, _ = study
    spec["tasks"].reverse()

    def forbidden(*args, **kwargs):
        pytest.fail("planning must not import/probe the external backend")

    monkeypatch.setattr("scLucid.research.regulator_adapters._environment", forbidden)
    plan = plan_research(spec, store)
    assert plan["eligible"], plan
    assert plan["order"] == ["profiles", "activity"]
    assert not store.exists()


@pytest.mark.parametrize("port", ["profiles", "observations", "genes", "audit"])
def test_planner_rejects_cross_producer_ports(study, port):
    spec, store, _ = study
    other = deepcopy(spec["tasks"][0])
    other["id"] = "other"
    spec["tasks"].append(other)
    spec["tasks"][1]["inputs"][port]["task"] = "other"
    plan = plan_research(spec, store)
    assert not plan["eligible"]
    assert any("regulator_profiles" in c.get("detail", "") for c in plan["checks"])
    assert not store.exists()


@pytest.mark.parametrize(
    "task_index,field,value",
    [
        (0, "layer", None),
        (0, "min_cells", 0),
        (0, "populations", ["A", "A"]),
        (1, "method", "auto"),
        (1, "min_targets", True),
        (1, "resource_provenance", {}),
    ],
)
def test_bad_scientific_parameters_block_before_execution(study, task_index, field, value):
    spec, store, _ = study
    spec["tasks"][task_index]["parameters"][field] = value
    assert not plan_research(spec, store)["eligible"]
    assert not store.exists()


def test_real_activity_roundtrip_reuse_and_predeclared_threshold_revision(study):
    spec, store, _ = study
    revised = deepcopy(spec)
    revised["tasks"][1]["parameters"]["min_targets"] = 3
    before = {name: file_record(value["path"]) for name, value in spec["inputs"].items()}
    first = run_research(spec, store)
    assert first["execution_status"] == "COMPLETED", first
    assert first["feedback"]["research_status"] == "REVIEW_REQUIRED"
    assert first["feedback"]["actions"]
    saved = {
        port: read_task_output(store, first["run_id"], "activity", port)
        for port in ADAPTERS["regulator_activity"].outputs
    }
    for port in ADAPTERS["regulator_profiles"].outputs:
        read_task_output(store, first["run_id"], "profiles", port)
    assert len(saved["table"]) == 30 and len(saved["observations"]) == 10
    assert saved["table"].query("regulator_id == 'LOW'").activity.isna().all()
    assert saved["table"].query("sample_id in ['missing', 'empty']").activity.isna().all()
    second = run_research(spec, store)
    assert all(node["reused"] for node in second["nodes"].values())
    declaration = revise_research(
        store,
        first["run_id"],
        revised,
        rationale="Predeclared target coverage sensitivity",
        decisions=["Keep original results and common profiles"],
    )
    third = run_research(declaration, store)
    assert third["execution_status"] == "COMPLETED", third
    assert third["nodes"]["profiles"]["reused"]
    assert not third["nodes"]["activity"]["reused"]
    assert all(file_record(spec["inputs"][key]["path"]) == item for key, item in before.items())
    assert not list(store.rglob("*.h5ad"))


def overlay(spec, data, path, *, source=None, reverse=False):
    values = data.obs.state.map({"A": "B", "B": "A"}) if reverse else data.obs.state
    frame = pd.DataFrame({"cell_id": data.obs_names, "reviewed_state": list(values)})
    write_annotations(
        path,
        frame,
        source=source or file_record(spec["inputs"]["cells"]["path"]),
        cells=data.obs_names,
    )
    spec["inputs"]["review"] = dict(
        path=str(path),
        kind="cell_annotations",
        provenance=dict(source="fixed reviewed labels", evidence_role="engineering"),
    )
    task = spec["tasks"][0]
    task["inputs"]["annotations"] = {"input": "review"}
    task["parameters"].update(groupby="reviewed_state", annotation_columns=["reviewed_state"])


def test_source_bound_annotation_revision_invalidates_profiles_and_activity(study):
    spec, store, data = study
    overlay(spec, data, store.parent / "review.json")
    first = run_research(spec, store)
    assert first["execution_status"] == "COMPLETED", first
    original = Path(store / "runs" / first["run_id"] / "run.json").read_bytes()
    revised = deepcopy(spec)
    overlay(revised, data, store.parent / "review2.json", reverse=True)
    declaration = revise_research(
        store,
        first["run_id"],
        revised,
        rationale="Prespecified state label reversal test",
        decisions=["Rerun all label-dependent computations"],
    )
    second = run_research(declaration, store)
    assert second["execution_status"] == "COMPLETED", second
    assert not any(node["reused"] for node in second["nodes"].values())
    a = read_task_output(store, first["run_id"], "activity", "table")
    b = read_task_output(store, second["run_id"], "activity", "table")
    for sample in ("s0", "s1", "s2"):
        left = a.query("sample_id == @sample and population_id == 'A'").sort_values("regulator_id")
        right = b.query("sample_id == @sample and population_id == 'B'").sort_values("regulator_id")
        np.testing.assert_allclose(left.activity, right.activity, equal_nan=True)
    assert Path(store / "runs" / first["run_id"] / "run.json").read_bytes() == original


def test_other_expression_source_cannot_lend_reviewed_states(study):
    spec, store, data = study
    altered = data.copy()
    altered.layers["log1p"] = altered.layers["log1p"] + 1
    other_path = store.parent / "other.h5ad"
    altered.write_h5ad(other_path)
    overlay(spec, data, store.parent / "review.json", source=file_record(other_path))
    with pytest.raises(IntegrityError):
        run_research(spec, store)


def test_source_provenance_change_invalidates_descendants(study):
    spec, store, _ = study
    first = run_research(spec, store)
    assert first["execution_status"] == "COMPLETED", first
    changed = deepcopy(spec)
    changed["tasks"][0]["parameters"]["population_provenance"]["version"] = "2"
    second = run_research(changed, store)
    assert second["execution_status"] == "COMPLETED", second
    assert not any(node["reused"] for node in second["nodes"].values())


def test_prior_revision_reuses_expression_profiles_but_recomputes_activity(study):
    spec, store, _ = study
    first = run_research(spec, store)
    assert first["execution_status"] == "COMPLETED", first
    revised = deepcopy(spec)
    original = file_record(spec["inputs"]["network"]["path"])
    resource = read_table(spec["inputs"]["network"]["path"])
    resource.loc[0, "weight"] *= -1
    replacement = store.parent / "revised_network.json"
    write_table(replacement, resource, index=False)
    revised["inputs"]["network"]["path"] = str(replacement)
    revised["tasks"][1]["parameters"]["resource_provenance"]["version"] = "2"
    second = run_research(revised, store)
    assert second["execution_status"] == "COMPLETED", second
    assert second["nodes"]["profiles"]["reused"]
    assert not second["nodes"]["activity"]["reused"]
    a = read_task_output(store, first["run_id"], "activity", "audit")
    b = read_task_output(store, second["run_id"], "activity", "audit")
    assert a["upstream_profile_id"] == b["upstream_profile_id"]
    assert a["resource_sha256"] != b["resource_sha256"]
    assert file_record(spec["inputs"]["network"]["path"]) == original


def test_wide_activity_cannot_treat_repeated_specimens_as_independent_units(study):
    from scLucid.analysis.scoring import compare_sample_scores

    spec, store, _ = study
    run = run_research(spec, store)
    assert run["execution_status"] == "COMPLETED", run
    table = read_task_output(store, run["run_id"], "activity", "sample_table")
    regulators = read_task_output(store, run["run_id"], "activity", "regulators")
    repeated = table.loc[table.sample_id.eq("s0")].copy()
    repeated["observation_id"] += "_second_specimen"
    repeated["sample_id"] = "second_specimen"
    complete = pd.concat([table, repeated], ignore_index=True)
    with pytest.raises(ValueError, match="Repeated experimental units"):
        compare_sample_scores(
            complete,
            score_keys=regulators.score_column.tolist(),
            sample_col="observation_id",
            condition_col="population_id",
            contrasts=[("A", "B")],
            experimental_unit_col="unit_id",
            pairing_col="unit_id",
            method="paired_t",
            min_samples_per_condition=2,
        )
