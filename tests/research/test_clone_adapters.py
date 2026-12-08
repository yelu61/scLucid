"""Measured-clone summaries and comparisons retain reviewed, unit-local identities."""

from copy import deepcopy
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from scLucid.research import (
    get_catalog,
    plan_research,
    read_task_output,
    revise_research,
    run_research,
)
from scLucid.research.adapters import ADAPTERS
from scLucid.research.annotations import write_annotations
from scLucid.research.store import IntegrityError, file_record
from scLucid.utils._table_io import write_table


@pytest.fixture
def clone_study(tmp_path):
    rows = []
    for sample, unit, clone, state, n in [
        ("s1", "p1", "C1", "A", 3),
        ("s1", "p1", "C1", "B", 1),
        ("s1", "p1", "C2", "A", 1),
        ("s1", "p1", "C2", "B", 3),
        ("s2", "p1", "C1", "B", 4),
        ("s2", "p1", "C2", "B", 4),
        ("s3", "p2", "C1", "A", 4),
        ("s3", "p2", "C2", "B", 4),
    ]:
        rows.extend(
            [
                dict(
                    sample=sample,
                    patient=unit,
                    clone=clone,
                    state=state,
                    clone_status="accepted",
                    state_status="accepted",
                )
            ]
            * n
        )
    rows.extend(
        [
            dict(
                sample="s1",
                patient="p1",
                clone="uncertain_candidate",
                state="A",
                clone_status="uncertain",
                state_status="accepted",
            ),
            dict(
                sample="s1",
                patient="p1",
                clone="C1",
                state="Pending",
                clone_status="accepted",
                state_status="uncertain",
            ),
        ]
    )
    obs = pd.DataFrame(rows, index=[f"cell_{i}" for i in range(len(rows))])
    obs["clone_evidence"] = "Synthetic barcode assignment review"
    obs["state_evidence"] = "Synthetic state review"
    data = ad.AnnData(np.arange(len(rows) * 2).reshape(-1, 2), obs=obs)
    data.write_h5ad(tmp_path / "cells.h5ad")
    roster = pd.DataFrame(
        [
            ("s1", "p1", "baseline", "observed"),
            ("s2", "p1", "later", "observed"),
            ("s3", "p2", "baseline", "observed"),
            ("s4", "p1", "missing_visit", "missing"),
            ("s5", "p2", "later", "observed"),
        ],
        columns=["sample_id", "unit_id", "visit_id", "status"],
    )
    clones = pd.DataFrame(
        [
            ("p1", "C1"),
            ("p1", "C2"),
            ("p1", "C3"),
            ("p2", "C1"),
            ("p2", "C2"),
        ],
        columns=["unit_id", "clone_id"],
    )
    write_table(tmp_path / "samples.json", roster, index=False)
    write_table(tmp_path / "clones.json", clones, index=False)
    params = dict(
        sample_key="sample",
        unit_key="patient",
        clone_key="clone",
        clone_status_key="clone_status",
        clone_evidence_key="clone_evidence",
        state_key="state",
        state_status_key="state_status",
        state_evidence_key="state_evidence",
        states=["A", "B", "C"],
        min_clone_cells=2,
        min_joint_cells=4,
        clone_provenance=dict(
            definition="frozen synthetic clone identity v1",
            method="synthetic barcode",
            version="1",
            source="engineered source",
            evidence_type="lineage_barcode",
            namespace="unit_local",
            cross_sample_identity="Prespecified stable barcodes within each patient across samples",
        ),
        state_provenance=dict(
            definition="frozen synthetic categorical states v1",
            method="review",
            version="1",
            source="engineered source",
            origin="external_fixed",
        ),
    )
    review = dict(
        status="accepted_with_limits",
        evidence="Synthetic engineering design",
        limitations=["No biological accuracy or patient inference"],
    )
    spec = dict(
        schema_version="research-v0.2",
        catalog_version="rq-v2-draft",
        research=dict(
            entry="R05",
            question="How are measured clone labels associated with reviewed states?",
            intended_use="exploratory",
            alternatives=["Sampling and uncertain labels"],
            unanswered=["Biological selection and ancestry"],
            requires_malignancy=False,
        ),
        inputs={
            name: dict(
                path=str(tmp_path / file),
                kind=kind,
                provenance=dict(source="synthetic", evidence_role="engineering"),
            )
            for name, file, kind in [
                ("cells", "cells.h5ad", "h5ad"),
                ("samples", "samples.json", "table"),
                ("clones", "clones.json", "table"),
            ]
        },
        tasks=[
            dict(
                id="summary",
                adapter="clone_state_summary",
                question_ids=["Q10"],
                inputs=dict(
                    data=dict(input="cells"),
                    samples=dict(input="samples"),
                    clone_inventory=dict(input="clones"),
                ),
                parameters=params,
                review=deepcopy(review),
            ),
            dict(
                id="compare",
                adapter="clone_state_comparison",
                question_ids=["Q10"],
                inputs={
                    port: dict(task="summary", output=port)
                    for port in ("table", "samples", "audit")
                },
                parameters=dict(
                    contrasts=[
                        dict(contrast_id="p1", sample_from="s1", sample_to="s2"),
                        dict(contrast_id="missing", sample_from="s2", sample_to="s4"),
                        dict(contrast_id="empty", sample_from="s3", sample_to="s5"),
                    ],
                    contrast_provenance=dict(
                        definition="prespecified sample contrasts",
                        source="synthetic study design",
                        rationale="Retain missingness",
                    ),
                ),
                review=deepcopy(review),
            ),
        ],
    )
    return spec, tmp_path / "store", data


def test_q10_catalog_registers_metadata_summary_and_bound_comparison():
    summary, comparison = ADAPTERS["clone_state_summary"], ADAPTERS["clone_state_comparison"]
    assert summary.questions == comparison.questions == ("Q10",)
    assert summary.obs_only and not summary.requires_malignancy
    assert summary.inputs == {"data": "h5ad", "samples": "table", "clone_inventory": "table"}
    assert set(summary.outputs) == {"table", "samples", "association", "cells", "clones", "audit"}
    assert set(comparison.outputs) == {"table", "clones", "contrasts", "audit"}
    assert set(get_catalog()["questions"]["Q10"]["adapters"]) == {
        "clone_state_summary",
        "clone_state_comparison",
    }


def test_q10_plan_is_read_only_and_keeps_summary_comparison_dependency(clone_study):
    spec, store, _ = clone_study
    spec["tasks"].reverse()
    plan = plan_research(spec, store)
    assert plan["eligible"] and plan["order"] == ["summary", "compare"]
    assert not store.exists()


@pytest.mark.parametrize("parameters", [None, [], "invalid"])
def test_invalid_summary_parameter_shapes_return_blocked_plan(clone_study, parameters):
    spec, store, _ = clone_study
    spec["tasks"] = spec["tasks"][:1]
    spec["tasks"][0]["parameters"] = parameters
    assert not plan_research(spec, store)["eligible"]
    assert not store.exists()


@pytest.mark.parametrize("problem", ["external", "mixed", "wrong_port", "wrong_producer"])
def test_q10_comparison_requires_one_exact_summary_producer(clone_study, problem):
    spec, store, _ = clone_study
    comparison = spec["tasks"][1]
    if problem == "external":
        comparison["inputs"]["table"] = {"input": "samples"}
    elif problem == "wrong_port":
        comparison["inputs"]["table"] = {"task": "summary", "output": "association"}
    else:
        second = deepcopy(spec["tasks"][0])
        second["id"] = "other"
        spec["tasks"].append(second)
        comparison["inputs"]["audit"] = {"task": "other", "output": "audit"}
        if problem == "wrong_producer":
            # Valid table/audit ports from a different task kind must not masquerade as Q10.
            second.update(
                adapter="identity_review",
                question_ids=["Q01"],
                inputs={"data": {"input": "cells"}, "review": {"input": "samples"}},
                parameters=dict(sample_key="sample", cluster_key="clone", key_added="reviewed"),
            )
            comparison["inputs"] = {
                "table": {"task": "other", "output": "review"},
                "samples": {"task": "other", "output": "review"},
                "audit": {"task": "other", "output": "audit"},
            }
    assert not plan_research(spec, store)["eligible"]
    assert not store.exists()


@pytest.mark.parametrize(
    "selector",
    [
        "clone_key",
        "clone_status_key",
        "clone_evidence_key",
        "state_key",
        "state_status_key",
        "state_evidence_key",
    ],
)
def test_partial_annotation_trio_cannot_borrow_existing_acceptance(clone_study, selector):
    spec, store, _ = clone_study
    spec["tasks"] = spec["tasks"][:1]
    task = spec["tasks"][0]
    # Contract is checked before resolving this intentionally external wrong-kind binding.
    task["inputs"]["annotations"] = {"input": "samples"}
    task["parameters"]["annotation_columns"] = [task["parameters"][selector]]
    plan = plan_research(spec, store)
    assert not plan["eligible"]
    assert any("trio" in item.get("detail", "") for item in plan["checks"])
    assert not store.exists()


def test_actual_q10_reads_only_obs_reuses_and_retains_missingness(clone_study, monkeypatch):
    spec, store, _ = clone_study
    before = {name: Path(value["path"]).read_bytes() for name, value in spec["inputs"].items()}

    def forbidden(*args, **kwargs):
        pytest.fail("Q10 must not load the expression payload")

    monkeypatch.setattr("scLucid.research.workflow.ad.read_h5ad", forbidden)
    first = run_research(spec, store)
    assert first["execution_status"] == "COMPLETED"
    assert first["feedback"]["research_status"] == "REVIEW_REQUIRED"
    assert first["feedback"]["actions"]
    for task_id, task in first["tasks"].items():
        for port in task["outputs"]:
            read_task_output(store, first["run_id"], task_id, port)
    table = read_task_output(store, first["run_id"], "summary", "table")
    assert len(table) == 39
    subset = table.query("sample_id == 's1' and clone_id == 'C1'").set_index("state_id")
    assert subset.n_cells.eq(10).all() and subset.n_clone_cells.eq(5).all()
    assert subset.n_clone_joint_cells.eq(4).all() and subset.n_clone_unknown_state.eq(1).all()
    assert subset.assigned_clone_fraction.eq(0.5).all()
    assert subset.state_given_clone.to_dict() == {"A": 0.75, "B": 0.25, "C": 0.0}
    missing = table.query("sample_id == 's4'")
    assert missing.n_cells.isna().all() and missing.state_given_clone.isna().all()
    absent = table.query("sample_id == 's1' and clone_id == 'C3'")
    assert absent.assigned_clone_fraction.eq(0).all() and absent.state_given_clone.isna().all()
    second = run_research(spec, store)
    assert all(node["reused"] for node in second["nodes"].values())
    revised = deepcopy(spec)
    revised["tasks"][1]["parameters"]["contrasts"][0]["sample_to"] = "s4"
    declaration = revise_research(
        store,
        first["run_id"],
        revised,
        rationale="Prespecified missing endpoint sensitivity",
        decisions=["Preserve all original runs"],
    )
    third = run_research(declaration, store)
    assert third["nodes"]["summary"]["reused"] and not third["nodes"]["compare"]["reused"]
    assert all(
        Path(spec["inputs"][name]["path"]).read_bytes() == content
        for name, content in before.items()
    )
    assert not list(store.rglob("*.h5ad"))


def _bound_clone_overlay(spec, data, path, *, source=None):
    columns = ["reviewed_clone", "reviewed_clone_status", "reviewed_clone_evidence"]
    table = data.obs[["clone", "clone_status", "clone_evidence"]].copy()
    table.columns = columns
    table.insert(0, "cell_id", data.obs_names)
    write_annotations(
        path,
        table.reset_index(drop=True),
        source=file_record(spec["inputs"]["cells"]["path"]) if source is None else source,
        cells=data.obs_names,
    )
    spec["inputs"]["reviewed_clones"] = dict(
        path=str(path),
        kind="cell_annotations",
        provenance=dict(
            source="Synthetic barcode assignment review", evidence_role="review declaration"
        ),
    )
    task = spec["tasks"][0]
    task["inputs"]["annotations"] = {"input": "reviewed_clones"}
    task["parameters"].update(
        clone_key=columns[0],
        clone_status_key=columns[1],
        clone_evidence_key=columns[2],
        annotation_columns=columns,
    )


def test_bound_clone_review_trio_preserves_original_states_and_revision_lineage(clone_study):
    spec, store, data = clone_study
    _bound_clone_overlay(spec, data, store.parent / "reviewed_clones.json")
    assert plan_research(spec, store)["eligible"]
    first = run_research(spec, store)
    baseline = read_task_output(store, first["run_id"], "summary", "table")
    before = baseline.query("sample_id == 's1' and clone_id == 'C1'")
    assert before.n_clone_cells.eq(5).all()
    original_run = (store / "runs" / first["run_id"] / "run.json").read_bytes()
    updated = deepcopy(spec)
    revised_data = data.copy()
    revised_data.obs.loc["cell_0", "clone"] = "C2"
    _bound_clone_overlay(updated, revised_data, store.parent / "reviewed_clones_revised.json")
    declaration = revise_research(
        store,
        first["run_id"],
        updated,
        rationale="New explicit barcode assignment review",
        decisions=["Preserve original clone review and state definition"],
    )
    second = run_research(declaration, store)
    assert all(not node["reused"] for node in second["nodes"].values())
    after = read_task_output(store, second["run_id"], "summary", "table")
    assert after.query("sample_id == 's1' and clone_id == 'C1'").n_clone_cells.eq(4).all()
    pd.testing.assert_frame_equal(
        baseline, read_task_output(store, first["run_id"], "summary", "table")
    )
    assert original_run == (store / "runs" / first["run_id"] / "run.json").read_bytes()
    assert not list(store.rglob("*.h5ad"))


def test_bound_clone_labels_from_different_h5ad_cannot_be_used(clone_study):
    spec, store, data = clone_study
    unrelated = data.copy()
    unrelated.X = unrelated.X + 1
    path = store.parent / "different.h5ad"
    unrelated.write_h5ad(path)
    _bound_clone_overlay(
        spec, data, store.parent / "reviewed_clones.json", source=file_record(path)
    )
    assert plan_research(spec, store)["eligible"]
    with pytest.raises(IntegrityError, match="source H5AD"):
        run_research(spec, store)


def test_new_bound_clone_label_cannot_borrow_old_status_and_evidence(clone_study):
    spec, store, data = clone_study
    _bound_clone_overlay(spec, data, store.parent / "reviewed_clones.json")
    task = spec["tasks"][0]
    task["parameters"].update(
        clone_status_key="clone_status",
        clone_evidence_key="clone_evidence",
        annotation_columns=["reviewed_clone"],
    )
    plan = plan_research(spec, store)
    assert not plan["eligible"]
    assert any(
        "clone label/status/evidence trio" in item.get("detail", "") for item in plan["checks"]
    )
    assert not store.exists()


@pytest.mark.parametrize("change", ["clone_mapping", "state_definition"])
def test_provenance_revision_invalidates_summary_and_comparison(clone_study, change):
    spec, store, _ = clone_study
    baseline = run_research(spec, store)
    updated = deepcopy(spec)
    parameters = updated["tasks"][0]["parameters"]
    if change == "clone_mapping":
        parameters["clone_provenance"][
            "cross_sample_identity"
        ] += "; explicit revised source review"
    else:
        parameters["state_provenance"]["definition"] = "revised frozen state definition v2"
    revised = run_research(
        revise_research(
            store,
            baseline["run_id"],
            updated,
            rationale="Revised source definition",
            decisions=["Do not share measurement identity across source definitions"],
        ),
        store,
    )
    assert all(not node["reused"] for node in revised["nodes"].values())
