"""Real review nodes feed analysis through immutable cell metadata sidecars."""

from copy import deepcopy
from pathlib import Path

import pandas as pd
import pytest

from scLucid.research import plan_research, read_task_output, revise_research, run_research
from scLucid.research.store import IntegrityError
from tests.research.test_composition_workflow import composition_study as composition_study


@pytest.fixture
def reviewed_study(request):
    spec, root, data = request.getfixturevalue("composition_study")
    data.obs["cluster"] = data.obs.population.copy()
    data.write_h5ad(spec["inputs"]["cells"]["path"])
    identity = pd.DataFrame(
        {
            "cluster": ["X", "Y"],
            "label": ["Epithelial", "Immune"],
            "status": ["accepted", "uncertain"],
            "evidence_note": ["synthetic phenotype", "ambiguous phenotype"],
        }
    )
    malignancy = data.obs[["sample", "cluster"]].drop_duplicates().reset_index(drop=True)
    malignancy["status"] = [
        "malignant" if c == "X" else "uncertain" if s == "s1" else "non_malignant"
        for s, c in malignancy.to_numpy()
    ]
    malignancy["evidence_note"] = "Explicit synthetic genetic/normal-reference review"
    for name, table in [("identity", identity), ("malignancy", malignancy)]:
        path = root.parent / f"{name}.json"
        table.to_json(path, orient="table")
        spec["inputs"][name] = {
            "path": str(path),
            "kind": "table",
            "provenance": {"source": "synthetic review", "evidence_role": "review declaration"},
        }
    review = deepcopy(spec["tasks"][0]["review"])
    spec["tasks"].insert(
        0,
        {
            "id": "identity",
            "adapter": "identity_review",
            "question_ids": ["Q01"],
            "inputs": {"data": {"input": "cells"}, "review": {"input": "identity"}},
            "parameters": {
                "sample_key": None,
                "cluster_key": "cluster",
                "key_added": "reviewed_identity",
            },
            "review": deepcopy(review),
        },
    )
    columns = ["reviewed_identity", "reviewed_identity_status", "reviewed_identity_evidence"]
    spec["tasks"].insert(
        1,
        {
            "id": "malignancy",
            "adapter": "malignancy_review",
            "question_ids": ["Q02"],
            "inputs": {
                "data": {"input": "cells"},
                "review": {"input": "malignancy"},
                "annotations": {"task": "identity", "output": "annotations"},
            },
            "parameters": {
                "sample_key": "sample",
                "cluster_key": "cluster",
                "key_added": "reviewed_malignancy",
                "annotation_columns": columns,
            },
            "review": deepcopy(review),
        },
    )
    spec["tasks"][2]["inputs"]["annotations"] = {"task": "malignancy", "output": "annotations"}
    spec["tasks"][2]["parameters"]["annotation_columns"] = ["reviewed_malignancy", *columns]
    for task in spec["tasks"][2:]:
        task["parameters"]["population_col"] = "reviewed_malignancy"
    return spec, root, data


def test_reviews_feed_actual_composition_without_h5ad_copies(reviewed_study):
    spec, root, data = reviewed_study
    original = Path(spec["inputs"]["cells"]["path"]).read_bytes()
    assert plan_research(spec, root)["eligible"]
    run = run_research(spec, root)
    annotations = read_task_output(root, run["run_id"], "malignancy", "annotations")
    assert set(annotations.reviewed_malignancy) == {"malignant", "non_malignant", "uncertain"}
    assert annotations.reviewed_identity_status.eq("uncertain").any()
    features = read_task_output(root, run["run_id"], "features", "table")
    assert features.n_cells.sum() == data.n_obs
    assert len(features) == 18 and features.n_cells.eq(0).any()
    effects = read_task_output(root, run["run_id"], "effects", "table")
    assert len(effects) == 3
    assert any(action["reason"] == "identity_review" for action in run["feedback"]["actions"])
    repeated = run_research(spec, root)
    assert all(node["reused"] for node in repeated["nodes"].values())
    assert not list(root.rglob("*.h5ad"))
    assert Path(spec["inputs"]["cells"]["path"]).read_bytes() == original


def test_review_revision_reuses_unaffected_identity_node(reviewed_study):
    spec, root, _ = reviewed_study
    first = run_research(spec, root)
    updated = deepcopy(spec)
    source = pd.read_json(spec["inputs"]["malignancy"]["path"], orient="table")
    source.loc[source.status.eq("uncertain"), "status"] = "malignant"
    source.loc[source.status.eq("malignant"), "evidence_note"] = "Additional synthetic evidence"
    path = root.parent / "malignancy_revised.json"
    source.to_json(path, orient="table")
    updated["inputs"]["malignancy"]["path"] = str(path)
    revision = revise_research(
        root,
        first["run_id"],
        updated,
        rationale="New explicit review evidence",
        decisions=["Retain previous annotations and results"],
    )
    second = run_research(revision, root)
    assert second["nodes"]["identity"]["reused"]
    assert all(
        not second["nodes"][name]["reused"] for name in ["malignancy", "features", "effects"]
    )
    assert (
        read_task_output(root, first["run_id"], "malignancy", "annotations")
        .reviewed_malignancy.eq("uncertain")
        .any()
    )
    assert (
        not read_task_output(root, second["run_id"], "malignancy", "annotations")
        .reviewed_malignancy.eq("uncertain")
        .any()
    )


def test_same_cell_ids_from_different_h5ad_cannot_consume_bound_annotations(reviewed_study):
    spec, root, data = reviewed_study
    other = root.parent / "other.h5ad"
    data.X *= 2
    data.write_h5ad(other)
    spec["inputs"]["other"] = {**deepcopy(spec["inputs"]["cells"]), "path": str(other)}
    spec["tasks"][2]["inputs"]["data"] = {"input": "other"}
    with pytest.raises(IntegrityError, match="source H5AD"):
        run_research(spec, root)


@pytest.mark.parametrize("problem", ["no_columns", "no_annotations", "raw_table"])
def test_overlay_ports_and_column_declarations_fail_before_writing(reviewed_study, problem):
    spec, root, _ = reviewed_study
    task = spec["tasks"][2]
    if problem == "no_columns":
        del task["parameters"]["annotation_columns"]
    if problem == "no_annotations":
        del task["inputs"]["annotations"]
    if problem == "raw_table":
        task["inputs"]["annotations"] = {"input": "identity"}
    assert not plan_research(spec, root)["eligible"]
    assert not root.exists()


@pytest.mark.parametrize("malignancy_review", [None, [], "accepted"])
def test_malformed_malignancy_declaration_returns_blocked_plan(reviewed_study, malignancy_review):
    spec, root, _ = reviewed_study
    spec["research"]["requires_malignancy"] = True
    for task in spec["tasks"]:
        task["review"]["malignancy"] = {"status": "accepted", "evidence": "synthetic review"}
    spec["tasks"][0]["review"]["malignancy"] = malignancy_review
    assert not plan_research(spec, root)["eligible"]
    assert not root.exists()
