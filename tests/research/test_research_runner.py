"""Research orchestration must preserve inference and immutable evidence bindings."""

import json
from copy import deepcopy

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from scLucid.research.runner import plan_research, run_research
from scLucid.research.store import ArtifactStore, IntegrityError


@pytest.fixture
def project(tmp_path):
    rows = []
    for patient in range(5):
        for visit in range(2):
            for cell in range(10 + patient):
                rows.append(
                    dict(
                        sample=f"p{patient}_{visit}",
                        patient=f"p{patient}",
                        condition=["normal", "tumor"][visit],
                        population="A" if cell < 3 + visit else "B",
                        state=patient / 10 + visit * (patient + 1) / 5 + cell / 100,
                    )
                )
    obj = ad.AnnData(np.ones((len(rows), 1)), obs=pd.DataFrame(rows))
    obj.obs_names = [f"c{i}" for i in range(len(rows))]
    path = tmp_path / "input.h5ad"
    obj.write_h5ad(path)
    review = {
        "status": "accepted_with_limits",
        "evidence": "Synthetic fixture design",
        "limitations": "No biological validation",
    }
    spec = {
        "schema_version": "research-v0.1",
        "catalog_version": "rq-v2-draft",
        "research": {
            "entry": "R-custom",
            "question": "Paired tissue differences?",
            "intended_use": "descriptive_association",
            "tasks": ["Q03", "Q06"],
            "alternatives": ["Sampling differs"],
            "unanswered": ["Causation"],
            "requires_malignancy": False,
        },
        "reviews": {
            "identity": deepcopy(review),
            "design": deepcopy(review),
            "reference": {**review, "required": True},
            "feature_origin": {"status": "external_fixed", "evidence": "Fixture formula v1"},
        },
        "analysis": {
            "input_path": str(path),
            "question": "Paired tissue differences?",
            "provenance": {
                "source": "fixture",
                "assay": "synthetic",
                "annotation": "planted A/B",
                "evidence_role": "engineering test",
                "design_limitations": "No biology",
                "score_definitions": {"state": "Fixed formula v1"},
            },
            "design": {
                "sample_col": "sample",
                "population_col": "population",
                "condition_col": "condition",
                "experimental_unit_col": "patient",
                "pairing_col": "patient",
                "method": "paired_t",
                "contrasts": [["normal", "tumor"]],
                "score_keys": ["state"],
                "min_samples_per_condition": 3,
            },
            "features": {"min_cells": 2, "pseudocount": 0.5, "denominator": "All fixture cells"},
        },
    }
    return spec, tmp_path / "store", obj


def test_run_reuses_computation_but_preserves_each_research_record(project):
    spec, root, obj = project
    from scLucid.analysis import build_population_features, compare_population_features

    features = build_population_features(
        obj,
        sample_col="sample",
        population_col="population",
        score_keys=["state"],
        metadata_cols=["patient", "condition"],
        **spec["analysis"]["features"],
    )
    expected = compare_population_features(features, **spec["analysis"]["design"])
    first = run_research(spec, root)
    before = (root / "runs" / first["run_id"] / "run.json").read_bytes()
    spec["research"]["unanswered"].append("Independent replication")
    second = run_research(spec, root)
    assert first["run_id"] != second["run_id"]
    assert all(node["reused"] for node in second["nodes"].values())
    assert (root / "runs" / first["run_id"] / "run.json").read_bytes() == before
    actual = pd.read_csv(root / first["tasks"]["Q03"]["artifact"], keep_default_na=False)
    pd.testing.assert_frame_equal(
        actual,
        expected[expected.feature_type.eq("relative_abundance")].reset_index(drop=True),
        check_dtype=False,
    )
    actual = pd.read_csv(root / first["tasks"]["Q06"]["artifact"], keep_default_na=False)
    pd.testing.assert_frame_equal(
        actual,
        expected[expected.feature_type.eq("within_population_state")].reset_index(drop=True),
        check_dtype=False,
    )
    assert first["scientific_validation"] == "NOT_EVALUATED"
    assert not list(root.rglob("*.h5ad"))
    inventory = ArtifactStore(root).inventory()
    assert all(len(item["referenced_by"]) == 2 for item in inventory)
    assert all(not item["cleanup_candidate"] for item in inventory)


def test_design_change_only_recomputes_dependents(project):
    spec, root, _ = project
    first = run_research(spec, root)
    spec["analysis"]["design"]["min_samples_per_condition"] = 4
    second = run_research(spec, root)
    assert second["nodes"]["features"]["reused"]
    assert not second["nodes"]["comparison"]["reused"]
    assert not second["nodes"]["sensitivity"]["reused"]
    assert first["nodes"]["comparison"]["key"] != second["nodes"]["comparison"]["key"]
    spec["analysis"]["features"]["pseudocount"] = 1
    third = run_research(spec, root)
    assert not any(node["reused"] for node in third["nodes"].values())


@pytest.mark.parametrize(
    "mutation, expected",
    [
        (lambda s: s["research"]["tasks"].append("Q05"), "implementation"),
        (lambda s: s["reviews"]["identity"].update(status="pending"), "scientific_design"),
        (lambda s: s["reviews"]["reference"].update(status="pending"), "scientific_design"),
        (
            lambda s: s["reviews"]["feature_origin"].update(status="discovered_same_data"),
            "scientific_design",
        ),
        (lambda s: s["research"].update(requires_malignancy=True), "implementation"),
        (lambda s: s["analysis"]["design"].update(condition_col="missing"), "input"),
    ],
)
def test_eligibility_blocks_before_creating_outputs(project, mutation, expected):
    spec, root, _ = project
    mutation(spec)
    plan = plan_research(spec)
    assert not plan["eligible"]
    assert any(c["domain"] == expected and c["status"] == "BLOCKED" for c in plan["checks"])
    with pytest.raises(ValueError, match="Eligibility"):
        run_research(spec, root)
    assert not root.exists()


def test_input_change_and_corrupted_cache_are_not_reused(project):
    spec, root, obj = project
    first = run_research(spec, root)
    obj.obs["state"] += 1
    obj.write_h5ad(spec["analysis"]["input_path"])
    second = run_research(spec, root)
    assert not second["nodes"]["features"]["reused"]
    artifact = root / second["tasks"]["Q03"]["artifact"]
    artifact.write_text("corrupted\n")
    with pytest.raises(IntegrityError):
        run_research(spec, root)
    assert (root / first["tasks"]["Q03"]["artifact"]).exists()


def test_store_does_not_publish_partial_or_unverified_objects(tmp_path):
    store = ArtifactStore(tmp_path)

    def fail(path):
        (path / "partial.csv").write_text("partial")
        raise RuntimeError("failure")

    with pytest.raises(RuntimeError):
        store.materialize("test", {"input": "x"}, {}, fail)
    assert not store.inventory()


def test_cleanup_preview_protects_transitive_parent_references(tmp_path):
    store = ArtifactStore(tmp_path)

    def emit(path):
        (path / "data.csv").write_text("x\n1\n")

    parent = store.materialize("parent", {}, {}, emit)
    child = store.materialize("child", {}, {"parent": parent["key"]}, emit)
    orphan = store.materialize("unused", {}, {}, emit)
    run = tmp_path / "runs" / "pinned"
    run.mkdir(parents=True)
    (run / "run.json").write_text(json.dumps({"run_id": "pinned", "nodes": {"child": child}}))
    rows = {r["key"]: r for r in store.inventory()}
    assert not rows[parent["key"]]["cleanup_candidate"]
    assert not rows[child["key"]]["cleanup_candidate"]
    assert rows[orphan["key"]]["cleanup_candidate"]


def test_failed_run_retains_diagnostics_and_never_claims_completion(project, monkeypatch):
    spec, root, _ = project
    import scLucid.research.runner as runner

    def fail(*args, **kwargs):
        raise RuntimeError("comparison failed")

    monkeypatch.setattr(runner, "compare_population_features", fail)
    with pytest.raises(RuntimeError, match="comparison failed"):
        run_research(spec, root)
    record = json.loads(next(root.glob("runs/*/run.json")).read_text())
    assert record["execution_status"] == "FAILED"
    assert record["scientific_validation"] == "NOT_EVALUATED"
    assert list(record["nodes"]) == ["features"]
    assert not ArtifactStore(root).inventory()[0]["cleanup_candidate"]


def test_string_metadata_and_missing_state_survive_reuse(project):
    spec, root, obj = project
    obj.obs["population"] = obj.obs["population"].map({"A": "NA", "B": "001"})
    obj.obs.loc[obj.obs.population.eq("001"), "state"] = np.nan
    obj.write_h5ad(spec["analysis"]["input_path"])
    first = run_research(spec, root)
    second = run_research(spec, root)
    assert all(v["reused"] for v in second["nodes"].values())
    table = pd.read_csv(root / first["tasks"]["Q06"]["artifact"], keep_default_na=False)
    assert set(table.group) == {"NA", "001"}
    assert table.loc[table.group.eq("001"), "status"].iloc[0] != "ok"
    report = (root / "runs" / first["run_id"] / "report.md").read_text()
    assert "| 001 | state |" in report
    assert "| NA | abundance_clr |" in report


def test_input_mutation_during_execution_blocks_completion(project, monkeypatch):
    spec, root, obj = project
    import scLucid.research.runner as runner

    original = runner.compare_population_features

    def mutate(*args, **kwargs):
        obj.obs["state"] += 0.25
        obj.write_h5ad(spec["analysis"]["input_path"])
        return original(*args, **kwargs)

    monkeypatch.setattr(runner, "compare_population_features", mutate)
    with pytest.raises(IntegrityError, match="changed during execution"):
        run_research(spec, root)
    record = json.loads(next(root.glob("runs/*/run.json")).read_text())
    assert record["execution_status"] == "FAILED"
