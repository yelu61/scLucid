"""Real program discovery, freezing and evaluation must compose without leakage."""

import importlib.util
import json
import shutil
from copy import deepcopy

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from scLucid.research import (
    ArtifactStore,
    InputRegistry,
    plan_research,
    read_task_output,
    revise_research,
    run_research,
)
from scLucid.research.store import IntegrityError


def program_fixture(tmp_path):
    rng = np.random.default_rng(17)
    spectra = np.array([[12, 9, 10, 2, 1, 1, 3, 2], [1, 2, 1, 10, 12, 9, 2, 3]])
    pieces = []
    for patient in range(8):
        usages = rng.uniform(0.2, 2, (24, 2))
        usages[:, patient % 2] *= 1.5
        matrix = rng.poisson(usages @ spectra).astype(float)
        obs = pd.DataFrame(
            dict(
                sample=f"s{patient}",
                patient=f"p{patient}",
                malignant=True,
                condition="A" if patient < 5 else "B",
            ),
            index=[f"p{patient}_c{i}" for i in range(24)],
        )
        obj = ad.AnnData(
            sparse.csr_matrix(matrix), obs=obs, var=pd.DataFrame(index=[f"g{i}" for i in range(8)])
        )
        obj.layers["counts"] = obj.X.copy()
        pieces.append(obj)
    discovery = ad.concat(pieces[:2])
    query = ad.concat(pieces[2:])
    discovery_path, query_path = tmp_path / "discovery.h5ad", tmp_path / "query.h5ad"
    discovery.write_h5ad(discovery_path)
    query.write_h5ad(query_path)
    metadata = (
        query.obs[["sample", "patient", "condition"]]
        .drop_duplicates()
        .rename(columns={"sample": "sample_id", "patient": "patient_id"})
    )
    metadata.to_json(tmp_path / "metadata.json", orient="table")
    collection = dict(
        gene_sets={"axisA": ["g0", "g1", "g2"], "axisB": ["g3", "g4", "g5"]},
        background=list(discovery.var_names),
    )
    (tmp_path / "collection.json").write_text(json.dumps(collection))
    review = dict(
        status="accepted_with_limits",
        evidence="Synthetic identity/design fixture v1",
        limitations=["No biological validation"],
        malignancy=dict(status="accepted", evidence="Synthetic planted selection"),
    )
    measurement = dict(
        definition="Frozen count-space program usage v1",
        origin="frozen_discovery",
        evaluation_role="independent_evaluation",
    )

    def task(tid, adapter, questions, inputs, parameters):
        return dict(
            id=tid,
            adapter=adapter,
            question_ids=questions,
            inputs=inputs,
            parameters=parameters,
            review={
                **deepcopy(review),
                **({"measurement": deepcopy(measurement)} if "Q06" in questions else {}),
            },
        )

    spec = dict(
        schema_version="research-v0.2",
        catalog_version="rq-v2-draft",
        research=dict(
            entry="R02",
            question="Which frozen programs vary in held-out patients?",
            intended_use="descriptive_association",
            alternatives=["Sampling"],
            unanswered=["Biological validation"],
            requires_malignancy=True,
        ),
        inputs={},
        tasks=[],
    )
    for key, path, kind in [
        ("discovery", discovery_path, "h5ad"),
        ("query", query_path, "h5ad"),
        ("metadata", tmp_path / "metadata.json", "table"),
        ("collection", tmp_path / "collection.json", "json"),
    ]:
        spec["inputs"][key] = dict(
            path=str(path),
            kind=kind,
            provenance=dict(source="synthetic v1", evidence_role="engineering"),
        )
    config = dict(
        sample_key="sample",
        patient_key="patient",
        malignant_key="malignant",
        discovery_patients=["p0", "p1"],
        cells_per_patient=20,
        genes=list(discovery.var_names),
        species="synthetic",
        assay="synthetic counts",
        selection_note="Frozen synthetic cell/gene selection",
        counts_provenance="Poisson fixture",
        ranks=[2],
        selected_rank=2,
        rank_selection_reason="Planted fixture rank",
        layer="counts",
        method="nmf",
        min_cells=5,
        balanced=True,
        random_state=11,
        sampling_random_state=19,
        n_restarts=1,
        max_iter=2000,
        max_relative_error=None,
        zero_variance_policy="error",
    )
    spec["tasks"] = [
        task(
            "discover",
            "program_discovery",
            ["Q05"],
            {"data": {"input": "discovery"}},
            {"config": config},
        ),
        task(
            "freeze",
            "program_freeze",
            ["Q05"],
            {"model": {"task": "discover", "output": "model"}},
            {"definition_note": "Frozen synthetic discovery definition v1"},
        ),
        task(
            "project",
            "program_projection",
            ["Q06", "Q14"],
            {"data": {"input": "query"}, "reference": {"task": "freeze", "output": "reference"}},
            {
                "evaluation_role": "independent_evaluation",
                "config": dict(
                    sample_key="sample",
                    patient_key="patient",
                    malignant_key="malignant",
                    layer="counts",
                    species="synthetic",
                    assay="synthetic counts",
                    min_cells=5,
                    min_gene_coverage=1.0,
                    min_spectrum_coverage=1.0,
                    max_relative_error=None,
                    allow_assay_mismatch=False,
                    max_iter=2000,
                    tol=1e-6,
                ),
            },
        ),
        task(
            "measure",
            "program_features",
            ["Q06"],
            {
                "projection": {"task": "project", "output": "projection"},
                "reference": {"task": "freeze", "output": "reference"},
                "metadata": {"input": "metadata"},
            },
            dict(
                evaluation_role="independent_evaluation",
                min_cells=5,
                min_valid_fraction=0.8,
                active_threshold=None,
            ),
        ),
        task(
            "effects",
            "program_comparison",
            ["Q06"],
            {
                "features": {"task": "measure", "output": "features"},
                "reference": {"task": "freeze", "output": "reference"},
            },
            dict(
                evaluation_role="independent_evaluation",
                condition_col="condition",
                contrasts=[["A", "B"]],
                method="welch",
                min_samples_per_condition=3,
            ),
        ),
        task(
            "interpret",
            "program_annotation",
            ["Q07"],
            {
                "reference": {"task": "freeze", "output": "reference"},
                "collection": {"input": "collection"},
            },
            {
                "config": dict(
                    resource_name="fixture",
                    resource_version="1",
                    resource_species="synthetic",
                    top_n=3,
                    min_set_size=1,
                    max_set_size=8,
                    fdr=0.05,
                )
            },
        ),
    ]
    return spec, discovery, query


@pytest.fixture
def program_study(tmp_path):
    spec, discovery, query = program_fixture(tmp_path)
    return spec, tmp_path / "store", discovery, query


def test_real_program_chain_is_reusable_and_preserves_biological_units(program_study):
    from scLucid.tumor.program_annotation import load_program_reference
    from scLucid.tumor.programs import load_program_run

    spec, root, discovery, query = program_study
    original = {
        name: (root.parent / name).read_bytes() for name in ["discovery.h5ad", "query.h5ad"]
    }
    spec["tasks"].reverse()
    assert plan_research(spec, root)["eligible"]
    assert not root.exists()
    first = run_research(spec, root)
    model_path = read_task_output(root, first["run_id"], "discover", "model")
    fitted = load_program_run(model_path / "fit")
    ref_path = read_task_output(root, first["run_id"], "freeze", "reference")
    frozen = load_program_reference(ref_path)
    assert len(fitted["usage"]) == 40
    assert set(frozen["membership"].patient_id) == {"p0", "p1"}
    assert frozen["manifest"]["settings"]["discovery_patient_ids"] == ["p0", "p1"]
    audit = read_task_output(root, first["run_id"], "project", "evaluation")
    assert audit["unit_overlap"] == [] and audit["cell_overlap"] == []
    assert audit["evaluation_role"] == "independent_evaluation"
    measurement = read_task_output(root, first["run_id"], "measure", "measurement")
    assert measurement["definition_id"] == frozen["manifest"]["settings"]["definition_id"]
    effects = read_task_output(root, first["run_id"], "effects", "table")
    assert len(effects) == 2
    assert effects.n_samples_condition1.eq(3).all()
    assert effects.n_samples_condition2.eq(3).all()
    terms = read_task_output(root, first["run_id"], "interpret", "enrichment")
    assert len(terms) == 4
    record_bytes = (root / "runs" / first["run_id"] / "run.json").read_bytes()
    second = run_research(spec, root)
    assert all(node["reused"] for node in second["nodes"].values())
    assert (root / "runs" / first["run_id"] / "run.json").read_bytes() == record_bytes
    assert all((root.parent / name).read_bytes() == value for name, value in original.items())
    assert first["scientific_validation"] == "NOT_EVALUATED"
    assert all(not row["cleanup_candidate"] for row in ArtifactStore(root).inventory())


def test_program_revision_only_recomputes_measurement_descendants(program_study):
    spec, root, _, _ = program_study
    first = run_research(spec, root)
    changed = deepcopy(spec)
    changed["tasks"][3]["parameters"]["min_cells"] = 6
    revised = revise_research(
        root,
        first["run_id"],
        changed,
        rationale="Prespecified coverage sensitivity",
        decisions=["Retain both estimates"],
    )
    second = run_research(revised, root)
    for name in ["discover", "freeze", "project", "interpret"]:
        assert second["nodes"][name]["reused"]
    for name in ["measure", "effects"]:
        assert not second["nodes"][name]["reused"]


def test_independent_projection_rejects_renamed_cells_from_discovery_patients(program_study):
    spec, root, discovery, _ = program_study
    query = discovery.copy()
    query.obs_names = [f"renamed_{i}" for i in range(query.n_obs)]
    query.write_h5ad(spec["inputs"]["query"]["path"])
    with pytest.raises(ValueError, match="discovery.*overlap|overlap.*discovery"):
        run_research(spec, root)
    record = json.loads(next(root.glob("runs/*/run.json")).read_text())
    assert record["tasks"]["project"]["status"] == "FAILED"
    assert record["tasks"]["measure"]["status"] == "BLOCKED"
    assert record["nodes"]["freeze"]


def test_program_backend_and_role_declarations_are_checked_before_writing(program_study):
    spec, root, _, _ = program_study
    spec["tasks"][0]["parameters"]["config"]["output_dir"] = "/tmp/not-allowed"
    assert not plan_research(spec, root)["eligible"]
    assert not root.exists()


@pytest.mark.parametrize("position", [2, 3])
@pytest.mark.parametrize("review", [None, [], "bad"])
def test_malformed_q06_review_returns_blocked_plan(program_study, position, review):
    spec, root, _, _ = program_study
    spec["tasks"][position]["review"] = review
    assert not plan_research(spec, root)["eligible"]
    assert not root.exists()


@pytest.mark.parametrize(
    "setting,value",
    [
        ("density_threshold", None),
        ("density_threshold", float("nan")),
        ("density_threshold", 2.1),
        ("n_restarts", None),
        ("n_restarts", 0),
        ("n_restarts", 1),
        ("n_restarts", True),
    ],
)
def test_cnmf_requires_explicit_density_and_positive_restart_count(program_study, setting, value):
    spec, root, _, _ = program_study
    config = spec["tasks"][0]["parameters"]["config"]
    config.update(method="cnmf", density_threshold=0.5, n_restarts=4)
    if setting == "density_threshold" and value is None:
        del config[setting]
    else:
        config[setting] = value
    assert not plan_research(spec, root)["eligible"]
    assert not root.exists()


def test_program_directory_corruption_blocks_reuse_and_output_read(program_study):
    spec, root, _, _ = program_study
    first = run_research(spec, root)
    reference = read_task_output(root, first["run_id"], "freeze", "reference")
    (reference / "spectra.json").write_text("{}")
    with pytest.raises(IntegrityError):
        read_task_output(root, first["run_id"], "freeze", "reference")
    with pytest.raises(IntegrityError):
        run_research(spec, root)


def evaluation_spec(spec, reference):
    spec = deepcopy(spec)
    del spec["inputs"]["discovery"]
    spec["inputs"]["reference"] = reference
    spec["tasks"] = spec["tasks"][2:]
    for task in spec["tasks"]:
        task["inputs"]["reference"] = {"input": "reference"}
    return spec


def test_registered_reference_reused_across_stores_without_copying_model(program_study):
    spec, root, _, _ = program_study
    discovery_run = run_research(spec, root)
    reference = read_task_output(root, discovery_run["run_id"], "freeze", "reference")
    original = {
        p.relative_to(reference): p.read_bytes() for p in reference.rglob("*") if p.is_file()
    }
    query_store = root.parent / "query_store"
    registered = InputRegistry(query_store).register_directory(
        reference,
        kind="program_reference",
        provenance={"source": "Frozen discovery run", "evidence_role": "fixed measurement"},
    )
    assert set(registered["files"]) == {"reference.json"}
    evaluation = evaluation_spec(spec, {"reference": registered["key"]})
    assert plan_research(evaluation, query_store)["eligible"]
    evaluated = run_research(evaluation, query_store)
    original_effects = read_task_output(root, discovery_run["run_id"], "effects", "table")
    actual = read_task_output(query_store, evaluated["run_id"], "effects", "table")
    pd.testing.assert_frame_equal(actual, original_effects, check_exact=True)
    repeat = run_research(evaluation, query_store)
    assert all(node["reused"] for node in repeat["nodes"].values())
    assert all((reference / name).read_bytes() == content for name, content in original.items())


def test_legacy_reference_without_discovery_roles_blocks_independent_evaluation(program_study):
    spec, root, _, _ = program_study
    discovery_run = run_research(spec, root)
    source = read_task_output(root, discovery_run["run_id"], "freeze", "reference")
    legacy = root.parent / "legacy_reference"
    shutil.copytree(source, legacy)
    record = json.loads((legacy / "analysis.json").read_text())
    del record["settings"]["discovery_roles_recorded"]
    (legacy / "analysis.json").write_text(json.dumps(record))
    evaluation = evaluation_spec(
        spec,
        {
            "path": str(legacy),
            "kind": "program_reference",
            "provenance": {"source": "Legacy frozen reference", "evidence_role": "measurement"},
        },
    )
    with pytest.raises(ValueError, match="complete recorded discovery roles"):
        run_research(evaluation, root.parent / "query_store")


def test_ancestor_mutation_during_later_task_blocks_run_completion(program_study, monkeypatch):
    from dataclasses import replace

    from scLucid.research.adapters import ADAPTERS

    spec, root, _, _ = program_study
    original = ADAPTERS["program_comparison"]

    def mutate(*args, **kwargs):
        result = original.function(*args, **kwargs)
        next(root.glob("objects/*/model/sampling.json")).write_text("{}")
        return result

    monkeypatch.setitem(ADAPTERS, "program_comparison", replace(original, function=mutate))
    with pytest.raises(IntegrityError):
        run_research(spec, root)
    record = json.loads(next(root.glob("runs/*/run.json")).read_text())
    assert record["execution_status"] == "FAILED"


@pytest.mark.optional
@pytest.mark.skipif(importlib.util.find_spec("cnmf") is None, reason="Optional cnmf==1.7.1")
def test_real_cnmf_chain_records_backend_and_freezes_its_basis(program_study):
    spec, root, _, _ = program_study
    spec["tasks"][0]["parameters"]["config"].update(
        method="cnmf", n_restarts=4, density_threshold=2.0
    )
    run = run_research(spec, root)
    assert run["execution_status"] == "COMPLETED"
    assert run["implementation"]["software"]["cnmf"] == "1.7.1"
    assert run["implementation"]["software"]["cnmf_source_sha256"]
    assert run["implementation"]["software"]["scikit-learn"]
    assert read_task_output(root, run["run_id"], "freeze", "reference").is_dir()
