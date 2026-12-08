"""Real task adapters preserve owning-function results and scientific boundaries."""

import json
from copy import deepcopy

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from scLucid.research import plan_research, run_research


@pytest.fixture
def cells(tmp_path):
    rng = np.random.default_rng(67)
    rows = []
    for sample in range(8):
        for cell in range(6):
            rows.append(
                {
                    "sample": f"s{sample}",
                    "patient": f"p{sample}",
                    "condition": "control" if sample < 4 else "treatment",
                    "population": "A" if cell < (1 if sample == 0 else 3) else "B",
                    "score": sample / 3 + cell / 5,
                    "age": [21, 35, 44, 28, 24, 38, 41, 30][sample],
                }
            )
    counts = rng.poisson(20, size=(len(rows), 5)).astype(float)
    counts[24:, 0] += 20
    obj = ad.AnnData(
        np.log1p(counts),
        obs=pd.DataFrame(rows, index=[f"c{i}" for i in range(len(rows))]),
        var=pd.DataFrame(index=[f"G{i}" for i in range(5)]),
    )
    obj.layers["counts"] = counts
    path = tmp_path / "cells.h5ad"
    obj.write_h5ad(path)
    return path, obj


def review():
    return {
        "status": "accepted_with_limits",
        "evidence": "Synthetic engineering fixture with explicit patient metadata",
        "limitations": ["No biological validation; effects have no clinical meaning"],
        "measurement": {
            "definition": "Fixture score formula v1",
            "origin": "external_fixed",
            "evaluation_role": "development",
        },
    }


def task(adapter, questions, parameters, inputs, *, task_id="evidence"):
    return {
        "id": task_id,
        "adapter": adapter,
        "question_ids": questions,
        "parameters": parameters,
        "inputs": inputs,
        "review": review(),
    }


def specification(path, kind, tasks):
    return {
        "schema_version": "research-v0.2",
        "catalog_version": "rq-v2-draft",
        "research": {
            "entry": "R-custom",
            "question": "Which evidence is measured by these tasks?",
            "intended_use": "descriptive_association",
            "alternatives": ["Sampling effects"],
            "unanswered": ["Mechanism and independent replication"],
            "requires_malignancy": False,
        },
        "inputs": {
            "source": {
                "path": str(path),
                "kind": kind,
                "provenance": {"source": "synthetic fixture v1", "evidence_role": "engineering"},
            }
        },
        "tasks": tasks,
    }


def read_output(root, run, task_id="evidence", output="table"):
    binding = run["tasks"][task_id]["outputs"][output]
    path = root / binding["path"]
    if binding["kind"] == "table":
        return pd.read_json(path, orient="table", precise_float=True)
    return json.loads(path.read_text())


def test_target_coverage_h5ad_keeps_missing_genes_and_returns_feedback(cells, tmp_path):
    from scLucid.analysis.evidence_tables import summarize_target_coverage

    path, obj = cells
    parameters = dict(
        targets=["G0", "unmeasured"],
        sample_col="sample",
        population_col="population",
        experimental_unit_col="patient",
        layer="counts",
        expression_threshold=20,
        min_cells=2,
        reference_role="tumor-only fixture; normal evidence missing",
    )
    spec = specification(
        path,
        "h5ad",
        [
            task("target_coverage", ["Q15"], parameters, {"data": {"input": "source"}}),
        ],
    )
    root = tmp_path / "store"
    original_input = path.read_bytes()
    run = run_research(spec, root)
    actual = read_output(root, run)
    expected = summarize_target_coverage(ad.read_h5ad(path), **parameters)
    pd.testing.assert_frame_equal(actual, expected, check_dtype=False)
    assert actual.loc[actual.target.eq("unmeasured"), "fraction_detected"].isna().all()
    assert actual.loc[actual.target.eq("unmeasured"), "detected_cells"].isna().all()
    assert "insufficient_cells" in set(actual.status)
    assert run["feedback"]["actions"][0]["reason"] == "coverage_or_estimability"
    assert run["feedback"]["research_status"] == "REVIEW_REQUIRED"
    assert run["scientific_validation"] == "NOT_EVALUATED"
    assert any("RNA" in item for item in run["tasks"]["evidence"]["limitations"])
    assert path.read_bytes() == original_input
    np.testing.assert_array_equal(obj.layers["counts"], ad.read_h5ad(path).layers["counts"])


def test_ora_definition_keeps_full_universe_in_task_metadata(tmp_path):
    definition = {
        "genes": ["A", "B", "unmeasured"],
        "background": ["A", "B", "C", "D", "E"],
        "gene_sets": {"hit": ["A", "B", "outside"], "none": ["C", "D"]},
    }
    path = tmp_path / "ora.json"
    path.write_text(json.dumps(definition))
    spec = specification(
        path,
        "json",
        [
            task(
                "overrepresentation",
                ["Q07"],
                dict(collection_id="synthetic-v1", source_role="descriptive cluster markers"),
                {"definition": {"input": "source"}},
            )
        ],
    )
    root = tmp_path / "store"
    run = run_research(spec, root)
    result = read_output(root, run).set_index("term")
    assert result.loc["hit", "p_value"] == pytest.approx(0.1)
    assert result.loc["hit", "q_value"] == pytest.approx(0.2)
    assert result.loc["none", "q_value"] == 1
    metadata = json.loads((root / run["nodes"]["evidence"]["path"] / "task.json").read_text())
    attributes = metadata["table_attributes"]["table"]
    assert attributes["background_genes"] == definition["background"]
    assert attributes["query_missing_genes"] == ["unmeasured"]
    assert attributes["source_role"] == "descriptive cluster markers"
    assert run["scientific_validation"] == "NOT_EVALUATED"


def score_tasks():
    return [
        task(
            "sample_summary",
            ["Q06"],
            dict(
                score_keys=["score"],
                sample_col="sample",
                groupby="population",
                metadata_cols=["patient", "condition"],
                min_cells=2,
            ),
            {"data": {"input": "source"}},
            task_id="summary",
        ),
        task(
            "score_comparison",
            ["Q06"],
            dict(
                score_keys=["score"],
                sample_col="sample",
                groupby="population",
                condition_col="condition",
                experimental_unit_col="patient",
                method="welch",
                contrasts=[["control", "treatment"]],
                min_samples_per_condition=3,
            ),
            {"table": {"task": "summary", "output": "table"}},
            task_id="contrast",
        ),
    ]


def test_score_handoff_masks_low_coverage_and_preserves_unit_metadata(cells, tmp_path):
    from scLucid.analysis.scoring import compare_sample_scores, summarize_sample_scores

    path, _ = cells
    spec = specification(path, "h5ad", score_tasks())
    root = tmp_path / "store"
    run = run_research(spec, root)
    summary = read_output(root, run, "summary")
    low = summary.loc[summary["sample"].eq("s0") & summary.population.eq("A")].iloc[0]
    assert not low.eligible and np.isnan(low.score)
    assert low.patient == "p0" and low.condition == "control"
    expected_summary = summarize_sample_scores(ad.read_h5ad(path), **spec["tasks"][0]["parameters"])
    expected_summary.loc[~expected_summary.eligible, "score"] = np.nan
    expected = compare_sample_scores(expected_summary, **spec["tasks"][1]["parameters"])
    pd.testing.assert_frame_equal(read_output(root, run, "contrast"), expected)
    actual = read_output(root, run, "contrast").set_index("group")
    assert actual.loc["A", "n_units_condition1"] == 3
    assert actual.loc["B", "n_units_condition1"] == 4
    assert any(action["task_id"] == "summary" for action in run["feedback"]["actions"])


def test_score_handoff_rejects_inconsistent_sample_patient_roles(cells, tmp_path):
    path, obj = cells
    obj.obs.loc["c0", "patient"] = "p1"
    obj.write_h5ad(path)
    spec = specification(path, "h5ad", score_tasks())
    root = tmp_path / "store"
    with pytest.raises(ValueError, match="inconsistent"):
        run_research(spec, root)
    record = json.loads(next(root.glob("runs/*/run.json")).read_text())
    assert record["tasks"]["summary"]["status"] == "FAILED"
    assert record["tasks"]["contrast"]["status"] == "BLOCKED"


def covariation_spec(tmp_path, *, duplicate_unit=False):
    table = pd.DataFrame(
        {
            "patient": [f"p{i}" for i in range(8)],
            "state": [0.2, 0.5, 0.3, 0.9, 0.8, 1.2, 0.6, 1.1],
            "environment": [0.1, 0.3, 0.2, 0.8, 0.7, 1.0, 0.8, 0.9],
        }
    )
    if duplicate_unit:
        table.loc[1, "patient"] = "p0"
    path = tmp_path / "units.json"
    table.to_json(path, orient="table")
    parameters = dict(
        unit_col="patient",
        feature_cols=["state", "environment"],
        feature_definition="Frozen synthetic state/environment formula v1",
        feature_scale="program_score",
        min_units=6,
        n_bootstrap=0,
        random_state=91,
        pairs=[["state", "environment"]],
    )
    return (
        specification(
            path,
            "table",
            [
                task(
                    "covariation",
                    ["Q11"],
                    parameters,
                    {"table": {"input": "source"}},
                )
            ],
        ),
        table,
    )


def test_covariation_table_uses_independent_units_and_frozen_definition(tmp_path):
    from scLucid.tumor.microenvironment.covariation import analyze_ecosystem_covariation

    spec, table = covariation_spec(tmp_path)
    root = tmp_path / "store"
    run = run_research(spec, root)
    expected = analyze_ecosystem_covariation(table, **spec["tasks"][0]["parameters"])
    pd.testing.assert_frame_equal(read_output(root, run, output="edges"), expected["edges"])
    settings = read_output(root, run, output="summary")["settings"]
    assert settings["feature_definition"] == spec["tasks"][0]["parameters"]["feature_definition"]
    assert settings["unit_col"] == "patient"
    assert settings["multiplicity_family"] == "all estimable declared pairs in this call"
    assert "not functional cooperation" in settings["claim_boundary"]


def test_covariation_rejects_multiple_rows_per_unit(tmp_path):
    spec, _ = covariation_spec(tmp_path, duplicate_unit=True)
    root = tmp_path / "store"
    with pytest.raises(ValueError, match="one observation per independent unit"):
        run_research(spec, root)
    record = json.loads(next(root.glob("runs/*/run.json")).read_text())
    assert record["execution_status"] == "FAILED"
    assert record["feedback"]["research_status"] == "REVIEW_REQUIRED"


def pseudobulk_config(method):
    return dict(
        sample_col="sample",
        condition_key="condition",
        experimental_unit_col="patient",
        contrasts=[["control", "treatment"]],
        method=method,
        layer="counts",
        use_raw=False,
        min_cells_per_sample=2,
        min_samples_per_condition=3,
        min_counts=0,
        fallback_to_cell_level=False,
        design_covariates=["age"] if method == "linear_model_logcpm" else [],
    )


@pytest.mark.parametrize("method", ["welch_logcpm", "linear_model_logcpm"])
def test_pseudobulk_named_counts_and_backend_match_owner_without_fallback(cells, tmp_path, method):
    from scLucid.analysis import PseudobulkDEConfig, run_pseudobulk_de

    path, _ = cells
    config = pseudobulk_config(method)
    spec = specification(
        path,
        "h5ad",
        [
            task(
                "pseudobulk_de",
                ["Q04"],
                {"config": config},
                {"data": {"input": "source"}},
            )
        ],
    )
    root = tmp_path / "store"
    run = run_research(spec, root)
    expected = run_pseudobulk_de(ad.read_h5ad(path), config=PseudobulkDEConfig(**config))
    result = read_output(root, run)
    pd.testing.assert_frame_equal(result, expected)
    method_used = "welch_logcpm_n3plus" if method == "welch_logcpm" else method
    assert result.method.eq(method_used).all()
    assert result.inference_level.eq("sample_level").all()
    assert result.n_experimental_units_condition1.eq(4).all()
    assert result.n_experimental_units_condition2.eq(4).all()
    assert not result.pseudoreplication_warning.any()
    design = read_output(root, run, output="design")
    assert design["experimental_unit_col"] == "patient"
    assert run["scientific_validation"] == "NOT_EVALUATED"
    assert run["feedback"]["research_status"] == "REVIEW_REQUIRED"
    assert "sclucid" not in ad.read_h5ad(path).uns


def test_pseudobulk_insufficient_units_preserves_empty_evidence_and_review(cells, tmp_path):
    path, _ = cells
    config = {**pseudobulk_config("welch_logcpm"), "min_samples_per_condition": 5}
    spec = specification(
        path,
        "h5ad",
        [
            task(
                "pseudobulk_de",
                ["Q04"],
                {"config": config},
                {"data": {"input": "source"}},
            )
        ],
    )
    root = tmp_path / "store"
    run = run_research(spec, root)
    assert read_output(root, run).empty
    assert run["tasks"]["evidence"]["summary"]["table"]["rows"] == 0
    assert any(
        action["reason"] == "coverage_or_estimability" for action in run["feedback"]["actions"]
    )
    assert run["scientific_validation"] == "NOT_EVALUATED"
    assert run["feedback"]["research_status"] == "REVIEW_REQUIRED"


@pytest.mark.parametrize(
    "override",
    [
        {"method": "auto"},
        {"layer": None},
        {"use_raw": True},
        {"fallback_to_cell_level": True},
        {"typo": 3},
        {"experimental_unit_col": None},
    ],
)
def test_pseudobulk_ambiguous_design_or_fallback_is_blocked_before_writing(
    cells, tmp_path, override
):
    path, _ = cells
    config = {**pseudobulk_config("welch_logcpm"), **override}
    spec = specification(
        path,
        "h5ad",
        [
            task(
                "pseudobulk_de",
                ["Q04"],
                {"config": config},
                {"data": {"input": "source"}},
            )
        ],
    )
    before = deepcopy(spec)
    root = tmp_path / "store"
    assert not plan_research(spec, root)["eligible"]
    with pytest.raises(ValueError, match="Eligibility"):
        run_research(spec, root)
    assert spec == before
    assert not root.exists()
