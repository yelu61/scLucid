"""Research interpretations and figures stay bound to actual immutable evidence."""

from copy import deepcopy

import pandas as pd
import pytest

from scLucid.research import (
    export_research_review,
    read_research_review,
    read_task_output,
    run_research,
)
from scLucid.research.store import IntegrityError, file_record
from scLucid.utils._table_io import read_table
from tests.research.test_de_workflow import de_study as _de_study
from tests.research.test_workflow import study as _study

study = _study
de_study = _de_study


def expression_figures():
    return [
        {
            "id": "de",
            "kind": "volcano",
            "title": "Declared DE contrast",
            "axis_label": "Treatment − control logCPM",
            "caption": "All tested genes; no inference recomputed",
            "evidence": {"task_id": "de", "output": "table", "where": {}},
            "effect_col": "log2fc",
            "q_col": "pvals_adj",
            "q_threshold": 0.05,
            "min_abs_effect": 0.5,
        },
        {
            "id": "ora",
            "kind": "enrichment",
            "title": "Full eligible ORA family",
            "axis_label": "−log10(adjusted P)",
            "caption": "All eligible terms, including nonsignificant terms",
            "evidence": {"task_id": "enrichment", "output": "table", "where": {}},
            "label_col": "term",
            "q_col": "q_value",
            "q_threshold": 0.05,
        },
    ]


def test_de_figures_retain_complete_test_families(de_study, tmp_path):
    spec, store = de_study
    run = run_research(spec, store)
    output = tmp_path / "de_review"
    finding = {
        "id": "null",
        "question": "Are any terms below the declared threshold?",
        "assessment": "no_association_detected",
        "answer": "No terms reach q≤0.05; not evidence of equivalence",
        "evidence": [expression_figures()[1]["evidence"]],
        "limitations": ["Synthetic fixture"],
        "next_step": "Review independent evidence",
    }
    draft = export_research_review(
        store,
        run["run_id"],
        output,
        author="Test analyst",
        figures=expression_figures(),
        findings=[finding],
    )
    assert read_research_review(output) == draft
    volcano, ora = draft["figures"]
    assert volcano["coverage"]["rows"] == 5
    assert volcano["coverage"]["selected_up"] == 1
    assert volcano["coverage"]["selected_down"] == 0
    assert ora["coverage"]["displayed_terms"] == 2
    assert ora["coverage"]["significant_terms"] == 0
    assert len(ora["evidence"]["row_positions"]) == 2
    assert len(list(output.glob("figures/*"))) == 6
    finding["evidence"] = []
    with pytest.raises(ValueError, match="needs actual table evidence"):
        export_research_review(
            store,
            run["run_id"],
            tmp_path / "unbound_null",
            author="Test analyst",
            findings=[finding],
        )


@pytest.mark.parametrize(
    "fault", ["p_range", "duplicate_terms", "mixed_universe", "infinite_effect", "invalid_cutoff"]
)
def test_expression_plot_rejects_ambiguous_sources(tmp_path, fault):
    from scLucid.research.review import _plot

    frame = pd.DataFrame(
        {
            "gene": ["A", "B"],
            "term": ["set1", "set2"],
            "log2fc": [-1.0, 0.5],
            "pvals_adj": [0.02, 0.1],
            "q_value": [0.1, 0.3],
            "background_sha256": ["same", "same"],
        }
    )
    recipe = expression_figures()[
        0 if fault in {"p_range", "infinite_effect", "invalid_cutoff"} else 1
    ]
    if fault == "p_range":
        frame.loc[0, "pvals_adj"] = -0.1
    elif fault == "duplicate_terms":
        frame["term"] = "duplicate"
    elif fault == "mixed_universe":
        frame.loc[0, "background_sha256"] = "different"
    elif fault == "infinite_effect":
        frame.loc[0, "log2fc"] = float("inf")
    else:
        recipe["min_abs_effect"] = -1
    with pytest.raises(ValueError):
        _plot(frame, recipe, tmp_path / "invalid")
    assert not list(tmp_path.iterdir())


def declarations():
    reference = {"task_id": "effects", "output": "state", "where": {"group": "A"}}
    return {
        "findings": [
            {
                "id": "state",
                "question": "Does the declared score differ?",
                "assessment": "observed_association",
                "answer": "Review the paired estimate and interval.",
                "evidence": [reference],
                "limitations": ["Synthetic data; no causal evidence"],
                "next_step": "Review coverage and an independent cohort",
            },
            {
                "id": "mechanism",
                "question": "Is a causal mechanism established?",
                "assessment": "not_assessed",
                "answer": "No causal assay is available.",
                "evidence": [],
                "limitations": ["Expression alone is insufficient"],
                "next_step": "Design a perturbation experiment",
            },
        ],
        "figures": [
            {
                "id": "paired",
                "kind": "paired",
                "title": "Fixed score in A",
                "axis_label": "Score (declared units)",
                "caption": "Actual paired units; no interpolation of missing measurements.",
                "evidence": {
                    "task_id": "features",
                    "output": "table",
                    "where": {"population": "A"},
                },
                "unit_col": "patient",
                "condition_col": "condition",
                "value_col": "score",
                "conditions": ["before", "after"],
            },
            {
                "id": "effects",
                "kind": "effects",
                "title": "Paired score effect",
                "axis_label": "After minus before",
                "caption": "Supplied estimates and confidence intervals.",
                "evidence": reference,
                "label_col": "group",
            },
        ],
    }


def test_export_links_rows_preserves_runs_and_does_not_approve(study, tmp_path):
    spec, store, _ = study
    run = run_research(spec, store)
    original = file_record(store / "runs" / run["run_id"] / "run.json")
    output = tmp_path / "review"
    draft = export_research_review(
        store, run["run_id"], output, author="Test analyst", **declarations()
    )
    assert read_research_review(output) == draft
    assert draft["research_status"] == "REVIEW_REQUIRED"
    assert draft["scientific_validation"] == "NOT_EVALUATED"
    assert draft["figures"][0]["coverage"]["complete_pairs"] == 6
    ref = draft["findings"][0]["evidence"][0]
    source = read_task_output(store, run["run_id"], "effects", "state")
    assert source.iloc[ref["row_positions"]].group.tolist() == ["A"]
    exported = pd.read_csv(
        output / draft["tables"][ref["table"]]["csv"], float_precision="round_trip"
    )
    numeric = source.select_dtypes(include="number").columns
    pd.testing.assert_frame_equal(exported[numeric], source[numeric], check_dtype=False)
    pd.testing.assert_frame_equal(
        read_table(output / draft["tables"][ref["table"]]["table_json"]), source
    )
    assert file_record(store / "runs" / run["run_id"] / "run.json") == original
    assert not list(output.rglob("*.h5ad"))
    for panel in draft["figures"]:
        assert all((output / path).stat().st_size > 0 for path in panel["files"].values())
    with pytest.raises(FileExistsError):
        export_research_review(store, run["run_id"], output, author="Test analyst")
    (output / "figures" / "paired.svg").write_text("changed")
    with pytest.raises(IntegrityError):
        read_research_review(output)


@pytest.mark.parametrize(
    "change",
    ["unknown_output", "empty_selector", "unbound_claim", "duplicate_pairs", "mixed_scales"],
)
def test_invalid_evidence_or_plot_does_not_publish(study, tmp_path, change):
    spec, store, _ = study
    run = run_research(spec, store)
    declaration = declarations()
    if change == "unknown_output":
        declaration["findings"][0]["evidence"][0]["output"] = "absent"
    elif change == "empty_selector":
        declaration["findings"][0]["evidence"][0]["where"] = {"group": "absent"}
    elif change == "unbound_claim":
        declaration["findings"][0]["evidence"] = []
    elif change == "duplicate_pairs":
        declaration["figures"][0]["evidence"]["where"] = {}
    else:
        declaration["figures"] = [deepcopy(declaration["figures"][1])]
        declaration["figures"][0]["evidence"] = {
            "task_id": "effects",
            "output": "table",
            "where": {"group": "A"},
        }
        declaration["figures"][0]["label_col"] = "score"
    with pytest.raises((ValueError, KeyError)):
        export_research_review(store, run["run_id"], tmp_path / "bad", author="Test", **declaration)
    assert not (tmp_path / "bad").exists()
    assert not list(tmp_path.glob(".bad-*"))


def test_review_verification_rejects_changed_source(study, tmp_path):
    spec, store, _ = study
    run = run_research(spec, store)
    output = tmp_path / "review"
    export_research_review(
        store, run["run_id"], output, author="Test", findings=declarations()["findings"]
    )
    path = store / run["tasks"]["effects"]["outputs"]["state"]["path"]
    path.write_text("changed")
    with pytest.raises(IntegrityError):
        read_research_review(output)


def test_draft_can_preserve_uninterpreted_run_without_claims(study, tmp_path):
    spec, store, _ = study
    run = run_research(spec, store)
    output = tmp_path / "review"
    draft = export_research_review(store, run["run_id"], output, author="Test")
    assert draft["findings"] == []
    assert "No interpretation supplied" in (output / "report.md").read_text()


def test_missing_patient_measurement_is_retained_in_figure_coverage(study, tmp_path):
    spec, store, obj = study
    obj.obs.loc[obj.obs.patient.eq("p0") & obj.obs.condition.eq("before"), "score"] = float("nan")
    obj.write_h5ad(spec["inputs"]["cells"]["path"])
    run = run_research(spec, store)
    draft = export_research_review(
        store, run["run_id"], tmp_path / "review", author="Test", **declarations()
    )
    assert draft["figures"][0]["coverage"] == {
        "units": 6,
        "complete_pairs": 5,
        "missing_measurements": 1,
    }
    assert len(draft["figures"][0]["evidence"]["row_positions"]) == 12


def test_cli_export_and_verify(study, tmp_path, capsys):
    from scLucid.research.__main__ import main

    spec, store, _ = study
    run = run_research(spec, store)
    destination = tmp_path / "cli_review"
    assert (
        main(
            [
                "export-review",
                run["run_id"],
                "--store",
                str(store),
                "--output",
                str(destination),
                "--author",
                "Test",
            ]
        )
        == 0
    )
    assert main(["verify-review", str(destination)]) == 0
    assert "REVIEW_REQUIRED" in capsys.readouterr().out
