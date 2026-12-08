"""Run synthetic Q04 pseudobulk DE → Q07 ORA, reuse, and an empty-selection revision.

From a checkout with scLucid dependencies available::

    PYTHONPATH=src python examples/02_key_api/research_expression.py \
        --output-dir /tmp/sclucid-expression-demo

The output directory must be new. Eight synthetic patients are the independent
units; cell counts are aggregated within each specimen. Selection thresholds
and their sensitivity revision are declared before executing either analysis.
These are engineering checks, with scientific validation NOT_EVALUATED.
"""

from __future__ import annotations

import argparse
import json
from copy import deepcopy
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from scLucid.research import plan_research, read_task_output, revise_research, run_research


def synthetic_data():
    rows = [
        {
            "sample": f"s{patient}",
            "patient": f"p{patient}",
            "condition": "control" if patient < 4 else "treatment",
        }
        for patient in range(8)
        for _ in range(6)
    ]
    counts = np.random.default_rng(67).poisson(20, size=(len(rows), 5)).astype(float)
    counts[24:, 0] += 20
    data = ad.AnnData(
        np.log1p(counts),
        obs=pd.DataFrame(rows, index=[f"cell_{i}" for i in range(len(rows))]),
        var=pd.DataFrame(index=[f"G{i}" for i in range(5)]),
    )
    data.layers["counts"] = counts
    return data


def specification(counts_path, collection_path):
    review = {
        "status": "accepted_with_limits",
        "evidence": "Synthetic counts and explicit independent patient IDs in this example",
        "limitations": ["Engineering fixture only; no biological or clinical validation"],
    }
    return {
        "schema_version": "research-v0.2",
        "catalog_version": "rq-v2-draft",
        "research": {
            "entry": "R-custom",
            "question": "Which synthetic genes and gene sets meet the declared condition comparison?",
            "intended_use": "descriptive_association",
            "alternatives": ["The planted expression change and sampling determine this fixture"],
            "unanswered": ["Biological relevance and independent replication"],
            "requires_malignancy": False,
        },
        "inputs": {
            name: {
                "path": str(path),
                "kind": kind,
                "provenance": {
                    "source": "research_expression.py synthetic fixture v1",
                    "evidence_role": "engineering demonstration",
                },
            }
            for name, path, kind in [
                ("cells", counts_path, "h5ad"),
                ("collection", collection_path, "json"),
            ]
        },
        "tasks": [
            {
                "id": "de",
                "adapter": "pseudobulk_de",
                "question_ids": ["Q04"],
                "inputs": {"data": {"input": "cells"}},
                "parameters": {
                    "config": {
                        "sample_col": "sample",
                        "condition_key": "condition",
                        "experimental_unit_col": "patient",
                        "contrasts": [["control", "treatment"]],
                        "method": "welch_logcpm",
                        "layer": "counts",
                        "use_raw": False,
                        "min_cells_per_sample": 2,
                        "min_samples_per_condition": 3,
                        "min_counts": 0,
                        "pseudocount": 0.5,
                        "fallback_to_cell_level": False,
                    }
                },
                "review": deepcopy(review),
            },
            {
                "id": "enrichment",
                "adapter": "de_enrichment",
                "question_ids": ["Q07"],
                "inputs": {
                    "table": {"task": "de", "output": "table"},
                    "design": {"task": "de", "output": "design"},
                    "collection": {"input": "collection"},
                },
                "parameters": {
                    "group": "all",
                    "condition1": "control",
                    "condition2": "treatment",
                    "q_column": "pvals_adj",
                    "q_threshold": 0.05,
                    "min_abs_effect": 0.5,
                    "direction": "up",
                    "collection_id": "synthetic-axes-v1",
                    "min_set_size": 1,
                    "max_set_size": 5,
                },
                "review": deepcopy(review),
            },
        ],
    }


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    requested = parser.parse_args().output_dir.expanduser()
    if requested.exists() or requested.is_symlink():
        parser.error("--output-dir must not already exist; choose a new directory")
    output = requested.resolve()
    output.mkdir(parents=True, exist_ok=False)
    counts_path, collection_path = output / "synthetic_cells.h5ad", output / "collection.json"
    synthetic_data().write_h5ad(counts_path)
    write_json(
        collection_path,
        {
            "collection_id": "synthetic-axes-v1",
            "gene_sets": {"planted_axis": ["G0", "G1"], "other_axis": ["G2", "G3"]},
        },
    )
    spec = specification(counts_path, collection_path)
    sensitivity = deepcopy(spec)
    sensitivity["tasks"][1]["parameters"]["min_abs_effect"] = 100.0
    write_json(output / "research_spec.json", spec)
    write_json(output / "prespecified_sensitivity.json", sensitivity)
    store = output / "store"
    plan = plan_research(spec, store)
    write_json(output / "plan.json", plan)
    if not plan["eligible"]:
        raise RuntimeError(f"Example plan blocked: {plan['checks']}")

    first = run_research(spec, store)
    repeated = run_research(spec, store)
    assert all(node["reused"] for node in repeated["nodes"].values())
    annotation = read_task_output(store, first["run_id"], "enrichment", "table")
    pd.testing.assert_frame_equal(
        annotation, read_task_output(store, repeated["run_id"], "enrichment", "table")
    )
    baseline = read_task_output(store, first["run_id"], "enrichment", "definition")
    assert baseline["genes"] == ["G0"]
    assert baseline["background"] == [f"G{i}" for i in range(5)]

    revised_spec = revise_research(
        store,
        first["run_id"],
        sensitivity,
        rationale="Prespecified effect-threshold sensitivity: 0.5 to 100 log2 units",
        decisions=[
            "Retain baseline and revised gene sets with their complete tested backgrounds",
            "Report empty selection without testing enrichment or relaxing the declared threshold",
        ],
    )
    write_json(output / "revised_research_spec.json", revised_spec)
    revised = run_research(revised_spec, store)
    assert revised["nodes"]["de"]["reused"]
    assert not revised["nodes"]["enrichment"]["reused"]
    assert revised["parent_run"]["run_id"] == first["run_id"]
    empty_annotation = read_task_output(store, revised["run_id"], "enrichment", "table")
    revised_definition = read_task_output(store, revised["run_id"], "enrichment", "definition")
    revised_audit = read_task_output(store, revised["run_id"], "enrichment", "audit")
    assert empty_annotation.empty and revised_definition["genes"] == []
    assert revised_definition["background"] == baseline["background"]
    assert revised_audit["status"] == "non_estimable"
    assert revised_audit["reason"] == "empty_selection"
    assert any(action["task_id"] == "enrichment" for action in revised["feedback"]["actions"])

    summary = {
        "scope": "Synthetic engineering demonstration",
        "scientific_validation": "NOT_EVALUATED",
        "baseline_selected_genes": baseline["genes"],
        "tested_background": baseline["background"],
        "annotation_rows": len(annotation),
        "revision_selection_status": revised_audit["selection_status"],
        "revision_annotation_status": revised_audit["status"],
        "revision_reason": revised_audit["reason"],
        "runs": {
            name: {
                "run_id": run["run_id"],
                "report": str(store / "runs" / run["run_id"] / "report.md"),
                "reused": {key: node["reused"] for key, node in run["nodes"].items()},
                "scientific_validation": run["scientific_validation"],
                "research_status": run["feedback"]["research_status"],
            }
            for name, run in [("first", first), ("repeat", repeated), ("revision", revised)]
        },
    }
    write_json(output / "demo_summary.json", summary)
    print(json.dumps({"summary": str(output / "demo_summary.json"), **summary}, indent=2))


if __name__ == "__main__":
    main()
