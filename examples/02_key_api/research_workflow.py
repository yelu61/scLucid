"""Run a synthetic R/Q graph, verified cache reuse and an explicit review revision.

From a checkout with the scLucid dependencies available::

    PYTHONPATH=src python examples/02_key_api/research_workflow.py \
        --output-dir /tmp/sclucid-research-demo

The output directory must not exist. All observations, expression measurements
and review declarations are synthetic engineering fixtures. This example does
not analyze a real study or establish biological or clinical findings.
"""

from __future__ import annotations

import argparse
import json
from copy import deepcopy
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from scLucid.research import (
    plan_research,
    read_task_output,
    revise_research,
    run_research,
)


def synthetic_data():
    """Create six paired units with two observed populations and a fixed score."""
    rows = []
    for patient in range(6):
        for visit, condition in enumerate(["before", "after"]):
            n_cells = 12 + patient
            population_a = 3 + patient % 3 + visit
            for cell in range(n_cells):
                rows.append(
                    {
                        "sample": f"p{patient}_{condition}",
                        "patient": f"p{patient}",
                        "condition": condition,
                        "population": "A" if cell < population_a else "B",
                        "fixed_score": patient / 10 + visit * (patient + 1) / 8 + cell / 20,
                    }
                )
    observations = pd.DataFrame(rows, index=[f"cell_{i}" for i in range(len(rows))])
    counts = np.random.default_rng(51).poisson(2, size=(len(rows), 3)).astype(float)
    obj = ad.AnnData(
        np.log1p(counts), obs=observations, var=pd.DataFrame(index=["GENE_A", "GENE_B", "GENE_C"])
    )
    obj.layers["counts"] = counts
    return obj


def research_specification(input_path):
    """Declare measurement, design and reviews without automatic scientific approval."""
    review = {
        "status": "accepted_with_limits",
        "evidence": "Synthetic construction in this example; patient/sample roles are explicit",
        "limitations": ["Engineering fixture only; no biological validation"],
        "measurement": {
            "definition": "fixed_score v1: patient/10 + visit*(patient+1)/8 + cell/20",
            "origin": "external_fixed",
            "evaluation_role": "development",
        },
    }
    return {
        "schema_version": "research-v0.2",
        "catalog_version": "rq-v2-draft",
        "research": {
            "entry": "R-custom",
            "question": "How do composition, fixed scores and measured RNA coverage appear in this fixture?",
            "intended_use": "descriptive_association",
            "alternatives": ["Sampling and measurement coverage can affect the observed summaries"],
            "unanswered": ["Biological mechanisms, protein abundance and clinical effects"],
            "requires_malignancy": False,
        },
        "inputs": {
            "cells": {
                "path": str(input_path),
                "kind": "h5ad",
                "provenance": {
                    "source": "research_workflow.py synthetic generator v1",
                    "evidence_role": "engineering demonstration",
                },
            },
        },
        "tasks": [
            {
                "id": "features",
                "adapter": "population_features",
                "question_ids": ["Q03", "Q06"],
                "inputs": {"data": {"input": "cells"}},
                "parameters": {
                    "sample_col": "sample",
                    "population_col": "population",
                    "score_keys": ["fixed_score"],
                    "metadata_cols": ["patient", "condition"],
                    "min_cells": 2,
                    "pseudocount": 0.5,
                    "denominator": "all generated cells in each synthetic sample",
                },
                "review": deepcopy(review),
            },
            {
                "id": "effects",
                "adapter": "population_comparison",
                "question_ids": ["Q03", "Q06"],
                "inputs": {"table": {"task": "features", "output": "table"}},
                "parameters": {
                    "sample_col": "sample",
                    "population_col": "population",
                    "score_keys": ["fixed_score"],
                    "condition_col": "condition",
                    "experimental_unit_col": "patient",
                    "pairing_col": "patient",
                    "method": "paired_t",
                    "contrasts": [["before", "after"]],
                    "min_samples_per_condition": 3,
                },
                "review": deepcopy(review),
            },
            {
                "id": "coverage",
                "adapter": "target_coverage",
                "question_ids": ["Q15"],
                "inputs": {"data": {"input": "cells"}},
                "parameters": {
                    "targets": ["GENE_A", "UNMEASURED_TARGET"],
                    "sample_col": "sample",
                    "population_col": "population",
                    "experimental_unit_col": "patient",
                    "layer": "counts",
                    "expression_threshold": 0,
                    "min_cells": 2,
                    "reference_role": "synthetic RNA counts only; normal reference unavailable",
                },
                "review": deepcopy(review),
            },
        ],
    }


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    requested = args.output_dir.expanduser()
    if requested.exists() or requested.is_symlink():
        parser.error("--output-dir must not already exist; choose a new directory")
    output = requested.resolve()
    output.mkdir(parents=True, exist_ok=False)
    input_path = output / "synthetic_cells.h5ad"
    synthetic_data().write_h5ad(input_path)
    spec = research_specification(input_path)

    # Prespecify the sensitivity before looking at either run's effect estimates.
    sensitivity = deepcopy(spec)
    sensitivity["tasks"][1]["parameters"]["min_samples_per_condition"] = 5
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
    effects = read_task_output(store, first["run_id"], "effects", "table")
    pd.testing.assert_frame_equal(
        effects, read_task_output(store, repeated["run_id"], "effects", "table")
    )
    coverage = read_task_output(store, first["run_id"], "coverage", "table")
    assert coverage.loc[coverage.target.eq("UNMEASURED_TARGET"), "fraction_detected"].isna().all()

    # An explicit review records why a revision is run. It never optimizes p-values.
    revised_spec = revise_research(
        store,
        first["run_id"],
        sensitivity,
        rationale="Prespecified coverage sensitivity: require five rather than three paired units",
        decisions=[
            "Retain the original run and all estimates, regardless of significance",
            "Keep unmeasured target coverage missing and leave normal-reference evidence unresolved",
        ],
    )
    write_json(output / "revised_research_spec.json", revised_spec)
    revised = run_research(revised_spec, store)
    assert revised["nodes"]["features"]["reused"]
    assert revised["nodes"]["coverage"]["reused"]
    assert not revised["nodes"]["effects"]["reused"]
    assert revised["parent_run"]["run_id"] == first["run_id"]

    summary = {
        "scope": "Synthetic engineering demonstration; no biological validation",
        "specification": str(output / "research_spec.json"),
        "effect_rows": len(effects),
        "coverage_status_counts": {
            str(k): int(v) for k, v in coverage.status.value_counts().items()
        },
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
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
