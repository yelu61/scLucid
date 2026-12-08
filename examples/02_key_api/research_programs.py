"""Run synthetic Q05 discovery, frozen Q06/Q14 measurement and Q07 annotation.

From a checkout with the scLucid dependencies available::

    PYTHONPATH=src python examples/02_key_api/research_programs.py \
        --output-dir /tmp/sclucid-program-demo

The output directory must not exist. This example uses NMF, sparse Poisson
counts, invented genes and planted selection labels. Its review declarations
apply only to this construction. Disjoint synthetic identifiers and a passing
engineering run do not establish biological validity or model transport.
"""

from __future__ import annotations

import argparse
import json
from copy import deepcopy
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from scLucid.research import (
    plan_research,
    read_task_output,
    revise_research,
    run_research,
)


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def synthetic_inputs(output):
    """Create two discovery units and six disjoint query units with known labels."""
    rng = np.random.default_rng(17)
    genes = [f"toy_gene_{i}" for i in range(8)]
    spectra = np.array([[12, 9, 10, 2, 1, 1, 3, 2], [1, 2, 1, 10, 12, 9, 2, 3]])
    pieces = []
    for unit, n_cells in enumerate([24, 24, 12, 24, 24, 12, 24, 24]):
        condition = "discovery" if unit < 2 else ("A" if unit < 5 else "B")
        usage = rng.uniform(0.2, 2, (n_cells, 2))
        usage[:, unit % 2 if unit < 2 else int(condition == "B")] *= 1.5
        counts = sparse.csr_matrix(rng.poisson(usage @ spectra).astype(float))
        observations = pd.DataFrame(
            {
                "sample": f"sample_{unit}",
                "patient": f"unit_{unit}",
                "condition": condition,
                "planted_selected": True,
            },
            index=[f"unit_{unit}_cell_{cell}" for cell in range(n_cells)],
        )
        obj = ad.AnnData(counts, obs=observations, var=pd.DataFrame(index=genes))
        obj.layers["counts"] = obj.X.copy()
        pieces.append(obj)
    discovery, query = ad.concat(pieces[:2]), ad.concat(pieces[2:])
    discovery.write_h5ad(output / "discovery.h5ad")
    query.write_h5ad(output / "query.h5ad")
    metadata = (
        query.obs[["sample", "patient", "condition"]]
        .drop_duplicates()
        .rename(columns={"sample": "sample_id", "patient": "patient_id"})
    )
    metadata.to_json(output / "query_metadata.json", orient="table")
    write_json(
        output / "toy_collection.json",
        {
            "gene_sets": {"planted_axis_A": genes[:3], "planted_axis_B": genes[3:6]},
            "background": genes,
        },
    )
    return genes


def research_specification(output, genes):
    """Declare the fixed basis, selection review and independent identifier roles."""
    review = {
        "status": "accepted_with_limits",
        "evidence": "Generator v1 explicitly plants selected cells and specimen/unit identities",
        "limitations": ["Synthetic construction only; no biological validation"],
        "malignancy": {
            "status": "accepted",
            "evidence": "planted_selected is a toy selection label, not a malignancy inference",
        },
    }

    def task(name, adapter, questions, inputs, parameters):
        task_review = deepcopy(review)
        if "Q06" in questions:
            task_review["measurement"] = {
                "definition": "Frozen count-space program usage; summary rules recorded by runtime",
                "origin": "frozen_discovery",
                "evaluation_role": "independent_evaluation",
            }
        return {
            "id": name,
            "adapter": adapter,
            "question_ids": questions,
            "inputs": inputs,
            "parameters": parameters,
            "review": task_review,
        }

    inputs = {}
    for name, filename, kind in [
        ("discovery", "discovery.h5ad", "h5ad"),
        ("query", "query.h5ad", "h5ad"),
        ("metadata", "query_metadata.json", "table"),
        ("collection", "toy_collection.json", "json"),
    ]:
        inputs[name] = {
            "path": str(output / filename),
            "kind": kind,
            "provenance": {
                "source": "research_programs.py sparse Poisson generator v1",
                "evidence_role": "synthetic engineering demonstration",
            },
        }
    return {
        "schema_version": "research-v0.2",
        "catalog_version": "rq-v2-draft",
        "research": {
            "entry": "R02",
            "question": "How do frozen program measurements behave in disjoint synthetic units?",
            "intended_use": "descriptive_association",
            "alternatives": ["Sampling and coverage rules can alter the estimable unit set"],
            "unanswered": ["Biological meaning, recurrence, causality and assay transport"],
            "requires_malignancy": True,
        },
        "inputs": inputs,
        "tasks": [
            task(
                "discover",
                "program_discovery",
                ["Q05"],
                {"data": {"input": "discovery"}},
                {
                    "config": {
                        "sample_key": "sample",
                        "patient_key": "patient",
                        "malignant_key": "planted_selected",
                        "discovery_patients": ["unit_0", "unit_1"],
                        "cells_per_patient": 20,
                        "genes": genes,
                        "species": "synthetic",
                        "assay": "synthetic counts",
                        "selection_note": "Reviewed planted cells and all eight invented genes",
                        "counts_provenance": "Seed 17 Poisson mixture; no real project data",
                        "ranks": [2],
                        "selected_rank": 2,
                        "rank_selection_reason": "Two planted generator components; no rank search",
                        "layer": "counts",
                        "method": "nmf",
                        "min_cells": 5,
                        "balanced": True,
                        "random_state": 11,
                        "sampling_random_state": 19,
                        "n_restarts": 1,
                        "max_iter": 2000,
                        "max_relative_error": None,
                        "zero_variance_policy": "error",
                    }
                },
            ),
            task(
                "freeze",
                "program_freeze",
                ["Q05"],
                {"model": {"task": "discover", "output": "model"}},
                {"definition_note": "Frozen synthetic NMF basis v1; discovery units 0 and 1"},
            ),
            task(
                "project",
                "program_projection",
                ["Q06", "Q14"],
                {
                    "data": {"input": "query"},
                    "reference": {"task": "freeze", "output": "reference"},
                },
                {
                    "evaluation_role": "independent_evaluation",
                    "config": {
                        "sample_key": "sample",
                        "patient_key": "patient",
                        "malignant_key": "planted_selected",
                        "layer": "counts",
                        "species": "synthetic",
                        "assay": "synthetic counts",
                        "min_cells": 5,
                        "min_gene_coverage": 1.0,
                        "min_spectrum_coverage": 1.0,
                        "max_relative_error": None,
                        "allow_assay_mismatch": False,
                        "max_iter": 2000,
                        "tol": 1e-6,
                    },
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
                {
                    "evaluation_role": "independent_evaluation",
                    "min_cells": 5,
                    "min_valid_fraction": 0.8,
                    "active_threshold": None,
                },
            ),
            task(
                "effects",
                "program_comparison",
                ["Q06"],
                {
                    "features": {"task": "measure", "output": "features"},
                    "reference": {"task": "freeze", "output": "reference"},
                },
                {
                    "evaluation_role": "independent_evaluation",
                    "condition_col": "condition",
                    "contrasts": [["A", "B"]],
                    "method": "welch",
                    "min_samples_per_condition": 3,
                },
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
                    "config": {
                        "resource_name": "invented planted gene sets",
                        "resource_version": "1",
                        "resource_species": "synthetic",
                        "top_n": 3,
                        "min_set_size": 1,
                        "max_set_size": 8,
                        "fdr": 0.05,
                    }
                },
            ),
        ],
    }


def verified_outputs(store, run):
    """Read artifacts through the public integrity-checking output interface."""
    outputs = {}
    for task, ports in {
        "discover": ["model", "sampling", "diagnostics"],
        "freeze": ["reference", "catalogue", "definition"],
        "project": ["projection", "coverage", "evaluation"],
        "measure": ["features", "table", "coverage", "measurement"],
        "effects": ["table", "measurement"],
        "interpret": ["annotation", "enrichment", "annotations"],
    }.items():
        outputs[task] = {port: read_task_output(store, run["run_id"], task, port) for port in ports}
    return outputs


def status_counts(table):
    return {str(key): int(value) for key, value in table.status.value_counts().items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    requested = args.output_dir.expanduser()
    if requested.exists() or requested.is_symlink():
        parser.error("--output-dir must not already exist; choose a new directory")
    output = requested.resolve()
    output.mkdir(parents=True, exist_ok=False)
    spec = research_specification(output, synthetic_inputs(output))

    # Prespecify a coverage sensitivity before fitting or inspecting comparisons.
    sensitivity = deepcopy(spec)
    next(task for task in sensitivity["tasks"] if task["id"] == "measure")["parameters"][
        "min_cells"
    ] = 20
    write_json(output / "research_spec.json", spec)
    write_json(output / "prespecified_sensitivity.json", sensitivity)
    store = output / "store"
    plan = plan_research(spec, store)
    write_json(output / "plan.json", plan)
    if not plan["eligible"]:
        raise RuntimeError(f"Example plan blocked: {plan['checks']}")

    first = run_research(spec, store)
    repeated = run_research(spec, store)
    baseline = verified_outputs(store, first)
    cached = verified_outputs(store, repeated)
    assert all(node["reused"] for node in repeated["nodes"].values())
    pd.testing.assert_frame_equal(baseline["effects"]["table"], cached["effects"]["table"])

    revised_spec = revise_research(
        store,
        first["run_id"],
        sensitivity,
        rationale="Prespecified sample coverage sensitivity: require 20 instead of 5 cells",
        decisions=[
            "Retain both runs and all estimates, regardless of significance",
            "Keep insufficient coverage missing; do not replace missing scores with zero",
            "Keep the frozen discovery basis and held-out query units unchanged",
        ],
    )
    write_json(output / "revised_research_spec.json", revised_spec)
    revised = run_research(revised_spec, store)
    changed = verified_outputs(store, revised)
    expected_reuse = {
        "discover": True,
        "freeze": True,
        "project": True,
        "measure": False,
        "effects": False,
        "interpret": True,
    }
    assert {name: node["reused"] for name, node in revised["nodes"].items()} == expected_reuse
    assert revised["parent_run"]["run_id"] == first["run_id"]
    evaluation = baseline["project"]["evaluation"]
    assert all(evaluation[key] == [] for key in ["unit_overlap", "sample_overlap", "cell_overlap"])
    assert evaluation["discovery_patient_ids"] == ["unit_0", "unit_1"]
    assert evaluation["query_patient_ids"] == [f"unit_{i}" for i in range(2, 8)]
    definition_id = baseline["freeze"]["definition"]["definition_id"]
    for outputs in [baseline, cached, changed]:
        assert outputs["freeze"]["definition"]["definition_id"] == definition_id
        for task in ["measure", "effects"]:
            assert outputs[task]["measurement"]["definition_id"] == definition_id
    assert (
        baseline["measure"]["measurement"]["feature_definition"]
        != changed["measure"]["measurement"]["feature_definition"]
    )
    low_coverage = changed["measure"]["coverage"].query("reason == 'insufficient_valid_cells'")
    assert len(low_coverage) == 4 and low_coverage.mean_usage_fraction.isna().all()
    assert baseline["effects"]["table"].n_samples_condition1.eq(3).all()
    assert baseline["effects"]["table"].n_samples_condition2.eq(3).all()
    assert changed["effects"]["table"].status.eq("insufficient_samples").all()

    summary = {
        "scope": "Synthetic engineering demonstration; biological validation NOT_EVALUATED",
        "method": "nmf",
        "specification": str(output / "research_spec.json"),
        "frozen_definition_id": definition_id,
        "evaluation": evaluation,
        "annotation_enrichment_rows": len(baseline["interpret"]["enrichment"]),
        "runs": {
            name: {
                "run_id": run["run_id"],
                "report": str(store / "runs" / run["run_id"] / "report.md"),
                "reused": {key: node["reused"] for key, node in run["nodes"].items()},
                "feature_definition": outputs["measure"]["measurement"]["feature_definition"],
                "feature_status_counts": status_counts(outputs["measure"]["coverage"]),
                "comparison_status_counts": status_counts(outputs["effects"]["table"]),
                "verified_directories": {
                    task: str(outputs[task][port])
                    for task, port in [
                        ("discover", "model"),
                        ("freeze", "reference"),
                        ("project", "projection"),
                        ("measure", "features"),
                        ("interpret", "annotation"),
                    ]
                },
                "scientific_validation": run["scientific_validation"],
            }
            for name, run, outputs in [
                ("baseline", first, baseline),
                ("repeat", repeated, cached),
                ("sensitivity", revised, changed),
            ]
        },
    }
    write_json(output / "demo_summary.json", summary)
    print(json.dumps(summary, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
