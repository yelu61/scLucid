"""Run reviewed states → sample-local clone summaries → explicit within-unit contrasts.

PYTHONPATH=src python examples/02_key_api/research_clones.py --output-dir /tmp/sclucid-clones-demo

The output directory must be new. Fixed synthetic lineage-barcode assignments
remain in the source, while a complete supplied cluster review supplies states
through a source-bound Q01 sidecar. Two units reuse clone names; multiple samples
at the same visit remain separate. Unknown calls, absent clones/states, missing
visits and empty observed samples remain visible. A contrast-only revision is
declared before execution. Numerical checks establish arithmetic and engineering
behavior, not verified clone identity, selection or a biological state transition.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from copy import deepcopy
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from scLucid.research import (
    plan_research,
    read_research_run,
    read_task_output,
    revise_research,
    run_research,
)

STATES = ["S1", "S2", "S_absent"]
PORTS = {
    "identity": {"review", "annotations", "audit"},
    "summary": {"table", "samples", "association", "cells", "clones", "audit"},
    "comparison": {"table", "clones", "contrasts", "audit"},
}
LIMIT = (
    "Synthetic declared barcode identities and supplied state review; no independently "
    "verified clones, patient-level inference, selection, ancestry or causal transition"
)


def synthetic_inputs():
    """Keep uncertain labels outside the fixed accepted universe and all denominators."""
    balanced = [(clone, state, 2) for clone in ["C1", "C2"] for state in ["S1", "S2"]]
    recipes = {
        "p1_pre": [
            ("C1", "S1", 4),
            ("C1", "Unresolved_state", 2),
            ("C2", "S2", 4),
            ("Unresolved_clone", "S1", 2),
            ("Unresolved_clone", "Unresolved_state", 1),
        ],
        "p1_pre_b": balanced,
        "p1_post": [("C1", "S2", 4), ("C2", "S1", 4)],
        "p2_pre": balanced,
        "p2_post": [("C1", "S1", 3), ("C1", "S2", 1)],
    }
    rows, reviews = [], []
    for sample, recipe in recipes.items():
        for clone, state, count in recipe:
            cluster = f"cluster_{state}"
            rows.extend(
                {
                    "sample": sample,
                    "patient": sample.split("_")[0],
                    "cluster": cluster,
                    "clone": clone,
                    "clone_status": "uncertain" if clone == "Unresolved_clone" else "accepted",
                    "clone_evidence": "Fixed synthetic barcode assignment; not an experimental measurement",
                }
                for _ in range(count)
            )
            reviews.append(
                {
                    "sample": sample,
                    "cluster": cluster,
                    "label": state,
                    "status": "uncertain" if state == "Unresolved_state" else "accepted",
                    "evidence_note": "Supplied synthetic cluster-state review; independent biology not evaluated",
                }
            )
    obs = pd.DataFrame(rows, index=[f"cell_{i:03d}" for i in range(len(rows))])
    matrix = sparse.csr_matrix(
        (np.ones(len(rows)), (np.arange(len(rows)), np.arange(len(rows)))),
        shape=(len(rows), 1000),
    )
    data = ad.AnnData(
        matrix, obs=obs, var=pd.DataFrame(index=[f"unused_G{i}" for i in range(1000)])
    )
    review = pd.DataFrame(reviews).drop_duplicates().reset_index(drop=True)
    samples = pd.DataFrame(
        [
            ("p1_pre", "p1", "baseline", "observed"),
            ("p1_pre_b", "p1", "baseline", "observed"),
            ("p1_post", "p1", "after", "observed"),
            ("p1_missing", "p1", "planned", "missing"),
            ("p1_empty", "p1", "empty_visit", "observed"),
            ("p2_pre", "p2", "baseline", "observed"),
            ("p2_post", "p2", "after", "observed"),
        ],
        columns=["sample_id", "unit_id", "visit_id", "status"],
    )
    clones = pd.DataFrame(
        [(unit, clone) for unit in ["p1", "p2"] for clone in ["C1", "C2", "C_absent"]],
        columns=["unit_id", "clone_id"],
    )
    return data, review, samples, clones


def specification(output):
    """Declare the full roster, accepted universes and exact three-field state overlay."""
    review = {
        "status": "accepted_with_limits",
        "evidence": "Prespecified synthetic cell assignments, full sample roster and supplied review",
        "limitations": [
            LIMIT,
            "Multiple specimens are never pooled or treated as independent units",
        ],
    }
    return {
        "schema_version": "research-v0.2",
        "catalog_version": "rq-v2-draft",
        "research": {
            "entry": "R-custom",
            "question": "How do declared clone abundances and reviewed state distributions differ between explicit samples?",
            "intended_use": "descriptive_association",
            "alternatives": [
                "Uncertain assignments",
                "Incomplete sampling",
                "Different state coverage",
            ],
            "unanswered": [
                "Clone accuracy",
                "Selection",
                "Ancestry",
                "Biological state transition",
            ],
            "requires_malignancy": False,
        },
        "inputs": {
            name: {
                "path": str(output / filename),
                "kind": kind,
                "provenance": {
                    "source": f"research_clones.py fixed synthetic fixture v1: {filename}",
                    "evidence_role": "engineering demonstration",
                },
            }
            for name, filename, kind in [
                ("cells", "cells.h5ad", "h5ad"),
                ("review", "state_review.json", "table"),
                ("samples", "samples.json", "table"),
                ("clones", "clone_inventory.json", "table"),
            ]
        },
        "tasks": [
            {
                "id": "identity",
                "adapter": "identity_review",
                "question_ids": ["Q01"],
                "inputs": {"data": {"input": "cells"}, "review": {"input": "review"}},
                "parameters": {
                    "sample_key": "sample",
                    "cluster_key": "cluster",
                    "key_added": "state",
                },
                "review": deepcopy(review),
            },
            {
                "id": "summary",
                "adapter": "clone_state_summary",
                "question_ids": ["Q10"],
                "inputs": {
                    "data": {"input": "cells"},
                    "samples": {"input": "samples"},
                    "clone_inventory": {"input": "clones"},
                    "annotations": {"task": "identity", "output": "annotations"},
                },
                "parameters": {
                    "sample_key": "sample",
                    "unit_key": "patient",
                    "clone_key": "clone",
                    "clone_status_key": "clone_status",
                    "clone_evidence_key": "clone_evidence",
                    "state_key": "state",
                    "state_status_key": "state_status",
                    "state_evidence_key": "state_evidence",
                    "annotation_columns": ["state", "state_status", "state_evidence"],
                    "states": STATES,
                    "min_clone_cells": 2,
                    "min_joint_cells": 4,
                    "clone_provenance": {
                        "definition": "Fixed synthetic barcode clone assignments with explicit uncertain calls",
                        "method": "synthetic_lineage_barcode_fixture",
                        "version": "1",
                        "source": "research_clones.py synthetic_inputs; no experimental barcode data",
                        "evidence_type": "lineage_barcode",
                        "namespace": "unit_local",
                        "cross_sample_identity": "Fixture fixes each unit's C1/C2 barcode mapping across samples; not independently verified",
                    },
                    "state_provenance": {
                        "definition": "Supplied S1/S2 cluster-state review with uncertainty and fixed absent state",
                        "method": "supplied_synthetic_cluster_review",
                        "version": "1",
                        "source": "state_review.json through source-bound identity_review annotations",
                        "origin": "external_fixed",
                    },
                },
                "review": deepcopy(review),
            },
            {
                "id": "comparison",
                "adapter": "clone_state_comparison",
                "question_ids": ["Q10"],
                "inputs": {
                    port: {"task": "summary", "output": port}
                    for port in ["table", "samples", "audit"]
                },
                "parameters": {
                    "contrasts": [
                        {"contrast_id": "p1_pair", "sample_from": "p1_pre", "sample_to": "p1_post"},
                        {"contrast_id": "p2_pair", "sample_from": "p2_pre", "sample_to": "p2_post"},
                        {
                            "contrast_id": "p1_missing",
                            "sample_from": "p1_pre",
                            "sample_to": "p1_missing",
                        },
                        {
                            "contrast_id": "p1_empty",
                            "sample_from": "p1_pre",
                            "sample_to": "p1_empty",
                        },
                    ],
                    "contrast_provenance": {
                        "definition": "Directed within-unit sample contrasts with complete clone/state universes",
                        "source": "Baseline and same-visit sensitivity both fixed before any execution",
                        "rationale": "Compare p1_pre→p1_post then p1_pre→p1_pre_b; retain p2 and unavailable endpoints without pooling visits",
                    },
                },
                "review": deepcopy(review),
            },
        ],
    }


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def fingerprint(path):
    content = path.read_bytes()
    return {"sha256": hashlib.sha256(content).hexdigest(), "bytes": len(content)}


def prepare_inputs(output):
    """Write every source and the contrast revision before either summary or comparison."""
    output = Path(output).resolve()
    output.mkdir(parents=True, exist_ok=False)
    data, review, samples, clones = synthetic_inputs()
    data.write_h5ad(output / "cells.h5ad")
    for name, table in [
        ("state_review", review),
        ("samples", samples),
        ("clone_inventory", clones),
    ]:
        table.to_json(output / f"{name}.json", orient="table", index=False)
    initial = specification(output)
    revision = deepcopy(initial)
    revision["tasks"][2]["parameters"]["contrasts"][0]["sample_to"] = "p1_pre_b"
    write_json(output / "research_spec.json", initial)
    write_json(output / "prespecified_revision.json", revision)
    return initial, revision


def verify_outputs(store, run_id, source, *, revised=False):
    """Read all ports publicly and compare counts and distances to independent arithmetic."""
    run = read_research_run(store, run_id)
    assert run["execution_status"] == "COMPLETED"
    assert run["scientific_validation"] == "NOT_EVALUATED"
    outputs = {
        task: {port: read_task_output(store, run_id, task, port) for port in record["outputs"]}
        for task, record in run["tasks"].items()
    }
    assert {task: set(ports) for task, ports in outputs.items()} == PORTS
    annotations = outputs["identity"]["annotations"]
    assert annotations.attrs["scLucid_annotations"]["source_h5ad"] == source
    assert annotations.state_status.eq("uncertain").sum() == 3
    summary = outputs["summary"]
    table, samples, cells = summary["table"], summary["samples"], summary["cells"]
    assert len(table) == 63 and len(samples) == 7 and len(cells) == 41
    assert len(summary["clones"]) == 6 and len(summary["association"]) == 7
    assert table.groupby(["sample_id", "clone_id"], observed=True).size().eq(3).all()
    assert set(table.state_id) == set(STATES)
    assert cells.clone_status.eq("uncertain").sum() == 3
    assert cells.state_status.eq("uncertain").sum() == 3
    assert cells.loc[cells.clone_status.eq("uncertain"), "clone_id"].eq("Unresolved_clone").all()
    assert cells.loc[cells.state_status.eq("uncertain"), "state_id"].eq("Unresolved_state").all()
    assert cells.joint_accepted.sum() == 36
    sample = samples.set_index("sample_id").loc["p1_pre"]
    for name, expected in {
        "n_cells": 13,
        "n_clone_accepted": 10,
        "n_state_accepted": 10,
        "n_joint_accepted": 8,
        "n_clone_uncertain": 3,
        "n_state_uncertain": 3,
        "n_both_uncertain": 1,
    }.items():
        assert sample[name] == expected
    c1 = table.loc[table.sample_id.eq("p1_pre") & table.clone_id.eq("C1")].set_index("state_id")
    assert c1.n_clone_cells.eq(6).all() and c1.n_clone_unknown_state.eq(2).all()
    np.testing.assert_allclose(c1.assigned_clone_fraction, 6 / 13)
    np.testing.assert_allclose(c1.clone_fraction_among_assigned, 6 / 10)
    np.testing.assert_allclose(c1.loc[STATES, "state_given_clone"].astype(float), [1, 0, 0])
    missing = table.loc[table.sample_id.eq("p1_missing")]
    empty = table.loc[table.sample_id.eq("p1_empty")]
    assert missing.n_cells.isna().all() and missing.status.eq("missing_sample").all()
    assert empty.n_cells.eq(0).all() and empty.status.eq("empty_sample").all()
    assert (
        missing.assigned_clone_fraction.isna().all() and empty.assigned_clone_fraction.isna().all()
    )
    absent = table.loc[
        table.clone_id.eq("C_absent") & ~table.sample_id.isin(["p1_missing", "p1_empty"])
    ]
    assert absent.assigned_clone_fraction.eq(0).all() and absent.abundance_eligible.all()
    assert absent.state_given_clone.isna().all() and not absent.eligible.any()
    association = summary["association"].set_index("sample_id")
    for name, expected in [("p1_pre", 1), ("p1_post", 1), ("p1_pre_b", 0), ("p2_pre", 0)]:
        np.testing.assert_allclose(float(association.loc[name, "cramers_v"]), expected, atol=1e-14)
    assert pd.isna(association.loc["p2_post", "cramers_v"])
    assert summary["audit"]["schema_version"] == "clone_state_summary_v1"
    assert summary["audit"]["scientific_validation"] == "NOT_EVALUATED"
    parameters = specification(Path("unused"))["tasks"][1]["parameters"].copy()
    parameters.pop("annotation_columns")
    assert summary["audit"]["parameters"] == parameters
    comparison = outputs["comparison"]
    assert len(comparison["table"]) == 36 and len(comparison["clones"]) == 12
    assert len(comparison["contrasts"]) == 4
    assert comparison["audit"]["schema_version"] == "clone_state_comparison_v1"
    assert comparison["audit"]["upstream_summary_id"] == summary["audit"]["summary_id"]
    clone_rows = comparison["clones"].set_index(["contrast_id", "clone_id"])
    p1 = clone_rows.loc[("p1_pair", "C1")]
    expected_js = float(np.sqrt(0.75 * np.log2(4 / 3))) if revised else 1.0
    np.testing.assert_allclose(float(p1.js_distance), expected_js, atol=1e-14)
    contrast = comparison["table"]
    p1_states = contrast.loc[
        contrast.contrast_id.eq("p1_pair") & contrast.clone_id.eq("C1")
    ].set_index("state_id")
    np.testing.assert_allclose(
        p1_states.loc[STATES, "delta_state_given_clone"].astype(float),
        [-0.5, 0.5, 0] if revised else [-1, 1, 0],
    )
    absent_endpoint = clone_rows.loc[("p2_pair", "C2")]
    assert absent_endpoint.abundance_eligible and not absent_endpoint.eligible
    assert absent_endpoint.delta_assigned_clone_fraction == -0.5
    assert pd.isna(absent_endpoint.js_distance)
    unavailable = comparison["clones"].loc[
        comparison["clones"].contrast_id.isin(["p1_missing", "p1_empty"])
    ]
    assert (
        unavailable.js_distance.isna().all()
        and unavailable.delta_assigned_clone_fraction.isna().all()
    )
    for task in ["summary", "comparison"]:
        assert outputs[task]["audit"]["scientific_validation"] == "NOT_EVALUATED"
        for value in outputs[task].values():
            if isinstance(value, pd.DataFrame):
                assert not {"pval", "pvalue", "pvals_adj", "selection", "is_sweep"} & set(value)
    assert any(action["task_id"] == "summary" for action in run["feedback"]["actions"])
    return run, outputs, float(p1.js_distance)


def compare_outputs(first, second, tasks):
    for task in tasks:
        for port, value in first[task].items():
            if isinstance(value, pd.DataFrame):
                pd.testing.assert_frame_equal(value, second[task][port])
            else:
                assert value == second[task][port]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    requested = parser.parse_args().output_dir.expanduser()
    if requested.exists() or requested.is_symlink():
        parser.error("--output-dir must not already exist; choose a new directory")
    output = requested.resolve()
    spec, proposed = prepare_inputs(output)
    sources = {path: fingerprint(path) for path in output.iterdir() if path.is_file()}
    source = sources[output / "cells.h5ad"]
    script_source = fingerprint(Path(__file__).resolve())
    store = output / "store"
    for label, design in [("initial", spec), ("contrast_revision", proposed)]:
        plan = plan_research(design, store)
        write_json(output / f"{label}_plan.json", plan)
        if not plan["eligible"]:
            raise RuntimeError(f"Prespecified plan blocked: {plan['checks']}")
    history, summaries, baseline, initial_run, implementation = {}, {}, None, None, None
    distances = {}
    for label in ["initial", "repeat", "contrast_revision"]:
        design = spec
        if label == "contrast_revision":
            design = revise_research(
                store,
                initial_run["run_id"],
                proposed,
                rationale="Prespecified p1 contrast changes from post sample to the separate same-visit sample",
                decisions=[
                    "Keep source cells, reviewed states, clone identities, inventories and thresholds fixed",
                    "Do not pool separate specimens or infer chronology from visit labels",
                    "Retain unknown, missing, empty and absent endpoints without invented zero state distributions",
                ],
            )
            write_json(output / "revised_research_spec.json", design)
        executed = run_research(design, store)
        run, outputs, distances[label] = verify_outputs(
            store, executed["run_id"], source, revised=label == "contrast_revision"
        )
        implementation = implementation or run["implementation"]
        assert implementation == run["implementation"]
        reuse = {task: node["reused"] for task, node in run["nodes"].items()}
        assert reuse == {
            task: label != "initial" and not (label == "contrast_revision" and task == "comparison")
            for task in PORTS
        }
        if label == "initial":
            baseline, initial_run = outputs, run
        else:
            compare_outputs(
                baseline, outputs, PORTS if label == "repeat" else ["identity", "summary"]
            )
        if label == "contrast_revision":
            assert run["parent_run"]["run_id"] == initial_run["run_id"]
        assert all(fingerprint(path) == value for path, value in history.items())
        for path in store.rglob("*"):
            if path.is_file():
                history[path] = fingerprint(path)
        summaries[label] = {
            "run_id": run["run_id"],
            "nodes_reused": reuse,
            "task_ports_read": sum(len(ports) for ports in outputs.values()),
            "research_status": run["feedback"]["research_status"],
            "scientific_validation": run["scientific_validation"],
        }
    assert all(fingerprint(path) == value for path, value in sources.items())
    assert fingerprint(Path(__file__).resolve()) == script_source
    assert not list(store.rglob("*.h5ad"))
    original = ad.read_h5ad(output / "cells.h5ad")
    assert not {"state", "state_status", "state_evidence"} & set(original.obs)
    assert not original.uns
    write_json(
        output / "historical_hashes.json",
        {str(path.relative_to(output)): value for path, value in history.items()},
    )
    summary = {
        "scientific_validation": "NOT_EVALUATED",
        "claim_boundary": LIMIT,
        "requires_malignancy": False,
        "sources_unchanged": True,
        "history_unchanged": True,
        "fixture": {"cells": 41, "samples": 7, "units": 2, "clones": 6, "states": 3},
        "baseline_p1_c1_js_distance": distances["initial"],
        "revision_p1_c1_js_distance": distances["contrast_revision"],
        "source_digest": implementation["source_digest"],
        "script_source": script_source,
        "source_h5ad": source,
        "sources": {str(path.relative_to(output)): value for path, value in sources.items()},
        "runs": summaries,
    }
    write_json(output / "demo_summary.json", summary)
    print(
        json.dumps(
            {
                "summary": str(output / "demo_summary.json"),
                "scientific_validation": "NOT_EVALUATED",
                "task_ports_read": 39,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
