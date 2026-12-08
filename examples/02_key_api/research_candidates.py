"""Run native marker candidates, exact cache reuse and a declared resource revision.

From a checkout with scLucid dependencies available::

    PYTHONPATH=src python examples/02_key_api/research_candidates.py \
        --output-dir /tmp/sclucid-candidates-demo

The output directory must be new. Two synthetic populations express A1/A2 or
B1/B2 in each of two samples. Missing positive and negative markers remain in
the evidence. Both resource versions are written before the first run; version
2 changes only the version identifier, so recomputation must preserve scores.
All candidates require review. Scientific validation remains NOT_EVALUATED.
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

from scLucid.research import plan_research, read_task_output, revise_research, run_research

EXPRESSION_PROVENANCE = (
    "Synthetic unintegrated expression: log1p(counts / row_sum * 10000); "
    "counts are invented for an engineering demonstration"
)


def synthetic_data():
    """Create crossed sample/population groups with explicitly normalized expression."""
    rows, values = [], []
    for cluster in range(2):
        for sample in range(2):
            for cell in range(3):
                counts = [0, 0, 0, 0, 4]
                counts[2 * cluster] = 8 + sample + cell
                counts[2 * cluster + 1] = 6 + sample + cell
                values.append(counts)
                rows.append({"cluster": str(cluster), "sample": f"sample_{sample}"})
    counts = np.asarray(values, dtype=np.int64)
    expression = sparse.csr_matrix(np.log1p(counts / counts.sum(axis=1, keepdims=True) * 10000))
    data = ad.AnnData(
        expression.copy(),
        obs=pd.DataFrame(rows, index=[f"cell_{i}" for i in range(len(rows))]),
        var=pd.DataFrame(index=["A1", "A2", "B1", "B2", "Housekeeping"]),
    )
    data.layers["counts"] = sparse.csr_matrix(counts)
    data.layers["log1p"] = expression
    return data


def marker_resource():
    """Declare measured signatures and deliberately unavailable resource markers."""
    return {
        "resource_id": "synthetic-two-populations",
        "version": "1",
        "species": "synthetic",
        "case_sensitive": True,
        "candidates": [
            {"label": "Type_A", "positive": ["A1", "A2", "A_MISSING"], "negative": ["B1", "B2"]},
            {"label": "Type_B", "positive": ["B1", "B2"], "negative": ["A1", "A2"]},
            {
                "label": "Unmeasured_candidate",
                "positive": ["MISSING_POSITIVE"],
                "negative": ["MISSING_NEGATIVE"],
            },
        ],
    }


def specification(output):
    """Declare the expression source, local resource and all native scoring thresholds."""
    return {
        "schema_version": "research-v0.2",
        "catalog_version": "rq-v2-draft",
        "research": {
            "entry": "R-custom",
            "question": "Which marker candidates are supported for these synthetic clusters?",
            "intended_use": "descriptive_association",
            "alternatives": [
                "The planted expression profiles determine this engineering fixture",
                "Missing markers limit candidate coverage",
            ],
            "unanswered": [
                "Reviewed cell identity",
                "Biological validity",
                "Independent sample-level replication",
            ],
            "requires_malignancy": False,
        },
        "inputs": {
            name: {
                "path": str(output / filename),
                "kind": kind,
                "provenance": {
                    "source": f"research_candidates.py synthetic fixture: {filename}",
                    "evidence_role": "engineering demonstration",
                },
            }
            for name, filename, kind in [
                ("cells", "cells.h5ad", "h5ad"),
                ("markers", "markers_v1.json", "json"),
            ]
        },
        "tasks": [
            {
                "id": "candidates",
                "adapter": "marker_candidates",
                "question_ids": ["Q01"],
                "inputs": {"data": {"input": "cells"}, "resource": {"input": "markers"}},
                "parameters": {
                    "config": {
                        "cluster_key": "cluster",
                        "sample_col": "sample",
                        "species": "synthetic",
                        "layer": "log1p",
                        "use_raw": False,
                        "expression_provenance": EXPRESSION_PROVENANCE,
                        "method": "auroc_consensus",
                        "min_overlap": 2,
                        "min_confidence": 0.25,
                        "min_score_margin": 0.05,
                        "min_marker_coverage": 0.5,
                        "min_detection": 0.25,
                        "min_auc": 0.6,
                        "marker_summary": "mean",
                        "min_support_fraction": 0.5,
                        "negative_penalty": 0.25,
                    }
                },
                "review": {
                    "status": "accepted_with_limits",
                    "evidence": "Explicit synthetic engineering design; candidate identities remain unreviewed",
                    "limitations": [
                        "Uncalibrated descriptive marker evidence; no identity, clinical or biological validation"
                    ],
                },
            }
        ],
    }


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def verified_outputs(store, run, expected_resource):
    """Read all outputs publicly and keep review and provenance boundaries explicit."""
    assert run["execution_status"] == "COMPLETED"
    assert run["scientific_validation"] == "NOT_EVALUATED"
    ports = run["tasks"]["candidates"]["outputs"]
    assert set(ports) == {
        "table",
        "genes",
        "candidates",
        "sample_markers",
        "coverage",
        "resource",
        "audit",
    }
    assert all(port["kind"] != "cell_annotations" for port in ports.values())
    outputs = {port: read_task_output(store, run["run_id"], "candidates", port) for port in ports}
    assert outputs["table"].marker_label.tolist() == ["Type_A", "Type_B"]
    assert outputs["table"].needs_review.all()
    assert outputs["table"].status.eq("review_required").all()
    assert outputs["coverage"].status.eq("missing_gene").sum() == 3
    missing = outputs["candidates"].query("candidate_label == 'Unmeasured_candidate'")
    assert missing.marker_coverage.eq(0).all()
    assert missing.reason.eq("no_comparable_marker_evidence").all()
    assert outputs["resource"] == expected_resource
    audit = outputs["audit"]
    assert audit["source"]["kind"] == "layer" and audit["source"]["layer"] == "log1p"
    assert audit["source"]["gene_ids"] == ["A1", "A2", "B1", "B2", "Housekeeping"]
    assert audit["expression_provenance"] == EXPRESSION_PROVENANCE
    assert audit["expression_provenance_verified"] is False
    assert audit["scientific_validation"] == "NOT_EVALUATED"
    assert run["feedback"]["research_status"] == "REVIEW_REQUIRED"
    assert any(action["task_id"] == "candidates" for action in run["feedback"]["actions"])
    return outputs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    requested = parser.parse_args().output_dir.expanduser()
    if requested.exists() or requested.is_symlink():
        parser.error("--output-dir must not already exist; choose a new directory")
    output = requested.resolve()
    output.mkdir(parents=True, exist_ok=False)
    synthetic_data().write_h5ad(output / "cells.h5ad")
    resource = marker_resource()
    revised_resource = deepcopy(resource)
    revised_resource["version"] = "2"
    write_json(output / "markers_v1.json", resource)
    write_json(output / "markers_v2.json", revised_resource)
    spec = specification(output)
    proposed = deepcopy(spec)
    proposed["inputs"]["markers"]["path"] = str(output / "markers_v2.json")
    proposed["inputs"]["markers"]["provenance"][
        "source"
    ] = "research_candidates.py synthetic marker resource v2; identical marker definitions"
    write_json(output / "research_spec.json", spec)
    write_json(output / "prespecified_revision.json", proposed)
    original_bytes = {
        output / name: (output / name).read_bytes()
        for name in ["cells.h5ad", "markers_v1.json", "markers_v2.json"]
    }
    store = output / "store"
    plan = plan_research(spec, store)
    write_json(output / "plan.json", plan)
    if not plan["eligible"]:
        raise RuntimeError(f"Example plan blocked: {plan['checks']}")

    first, repeated = run_research(spec, store), run_research(spec, store)
    baseline = verified_outputs(store, first, resource)
    cached = verified_outputs(store, repeated, resource)
    assert not first["nodes"]["candidates"]["reused"]
    assert repeated["nodes"]["candidates"]["reused"]
    revised_spec = revise_research(
        store,
        first["run_id"],
        proposed,
        rationale="Prespecified marker resource version-only revision from 1 to 2",
        decisions=[
            "Retain the original resource and expression input without changing marker definitions",
            "Recompute evidence for the revised resource identity; expected numerical scores stay unchanged",
            "Keep all candidates pending explicit identity review and preserve missing-marker coverage",
        ],
    )
    write_json(output / "revised_research_spec.json", revised_spec)
    revised = run_research(revised_spec, store)
    changed = verified_outputs(store, revised, revised_resource)
    assert not revised["nodes"]["candidates"]["reused"]
    assert revised["parent_run"]["run_id"] == first["run_id"]
    assert baseline["audit"]["resource_sha256"] != changed["audit"]["resource_sha256"]
    assert (
        baseline["audit"]["native_parameters"]["marker_sha256"]
        == changed["audit"]["native_parameters"]["marker_sha256"]
    )
    for port in ["table", "genes", "candidates", "sample_markers", "coverage"]:
        pd.testing.assert_frame_equal(baseline[port], cached[port])
        pd.testing.assert_frame_equal(baseline[port], changed[port])
    assert all(path.read_bytes() == content for path, content in original_bytes.items())
    assert not list(store.rglob("*.h5ad"))

    summary = {
        "scope": "Synthetic engineering demonstration of marker candidates and resource identity",
        "scientific_validation": "NOT_EVALUATED",
        "original_sources_unchanged": True,
        "cell_annotations_emitted": False,
        "missing_marker_rows": int(baseline["coverage"].status.eq("missing_gene").sum()),
        "source": baseline["audit"]["source"],
        "expression_provenance": EXPRESSION_PROVENANCE,
        "prespecified_revision": str(output / "prespecified_revision.json"),
        "runs": {
            name: {
                "run_id": run["run_id"],
                "report": str(store / "runs" / run["run_id"] / "report.md"),
                "reused": {key: node["reused"] for key, node in run["nodes"].items()},
                "marker_labels": result["table"].marker_label.tolist(),
                "review_status": result["table"].status.tolist(),
                "resource_version": result["resource"]["version"],
                "resource_sha256": result["audit"]["resource_sha256"],
                "scientific_validation": run["scientific_validation"],
                "research_status": run["feedback"]["research_status"],
            }
            for name, run, result in [
                ("baseline", first, baseline),
                ("repeat", repeated, cached),
                ("resource_revision", revised, changed),
            ]
        },
    }
    write_json(output / "demo_summary.json", summary)
    print(
        json.dumps(
            {"summary": str(output / "demo_summary.json"), **summary}, indent=2, allow_nan=False
        )
    )


if __name__ == "__main__":
    main()
