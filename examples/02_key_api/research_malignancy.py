"""Run reviewed identity → native malignancy candidates, reuse and missing-resource feedback.

From a checkout with scLucid dependencies available::

    PYTHONPATH=src python examples/02_key_api/research_malignancy.py \
        --output-dir /tmp/sclucid-malignancy-demo

The output directory must be new. The source H5AD contains no identity labels.
A complete supplied synthetic human review labels 60 reference and 60 epithelial
cells through a source-bound annotation artifact. Q02 runs the real marker,
signature and CNV backends. A prespecified resource revision removes measured
tumor markers: requested evidence becomes incomplete, rather than negative.
All malignancy calls remain candidates for review, with NOT_EVALUATED validation.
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

from scLucid.research import plan_research, read_task_output, revise_research, run_research


def synthetic_data():
    """Plant expression and broad chromosome differences without prelabeling identity."""
    rng = np.random.default_rng(11)
    counts = rng.poisson(8, size=(120, 100)).astype(np.int64)
    counts[60:, :50] += rng.poisson(12, size=(60, 50))
    expression = np.log1p(counts / counts.sum(axis=1, keepdims=True) * 10000)
    genes = [
        "EPCAM",
        "MKI67",
        "KRAS",
        *[f"G{i}" for i in range(47)],
        "TP53",
        *[f"H{i}" for i in range(49)],
    ]
    data = ad.AnnData(
        sparse.csr_matrix(expression),
        obs=pd.DataFrame(
            {
                "cluster": ["0"] * 60 + ["1"] * 60,
                "sample": (["sample_0"] * 30 + ["sample_1"] * 30) * 2,
            },
            index=[f"cell_{i}" for i in range(120)],
        ),
        var=pd.DataFrame(
            {
                "chromosome": ["1"] * 50 + ["2"] * 50,
                "start": np.arange(100) * 1000,
                "end": np.arange(100) * 1000 + 500,
            },
            index=genes,
        ),
    )
    data.layers["counts"] = sparse.csr_matrix(counts)
    data.layers["log1p"] = sparse.csr_matrix(expression)
    return data


def identity_review():
    return pd.DataFrame(
        [
            {
                "sample": sample,
                "cluster": cluster,
                "label": label,
                "status": "accepted",
                "evidence_note": "Synthetic supplied identity review; no independent biological or malignancy validation",
            }
            for cluster, label in [("0", "T cell"), ("1", "epithelial")]
            for sample in ["sample_0", "sample_1"]
        ]
    )


def marker_resource():
    return {
        "resource_id": "synthetic-tumor-context",
        "version": "1",
        "species": "human",
        "case_sensitive": True,
        "evidence_role": "tumor_marker_context",
        "genes": ["EPCAM", "MISSING_CONTEXT"],
    }


def specification(output):
    """Select source-bound reviewed fields and declare every candidate evidence source."""
    review = {
        "status": "accepted_with_limits",
        "evidence": "Prespecified synthetic engineering fixture and complete supplied identity review",
        "limitations": ["Candidate evidence only; no validated malignant identity or tumor purity"],
    }
    return {
        "schema_version": "research-v0.2",
        "catalog_version": "rq-v2-draft",
        "research": {
            "entry": "R-custom",
            "question": "How does unavailable tumor-marker context affect candidates after explicit identity review?",
            "intended_use": "descriptive_association",
            "alternatives": [
                "Planted expression differences",
                "Unavailable marker coverage",
                "Heuristic CNV and signature limitations",
            ],
            "unanswered": ["True malignancy", "Biological replication", "Validated tumor purity"],
            "requires_malignancy": False,
        },
        "inputs": {
            name: {
                "path": str(output / filename),
                "kind": kind,
                "provenance": {
                    "source": f"research_malignancy.py synthetic fixture: {filename}",
                    "evidence_role": "engineering demonstration",
                },
            }
            for name, filename, kind in [
                ("cells", "cells.h5ad", "h5ad"),
                ("identity_review", "identity_review.json", "table"),
                ("markers", "markers_v1.json", "json"),
            ]
        },
        "tasks": [
            {
                "id": "identity",
                "adapter": "identity_review",
                "question_ids": ["Q01"],
                "inputs": {"data": {"input": "cells"}, "review": {"input": "identity_review"}},
                "parameters": {
                    "sample_key": "sample",
                    "cluster_key": "cluster",
                    "key_added": "identity",
                },
                "review": deepcopy(review),
            },
            {
                "id": "malignancy",
                "adapter": "malignancy_candidates",
                "question_ids": ["Q02"],
                "inputs": {
                    "data": {"input": "cells"},
                    "resource": {"input": "markers"},
                    "annotations": {"task": "identity", "output": "annotations"},
                },
                "parameters": {
                    "annotation_columns": ["identity", "identity_status", "identity_evidence"],
                    "config": {
                        "annotation_key": "identity",
                        "cluster_key": "cluster",
                        "species": "human",
                        "cancer_type": None,
                        "layer": "log1p",
                        "use_raw": False,
                        "expression_provenance": "Synthetic unintegrated log1p(counts / row_sum * 10000)",
                        "run_cnv": True,
                        "cnv_layer": "counts",
                        "cnv_score_key": None,
                        "reference_labels": ["T cell"],
                        "cnv_provenance": "Synthetic integer counts with two planted chromosome blocks; 60 explicitly reviewed T cell references",
                        "run_malignancy_score": True,
                        "precomputed_signature_key": None,
                        "signature_provenance": "Native proliferation, oncogene and tumor-suppressor scoring of explicitly selected synthetic log1p expression",
                        "threshold": 0.55,
                        "suspect_threshold": 0.35,
                    },
                },
                "review": deepcopy(review),
            },
        ],
    }


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def verified_outputs(store, run, source, resource, *, incomplete=False):
    """Publicly read every artifact and check source, review and completeness boundaries."""
    assert run["execution_status"] == "COMPLETED"
    assert run["scientific_validation"] == "NOT_EVALUATED"
    outputs = {
        task: {
            port: read_task_output(store, run["run_id"], task, port) for port in record["outputs"]
        }
        for task, record in run["tasks"].items()
    }
    annotations = outputs["identity"]["annotations"]
    assert annotations.attrs["scLucid_annotations"]["source_h5ad"] == source
    assert annotations.identity_status.eq("accepted").all()
    assert set(annotations.identity) == {"T cell", "epithelial"}
    result = outputs["malignancy"]
    assert set(result) == {"table", "cells", "evidence", "sources", "summary", "resource", "audit"}
    assert all(
        port["kind"] in {"table", "json"} for port in run["tasks"]["malignancy"]["outputs"].values()
    )
    assert result["resource"] == resource
    assert result["table"].needs_review.all()
    assert result["cells"].needs_review.all()
    assert result["cells"].status.eq("review_required").all()
    for name, source_name in [
        ("cnv_score", "layer:counts"),
        ("malignancy_signature_score", "layer:log1p"),
    ]:
        audit = result["sources"][name]
        assert audit["status"] == "available" and audit["origin"] == "generated"
        assert audit["expression_source"] == source_name
        assert audit["n_available"] == 120
        assert np.isfinite(result["evidence"][name]).all()
    summary = result["summary"]
    assert summary["scientific_validation"] == "NOT_EVALUATED"
    audit = result["audit"]
    assert audit["scientific_validation"] == "NOT_EVALUATED"
    assert audit["resource_version"] == resource["version"]
    assert audit["source"]["kind"] == "layer" and audit["source"]["layer"] == "log1p"
    assert audit["source"]["n_cells"] == 120 and audit["source"]["n_features"] == 100
    assert audit["config"]["annotation_key"] == "identity"
    assert audit["provenance_verified"] is False
    assert audit["provenance"] == {
        name: audit["config"][name]
        for name in ["expression_provenance", "cnv_provenance", "signature_provenance"]
    }
    if incomplete:
        assert result["sources"]["tumor_marker_score"]["status"] == "unavailable"
        assert result["cells"].malignancy_call.eq("unresolved").all()
        assert result["cells"].malignancy_interpretation_score.isna().all()
        assert result["evidence"].combined_score.isna().all()
        assert summary["n_evidence_complete"] == 0 and summary["n_unresolved"] == 120
        assert summary["purity_assessment_status"] == "insufficient_evidence"
        assert summary["low_tumor_purity_warning"] is False
    else:
        assert result["sources"]["tumor_marker_score"]["status"] == "available"
        assert result["sources"]["tumor_marker_score"]["missing_genes"] == ["MISSING_CONTEXT"]
        assert summary["n_evidence_complete"] == 120
        assert np.isfinite(result["cells"].malignancy_interpretation_score).all()
        assert result["cells"].malignancy_interpretation_score.nunique() > 1
    assert any(
        action["task_id"] == "malignancy" and action["reason"] == "identity_review"
        for action in run["feedback"]["actions"]
    )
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
    identity_review().to_json(output / "identity_review.json", orient="table", index=False)
    resource = marker_resource()
    revised_resource = deepcopy(resource)
    revised_resource.update(version="2", genes=["UNMEASURED_TUMOR_CONTEXT"])
    write_json(output / "markers_v1.json", resource)
    write_json(output / "markers_v2.json", revised_resource)
    spec = specification(output)
    proposed = deepcopy(spec)
    proposed["inputs"]["markers"]["path"] = str(output / "markers_v2.json")
    proposed["inputs"]["markers"]["provenance"][
        "source"
    ] = "Prespecified synthetic unmeasured tumor-marker context v2"
    write_json(output / "research_spec.json", spec)
    write_json(output / "prespecified_revision.json", proposed)
    originals = {
        output / name: (output / name).read_bytes()
        for name in ["cells.h5ad", "identity_review.json", "markers_v1.json", "markers_v2.json"]
    }
    cells_bytes = originals[output / "cells.h5ad"]
    source = {"sha256": hashlib.sha256(cells_bytes).hexdigest(), "bytes": len(cells_bytes)}
    store = output / "store"
    plan = plan_research(spec, store)
    write_json(output / "plan.json", plan)
    if not plan["eligible"]:
        raise RuntimeError(f"Example plan blocked: {plan['checks']}")

    first = run_research(spec, store)
    baseline = verified_outputs(store, first, source, resource)
    history_paths = [
        store / port["path"]
        for task in first["tasks"].values()
        for port in task["outputs"].values()
    ]
    history_paths.extend(
        store / "runs" / first["run_id"] / name for name in ["run.json", "report.md"]
    )
    history = {path: path.read_bytes() for path in history_paths}
    repeated = run_research(spec, store)
    cached = verified_outputs(store, repeated, source, resource)
    assert all(node["reused"] for node in repeated["nodes"].values())
    revised_spec = revise_research(
        store,
        first["run_id"],
        proposed,
        rationale="Prespecified missing-resource scenario: replace tumor markers with unmeasured genes",
        decisions=[
            "Keep reviewed identity, expression, CNV reference cells and signature rules fixed",
            "Retain missing requested evidence as unresolved without reallocating weights or relaxing thresholds",
            "Preserve all historical estimates and require independent malignancy review",
        ],
    )
    write_json(output / "revised_research_spec.json", revised_spec)
    revised = run_research(revised_spec, store)
    changed = verified_outputs(store, revised, source, revised_resource, incomplete=True)
    assert revised["nodes"]["identity"]["reused"]
    assert not revised["nodes"]["malignancy"]["reused"]
    assert revised["parent_run"]["run_id"] == first["run_id"]
    assert (
        baseline["malignancy"]["audit"]["resource_sha256"]
        != changed["malignancy"]["audit"]["resource_sha256"]
    )
    for task, artifacts in baseline.items():
        for port, value in artifacts.items():
            if isinstance(value, pd.DataFrame):
                pd.testing.assert_frame_equal(value, cached[task][port])
            else:
                assert value == cached[task][port]
    pd.testing.assert_frame_equal(
        baseline["identity"]["annotations"], changed["identity"]["annotations"]
    )
    for source_name in ["cnv_score", "malignancy_signature_score"]:
        pd.testing.assert_series_equal(
            baseline["malignancy"]["evidence"][source_name],
            changed["malignancy"]["evidence"][source_name],
        )
    assert all(path.read_bytes() == content for path, content in originals.items())
    assert all(path.read_bytes() == content for path, content in history.items())
    assert not list(store.rglob("*.h5ad"))
    revised_summary = changed["malignancy"]["summary"]
    summary = {
        "scope": "Synthetic identity-review to malignancy-candidate engineering demonstration",
        "scientific_validation": "NOT_EVALUATED",
        "original_sources_unchanged": True,
        "historical_outputs_unchanged": True,
        "malignancy_annotations_emitted": False,
        "source_h5ad": source,
        "baseline_complete_cells": baseline["malignancy"]["summary"]["n_evidence_complete"],
        "revision_complete_cells": revised_summary["n_evidence_complete"],
        "revision_unresolved_cells": revised_summary["n_unresolved"],
        "revision_purity_assessment_status": revised_summary["purity_assessment_status"],
        "revision_low_purity_warning": revised_summary["low_tumor_purity_warning"],
        "prespecified_revision": str(output / "prespecified_revision.json"),
        "runs": {
            name: {
                "run_id": run["run_id"],
                "report": str(store / "runs" / run["run_id"] / "report.md"),
                "reused": {key: node["reused"] for key, node in run["nodes"].items()},
                "scientific_validation": run["scientific_validation"],
                "research_status": run["feedback"]["research_status"],
                "resource_version": artifacts["malignancy"]["resource"]["version"],
                "resource_sha256": artifacts["malignancy"]["audit"]["resource_sha256"],
            }
            for name, run, artifacts in [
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
