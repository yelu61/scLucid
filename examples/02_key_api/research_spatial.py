"""Run section-local Q12 organization, exact reuse and an empty-graph sensitivity.

From a checkout with scLucid dependencies available::

    PYTHONPATH=src python examples/02_key_api/research_spatial.py \
        --output-dir /tmp/sclucid-spatial-demo

The output directory must be new. Three synthetic patients each contribute two
samples with two sections per sample. Every section repeats the same coordinates;
graphs and permutations must remain inside each section. Observations provide a
spatial signal, a constant, partial missingness and an entirely missing feature.
Patient summaries remain descriptive, without patient-level P values. A graph
sensitivity is declared before baseline and creates no edges without changing
the input. Engineering checks do not constitute biological validation.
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

FEATURES = ["signal", "constant", "partly_missing", "all_missing"]


def synthetic_data():
    """Keep coincident coordinates in different sections and expression unused."""
    rows, coordinates = [], []
    for patient in range(3):
        for sample in range(2):
            for section in range(2):
                for x in range(4):
                    for y in range(4):
                        signal = x + (0.25 + patient * 0.1) * y + sample * 0.2
                        rows.append(
                            {
                                "patient": f"patient_{patient}",
                                "sample": f"patient_{patient}_sample_{sample}",
                                "section": f"patient_{patient}_sample_{sample}_section_{section}",
                                "signal": signal,
                                "constant": 2.0,
                                "partly_missing": signal if x > 0 else np.nan,
                                "all_missing": np.nan,
                            }
                        )
                        coordinates.append([x, y])
    # A sparse expression payload makes the metadata-only nature of Q12 explicit.
    counts = sparse.csr_matrix(
        (np.ones(len(rows), dtype=np.int64), (np.arange(len(rows)), np.arange(len(rows)))),
        shape=(len(rows), 2000),
    )
    data = ad.AnnData(
        counts,
        obs=pd.DataFrame(rows, index=[f"spot_{i}" for i in range(len(rows))]),
        var=pd.DataFrame(index=[f"G{i}" for i in range(counts.shape[1])]),
    )
    data.obsm["spatial"] = np.asarray(coordinates, dtype=float)
    return data


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def specification(source):
    return {
        "schema_version": "research-v0.2",
        "catalog_version": "rq-v2-draft",
        "research": {
            "entry": "R-custom",
            "question": "How is a declared synthetic feature organized within each section?",
            "intended_use": "descriptive_association",
            "alternatives": [
                "The planted coordinate trend and graph definition determine this fixture"
            ],
            "unanswered": ["Biological interpretation", "Independent patient-level association"],
            "requires_malignancy": False,
        },
        "inputs": {
            "cells": {
                "path": str(source),
                "kind": "h5ad",
                "provenance": {
                    "source": "research_spatial.py synthetic coordinate and observation fixture v1",
                    "evidence_role": "engineering demonstration",
                },
            }
        },
        "tasks": [
            {
                "id": "organization",
                "adapter": "spatial_organization",
                "question_ids": ["Q12"],
                "inputs": {"data": {"input": "cells"}},
                "parameters": {
                    "features": FEATURES,
                    "section_key": "section",
                    "sample_key": "sample",
                    "unit_key": "patient",
                    "spatial_key": "spatial",
                    "coordinate_unit": "micrometer",
                    "graph": {"method": "radius", "n_neigh": None, "radius": 1.01},
                    "mode": "moran",
                    "n_permutations": 39,
                    "random_state": 73,
                    "alternative": "two-sided",
                    "missing_policy": "omit",
                    "min_observations": 4,
                    "max_missing_fraction": 0.5,
                    "feature_provenance": {
                        "signal": "Synthetic coordinate gradient; no molecular or clinical interpretation",
                        "constant": "Synthetic constant value of two; no variance for autocorrelation",
                        "partly_missing": "Synthetic gradient with one of four coordinate columns unmeasured",
                        "all_missing": "Unmeasured synthetic feature retained as missing, not a zero",
                    },
                },
                "review": {
                    "status": "accepted_with_limits",
                    "evidence": "Synthetic hierarchy: three patients, six samples, twelve sections",
                    "limitations": [
                        "Section-local randomization only; sections are not independent patients",
                        "Feature provenance is declared, not independently verified",
                        "Engineering fixture; no biological validation",
                    ],
                },
            }
        ],
    }


def verified_outputs(store, run, observations, *, no_edges=False):
    if run["execution_status"] != "COMPLETED":
        raise RuntimeError(f"Spatial example failed: {run['tasks']}")
    assert run["scientific_validation"] == "NOT_EVALUATED"
    outputs = {
        port: read_task_output(store, run["run_id"], "organization", port)
        for port in run["tasks"]["organization"]["outputs"]
    }
    assert set(outputs) == {"table", "sections", "units", "edges", "audit"}
    table, sections, units, edges = (
        outputs[port] for port in ["table", "sections", "units", "edges"]
    )
    assert len(table) == 48 and len(sections) == 12 and len(units) == 3
    assert set(table.feature) == set(FEATURES)
    assert table.groupby(["sample", "section"], observed=True).size().eq(4).all()
    assert units.n_samples.eq(2).all() and units.n_sections.eq(4).all()
    assert units.n_observations.eq(64).all()
    assert not any(name.startswith("pval") or name.startswith("qval") for name in units)
    audit = outputs["audit"]
    assert audit["scientific_validation"] == "NOT_EVALUATED"
    assert audit["feature_provenance_status"] == "declared_not_verified"
    assert (
        audit["feature_provenance"]
        == specification(Path("unused"))["tasks"][0]["parameters"]["feature_provenance"]
    )
    assert audit["coordinate_unit"] == "micrometer"
    assert audit["n_permutations"] == 39 and audit["random_state"] == 73
    assert audit["alternative"] == "two-sided"
    assert audit["missing_graph_policy"] == "induced_subgraph_no_rebuild"
    assert audit["graph_weights"] == "binary_undirected_union_no_self_loops"
    assert audit["isolate_policy"] == "retain"
    assert audit["multiplicity"] == {
        "method": "BH",
        "scope": "all_finite_section_by_feature_pvalues_in_task",
        "n_declared": 48,
        "n_tested": 0 if no_edges else 24,
        "n_non_estimable": 48 if no_edges else 24,
    }
    assert units.inference_level.eq("descriptive_coverage_only").all()
    assert not units.valid_for_publication_inference.any()
    assert table.inference_level.eq("exploratory_within_section").all()
    assert not table.valid_for_publication_inference.any()
    missing = table.loc[table.feature.eq("all_missing")]
    assert not missing.eligible.any()
    assert missing[["statistic", "pval", "pvals_adj"]].isna().all().all()
    constant = table.loc[table.feature.eq("constant")]
    assert not constant.eligible.any()
    assert constant[["statistic", "pval", "pvals_adj"]].isna().all().all()
    signal = table.loc[table.feature.eq("signal")]
    if no_edges:
        assert edges.empty
        assert not table.eligible.any()
        assert signal.reason.eq("no_edges").all()
        assert table[["statistic", "pval", "pvals_adj"]].isna().all().all()
        assert any(action["task_id"] == "organization" for action in run["feedback"]["actions"])
    else:
        assert len(edges) == 12 * 24
        assert signal.eligible.all() and signal.statistic.gt(0).all()
        assert signal.pval.between(1 / 40, 1).all()
        assert signal.pvals_adj.between(0, 1).all()
        partial = table.loc[table.feature.eq("partly_missing")]
        assert partial.eligible.all() and partial.coverage.eq(0.75).all()
        assert partial.n_feature_observations.eq(12).all()
        assert edges.distance.gt(0).all() and edges.distance.le(1.01).all()
        assert edges.source.ne(edges.target).all()
        for column, original_column in [
            ("section", "section"),
            ("sample", "sample"),
            ("unit", "patient"),
        ]:
            left = observations.loc[edges.source, original_column].to_numpy()
            right = observations.loc[edges.target, original_column].to_numpy()
            assert np.array_equal(left, right)
            assert np.array_equal(left, edges[column].to_numpy())
        pairs = [tuple(sorted(pair)) for pair in zip(edges.source, edges.target)]
        assert len(set(pairs)) == len(edges)
    return outputs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    requested = parser.parse_args().output_dir.expanduser()
    if requested.exists() or requested.is_symlink():
        parser.error("--output-dir must not already exist; choose a new directory")
    output = requested.resolve()
    output.mkdir(parents=True, exist_ok=False)
    source = output / "spatial_cells.h5ad"
    data = synthetic_data()
    data.write_h5ad(source)
    spec = specification(source)
    proposed = deepcopy(spec)
    proposed["tasks"][0]["parameters"]["graph"]["radius"] = 0.25
    write_json(output / "research_spec.json", spec)
    write_json(output / "prespecified_sensitivity.json", proposed)
    originals = {
        path: path.read_bytes()
        for path in [
            source,
            output / "research_spec.json",
            output / "prespecified_sensitivity.json",
        ]
    }
    source_identity = {
        "sha256": hashlib.sha256(originals[source]).hexdigest(),
        "bytes": len(originals[source]),
    }
    store = output / "store"
    plan = plan_research(spec, store)
    write_json(output / "plan.json", plan)
    if not plan["eligible"]:
        raise RuntimeError(f"Example plan blocked: {plan['checks']}")

    first = run_research(spec, store)
    baseline = verified_outputs(store, first, data.obs)
    history_paths = {
        path
        for node in first["nodes"].values()
        for path in (store / node["path"]).rglob("*")
        if path.is_file()
    }
    history_paths.update(
        store / "runs" / first["run_id"] / name for name in ["run.json", "report.md"]
    )
    history = {path: path.read_bytes() for path in history_paths}
    repeated = run_research(spec, store)
    cached = verified_outputs(store, repeated, data.obs)
    assert repeated["nodes"]["organization"]["reused"]
    for port, value in baseline.items():
        if isinstance(value, pd.DataFrame):
            pd.testing.assert_frame_equal(value, cached[port])
        else:
            assert value == cached[port]

    revised_spec = revise_research(
        store,
        first["run_id"],
        proposed,
        rationale="Prespecified radius sensitivity: 1.01 to 0.25 micrometers gives no neighbors",
        decisions=[
            "Keep source coordinates, feature definitions, patient identities and missing-value rules fixed",
            "Retain non-estimable empty-graph results without expanding the radius to obtain a statistic",
            "Keep section-level evidence separate from descriptive patient coverage",
        ],
    )
    write_json(output / "revised_research_spec.json", revised_spec)
    revised = run_research(revised_spec, store)
    changed = verified_outputs(store, revised, data.obs, no_edges=True)
    assert not revised["nodes"]["organization"]["reused"]
    assert revised["parent_run"]["run_id"] == first["run_id"]
    assert all(path.read_bytes() == content for path, content in originals.items())
    assert all(path.read_bytes() == content for path, content in history.items())
    assert not list(store.rglob("*.h5ad"))
    summary = {
        "scope": "Synthetic section-local spatial organization engineering demonstration",
        "scientific_validation": "NOT_EVALUATED",
        "original_sources_unchanged": True,
        "historical_outputs_unchanged": True,
        "source_h5ad": source_identity,
        "fixture": {"n_observations": 192, "n_sections": 12, "n_samples": 6, "n_units": 3},
        "baseline_n_edges": len(baseline["edges"]),
        "revision_n_edges": len(changed["edges"]),
        "baseline_estimable_signal_sections": int(
            baseline["table"].loc[baseline["table"].feature.eq("signal"), "eligible"].sum()
        ),
        "revision_estimable_signal_sections": int(
            changed["table"].loc[changed["table"].feature.eq("signal"), "eligible"].sum()
        ),
        "prespecified_sensitivity": str(output / "prespecified_sensitivity.json"),
        "runs": {
            name: {
                "run_id": run["run_id"],
                "report": str(store / "runs" / run["run_id"] / "report.md"),
                "reused": {key: node["reused"] for key, node in run["nodes"].items()},
                "scientific_validation": run["scientific_validation"],
                "research_status": run["feedback"]["research_status"],
            }
            for name, run in [
                ("baseline", first),
                ("repeat", repeated),
                ("graph_revision", revised),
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
