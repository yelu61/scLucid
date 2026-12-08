"""Run real Monocle3, explicitly add Slingshot, and retain a limited comparison.

PYTHONPATH=src python examples/02_key_api/research_trajectory.py \
    --output-dir /tmp/sclucid-trajectory-demo --rscript /usr/local/bin/Rscript

The directory must be new; installed R packages are required, never installed by
this example. Independent signal/null count fixtures and root cells are frozen
before fitting. Truth stays in reference.csv, outside every analysis input.
Slingshot receives Monocle3's learned UMAP/clusters: this is a mixed comparison,
not a fair end-to-end superiority benchmark. No lineage averaging, rank reversal,
best-method selection, clinical inference, or automatic parameter search occurs.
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
from scLucid.tools.trajectory import (
    monocle3_parameters,
    read_trajectory_run,
    slingshot_parameters,
    trajectory_backend_environment,
)

CASES = ("signal_counts", "null_counts")
MAXIT_SENSITIVITY = 25
LIMIT = "Shared Monocle3 representation with different native root constraints; not end-to-end superiority, elapsed time or verified lineage"


def synthetic_inputs(case):
    """Generate counts and a separately held reference; freeze root before row shuffle."""
    if case not in CASES:
        raise ValueError("Declare signal_counts or null_counts")
    rng = np.random.default_rng(913 if case == "signal_counts" else 947)
    n_cells, n_genes = 192, 100
    order = np.linspace(0, 1, n_cells)
    rates = np.full((n_cells, n_genes), 5.0)
    if case == "signal_counts":
        rates[:, :35] = 1 + 20 * order[:, None]
        rates[:, 35:70] = 1 + 20 * (1 - order[:, None])
        rates[:, 70:85] = 1 + 15 * np.exp(-(((order[:, None] - 0.5) / 0.2) ** 2))
    rates *= rng.uniform(0.8, 1.2, (n_cells, 1))
    counts = sparse.csr_matrix(rng.poisson(rates))
    # IDs do not encode latent order; the additional row permutation is frozen.
    ids = [f"{case}_cell_{value:04d}" for value in rng.permutation(n_cells)]
    root_cells = [ids[0]]
    sample = np.arange(n_cells) % 6
    metadata = pd.DataFrame(
        {
            "sample_id": [f"sample_{i}" for i in sample],
            "unit_id": [f"unit_{i // 2}" for i in sample],
        },
        index=ids,
    )
    data = ad.AnnData(
        counts.copy(),
        obs=metadata,
        var=pd.DataFrame(index=[f"gene_{i:03d}" for i in range(n_genes)]),
    )
    data.layers["counts"] = counts.copy()
    reference = pd.DataFrame(
        {
            "cell_id": ids,
            "truth_order": order if case == "signal_counts" else np.full(n_cells, np.nan),
        }
    )
    data = data[rng.permutation(n_cells)].copy()
    assert list(data.obs) == ["sample_id", "unit_id"] and not data.uns
    return data, reference, root_cells


def comparison_rows(reference, method, outputs=None, *, error=None, method_status=None):
    """Cell-descriptive rank agreement, with every original cell in each denominator."""
    if not reference.cell_id.is_unique or reference.cell_id.isna().any():
        raise ValueError("Reference cell identities must be unique and complete")
    if method not in {"monocle3", "slingshot"}:
        raise ValueError("Unknown method")
    common = {
        "method": method,
        "n_total": len(reference),
        "n_reference_defined": int(np.isfinite(reference.truth_order).sum()),
        "representation": (
            "native_counts_to_UMAP"
            if method == "monocle3"
            else "Monocle3_learned_UMAP_and_clusters"
        ),
        "root_semantics": (
            "cell_to_principal_node_to_anchor"
            if method == "monocle3"
            else "start_cluster_containing_frozen_root_region"
        ),
        "scientific_validation": "NOT_EVALUATED",
        "inference_level": "cell_descriptive_only_no_pvalue",
        "comparison_boundary": LIMIT,
        "n_graph_nodes": np.nan,
        "n_graph_edges": np.nan,
        "n_native_lineages": np.nan,
    }
    if outputs is None:
        return pd.DataFrame(
            [
                {
                    **common,
                    "lineage": None,
                    "method_status": method_status or "failed",
                    "n_defined": np.nan,
                    "n_missing": np.nan,
                    "n_paired": np.nan,
                    "spearman": np.nan,
                    "reason": error or "No native result",
                }
            ]
        )
    if method == "monocle3":
        if "nodes" in outputs:
            common["n_graph_nodes"] = len(outputs["nodes"])
        if "edges" in outputs:
            common["n_graph_edges"] = len(outputs["edges"])
        long = outputs["cells"][["cell_id", "pseudotime"]].assign(lineage="native_graph_distance")
    else:
        long = outputs["cell_lineage"][["cell_id", "pseudotime", "lineage"]]
        common["n_native_lineages"] = long.lineage.nunique()
        if "cells" in outputs:
            common["n_graph_nodes"] = outputs["cells"].cluster.nunique()
        if "mst_edges" in outputs:
            common["n_graph_edges"] = len(outputs["mst_edges"])
    if long.empty or long.duplicated(["cell_id", "lineage"]).any():
        raise ValueError("Native result requires unique complete cell by lineage rows")
    rows = []
    for lineage, block in long.groupby("lineage", sort=False, dropna=False):
        if pd.isna(lineage) or set(block.cell_id) != set(reference.cell_id):
            raise ValueError("Each native lineage must retain exactly the full reference cell set")
        joined = reference.merge(block, on="cell_id", validate="one_to_one", how="left")
        observed = joined.pseudotime.to_numpy(dtype=float)
        if np.isinf(observed).any():
            raise ValueError("Undefined native pseudotime must be NA, not infinity")
        finite = np.isfinite(observed)
        paired = finite & np.isfinite(joined.truth_order)
        reason = "no_true_order_for_null" if common["n_reference_defined"] == 0 else ""
        statistic = np.nan
        if (
            paired.sum() >= 3
            and joined.loc[paired, "truth_order"].nunique() > 1
            and joined.loc[paired, "pseudotime"].nunique() > 1
        ):
            statistic = (
                joined.loc[paired, "truth_order"]
                .rank()
                .corr(joined.loc[paired, "pseudotime"].rank())
            )
        elif not reason:
            reason = "insufficient_or_constant_paired_order"
        rows.append(
            {
                **common,
                "lineage": lineage,
                "method_status": "completed",
                "n_defined": int(finite.sum()),
                "n_missing": int((~finite).sum()),
                "n_paired": int(paired.sum()),
                "spearman": float(statistic),
                "reason": reason,
            }
        )
    return pd.DataFrame(rows)


def write_json(path, value):
    path.write_text(
        json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8"
    )


def fingerprint(path):
    content = path.read_bytes()
    return {"sha256": hashlib.sha256(content).hexdigest(), "bytes": len(content)}


def review():
    return {
        "status": "accepted_with_limits",
        "evidence": "Frozen synthetic design; no independent biological evidence",
        "limitations": [
            LIMIT,
            "Null controls can produce geometric trajectories",
            "Root and cluster constraints differ between methods",
        ],
    }


def specification(directory, case, data, roots, rscript, config):
    return {
        "schema_version": "research-v0.2",
        "catalog_version": "rq-v2-draft",
        "research": {
            "entry": "R-custom",
            "question": f"Which geometric outputs and missingness occur in {case}?",
            "intended_use": "exploratory",
            "alternatives": [
                "No trajectory exists",
                "Representation or clustering drives the geometry",
            ],
            "unanswered": [
                "Measured lineage",
                "Elapsed time",
                "Independent-unit inference",
                "Method superiority",
            ],
            "requires_malignancy": False,
        },
        "inputs": {
            "data": {
                "path": str(directory / "cells.h5ad"),
                "kind": "h5ad",
                "provenance": {
                    "source": "research_trajectory.py frozen synthetic integer counts",
                    "evidence_role": "engineering fixture",
                },
            }
        },
        "tasks": [
            {
                "id": "monocle",
                "adapter": "monocle3_trajectory",
                "question_ids": ["Q09"],
                "inputs": {"data": {"input": "data"}},
                "parameters": {
                    "expression_layer": "counts",
                    "genes": list(data.var_names),
                    "root_cells": roots,
                    "sample_key": "sample_id",
                    "unit_key": "unit_id",
                    "config": deepcopy(config),
                    "expression_provenance": "Frozen Poisson counts; all 100 prespecified genes",
                    "root_provenance": "Single cell chosen during generation before shuffled rows or any model output; arbitrary for null",
                    "population_provenance": "All 192 synthetic cells; 6 samples across 3 declared units; joint geometry only",
                    "random_state": 42,
                    "rscript": rscript,
                },
                "review": review(),
            }
        ],
    }


def add_slingshot(spec, mono, roots, config):
    cells = mono["cells"].set_index("cell_id")
    clusters = cells.loc[roots, "cluster"].astype(str).unique()
    if len(clusters) != 1:
        raise ValueError(
            "Frozen root region spans multiple learned clusters; no automatic replacement permitted"
        )
    proposed = deepcopy(spec)
    proposed["tasks"].append(
        {
            "id": "slingshot",
            "adapter": "slingshot_trajectory",
            "question_ids": ["Q09"],
            "inputs": {
                "embedding": {"task": "monocle", "output": "embedding"},
                "metadata": {"task": "monocle", "output": "cells"},
            },
            "parameters": {
                "cell_id": "cell_id",
                "coordinate_columns": ["dim1", "dim2"],
                "cluster_key": "cluster",
                "sample_key": "sample",
                "unit_key": "unit",
                "root_region_cells": roots,
                "start_cluster": clusters[0],
                "end_clusters": [],
                "representation_provenance": "Frozen UMAP coordinates emitted by the bound Monocle3 producer; no new embedding fitted",
                "cluster_provenance": "Learned Monocle3 cluster labels from the same producer; additional method-specific supervision",
                "root_provenance": "Original frozen root cell retained; its learned cluster is Slingshot's different, whole-cluster start constraint",
                "population_provenance": "Exactly the same 192 input cells and declared sample/unit assignments",
                "config": deepcopy(config),
                "random_state": 42,
                "rscript": spec["tasks"][0]["parameters"]["rscript"],
            },
            "review": review(),
        }
    )
    return proposed


def execute_record(spec, store, directory, label):
    """Keep a sealed failed record and the original exception chain, without retrying."""
    before = set((store / "runs").glob("*")) if (store / "runs").exists() else set()
    try:
        return run_research(spec, store), None
    except Exception as error:
        created = set((store / "runs").glob("*")) - before
        if len(created) != 1:
            raise RuntimeError("No single sealed research failure record was produced") from error
        record = read_research_run(store, created.pop().name)
        if record["execution_status"] != "FAILED":
            raise
        chain, current = [], error
        while current is not None:
            entry = {"type": type(current).__name__, "message": str(current)}
            for name in ("stdout", "stderr"):
                value = getattr(current, name, None)
                if value is not None:
                    entry[name] = (
                        value.decode(errors="replace") if isinstance(value, bytes) else str(value)
                    )
            chain.append(entry)
            current = current.__cause__
        failure = {
            "run_id": record["run_id"],
            "execution_status": "FAILED",
            "exception_chain": chain,
            "original_error": record.get("error"),
            "automatic_retry": False,
        }
        write_json(directory / f"{label}_failure.json", failure)
        print(f"{directory.name}/{label}: FAILED; original diagnostics retained", flush=True)
        return record, failure


def outputs_for_completed_tasks(store, record):
    outputs = {}
    for task, state in record["tasks"].items():
        if state["status"] != "COMPLETED":
            continue
        outputs[task] = {
            port: read_task_output(store, record["run_id"], task, port) for port in state["outputs"]
        }
        native = read_trajectory_run(outputs[task]["model"])
        assert native["manifest"]["execution_status"] == "COMPLETED"
        for port, value in outputs[task].items():
            if isinstance(value, pd.DataFrame):
                pd.testing.assert_frame_equal(value, native[port])
            elif port != "model":
                assert value == native[port]
    return outputs


def remember(store, record, history):
    directories = [
        store / "runs" / record["run_id"],
        *[store / node["path"] for node in record["nodes"].values()],
    ]
    for directory in directories:
        for path in directory.rglob("*"):
            if path.is_file():
                current = fingerprint(path)
                if path in history:
                    assert history[path] == current
                history[path] = current


def run_case(directory, spec, reference, roots, design):
    store, history, runs = directory / "store", {}, {}
    comparisons = []
    first, first_error = execute_record(spec, store, directory, "monocle_first")
    runs["monocle_first"] = first
    first_outputs = outputs_for_completed_tasks(store, first)
    remember(store, first, history)
    mono = first_outputs.get("monocle")
    if mono is None:
        for variant in ("baseline", "maxit_revision"):
            comparisons.append(
                comparison_rows(reference, "monocle3", error=str(first_error)).assign(
                    variant=variant
                )
            )
            comparisons.append(
                comparison_rows(
                    reference,
                    "slingshot",
                    error="Monocle3 producer failed; no shared representation or derived start cluster",
                    method_status="blocked",
                ).assign(variant=variant)
            )
    else:
        proposed = add_slingshot(spec, mono, roots, design["slingshot_config"])
        proposed = revise_research(
            store,
            first["run_id"],
            proposed,
            rationale="Predeclared second method using the completed Monocle3 representation and unchanged frozen root region",
            decisions=[
                "Keep all original cells and source counts",
                "Use no endpoint labels or truth order",
                "Retain the distinct native root constraints and all NA outcomes",
            ],
        )
        write_json(directory / "two_method_spec.json", proposed)
        baseline, baseline_error = execute_record(proposed, store, directory, "baseline")
        runs["baseline"] = baseline
        outputs = outputs_for_completed_tasks(store, baseline)
        remember(store, baseline, history)
        assert baseline["nodes"]["monocle"]["reused"]
        for method, task in [("monocle3", "monocle"), ("slingshot", "slingshot")]:
            comparisons.append(
                comparison_rows(
                    reference,
                    method,
                    outputs.get(task, mono if task == "monocle" else None),
                    error=str(baseline_error),
                ).assign(variant="baseline")
            )
        if baseline["execution_status"] == "COMPLETED":
            repeated, repeat_error = execute_record(proposed, store, directory, "repeat")
            runs["repeat"] = repeated
            if repeat_error:
                raise RuntimeError(
                    "Repeat of a successful baseline failed; inspect the retained record"
                )
            outputs_for_completed_tasks(store, repeated)
            assert all(node["reused"] for node in repeated["nodes"].values())
            remember(store, repeated, history)
        sensitive = deepcopy(proposed)
        sensitive["tasks"][1]["parameters"]["config"]["maxit"] = design[
            "slingshot_maxit_sensitivity"
        ]
        sensitive = revise_research(
            store,
            baseline["run_id"],
            sensitive,
            rationale="Prespecified maxit sensitivity, not a response to correlation or failed topology",
            decisions=[
                "Change only Slingshot's iteration cap",
                "Reuse the original Monocle3 node",
                "Keep every result and failure; do not choose a winner",
            ],
        )
        write_json(directory / "maxit_revision_spec.json", sensitive)
        changed, changed_error = execute_record(sensitive, store, directory, "maxit_revision")
        runs["maxit_revision"] = changed
        altered = outputs_for_completed_tasks(store, changed)
        remember(store, changed, history)
        assert changed["nodes"]["monocle"]["reused"]
        if "slingshot" in changed["nodes"]:
            assert not changed["nodes"]["slingshot"]["reused"]
        for method, task in [("monocle3", "monocle"), ("slingshot", "slingshot")]:
            comparisons.append(
                comparison_rows(
                    reference,
                    method,
                    altered.get(task, mono if task == "monocle" else None),
                    error=str(changed_error),
                ).assign(variant="maxit_revision")
            )
    assert all(fingerprint(path) == value for path, value in history.items())
    write_json(
        directory / "historical_hashes.json",
        {str(path.relative_to(directory)): value for path, value in history.items()},
    )
    return pd.concat(comparisons, ignore_index=True), {
        label: {
            "run_id": record["run_id"],
            "execution_status": record["execution_status"],
            "reused": {task: node["reused"] for task, node in record["nodes"].items()},
            "error": record.get("error"),
            "feedback_status": record["feedback"]["research_status"],
        }
        for label, record in runs.items()
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--rscript", default="Rscript")
    arguments = parser.parse_args()
    requested = arguments.output_dir.expanduser()
    if requested.exists() or requested.is_symlink():
        parser.error("--output-dir must not exist")
    try:
        environment = trajectory_backend_environment(
            rscript=arguments.rscript,
            packages=["monocle3", "slingshot", "jsonlite", "igraph", "Matrix"],
        )
    except Exception as error:
        parser.error(
            f"Installed R trajectory dependencies are required; nothing was installed: {error}"
        )
    output = requested.resolve()
    output.mkdir(parents=True)
    mono_config = monocle3_parameters()
    mono_config["use_partition"] = False
    design = {
        "monocle3_config": mono_config,
        "slingshot_config": slingshot_parameters(),
        "slingshot_maxit_sensitivity": MAXIT_SENSITIVITY,
        "random_state": 42,
        "population": "192 cells x 100 genes in each of independent signal/null fixtures",
        "root_rule": "Frozen first latent endpoint cell for signal; frozen arbitrary generated cell for null; both before row shuffle and model output",
        "connected_fixture_assumption": "use_partition=False explicitly fits one graph; this is not evidence that a null trajectory exists",
        "comparison_boundary": LIMIT,
        "scientific_validation": "NOT_EVALUATED",
    }
    write_json(output / "predeclared_design.json", design)
    write_json(output / "backend_environment.json", environment)
    specifications, references, roots_by_case = {}, {}, {}
    for case in CASES:
        directory = output / case
        directory.mkdir()
        data, reference, roots = synthetic_inputs(case)
        data.write_h5ad(directory / "cells.h5ad")
        reference.to_csv(directory / "reference.csv", index=False, na_rep="NA")
        write_json(directory / "frozen_roots.json", {"root_cells": roots})
        spec = specification(directory, case, data, roots, arguments.rscript, mono_config)
        write_json(directory / "monocle_first_spec.json", spec)
        specifications[case], references[case], roots_by_case[case] = spec, reference, roots
    sources = {path: fingerprint(path) for path in output.rglob("*") if path.is_file()}
    comparisons, runs = [], {}
    for case in CASES:
        print(f"Running frozen candidate: {case}", flush=True)
        spec = specifications[case]
        plan = plan_research(spec, output / case / "store")
        write_json(output / case / "plan.json", plan)
        if not plan["eligible"]:
            raise RuntimeError(f"Predeclared plan blocked: {plan['checks']}")
        table, runs[case] = run_case(
            output / case, spec, references[case], roots_by_case[case], design
        )
        comparisons.append(table.assign(case=case))
    comparison = pd.concat(comparisons, ignore_index=True)
    comparison.to_csv(output / "comparison.csv", index=False, na_rep="NA")
    assert all(fingerprint(path) == value for path, value in sources.items())
    summary = {
        "scientific_validation": "NOT_EVALUATED",
        "comparison_boundary": LIMIT,
        "truth_is_not_analysis_input": True,
        "sources_unchanged": True,
        "historical_outputs_unchanged": True,
        "any_method_failed": bool(comparison.method_status.ne("completed").any()),
        "sources": {str(path.relative_to(output)): value for path, value in sources.items()},
        "runs": runs,
        "comparison_rows": len(comparison),
        "no_ranking_or_winner_selected": True,
    }
    write_json(output / "demo_summary.json", summary)
    print(
        json.dumps(
            {
                "summary": str(output / "demo_summary.json"),
                "any_method_failed": summary["any_method_failed"],
                "comparison_rows": len(comparison),
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
