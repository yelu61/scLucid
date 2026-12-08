"""Compare coverage policies for precomputed fixed scores through public APIs.

PYTHONPATH=src python examples/02_key_api/research_method_competition.py \
    --output-dir /tmp/sclucid-method-competition

The output directory must not exist. This compares min_cells policies of the
same sample-summary function, not the accuracy of two biological tools. Eight
independent synthetic units each contribute one sample. Held-aside latent means
exist only in reference.json, never in the analysis input. All candidates,
including an intentional runtime failure and a not-applicable declaration, stay
in the denominator ledger. Repeats are explicit new competitions; no automatic
retry, threshold search or winner selection is performed.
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
    evaluate_method_candidates,
    plan_method_competition,
    read_method_competition,
    read_method_evaluation,
    read_research_run,
    read_task_output,
    run_method_candidates,
)
from scLucid.utils._table_io import write_table

CELL_COUNTS = (2, 3, 6, 6, 6, 6, 6, 6)
METRIC_REVISION_MIN_PAIRS = 7
LIMIT = "Coverage-policy comparison of the same fixed-score summary; not tool accuracy or biological validation"
EXPECTED_STATUSES = {
    "baseline": "COMPLETED",
    "missing_score": "FAILED",
    "strict": "COMPLETED",
    "not_applicable": "NOT_APPLICABLE",
}


def synthetic_inputs():
    """Freeze noisy observations and a separately held mean for each unit."""
    rng = np.random.default_rng(20261202)
    rows, reference = [], []
    for index, count in enumerate(CELL_COUNTS):
        sample, unit = f"sample_{index:02d}", f"unit_{index:02d}"
        latent = -1.5 + 0.5 * index
        for score in latent + rng.normal(0, 0.2, count):
            rows.append(dict(sample_id=sample, unit_id=unit, population="all", score=float(score)))
        reference.append(
            dict(
                observation_id=sample,
                sample_id=sample,
                unit_id=unit,
                reference_value=latent,
                reference_status="available",
            )
        )
    obs = pd.DataFrame(rows, index=[f"cell_{i:03d}" for i in range(len(rows))])
    obs = obs.iloc[rng.permutation(len(obs))].copy()
    data = ad.AnnData(
        sparse.csr_matrix((len(obs), 1)), obs=obs, var=pd.DataFrame(index=["unused_gene"])
    )
    return data, pd.DataFrame(reference)


def write_json(path, value):
    path.write_text(
        json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8"
    )


def fingerprint(path):
    content = path.read_bytes()
    return {"sha256": hashlib.sha256(content).hexdigest(), "bytes": len(content)}


def specification(output):
    output = Path(output).resolve()
    measurement = {
        "definition": "Frozen per-cell noisy score on the declared linear scale",
        "origin": "external_fixed",
        "evaluation_role": "development",
    }
    workflow = {
        "schema_version": "research-v0.2",
        "catalog_version": "rq-v2-draft",
        "research": {
            "entry": "R-custom",
            "question": "How does a fixed coverage threshold affect sample summaries?",
            "intended_use": "exploratory",
            "alternatives": ["Coverage exclusions change the evaluated population"],
            "unanswered": ["Biological accuracy", "Generalisation beyond this fixture"],
            "requires_malignancy": False,
        },
        "inputs": {
            "cells": {
                "path": str(output / "cells.h5ad"),
                "kind": "h5ad",
                "provenance": {
                    "source": "Frozen noisy fixed-score fixture",
                    "evidence_role": "engineering_simulation",
                },
            }
        },
        "tasks": [
            {
                "id": "summary",
                "adapter": "sample_summary",
                "question_ids": ["Q06"],
                "inputs": {"data": {"input": "cells"}},
                "parameters": {
                    "score_keys": ["score"],
                    "sample_col": "sample_id",
                    "groupby": "population",
                    "metadata_cols": ["unit_id"],
                    "min_cells": 1,
                },
                "review": {
                    "status": "accepted_with_limits",
                    "evidence": "Predeclared synthetic fixed-score coverage policies",
                    "limitations": [LIMIT],
                    "measurement": measurement,
                },
            }
        ],
    }
    method = {
        "method_id": "sample_summary_coverage_policy",
        "implementation_provenance": "scLucid sample_summary adapter and summarize_sample_scores",
        "adoption_evidence": "Not assessed; this is a policy demonstration of one local function",
        "maintenance_evidence": "Local implementation and source identity retained by research execution",
        "representation_id": "same_frozen_precomputed_score",
        "supervision_id": "no_reference_supplied_to_summary",
        "quantity_id": "sample_mean_fixed_score",
        "scale_id": "original_linear_score",
        "value_unit": "arbitrary_score_units",
        "known_training_unit_ids": [],
    }
    outputs = {
        "task": "summary",
        "values_port": "table",
        "identities_port": "table",
        "observation_key": "sample_id",
        "sample_key": "sample_id",
        "unit_key": "unit_id",
        "value_key": "score",
        "eligibility": {"column": "eligible", "allowed_values": [True]},
        "components": None,
        "single_component_id": "sample_mean",
    }
    baseline = {
        "id": "baseline",
        "role": "baseline",
        "applicability": "eligible",
        "reason": "Prespecified min_cells=1 coverage policy",
        "workflow": workflow,
        "outputs": outputs,
        "method": method,
    }
    failure = deepcopy(baseline)
    failure.update(
        id="missing_score",
        role="challenger",
        reason="Intentional unavailable score field tests runtime failure isolation",
    )
    failure["workflow"]["tasks"][0]["parameters"]["score_keys"] = ["missing_score"]
    failure["outputs"]["value_key"] = "missing_score"
    strict = deepcopy(baseline)
    strict.update(
        id="strict",
        role="challenger",
        reason="Prespecified min_cells=5 coverage policy; run after intentional failure",
    )
    strict["workflow"]["tasks"][0]["parameters"]["min_cells"] = 5
    absent = deepcopy(baseline)
    absent.update(
        id="not_applicable",
        role="challenger",
        applicability="not_applicable",
        reason="No external score available in this fixture; no substitute or installation",
        workflow=None,
        outputs=None,
    )
    return {
        "schema_version": "method-competition-v0.1",
        "question": {
            "research_entry": "R-custom",
            "question": "How do two fixed coverage policies trade sample availability against error to held-aside means?",
            "estimand": "Descriptive sample-mean agreement and complete eight-unit coverage",
            "population": "Eight synthetic independent units, one sample each, no repeated visits",
            "data_role": "engineering_simulation",
            "limitations": [
                LIMIT,
                "Complete-case metrics use different subsets under the two coverage policies",
                "No automatic policy winner or patient-level inference",
            ],
        },
        "reference": {
            "path": str(output / "reference.json"),
            "provenance": "Held-aside synthetic unit means; never an analysis input",
            "contract": {
                "target_id": "frozen_unit_mean",
                "reference_kind": "synthetic_order",
                "quantity_id": method["quantity_id"],
                "scale_id": method["scale_id"],
                "value_unit": method["value_unit"],
                "provenance": "Known mean of the frozen synthetic data-generating distribution",
            },
        },
        "candidates": [baseline, failure, strict, absent],
        "evaluation": {
            "metrics": [
                {"name": "signed_spearman", "min_pairs": 3},
                {"name": "mae", "min_pairs": 1},
                {"name": "rmse", "min_pairs": 1},
            ],
            "mode": "across_units",
            "comparability": "matched",
        },
    }


def prepare_inputs(output):
    """Write every input and all three explicit designs before candidate execution."""
    output = Path(output).resolve()
    output.mkdir(parents=True, exist_ok=False)
    data, reference = synthetic_inputs()
    data.write_h5ad(output / "cells.h5ad")
    write_table(output / "reference.json", reference, index=False)
    initial = specification(output)
    revised = deepcopy(initial)
    revised["evaluation"]["metrics"][1]["min_pairs"] = METRIC_REVISION_MIN_PAIRS
    designs = {"initial": initial, "repeat": deepcopy(initial), "metrics_revision": revised}
    for label, spec in designs.items():
        write_json(output / f"{label}_spec.json", spec)
    write_json(
        output / "predeclared_design.json",
        {
            "random_state": 20261202,
            "cell_counts": list(CELL_COUNTS),
            "n_independent_units": 8,
            "coverage_policies": [1, 5],
            "metric_revision": {"metric": "mae", "min_pairs": METRIC_REVISION_MIN_PAIRS},
            "execution_order": list(EXPECTED_STATUSES),
            "repeat_policy": "Each new competition explicitly attempts eligible candidates once; no internal retry",
            "comparison_boundary": LIMIT,
            "scientific_validation": "NOT_EVALUATED",
        },
    )
    return designs


def remember(directories, history):
    for directory in directories:
        for path in directory.rglob("*"):
            if path.is_file():
                actual = fingerprint(path)
                if path in history:
                    assert history[path] == actual
                history[path] = actual


def verify_readback(store, record, evaluation):
    """Read every run/port, including the sealed failure, and every evaluation output."""
    cid = record["competition_id"]
    assert read_method_competition(store, cid) == record
    assert record["execution_status"] == "COMPLETED"
    assert {
        key: value["status"] for key, value in record["candidates"].items()
    } == EXPECTED_STATUSES
    directories = [store / "competitions" / cid]
    ports, reuse, failed_run = 0, {}, None
    for candidate_id, state in record["candidates"].items():
        if state["run"] is None:
            assert candidate_id == "not_applicable"
            continue
        run = read_research_run(store, state["run"]["run_id"])
        assert run["execution_status"] == EXPECTED_STATUSES[candidate_id]
        directories.append(store / "runs" / run["run_id"])
        directories.extend(store / node["path"] for node in run["nodes"].values())
        if candidate_id == "missing_score":
            assert "missing_score" in json.dumps(run["error"])
            failed_run = run["run_id"]
        else:
            reuse[candidate_id] = all(node["reused"] for node in run["nodes"].values())
        for task_id, task in run["tasks"].items():
            for port in task.get("outputs", {}):
                table = read_task_output(store, run["run_id"], task_id, port)
                assert len(table) == 8
                ports += 1
    eid = evaluation["record"]["evaluation_id"]
    reread = read_method_evaluation(store, cid, eid)
    assert reread["record"] == evaluation["record"]
    for port in evaluation["record"]["outputs"]:
        if isinstance(evaluation[port], pd.DataFrame):
            pd.testing.assert_frame_equal(evaluation[port], reread[port])
        else:
            assert evaluation[port] == reread[port]
    directories.append(store / "method_evaluations" / eid)
    return directories, ports, reuse, failed_run


def verify_metrics(evaluation, *, revised):
    table = evaluation["metrics"].set_index(["candidate_id", "metric"])
    assert len(table) == 12 and table.n_expected.eq(8).all()
    assert table.loc["baseline"].n_paired.eq(8).all()
    assert table.loc["strict"].n_paired.eq(6).all()
    assert table.loc["strict"].n_ineligible.eq(2).all()
    assert table.loc["strict"].n_prediction_na.eq(2).all()
    assert table.loc["baseline"].value.notna().all()
    if revised:
        assert pd.isna(table.loc[("strict", "mae"), "value"])
        assert table.loc[("strict", "mae"), "status"] == "insufficient_pairs"
    else:
        assert table.loc["strict"].value.notna().all()
    for candidate in ["missing_score", "not_applicable"]:
        assert table.loc[candidate].value.isna().all()
        assert table.loc[candidate].n_prediction_defined.isna().all()
        assert table.loc[candidate].n_paired.isna().all()
    assert len(evaluation["observations"]) == 32
    assert evaluation["record"]["selection_status"] == "not_performed"
    assert evaluation["feedback"]["research_status"] == "REVIEW_REQUIRED"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    requested = args.output_dir.expanduser()
    if requested.exists() or requested.is_symlink():
        parser.error("--output-dir must not exist")
    output = requested.resolve()
    designs = prepare_inputs(output)
    sources = {path: fingerprint(path) for path in output.iterdir() if path.is_file()}
    script_source = fingerprint(Path(__file__).resolve())
    store, history, summaries, failed_runs = output / "store", {}, {}, []
    implementation = None
    for label, spec in designs.items():
        plan = plan_method_competition(spec, store)
        write_json(output / f"{label}_plan.json", plan)
        if not plan["eligible"]:
            raise RuntimeError(f"Prespecified competition blocked: {plan['checks']}")
        print(f"Running explicit competition: {label}", flush=True)
        record = run_method_candidates(spec, store)
        if implementation is None:
            implementation = record["frozen"]["implementation"]
        assert record["frozen"]["implementation"] == implementation
        evaluation = evaluate_method_candidates(store, record["competition_id"])
        assert not evaluation["reused"]
        verify_metrics(evaluation, revised=label == "metrics_revision")
        directories, ports, reuse, failure = verify_readback(store, record, evaluation)
        remember(directories, history)
        repeated_evaluation = evaluate_method_candidates(store, record["competition_id"])
        assert repeated_evaluation["reused"]
        verify_readback(store, record, repeated_evaluation)
        assert repeated_evaluation["record"] == evaluation["record"]
        assert all(fingerprint(path) == value for path, value in history.items())
        assert all(reuse.values()) if label != "initial" else not any(reuse.values())
        failed_runs.append(failure)
        summaries[label] = {
            "competition_id": record["competition_id"],
            "evaluation_id": evaluation["record"]["evaluation_id"],
            "candidate_statuses": {
                key: value["status"] for key, value in record["candidates"].items()
            },
            "successful_nodes_reused": reuse,
            "evaluation_repeat_reused": True,
            "task_ports_read": ports,
            "evaluation_ports_read": len(evaluation["record"]["outputs"]),
            "failed_run_id": failure,
            "metrics": json.loads(
                evaluation["metrics"].to_json(orient="records", double_precision=15)
            ),
        }
    assert len(set(failed_runs)) == 3 and None not in failed_runs
    assert all(fingerprint(path) == value for path, value in sources.items())
    assert fingerprint(Path(__file__).resolve()) == script_source
    assert all(fingerprint(path) == value for path, value in history.items())
    write_json(
        output / "historical_hashes.json",
        {str(path.relative_to(output)): value for path, value in history.items()},
    )
    summary = {
        "scientific_validation": "NOT_EVALUATED",
        "comparison_boundary": LIMIT,
        "reference_is_not_analysis_input": True,
        "sources_unchanged": True,
        "history_unchanged": True,
        "source_digest": implementation["source_digest"],
        "script_source": script_source,
        "sources": {str(path.relative_to(output)): value for path, value in sources.items()},
        "n_expected_units": 8,
        "baseline_paired": 8,
        "strict_paired": 6,
        "no_winner": True,
        "automatic_retry": False,
        "explicit_failed_candidate_attempts": len(failed_runs),
        "competitions": summaries,
    }
    write_json(output / "demo_summary.json", summary)
    print(
        json.dumps(
            {
                "summary": str(output / "demo_summary.json"),
                "candidate_statuses": EXPECTED_STATUSES,
                "baseline_paired": 8,
                "strict_paired": 6,
                "no_winner": True,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
