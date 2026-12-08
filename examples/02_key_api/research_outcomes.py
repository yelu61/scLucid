"""Run fixed Q06 measurements → index-sample cohort → descriptive Q17 outcomes.

From a checkout with scLucid dependencies available::

    PYTHONPATH=src python examples/02_key_api/research_outcomes.py \
        --output-dir /tmp/sclucid-outcomes-demo

The output directory must be new. Forty-eight synthetic patients contribute two
visits, but each has one explicitly declared index sample. No future visit can
rescue missing index-population measurements. Three prespecified model families
exercise continuous, binary and time-to-event associations, including constant,
missing and deliberately separating features. A scale sensitivity is declared
before baseline. All timing/provenance declarations are synthetic and unverified;
these engineering checks do not establish prediction, causality or clinical use.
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

SCORES = ["signal", "constant", "missing", "separation"]
FEATURES = [f"target_{name}" for name in SCORES]
MODELS = ["continuous", "binary", "survival"]
INDEX = "Prespecified synthetic visit 0, before every outcome window"
MEASUREMENT = {
    "definition": "synthetic-outcome-features-v1: fixed supplied obs formulas, target-population means",
    "origin": "external_fixed",
    "evaluation_role": "development",
}


def synthetic_inputs():
    """Include later measurements without allowing outcome-aware sample selection."""
    rng = np.random.default_rng(391)
    age = rng.normal(55, 10, 48)
    signal = 0.08 * (age - 55) + rng.normal(0, 1, 48)
    site = np.where(np.arange(48) % 2 == 0, "A", "B")
    # This baseline diagnostic feature deliberately determines a synthetic binary
    # endpoint, so logistic separation must remain non-estimable.
    separation = np.where((np.arange(48) // 2) % 2 == 0, -1.0, 1.0)
    binary = (separation > 0).astype(int)
    continuous = 0.7 * signal + 0.04 * age + 0.2 * (site == "B") + rng.normal(0, 0.8, 48)
    failure_time = rng.exponential(50 * np.exp(-0.2 * signal - 0.01 * (age - 55)))
    censor_time = rng.exponential(70, 48)
    clinical = pd.DataFrame(
        {
            "patient": [f"patient_{patient:02d}" for patient in range(48)],
            "index_sample": [f"patient_{patient:02d}_visit_0" for patient in range(48)],
            "age": age,
            "site": site,
            "continuous": continuous,
            "binary": binary,
            "time": np.minimum(failure_time, censor_time),
            "event": (failure_time <= censor_time).astype(int),
        }
    )
    clinical.loc[6, "age"] = np.nan
    rows = []
    for patient in range(48):
        for visit in range(2):
            target_cells = 4
            if visit == 0 and patient in {0, 1}:
                target_cells = 0
            elif visit == 0 and patient in {2, 3}:
                target_cells = 1
            for population, n_cells in [("Target", target_cells), ("Other", 4)]:
                for _ in range(n_cells):
                    score = signal[patient] + 100 * visit + (1000 if population == "Other" else 0)
                    if visit == 0 and patient in {4, 5}:
                        score = np.nan
                    rows.append(
                        {
                            "patient": f"patient_{patient:02d}",
                            "sample": f"patient_{patient:02d}_visit_{visit}",
                            "visit": visit,
                            "population": population,
                            "signal": score,
                            "constant": 2.0,
                            "missing": np.nan,
                            "separation": separation[patient] + 100 * visit,
                        }
                    )
    data = ad.AnnData(
        sparse.csr_matrix(np.ones((len(rows), 2), dtype=np.int64)),
        obs=pd.DataFrame(rows, index=[f"cell_{i}" for i in range(len(rows))]),
        var=pd.DataFrame(index=["G0", "G1"]),
    )
    return data, clinical


def model_parameters(kind):
    outcomes = {
        "continuous": {
            "kind": "continuous",
            "column": "continuous",
            "definition": "Synthetic post-index numeric endpoint with baseline age confounding",
        },
        "binary": {
            "kind": "binary",
            "column": "binary",
            "definition": "Synthetic post-index binary endpoint",
            "positive_definition": "One means the planted synthetic event occurs",
        },
        "survival": {
            "kind": "survival",
            "time": "time",
            "event": "event",
            "time_unit": "days",
            "time_origin": INDEX,
            "event_definition": "One means synthetic failure before censoring",
            "censoring_rule": "Independent synthetic censoring time; observe min(failure, censoring)",
            "ties": "efron",
        },
    }
    return {
        "unit_key": "patient",
        "features": FEATURES,
        "outcome": outcomes[kind],
        "covariates": {"numeric": ["age"], "categorical": {"site": ["A", "B"]}},
        "feature_scales": dict.fromkeys(FEATURES, 1.0),
        "min_units": 20,
        "min_events": 5,
        "missing_policy": "complete_case",
        "family_id": f"synthetic-{kind}-four-feature-family-v1",
        "measurement_timing": {
            "features": "known_at_index",
            "covariates": "known_at_index",
            "index_definition": INDEX,
            "outcome_window": "Synthetic follow-up after fixed visit 0",
        },
        "maxiter": 200,
        "tolerance": 1e-8,
    }


def specification(output):
    review = {
        "status": "accepted_with_limits",
        "evidence": "Prespecified synthetic index samples and fixed feature formulas in this script",
        "limitations": [
            "Synthetic development association only; no biological or clinical validation",
            "Timing, measurement provenance and independent units are declarations, not independently verified",
        ],
        "measurement": deepcopy(MEASUREMENT),
    }
    tasks = [
        {
            "id": "features",
            "adapter": "sample_summary",
            "question_ids": ["Q06"],
            "inputs": {"data": {"input": "cells"}},
            "parameters": {
                "score_keys": SCORES,
                "sample_col": "sample",
                "groupby": "population",
                "metadata_cols": ["patient", "visit"],
                "min_cells": 3,
            },
            "review": deepcopy(review),
        },
        {
            "id": "cohort",
            "adapter": "outcome_cohort",
            "question_ids": ["Q17"],
            "inputs": {
                "table": {"task": "features", "output": "table"},
                "clinical": {"input": "clinical"},
            },
            "parameters": {
                "sample_key": "sample",
                "unit_key": "patient",
                "index_sample_key": "index_sample",
                "population_key": "population",
                "feature_specs": [
                    {"name": feature, "value_col": score, "population": "Target"}
                    for feature, score in zip(FEATURES, SCORES)
                ],
                "clinical_columns": ["age", "site", "continuous", "binary", "time", "event"],
                "alignment": "exact",
                "index_definition": INDEX,
                "measurement": deepcopy(MEASUREMENT),
            },
            "review": deepcopy(review),
        },
    ]
    for kind in MODELS:
        tasks.append(
            {
                "id": kind,
                "adapter": "outcome_association",
                "question_ids": ["Q17"],
                "inputs": {
                    "cohort": {"task": "cohort", "output": "cohort"},
                    "audit": {"task": "cohort", "output": "audit"},
                },
                "parameters": model_parameters(kind),
                "review": deepcopy(review),
            }
        )
    return {
        "schema_version": "research-v0.2",
        "catalog_version": "rq-v2-draft",
        "research": {
            "entry": "R-custom",
            "question": "How do fixed index-population features associate with synthetic later outcomes?",
            "intended_use": "descriptive_association",
            "alternatives": [
                "Baseline covariate confounding",
                "Missing index measurements",
                "The deliberately planted separating feature",
            ],
            "unanswered": ["Causal effects", "External prediction", "Clinical utility"],
            "requires_malignancy": False,
        },
        "inputs": {
            name: {
                "path": str(output / filename),
                "kind": kind,
                "provenance": {
                    "source": f"research_outcomes.py synthetic fixture: {filename}",
                    "evidence_role": "engineering demonstration",
                },
            }
            for name, filename, kind in [
                ("cells", "synthetic_cells.h5ad", "h5ad"),
                ("clinical", "clinical.json", "table"),
            ]
        },
        "tasks": tasks,
    }


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def verified_outputs(store, run):
    if run["execution_status"] != "COMPLETED":
        raise RuntimeError(f"Outcomes example failed: {run['tasks']}")
    assert run["scientific_validation"] == "NOT_EVALUATED"
    outputs = {
        task: {
            port: read_task_output(store, run["run_id"], task, port) for port in record["outputs"]
        }
        for task, record in run["tasks"].items()
    }
    assert set(outputs["features"]) == {"table"}
    assert set(outputs["cohort"]) == {"cohort", "selection", "coverage", "audit"}
    cohort = outputs["cohort"]["cohort"]
    assert len(cohort) == 48 and cohort.patient.is_unique
    assert cohort.index_sample.str.endswith("_visit_0").all()
    assert cohort.target_signal.isna().sum() == 6
    assert cohort.target_missing.isna().all()
    assert cohort.target_signal.dropna().abs().max() < 10
    audit = outputs["cohort"]["audit"]
    assert audit["measurement"] == MEASUREMENT and audit["index_definition"] == INDEX
    coverage = outputs["cohort"]["coverage"]
    reasons = coverage.loc[coverage.feature.eq("target_signal"), "reason"].value_counts()
    assert reasons["missing_population"] == 2
    assert reasons["source_ineligible"] == 2
    assert reasons["missing_feature_value"] == 2
    selection = outputs["cohort"]["selection"]
    assert selection.reason.eq("not_index_sample").sum() == 48
    for kind in MODELS:
        result = outputs[kind]
        assert set(result) == {"table", "participants", "audit"}
        table = result["table"].set_index("feature")
        assert set(table.index) == set(FEATURES)
        assert table.loc["target_signal", "status"] == "ok"
        assert table.loc["target_signal", "n_units"] == 41
        assert np.isfinite(table.loc["target_signal", "effect"])
        constant_reason = "risk_set_rank_deficient" if kind == "survival" else "rank_deficient"
        assert table.loc["target_constant", "reason"] == constant_reason
        assert table.loc["target_missing", "status"] == "non_estimable"
        assert (
            table.loc[["target_constant", "target_missing"], ["effect", "pvalue", "pvalue_adj"]]
            .isna()
            .all()
            .all()
        )
        assert len(result["participants"]) == 48 * len(FEATURES)
        assert result["audit"]["scientific_validation"] == "NOT_EVALUATED"
        assert any(action["task_id"] == kind for action in run["feedback"]["actions"])
    binary = outputs["binary"]["table"].set_index("feature")
    assert binary.loc["target_separation", "reason"] == "separation"
    assert binary.loc["target_separation", ["effect", "pvalue", "pvalue_adj"]].isna().all()
    return outputs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    requested = parser.parse_args().output_dir.expanduser()
    if requested.exists() or requested.is_symlink():
        parser.error("--output-dir must not already exist; choose a new directory")
    output = requested.resolve()
    output.mkdir(parents=True, exist_ok=False)
    data, clinical = synthetic_inputs()
    data.write_h5ad(output / "synthetic_cells.h5ad")
    clinical.to_json(output / "clinical.json", orient="table", index=False)
    spec = specification(output)
    proposed = deepcopy(spec)
    for task in proposed["tasks"]:
        if task["id"] in MODELS:
            task["parameters"]["feature_scales"]["target_signal"] = 2.0
    write_json(output / "research_spec.json", spec)
    write_json(output / "prespecified_scale_revision.json", proposed)
    originals = {
        output / name: (output / name).read_bytes()
        for name in [
            "synthetic_cells.h5ad",
            "clinical.json",
            "research_spec.json",
            "prespecified_scale_revision.json",
        ]
    }
    store = output / "store"
    plan = plan_research(spec, store)
    write_json(output / "plan.json", plan)
    if not plan["eligible"]:
        raise RuntimeError(f"Example plan blocked: {plan['checks']}")

    first = run_research(spec, store)
    baseline = verified_outputs(store, first)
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
    cached = verified_outputs(store, repeated)
    assert all(node["reused"] for node in repeated["nodes"].values())
    for task, artifacts in baseline.items():
        for port, value in artifacts.items():
            if isinstance(value, pd.DataFrame):
                pd.testing.assert_frame_equal(value, cached[task][port])
            else:
                assert value == cached[task][port]
    revised_spec = revise_research(
        store,
        first["run_id"],
        proposed,
        rationale="Prespecified reporting-scale sensitivity: report target signal per two units instead of one",
        decisions=[
            "Keep measurements, index samples, endpoints, covariates, missingness and declared families fixed",
            "Recompute only model reporting scales; do not choose a scale by significance",
            "Retain all non-estimable hypotheses, participant exclusions and historical outputs",
        ],
    )
    write_json(output / "revised_research_spec.json", revised_spec)
    revised = run_research(revised_spec, store)
    changed = verified_outputs(store, revised)
    assert {task for task, node in revised["nodes"].items() if node["reused"]} == {
        "features",
        "cohort",
    }
    assert revised["parent_run"]["run_id"] == first["run_id"]
    for kind in MODELS:
        original = baseline[kind]["table"].set_index("feature").loc["target_signal"]
        updated = changed[kind]["table"].set_index("feature").loc["target_signal"]
        expected = 2 * original.effect if kind == "continuous" else original.effect**2
        np.testing.assert_allclose(updated.effect, expected, rtol=1e-7)
        np.testing.assert_allclose(updated.pvalue, original.pvalue, rtol=1e-7)
        np.testing.assert_allclose(updated.pvalue_adj, original.pvalue_adj, rtol=1e-7)
    assert all(path.read_bytes() == content for path, content in originals.items())
    assert all(path.read_bytes() == content for path, content in history.items())
    assert not list(store.rglob("*.h5ad"))
    summary = {
        "scope": "Synthetic fixed-index patient outcome engineering demonstration",
        "scientific_validation": "NOT_EVALUATED",
        "original_sources_unchanged": True,
        "historical_outputs_unchanged": True,
        "n_patients": 48,
        "n_source_samples": 96,
        "n_signal_complete_case_patients": 41,
        "n_declared_features_per_model": len(FEATURES),
        "sources": {
            path.name: {"sha256": hashlib.sha256(content).hexdigest(), "bytes": len(content)}
            for path, content in originals.items()
        },
        "baseline_model_status_counts": {
            kind: {
                str(status): int(n)
                for status, n in baseline[kind]["table"].status.value_counts().items()
            }
            for kind in MODELS
        },
        "prespecified_revision": str(output / "prespecified_scale_revision.json"),
        "runs": {
            name: {
                "run_id": run["run_id"],
                "report": str(store / "runs" / run["run_id"] / "report.md"),
                "reused": {task: node["reused"] for task, node in run["nodes"].items()},
                "scientific_validation": run["scientific_validation"],
                "research_status": run["feedback"]["research_status"],
            }
            for name, run in [
                ("baseline", first),
                ("repeat", repeated),
                ("scale_revision", revised),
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
