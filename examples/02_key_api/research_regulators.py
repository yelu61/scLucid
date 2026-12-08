"""Compare real ULM/MLM activity of mean log-expression profiles, with unknown truth.

PYTHONPATH=src python examples/02_key_api/research_regulators.py --output-dir /tmp/sclucid-regulator-demo

The output directory must be new. Each of four observed units supplies one sample
and two fixed populations. Two additional units retain missing and empty samples.
Profiles use the mean of a declared log1p layer, not mean per-cell activities.
All genes remain the response background, including non-target and zero genes.
Signed priors, a target-coverage revision and both methods are fixed before
fitting. Gene-model diagnostics and the separate four-unit paired comparison
have different denominators. Independent activity truth is unavailable; neither
an OLS arithmetic check nor agreement between methods selects a biological winner.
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
from scipy.stats import t as student_t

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

METHODS = ("ulm", "mlm")
REGULATORS = ["TF_A", "TF_B", "TF_border", "unit_id"]
POPULATIONS = ["A", "B"]
PORTS = {
    "profiles": {"profiles", "observations", "genes", "audit"},
    "activity": {"table", "sample_table", "observations", "regulators", "resource", "audit"},
    "comparison": {"table"},
}
LIMIT = "Synthetic fixed-prior activity candidates; no independent TF truth, de novo network inference, causal regulation or automatic winner"


def observation_id(sample, population):
    payload = json.dumps([sample, population], ensure_ascii=False, separators=(",", ":"))
    return hashlib.sha256(payload.encode()).hexdigest()


def score_column(regulator):
    return "tf_" + hashlib.sha256(regulator.encode()).hexdigest()


def synthetic_inputs():
    """Keep a signed noncollinear prior, incomplete TF coverage and an X decoy."""
    genes = [*[f"G{i}" for i in range(1, 13)], "G_ZERO", "sample_id"]
    edges = [
        ("TF_A", "G1", 1.0),
        ("TF_A", "G2", -1.0),
        ("TF_A", "G3", 1.0),
        ("TF_A", "G4", -1.0),
        ("TF_B", "G3", 1.0),
        ("TF_B", "G5", 1.0),
        ("TF_B", "G6", -1.0),
        ("TF_B", "G7", -1.0),
        ("TF_border", "G8", 1.0),
        ("TF_border", "G9", -1.0),
        ("TF_border", "G10", 1.0),
        ("unit_id", "G1", 1.0),
        ("unit_id", "MISSING", -1.0),
    ]
    resource = pd.DataFrame(edges, columns=["source", "target", "weight"])
    weights = np.zeros((len(genes), 3))
    for source, target, weight in edges:
        if source in REGULATORS[:3]:
            weights[genes.index(target), REGULATORS.index(source)] = weight
    residual = np.array([0.3, -0.4, 0.2, 0.5, -0.2, 0.6, -0.1, 0.7, -0.3, 0.2, 0.8, -0.6, 0, 0.4])
    rows, expression = [], []
    shifts = [0.5, 0.8, 0.55, 0.9]
    for unit in range(4):
        for population in POPULATIONS:
            coeff = np.array(
                [
                    0.6 + 0.1 * unit + (shifts[unit] if population == "B" else 0),
                    0.4 + 0.05 * unit - (0.2 if population == "B" else 0),
                    0.15 + 0.1 * unit + (0.2 - 0.05 * unit if population == "B" else 0),
                ]
            )
            profile = 4 + weights @ coeff + residual * (1 + 0.12 * unit)
            profile[genes.index("G_ZERO")] = 0
            for offset in [-0.15, -0.05, 0.05, 0.15]:
                rows.append(
                    {"sample_id": f"s{unit+1}", "unit_id": f"p{unit+1}", "population": population}
                )
                expression.append(profile + offset * residual)
    for _ in range(2):
        rows.append({"sample_id": "s1", "unit_id": "p1", "population": "Uncertain"})
        expression.append(np.array([2.0 if gene != "G_ZERO" else 0.0 for gene in genes]))
    data = ad.AnnData(
        sparse.csr_matrix(np.full((len(rows), len(genes)), 29.0)),
        obs=pd.DataFrame(rows, index=[f"cell_{i:03d}" for i in range(len(rows))]),
        var=pd.DataFrame(index=genes),
    )
    data.layers["log1p"] = sparse.csr_matrix(np.asarray(expression))
    samples = pd.DataFrame(
        [(f"s{i}", f"p{i}", "observed") for i in range(1, 5)]
        + [("s_missing", "p_missing", "missing"), ("s_empty", "p_empty", "observed")],
        columns=["sample_id", "unit_id", "status"],
    )
    reference = pd.DataFrame(
        [
            {
                "observation_id": observation_id(sample.sample_id, population),
                "sample_id": sample.sample_id,
                "unit_id": sample.unit_id,
                "reference_value": np.nan,
                "reference_status": "unavailable",
            }
            for sample in samples.itertuples(index=False)
            for population in POPULATIONS
        ]
    )
    return data, resource, samples, reference


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def fingerprint(path):
    raw = path.read_bytes()
    return {"sha256": hashlib.sha256(raw).hexdigest(), "bytes": len(raw)}


def specification(output):
    review = {
        "status": "accepted_with_limits",
        "evidence": "Prespecified synthetic profile, signed prior and full sample roster",
        "limitations": [LIMIT, "Mean log-expression activity differs from mean cell activity"],
    }
    workflow = {
        "schema_version": "research-v0.2",
        "catalog_version": "rq-v2-draft",
        "research": {
            "entry": "R05",
            "question": "Which fixed-prior regulator activity candidates differ between predefined A and B populations?",
            "intended_use": "descriptive_association",
            "alternatives": [
                "Shared targets",
                "Expression background",
                "Population sampling",
                "Prior resource coverage",
            ],
            "unanswered": ["Independent TF activity truth", "Direct binding", "Causal regulation"],
            "requires_malignancy": False,
        },
        "inputs": {
            name: {
                "path": str(output / filename),
                "kind": kind,
                "provenance": {"source": declaration, "evidence_role": "engineering_simulation"},
            }
            for name, filename, kind, declaration in [
                ("cells", "cells.h5ad", "h5ad", "Fixed synthetic log1p layer with unused X decoy"),
                (
                    "resource",
                    "resource.json",
                    "table",
                    "Frozen synthetic signed TF-target prior; not a biological accuracy benchmark",
                ),
                (
                    "samples",
                    "samples.json",
                    "table",
                    "Six declared units, four observed pairs, one missing sample and one empty sample",
                ),
            ]
        },
        "tasks": [
            {
                "id": "profiles",
                "adapter": "regulator_profiles",
                "question_ids": ["Q08"],
                "inputs": {"data": {"input": "cells"}, "samples": {"input": "samples"}},
                "parameters": {
                    "sample_key": "sample_id",
                    "unit_key": "unit_id",
                    "groupby": "population",
                    "populations": POPULATIONS,
                    "layer": "log1p",
                    "min_cells": 3,
                    "expression_provenance": {
                        "definition": "Fixed synthetic nonnegative expression on natural-log1p scale",
                        "normalization": "Values supplied directly on log1p scale; task performs only arithmetic mean, no rescaling",
                        "scale": "log1p",
                        "species": "human",
                        "gene_namespace": "symbol",
                    },
                    "population_provenance": {
                        "definition": "Fixed synthetic A/B populations; Uncertain retained only in total captured cells",
                        "method": "supplied_synthetic_labels",
                        "version": "1",
                        "source": "research_regulators.py synthetic_inputs",
                        "origin": "external_fixed",
                    },
                },
                "review": deepcopy(review),
            },
            {
                "id": "activity",
                "adapter": "regulator_activity",
                "question_ids": ["Q08"],
                "inputs": {
                    **{
                        port: {"task": "profiles", "output": port}
                        for port in ["profiles", "observations", "genes", "audit"]
                    },
                    "resource": {"input": "resource"},
                },
                "parameters": {
                    "method": "ulm",
                    "min_targets": 3,
                    "resource_provenance": {
                        "resource_id": "synthetic-signed-prior",
                        "version": "1",
                        "source": "Prespecified synthetic signed edges; no experimental TF validation",
                        "species": "human",
                        "gene_namespace": "symbol",
                    },
                },
                "review": deepcopy(review),
            },
            {
                "id": "comparison",
                "adapter": "score_comparison",
                "question_ids": ["Q06"],
                "inputs": {"table": {"task": "activity", "output": "sample_table"}},
                "parameters": {
                    "score_keys": [score_column(name) for name in REGULATORS],
                    "sample_col": "observation_id",
                    "condition_col": "population_id",
                    "contrasts": [["A", "B"]],
                    "experimental_unit_col": "unit_id",
                    "method": "paired_t",
                    "min_samples_per_condition": 3,
                    "groupby": None,
                    "pairing_col": "unit_id",
                },
                "review": deepcopy(review),
            },
        ],
    }
    candidates = []
    for method in METHODS:
        current = deepcopy(workflow)
        current["tasks"][1]["parameters"]["method"] = method
        current["tasks"][2]["review"]["measurement"] = {
            "definition": f"Synthetic-prior-v1 {method} t-score on arithmetic mean log1p profiles; fixed gene/TF universe; upstream audit binds the prespecified target-coverage sensitivity",
            "origin": "external_fixed",
            "evaluation_role": "development",
        }
        candidates.append(
            {
                "id": method,
                "role": "baseline" if method == "ulm" else "challenger",
                "applicability": "eligible",
                "reason": "Fixed signed prior and common mean-expression profile; distinct marginal versus joint models",
                "workflow": current,
                "outputs": {
                    "task": "activity",
                    "values_port": "table",
                    "identities_port": "observations",
                    "observation_key": "observation_id",
                    "sample_key": "sample_id",
                    "unit_key": "unit_id",
                    "value_key": "activity",
                    "eligibility": {"column": "eligible", "allowed_values": [True]},
                    "components": {
                        "column": "regulator_id",
                        "inventory_port": "regulators",
                        "inventory_column": "regulator_id",
                    },
                    "single_component_id": None,
                },
                "method": {
                    "method_id": f"decoupler.{method}",
                    "implementation_provenance": "Installed decoupler ULM/MLM; native t-score on fixed full gene background",
                    "adoption_evidence": "Published decoupleR candidate: https://pmc.ncbi.nlm.nih.gov/articles/PMC9710656/ ; no popularity ranking inferred",
                    "maintenance_evidence": f"Installed decoupler 2.1.6; backend contents fingerprinted at execution; official method documentation: https://decoupler.scverse.org/en/latest/api/generated/decoupler.mt.{method}.html",
                    "representation_id": "mean-log1p-profile-full-measured-genes-v1",
                    "supervision_id": "synthetic-fixed-populations-signed-prior-no-TF-truth",
                    "quantity_id": f"{method}_regulator_activity_t_statistic",
                    "scale_id": f"{method}_native_t_score",
                    "value_unit": "dimensionless",
                    "known_training_unit_ids": [],
                },
            }
        )
    return {
        "schema_version": "method-competition-v0.1",
        "question": {
            "research_entry": "R05",
            "question": "How do real fixed-prior activity methods retain coverage and unit-aware state comparisons?",
            "estimand": "ULM marginal and MLM joint t-scores on sample-by-population mean log-expression profiles",
            "population": "Four observed independent units with paired A/B populations plus missing and empty units",
            "data_role": "engineering_simulation",
            "limitations": [LIMIT, "All TF truth unavailable; OLS oracle checks only arithmetic"],
        },
        "reference": {
            "path": str(output / "reference.json"),
            "provenance": "Full sample-by-population roster; no TF-specific activity truth",
            "contract": {
                "target_id": "TF-truth-unavailable",
                "reference_kind": "unavailable",
                "quantity_id": "unknown_TF_activity",
                "scale_id": "unavailable",
                "value_unit": "unavailable",
                "provenance": "Synthetic expression does not supply independent biological activity truth",
            },
        },
        "candidates": candidates,
        "evaluation": {
            "metrics": [{"name": "signed_spearman", "min_pairs": 3}],
            "mode": "within_unit",
            "comparability": "mixed_descriptive",
        },
    }


def prepare_inputs(output):
    output = Path(output).resolve()
    output.mkdir(parents=True, exist_ok=False)
    data, resource, samples, reference = synthetic_inputs()
    data.write_h5ad(output / "cells.h5ad")
    for name, table in [("resource", resource), ("samples", samples), ("reference", reference)]:
        write_table(output / f"{name}.json", table, index=False)
    initial = specification(output)
    revised = deepcopy(initial)
    for candidate in revised["candidates"]:
        candidate["workflow"]["tasks"][1]["parameters"]["min_targets"] = 4
    designs = {"initial": initial, "repeat": deepcopy(initial), "coverage_revision": revised}
    for label, spec in designs.items():
        write_json(output / f"{label}_spec.json", spec)
    return designs


def ols_oracle(profile, genes, resource, method, retained):
    """Independent least-squares arithmetic; no decoupler internals or TF truth."""
    weights = np.zeros((len(genes), len(retained)))
    for row in resource.itertuples(index=False):
        if row.target in genes and row.source in retained:
            weights[genes.index(row.target), retained.index(row.source)] = row.weight
    estimates, probabilities = [], []
    for index, _ in enumerate(retained):
        design = np.column_stack(
            (np.ones(len(genes)), weights if method == "mlm" else weights[:, index])
        )
        beta = np.linalg.lstsq(design, profile, rcond=None)[0]
        residual = profile - design @ beta
        df = len(genes) - design.shape[1]
        variance = float(residual @ residual) / df
        standard_errors = np.sqrt(np.diag(variance * np.linalg.inv(design.T @ design)))
        coefficient = index + 1 if method == "mlm" else 1
        statistic = float(beta[coefficient] / standard_errors[coefficient])
        estimates.append(statistic)
        probabilities.append(float(2 * student_t.sf(abs(statistic), df)))
    if method == "ulm":
        order = np.argsort(probabilities)
        ranked = np.asarray(probabilities)[order] * len(retained) / np.arange(1, len(retained) + 1)
        adjusted = np.minimum(1, np.minimum.accumulate(ranked[::-1])[::-1])
        probabilities = np.asarray(probabilities)
        probabilities[order] = adjusted
    return dict(zip(retained, estimates)), dict(zip(retained, probabilities))


def verify_outputs(outputs, method, *, revised):
    assert {task: set(value) for task, value in outputs.items()} == PORTS
    data, resource, samples, _ = synthetic_inputs()
    prepared, result = outputs["profiles"], outputs["activity"]
    observations, genes = prepared["observations"], prepared["genes"]
    assert len(observations) == 12 and len(genes) == 14
    assert set(observations.sample_id) == set(samples.sample_id)
    assert observations.eligible.sum() == 8
    assert observations.loc[observations.sample_id.eq("s1"), "total_cells"].eq(10).all()
    assert observations.loc[observations.sample_id.eq("s_missing"), "n_cells"].isna().all()
    assert observations.loc[observations.sample_id.eq("s_empty"), "n_cells"].eq(0).all()
    assert set(genes.gene_id) == set(data.var_names)
    assert prepared["audit"]["scientific_validation"] == "NOT_EVALUATED"
    assert prepared["audit"]["expression_source"] == {
        "layer": "log1p",
        "raw": False,
        "scale": "log1p",
    }
    assert result["audit"]["scientific_validation"] == "NOT_EVALUATED"
    assert result["audit"]["upstream_profile_id"] == prepared["audit"]["profile_id"]
    pd.testing.assert_frame_equal(result["observations"], observations)
    mapping = result["regulators"].set_index("regulator_id").score_column.to_dict()
    assert mapping == {name: score_column(name) for name in REGULATORS}
    assert len(result["table"]) == 48 and len(result["sample_table"]) == 12
    table = result["table"].set_index(["observation_id", "regulator_id"])
    profiles = prepared["profiles"].set_index("observation_id")
    wide = result["sample_table"].set_index("observation_id")
    columns = genes.set_index("gene_id").loc[list(data.var_names), "column"].tolist()
    retained = ["TF_A", "TF_B"] if revised else ["TF_A", "TF_B", "TF_border"]
    paired_values = {name: {} for name in retained}
    max_error = 0.0
    for row in observations.itertuples(index=False):
        if not row.eligible:
            assert table.loc[row.observation_id].activity.isna().all()
            assert not table.loc[row.observation_id].eligible.any()
            continue
        mask = data.obs.sample_id.eq(row.sample_id) & data.obs.population.eq(row.population_id)
        expected = np.asarray(data.layers["log1p"][mask.to_numpy()].mean(axis=0)).ravel()
        np.testing.assert_allclose(
            profiles.loc[row.observation_id, columns].astype(float), expected, atol=1e-14
        )
        activity, diagnostic = ols_oracle(
            expected, list(data.var_names), resource, method, retained
        )
        for regulator in REGULATORS:
            native = table.loc[(row.observation_id, regulator)]
            if regulator not in retained:
                assert not native.eligible and pd.isna(native.activity)
                assert pd.isna(wide.loc[row.observation_id, mapping[regulator]])
                continue
            assert native.eligible
            np.testing.assert_allclose(native.activity, activity[regulator], rtol=1e-8, atol=1e-10)
            max_error = max(max_error, abs(float(native.activity) - activity[regulator]))
            diagnostic_column = "native_padj" if method == "ulm" else "native_pvalue"
            np.testing.assert_allclose(
                native[diagnostic_column],
                diagnostic[regulator],
                rtol=1e-7 if method == "ulm" else 1e-8,
                atol=1e-12,
            )
            other = "native_pvalue" if method == "ulm" else "native_padj"
            assert other not in table or pd.isna(native[other])
            np.testing.assert_allclose(
                wide.loc[row.observation_id, mapping[regulator]], native.activity
            )
            paired_values[regulator].setdefault(row.unit_id, {})[row.population_id] = float(
                native.activity
            )
    comparison = outputs["comparison"]["table"].set_index("score")
    assert len(comparison) == 4
    for regulator in REGULATORS:
        row = comparison.loc[mapping[regulator]]
        if regulator not in retained:
            assert row.n_pairs == 0 and pd.isna(row.p_value)
            continue
        differences = [states["B"] - states["A"] for states in paired_values[regulator].values()]
        assert row.n_pairs == row.n_units_condition1 == row.n_units_condition2 == 4
        np.testing.assert_allclose(row.difference, np.mean(differences), atol=1e-12)
        assert row.status == "ok" and np.isfinite(row.p_value) and np.isfinite(row.q_value)
    return max_error


def verify_readback(store, record, evaluation, *, revised):
    assert read_method_competition(store, record["competition_id"]) == record
    assert record["execution_status"] == "COMPLETED"
    reuse, results, errors, ports = {}, {}, {}, 0
    for method in METHODS:
        state = record["candidates"][method]
        assert state["status"] == "COMPLETED"
        run = read_research_run(store, state["run"]["run_id"])
        assert run["execution_status"] == "COMPLETED"
        assert (
            record["frozen"]["candidate_external_environments"][method]
            == run["external_environments"]
        )
        outputs = {
            task: {
                port: read_task_output(store, run["run_id"], task, port)
                for port in entry["outputs"]
            }
            for task, entry in run["tasks"].items()
        }
        tasks = {task["id"]: task for task in run["specification"]["tasks"]}
        for task in ["profiles", "activity"]:
            assert outputs[task]["audit"]["parameters"] == tasks[task]["parameters"]
        audit = outputs["activity"]["audit"]
        assert audit["backend"] == run["external_environments"]["activity"]
        assert audit["native_parameters"] == {
            "tmin": 4 if revised else 3,
            "raw": False,
            "empty": False,
            "bsize": 250000,
            "tval": True,
        }
        assert audit["design"]["n_measured_genes"] == 14
        assert audit["native_probability"] == (
            "within_profile_BH_across_modeled_regulators"
            if method == "ulm"
            else "unadjusted_gene_model_two_sided_t"
        )
        errors[method] = verify_outputs(outputs, method, revised=revised)
        results[method] = outputs
        reuse[method] = {task: node["reused"] for task, node in run["nodes"].items()}
        ports += sum(map(len, outputs.values()))
    reread = read_method_evaluation(
        store, record["competition_id"], evaluation["record"]["evaluation_id"]
    )
    assert reread["record"] == evaluation["record"]
    for port in evaluation["record"]["outputs"]:
        if isinstance(evaluation[port], pd.DataFrame):
            pd.testing.assert_frame_equal(evaluation[port], reread[port])
        else:
            assert evaluation[port] == reread[port]
    assert len(reread["metrics"]) == 48
    assert reread["metrics"].status.eq("reference_unavailable").all()
    assert (
        reread["metrics"].value.isna().all() and reread["metrics"].n_reference_defined.eq(0).all()
    )
    assert reread["metrics"].n_expected.eq(2).all()
    assert len(reread["observations"]) == 96
    assert reread["record"]["selection_status"] == "not_performed"
    assert reread["feedback"]["research_status"] == "REVIEW_REQUIRED"
    return reuse, results, errors, ports


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    requested = parser.parse_args().output_dir.expanduser()
    if requested.exists() or requested.is_symlink():
        parser.error("--output-dir must not exist")
    output = requested.resolve()
    designs = prepare_inputs(output)
    sources = {path: fingerprint(path) for path in output.iterdir() if path.is_file()}
    script_source = fingerprint(Path(__file__).resolve())
    store, history, summaries, initial, implementation = output / "store", {}, {}, None, None
    for label, spec in designs.items():
        plan = plan_method_competition(spec, store)
        write_json(output / f"{label}_plan.json", plan)
        if not plan["eligible"]:
            raise RuntimeError(f"Prespecified competition blocked: {plan['checks']}")
        record = run_method_candidates(spec, store)
        implementation = implementation or record["frozen"]["implementation"]
        assert record["frozen"]["implementation"] == implementation
        evaluation = evaluate_method_candidates(store, record["competition_id"])
        assert not evaluation["reused"]
        reuse, results, errors, ports = verify_readback(
            store, record, evaluation, revised=label == "coverage_revision"
        )
        for method in METHODS:
            expected = {
                "profiles": label != "initial" or method == "mlm",
                "activity": label == "repeat",
                "comparison": label == "repeat",
            }
            assert reuse[method] == expected
            if initial is not None:
                for task in PORTS if label == "repeat" else ["profiles"]:
                    for port, value in initial[method][task].items():
                        if isinstance(value, pd.DataFrame):
                            pd.testing.assert_frame_equal(value, results[method][task][port])
                        else:
                            assert value == results[method][task][port]
        initial = initial or results
        assert all(fingerprint(path) == identity for path, identity in history.items())
        for path in store.rglob("*"):
            if path.is_file():
                history[path] = fingerprint(path)
        repeated = evaluate_method_candidates(store, record["competition_id"])
        assert repeated["reused"] and repeated["record"] == evaluation["record"]
        verify_readback(store, record, repeated, revised=label == "coverage_revision")
        assert all(fingerprint(path) == identity for path, identity in history.items())
        summaries[label] = {
            "competition_id": record["competition_id"],
            "evaluation_id": evaluation["record"]["evaluation_id"],
            "candidate_run_ids": {
                method: state["run"]["run_id"] for method, state in record["candidates"].items()
            },
            "nodes_reused": reuse,
            "evaluation_repeat_reused": True,
            "task_ports_read": ports,
            "evaluation_ports_read": len(evaluation["record"]["outputs"]),
            "max_ols_oracle_absolute_error": errors,
            "eligible_activity_rows": {
                method: int(artifacts["activity"]["table"].eligible.sum())
                for method, artifacts in results.items()
            },
        }
    assert all(fingerprint(path) == identity for path, identity in sources.items())
    assert fingerprint(Path(__file__).resolve()) == script_source
    assert not list(store.rglob("*.h5ad"))
    write_json(
        output / "historical_hashes.json",
        {str(path.relative_to(output)): identity for path, identity in history.items()},
    )
    summary = {
        "scientific_validation": "NOT_EVALUATED",
        "claim_boundary": LIMIT,
        "sources_unchanged": True,
        "history_unchanged": True,
        "reference_truth_available": False,
        "no_winner": True,
        "estimand": "activity_of_sample_population_mean_log1p_expression",
        "fixture": {
            "cells": 34,
            "samples": 6,
            "units": 6,
            "effective_paired_units": 4,
            "populations": 2,
            "genes": 14,
            "regulators": 4,
            "reference_rows": 12,
        },
        "source_digest": implementation["source_digest"],
        "script_source": script_source,
        "sources": {str(path.relative_to(output)): identity for path, identity in sources.items()},
        "competitions": summaries,
    }
    write_json(output / "demo_summary.json", summary)
    print(
        json.dumps(
            {
                "summary": str(output / "demo_summary.json"),
                "scientific_validation": "NOT_EVALUATED",
                "no_winner": True,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
