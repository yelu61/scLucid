"""Run two real LIANA methods with complete sample coverage and unavailable truth.

PYTHONPATH=src python examples/02_key_api/research_liana.py --output-dir /tmp/sclucid-liana-demo

The output directory must not exist. CellPhoneDB and Connectome here mean the
implementations in LIANA, not separate external CLIs. All inputs, methods and
the coverage revision are declared before fitting. Two samples belong to one
patient; missing groups, a planned missing sample and an empty observed sample
remain visible. There is no communication truth, accuracy estimate or winner.
Simple and complex magnitude checks establish arithmetic only.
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

PAIRS = [{"source": "A", "target": "B"}, {"source": "B", "target": "A"}]
METHODS = ("cellphonedb", "connectome")
PORTS = {"table", "native", "samples", "units", "resource", "audit"}
LIMIT = "Synthetic expression-derived LR candidates; no communication truth, patient-level inference or automatic winner"


def observation_id(sample, source, target, ligand, receptor):
    """Use the same frozen biological-key encoding independently of row order."""
    content = json.dumps(
        [sample, source, target, ligand, receptor], ensure_ascii=False, separators=(",", ":")
    ).encode()
    return hashlib.sha256(content).hexdigest()


def synthetic_inputs():
    """Construct deterministic positive log-expression values and a full roster."""
    genes = ["L1", "L2", "R1", "R2", "LLOW", "LZERO", "HOUSE", "OTHER"]
    layout = [
        ("p1_a", "p1", 8, 8),
        ("p1_b", "p1", 8, 8),
        ("p2_a", "p2", 6, 4),
        ("p3_a", "p3", 6, 0),
    ]
    rows, expression = [], []
    for sample, unit, n_a, n_b in layout:
        for population, count in [("A", n_a), ("B", n_b)]:
            for index in range(count):
                rows.append({"sample_id": sample, "unit_id": unit, "population": population})
                expression.append(
                    [8, 2, 1, 4, 4 if index < 2 else 0, 0, 1 + index / 10, 2]
                    if population == "A"
                    else [1, 5, 7, 3, 0, 0, 3 + index / 10, 1]
                )
    obs = pd.DataFrame(rows, index=[f"cell_{i:03d}" for i in range(len(rows))])
    data = ad.AnnData(
        sparse.csr_matrix(np.full((len(rows), len(genes)), 19.0)),
        obs=obs,
        var=pd.DataFrame(index=genes),
    )
    data.layers["log1p"] = sparse.csr_matrix(np.asarray(expression, dtype=float))
    resource = pd.DataFrame(
        [("L1", "R1"), ("L1_L2", "R1_R2"), ("LLOW", "R1"), ("LZERO", "R1"), ("MISSING", "R1")],
        columns=["ligand", "receptor"],
    )
    samples = pd.DataFrame(
        [(sample, unit, "observed") for sample, unit, _, _ in layout]
        + [("p4_missing", "p4", "missing"), ("p5_empty", "p5", "observed")],
        columns=["sample_id", "unit_id", "status"],
    )
    reference = pd.DataFrame(
        [
            {
                "observation_id": observation_id(
                    sample, pair["source"], pair["target"], ligand, receptor
                ),
                "sample_id": sample,
                "unit_id": unit,
                "reference_value": np.nan,
                "reference_status": "unavailable",
            }
            for sample, unit, _ in samples.itertuples(index=False, name=None)
            for pair in PAIRS
            for ligand, receptor in resource.itertuples(index=False, name=None)
        ]
    )
    return data, resource, samples, reference


def write_json(path, value):
    path.write_text(
        json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8"
    )


def fingerprint(path):
    content = path.read_bytes()
    return {"sha256": hashlib.sha256(content).hexdigest(), "bytes": len(content)}


def specification(output):
    output = Path(output).resolve()
    workflow = {
        "schema_version": "research-v0.2",
        "catalog_version": "rq-v2-draft",
        "research": {
            "entry": "R06",
            "question": "Which prespecified ligand-receptor candidates have computable sample-local expression evidence?",
            "intended_use": "exploratory",
            "alternatives": [
                "Expression, sampling and resource coverage can explain score differences"
            ],
            "unanswered": ["Physical interaction", "Functional signaling", "Biological accuracy"],
            "requires_malignancy": False,
        },
        "inputs": {
            name: {
                "path": str(output / filename),
                "kind": kind,
                "provenance": {"source": declaration, "evidence_role": "engineering_simulation"},
            }
            for name, filename, kind, declaration in [
                ("cells", "cells.h5ad", "h5ad", "Frozen synthetic log-expression; X is a decoy"),
                (
                    "resource",
                    "resource.json",
                    "table",
                    "Frozen synthetic LR pairs with complexes, zero and absent genes",
                ),
                (
                    "samples",
                    "samples.json",
                    "table",
                    "Complete sample and independent-unit roster including missing and empty samples",
                ),
            ]
        },
        "tasks": [
            {
                "id": "interactions",
                "adapter": "liana_interactions",
                "question_ids": ["Q13"],
                "inputs": {
                    "data": {"input": "cells"},
                    "resource": {"input": "resource"},
                    "samples": {"input": "samples"},
                },
                "parameters": {
                    "method": "cellphonedb",
                    "sample_key": "sample_id",
                    "unit_key": "unit_id",
                    "groupby": "population",
                    "layer": "log1p",
                    "populations": ["A", "B"],
                    "pairs": deepcopy(PAIRS),
                    "expr_prop": 0.1,
                    "min_cells": 3,
                    "n_permutations": 9,
                    "random_state": 20261202,
                    "expression_provenance": {
                        "definition": "Fixed synthetic nonnegative log-expression values",
                        "normalization": "Synthetic values supplied directly on the natural-log1p scale; no normalization by the task",
                        "scale": "log1p",
                        "species": "human",
                        "gene_namespace": "symbol",
                    },
                    "resource_provenance": {
                        "resource_id": "synthetic-lr-fixture",
                        "version": "1",
                        "source": "Prespecified arithmetic fixture; not a biological interaction database",
                        "species": "human",
                        "gene_namespace": "symbol",
                    },
                },
                "review": {
                    "status": "accepted_with_limits",
                    "evidence": "Frozen synthetic source/resource/coverage design",
                    "limitations": [LIMIT],
                },
            }
        ],
    }
    outputs = {
        "task": "interactions",
        "values_port": "table",
        "identities_port": "table",
        "observation_key": "observation_id",
        "sample_key": "sample_id",
        "unit_key": "unit_id",
        "value_key": "score",
        "eligibility": {"column": "eligible", "allowed_values": [True]},
        "components": None,
        "single_component_id": "native_magnitude",
    }
    candidates = []
    for method in METHODS:
        current = deepcopy(workflow)
        current["tasks"][0]["parameters"].update(
            method=method, n_permutations=9 if method == "cellphonedb" else 0
        )
        candidates.append(
            {
                "id": method,
                "role": "baseline" if method == "cellphonedb" else "challenger",
                "applicability": "eligible",
                "reason": "Prespecified real LIANA method with identical inputs and coverage policy",
                "workflow": current,
                "outputs": deepcopy(outputs),
                "method": {
                    "method_id": f"LIANA.{method}",
                    "implementation_provenance": "Installed LIANA Python implementation; not the original external CLI",
                    "adoption_evidence": "Included in the LIANA method/resource comparison; no popularity ranking inferred",
                    "maintenance_evidence": "Installed distribution, backend source and runtime dependencies fingerprinted at execution",
                    "representation_id": "frozen-log1p-layer-resource-and-populations-v1",
                    "supervision_id": "fixed-population-labels-no-interaction-truth",
                    "quantity_id": "lr_mean" if method == "cellphonedb" else "expression_product",
                    "scale_id": (
                        "mean_log_expression"
                        if method == "cellphonedb"
                        else "product_log_expression"
                    ),
                    "value_unit": "synthetic_expression_score",
                    "known_training_unit_ids": [],
                },
            }
        )
    return {
        "schema_version": "method-competition-v0.1",
        "question": {
            "research_entry": "R06",
            "question": "How do two real LIANA methods retain declared sample-local candidate coverage?",
            "estimand": "Native expression-derived magnitudes and coverage under prespecified method/threshold choices",
            "population": "Six synthetic samples from five units, including two samples from p1",
            "data_role": "engineering_simulation",
            "limitations": [
                LIMIT,
                "All biological reference truth is unavailable; numeric oracles check arithmetic only",
            ],
        },
        "reference": {
            "path": str(output / "reference.json"),
            "provenance": "Complete prespecified sample-pair-resource roster with no known biological truth",
            "contract": {
                "target_id": "communication-truth-unavailable",
                "reference_kind": "unavailable",
                "quantity_id": "unknown_functional_communication",
                "scale_id": "unavailable",
                "value_unit": "unavailable",
                "provenance": "No communication experiment or ground-truth signal is simulated",
            },
        },
        "candidates": candidates,
        "evaluation": {
            "metrics": [{"name": "signed_spearman", "min_pairs": 3}],
            "mode": "within_unit",
            "comparability": "matched",
        },
    }


def prepare_inputs(output):
    """Freeze every external input and every design before either method is fitted."""
    output = Path(output).resolve()
    output.mkdir(parents=True, exist_ok=False)
    data, resource, samples, reference = synthetic_inputs()
    data.write_h5ad(output / "cells.h5ad")
    for name, table in [("resource", resource), ("samples", samples), ("reference", reference)]:
        write_table(output / f"{name}.json", table, index=False)
    initial = specification(output)
    revision = deepcopy(initial)
    revision["candidates"][0]["workflow"]["tasks"][0]["parameters"]["min_cells"] = 5
    designs = {"initial": initial, "repeat": deepcopy(initial), "coverage_revision": revision}
    for name, spec in designs.items():
        write_json(output / f"{name}_spec.json", spec)
    write_json(
        output / "predeclared_design.json",
        {
            "methods": list(METHODS),
            "pairs": PAIRS,
            "random_state": 20261202,
            "coverage_revision": {"method": "cellphonedb", "min_cells": {"from": 3, "to": 5}},
            "reference_truth_available": False,
            "scientific_validation": "NOT_EVALUATED",
            "numeric_oracle": {
                "p1_a_A_to_B": {
                    "simple": {"cellphonedb": 7.5, "connectome": 56.0},
                    "complex": {"cellphonedb": 2.5, "connectome": 6.0},
                }
            },
            "claim_boundary": LIMIT,
        },
    )
    return designs


def verify_outputs(outputs, method, *, revised):
    table = outputs["table"]
    assert len(table) == 60 and table.observation_id.is_unique
    assert table.method.eq(f"liana_{method}").all()
    assert table.observation_id.tolist() == [
        observation_id(*row)
        for row in table[["sample_id", "source", "target", "ligand", "receptor"]].itertuples(
            index=False, name=None
        )
    ]
    assert table.loc[table.eligible, "score"].notna().all()
    assert table.loc[~table.eligible, "score"].isna().all()
    magnitude = "lr_means" if method == "cellphonedb" else "expr_prod"
    specificity = "cellphone_pvals" if method == "cellphonedb" else "scaled_weight"
    np.testing.assert_allclose(
        table.loc[table.eligible, "score"], table.loc[table.eligible, magnitude]
    )
    assert table.loc[table.eligible, specificity].notna().all()
    if method == "cellphonedb":
        assert table.loc[table.eligible, specificity].between(0, 1).all()
    # The native background includes every eligible group and its self-pairs;
    # only the full comparison ledger is restricted to the declared A/B pairs.
    assert outputs["native"].source.eq(outputs["native"].target).any()
    assert set(zip(table.source, table.target)) == {("A", "B"), ("B", "A")}
    unsupported = table.sample_id.isin(["p3_a", "p4_missing", "p5_empty"]) | table.ligand.isin(
        ["LZERO", "MISSING"]
    )
    assert not table.loc[unsupported, "eligible"].any()
    assert table.loc[unsupported, "reason"].notna().all()
    for sample, status in [
        ("p3_a", "insufficient_groups"),
        ("p4_missing", "missing_sample"),
        ("p5_empty", "empty_sample"),
    ]:
        assert table.loc[table.sample_id.eq(sample), "status"].eq(status).all()
    assert len(outputs["samples"]) == 6 and len(outputs["resource"]) == 5
    samples = outputs["samples"].set_index("sample_id")
    assert samples.loc["p4_missing", "status"] == "missing"
    assert samples.loc["p5_empty", "status"] == "observed"
    assert samples.loc[["p3_a", "p4_missing", "p5_empty"], "execution_status"].eq("not_run").all()
    assert not any("pval" in column for column in outputs["units"])
    assert outputs["audit"]["scientific_validation"] == "NOT_EVALUATED"
    assert outputs["audit"]["expression_provenance_verified"] is False
    assert outputs["audit"]["resource_provenance_verified"] is False
    for ligand, receptor, expected in [
        ("L1", "R1", 7.5 if method == "cellphonedb" else 56.0),
        ("L1_L2", "R1_R2", 2.5 if method == "cellphonedb" else 6.0),
    ]:
        selected = table.loc[
            table.sample_id.eq("p1_a")
            & table.source.eq("A")
            & table.target.eq("B")
            & table.ligand.eq(ligand)
            & table.receptor.eq(receptor)
        ]
        assert len(selected) == 1 and bool(selected.eligible.iloc[0])
        np.testing.assert_allclose(selected.score, expected, rtol=1e-6, atol=1e-6)
    p2 = table.loc[table.sample_id.eq("p2_a")]
    assert not p2.eligible.any() if revised and method == "cellphonedb" else p2.eligible.any()


def verify_readback(store, record, evaluation, *, revised):
    cid = record["competition_id"]
    assert read_method_competition(store, cid) == record
    assert record["execution_status"] == "COMPLETED"
    reuse, tables, ports = {}, {}, 0
    for method, state in record["candidates"].items():
        assert state["status"] == "COMPLETED"
        run = read_research_run(store, state["run"]["run_id"])
        assert run["execution_status"] == "COMPLETED"
        assert (
            record["frozen"]["candidate_external_environments"][method]
            == run["external_environments"]
        )
        assert set(run["tasks"]["interactions"]["outputs"]) == PORTS
        outputs = {
            port: read_task_output(store, run["run_id"], "interactions", port) for port in PORTS
        }
        audit = outputs["audit"]
        assert audit["parameters"] == run["specification"]["tasks"][0]["parameters"]
        assert audit["expression_source"] == "layers/log1p"
        assert audit["backend"] == run["external_environments"]["interactions"]
        assert audit["native_parameters"]["use_raw"] is False
        assert audit["native_parameters"]["spatial_key"] is None
        assert audit["native_parameters"]["return_all_lrs"] is False
        assert audit["native_parameters"]["inplace"] is False
        assert audit["native_parameters"]["groupby_pairs"] is None
        assert audit["native_parameters"]["n_jobs"] == 1
        verify_outputs(outputs, method, revised=revised)
        tables[method] = outputs["table"]
        reuse[method] = all(node["reused"] for node in run["nodes"].values())
        ports += len(outputs)
    reread = read_method_evaluation(store, cid, evaluation["record"]["evaluation_id"])
    assert reread["record"] == evaluation["record"]
    for port in evaluation["record"]["outputs"]:
        if isinstance(evaluation[port], pd.DataFrame):
            pd.testing.assert_frame_equal(evaluation[port], reread[port])
        else:
            assert evaluation[port] == reread[port]
    metrics = reread["metrics"]
    assert len(metrics) == 10 and metrics.value.isna().all()
    assert metrics.status.eq("reference_unavailable").all()
    assert metrics.n_reference_defined.eq(0).all()
    assert metrics.loc[metrics.unit_id.eq("p1"), "n_expected"].eq(20).all()
    assert metrics.loc[metrics.unit_id.ne("p1"), "n_expected"].eq(10).all()
    assert len(reread["observations"]) == 120
    assert reread["record"]["selection_status"] == "not_performed"
    assert reread["feedback"]["research_status"] == "REVIEW_REQUIRED"
    return reuse, tables, ports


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
    store, history, summaries, baseline = output / "store", {}, {}, None
    implementation = None
    for label, spec in designs.items():
        plan = plan_method_competition(spec, store)
        write_json(output / f"{label}_plan.json", plan)
        if not plan["eligible"]:
            raise RuntimeError(f"Prespecified competition blocked: {plan['checks']}")
        print(f"Running real LIANA competition: {label}", flush=True)
        record = run_method_candidates(spec, store)
        implementation = implementation or record["frozen"]["implementation"]
        assert record["frozen"]["implementation"] == implementation
        evaluation = evaluate_method_candidates(store, record["competition_id"])
        assert not evaluation["reused"]
        reuse, tables, ports = verify_readback(
            store, record, evaluation, revised=label == "coverage_revision"
        )
        expected_reuse = {
            method: label != "initial"
            and not (label == "coverage_revision" and method == "cellphonedb")
            for method in METHODS
        }
        assert reuse == expected_reuse
        if baseline is None:
            baseline = tables
        else:
            for method in METHODS:
                if reuse[method]:
                    pd.testing.assert_frame_equal(baseline[method], tables[method])
        for path in store.rglob("*"):
            if path.is_file():
                actual = fingerprint(path)
                assert path not in history or history[path] == actual
                history[path] = actual
        repeated = evaluate_method_candidates(store, record["competition_id"])
        assert repeated["reused"] and repeated["record"] == evaluation["record"]
        verify_readback(store, record, repeated, revised=label == "coverage_revision")
        assert all(fingerprint(path) == value for path, value in history.items())
        summaries[label] = {
            "competition_id": record["competition_id"],
            "evaluation_id": evaluation["record"]["evaluation_id"],
            "nodes_reused": reuse,
            "evaluation_repeat_reused": True,
            "task_ports_read": ports,
            "evaluation_ports_read": len(evaluation["record"]["outputs"]),
            "eligible_rows": {
                method: int(table.eligible.sum()) for method, table in tables.items()
            },
            "candidate_statuses": {
                method: state["status"] for method, state in record["candidates"].items()
            },
            "metric_status_counts": {
                str(key): int(value)
                for key, value in evaluation["metrics"].status.value_counts().items()
            },
        }
    assert all(fingerprint(path) == value for path, value in sources.items())
    assert fingerprint(Path(__file__).resolve()) == script_source
    assert not list(store.rglob("*.h5ad"))
    write_json(
        output / "historical_hashes.json",
        {str(path.relative_to(output)): value for path, value in history.items()},
    )
    summary = {
        "scientific_validation": "NOT_EVALUATED",
        "claim_boundary": LIMIT,
        "sources_unchanged": True,
        "history_unchanged": True,
        "reference_truth_available": False,
        "no_winner": True,
        "fixture": {
            "cells": 48,
            "samples": 6,
            "units": 5,
            "resource_pairs": 5,
            "population_pairs": 2,
            "reference_rows": 60,
        },
        "source_digest": implementation["source_digest"],
        "script_source": script_source,
        "sources": {str(path.relative_to(output)): value for path, value in sources.items()},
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
