#!/usr/bin/env python3
"""Run the gated GSE236581 development ablations through scLucid.research."""

from __future__ import annotations

import argparse
import json
from copy import deepcopy
from dataclasses import dataclass
from itertools import combinations
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from scLucid.research import (
    InputRegistry,
    export_research_review,
    read_research_review,
    read_research_run,
    read_task_output,
    revise_research,
    run_method_candidates,
    run_research,
)
from scLucid.research.store import file_record, write_json
from scLucid.utils._table_io import read_table, write_table
from validation.analysis import prepare_gse236581_t_substates as prepared
from validation.analysis import run_paired_pseudobulk_de_benchmark as calibration

ROOT = Path(__file__).resolve().parents[2]
WORK = ROOT / "validation_outputs/work"
C1_SUMMARY = WORK / "m1b_paired_de_calibration_diagnostics_20261210/expanded/summary.json"
OUTPUT = WORK / "m3a_gse236581_ablation_20261210"
LOCK = ROOT / "docs/roadmap/M0_R04_SPRINT_LOCK.md"
BACKENDS = calibration.PAIRED
PRIMARY = BACKENDS[0]
PRE, POST = "Pre", "Post"
THRESHOLDS = (20, 50)
MIN_PAIRS = 3
MIN_COUNTS = 10
ALPHA = 0.05
MIN_EFFECT = 0.5
DIRECTIONS = {"up": 1, "down": -1}
LIMITS = [
    "GSE236581 is a development cohort with author-provided T-cell annotations.",
    "Treatment, elapsed time, specimen sampling and recovery can all affect paired estimates.",
    "Composition is relative to captured T cells. Residual mixtures can affect within-stratum effects.",
    "Hallmark ORA uses a frozen collection and provides functional annotation.",
]


def _limitations(role):
    if role == "engineering_simulation":
        return ["Synthetic inputs exercise software and arithmetic paths."]
    return LIMITS


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def _verify_record(path, expected):
    actual = file_record(path)
    if actual != {key: expected[key] for key in ("sha256", "bytes")}:
        raise ValueError(f"Input checksum mismatch for {path}")
    return actual


def review_c1(summary_path):
    """Verify and apply the same Week 3 decision as the paired simulation."""
    summary_path = Path(summary_path)
    if summary_path.name != "summary.json" or summary_path.resolve().name != "summary.json":
        raise ValueError("Supply the synthetic M1b summary.json")
    summary_path = summary_path.resolve(strict=True)
    frozen = file_record(summary_path)
    summary = read_json(summary_path)
    if (
        summary["schema_version"] != "paired_pseudobulk_de_benchmark_v1"
        or summary["data_role"] != "engineering_simulation"
        or summary["scientific_validation"] != "NOT_EVALUATED"
        or summary["metrics"]["alpha"] != ALPHA
    ):
        raise ValueError("Expected the frozen M1b calibration contract")
    for key, name in (
        ("replicates", "replicates.csv"),
        ("genes", "gene_results.csv.gz"),
        ("report", "report.md"),
    ):
        if file_record(summary_path.parent / name)["sha256"] != summary["artifact_sha256"][key]:
            raise ValueError(f"M1b checksum mismatch for {name}")
    rows = summary["summary"]
    observed = [(r["scenario"], r["n_patients"], r["backend"]) for r in rows]
    expected = {
        (s, n, m)
        for s in calibration.SCENARIOS
        for n in calibration.DEFAULT_PATIENTS
        for m in (*BACKENDS, calibration.REFERENCE)
    }
    if len(observed) != len(expected) or set(observed) != expected:
        raise ValueError("Expected the complete locked M1b scenario and backend panel")
    for r in rows:
        is_reference = r["backend"] == calibration.REFERENCE
        role = calibration.INVALID if is_reference else "PAIRED"
        if r["role"] != role or r["scenario_id"] != f"{r['scenario']}_n{r['n_patients']}":
            raise ValueError("M1b row identity or inference role changed")
        value = r["empirical_fdr"]
        if r["status"] == "estimated" and (
            value is None or not 0 <= value <= 1 or r["n_planned"] != r["n_evaluable"]
        ):
            raise ValueError("M1b estimated FDR requires a complete group of valid replicates")
    gate = calibration._gate(rows)
    if summary["status"] == "complete" and gate != summary["c1_gate"]:
        raise ValueError("M1b decision does not match recomputation from the panel")
    if summary["status"] != "complete":
        gate["status"] = "INCOMPLETE"
    if gate["status"] == "PASS":
        rscript = summary["config"]["edger_qlf"]["rscript"]
        if (
            summary["source_sha256"] != calibration._sources()
            or summary["versions"] != calibration._versions()
            or summary["r_environment"] != calibration._r_identities(rscript)
            or set(summary["config"]) != set(BACKENDS)
        ):
            raise ValueError(
                "Passing C1 evidence must match the analysis implementation and runtime"
            )
    _verify_record(summary_path, frozen)
    return summary, {
        "summary": {"path": str(summary_path), **frozen},
        "gate": gate,
        "m3a_data_access": "ELIGIBLE" if gate["status"] == "PASS" else "BLOCKED",
        "c2": "NOT_ASSESSED",
        "scientific_validation": "NOT_EVALUATED",
    }


@dataclass
class Population:
    counts: pd.DataFrame
    metadata: pd.DataFrame
    directory: Path
    manifest: Path

    def roster(self, threshold):
        panel = self.metadata.pivot(index="Patient", columns="condition", values="n_cells")
        if set(panel) != {PRE, POST} or panel.isna().any().any():
            raise ValueError("Expected one genuine Pre and Post specimen per patient")
        return panel.assign(eligible=panel[[PRE, POST]].min(axis=1).ge(threshold))


@dataclass
class Cohort:
    all_t: Population
    strata: dict[str, Population]
    obs: pd.DataFrame
    collection: Path
    provenance: tuple[Path, ...]
    role: str


def load_development_cohort():
    """Join the checked label universe to the already audited count partition."""
    sources = prepared.frozen_sources()
    obs, cohort_meta, genes, measured = prepared.frozen_cohort(sources)
    all_manifest = prepared.REFERENCE / "verification.json"
    strata_manifest = prepared.OUTPUT / "verification.json"
    seal = (prepared.OUTPUT / "verification.sha256").read_text().split()[0]
    if seal != file_record(strata_manifest)["sha256"]:
        raise ValueError("Subtype preparation is missing its matching manifest seal")
    base, subtype = read_json(all_manifest), read_json(strata_manifest)
    if (
        base["status"] != "PASS"
        or subtype["status"] != "PASS"
        or subtype["sources"]["all_T_manifest"]["sha256"] != file_record(all_manifest)["sha256"]
    ):
        raise ValueError("Subtype and all-T preparation do not bind the same cohort")

    def load_population(directory, manifest, audit, prefix="", counts=None):
        paths = {}
        for name in ("counts.json", "metadata.json"):
            path = directory / name
            _verify_record(path, audit["outputs"][prefix + name])
            paths[name] = path
        return Population(
            read_table(paths["counts.json"]) if counts is None else counts,
            read_table(paths["metadata.json"]).set_index("Ident"),
            directory,
            manifest,
        )

    counts = pd.DataFrame(measured, index=cohort_meta.index.rename("specimen"), columns=genes)
    all_t = load_population(prepared.REFERENCE, all_manifest, base, counts=counts)
    _verify_record(prepared.REFERENCE / "protocol.json", base["outputs"]["protocol.json"])
    collection = prepared.REFERENCE / "collection.json"
    _verify_record(collection, base["outputs"]["collection.json"])
    strata = {}
    for group in subtype["groups"]["coarse"]:
        directory = prepared.OUTPUT / "coarse" / group
        manifest = directory / "verification.json"
        _verify_record(manifest, subtype["outputs"][f"coarse/{group}/verification.json"])
        strata[group] = load_population(directory, manifest, subtype, f"coarse/{group}/")
    if (
        len(obs) != 65_612
        or len(all_t.metadata) != 30
        or not all_t.roster(THRESHOLDS[0]).eligible.all()
        or all_t.counts.columns.tolist() != genes
        or int(all_t.counts.sum().ge(MIN_COUNTS).sum()) != 18_966
    ):
        raise ValueError("Frozen all-T source or complete primary support changed")
    return Cohort(all_t, strata, obs, collection, (all_manifest, strata_manifest), "development")


def verify_partition(case):
    """Prove that each captured cell and each UMI belong to exactly one coarse stratum."""
    base = case.all_t
    if not case.obs.index.is_unique or set(case.obs.coarse) != set(case.strata):
        raise ValueError("Incomplete or duplicated subtype identities")
    tab = pd.crosstab(case.obs.Ident, case.obs.coarse).reindex(base.metadata.index)
    np.testing.assert_array_equal(tab.sum(axis=1), base.metadata.n_cells)
    pooled = np.zeros_like(base.counts.to_numpy())
    for group, part in case.strata.items():
        pd.testing.assert_index_equal(part.counts.index, base.counts.index)
        pd.testing.assert_index_equal(part.counts.columns, base.counts.columns)
        pd.testing.assert_frame_equal(
            part.metadata[["Patient", "condition"]], base.metadata[["Patient", "condition"]]
        )
        np.testing.assert_array_equal(part.metadata.n_cells, tab[group])
        pooled += part.counts.to_numpy()
    np.testing.assert_array_equal(pooled, base.counts)


def _bind(registry, path, kind, role, parents=None):
    result = registry.register_file(
        path, kind=kind, provenance={"source": str(path), "evidence_role": role}, parents=parents
    )
    return {"reference": result["key"]}


def bind_population(registry, case, pop, patients, directory):
    """Apply coverage to pairs by patient ID before either visit reaches Q04."""
    if pop.manifest not in case.provenance:
        origin = _bind(
            registry,
            case.provenance[-1],
            "json",
            case.role,
        )["reference"]
        lineage = {"coarse_partition": origin}
    else:
        lineage = None
    parent = _bind(registry, pop.manifest, "json", case.role, lineage)["reference"]
    files = {
        "counts": _bind(
            registry, pop.directory / "counts.json", "table", case.role, {"prep": parent}
        ),
        "metadata": _bind(
            registry, pop.directory / "metadata.json", "table", case.role, {"prep": parent}
        ),
    }
    selected = pop.metadata.index[pop.metadata.Patient.isin(patients)]
    if len(selected) != 2 * len(patients) or not len(selected):
        raise ValueError("Matched coverage selection needs whole compatible pairs")
    if selected.equals(pop.metadata.index):
        return files
    directory.mkdir()
    selection = directory / "patients.json"
    write_json(selection, sorted(patients))
    bindings = {}
    for name, frame in (
        ("counts", pop.counts.loc[selected]),
        ("metadata", pop.metadata.loc[selected].reset_index()),
    ):
        path = directory / f"{name}.json"
        write_table(path, frame)
        selection_key = _bind(registry, selection, "json", case.role)["reference"]
        bindings[name] = _bind(
            registry,
            path,
            "table",
            case.role,
            {"frozen": files[name]["reference"], "pair_selection": selection_key},
        )
    return bindings


def _task(tid, question, adapter, inputs, parameters, role):
    review = {
        "status": "accepted_with_limits",
        "evidence": f"Predeclared paired R04 design for {role}",
        "limitations": _limitations(role),
    }
    return {
        "id": tid,
        "question_ids": [question],
        "adapter": adapter,
        "inputs": inputs,
        "parameters": parameters,
        "review": {
            **review,
            "measurement": {
                "definition": "Frozen labels, raw counts and directional patient contrast",
                "origin": "external_fixed",
                "evaluation_role": "development",
            },
        },
    }


def _input(name):
    return {"input": name}


def _port(task, name="table"):
    return {"task": task, "output": name}


def _ora_tasks(table, design, collection_id, role):
    return [
        _task(
            f"hallmark_{direction}",
            "Q07",
            "de_enrichment",
            {"table": table, "design": design, "collection": _input("collection")},
            {
                "direction": direction,
                "group": "all",
                "condition1": PRE,
                "condition2": POST,
                "collection_id": collection_id,
                "q_column": "pvals_adj",
                "q_threshold": ALPHA,
                "min_abs_effect": MIN_EFFECT,
                "min_set_size": 5,
                "max_set_size": 500,
            },
            role,
        )
        for direction in DIRECTIONS
    ]


def spec_for(case, population, bindings, config, threshold, *, composition=None, collection=None):
    workflow = {
        "schema_version": "research-v0.2",
        "catalog_version": "rq-v2-draft",
        "research": {
            "entry": "R04",
            "question": f"{case.role} R04 paired treatment-associated change in {population}",
            "intended_use": "descriptive_association",
            "requires_malignancy": False,
            "alternatives": ["T-cell subtype mixture", "Sampling and recovery", "Elapsed time"],
            "unanswered": [
                "Treatment causality",
                "Response by time interaction",
                "Independent validation",
            ],
        },
        "inputs": dict(bindings),
        "tasks": [],
    }
    if composition:
        workflow["inputs"]["cells"] = composition
        for level in ("coarse", "fine"):
            workflow["tasks"].extend(
                [
                    _task(
                        f"composition_{level}",
                        "Q03",
                        "composition_features",
                        {"data": _input("cells")},
                        {
                            "sample_col": "Ident",
                            "population_col": level,
                            "metadata_cols": ["Patient", "condition"],
                            "pseudocount": 0.5,
                            "denominator": prepared.DENOMINATOR,
                        },
                        case.role,
                    ),
                    _task(
                        f"clr_{level}",
                        "Q03",
                        "composition_comparison",
                        {"table": _port(f"composition_{level}")},
                        {
                            "sample_col": "Ident",
                            "population_col": level,
                            "condition_col": "condition",
                            "experimental_unit_col": "Patient",
                            "pairing_col": "Patient",
                            "method": "paired_t",
                            "contrasts": [[PRE, POST]],
                            "min_samples_per_condition": MIN_PAIRS,
                        },
                        case.role,
                    ),
                ]
            )
    # Specimen identities and coverage differ across studies. The estimator options come from C1.
    q04 = {
        **config,
        "sample_col": "Ident",
        "condition_key": "condition",
        "contrasts": [[PRE, POST]],
        "experimental_unit_col": "Patient",
        "block_col": "Patient",
        "min_cells_per_sample": threshold,
        "min_counts": MIN_COUNTS,
        "min_samples_per_condition": MIN_PAIRS,
        "fallback_to_cell_level": False,
    }
    workflow["tasks"].append(
        _task(
            "de",
            "Q04",
            "pseudobulk_de_from_counts",
            {"counts": _input("counts"), "metadata": _input("metadata")},
            {"config": q04},
            case.role,
        )
    )
    if collection:
        binding, collection_id = collection
        workflow["inputs"]["collection"] = binding
        workflow["tasks"].extend(
            _ora_tasks(_port("de"), _port("de", "design"), collection_id, case.role)
        )
    return workflow


def competition_spec(case, workflows, reference):
    return {
        "schema_version": "method-competition-v0.1",
        "question": {
            "research_entry": "R04",
            "question": "Sensitivity of paired all-T DE and Hallmark ORA",
            "estimand": "Patient-adjusted Post minus Pre expression",
            "population": "Captured author T cells",
            "data_role": case.role,
            "limitations": _limitations(case.role),
        },
        "reference": {
            "path": str(reference),
            "provenance": "Gene roster for the development contrast, with unavailable true effects",
            "contract": {
                "target_id": "paired-expression-unavailable",
                "reference_kind": "unavailable",
                "quantity_id": "unknown",
                "scale_id": "unavailable",
                "value_unit": "unavailable",
                "provenance": "Development inputs do not supply known gene-level treatment effects",
            },
        },
        "candidates": [
            {
                "id": method,
                "role": "baseline" if method == PRIMARY else "challenger",
                "applicability": "eligible",
                "reason": "Frozen Week 3 paired comparator",
                "workflow": workflows[method],
                "outputs": {
                    "task": "de",
                    "values_port": "table",
                    "identities_port": "table",
                    "observation_key": "names",
                    "sample_key": "contrast",
                    "unit_key": "group",
                    "value_key": "logfoldchanges",
                    "eligibility": None,
                    "components": None,
                    "single_component_id": method,
                },
                "method": {
                    "method_id": method,
                    "implementation_provenance": "scLucid Q04 counts adapter",
                    "adoption_evidence": "Locked paired comparator in M0 R04 Sprint Lock",
                    "maintenance_evidence": "Software and external R build fingerprints in the run ledger",
                    "representation_id": "matched-raw-T-counts",
                    "supervision_id": "same-patients-and-condition-labels",
                    "quantity_id": "post-minus-pre",
                    "scale_id": f"native-{method}",
                    "value_unit": "log2 expression coefficient",
                    "known_training_unit_ids": [],
                },
            }
            for method in BACKENDS
        ],
        "evaluation": {
            "metrics": [{"name": "signed_spearman", "min_pairs": 3}],
            "mode": "within_unit",
            "comparability": "matched",
        },
    }


def _model_result(store, run, patients, expected_genes):
    design = read_task_output(store, run["run_id"], "de", "design")
    audit = design["contrasts"][0]
    table = read_task_output(store, run["run_id"], "de", "table")
    if not table.empty and (
        audit["n_repeated_units"] != len(patients)
        or audit["experimental_units_per_condition"] != {PRE: len(patients), POST: len(patients)}
    ):
        raise ValueError("Q04 fitted support differs from complete patient roster")
    if not table.empty and set(table.names) != expected_genes:
        raise ValueError("Q04 row roster differs from the prespecified count filter")
    if not table.empty and table.names.duplicated().any():
        raise ValueError("Q04 gene rows must be unique")
    return table, design


def finite_table(table):
    if table.empty:
        return pd.DataFrame(columns=["logfoldchanges", "pvals", "pvals_adj"]).rename_axis("names")
    return table.loc[
        np.isfinite(table[["logfoldchanges", "pvals", "pvals_adj"]]).all(axis=1)
    ].set_index("names")


def called(table):
    hit = table.pvals_adj.le(ALPHA) & table.logfoldchanges.abs().ge(MIN_EFFECT)
    return table.logfoldchanges.loc[hit].apply(np.sign).astype(int)


def pairwise(a, b):
    native_a, native_b = called(a), called(b)
    common = a.index.intersection(b.index)
    a, b = a.loc[common], b.loc[common]
    u, v = called(a), called(b)
    same_genes = u.index.intersection(v.index)
    affected = a.index.intersection(u.index.union(v.index))
    union = len(u.index.union(v.index))
    rho = (
        float(spearmanr(a.logfoldchanges, b.logfoldchanges).statistic)
        if len(common) > 1 and min(a.logfoldchanges.nunique(), b.logfoldchanges.nunique()) > 1
        else None
    )
    drift = (b.logfoldchanges - a.logfoldchanges).abs()
    return {
        "jointly_tested": len(common),
        "deg_a": len(u),
        "deg_b": len(v),
        "overlap": len(same_genes),
        "native_deg_a": len(native_a),
        "native_deg_b": len(native_b),
        "jaccard": len(same_genes) / union if union else None,
        "spearman_log2fc": rho,
        "tested_direction_agreement": float(
            (np.sign(a.logfoldchanges) == np.sign(b.logfoldchanges)).mean()
        )
        if len(common)
        else None,
        "same_sign_shared_deg": int(u.loc[same_genes].eq(v.loc[same_genes]).sum()),
        "retained_a_deg_same_sign": float(
            u.loc[same_genes].eq(v.loc[same_genes]).sum() / len(native_a)
        )
        if len(native_a)
        else None,
        "median_abs_log2fc_shift": float(drift.median()) if len(drift) else None,
        "median_abs_deg_log2fc_shift": float(drift.loc[affected].median())
        if len(affected)
        else None,
    }


def gene_agreement(finite):
    if set(finite) != set(BACKENDS) or any(table.empty for table in finite.values()):
        return pd.DataFrame()
    common = sorted(set.intersection(*(set(table.index) for table in finite.values())))
    signs = pd.DataFrame(
        {m: called(table).reindex(common, fill_value=0) for m, table in finite.items()}
    )
    signs.index.name = "gene"
    signs = signs.loc[signs.ne(0).any(axis=1)].copy()
    signs["support_count"] = signs.ne(0).sum(axis=1)
    signs["agreement"] = np.select(
        [
            signs[list(BACKENDS)].abs().sum(axis=1).eq(len(BACKENDS))
            & signs[list(BACKENDS)].sum(axis=1).abs().eq(len(BACKENDS)),
            signs.support_count.eq(1),
        ],
        ["all_four_same_direction", "single_backend"],
        default="partial_or_discordant",
    )
    return signs


def mixture_components(case):
    """Decompose UMI per captured cell on the common observed coarse support."""
    pairs = case.all_t.roster(THRESHOLDS[0])
    for group in case.strata.values():
        pairs["eligible"] &= group.roster(THRESHOLDS[0]).eligible
    units = pairs.index[pairs.eligible]
    if not len(units):
        return units, pd.DataFrame()
    base = (
        case.all_t.metadata.reset_index()
        .pivot(index="Patient", columns="condition", values="Ident")
        .loc[units]
    )
    size = case.all_t.metadata.n_cells
    within, mix = 0.0, 0.0
    for pop in case.strata.values():
        counts_a, counts_b = [pop.counts.loc[base[c]].to_numpy(float) for c in (PRE, POST)]
        n_a, n_b = [pop.metadata.n_cells.loc[base[c]].to_numpy()[:, None] for c in (PRE, POST)]
        p_a, p_b = [n / size.loc[base[c]].to_numpy()[:, None] for n, c in ((n_a, PRE), (n_b, POST))]
        mean_a, mean_b = counts_a / n_a, counts_b / n_b
        within += ((p_a + p_b) / 2) * (mean_b - mean_a)
        mix += ((mean_a + mean_b) / 2) * (p_b - p_a)
    total = case.all_t.counts.div(size, axis=0)
    np.testing.assert_allclose(
        total.loc[base.Post].to_numpy() - total.loc[base.Pre].to_numpy(), within + mix, atol=1e-11
    )
    frame = pd.DataFrame(
        {
            "within_umi_per_cell": within.mean(axis=0),
            "mixture_umi_per_cell": mix.mean(axis=0),
            "total_umi_per_cell": (within + mix).mean(axis=0),
        },
        index=case.all_t.counts.columns.rename("gene"),
    )
    magnitude = frame.within_umi_per_cell.abs() + frame.mixture_umi_per_cell.abs()
    frame["mixture_magnitude_fraction"] = frame.mixture_umi_per_cell.abs() / magnitude.where(
        magnitude.gt(0)
    )
    return units, frame


def _matrix(rows, field, methods):
    matrix = pd.DataFrame(np.nan, index=methods, columns=methods)
    for row in rows:
        a, b = row["backend_a"], row["backend_b"]
        matrix.loc[a, b] = matrix.loc[b, a] = row[field]
    return matrix


def ora_rows(store, run, finite, *, stage, method, background):
    rows = []
    called_genes = called(finite)
    for direction, sign in DIRECTIONS.items():
        tid = f"hallmark_{direction}"
        current = {
            "stage": stage,
            "backend": method,
            "direction": direction,
            "run_id": run["run_id"],
        }
        if run["tasks"][tid]["status"] != "COMPLETED":
            rows.append({**current, "state": run["tasks"][tid]["status"]})
            continue
        definition = read_task_output(store, run["run_id"], tid, "definition")
        audit = read_task_output(store, run["run_id"], tid, "audit")
        terms = read_task_output(store, run["run_id"], tid, "table")
        expected = set(called_genes.index[called_genes.eq(sign)])
        if set(definition["background"]) != background or set(definition["genes"]) != expected:
            raise ValueError(
                "Q07 selection diverged from the source Q04 thresholds or tested universe"
            )
        selected = terms.loc[terms.q_value.le(ALPHA), "term"].tolist() if len(terms) else []
        rows.append(
            {
                **current,
                "state": audit["status"],
                "reason": audit["reason"],
                "background_genes": len(background),
                "query_genes": len(expected),
                "tested_terms": len(terms),
                "significant_terms": len(selected),
                "significant_term_names": "|".join(sorted(selected)),
            }
        )
    return rows


def matched_ora(registry, case, output, store, primary_runs, finite, models, collection):
    """Run common finite-background ORA if native Q04 supports differ.

    Keep original DE q values and native Q04 to Q07 outputs. The source scope
    for this sensitivity includes all jointly estimable genes before selection.
    """
    if set(finite) != set(BACKENDS):
        return []
    joint = set.intersection(*(set(table.index) for table in finite.values()))
    if not joint or all(set(table.index) == joint for table in finite.values()):
        return []
    joint_path = output / "joint_finite_background.json"
    write_json(joint_path, sorted(joint))
    joint_key = _bind(
        registry,
        joint_path,
        "json",
        case.role,
        {
            name: _bind(registry, store / "runs" / run["run_id"] / "run.json", "json", case.role)[
                "reference"
            ]
            for name, run in primary_runs.items()
        },
    )["reference"]
    rows = []
    for method, run in primary_runs.items():
        out = output / f"matched_hallmark_{method}"
        out.mkdir()
        table, design = models[method]
        resolved = deepcopy(design)
        scope = resolved["contrasts"][0]
        scope.update(
            n_tested_genes=len(joint),
            n_estimable_genes=len(joint),
            n_non_estimable_genes=0,
        )
        source = store / "runs" / run["run_id"] / "run.json"
        resolved["joint_support_provenance"] = {
            "source_q04": run["tasks"]["de"]["outputs"],
            "source_run": file_record(source),
            "joint_background": file_record(joint_path),
            "declared_rule": "Finite intersection across all four methods before q/effect selection",
            "bh_scope": "Unchanged native Q04 pvals_adj",
        }
        write_table(out / "table.json", table.loc[table.names.isin(joint)])
        write_json(out / "design.json", resolved)
        parent = _bind(registry, source, "json", case.role)["reference"]
        bindings = {
            name: _bind(
                registry,
                out / f"{name}.json",
                kind,
                case.role,
                {"q04_run": parent, "shared_background": joint_key},
            )
            for name, kind in (("table", "table"), ("design", "json"))
        }
        binding, collection_id = collection
        spec = {
            **run["specification"],
            "inputs": {**bindings, "collection": binding},
            "tasks": _ora_tasks(_input("table"), _input("design"), collection_id, case.role),
        }
        write_json(out / "specification.json", spec)
        result = run_research(spec, store, return_failed=True)
        rows.extend(
            ora_rows(
                store,
                result,
                finite[method].loc[sorted(joint)],
                stage="joint_support",
                method=method,
                background=joint,
            )
        )
    return rows


def review_draft(store, run, output, backend, ora, role):
    rid = run["run_id"]
    comp = read_task_output(store, rid, "clr_coarse", "table")

    def ref(task):
        return {"task_id": task, "output": "table", "where": {}}

    volcano = {
        "id": "all_t_de",
        "kind": "volcano",
        "title": f"All T cells ({backend})",
        "axis_label": "Post minus Pre log2 expression coefficient",
        "caption": "Patient-blocked effects with the prespecified gene-level BH and effect limits.",
        "evidence": ref("de"),
        "effect_col": "logfoldchanges",
        "q_col": "pvals_adj",
        "q_threshold": ALPHA,
        "min_abs_effect": MIN_EFFECT,
    }
    figures = [
        {
            "id": "coarse_clr",
            "kind": "effects",
            "title": "Captured T-cell composition",
            "axis_label": "Post minus Pre CLR (natural log)",
            "caption": "All coarse author categories enter a single paired composition family.",
            "evidence": ref("clr_coarse"),
            "label_col": "group",
        }
    ]
    de = read_task_output(store, rid, "de", "table")
    finite = finite_table(de)
    significant = int(comp.q_value.lt(ALPHA).sum())
    composition_status = (
        "observed_association"
        if significant
        else "no_association_detected"
        if comp.q_value.notna().any()
        else "not_estimable"
    )
    findings = [
        {
            "id": "composition",
            "question": "How do the captured T-cell fractions shift across paired specimens?",
            "assessment": composition_status,
            "answer": f"{significant} of {int(comp.q_value.notna().sum())} estimable coarse CLR contrasts meet q < {ALPHA:g}.",
            "evidence": [ref("clr_coarse")],
            "limitations": _limitations(role),
            "next_step": "Review paired coverage and the subtype expression sensitivity.",
        }
    ]
    if not finite.empty:
        figures.append(volcano)
        findings.append(
            {
                "id": "genes",
                "question": "Which all-T genes meet the fixed DE criteria?",
                "assessment": "observed_association"
                if len(called(finite))
                else "no_association_detected",
                "answer": f"{len(called(finite))} of {len(finite)} estimable genes meet the joint BH and effect criteria.",
                "evidence": [ref("de")],
                "limitations": _limitations(role),
                "next_step": "Compare the signed discoveries across all four paired backends.",
            }
        )
    for row in ora:
        direction = row["direction"]
        tid = f"hallmark_{direction}"
        has_terms = bool(row.get("tested_terms"))
        found = int(row.get("significant_terms", 0))
        findings.append(
            {
                "id": tid,
                "question": f"Which Hallmark annotations are enriched for {direction} genes?",
                "assessment": ("observed_association" if found else "no_association_detected")
                if has_terms
                else "not_estimable",
                "answer": f"{found} significant terms among {row.get('tested_terms', 0)} tests. Status {row['state']}.",
                "evidence": [ref(tid)] if has_terms else [],
                "limitations": _limitations(role),
                "next_step": "Check the tested background, query and leading genes before interpretation.",
            }
        )
        if has_terms:
            figures.append(
                {
                    "id": tid,
                    "kind": "enrichment",
                    "title": f"Hallmark ORA ({direction})",
                    "axis_label": "−log10(BH q)",
                    "caption": "The complete directional term family is retained.",
                    "evidence": ref(tid),
                    "label_col": "term",
                    "q_col": "q_value",
                    "q_threshold": ALPHA,
                }
            )
    export_research_review(
        store,
        rid,
        output,
        author="scLucid R04 development draft",
        findings=findings,
        figures=figures,
    )
    review = read_research_review(output)
    panels = {}
    for figure in review["figures"]:
        bound = figure["evidence"]
        source = read_task_output(store, rid, bound["task_id"], bound["output"])
        if bound["where"] or bound["row_positions"] != list(range(len(source))):
            raise ValueError(
                "Review does not contain exact zero-based positions for its full source table"
            )
        if set(figure["files"]) != {"svg", "pdf", "png"}:
            raise ValueError("Incomplete set of review panels")
        panels[figure["id"]] = {
            "rows": len(bound["row_positions"]),
            "files": {fmt: str(output / name) for fmt, name in figure["files"].items()},
        }
    return {"status": "VERIFIED", "run_id": rid, "panels": panels}


def _run_entry(run):
    return {
        "run_id": run["run_id"],
        "status": run["execution_status"],
        "error": run.get("error"),
        "nodes": {
            key: {"key": value["key"], "reused": value["reused"]}
            for key, value in run["nodes"].items()
        },
    }


def _filter_roster(pop, patients):
    samples = pop.metadata.index[pop.metadata.Patient.isin(patients)]
    return set(pop.counts.loc[samples].sum(axis=0).loc[lambda c: c.ge(MIN_COUNTS)].index)


def _freeze_inputs(case, registry, output, config):
    """Declare all model branches before reading any fitted effect or p-value."""
    parents = {
        f"manifest_{i}": _bind(registry, f, "json", case.role)["reference"]
        for i, f in enumerate(case.provenance)
    }
    cells = output / "t_cell_obs.h5ad"
    ad.AnnData(obs=case.obs[["Ident", "Patient", "condition", "coarse", "fine"]].copy()).write_h5ad(
        cells
    )
    composition = _bind(registry, cells, "h5ad", case.role, parents)
    collection = (
        _bind(registry, case.collection, "json", case.role, {"preparation": parents["manifest_0"]}),
        read_json(case.collection)["collection_id"],
    )
    primary = THRESHOLDS[0]
    rosters, branches = [], {}
    for name, pop in {"all_T": case.all_t, **case.strata}.items():
        for cutoff in THRESHOLDS:
            roster = pop.roster(cutoff)
            rosters.append(
                roster.reset_index().assign(population=name, min_cells_per_sample=cutoff)
            )
            patients = sorted(roster.index[roster.eligible])
            if name != "all_T" and cutoff != primary:
                continue
            label = f"{name}_{cutoff}"
            entry = {"patients": patients, "status": "not_estimable"}
            branches[label] = entry
            if len(patients) < MIN_PAIRS:
                entry["reason"] = f"{len(patients)} complete pairs below minimum of {MIN_PAIRS}"
                continue
            bindings = bind_population(registry, case, pop, patients, output / f"inputs_{label}")
            main = name == "all_T"
            entry.update(
                status="planned",
                expected_genes=sorted(_filter_roster(pop, patients)),
                workflows={
                    method: spec_for(
                        case,
                        name,
                        bindings,
                        config[method],
                        cutoff,
                        composition=composition if main else None,
                        collection=collection if main else None,
                    )
                    for method in BACKENDS
                },
            )
    pd.concat(rosters, ignore_index=True).to_csv(output / "pair_coverage.csv", index=False)
    pids = branches[f"all_T_{primary}"]["patients"]
    matched = {}
    for name in case.strata:
        entry = branches[f"{name}_{primary}"]
        if entry["status"] != "planned":
            continue
        patients = tuple(entry["patients"])
        if list(patients) == pids:
            entry["matched_all_T"] = f"all_T_{primary}"
            continue
        if patients not in matched:
            label = f"matched_all_T_{len(matched) + 1}"
            bindings = bind_population(
                registry, case, case.all_t, patients, output / f"inputs_{label}"
            )
            matched[patients] = label
            branches[label] = {
                "patients": list(patients),
                "status": "planned",
                "expected_genes": sorted(_filter_roster(case.all_t, patients)),
                "workflows": {
                    m: spec_for(case, label, bindings, config[m], primary) for m in BACKENDS
                },
            }
        entry["matched_all_T"] = matched[patients]
    write_json(output / "frozen_branches.json", branches)
    reference = output / "unavailable_effect_reference.json"
    write_table(
        reference,
        pd.DataFrame(
            {
                "observation_id": branches[f"all_T_{primary}"]["expected_genes"],
                "sample_id": "Post_vs_Pre",
                "unit_id": "all",
                "reference_value": np.nan,
                "reference_status": "unavailable",
            }
        ),
        index=False,
    )
    competition = competition_spec(case, branches[f"all_T_{primary}"]["workflows"], reference)
    write_json(output / "competition_spec.json", competition)
    return branches, competition, collection


def execute_ablation(case, config, output):
    """Execute prepared local inputs supplied after intake or from a synthetic fixture."""
    verify_partition(case)
    store = output / "store"
    registry = InputRegistry(store)
    branches, competition, collection = _freeze_inputs(case, registry, output, config)
    low, high = (f"all_T_{c}" for c in THRESHOLDS)
    primary = run_method_candidates(competition, store)
    primary_runs = {
        method: read_research_run(store, item["run"]["run_id"])
        for method, item in primary["candidates"].items()
        if item["run"] is not None
    }
    print(
        json.dumps(
            {
                "stage": "backend_competition",
                "competition_id": primary["competition_id"],
                "statuses": {m: r["status"] for m, r in primary["candidates"].items()},
            }
        ),
        flush=True,
    )
    results, raw_inputs, finite, stats_rows, ora, ledger = {}, {}, {}, [], [], {}
    for label, entry in branches.items():
        if entry["status"] != "planned":
            stats_rows.extend(
                {
                    "branch": label,
                    "backend": method,
                    "status": "not_estimable",
                    "n_pairs": len(entry["patients"]),
                    "reason": entry["reason"],
                }
                for method in BACKENDS
            )
            continue
        ledger[label], raw_inputs[label], finite[label], results[label] = {}, {}, {}, {}
        for method, spec in entry["workflows"].items():
            runtime = spec
            if label == low:
                run = primary_runs.get(method)
            elif label == high and method in primary_runs:
                original = primary_runs[method]
                runtime = revise_research(
                    store,
                    original["run_id"],
                    spec,
                    rationale="Prespecified minimum captured cells per specimen from 20 to 50",
                    decisions=[
                        "Keep only complete eligible pairs and retain the model and thresholds"
                    ],
                )
                run = run_research(runtime, store, return_failed=True)
            elif label == high:
                run = None
            else:
                run = run_research(runtime, store, return_failed=True)
            row = {"branch": label, "backend": method, "n_pairs": len(entry["patients"])}
            if not run:
                updates = {"status": "blocked", "reason": primary["candidates"][method]["reason"]}
            else:
                ledger[label][method] = _run_entry(run)
                if run["tasks"]["de"]["status"] == "COMPLETED":
                    t, design = _model_result(
                        store, run, entry["patients"], set(entry["expected_genes"])
                    )
                    frame = finite_table(t)
                    selected = called(frame)
                    raw_inputs[label][method] = (t, design)
                    finite[label][method] = frame
                    results[label][method] = run
                    updates = {
                        "status": "ok" if len(frame) else "not_estimable",
                        "reason": design["contrasts"][0]["reason"],
                        "count_eligible_genes": len(entry["expected_genes"]),
                        "estimable_genes": len(frame),
                        "degs": len(selected),
                        "up": int(selected.gt(0).sum()),
                        "down": int(selected.lt(0).sum()),
                        "run_id": run["run_id"],
                    }
                    if label in (low, high):
                        ora.extend(
                            ora_rows(
                                store,
                                run,
                                frame,
                                stage=label,
                                method=method,
                                background=set(frame.index),
                            )
                        )
                else:
                    updates = {
                        "status": run["execution_status"].lower(),
                        "reason": str(run.get("error")),
                    }
            stats_rows.append({**row, **updates})

    method_tables = finite.get(low, {})
    matched = matched_ora(
        registry,
        case,
        output,
        store,
        results.get(low, {}),
        method_tables,
        raw_inputs.get(low, {}),
        collection,
    )
    ora += matched
    if len(method_tables) == len(BACKENDS):
        shared = sorted(set.intersection(*(set(f.index) for f in method_tables.values())))
        comparable = {m: t.loc[shared] for m, t in method_tables.items()}
    else:
        shared = None
        comparable = method_tables
    cross_models = []
    for a, b in combinations(comparable, 2):
        u, v = comparable[a], comparable[b]
        cross_models.append({"backend_a": a, "backend_b": b, **pairwise(u, v)})
    for key in ("jaccard", "overlap", "spearman_log2fc", "tested_direction_agreement"):
        diagonal = [
            {"backend_a": b, "backend_b": b, **pairwise(frame, frame)}
            for b, frame in comparable.items()
        ]
        _matrix(cross_models + diagonal, key, BACKENDS).to_csv(output / f"backend_{key}.csv")
    agreement = gene_agreement(method_tables)
    agreement.to_csv(output / "gene_agreement.csv")

    coverage = []
    for m in BACKENDS:
        if m not in method_tables or m not in finite.get(high, {}):
            continue
        left, right = method_tables[m], finite[high][m]
        p20, p50 = (set(branches[b]["patients"]) for b in (low, high))
        p_same = p20 == p50
        if p_same:
            pd.testing.assert_frame_equal(
                left.sort_index(), right.sort_index(), check_exact=False, rtol=1e-10, atol=1e-12
            )
        coverage.append(
            {
                "backend": m,
                "pairs_20": len(p20),
                "pairs_50": len(p50),
                "lost_patients": "|".join(sorted(p20 - p50)),
                "same_patient_support": p_same,
                **pairwise(left, right),
            }
        )

    comparisons, support = [], []
    for group in case.strata:
        label = f"{group}_{THRESHOLDS[0]}"
        entry = branches[label]
        anchor = entry.get("matched_all_T")
        for m, table in finite.get(label, {}).items():
            if m in finite.get(anchor, {}):
                matched_full = finite[anchor][m]
                full_calls = called(matched_full)
                subtype_effects = table.logfoldchanges.reindex(full_calls.index)
                subtype_calls = called(table).reindex(full_calls.index)
                support.append(
                    pd.DataFrame(
                        {
                            "gene": full_calls.index,
                            "group": group,
                            "backend": m,
                            "pairs": len(entry["patients"]),
                            "all_T_branch": anchor,
                            "all_T_log2fc": matched_full.logfoldchanges.loc[
                                full_calls.index
                            ].to_numpy(),
                            "stratum_log2fc": subtype_effects.to_numpy(),
                            "stratum_q": table.pvals_adj.reindex(full_calls.index).to_numpy(),
                            "status": np.select(
                                [
                                    subtype_effects.isna(),
                                    subtype_calls.eq(full_calls),
                                    subtype_calls.notna(),
                                ],
                                [
                                    "not_jointly_estimable",
                                    "same_sign_discovery",
                                    "opposite_sign_discovery",
                                ],
                                default="below_joint_threshold",
                            ),
                        }
                    )
                )
                comparisons.append(
                    {
                        "group": group,
                        "backend": m,
                        "all_T_branch": anchor,
                        "pairs": len(entry["patients"]),
                        **pairwise(matched_full, table),
                    }
                )
    if support:
        pd.concat(support, ignore_index=True).to_csv(
            output / "stratum_gene_support.csv", index=False
        )
    units, decomposition = mixture_components(case)
    if len(units):
        decomposition.assign(
            is_all_four_agreement=decomposition.index.isin(
                agreement.index[agreement.agreement.eq("all_four_same_direction")]
                if not agreement.empty
                else []
            )
        ).to_csv(output / "mixture_components.csv")
    bundles = {}
    for method, run in results.get(low, {}).items():
        if run["tasks"]["clr_coarse"]["status"] != "COMPLETED":
            continue
        if not (output / "q03_coarse.csv").exists():
            for level in ("coarse", "fine"):
                for tid, file in (
                    (f"clr_{level}", f"q03_{level}.csv"),
                    (f"composition_{level}", f"q03_{level}_features.csv"),
                ):
                    read_task_output(store, run["run_id"], tid, "table").to_csv(
                        output / file, index=False
                    )
        bundles[method] = review_draft(
            store,
            run,
            output / f"review_{method}",
            method,
            [row for row in ora if row["stage"] == low and row["backend"] == method],
            case.role,
        )
    hallmark_overlap = []
    for direction in DIRECTIONS:
        stage = "joint_support" if matched else low
        by_method = {
            r["backend"]: r for r in ora if r["stage"] == stage and r["direction"] == direction
        }
        for a, b in combinations(by_method, 2):
            u, v = by_method[a], by_method[b]
            tested = u.get("state") == v.get("state") == "ok" and bool(shared)
            a_hits = set(u.get("significant_term_names", "").split("|")) - {""}
            b_hits = set(v.get("significant_term_names", "").split("|")) - {""}
            union = a_hits | b_hits
            hallmark_overlap.append(
                {
                    "direction": direction,
                    "background_stage": stage,
                    "backend_a": a,
                    "backend_b": b,
                    "both_terms_estimable": tested,
                    "overlap": len(a_hits & b_hits) if tested else None,
                    "jaccard": len(a_hits & b_hits) / len(union) if tested and union else None,
                }
            )
    for rows, name in (
        (stats_rows, "de_summary"),
        (cross_models, "backend_pairwise"),
        (ora, "hallmark_summary"),
        (coverage, "coverage_sensitivity"),
        (comparisons, "stratum_comparison"),
        (hallmark_overlap, "hallmark_overlap"),
    ):
        pd.DataFrame(rows).to_csv(output / f"{name}.csv", index=False)
    controlled = bool(
        primary["execution_status"] == "COMPLETED"
        and len(method_tables) == len(BACKENDS) == len(coverage)
        and shared
        and all(len(x) for x in finite.get(high, {}).values())
        and all(r["state"] in {"ok", "non_estimable"} for r in ora)
        and all(r["status"] in {"ok", "not_estimable"} for r in stats_rows)
        and bundles
    )
    result = {
        "data_role": case.role,
        "analysis_status": "REVIEW_REQUIRED" if controlled else "INCOMPLETE",
        "scientific_validation": "NOT_EVALUATED",
        "competition_id": primary["competition_id"],
        "candidates": {
            m: {k: r[k] for k in ("status", "reason", "run", "costs")}
            for m, r in primary["candidates"].items()
        },
        "runs": ledger,
        "bundles": bundles,
        "de_summary": stats_rows,
        "hallmark_summary": ora,
        "agreement_counts": agreement.agreement.value_counts().to_dict()
        if not agreement.empty
        else {},
        "common_primary_finite_genes": len(shared) if shared is not None else None,
        "matched_background_rerun": bool(matched),
        "coverage_sensitivity": coverage,
        "mixture_decomposition": {
            "status": "descriptive" if len(units) else "not_estimable",
            "patient_ids": units.tolist(),
            "scale": "Post minus Pre UMI per captured cell among complete pairs with all coarse strata >=20 cells at both visits",
        },
    }
    write_json(output / "verification.json", result)
    return result


def write_decision(output, evidence, summary, result=None):
    gate = evidence["gate"]
    blocked = gate["status"] != "PASS"
    above = set(gate["paired_above_nominal"])
    lines = [
        "# Week 3 Go/No-Go 决策备忘录",
        "",
        f"**C1 `{gate['status']}`。** "
        + (
            "M3a 的真实队列运行被前置门禁阻断。M3b 保持盲态。"
            if blocked
            else "M3a 进入开发队列审阅。"
        ),
        "",
        "## C1 配对统计门禁",
        "",
        f"逐项复核了 {len(summary['summary'])} 个后端和场景组合。"
        f"全零每个规模 {summary['simulation']['null_replicates']} 次，混合备择每个规模 {summary['simulation']['mixed_replicates']} 次。"
        f"合格后端中有 {len(above)} 个组合的经验 FDR 点估计高于预设 5%。",
        "",
        "| 场景 | 患者对 | 后端 | 经验 FDR | 95% Monte Carlo 区间 |",
        "|---|---:|---|---:|---|",
    ]
    for row in summary["summary"]:
        if f"{row['scenario_id']}/{row['backend']}" in above:
            lo, hi = row["mc_ci_low"], row["mc_ci_high"]
            interval = f"{lo:.2%}–{hi:.2%}" if lo is not None and hi is not None else "—"
            lines.append(
                f"| {row['scenario']} | {row['n_patients']} | {row['backend']} | {row['empirical_fdr']:.2%} | {interval} |"
            )
    source = evidence["summary"]
    lines += [
        "",
        "门禁沿用冻结的点估计判据。逐项区间跨越 5% 时，结论保留该估计的不确定性。",
        "",
        f"来源文件 `{source['path']}`，SHA-256 `{source['sha256']}`。",
        "冻结门禁及本次摘要校验见 [preflight.json](preflight.json)。",
        "",
        "## C2 三轴增量",
        "",
    ]
    if blocked:
        lines += [
            "**`NOT_ASSESSED`。** 本轮停在 C1 检查。后端、覆盖和分层结果均待真实队列运行。",
            "",
            "| 轴 | 已有冻结准备 | 正式消融状态 |",
            "|---|---|---|",
            "| Q04 → Q07 | 全 T 计数准备包含 36,027 个原始汇总基因，历史测试背景 18,966 | 等待 C1 |",
            "| 覆盖 20 → 50 | 历史全 T 输入最少 329 细胞/样本，完整 15 对 | 等待 C1 |",
            "| 亚群 Q03 与 Q04 | 65,612 个 T 细胞与作者标签，五个粗分组汇总可重组全 T 计数 | 等待 C1 |",
            "",
            "冻结准备数来自 12 月 3 日全 T 输入审计和 12 月 10 日亚群准备审计。正式三轴消融需要新的研究运行和源绑定审阅包。",
            "",
            "**当前决定为 No-Go。** C1 触发阻断。C2 的 Stop/Narrowing 判定留待开发队列三轴增量实际可审阅时。",
        ]
    elif result:
        lines += [
            f"开发队列执行状态为 `{result['analysis_status']}`。四后端共有有限检验基因 {result['common_primary_finite_genes']} 个。",
            f"按统一背景与固定阈值得到的支持分布为 `{json.dumps(result['agreement_counts'])}`。",
            "效应、覆盖、相同患者上的亚群对照和源绑定图件见 [verification.json](verification.json)。",
            "C2 的 Go 或 Narrow 结论由研究审阅者按冻结规则决定。每项增量应列出实际分离的脆弱发现、比较分母和限制。",
        ]
    lines += [
        "",
        "## M3b 固化建议",
        "",
        "- 以通过 C1 的同版本配对后端为候选。修复方案应先冻结，再用独立合成重复重验全零和混合备择。保留原基准、模型版本和软件环境。",
        "- 冻结患者配对名单、对比方向、作者 T 亚群映射、覆盖 ≥20 的主分析和 ≥50 的敏感性。以实际样本细胞数和成对纳入记录核对分母。",
        "- 锁定 Q04 的总计数 ≥10、基因 BH q≤0.05 和绝对效应 ≥0.5。锁定 Q07 本地 Hallmark 快照哈希、共享可检验背景及两个方向各自的 q≤0.05。Q03 保留所有捕获 T 标签和零计数，使用 CLR 加 0.5 与独立 BH 族。",
        "- 把 OLS 协方差设置与 C1 证据绑定。历史 GSE236581 普通 OLS 与目前 C1 中使用的 HC3 分开记录。所有无发现、不适用和不可估计状态按原样归档。",
        "- 由本轮审阅决定论文范围并获准进入独立验证后，再锁定 `m3b-r04-freeze-v1` 及唯一一次运行协议。协议同时记录输入和输出哈希、不可估计与错误中止政策、技术复核方式和结果审阅人。",
        "",
        "科学验证状态为 `NOT_EVALUATED`。",
    ]
    (output / "week3_go_nogo_memo.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--c1-summary", type=Path, default=C1_SUMMARY)
    parser.add_argument("--output-dir", type=Path, default=OUTPUT)
    args = parser.parse_args()
    summary, evidence = review_c1(args.c1_summary)
    output = args.output_dir.resolve()
    output.mkdir(parents=True, exist_ok=False)
    evidence["week3_sprint_lock"] = {"path": str(LOCK), **file_record(LOCK)}
    evidence["runner"] = {"path": str(Path(__file__).resolve()), **file_record(__file__)}
    write_json(output / "preflight.json", evidence)
    if evidence["gate"]["status"] != "PASS":
        write_decision(output, evidence, summary)
        print(
            json.dumps(
                {
                    "C1": evidence["gate"]["status"],
                    "M3a": "BLOCKED",
                    "memo": str(output / "week3_go_nogo_memo.md"),
                }
            )
        )
        return 3
    case = load_development_cohort()
    result = execute_ablation(case, summary["config"], output)
    write_decision(output, evidence, summary, result)
    return 0 if result["analysis_status"] == "REVIEW_REQUIRED" else 2


if __name__ == "__main__":
    raise SystemExit(main())
