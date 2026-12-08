"""Replay two frozen CRC cases through v0.2 execution, review export and revision.

No new QC, cohort selection, feature discovery or mechanism inference. Existing
two-gene derivatives retain full-library score definitions and immutable parents.
"""

from __future__ import annotations

import argparse
import json
from copy import deepcopy
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.stats import t, ttest_rel

from scLucid.research import (
    export_research_review,
    plan_research,
    read_research_review,
    read_task_output,
    revise_research,
    run_research,
)
from scLucid.research.store import file_record, write_json

REPO = Path(__file__).resolve().parents[2]
PREVIEW = REPO / "validation_outputs/initial_preview_20261005"


def verify_file(record):
    path = Path(record["path"])
    if file_record(path) != {key: record[key] for key in ("sha256", "bytes")}:
        raise ValueError(f"Frozen source changed: {path}")
    return path


def prepare_case(name):
    """Read and verify saved design/measurement definitions; never derive them from effects."""
    if name == "lee":
        source = PREVIEW / "step4/lee_reuse"
        legacy = json.loads((source / "q1_spec.json").read_text())
        history = json.loads((source / "q1_results/run.json").read_text())
        path = verify_file(history["input"])
        design, feature = legacy["design"], legacy["features"]
        parents = [
            source / "q1_spec.json",
            source / "frozen_design.json",
            source / "q1_results/run.json",
        ]
        config = {
            "entry": "R02",
            "question": legacy["question"],
            "design": design,
            "feature": feature,
            "provenance": legacy["provenance"],
            "state_group": "T cells",
            "joint": True,
            "historical": source / "q1_results",
            "alternatives": [
                "Tumor/adjacent-normal sampling and recovery",
                "NK/subtype mixture within author T-cell labels",
            ],
            "unanswered": [
                "Treatment response",
                "Cell-intrinsic state or cytotoxic function",
                "Independent scientific validation",
            ],
            "historical_files": ["population_features.csv", "abundance_state_effects.csv"],
        }
    else:
        source = PREVIEW / "step3/q1_application/complete_final"
        preparation = PREVIEW / "step3/expression_input/preparation.json"
        prepared = json.loads(preparation.read_text())
        history = json.loads((source / "verification.json").read_text())
        verify_file(history["sources"]["expression_manifest"])
        path = verify_file(prepared["outputs"]["score_subset"])
        score_spec = prepared["score"]
        parents = [
            preparation,
            source / "study_design.json",
            source / "expression_spec.json",
            source / "verification.json",
        ]
        config = {
            "entry": "R04",
            "question": score_spec["reasoning_brief"]["primary_question"],
            "design": {
                "sample_col": "Ident",
                "population_col": "MajorCellType",
                "condition_col": "condition",
                "experimental_unit_col": "Patient",
                "pairing_col": "Patient",
                "method": "paired_t",
                "contrasts": [["Pre", "Post"]],
                "score_keys": [score_spec["score_key"]],
                "min_samples_per_condition": 3,
            },
            "feature": {
                "min_cells": 20,
                "pseudocount": 0.5,
                "denominator": "All six author major populations in the frozen 15-patient / 30-specimen cohort",
            },
            "provenance": {
                "source": "Frozen GSE236581 CRC PD-1 monotherapy cohort",
                "design_limitations": score_spec["claim_boundary"],
                "score_definitions": {
                    score_spec["score_key"]: score_spec["cell_score"]
                    + "; "
                    + score_spec["sample_score"]
                },
            },
            "state_group": "T",
            "joint": False,
            "historical": source,
            "alternatives": score_spec["reasoning_brief"]["alternative_explanations"],
            "unanswered": [
                "Treatment causality",
                "Response-specific mechanisms",
                "Cell-intrinsic reprogramming or killing activity",
                "Independent scientific validation",
            ],
            "historical_files": [
                "composition_effects.csv",
                "T_state_effects.csv",
                "T_state_coverage50_effects.csv",
            ],
        }
    for filename in config["historical_files"]:
        verify_file(
            next(item for item in history["outputs"] if Path(item["path"]).name == filename)
        )
    config["input_path"] = path
    config["parents"] = {str(p): file_record(p) for p in parents}
    config["input_record"] = file_record(path)
    return config


def specification(case):
    d, f = case["design"], case["feature"]
    review = {
        "status": "accepted_with_limits",
        "evidence": "Reuse the frozen case design and author labels; declaration is not independent validation",
        "limitations": [
            case["provenance"]["design_limitations"],
            "Input contains only two expression genes; full-gene discovery and mechanism analysis are not run",
        ],
        "measurement": {
            "definition": json.dumps(case["provenance"]["score_definitions"], sort_keys=True),
            "origin": "external_fixed",
            "evaluation_role": "development",
        },
    }
    spec = {
        "schema_version": "research-v0.2",
        "catalog_version": "rq-v2-draft",
        "research": {
            "entry": case["entry"],
            "question": case["question"],
            "intended_use": "descriptive_association",
            "alternatives": case["alternatives"],
            "unanswered": case["unanswered"],
            "requires_malignancy": False,
        },
        "inputs": {
            "cells": {
                "path": str(case["input_path"]),
                "kind": "h5ad",
                "provenance": {
                    "source": case["provenance"]["source"],
                    "evidence_role": "Frozen real-data replay; development only",
                    "frozen_declarations": case["parents"],
                    "full_gene_input": False,
                },
            }
        },
        "tasks": [],
    }

    def task(tid, adapter, qs, inputs, parameters):
        spec["tasks"].append(
            {
                "id": tid,
                "adapter": adapter,
                "question_ids": qs,
                "inputs": inputs,
                "parameters": parameters,
                "review": deepcopy(review),
            }
        )

    measurement = {
        "sample_col": d["sample_col"],
        "population_col": d["population_col"],
        "metadata_cols": [d["experimental_unit_col"], d["condition_col"]],
        "pseudocount": f["pseudocount"],
        "denominator": f["denominator"],
    }
    comparison = {
        key: d[key]
        for key in (
            "sample_col",
            "population_col",
            "condition_col",
            "experimental_unit_col",
            "pairing_col",
            "method",
            "contrasts",
            "min_samples_per_condition",
        )
    }
    if case["joint"]:
        task(
            "features",
            "population_features",
            ["Q03", "Q06"],
            {"data": {"input": "cells"}},
            {**measurement, "score_keys": d["score_keys"], "min_cells": f["min_cells"]},
        )
        task(
            "effects",
            "population_comparison",
            ["Q03", "Q06"],
            {"table": {"task": "features", "output": "table"}},
            {**comparison, "score_keys": d["score_keys"]},
        )
    else:
        task(
            "composition",
            "composition_features",
            ["Q03"],
            {"data": {"input": "cells"}},
            measurement,
        )
        task(
            "composition_effects",
            "composition_comparison",
            ["Q03"],
            {"table": {"task": "composition", "output": "table"}},
            comparison,
        )
        task(
            "state",
            "sample_summary",
            ["Q06"],
            {"data": {"input": "cells"}},
            {
                "sample_col": d["sample_col"],
                "groupby": d["population_col"],
                "score_keys": d["score_keys"],
                "metadata_cols": measurement["metadata_cols"],
                "min_cells": f["min_cells"],
            },
        )
        comparison = dict(comparison)
        comparison["groupby"] = comparison.pop("population_col")
        task(
            "state_effects",
            "score_comparison",
            ["Q06"],
            {"table": {"task": "state", "output": "table"}},
            {**comparison, "score_keys": d["score_keys"]},
        )
    return spec


def check_sample_features(obs, composition, state, case, min_cells):
    """Check counts, CLR and score aggregation independently against frozen cell metadata."""
    d = case["design"]
    sample, population = d["sample_col"], d["population_col"]
    counts = pd.crosstab(obs[sample], obs[population])
    actual = composition.pivot(index=sample, columns=population, values="n_cells")
    pd.testing.assert_frame_equal(
        actual, counts.reindex(index=actual.index, columns=actual.columns), check_dtype=False
    )
    logcounts = np.log(counts + case["feature"]["pseudocount"])
    clr = logcounts.sub(logcounts.mean(axis=1), axis=0)
    current = composition.pivot(index=sample, columns=population, values="abundance_clr")
    np.testing.assert_allclose(
        current, clr.reindex(index=current.index, columns=current.columns), atol=1e-12
    )
    score = d["score_keys"][0]
    means = obs.groupby([sample, population], observed=True)[score].mean()
    current = state.set_index([sample, population])[score]
    expected = means.reindex(current.index)
    expected.loc[counts.stack().reindex(current.index) < min_cells] = np.nan
    np.testing.assert_allclose(current, expected, equal_nan=True, atol=1e-12)


def independent_checks(features, effects, case):
    """Recompute paired effects, intervals, P and the declared BH family from sample rows."""
    d = case["design"]
    pvalues = []
    for row in effects.itertuples():
        block = features.loc[features[d["population_col"]].eq(row.group)]
        wide = block.pivot(index=d["pairing_col"], columns=d["condition_col"], values=row.score)
        paired = wide.reindex(columns=d["contrasts"][0]).dropna()
        delta = (paired.iloc[:, 1] - paired.iloc[:, 0]).to_numpy(float)
        n = len(delta)
        mean = delta.mean() if n else np.nan
        variance = delta.var(ddof=1) / n if n > 1 else np.nan
        low = high = p = np.nan
        if n >= 3 and np.isfinite(variance) and variance > 0:
            margin = t.ppf(0.975, n - 1) * np.sqrt(variance)
            low, high = mean - margin, mean + margin
            p = ttest_rel(paired.iloc[:, 1], paired.iloc[:, 0]).pvalue
        assert n == row.n_pairs
        np.testing.assert_allclose(
            [row.difference, row.ci_low, row.ci_high, row.p_value],
            [mean, low, high, p],
            rtol=1e-9,
            atol=1e-11,
            equal_nan=True,
        )
        pvalues.append(p)
    pvalues = np.asarray(pvalues)
    finite = np.flatnonzero(np.isfinite(pvalues))
    q = np.full(len(pvalues), np.nan)
    order = finite[np.argsort(pvalues[finite])]
    if len(order):
        q[order] = np.minimum(
            1,
            np.minimum.accumulate(
                (pvalues[order] * len(order) / np.arange(1, len(order) + 1))[::-1]
            )[::-1],
        )
    np.testing.assert_allclose(effects.q_value, q, rtol=1e-9, atol=1e-11, equal_nan=True)
    return len(effects)


def compare_historical(actual, path):
    expected = pd.read_csv(path, float_precision="round_trip")
    actual = actual.set_index(["group", "score"])
    expected = expected.set_index(["group", "score"])
    columns = ["difference", "ci_low", "ci_high", "p_value", "q_value", "n_pairs"]
    np.testing.assert_allclose(
        actual.loc[expected.index, columns],
        expected[columns],
        rtol=1e-9,
        atol=1e-11,
        equal_nan=True,
    )
    assert actual.loc[expected.index, "status"].tolist() == expected.status.tolist()


def review_declarations(store, run, case):
    d = case["design"]
    state_task, state_port = ("effects", "state") if case["joint"] else ("state_effects", "table")
    composition_task, composition_port = (
        ("effects", "abundance") if case["joint"] else ("composition_effects", "table")
    )
    state = read_task_output(store, run["run_id"], state_task, state_port)
    row = state.loc[state.group.eq(case["state_group"])].iloc[0]
    limits = [case["provenance"]["design_limitations"]]

    def ref(task, output, where=None):
        return {"task_id": task, "output": output, "where": where or {}}

    state_ref = ref(state_task, state_port, {"group": case["state_group"]})
    composition_ref = ref(composition_task, composition_port)
    answer = (
        f"The fixed expression proxy has an estimated {d['contrasts'][0][1]} minus {d['contrasts'][0][0]} "
        f"difference of {row.difference:.4g}; 95% CI [{row.ci_low:.4g}, {row.ci_high:.4g}]; "
        f"{int(row.n_pairs)} complete pairs; P={row.p_value:.4g}, adjusted P={row.q_value:.4g}. "
        "This is an expression association in the declared author population, not a functional or causal conclusion."
    )
    if row.status == "ok" and row.ci_low <= 0 <= row.ci_high:
        answer += " The interval includes zero: this analysis does not establish a directional change, and does not prove equivalence."
    findings = [
        {
            "id": "composition",
            "question": "How does captured-cell composition differ?",
            "assessment": "observed_association",
            "answer": "All six population CLR contrasts are retained with intervals and the declared BH family. Positive values indicate relative enrichment in the second condition; proportions are not absolute tissue abundance.",
            "evidence": [composition_ref],
            "limitations": limits,
            "next_step": "Review all sample-level contrasts and sampling differences before selecting biological explanations.",
        },
        {
            "id": "state",
            "question": "How does the fixed within-population expression proxy differ?",
            "assessment": "observed_association" if row.status == "ok" else "not_estimable",
            "answer": answer,
            "evidence": [state_ref],
            "limitations": limits,
            "next_step": "Compare the declared 20/50-cell coverage sensitivity and subtype composition; retain the original measurement.",
        },
        {
            "id": "mechanism",
            "question": "Does this establish a treatment or cell-intrinsic mechanism?",
            "assessment": "not_assessed",
            "answer": "No. These frozen inputs contain two score genes. Q04/Q07/Q08 mechanism-candidate analysis has not been executed, and expression changes do not identify a causal mechanism.",
            "evidence": [],
            "limitations": [
                "Full-gene eligible count/expression inputs and versioned resources are needed for candidate analysis; functional evidence is still separate."
            ],
            "next_step": "Prepare a source-bound full-gene population input and versioned gene-set/prior resources before a separately specified candidate-mechanism analysis.",
        },
    ]
    sample_ref = ref(
        "features" if case["joint"] else "state",
        "table",
        {d["population_col"]: case["state_group"]},
    )
    figures = [
        {
            "id": "state_pairs",
            "kind": "paired",
            "title": "Fixed cytolytic expression proxy",
            "axis_label": "Mean GZMA/PRF1 log1p expression",
            "caption": "Each line connects actual specimens from one patient. Only eligible measurements are plotted; missing values remain absent. Author annotations and frozen full-library normalization are retained.",
            "evidence": sample_ref,
            "unit_col": d["pairing_col"],
            "condition_col": d["condition_col"],
            "value_col": d["score_keys"][0],
            "conditions": d["contrasts"][0],
        },
        {
            "id": "composition_effects",
            "kind": "effects",
            "title": "Captured-cell composition",
            "axis_label": "Second minus first condition (CLR)",
            "caption": "Paired population estimates and 95% intervals; fixed captured-cell denominator. Multiplicity is retained in the linked source table.",
            "evidence": composition_ref,
            "label_col": "group",
        },
        {
            "id": "state_effect",
            "kind": "effects",
            "title": "Fixed expression proxy contrast",
            "axis_label": "Second minus first condition (score units)",
            "caption": "Paired estimate and 95% interval on the declared expression scale; no cytotoxic-function inference.",
            "evidence": state_ref,
            "label_col": "group",
        },
    ]
    return {"findings": findings, "figures": figures}


def run_case(name, output):
    case = prepare_case(name)
    spec = specification(case)
    sensitivity = deepcopy(spec)
    for task in sensitivity["tasks"]:
        if "min_cells" in task["parameters"]:
            task["parameters"]["min_cells"] = 50
    output.mkdir()
    write_json(output / "specification.json", spec)
    write_json(output / "prespecified_coverage50.json", sensitivity)
    store = output / "store"
    plan = plan_research(spec, store)
    write_json(output / "plan.json", plan)
    if not plan["eligible"]:
        raise ValueError(f"Case blocked: {plan['checks']}")
    first = run_research(spec, store)
    first_hash = file_record(store / "runs" / first["run_id"] / "run.json")
    repeated = run_research(spec, store)
    assert all(node["reused"] for node in repeated["nodes"].values())
    revised_spec = revise_research(
        store,
        first["run_id"],
        sensitivity,
        rationale="Coverage sensitivity declared before this replay: compare 20 and 50 cells without changing cohorts or features",
        decisions=[
            "Retain original and sensitivity estimates regardless of significance",
            "Mechanism and causal questions remain unanswered",
        ],
    )
    write_json(output / "revised_specification.json", revised_spec)
    revised = run_research(revised_spec, store)
    if not case["joint"]:
        assert revised["nodes"]["composition"]["reused"]
        assert revised["nodes"]["composition_effects"]["reused"]
    changed = ["features", "effects"] if case["joint"] else ["state", "state_effects"]
    assert all(not revised["nodes"][tid]["reused"] for tid in changed)
    checked = 0
    data = ad.read_h5ad(case["input_path"], backed="r")
    observations = data.obs.copy()
    data.file.close()
    for label, run in [("primary", first), ("coverage50", revised)]:
        assert run["execution_status"] == "COMPLETED"

        def table(tid, port="table", run_id=run["run_id"]):
            return read_task_output(store, run_id, tid, port)

        if case["joint"]:
            check_sample_features(
                observations,
                table("features"),
                table("features"),
                case,
                20 if label == "primary" else 50,
            )
            checked += independent_checks(table("features"), table("effects"), case)
            if label == "primary":
                compare_historical(
                    table("effects"), case["historical"] / "abundance_state_effects.csv"
                )
        else:
            check_sample_features(
                observations,
                table("composition"),
                table("state"),
                case,
                20 if label == "primary" else 50,
            )
            checked += independent_checks(table("composition"), table("composition_effects"), case)
            checked += independent_checks(table("state"), table("state_effects"), case)
            compare_historical(
                table("composition_effects"), case["historical"] / "composition_effects.csv"
            )
            compare_historical(
                table("state_effects"),
                case["historical"]
                / (
                    "T_state_effects.csv"
                    if label == "primary"
                    else "T_state_coverage50_effects.csv"
                ),
            )
        declarations = review_declarations(store, run, case)
        write_json(output / f"{label}_review_declarations.json", declarations)
        export_research_review(
            store,
            run["run_id"],
            output / label,
            author="scLucid development assistant; draft for researcher review",
            **declarations,
        )
        read_research_review(output / label)
    assert file_record(store / "runs" / first["run_id"] / "run.json") == first_hash
    assert file_record(case["input_path"]) == case["input_record"]
    assert all(file_record(path) == record for path, record in case["parents"].items())
    assert not list(output.rglob("*.h5ad"))
    data = ad.read_h5ad(case["input_path"], backed="r")
    counts = {
        "cells": data.n_obs,
        "samples": data.obs[case["design"]["sample_col"]].nunique(),
        "patients": data.obs[case["design"]["experimental_unit_col"]].nunique(),
    }
    data.file.close()
    verification = {
        "status": "PASS",
        "scope": "Real-data execution, numeric replay, source-linked review drafts and explicit revision",
        "scientific_validation": "NOT_EVALUATED",
        "catalog_version": spec["catalog_version"],
        **counts,
        "independently_checked_effect_rows": checked,
        "input": {"path": str(case["input_path"]), **case["input_record"]},
        "frozen_declarations": case["parents"],
        "runs": {
            label: {
                "run_id": run["run_id"],
                "reused": {tid: node["reused"] for tid, node in run["nodes"].items()},
            }
            for label, run in [("primary", first), ("repeat", repeated), ("coverage50", revised)]
        },
        "checks": [
            "historical input/output hashes",
            "historical numeric parity",
            "independent cell-count/CLR/score aggregation",
            "independent paired effect/CI/P/BH arithmetic",
            "complete repeat reuse",
            "selective revision recomputation",
            "review and figure source bindings",
            "input/history preservation",
            "no H5AD copies",
        ],
        "mechanism_branch": "NOT_ASSESSED: full-gene input and resources not supplied to this replay",
    }
    write_json(output / "verification.json", verification)
    return verification


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    output = args.output.expanduser().resolve()
    output.mkdir(parents=True, exist_ok=False)
    results = {name: run_case(name, output / name) for name in ("lee", "gse236581")}
    write_json(output / "verification.json", {"status": "PASS", "cases": results})
    lines = [
        "# scLucid 核心研究链复核",
        "",
        "两例均从冻结输入运行；报告为待研究者审阅的解释草稿。",
        "",
        "| 案例 | 研究入口 | 输入规模 | 主分析 | 覆盖敏感性 |",
        "| --- | --- | --- | --- | --- |",
    ]
    for name, result in results.items():
        lines.append(
            f"| {name} | {'R02' if name == 'lee' else 'R04'} | {result['patients']} patients / {result['cells']:,} cells | "
            f"[报告]({name}/primary/report.md) | [50-cell 报告]({name}/coverage50/report.md) |"
        )
    lines += [
        "",
        "Q03/Q06 的当前执行、数值、复用和报告绑定已复核；Q04/Q07/Q08 机制候选分支未执行。",
        "两例均不能据此宣称治疗因果、细胞内在重编程、杀伤功能或独立科学验证。",
        "",
        "[验收记录](verification.json)",
        "",
    ]
    (output / "report.md").write_text("\n".join(lines), encoding="utf-8")
    print(
        json.dumps(
            {
                name: {
                    key: value[key]
                    for key in ("status", "patients", "cells", "independently_checked_effect_rows")
                }
                for name, value in results.items()
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
