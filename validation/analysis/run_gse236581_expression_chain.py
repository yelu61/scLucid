"""Execute and independently check the frozen full-gene Q04 → Q07 CRC case."""

from __future__ import annotations

import argparse
import json
from copy import deepcopy
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom, t, ttest_rel

from scLucid.research import (
    InputRegistry,
    export_research_review,
    plan_research,
    read_research_review,
    read_task_output,
    revise_research,
    run_research,
)
from scLucid.research.store import write_json
from scLucid.utils._table_io import read_table
from validation.analysis.prepare_gse236581_pseudobulk import record, verify


def bh(values):
    values = np.asarray(values, dtype=float)
    result = np.full(len(values), np.nan)
    finite = np.flatnonzero(np.isfinite(values))
    order = finite[np.argsort(values[finite])]
    if len(order):
        result[order] = np.minimum(
            1,
            np.minimum.accumulate(
                (values[order] * len(order) / np.arange(1, len(order) + 1))[::-1]
            )[::-1],
        )
    return result


def specification(source, protocol, store):
    registry = InputRegistry(store)
    parent = registry.register_file(
        source / "verification.json",
        kind="json",
        provenance={
            "source": "Full original count-stream preparation and source hashes",
            "evidence_role": "audited derived-input provenance",
        },
    )
    review = {
        "status": "accepted_with_limits",
        "evidence": "Frozen 15-patient paired design and explicit source-count audit",
        "limitations": protocol["limits"],
        "measurement": {
            "definition": protocol["normalization"],
            "origin": "external_fixed",
            "evaluation_role": "development",
        },
    }
    inputs = {}
    for name in ("counts", "metadata", "collection"):
        inputs[name] = {
            "path": str(source / f"{name}.json"),
            "kind": "json" if name == "collection" else "table",
            "parents": {"preparation": parent["key"]},
            "provenance": {
                "source": "Frozen GSE236581 T-cell pseudobulk / local Hallmark snapshot",
                "evidence_role": "real-data development; scientific validation NOT_EVALUATED",
                "protocol": record(source / "protocol.json"),
            },
        }
    spec = {
        "schema_version": "research-v0.2",
        "catalog_version": "rq-v2-draft",
        "research": {
            "entry": "R04",
            "question": "治疗前后，既定 T 细胞群的全基因表达和功能注释发生了哪些配对变化？",
            "intended_use": "descriptive_association",
            "requires_malignancy": False,
            "alternatives": [
                "T-cell subtype mixture",
                "Sampling, recovery and sequencing depth",
                "Time and clinical covariates other than treatment",
            ],
            "unanswered": [
                "Treatment causality",
                "Response-specific mechanism",
                "Regulator activity and perturbation targets",
                "Independent validation",
            ],
        },
        "inputs": inputs,
        "tasks": [
            {
                "id": "de",
                "question_ids": ["Q04"],
                "adapter": "pseudobulk_de_from_counts",
                "inputs": {name: {"input": name} for name in ("counts", "metadata")},
                "parameters": {"config": protocol["config"]},
                "review": deepcopy(review),
            }
        ],
    }
    for direction in protocol["directions"]:
        spec["tasks"].append(
            {
                "id": f"hallmark_{direction}",
                "question_ids": ["Q07"],
                "adapter": "de_enrichment",
                "inputs": {
                    "table": {"task": "de", "output": "table"},
                    "design": {"task": "de", "output": "design"},
                    "collection": {"input": "collection"},
                },
                "parameters": {
                    **protocol["selection"],
                    **protocol["enrichment"],
                    "direction": direction,
                },
                "review": deepcopy(review),
            }
        )
    return spec


def independent_checks(store, run, counts, metadata, protocol, min_cells):
    """Independent paired-t and hypergeometric calculations, not calls to scLucid's DE/ORA."""
    table = read_task_output(store, run["run_id"], "de", "table").set_index("gene")
    meta = metadata.loc[metadata.n_cells.ge(min_cells)].set_index("Ident")
    sample_order = meta.reset_index().pivot(index="Patient", columns="condition", values="Ident")
    assert sample_order.shape == (15, 2) and not sample_order.isna().any().any()
    retained = counts.loc[meta.index]
    retained = retained.loc[:, retained.sum(axis=0).ge(protocol["config"]["min_counts"])]
    assert set(retained.columns) == set(table.index)
    logcpm = np.log2(
        retained.div(retained.sum(axis=1), axis=0) * 1e6 + protocol["config"]["pseudocount"]
    )
    before, after = [logcpm.loc[sample_order[c]].to_numpy() for c in ("Pre", "Post")]
    differences = after - before
    effects = differences.mean(axis=0)
    margin = t.ppf(0.975, 14) * differences.std(axis=0, ddof=1) / np.sqrt(15)
    pvalues = ttest_rel(after, before).pvalue
    actual = table.loc[retained.columns]
    for column, expected in [
        ("log2fc", effects),
        ("ci_lower", effects - margin),
        ("ci_upper", effects + margin),
        ("pvals", pvalues),
        ("pvals_adj", bh(pvalues)),
    ]:
        np.testing.assert_allclose(actual[column], expected, rtol=1e-8, atol=1e-11, equal_nan=True)
    assert actual.n_experimental_units_condition1.eq(15).all()
    assert actual.n_experimental_units_condition2.eq(15).all()
    results = {"gene_rows_checked": len(table), "pairs": 15, "directions": {}}
    for direction in protocol["directions"]:
        task = f"hallmark_{direction}"
        definition = read_task_output(store, run["run_id"], task, "definition")
        ora = read_task_output(store, run["run_id"], task, "table")
        audit = read_task_output(store, run["run_id"], task, "audit")
        sel = protocol["selection"]
        finite = (
            np.isfinite(actual.pvals) & np.isfinite(actual.pvals_adj) & np.isfinite(actual.log2fc)
        )
        expected_background = set(actual.index[finite])
        chosen = (
            finite
            & actual.pvals_adj.le(sel["q_threshold"])
            & actual.log2fc.abs().ge(sel["min_abs_effect"])
        )
        chosen &= actual.log2fc.gt(0) if direction == "up" else actual.log2fc.lt(0)
        assert set(definition["background"]) == expected_background
        assert set(definition["genes"]) == set(actual.index[chosen])
        query, universe = set(definition["genes"]), set(definition["background"])
        expected = {}
        if query:
            for term, members in definition["gene_sets"].items():
                measured = set(members) & universe
                if (
                    not protocol["enrichment"]["min_set_size"]
                    <= len(measured)
                    <= protocol["enrichment"]["max_set_size"]
                ):
                    continue
                overlap = sorted(query & measured)
                expected[term] = (
                    len(overlap),
                    len(measured),
                    hypergeom.sf(len(overlap) - 1, len(universe), len(measured), len(query)),
                    overlap,
                )
            assert set(ora.term) == set(expected)
            for row in ora.itertuples():
                overlap, size, p, members = expected[row.term]
                assert (row.overlap_size, row.set_size, row.background_size, row.query_size) == (
                    overlap,
                    size,
                    len(universe),
                    len(query),
                )
                assert json.loads(row.overlap_genes) == members
                np.testing.assert_allclose(row.p_value, p, rtol=1e-10, atol=1e-14)
            np.testing.assert_allclose(
                ora.q_value, bh([expected[term][2] for term in ora.term]), rtol=1e-10, atol=1e-14
            )
        else:
            assert ora.empty and audit["reason"] == "empty_selection"
        results["directions"][direction] = {
            "selected_genes": len(query),
            "background_genes": len(universe),
            "eligible_terms": len(ora),
            "significant_terms": int(ora.q_value.le(0.05).sum()) if len(ora) else 0,
        }
    return results


def declarations(store, run, protocol, checks):
    def reference(task, where=None):
        return {"task_id": task, "output": "table", "where": where or {}}

    figures = [
        {
            "id": "de_volcano",
            "kind": "volcano",
            "title": "T-cell pseudobulk: Post versus Pre",
            "axis_label": "Patient-adjusted Post − Pre log2(CPM + 0.5)",
            "caption": "15 paired patients. Full tested gene family; gene-level BH. Counts aggregated within the author T-cell label; subtype mixture remains an alternative explanation.",
            "evidence": reference("de"),
            "effect_col": "log2fc",
            "q_col": "pvals_adj",
            "q_threshold": protocol["selection"]["q_threshold"],
            "min_abs_effect": protocol["selection"]["min_abs_effect"],
        }
    ]
    findings = [
        {
            "id": "expression",
            "question": "是否存在达到预设阈值的全基因表达差异？",
            "assessment": "observed_association",
            "evidence": [reference("de")],
            "answer": f"对 {checks['gene_rows_checked']} 个基因进行了 15 对患者的配对比较。BH q≤0.05 且 |差值|≥0.5：上调 {checks['directions']['up']['selected_genes']} 个、下调 {checks['directions']['down']['selected_genes']} 个。这里的差值是配对 log2(CPM+0.5) 模型系数。",
            "limitations": protocol["limits"],
            "next_step": "结合既有 Q03/Q06，检查 T 亚群组成、患者间异质性及其他 DE 后端的稳健性。",
        }
    ]
    for direction in protocol["directions"]:
        task = f"hallmark_{direction}"
        table = read_task_output(store, run["run_id"], task, "table")
        passing = table.loc[table.q_value.le(0.05)].sort_values("q_value") if len(table) else table
        answer = (
            f"{direction} 基因集：{checks['directions'][direction]['selected_genes']} 个入选基因；"
            f"{len(table)} 个符合背景/大小要求的 Hallmark 进入校正，{len(passing)} 个 q≤0.05。"
        )
        if len(passing):
            answer += (
                " 按 q 排序的前五项："
                + "; ".join(f"{r.term} (q={r.q_value:.3g})" for r in passing.head(5).itertuples())
                + "。完整结果同时保留未达阈值项。"
            )
        findings.append(
            {
                "id": task,
                "question": f"{direction} 差异基因支持哪些功能注释？",
                "assessment": (
                    "observed_association"
                    if len(passing)
                    else "no_association_detected" if len(table) else "not_estimable"
                ),
                "answer": answer,
                "evidence": [reference(task)] if len(table) else [],
                "limitations": [
                    protocol["limits"][4],
                    protocol["resource_provenance"],
                    protocol["multiplicity"],
                ],
                "next_step": "逐项核对重叠基因及替代解释；富集本身不自动进入调控或机制结论。",
            }
        )
        if len(table):
            figures.append(
                {
                    "id": task,
                    "kind": "enrichment",
                    "title": f"Hallmark ORA: {direction} genes",
                    "axis_label": "−log10(BH adjusted P), all eligible terms",
                    "caption": "All eligible terms are shown. BH correction is within this directional family; grey terms do not reach q≤0.05. Source sets are bound to a local content hash.",
                    "evidence": reference(task),
                    "label_col": "term",
                    "q_col": "q_value",
                    "q_threshold": 0.05,
                }
            )
    findings.append(
        {
            "id": "mechanism",
            "question": "能否据此确认调控因子、耐药机制或干预靶点？",
            "assessment": "not_assessed",
            "answer": "本次只完成 Q04→Q07；尚未建立 Q08 的调控资源和活性证据，不能把 Hallmark 名称直接当成调控因子或干预靶点。",
            "evidence": [],
            "limitations": protocol["limits"],
            "next_step": "先拆分 T 亚群、核查模型敏感性；如需 Q08，冻结有来源和方向信息的调控网络并检查靶基因覆盖。",
        }
    )
    return {"findings": findings, "figures": figures}


def execute(source, output):
    source, output = Path(source).resolve(), Path(output).resolve()
    if output.exists():
        raise FileExistsError("Choose a new run directory")
    prepared = json.loads((source / "verification.json").read_text())
    for item in [*prepared["sources"].values(), *prepared["outputs"].values()]:
        verify(item)
    protocol = json.loads((source / "protocol.json").read_text())
    if protocol["status"] != "FROZEN_BEFORE_FULL_GENE_DE":
        raise ValueError("Expected frozen protocol")
    output.mkdir(parents=True)
    store = output / "store"
    spec = specification(source, protocol, store)
    sensitivity = deepcopy(spec)
    sensitivity["tasks"][0]["parameters"]["config"]["min_cells_per_sample"] = protocol[
        "coverage_sensitivity"
    ]
    write_json(output / "research_spec.json", spec)
    write_json(output / "prespecified_coverage50.json", sensitivity)
    plan = plan_research(spec, store)
    write_json(output / "plan.json", plan)
    if not plan["eligible"]:
        raise ValueError(json.dumps(plan, ensure_ascii=False))
    counts, metadata = (read_table(source / f"{name}.json") for name in ("counts", "metadata"))
    first = run_research(spec, store)
    print(json.dumps({"stage": "primary", "execution": first["execution_status"]}), flush=True)
    if first["execution_status"] != "COMPLETED":
        raise ValueError(json.dumps(first, ensure_ascii=False))
    checks = independent_checks(
        store, first, counts, metadata, protocol, protocol["config"]["min_cells_per_sample"]
    )
    repeated = run_research(spec, store)
    assert all(node["reused"] for node in repeated["nodes"].values())
    original = record(store / "runs" / first["run_id"] / "run.json")
    revision = revise_research(
        store,
        first["run_id"],
        sensitivity,
        rationale="Prespecified actual T-cell coverage threshold 20→50",
        decisions=[
            "Preserve frozen cohort, count source, model, selection and Hallmark collection"
        ],
    )
    write_json(output / "revised_spec.json", revision)
    second = run_research(revision, store)
    if second["execution_status"] != "COMPLETED":
        raise ValueError(json.dumps(second, ensure_ascii=False))
    revised_checks = independent_checks(
        store, second, counts, metadata, protocol, protocol["coverage_sensitivity"]
    )
    # All actual samples pass both prespecified coverage thresholds in this cohort.
    pd.testing.assert_frame_equal(
        read_task_output(store, first["run_id"], "de", "table"),
        read_task_output(store, second["run_id"], "de", "table"),
    )
    bundles = {}
    for name, run, verified in [("primary", first, checks), ("coverage50", second, revised_checks)]:
        declaration = declarations(store, run, protocol, verified)
        write_json(output / f"{name}_declarations.json", declaration)
        export_research_review(
            store,
            run["run_id"],
            output / name,
            author="scLucid development analysis draft",
            **declaration,
        )
        read_research_review(output / name)
        bundles[name] = {"run_id": run["run_id"], "panels": len(declaration["figures"])}
    verify(original)
    for item in [*prepared["sources"].values(), *prepared["outputs"].values()]:
        verify(item)
    verification = {
        "status": "PASS",
        "scientific_validation": "NOT_EVALUATED",
        "primary": checks,
        "coverage50": revised_checks,
        "bundles": bundles,
        "parent_run_preserved": original,
        "repeat_all_nodes_reused": True,
        "revised_nodes": second["nodes"],
        "input_manifest": record(source / "verification.json"),
        "runner": record(__file__),
    }
    write_json(output / "verification.json", verification)
    (output / "report.md").write_text(
        "# GSE236581：全基因 Q04→Q07 实例\n\n"
        "15 对患者，30 个样本，65,612 个作者标注 T 细胞；原始 36,027 基因计数按样本汇总。\n\n"
        f"{checks['gene_rows_checked']} 个基因进入配对模型。固定阈值选出 {checks['directions']['up']['selected_genes']} 个上调、{checks['directions']['down']['selected_genes']} 个下调基因。\n\n"
        "- [主分析、Figure 与完整源表](primary/report.md)\n"
        "- [50 细胞覆盖敏感性](coverage50/report.md)\n"
        "- [独立重算与缓存/回路验证](verification.json)\n"
        "- [预先冻结的方案](../input/protocol.json)\n\n"
        "模型系数、95% CI、P/BH q 均与独立配对 t 计算核对；富集以实际可检验基因为背景，保留全部符合条件的 Hallmark。\n\n"
        "覆盖阈值 20→50 未改变纳入样本及估计。该检查不能替代亚群组成或模型选择的敏感性分析。\n\n"
        "**REVIEW_REQUIRED；scientific validation NOT_EVALUATED。** 已得到基因表达关联；两个方向的 Hallmark 均未通过预设的校正后阈值，这不等于证明不存在功能变化。尚未确认治疗因果效应、耐药机制或干预靶点。\n",
        encoding="utf-8",
    )
    print(json.dumps({"status": "PASS", "output": str(output), "checks": checks}), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    execute(args.input_dir, args.output_dir)
