#!/usr/bin/env python3
"""M1b paired Q04 simulation. One input per replicate, one BH family per method.

The four patient-level fits use the public M1a count interface unchanged.
The cell-level test deliberately discards pairing and biological replication.
Execution status and the Week 3 statistical decision are separate.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime
from importlib.metadata import PackageNotFoundError, version
from multiprocessing import get_context
from pathlib import Path

if __name__ == "__main__":
    # Parallelism is across simulations. Spawned workers inherit these limits.
    for variable in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "NUMBA_NUM_THREADS",
    ):
        os.environ[variable] = "1"

import numpy as np
import pandas as pd
import scanpy as sc
from anndata import AnnData
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "src"), str(ROOT)]

from scLucid.analysis.config import PseudobulkDEConfig
from scLucid.analysis.differential_expression._r_runtime import pseudobulk_backend_environment
from scLucid.analysis.pseudobulk_counts import run_pseudobulk_de_from_counts
from validation.analysis.run_pseudobulk_de_type1_error_benchmark import (
    _integer,
    _json_value,
    _probabilities,
)

PAIRED = ("linear_model_logcpm", "deseq2", "edger_qlf", "limma_voom")
REFERENCE = "cell_level_wilcoxon"
INVALID = "INVALID_FAILURE_MODE_REFERENCE"
SCENARIOS = ("global_null", "mixed_alt")
ALPHA = 0.05
MIN_COUNTS = 10
MIN_CELLS = 20
DEFAULT_SEED = 20261210
DEFAULT_GENES = 300
DEFAULT_PATIENTS = (8, 12)
DEFAULT_WORKERS = min(6, os.cpu_count() or 1)
SIMULATION = {
    "baseline_median": 0.5,
    "baseline_log_sd": 1.0,
    "patient_gene_log_sd": 0.45,
    "specimen_gene_gamma_shape": 10.0,
    "specimen_depth_log_sd": 0.25,
    "cell_depth_log_sd": 0.35,
    "cell_nb_size": 1.5,
    "cell_count_range_inclusive": [30, 120],
    "mixed_abs_log2fc_range": [0.5, 1.5],
    "mixed_alt_fraction": 0.10,
}


def _config(method, rscript):
    return PseudobulkDEConfig(
        sample_col="sample",
        experimental_unit_col="patient",
        block_col="patient",
        condition_key="condition",
        contrasts=[("pre", "post")],
        method=method,
        layer=None,
        use_raw=False,
        min_cells_per_sample=MIN_CELLS,
        min_counts=MIN_COUNTS,
        min_samples_per_condition=2,
        fallback_to_cell_level=False,
        p_adjust_method="fdr_bh",
        robust_cov_type="HC3",
        pseudocount=0.5,
        hierarchical_correction=False,
        n_jobs=1,
        rscript=rscript,
    )


def _simulate(n_patients, n_genes, scenario, seed):
    """Generate pre/post cells and sum once. The truth is a log2 rate ratio.

    For each gene, baseline and patient effects are shared across visits.
    Independent gamma specimen effects create biological variation even at
    infinite cell depth. A cell has its own depth and NB variance mu + mu²/k.
    Centering the contrast at +/- beta/2 gives the visits symmetric marginals.
    """
    if scenario not in SCENARIOS or n_genes % 20:
        raise ValueError("Expected global_null or mixed_alt and a multiple of 20 genes")
    rng = np.random.default_rng(seed)
    sim = SIMULATION
    ns = 2 * n_patients
    genes = pd.Index([f"g{i}" for i in range(n_genes)])
    beta = np.zeros(n_genes)
    if scenario == "mixed_alt":
        half = n_genes // 20
        magnitude = rng.uniform(*sim["mixed_abs_log2fc_range"], size=half)
        beta[: 2 * half] = np.r_[magnitude, -magnitude]
        rng.shuffle(beta)
    truth = pd.Series(beta, index=genes, name="true_log2fc")
    low, high = sim["cell_count_range_inclusive"]
    n_cells = rng.integers(low, high + 1, size=ns)
    meta = pd.DataFrame(
        {
            "sample": [f"s{i}" for i in range(ns)],
            "patient": np.repeat([f"p{i}" for i in range(n_patients)], 2),
            "condition": ["pre", "post"] * n_patients,
            "n_cells": n_cells,
        }
    )
    baseline = rng.lognormal(np.log(sim["baseline_median"]), sim["baseline_log_sd"], n_genes)
    patient = rng.lognormal(0, sim["patient_gene_log_sd"], (n_patients, n_genes))
    shape = sim["specimen_gene_gamma_shape"]
    specimen = rng.gamma(shape, 1 / shape, (ns, n_genes))
    depth = rng.lognormal(0, sim["specimen_depth_log_sd"], (ns, 1))
    contrast = np.tile([-0.5, 0.5], n_patients)[:, None]
    rates = baseline * patient.repeat(2, axis=0) * specimen * depth * np.exp2(contrast * beta)
    mu = rates.repeat(n_cells, axis=0) * rng.lognormal(
        0, sim["cell_depth_log_sd"], (n_cells.sum(), 1)
    )
    k = sim["cell_nb_size"]
    cells = rng.negative_binomial(k, k / (k + mu))
    sums = np.add.reduceat(cells, np.r_[0, n_cells.cumsum()[:-1]], axis=0)
    # Shared, label-blind eligibility also applies to the deliberately invalid reference.
    keep = sums.sum(axis=0) >= MIN_COUNTS
    counts = pd.DataFrame(sums[:, keep], index=meta["sample"], columns=genes[keep])
    meta["library_size"] = counts.sum(axis=1).to_numpy()
    return counts, meta, truth.loc[keep], cells[:, keep]


def _cell_reference(cells, meta, genes):
    """Use the fallback's Scanpy Wilcoxon test before marker display filters.

    The wrapper would trim by detection frequency, sign and top-N. Its raw
    count layer is also unsuitable for Scanpy's log-scale effect calculation.
    Keep every eligible gene and explicitly normalize these same cells.
    """
    totals = cells.sum(axis=1, keepdims=True)
    x = np.log1p(cells * (1e4 / np.maximum(totals, 1)))
    adata = AnnData(x, var=pd.DataFrame(index=genes))
    adata.obs["condition"] = pd.Categorical(np.repeat(meta.condition.to_numpy(), meta.n_cells))
    sc.tl.rank_genes_groups(
        adata,
        groupby="condition",
        groups=["post"],
        reference="pre",
        method="wilcoxon",
        tie_correct=True,
        use_raw=False,
        n_genes=len(genes),
        corr_method="benjamini-hochberg",
    )
    return sc.get.rank_genes_groups_df(adata, group="post")


def _metrics(table, truth):
    """Score one prespecified gene family. Missing tests never become p=1."""
    if not isinstance(table, pd.DataFrame):
        raise ValueError("Expected a DE table")
    if table.empty:
        table = pd.DataFrame(
            {"names": truth.index, "pvals": np.nan, "pvals_adj": np.nan, "logfoldchanges": np.nan}
        )
    names = pd.Index(table["names"]) if "names" in table else pd.Index([])
    if (
        not names.is_unique
        or names.hasnans
        or not truth.index.is_unique
        or len(names) != len(truth)
        or not names.isin(truth.index).all()
    ):
        raise ValueError("DE genes must match the unique eligible gene universe")
    y = truth.loc[names].to_numpy(dtype=float)
    p = _probabilities(table, "pvals")
    q = _probabilities(table, "pvals_adj")
    tested = np.isfinite(p)
    if not np.array_equal(tested, np.isfinite(q)):
        raise ValueError("pvals and pvals_adj need identical finite support")
    if tested.any() and not np.allclose(
        stats.false_discovery_control(p[tested]), q[tested], rtol=1e-7, atol=1e-12
    ):
        raise ValueError("pvals_adj disagrees with BH on the finite tested family")
    estimate = pd.to_numeric(table["logfoldchanges"], errors="raise").to_numpy(
        float, na_value=np.nan
    )
    if not np.isfinite(y).all() or not np.isfinite(estimate[tested]).all():
        raise ValueError("Tested effects and truth must be finite")
    null = tested & (y == 0)
    alt = tested & (y != 0)
    rejected = tested & (q <= ALPHA)
    raw = int((null & (p <= ALPHA)).sum())
    v = int((rejected & null).sum())
    r = int(rejected.sum())
    n, n0, n1 = int(tested.sum()), int(null.sum()), int((y != 0).sum())
    error = estimate - y

    def correlation(mask):
        if mask.sum() > 1 and np.ptp(y[mask]) > 0 and np.ptp(estimate[mask]) > 0:
            return float(np.corrcoef(y[mask], estimate[mask])[0, 1])
        return np.nan

    reason = "" if n0 else ("no_finite_tested_genes" if not n else "no_tested_null_genes")
    return {
        "status": "non_estimable" if reason else "ok",
        "reason": reason,
        "n_eligible": len(y),
        "n_true_null": len(y) - n1,
        "n_true_alt": n1,
        "n_tested": n,
        "n_tested_null": n0,
        "n_tested_alt": int(alt.sum()),
        "n_non_estimable_genes": len(y) - n,
        "non_estimable_fraction": (len(y) - n) / len(y) if len(y) else np.nan,
        "n_raw_false": raw,
        "n_rejected": r,
        "n_false": v,
        "n_true_positive": r - v,
        "raw_p_type1_error": raw / n0 if n0 else np.nan,
        "bh_rejection_fraction": r / n if n else np.nan,
        "fdp": v / max(r, 1) if n else np.nan,
        "power": (r - v) / n1 if n1 and n else np.nan,
        "log2fc_rmse": np.sqrt(np.mean(error[tested] ** 2)) if n else np.nan,
        "log2fc_pearson": correlation(tested),
        "alt_log2fc_pearson": correlation(alt),
        "alt_log2fc_rmse": np.sqrt(np.mean(error[alt] ** 2)) if alt.any() else np.nan,
        "effect_bias": error[alt].mean() if alt.any() else np.nan,
        "bias_up": error[tested & (y > 0)].mean() if (tested & (y > 0)).any() else np.nan,
        "bias_down": error[tested & (y < 0)].mean() if (tested & (y < 0)).any() else np.nan,
    }


def _summarize(rows, scenario):
    """Average replicates equally. Never silently drop an incomplete fit."""
    b = len(rows)
    valid = int(rows.status.eq("ok").sum())
    complete = b > 0 and valid == b
    result = {
        "status": "estimated" if complete else "incomplete",
        "n_planned": b,
        "n_evaluable": valid,
        "n_failed": int(rows.status.eq("failed").sum()),
        "n_non_estimable": int(rows.status.eq("non_estimable").sum()),
        "mean_runtime_s": rows.runtime_s.mean(),
        "mc_method": "Clopper-Pearson"
        if scenario == "global_null"
        else "replicate t (approximate)",
        "mc_ci_level": 0.95,
        "mc_ci_low": np.nan,
        "mc_ci_high": np.nan,
        "mc_se": np.nan,
    }
    fields = {
        "empirical_fdr": "fdp",
        "mean_raw_p_type1_error": "raw_p_type1_error",
        "mean_bh_rejection_fraction": "bh_rejection_fraction",
        "mean_non_estimable_fraction": "non_estimable_fraction",
        "power": "power",
        "log2fc_rmse": "log2fc_rmse",
        "log2fc_pearson": "log2fc_pearson",
        "alt_log2fc_pearson": "alt_log2fc_pearson",
        "alt_log2fc_rmse": "alt_log2fc_rmse",
        "effect_bias": "effect_bias",
        "bias_up": "bias_up",
        "bias_down": "bias_down",
    }
    for name, field in fields.items():
        result[name] = rows[field].mean(skipna=False) if complete else np.nan
    if complete:
        fdp = rows.fdp
        se = fdp.std(ddof=1) / np.sqrt(b) if b > 1 else np.nan
        result["mc_se"] = se
        result["n_any_bh"] = int(rows.n_rejected.gt(0).sum())
        if scenario == "global_null":
            ci = stats.binomtest(result["n_any_bh"], b).proportion_ci(method="exact")
            result.update(mc_ci_low=ci.low, mc_ci_high=ci.high)
        elif se > 0:
            half = stats.t.ppf(0.975, b - 1) * se
            result.update(
                mc_ci_low=max(0.0, fdp.mean() - half), mc_ci_high=min(1.0, fdp.mean() + half)
            )
    return result


def _replicate(job):
    """Fit all five paths to one draw, retaining errors without changing the seed."""
    scenario, n, rep, seed, n_genes, rscript = job
    counts, meta, truth, cells = _simulate(n, n_genes, scenario, seed)
    digest = hashlib.sha256(cells.tobytes())
    for frame in (meta, counts, truth):
        digest.update(frame.to_csv().encode())
    key = {"scenario_id": f"{scenario}_n{n}", "replicate_id": rep, "seed": seed}
    shared = {
        **key,
        "scenario": scenario,
        "n_patients": n,
        "input_sha256": digest.hexdigest(),
        "n_cells_min": meta.n_cells.min(),
        "n_cells_max": meta.n_cells.max(),
        "library_min": meta.library_size.min(),
        "library_max": meta.library_size.max(),
        "n_eligible": len(truth),
        "n_filtered": n_genes - len(truth),
        "n_true_alt": int(truth.ne(0).sum()),
        "n_true_null": int(truth.eq(0).sum()),
    }
    records, genes = [], []
    for backend in (*PAIRED, REFERENCE):
        start = time.perf_counter()
        row = {**shared, "backend": backend, "role": INVALID if backend == REFERENCE else "PAIRED"}
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            try:
                if backend == REFERENCE:
                    table = _cell_reference(cells, meta, truth.index)
                else:
                    fit = run_pseudobulk_de_from_counts(counts, meta, _config(backend, rscript))
                    table = fit["table"]
                    design = fit["design"]["contrasts"][0]
                    row["design_status"] = design["status"]
                    if (
                        design["n_repeated_units"] != n
                        or design["block_col"] != "patient"
                        or design["experimental_unit_col"] != "patient"
                        or design["contrast"] != "post_vs_pre"
                        or (not table.empty and design["method_used"] != [backend])
                    ):
                        raise ValueError("Unexpected patient pairing, contrast or fitted backend")
                row.update(_metrics(table, truth))
                if scenario == "mixed_alt" and not row["n_true_alt"]:
                    row.update(status="non_estimable", reason="no_eligible_alternatives")
                if table.empty:
                    values = pd.DataFrame(
                        index=truth.index, columns=["pvals", "pvals_adj", "logfoldchanges"]
                    )
                else:
                    values = table.set_index("names").loc[
                        truth.index, ["pvals", "pvals_adj", "logfoldchanges"]
                    ]
                genes.append(
                    values.assign(
                        **key,
                        backend=backend,
                        gene=truth.index,
                        true_log2fc=truth,
                        role=row["role"],
                    )
                )
            except Exception as exc:
                row.update(status="failed", reason=f"{type(exc).__name__}: {exc}")
        # Pandas embeds entire boolean vectors in some FutureWarnings. Keep
        # the full text in a single CSV record and count each warning once per fit.
        details = sorted({f"{w.category.__name__}: {w.message}" for w in caught})
        row["warning_details"] = json.dumps(details, ensure_ascii=False)
        row["warnings"] = " | ".join(sorted({msg.split(". Value '[")[0] for msg in details}))
        row["runtime_s"] = time.perf_counter() - start
        records.append(row)
    return records, genes


def _gate(summary):
    """Apply the nominal point-estimate screen independently to every stratum."""
    over, unconfirmed, incomplete = [], [], []
    for row in summary:
        key = f"{row['scenario_id']}/{row['backend']}"
        if row["status"] != "estimated" or not np.isfinite(row["empirical_fdr"]):
            incomplete.append(key)
        elif row["role"] == INVALID:
            if row["scenario"] == "global_null" and row["empirical_fdr"] <= ALPHA:
                unconfirmed.append(key)
        elif row["empirical_fdr"] > ALPHA:
            over.append(key)
    full = all(
        any(
            row["scenario"] == scenario
            and row["n_patients"] == n
            and row["backend"] == method
            and row["n_planned"] >= minimum
            for row in summary
        )
        for scenario, minimum in (("global_null", 30), ("mixed_alt", 20))
        for n in DEFAULT_PATIENTS
        for method in (*PAIRED, REFERENCE)
    )
    if incomplete or not full:
        status = "INCOMPLETE"
    elif over or unconfirmed:
        status = "NO_GO"
    else:
        status = "PASS"
    return {
        "status": status,
        "paired_above_nominal": over,
        "incomplete": incomplete,
        "null_reference_failure_not_seen": unconfirmed,
        "full_panel": full,
        "rule": "Complete 8/12-pair panel (>=30 null, >=20 mixed per size). Each paired empirical FDR <= 0.05. Invalid reference > 0.05 at both global null sizes.",
        "interpretation": "Point-estimate screen with MC uncertainty. Does not establish population FDR control or authorize M3b.",
    }


def _report(audit):
    def fmt(value):
        return "—" if pd.isna(value) else f"{value:.5f}"

    gate = audit["c1_gate"]
    sim = audit["simulation"]
    lines = [
        "# M1b 配对 Pseudobulk DE 统计基准",
        "",
        f"**Week 3 C1 · {gate['status']}**　执行状态 `{audit['status']}`，`scientific_validation=NOT_EVALUATED`。",
        "",
        "预设判据为每个合格后端在每个场景的经验 FDR 点估计均 ≤ 0.05，两种配对规模的细胞级反例在全零场景均须暴露误用。任一超标或缺失都不能放行 M3b。区间用于呈现模拟精度，未设置容差。",
        "",
        f"每次模拟 {sim['n_genes']} 个基因，患者配对 pre/post。全零每组 {sim['null_replicates']} 次，混合备择每组 {sim['mixed_replicates']} 次。基础种子 {sim['seed']}。总用时 {audit['wall_time_s']:.1f} 秒。",
        "",
        "同一患者同一基因在两次访视共享随机效应，另叠加样本与基因特异的 Gamma 变异、样本和细胞深度差异。每份样本 30–120 个细胞，按负二项分布抽样。混合备择有 5% 上调和 5% 下调，绝对 log2FC 成对均匀取自 0.5–1.5，以 post − pre 为正向。",
        "",
        "所有方法共享细胞、样本和总计数 ≥ 10 的基因。四个合格后端使用相同的样本汇总及患者固定效应。OLS 采用默认 HC3。细胞级 Wilcoxon 反例直接运行 Scanpy，按每细胞一万计数标准化后取 log1p，跳过标记基因展示过滤，忽略患者配对。该行仅示范伪重复。",
        "",
    ]
    paired = [row for row in audit["summary"] if row["role"] != INVALID]
    above = gate["paired_above_nominal"]
    lines += [
        f"合格后端的 {len(paired)} 个组合中，**{len(above)} 个经验 FDR 点估计高于 5%**。表中以粗体标出。所有区间均为逐项 Monte Carlo 区间。",
        "",
    ]
    for row in paired:
        if row["mc_ci_low"] > ALPHA:
            lines += [
                f"- `{row['scenario_id']}` 的 `{row['backend']}` 经验 FDR 为 {row['empirical_fdr']:.2%}，95% 区间为 {row['mc_ci_low']:.2%}–{row['mc_ci_high']:.2%}，下限高于 5%。",
                "",
            ]
    for scenario, label in zip(SCENARIOS, ("全零假设", "混合备择"), strict=True):
        headings = ["配对数", "后端", "有效/计划", "Raw I", "BH 占比", "经验 FDR", "95% MC 区间"]
        headings += (
            ["有拒绝的次数", "RMSE"] if scenario == "global_null" else ["Power", "RMSE", "r"]
        )
        headings += ["不可估计率", "秒/次"]
        lines += [
            f"## {label}",
            "",
            "| " + " | ".join(headings) + " |",
            "|---:|---|" + "---:|" * (len(headings) - 2),
        ]
        for row in audit["summary"]:
            if row["scenario"] != scenario:
                continue
            interval = (
                f"{fmt(row['mc_ci_low'])}–{fmt(row['mc_ci_high'])}"
                if pd.notna(row["mc_ci_low"])
                else "—"
            )
            name = row["backend"] if row["role"] != INVALID else "细胞级 Wilcoxon（无效）"
            fdr = fmt(row["empirical_fdr"])
            if f"{row['scenario_id']}/{row['backend']}" in above:
                fdr = f"**{fdr}**"
            values = [
                str(row["n_patients"]),
                name,
                f"{row['n_evaluable']}/{row['n_planned']}",
                fmt(row["mean_raw_p_type1_error"]),
                fmt(row["mean_bh_rejection_fraction"]),
                fdr,
                interval,
            ]
            if scenario == "global_null":
                values += [str(row.get("n_any_bh", "—")), fmt(row["log2fc_rmse"])]
            else:
                values += [fmt(row[k]) for k in ("power", "log2fc_rmse", "log2fc_pearson")]
            values += [fmt(row["mean_non_estimable_fraction"]), fmt(row["mean_runtime_s"])]
            lines.append("| " + " | ".join(values) + " |")
        lines.append("")
    lines += [
        "## 真差异基因的效应恢复",
        "",
        "按真值选取全部可估计的差异基因，包含未被 BH 拒绝的基因。上调和下调偏差分别计算，避免正负误差抵消。",
        "",
        "| 配对数 | 后端 | log2FC RMSE | Pearson r | 上调偏差 | 下调偏差 |",
        "|---:|---|---:|---:|---:|---:|",
    ]
    for row in audit["summary"]:
        if row["scenario"] == "mixed_alt":
            name = row["backend"] if row["role"] != INVALID else "细胞级 Wilcoxon（无效）"
            values = [str(row["n_patients"]), name]
            values += [
                fmt(row[k])
                for k in ("alt_log2fc_rmse", "alt_log2fc_pearson", "bias_up", "bias_down")
            ]
            lines.append("| " + " | ".join(values) + " |")
    lines.append("")
    lines += [
        "## 统计口径与限制",
        "",
        "- 表中均为独立重复等权均值，比例取 0–1。Raw I 为可检验真零基因中 p ≤ 0.05 的比例。BH 占比为每次所有有限检验中 q ≤ 0.05 的比例。",
        "- 经验 FDR 为每次假发现数 V 除以 max(R, 1) 后的均值。全零时等于至少一次 BH 拒绝的实验比例，给出 Clopper–Pearson 精确区间。混合备择采用重复间 FDP 均值的近似 t 区间，截在 [0,1]，无重复间变异时留空。",
        "- Power 以过滤后所有真差异基因为分母。RMSE 与 Pearson r 使用全部可估计基因，另列真差异基因的 RMSE 和分方向平均偏差（估计减真值）。全零时功效与相关性无定义。效应参照模拟内在表达率，各方法归一化及细胞级近似效应可能与该尺度有差异。",
        "- 不可估计率为过滤后无有限检验的基因比例。失败或整次不可估计则该组主指标留空，逐次原因与警告见 replicates.csv。耗时含后端调用、接口审计和指标计算，不含数据生成。并行时各次用时会重叠。",
        "- 有限次数的模拟不能证明总体 FDR 受控，点估计超标也不能单独证明系统性失准。仅评价该合成设计，未进行独立队列验证或方法排名。",
        "",
    ]
    if audit["warnings"]:
        lines += [
            "## 运行警告",
            "",
            "以下次数按出现该警告的后端调用计数。完整警告保存在 `replicates.csv` 的 `warning_details` 列。",
            "",
        ]
        lines += [f"- {w['backend']} × {w['count']}　{w['message']}" for w in audit["warnings"]]
    return "\n".join(lines) + "\n"


def _sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _versions():
    versions = {"python": sys.version}
    for package in ("numpy", "pandas", "scipy", "statsmodels", "anndata", "scanpy", "pydeseq2"):
        try:
            versions[package] = version(package)
        except PackageNotFoundError:
            versions[package] = None
    return versions


def _sources():
    return {
        key: _sha(ROOT / key)
        for key in (
            str(Path(__file__).resolve().relative_to(ROOT)),
            "validation/analysis/run_pseudobulk_de_type1_error_benchmark.py",
            "src/scLucid/analysis/config.py",
            "src/scLucid/analysis/pseudobulk_counts.py",
            "src/scLucid/analysis/differential_expression/de_core.py",
            "src/scLucid/analysis/differential_expression/_r_runtime.py",
            "src/scLucid/analysis/differential_expression/pseudobulk_de.R",
            "src/scLucid/tools/trajectory/_runtime.py",
            "src/scLucid/tools/trajectory/environment.R",
        )
    }


def _r_identities(rscript):
    identities = {}
    for method in ("edger_qlf", "limma_voom"):
        try:
            identity = pseudobulk_backend_environment(method, rscript=rscript)
            identities[method] = {
                "sha256": hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest(),
                "r_version": identity["r_version"],
                "executable": identity["executable"],
                "packages": {k: v["version"] for k, v in identity["packages"].items()},
            }
        except Exception as exc:
            identities[method] = {"error": f"{type(exc).__name__}: {exc}"}
    return identities


def run(
    output_dir: Path,
    *,
    patients=DEFAULT_PATIENTS,
    n_genes=DEFAULT_GENES,
    null_replicates=50,
    mixed_replicates=30,
    seed=DEFAULT_SEED,
    workers=DEFAULT_WORKERS,
    rscript="Rscript",
):
    """Run the paired benchmark without overwriting prior evidence."""
    for name, value, minimum in (
        ("n_genes", n_genes, 20),
        ("null_replicates", null_replicates, 1),
        ("mixed_replicates", mixed_replicates, 1),
        ("workers", workers, 1),
        ("seed", seed, 0),
    ):
        _integer(value, name, minimum)
    if n_genes % 20 or not patients or len(set(patients)) != len(patients):
        raise ValueError("Use a multiple of 20 genes and distinct patient counts")
    for n in patients:
        _integer(n, "n_patients", 3)
    output_dir = Path(output_dir)
    if output_dir.is_symlink() or (
        output_dir.exists() and (not output_dir.is_dir() or any(output_dir.iterdir()))
    ):
        raise ValueError("Use a new or empty output directory. Existing evidence is immutable.")
    start = time.perf_counter()
    started_at = datetime.now().astimezone().isoformat()
    jobs = []
    for i, scenario in enumerate(SCENARIOS):
        for n in patients:
            for rep in range((null_replicates, mixed_replicates)[i]):
                # Stable across panel sizes and process scheduling.
                sub_seed = int(np.random.SeedSequence([seed, i, n, rep]).generate_state(1)[0])
                jobs.append((scenario, n, rep, sub_seed, n_genes, rscript))
    if len({job[3] for job in jobs}) != len(jobs):
        raise ValueError("Duplicate replicate seed in plan")
    sources = _sources()
    r_identities = _r_identities(rscript)
    output_dir.mkdir(parents=True, exist_ok=True)
    paths = {
        "summary": output_dir / "summary.json",
        "replicates": output_dir / "replicates.csv",
        "report": output_dir / "report.md",
        "genes": output_dir / "gene_results.csv.gz",
    }
    rows, gene_tables = [], []
    pool = (
        ProcessPoolExecutor(max_workers=workers, mp_context=get_context("spawn"))
        if workers > 1
        else None
    )
    try:
        results = (pool.map if pool else map)(_replicate, jobs)
        for j, (block, gene_block) in enumerate(results, 1):
            rows.extend(block)
            gene_tables.extend(gene_block)
            if j % 10 == 0 or j == len(jobs):
                print(
                    f"{j}/{len(jobs)} simulations in {time.perf_counter() - start:.1f} s",
                    flush=True,
                )
    finally:
        if pool:
            pool.shutdown()
    reps = pd.DataFrame(rows)
    reps.to_csv(paths["replicates"], index=False)
    genes = (
        pd.concat(gene_tables, ignore_index=True)
        if gene_tables
        else pd.DataFrame(
            columns=[
                "scenario_id",
                "replicate_id",
                "seed",
                "backend",
                "role",
                "gene",
                "true_log2fc",
                "pvals",
                "pvals_adj",
                "logfoldchanges",
            ]
        )
    )
    genes.to_csv(
        paths["genes"], index=False, compression={"method": "gzip", "mtime": 0, "compresslevel": 3}
    )
    summary = []
    for (sid, scenario, n, backend, role), group in reps.groupby(
        ["scenario_id", "scenario", "n_patients", "backend", "role"], sort=False
    ):
        summary.append(
            {
                "scenario_id": sid,
                "scenario": scenario,
                "n_patients": n,
                "backend": backend,
                "role": role,
                "alpha": ALPHA,
                **_summarize(group, scenario),
            }
        )
    warned = reps[reps.warnings.ne("")].copy()
    warned["message"] = warned.warnings.str.split(" | ", regex=False)
    warning_counts = warned.explode("message").groupby(["backend", "message"]).size()
    gate = _gate(summary)
    stable = (
        sources == _sources()
        and r_identities == _r_identities(rscript)
        and not any("error" in info for info in r_identities.values())
    )
    if not stable:
        gate["status"] = "INCOMPLETE"
        gate["environment_review"] = "Source or R identity changed or could not be verified"
    audit = {
        "schema_version": "paired_pseudobulk_de_benchmark_v1",
        "data_role": "engineering_simulation",
        "scientific_validation": "NOT_EVALUATED",
        "status": "complete" if stable and reps.status.eq("ok").all() else "incomplete",
        "started_at": started_at,
        "wall_time_s": time.perf_counter() - start,
        "workers": workers,
        "simulation": {
            **SIMULATION,
            "patients": patients,
            "n_genes": n_genes,
            "null_replicates": null_replicates,
            "mixed_replicates": mixed_replicates,
            "seed": seed,
            "seed_rule": "SeedSequence([seed, scenario index (0 null, 1 mixed), n_patients, replicate_id]).generate_state(1)[0]",
            "model": "lognormal baseline, patient x gene, specimen and cell depths. Independent specimen x gene Gamma(shape,1/shape). NB(mu,k) with log2 rate offset -beta/2 pre and +beta/2 post.",
        },
        "config": {b: _config(b, rscript).model_dump(mode="json") for b in PAIRED},
        "reference": {
            "backend": REFERENCE,
            "role": INVALID,
            "method": "Scanpy tied Wilcoxon on log1p(CP10K), post vs pre, no patient blocks or marker display filters",
        },
        "metrics": {
            "alpha": ALPHA,
            "family": "one post-pre contrast, BH on finite tested genes, inclusive thresholds",
            "raw_p_type1_error": "true null pvals <= alpha / finite true nulls",
            "bh_rejection_fraction": "pvals_adj <= alpha / all finite tests",
            "empirical_fdr": "equal mean of replicate V/max(R,1), including zeros. Under global null FDP = I(R>0)",
            "mc_interval": "95% exact binomial under global null. Mixed uses replicate t interval clipped to [0,1] when SE > 0. MC SE = sample SD(FDP)/sqrt(B)",
            "power": "BH true positives / eligible alternatives including untestable alternatives",
            "effect": "mean replicate log2FC RMSE and Pearson r over finite tests. alt RMSE and signed bias over tested alternatives, also split by true sign",
            "non_estimable_fraction": "untested eligible genes / eligible genes",
            "missing_replicate_policy": "primary estimates undefined if any planned replicate fails or is non-estimable",
        },
        "summary": summary,
        "c1_gate": gate,
        "source_sha256": sources,
        "r_environment": r_identities,
        "warnings": [
            {"backend": b, "message": msg, "count": count}
            for (b, msg), count in warning_counts.items()
        ],
        "versions": _versions(),
    }
    paths["report"].write_text(_report(audit), encoding="utf-8")
    audit["artifact_sha256"] = {k: _sha(path) for k, path in paths.items() if k != "summary"}
    paths["summary"].write_text(json.dumps(_json_value(audit), indent=2, allow_nan=False) + "\n")
    return paths


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=ROOT
        / "validation_outputs/work"
        / f"m1_paired_de_benchmark_{datetime.now():%Y%m%d}",
    )
    parser.add_argument("--patients", nargs="+", type=int, default=DEFAULT_PATIENTS)
    parser.add_argument("--n-genes", type=int, default=DEFAULT_GENES)
    parser.add_argument("--null-replicates", type=int, default=50)
    parser.add_argument("--mixed-replicates", type=int, default=30)
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED)
    parser.add_argument("--workers", type=int, default=DEFAULT_WORKERS)
    parser.add_argument("--rscript", default="Rscript")
    paths = run(**vars(parser.parse_args()))
    audit = json.loads(paths["summary"].read_text())
    print(f"Execution {audit['status']}, C1 {audit['c1_gate']['status']}, {paths['summary']}")
    return 0 if audit["status"] == "complete" else 1


if __name__ == "__main__":
    raise SystemExit(main())
