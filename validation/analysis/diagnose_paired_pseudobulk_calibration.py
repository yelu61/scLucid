#!/usr/bin/env python3
"""Diagnose, without changing, the frozen M1b five-method calibration panel.

First run the original benchmark with more replicates. The trace command can
run concurrently. The summarize command verifies both sealed runs, their
overlap, and each diagnostic replay against the authoritative gene tables.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "src"), str(ROOT)]

from scLucid.analysis.differential_expression.de_core import _count_model_inputs
from validation.analysis import run_paired_pseudobulk_de_benchmark as bench

KEY = ["scenario_id", "replicate_id", "seed"]
FILES = {"genes": "gene_results.csv.gz", "replicates": "replicates.csv", "report": "report.md"}
ALPHA = bench.ALPHA


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def write_json(path, obj):
    path.write_text(
        json.dumps(bench._json_value(obj), allow_nan=False, indent=2, ensure_ascii=False) + "\n"
    )


def new_dir(path):
    if path.is_symlink() or (path.exists() and (not path.is_dir() or any(path.iterdir()))):
        raise ValueError(f"Expected a new or empty directory: {path}")
    path.mkdir(parents=True, exist_ok=True)


def adjust(p):
    p = np.asarray(p, float)
    finite = np.isfinite(p)
    q = np.full(p.shape, np.nan)
    if finite.any():
        q[finite] = stats.false_discovery_control(p[finite])
    return q


def rates(p, truth):
    p, truth = np.asarray(p), np.asarray(truth)
    finite = np.isfinite(p)
    null, alt = truth == 0, truth != 0
    called = adjust(p) <= ALPHA
    false = int((called & null).sum())
    return {
        "fdp": false / max(int(called.sum()), 1) if finite.any() else np.nan,
        "power": (called & alt).sum() / alt.sum() if alt.any() and finite.any() else np.nan,
        "raw_type1": (p[null & finite] <= ALPHA).mean() if (null & finite).any() else np.nan,
        "n_false": false,
        "n_tested": int(finite.sum()),
    }


def interval(fdp, scenario):
    a = np.asarray(fdp, dtype=float)
    if not len(a) or not np.isfinite(a).all():
        return np.nan, np.nan
    if scenario == "global_null":
        if not np.isin(a, [0, 1]).all():
            raise ValueError("Global-null FDP must be binary")
        c = stats.binomtest(int(a.sum()), len(a)).proportion_ci(method="exact")
        return c.low, c.high
    if len(a) < 2 or np.ptp(a) == 0:
        return np.nan, np.nan
    half = stats.t.ppf(0.975, len(a) - 1) * a.std(ddof=1) / np.sqrt(len(a))
    return max(0.0, a.mean() - half), min(1.0, a.mean() + half)


def paired_ols(counts, meta):
    """Closed-form HC3 and ordinary SE for a balanced fixed-patient design."""
    pairs = meta.pivot(index="patient", columns="condition", values="sample")
    if set(pairs) != {"post", "pre"} or pairs.isna().any().any() or len(counts) != 2 * len(pairs):
        raise ValueError("Requires complete pre/post pairs")
    n = len(pairs)
    x = np.log2(counts.div(counts.sum(axis=1), axis=0) * 1e6 + 0.5)
    differences = x.loc[pairs.post].to_numpy() - x.loc[pairs.pre].to_numpy()
    beta = differences.mean(axis=0)
    se = differences.std(axis=0, ddof=1) / np.sqrt(n)
    hc = se * np.sqrt(2 * n / (n - 1))
    return pd.DataFrame(
        {
            "hc_beta": beta,
            "paired_se": se,
            "hc_se": hc,
            "hc_p": 2 * stats.t.sf(abs(beta / hc), n - 1),
            "paired_p": 2 * stats.t.sf(abs(beta / se), n - 1),
        },
        index=counts.columns,
    )


def native_deseq(counts, meta, *, fit_type="parametric"):
    """Record native PyDESeq2 fit state without modifying optimizer outputs."""
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.default_inference import DefaultInference
    from pydeseq2.ds import DeseqStats

    calls = []

    class Observer(DefaultInference):
        def dispersion_trend_gamma_glm(self, covariates, targets):
            out = super().dispersion_trend_gamma_glm(covariates, targets)
            calls.append((float(out[0][0]), float(out[0][1]), bool(out[2])))
            return out

    m = meta.set_index("sample").loc[counts.index]
    fitted, design, eligible = _count_model_inputs(
        counts, m, "condition", "pre", "post", bench.MIN_COUNTS, "patient", []
    )
    if not fitted.columns.equals(eligible):
        raise ValueError("Zero-only genes outside frozen count threshold")
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        dds = DeseqDataSet(
            counts=fitted,
            metadata=pd.DataFrame(index=design.index),
            design=design,
            inference=Observer(n_cpus=1),
            fit_type=fit_type,
            n_cpus=1,
            quiet=True,
        )
        dds.deseq2()
        if not np.isfinite(dds.uns["prior_disp_var"]):
            raise ValueError("Non-finite dispersion prior")
        s = DeseqStats(
            dds,
            contrast=np.eye(design.shape[1])[-1],
            independent_filter=False,
            quiet=True,
            n_cpus=1,
        )
        s.summary()
    v = dds.var
    g = s.results_df.rename(
        columns={
            "log2FoldChange": "py_beta",
            "stat": "py_z",
            "pvalue": "py_p",
            "lfcSE": "py_se",
            "baseMean": "base_mean",
        }
    )[["py_beta", "py_z", "py_p", "py_se", "base_mean"]].copy()
    # Same finite support as the public M1a table (including Cook filtering).
    failed = v["_LFC_converged"].eq(False) | ~np.isfinite(
        g[["py_beta", "py_z", "py_p", "py_se"]]
    ).all(axis=1)
    g.loc[failed, ["py_beta", "py_z", "py_p", "py_se"]] = np.nan
    finite = g.py_p.notna()
    np.testing.assert_allclose(g.py_beta[finite] / g.py_se[finite], g.py_z[finite], atol=1e-10)
    np.testing.assert_allclose(2 * stats.norm.sf(abs(g.py_z[finite])), g.py_p[finite], atol=1e-14)
    for col in ("genewise_dispersions", "fitted_dispersions", "dispersions"):
        g[col] = v[col]
    last = calls[-1] if calls else (np.nan, np.nan, False)
    actual = dds.uns["disp_function_type"]
    warned = any("Switching to a mean-based dispersion trend" in str(w.message) for w in caught)
    boundary = min(last[:2]) <= 1e-10
    if fit_type == "parametric" and (
        not calls
        or warned != (actual == "mean")
        or (actual == "mean" and not (boundary or not last[2]))
    ):
        raise ValueError("Native trend trace, return flag and warning disagree")
    trace = dict(
        trend=actual,
        trend_calls=len(calls),
        last_a0=last[0],
        last_a1=last[1],
        optimizer_ok=last[2],
        boundary=bool(boundary),
        trend_path=json.dumps(calls),
        prior_disp_var=dds.uns["prior_disp_var"],
        dispersion_outliers=int(v["_outlier_genes"].sum()),
        cooks_filtered=int(v["_pvalue_cooks_outlier"].sum()),
        lfc_failed=int(v["_LFC_converged"].eq(False).sum()),
        map_flag_false=int(v["_MAP_converged"].eq(False).sum()),
        genewise_flag_false=int(v["_genewise_converged"].eq(False).sum()),
    )
    return trace, g


def _one(job):
    scenario, n, rep, seed, n_genes = job
    counts, meta, truth, cells = bench._simulate(n, n_genes, scenario, seed)
    h = hashlib.sha256(cells.tobytes())
    for f in (meta, counts, truth):
        h.update(f.to_csv().encode())
    key = dict(scenario_id=f"{scenario}_n{n}", replicate_id=rep, seed=seed)
    info, genes = native_deseq(counts, meta)
    genes = genes.join(paired_ols(counts, meta))
    genes["true_log2fc"] = truth
    if info["trend"] == "parametric":
        # Only here do the naturally fitted and forced-mean trends differ.
        _, other = native_deseq(counts, meta, fit_type="mean")
        genes["explicit_mean_p"] = other.py_p
    else:
        genes["explicit_mean_p"] = np.nan
    genes["t_ref_p"] = 2 * stats.t.sf(abs(genes.py_z), n - 1)
    trace = dict(**key, scenario=scenario, n_patients=n, input_sha256=h.hexdigest(), **info)
    for name, col in (
        ("wald", "py_p"),
        ("wald_t", "t_ref_p"),
        ("paired_t", "paired_p"),
        ("hc3", "hc_p"),
        ("explicit_mean", "explicit_mean_p"),
    ):
        trace.update({f"{name}_{k}": v for k, v in rates(genes[col], truth).items()})
    # Summaries are computed within a replicate before equal-weight averaging.
    null = genes.loc[truth.eq(0) & genes.py_p.notna()]
    if null.empty:
        raise ValueError("No testable null genes")
    false = null.index.isin(genes.index[adjust(genes.py_p) <= ALPHA])
    trace.update(
        null_z_mean=null.py_z.mean(),
        null_z2=(null.py_z**2).mean(),
        null_error2=(null.py_beta**2).mean(),
        null_se2=(null.py_se**2).mean(),
        null_cover95=(null.py_z.abs() <= stats.norm.ppf(0.975)).mean(),
        null_extreme_count=int((null.py_p <= ALPHA / genes.py_p.count()).sum()),
        null_extreme_expected=len(null) * ALPHA / genes.py_p.count(),
        null_q_rejections=int(false.sum()),
        median_genewise=genes.genewise_dispersions.median(),
        median_trend=genes.fitted_dispersions.median(),
        median_final=genes.dispersions.median(),
        hc3_se_ratio=(genes.hc_se / genes.paired_se).median(),
    )
    genes["gene"] = genes.index
    return trace, genes.assign(**key)


def run_trace(root, workers):
    plan = json.loads((root / "diagnostic_plan.json").read_text())
    opts = plan["expanded"]
    old = ROOT / plan["baseline"]
    if sha(old / "summary.json") != plan["baseline_summary_sha256"]:
        raise ValueError("Frozen baseline changed")
    target = root / "traces"
    new_dir(target)
    tasks = []
    for i, scenario in enumerate(bench.SCENARIOS):
        for n in opts["patients"]:
            for rep in range(opts[("null_replicates", "mixed_replicates")[i]]):
                seed = int(np.random.SeedSequence([opts["seed"], i, n, rep]).generate_state(1)[0])
                tasks.append((scenario, n, rep, seed, opts["n_genes"]))
    rows, tables = [], []
    with ProcessPoolExecutor(max_workers=workers, mp_context=get_context("spawn")) as pool:
        for i, (row, table) in enumerate(pool.map(_one, tasks, chunksize=4), 1):
            rows.append(row)
            tables.append(table)
            if i % 100 == 0:
                print(f"Native diagnostic replays {i}/{len(tasks)}", flush=True)
    pd.DataFrame(rows).to_csv(target / "trace_replicates.csv", index=False)
    pd.concat(tables, ignore_index=True).to_csv(
        target / "trace_genes.csv.gz",
        index=False,
        compression={"method": "gzip", "mtime": 0, "compresslevel": 3},
    )
    from pydeseq2 import dds, default_inference, ds, utils

    write_json(
        target / "manifest.json",
        {
            "plan_sha256": sha(root / "diagnostic_plan.json"),
            "n_replays": len(rows),
            "installed_source_sha256": {
                m.__name__: sha(m.__file__) for m in (dds, ds, utils, default_inference)
            },
            "files": {p.name: sha(p) for p in sorted(target.iterdir())},
        },
    )


def _sealed(folder):
    a = json.loads((folder / "summary.json").read_text())
    for k, filename in FILES.items():
        if sha(folder / filename) != a["artifact_sha256"][k]:
            raise ValueError(f"Sealed file changed: {folder / filename}")
    if a["scientific_validation"] != "NOT_EVALUATED":
        raise ValueError("Unexpected scientific_validation")
    return a


def _read(p):
    return pd.read_csv(p, float_precision="round_trip")


def _compare_rows(first, second, key, cols):
    if first.duplicated(key).any() or second.duplicated(key).any():
        raise ValueError(f"Duplicate records for {key}")
    a = first.set_index(key)[cols].sort_index()
    b = second.set_index(key)[cols].reindex(a.index)
    pd.testing.assert_frame_equal(a, b, check_exact=True, check_dtype=False)
    if not a.index.isin(second.set_index(key).index).all():
        raise ValueError("Missing advertised baseline records")


def _verify(plan, old, new, traces, trace_g):
    before, after = _sealed(old), _sealed(new)
    if sha(old / "summary.json") != plan["baseline_summary_sha256"]:
        raise ValueError("Baseline summary hash changed")
    for k in ("config", "source_sha256", "r_environment", "metrics", "reference", "versions"):
        if before[k] != after[k]:
            raise ValueError(f"Frozen benchmark identity changed: {k}")
    old_sim, new_sim = before["simulation"], after["simulation"]
    bkeys = {"null_replicates", "mixed_replicates"}
    if {k: v for k, v in old_sim.items() if k not in bkeys} != {
        k: v for k, v in new_sim.items() if k not in bkeys
    }:
        raise ValueError("Generator or seeds changed")
    if (
        any(new_sim[k] != v for k, v in plan["expanded"].items() if k != "alpha")
        or after["metrics"]["alpha"] != plan["expanded"]["alpha"]
    ):
        raise ValueError("Expanded run differs from locked plan")
    for path, digest in after["source_sha256"].items():
        if sha(ROOT / path) != digest:
            raise ValueError(f"Frozen source changed: {path}")
    orig, rep = [_read(d / "replicates.csv") for d in (old, new)]
    og, ng = [_read(d / "gene_results.csv.gz") for d in (old, new)]
    repkey = [*KEY, "backend"]
    genekey = [*repkey, "gene"]
    _compare_rows(
        orig,
        rep,
        repkey,
        list(orig.columns.difference([*repkey, "runtime_s", "warnings", "warning_details"])),
    )
    _compare_rows(og, ng, genekey, ["true_log2fc", "pvals", "pvals_adj", "logfoldchanges", "role"])
    old_seeds = set(orig.seed)
    rep["phase"] = np.where(rep.seed.isin(old_seeds), "original", "new_only")
    joined = rep[rep.backend == "deseq2"].merge(
        traces,
        on=KEY,
        how="outer",
        indicator=True,
        validate="one_to_one",
        suffixes=("_official", ""),
    )
    if not (
        joined._merge.eq("both").all()
        and joined.input_sha256.eq(joined.input_sha256_official).all()
    ):
        raise ValueError("Diagnostic replay does not cover exactly the same inputs")
    if (
        not joined.warnings.fillna("")
        .str.contains("Switching to a mean-based dispersion")
        .eq(joined.trend.eq("mean"))
        .all()
    ):
        raise ValueError("Recorded trend differs from official warnings")
    required_draws = (new_sim["null_replicates"] + new_sim["mixed_replicates"]) * len(
        new_sim["patients"]
    )
    if (
        after["status"] != "complete"
        or not rep.status.eq("ok").all()
        or len(joined) != required_draws
        or len(rep) != required_draws * 5
        or not rep.groupby("seed").backend.nunique().eq(5).all()
    ):
        raise ValueError("Incomplete primary run. No successes-only diagnostic pooled estimates.")
    if trace_g.duplicated([*KEY, "gene"]).any():
        raise ValueError("Duplicate replay gene")
    # All public p/q/effect/truth rows for both methods, including every NaN.
    joined_genes = 0
    for method, prefix in [("deseq2", "py"), ("linear_model_logcpm", "hc")]:
        frame = ng.loc[ng.backend.eq(method)].merge(
            trace_g,
            on=[*KEY, "gene"],
            how="outer",
            indicator=True,
            validate="one_to_one",
            suffixes=("_official", ""),
        )
        if not frame._merge.eq("both").all():
            raise ValueError("Gene universe drift")
        np.testing.assert_array_equal(frame.true_log2fc, frame.true_log2fc_official)
        np.testing.assert_allclose(
            frame[f"{prefix}_beta"], frame.logfoldchanges, rtol=1e-8, atol=1e-11, equal_nan=True
        )
        np.testing.assert_allclose(
            frame[f"{prefix}_p"], frame.pvals, rtol=1e-8, atol=1e-12, equal_nan=True
        )
        for _, block in frame.groupby(KEY, sort=False):
            raw = block[f"{prefix}_p"]
            q = adjust(raw)
            np.testing.assert_allclose(q, block.pvals_adj, atol=1e-11, rtol=1e-8, equal_nan=True)
            np.testing.assert_array_equal(q <= ALPHA, block.pvals_adj <= ALPHA)
        joined_genes += len(frame)
    for col, official in [("fdp", "fdp"), ("power", "power"), ("raw_type1", "raw_p_type1_error")]:
        np.testing.assert_allclose(
            joined[f"wald_{col}"], joined[official], atol=1e-12, equal_nan=True
        )
    # Independently check the empirical FDR fractions in all five paths.
    np.testing.assert_allclose(rep.n_false / rep.n_rejected.clip(lower=1), rep.fdp)
    for a in after["summary"]:
        sub = rep[(rep.scenario_id == a["scenario_id"]) & (rep.backend == a["backend"])]
        np.testing.assert_allclose(sub.fdp.mean(), a["empirical_fdr"])
    return (
        before,
        after,
        rep,
        joined,
        dict(
            overlap_replicate_rows=len(orig),
            overlap_gene_rows=len(og),
            replay_draws=len(joined),
            replay_gene_rows=joined_genes,
            all_backend_calls=len(rep),
            verified_input_hashes_and_finite_support=True,
        ),
    )


def _summaries(rep, traced):
    panels, methods, trends, moments = [], [], [], []
    for phase in ("all", "new_only", "original"):
        subset = rep if phase == "all" else rep[rep.phase.eq(phase)]
        for (sid, scenario, n, b), s in subset.groupby(
            ["scenario_id", "scenario", "n_patients", "backend"], sort=False
        ):
            low, high = interval(s.fdp, scenario)
            panels.append(
                dict(
                    phase=phase,
                    scenario_id=sid,
                    scenario=scenario,
                    n_patients=n,
                    backend=b,
                    B=len(s),
                    empirical_fdr=s.fdp.mean(),
                    mc_low=low,
                    mc_high=high,
                    mc_se=s.fdp.sem(),
                    raw_type1=s.raw_p_type1_error.mean(),
                    power=s.power.mean(skipna=False),
                    any_bh=int(s.n_rejected.gt(0).sum()),
                    n_non_estimable_genes=int(s.n_non_estimable_genes.sum()),
                )
            )
        ss = traced if phase == "all" else traced[traced.phase.eq(phase)]
        for (sid, scenario, n), s in ss.groupby(
            ["scenario_id", "scenario", "n_patients"], sort=False
        ):
            common = dict(phase=phase, scenario_id=sid, scenario=scenario, n_patients=n)
            for m in ["wald", "wald_t", "hc3", "paired_t"]:
                forcol = s[f"{m}_fdp"]
                lo, hi = interval(forcol, scenario)
                methods.append(
                    dict(
                        **common,
                        method=m,
                        B=len(s),
                        empirical_fdr=forcol.mean(skipna=False),
                        mc_low=lo,
                        mc_high=hi,
                        raw_type1=s[f"{m}_raw_type1"].mean(skipna=False),
                        power=s[f"{m}_power"].mean(skipna=False),
                    )
                )
            for trend, grp in s.groupby("trend"):
                lo, hi = interval(grp.wald_fdp, scenario)
                delta = grp.explicit_mean_fdp - grp.wald_fdp
                trends.append(
                    dict(
                        **common,
                        trend=trend,
                        B=len(grp),
                        fdp=grp.wald_fdp.mean(),
                        mc_low=lo,
                        mc_high=hi,
                        forced_mean_fdp=grp.explicit_mean_fdp.mean(skipna=False),
                        forced_mean_minus_native=delta.mean(skipna=False),
                        paired_mc_se=delta.sem() if len(grp) > 1 else np.nan,
                        raw_type1=grp.wald_raw_type1.mean(),
                        forced_mean_raw_type1=grp.explicit_mean_raw_type1.mean(skipna=False),
                        boundary_a0=int(grp.last_a0.le(1e-10).sum()),
                        boundary_a1=int(grp.last_a1.le(1e-10).sum()),
                        optimizer_failed=int((~grp.optimizer_ok).sum()),
                    )
                )
            moments.append(
                dict(
                    **common,
                    B=len(s),
                    mean_trend=int(s.trend.eq("mean").sum()),
                    optimizer_failed=int((~s.optimizer_ok).sum()),
                    boundary=int(s.boundary.sum()),
                    a0_boundary=int(s.last_a0.le(1e-10).sum()),
                    a1_boundary=int(s.last_a1.le(1e-10).sum()),
                    median_gene_disp=s.median_genewise.median(),
                    median_fitted_disp=s.median_trend.median(),
                    median_final_disp=s.median_final.median(),
                    genewise_flag_false=int(s.genewise_flag_false.sum()),
                    map_flag_false=int(s.map_flag_false.sum()),
                    lfc_failed=int(s.lfc_failed.sum()),
                    cooks_filtered=int(s.cooks_filtered.sum()),
                    null_z_mean=s.null_z_mean.mean(),
                    null_z_rms=np.sqrt(s.null_z2.mean()),
                    null_rmse_over_rms_se=np.sqrt(s.null_error2.mean() / s.null_se2.mean()),
                    null_coverage95=s.null_cover95.mean(),
                    extreme_observed=int(s.null_extreme_count.sum()),
                    extreme_expected=s.null_extreme_expected.sum(),
                    observed_expected=s.null_extreme_count.sum() / s.null_extreme_expected.sum(),
                    hc3_over_ordinary=s.hc3_se_ratio.median(),
                )
            )
    return tuple(pd.DataFrame(rows) for rows in (panels, methods, trends, moments))


def by_abundance(genes):
    """Quartiles of abundance within each draw, BH always across all its finite genes."""
    rows = []
    for key, g in genes.groupby(KEY, sort=False):
        quartiles = pd.qcut(g.base_mean.rank(method="first"), 4, labels=[1, 2, 3, 4])
        hits = adjust(g.py_p) <= ALPHA
        for q in (1, 2, 3, 4):
            select = g.true_log2fc.eq(0) & g.py_p.notna() & quartiles.eq(q)
            z = g.loc[select]
            rows.append(
                dict(
                    scenario_id=key[0],
                    replicate_id=key[1],
                    seed=key[2],
                    quartile=q,
                    base_mean_median=z.base_mean.median(),
                    n_null=len(z),
                    n_false=int(hits[select].sum()),
                    raw_type1=z.py_p.le(ALPHA).mean(),
                    wald_z2=(z.py_z**2).mean(),
                    median_final_disp=z.dispersions.median(),
                )
            )
    return (
        pd.DataFrame(rows)
        .groupby(["scenario_id", "quartile"], as_index=False)
        .agg(
            n_replicates=("seed", "size"),
            null_tests=("n_null", "sum"),
            false_BH_calls=("n_false", "sum"),
            raw_type1=("raw_type1", "mean"),
            wald_mean_z2=("wald_z2", "mean"),
            typical_base_mean=("base_mean_median", "median"),
            typical_dispersion=("median_final_disp", "median"),
        )
    )


def coverage_by_truth(genes, draws):
    """Equal-weight replicate coverage of the true log2FC on each fixed support."""
    tags = draws[[*KEY, "phase", "n_patients"]]
    g = genes.merge(tags, on=KEY, validate="many_to_one", how="left")
    if g.phase.isna().any():
        raise ValueError("Missing replicate membership for interval coverage")
    t = stats.t.ppf(0.975, g.n_patients - 1)
    g["truth_class"] = np.where(g.true_log2fc.eq(0), "null", "alternative")
    frames = []
    for method, beta, se, p, critical in (
        ("hc3", g.hc_beta, g.hc_se, g.hc_p, t),
        ("paired_t", g.hc_beta, g.paired_se, g.paired_p, t),
        ("wald", g.py_beta, g.py_se, g.py_p, stats.norm.ppf(0.975)),
        ("wald_t", g.py_beta, g.py_se, g.t_ref_p, t),
    ):
        valid = np.isfinite(beta) & np.isfinite(se) & np.isfinite(p) & np.isfinite(g.true_log2fc)
        covered = ((beta - g.true_log2fc).abs() <= critical * se).where(valid)
        by_draw = (
            g.assign(covered=covered)
            .groupby([*KEY, "phase", "truth_class"], as_index=False)
            .agg(coverage=("covered", "mean"), n_finite=("covered", "count"))
        )
        for phase in ("all", "new_only", "original"):
            part = by_draw if phase == "all" else by_draw[by_draw.phase.eq(phase)]
            grouped = part.groupby(["scenario_id", "truth_class"], as_index=False)
            frames.append(
                grouped.agg(
                    B=("coverage", "size"),
                    evaluable=("coverage", "count"),
                    n_gene_intervals=("n_finite", "sum"),
                    coverage95=("coverage", lambda x: x.mean(skipna=False)),
                ).assign(phase=phase, method=method)
            )
    return pd.concat(frames, ignore_index=True)


def _plot(path, panel):
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MultipleLocator, PercentFormatter

    names = ["OLS-HC3", "PyDESeq2", "edgeR-QLF", "limma-voom"]
    fig, axes = plt.subplots(2, 2, figsize=(8.6, 4.8), sharex=True, layout="constrained")
    paired = panel[panel.phase.eq("all") & panel.backend.isin(bench.PAIRED)]
    high = np.ceil(max(ALPHA, paired.mc_high.max(), paired.empirical_fdr.max()) * 100) / 100
    for row, scenario in enumerate(bench.SCENARIOS):
        for col, n in enumerate((8, 12)):
            ax = axes[row, col]
            s = panel[
                (panel.phase == "all") & (panel.scenario == scenario) & (panel.n_patients == n)
            ].set_index("backend")
            for y, m in enumerate(bench.PAIRED):
                v = s.loc[m]
                ax.plot([v.mc_low, v.mc_high], [y, y], color="#476481", linewidth=1.5)
                ax.scatter(
                    v.empirical_fdr,
                    y,
                    s=30,
                    color="#a43e20" if v.empirical_fdr > ALPHA else "#234f75",
                    zorder=3,
                )
            ax.axvline(ALPHA, color="#333333", linestyle="--", linewidth=0.9)
            ax.set_yticks(range(4), names if not col else [])
            ax.set_ylim(3.6, -0.7)
            ax.xaxis.set_major_locator(MultipleLocator(0.05))
            ax.xaxis.set_major_formatter(PercentFormatter(1, decimals=0))
            ax.set_title(
                f"{'Global null' if not row else 'Mixed alternative'}  ·  {n} pairs", fontsize=10
            )
            ax.spines[["top", "right"]].set_visible(False)
            if row:
                ax.set_xlabel("Empirical FDR")
    axes[0, 0].set_xlim(-0.005, high + 0.005)
    fig.suptitle(
        "Paired backends at fixed BH 5%   |   pointwise 95% Monte Carlo intervals", fontsize=12
    )
    fig.savefig(path / "calibration_fdr.svg")
    fig.savefig(path / "calibration_fdr.png", dpi=180)
    plt.close(fig)


def _report(folder, after, ver, panels, methods, trends, moments, coverage):
    def pct(x):
        return f"{x:.2%}" if np.isfinite(x) else "—"

    def band(x):
        return f"{pct(x.mc_low)}–{pct(x.mc_high)}" if np.isfinite(x.mc_low) else "—"

    all_m = moments[moments.phase.eq("all")]
    all_d = methods[methods.phase.eq("all")]
    natural = trends[(trends.phase == "all") & (trends.trend == "parametric")]
    gate = after["c1_gate"]
    w12 = panels[panels.backend.eq("deseq2") & panels.scenario_id.eq("global_null_n12")].set_index(
        "phase"
    )
    tail = all_m.set_index("scenario_id").loc["global_null_n12"]
    lines = [
        "# M1b 扩展校准诊断",
        "",
        f"**C1 {gate['status']}。** 16 个合格后端与场景组合中，{len(gate['paired_above_nominal'])} 个点估计高于 5%。本次只运行合成数据。M3a 暂停，M3b 保持封锁，`scientific_validation=NOT_EVALUATED`。",
        "",
        "每种配对规模累计 300 次全零、150 次混合备择，保留原来的 50 和 30 次。新增部分为每种规模 250 和 120 次。基因数 300、10% 平衡方向的备择、过离散发生模型、基础种子 20261210、计数过滤、四个后端、细胞级反例、BH 0.05 和门禁判据均未改变。",
        "",
        f"原始 {ver['overlap_replicate_rows']} 次调用及 {ver['overlap_gene_rows']:,} 条逐基因结果精确重放。{ver['replay_draws']} 个诊断输入哈希通过核对，PyDESeq2 和 OLS-HC3 共 {ver['replay_gene_rows']:,} 条逐基因结果与正式接口对照。未将原重复与累计结果视为两次独立验证。",
        "",
        f"12 对全零场景直接检验一次无真实信号的实验会不会产生假发现。PyDESeq2 在新增 {w12.loc['new_only', 'B']} 次中有 {w12.loc['new_only', 'any_bh']} 次至少报告一个基因，FDR 为 {pct(w12.loc['new_only', 'empirical_fdr'])}（95% MC 区间 {band(w12.loc['new_only'])}）。累计原始 p 的 I 类错误率为 {pct(w12.loc['all', 'raw_type1'])}，但落入 BH 首个临界值的真零 p 值有 {int(tail.extreme_observed)} 个，均匀零假设下预期 {tail.extreme_expected:.1f} 个。整体原始错误率与检验尾部应分别审阅。",
        "",
        "## 合格后端的累计结果",
        "",
        "| 场景 | 患者对数 | 后端 | 重复数 | 原始 p 的 I 类错误率 | 经验 FDR | 95% MC 区间 | 功效 |",
        "|---|---:|---|---:|---:|---:|---|---:|",
    ]
    for x in panels[(panels.phase == "all") & panels.backend.isin(bench.PAIRED)].itertuples():
        lines.append(
            f"| {x.scenario} | {x.n_patients} | {x.backend} | {x.B} | {pct(x.raw_type1)} | {pct(x.empirical_fdr)} | {band(x)} | {pct(x.power)} |"
        )
    lines += [
        "",
        "### 原始结果与新增模拟的独立部分",
        "",
        "| PyDESeq2 场景 | 原始 FDR | 新增 FDR | 新增 95% MC 区间 | 累计 FDR | 累计 95% MC 区间 |",
        "|---|---:|---:|---|---:|---|",
    ]
    for sid, block in panels[panels.backend.eq("deseq2")].groupby("scenario_id", sort=False):
        src = block.set_index("phase")
        orig, new, combined = (src.loc[k] for k in ("original", "new_only", "all"))
        lines.append(
            f"| {sid} | {pct(orig.empirical_fdr)} | {pct(new.empirical_fdr)} | {band(new)} | {pct(combined.empirical_fdr)} | {band(combined)} |"
        )
    lines += [
        "",
        "![配对后端的经验 FDR 及 Monte Carlo 区间](calibration_fdr.svg)",
        "",
        "全零时 FDP 是是否出现 BH 拒绝的指示变量，区间为精确二项区间。混合备择以独立重复的 FDP 等权均值为估计，使用逐重复近似 t 区间。所有区间均为逐项区间。fdr_panels.csv 同时列出原样本、新增样本和累计样本的结果及细胞级误用反例。",
        "",
        "## PyDESeq2 的趋势和 Wald 检验",
        "",
        "| 场景 | 均值趋势/全部 | 优化器报告失败 | 斜率 a1 在边界 | 基因级 / 趋势 / 最终离散度中位数¹ | 真零 z 的 RMS | 真零 RMSE/RMS(SE) | 真零 95% 覆盖 | 极小 p 计数/均匀预期² |",
        "|---|---:|---:|---:|---|---:|---:|---:|---:|",
    ]
    for x in all_m.itertuples():
        lines.append(
            f"| {x.scenario_id} | {x.mean_trend}/{x.B} | {x.optimizer_failed} | {x.a1_boundary} | {x.median_gene_disp:.3f} / {x.median_fitted_disp:.3f} / {x.median_final_disp:.3f} | {x.null_z_rms:.3f} | {x.null_rmse_over_rms_se:.3f} | {pct(x.null_coverage95)} | {x.extreme_observed}/{x.extreme_expected:.2f} |"
        )
    lines += [
        "",
        "¹ 先取每次模拟内的基因中位数，再取重复间中位数。若固定患者效应、样本与细胞深度，并对样本 Gamma 乘子和细胞负二项抽样取方差，汇总计数 Y 满足 Var(Y)=E(Y)+φ·E(Y)²，其中 φ=0.1+(1.1/1.5)·Σdᵢ²/(Σdᵢ)²，dᵢ 为该标本各细胞的深度因子。φ 随标本变动，在给定标本内不依赖基因表达均值。因此参数趋势的逆均值项缺乏真实正斜率是一个合理解释。归一化和实际拟合还带来额外变异，0.1 本身并非各基因的真实汇总离散度。",
        "",
        "² 统计 p ≤ 0.05/m 的真零基因数，m 为该后端当次可检验基因数。这是 BH 首个临界值处的尾部诊断，预期为各次 0.05 × m₀/m 之和。没有增加筛选阈值。",
        "",
        f"实际记录到 {int(all_m.mean_trend.sum())} 次均值趋势、{int(all_m.a0_boundary.sum())} 次截距抵达边界、{int(all_m.a1_boundary.sum())} 次斜率抵达边界，优化器返回失败 {int(all_m.optimizer_failed.sum())} 次。记录来自原生 Gamma GLM 返回值。两种触发条件可以同时发生。LFC 未收敛标志共 {int(all_m.lfc_failed.sum())} 个基因实例，Cook 过滤 {int(all_m.cooks_filtered.sum())} 个。",
        "",
        "Wald 默认双侧 p 由标准正态尾概率计算。重算的 log2FC/SE 与原生统计量一致。RMS(z) 和 RMSE/RMS(SE) 描述整体尺度，极小 p 计数描述更影响 BH 的尾部。各组的趋势选择依赖数据，对选中不同趋势的运行直接分组，无法识别该选择的因果作用。",
        "",
        "| 场景 | 原生参数趋势次数 | 原生 FDR | 同计数强制均值 FDR | 配对差及 MC SE |",
        "|---|---:|---:|---:|---|",
    ]
    for x in natural.itertuples():
        lines.append(
            f"| {x.scenario_id} | {x.B} | {pct(x.fdp)} | {pct(x.forced_mean_fdp)} | {pct(x.forced_mean_minus_native)}，SE {pct(x.paired_mc_se)} |"
        )
    missing = set(all_m.scenario_id) - set(natural.scenario_id)
    if missing:
        lines.append(
            "\n以下场景未出现自然参数趋势，因而没有这项配对比较数据。"
            + "、".join(sorted(missing))
            + "。"
        )
    lines += [
        "",
        "## 标准误与参考分布的单因素诊断",
        "",
        "完整的 n 对患者、每人各一次 pre/post、无其他协变量时，患者固定效应 OLS 的条件系数等于配对差均值。设计秩为 n+1，每个观测的杠杆值 h=(n+1)/(2n)。若配对差的样本标准差为 s，则普通 SE=s/√n，HC3 SE=普通 SE/√(1−h)。两者均使用 n−1 个残差自由度。该恒等式不涵盖缺失配对或新增协变量的设计。",
        "",
        "| 场景 | HC3 SE/普通 SE | HC3 FDR / Power | 普通配对 t FDR / Power | Wald z FDR / Power | 同一 Wald 统计量取 t 参照的 FDR / Power |",
        "|---|---:|---|---|---|---|",
    ]
    for x in all_m.itertuples():
        s = all_d[all_d.scenario_id.eq(x.scenario_id)].set_index("method")
        cells = [
            f"{pct(s.loc[k, 'empirical_fdr'])} / {pct(s.loc[k, 'power'])}"
            for k in ["hc3", "paired_t", "wald", "wald_t"]
        ]
        lines.append(
            "| " + " | ".join([x.scenario_id, f"{x.hc3_over_ordinary:.4f}", *cells]) + " |"
        )
    lines += [
        "",
        "普通配对 t 与 HC3 共享相同效应值，仅更换标准误。Wald 的 t 参照保持原拟合、SE、Wald 统计量不变，仅改用 t_(n−1) 尾概率。普通配对 t、强制均值与 Wald 的 t 参照均为诊断对照。正式门禁仍使用原后端。历史 GSE236581 OLS 使用普通标准误，原 M1b 固定的是 HC3。",
        "",
        "### 真值落入名义 95% 效应区间的比例",
        "",
        "| 场景 | 基因真值 | HC3 | 普通配对 t | Wald z | 同一 Wald 统计量取 t 参照 |",
        "|---|---|---:|---:|---:|---:|",
    ]
    cov = coverage[coverage.phase.eq("all")].pivot(
        index=["scenario_id", "truth_class"], columns="method", values="coverage95"
    )
    for (sid, truth), vals in cov.iterrows():
        row = [sid, "真零" if truth == "null" else "真差异"]
        lines.append(
            "| "
            + " | ".join(row + [pct(vals[k]) for k in ("hc3", "paired_t", "wald", "wald_t")])
            + " |"
        )
    lines += [
        "",
        "各次模拟内按已知真值和有限检验计算覆盖，再对独立重复等权平均。表中的 95% 指单个基因的名义区间覆盖率。图中的 95% 指经验 FDR 的 Monte Carlo 区间。",
        "",
        "## 决策与可追溯性",
        "",
        "本轮不修改推断后端。区间跨越 5% 时，模拟精度暂不能区分该组合与标称水平。极小 p 的偏多可以与接近标称的整体区间覆盖同时存在，不能由整体覆盖推出 BH 控制。标准误归一化后的尾部、离散度收缩及库容估计仍需分开检验。任何候选修复需独立登记并保留原基线，不以这里的 t 参照或其他对照替代正式门禁。",
        "",
        "完整五路径结果见 ../expanded/summary.json。诊断输入和输出哈希见 verification.json。逐次拟合记录、逐基因标准误及离散度见 ../traces/。方法分组、诊断对照和表达量四分位汇总均保存为本目录 CSV。",
        "",
        "## 独立重放",
        "",
        "在仓库根目录激活同一 Python 环境，将 `NEW` 指向新的运行目录，复制本次 diagnostic_plan.json 后执行以下命令。正式摘要与诊断脚本分别拒绝覆盖已有运行。",
        "",
        "```bash",
        'python validation/analysis/run_paired_pseudobulk_de_benchmark.py --rscript /usr/local/bin/Rscript --patients 8 12 --n-genes 300 --seed 20261210 --null-replicates 300 --mixed-replicates 150 --workers 6 --output-dir "$NEW/expanded"',
        'python validation/analysis/diagnose_paired_pseudobulk_calibration.py trace --root "$NEW" --workers 4',
        'python validation/analysis/diagnose_paired_pseudobulk_calibration.py summarize --root "$NEW"',
        "```",
        "",
    ]
    (folder / "calibration_diagnosis.md").write_text("\n".join(lines))


def summarize(root):
    plan = json.loads((root / "diagnostic_plan.json").read_text())
    old, new, tr = ROOT / plan["baseline"], root / "expanded", root / "traces"
    manifest = json.loads((tr / "manifest.json").read_text())
    if manifest["plan_sha256"] != sha(root / "diagnostic_plan.json") or any(
        sha(tr / k) != v for k, v in manifest["files"].items()
    ):
        raise ValueError("Trace files or plan changed after recording")
    t, genes = _read(tr / "trace_replicates.csv"), _read(tr / "trace_genes.csv.gz")
    before, after, rep, joined, verified = _verify(plan, old, new, t, genes)
    p, d, h, m = _summaries(rep, joined)
    quartiles = by_abundance(genes)
    coverage = coverage_by_truth(genes, joined)
    dest = root / "audit"
    new_dir(dest)
    for name, frame in [
        ("fdr_panels", p),
        ("reference_distributions", d),
        ("dispersion_trends", h),
        ("wald_and_leverage", m),
        ("wald_abundance_quartiles", quartiles),
        ("interval_coverage", coverage),
    ]:
        frame.to_csv(dest / (name + ".csv"), index=False)
    _plot(dest, p)
    _report(dest, after, verified, p, d, h, m, coverage)
    write_json(
        dest / "verification.json",
        {
            "status": "VERIFIED",
            "scientific_validation": "NOT_EVALUATED",
            "m3a": "DEFERRED",
            "m3b": "BLOCKED",
            "original_c1": before["c1_gate"],
            "expanded_c1": after["c1_gate"],
            **verified,
            "original_summary_sha256": sha(old / "summary.json"),
            "expanded_summary_sha256": sha(new / "summary.json"),
            "diagnostic_plan_sha256": sha(root / "diagnostic_plan.json"),
            "trace_manifest_sha256": sha(tr / "manifest.json"),
            "diagnostic_script_sha256": sha(__file__),
            "files": {p.name: sha(p) for p in sorted(dest.iterdir())},
        },
    )
    return dest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["trace", "summarize"])
    parser.add_argument(
        "--root", required=True, type=Path, help="Directory with diagnostic_plan.json and expanded/"
    )
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if args.stage == "trace":
        run_trace(args.root, args.workers)
    else:
        print(summarize(args.root))


if __name__ == "__main__":
    main()
