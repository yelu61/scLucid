#!/usr/bin/env python3
"""Measure pseudobulk DE null error rates across independent synthetic replicates.

This bounded benchmark uses iid Poisson(2) counts, one independent sample per
unit and a fixed two-condition contrast. It reports raw-p rejection frequency,
BH rejection fraction, and empirical FDR separately. Under the global null,
FDP = I(any BH rejection), so FDR is its mean across simulation replicates,
not the fraction of significant genes within one run. This simulation does
not establish calibration on heterogeneous biological cohorts or method rank.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from importlib.metadata import version
from numbers import Integral, Real
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from anndata import AnnData
from scipy.stats import beta

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from scLucid.analysis.config import PseudobulkDEConfig
from scLucid.analysis.differential_expression.de_core import run_pseudobulk_de


def _integer(value, name, minimum):
    if isinstance(value, bool) or not isinstance(value, Integral) or value < minimum:
        raise ValueError(f"{name} must be an integer >= {minimum}")


def _validate_generator(n_cells, n_genes, n_samples, seed):
    for name, value, minimum in (
        ("n_cells", n_cells, 1),
        ("n_genes", n_genes, 1),
        ("n_samples", n_samples, 4),
        ("seed", seed, 0),
    ):
        _integer(value, name, minimum)
    if n_samples % 2:
        raise ValueError("n_samples must be even for the balanced two-condition design")
    if n_cells < 5 * n_samples:
        raise ValueError("n_cells must provide at least five cells per sample")


def _validate_alpha(alpha):
    if isinstance(alpha, bool) or not isinstance(alpha, Real) or not 0 < alpha < 1:
        raise ValueError("alpha must be finite and strictly between zero and one")


def _generate_null_adata(
    n_cells: int = 600,
    n_genes: int = 500,
    n_samples: int = 6,
    seed: int = 42,
) -> AnnData:
    _validate_generator(n_cells, n_genes, n_samples, seed)
    rng = np.random.default_rng(seed)
    counts = rng.poisson(2.0, size=(n_cells, n_genes))
    adata = AnnData(counts)
    adata.obs_names = [f"cell_{i}" for i in range(n_cells)]
    adata.var_names = [f"gene_{i}" for i in range(n_genes)]
    adata.obs["sample"] = [f"S{i % n_samples}" for i in range(n_cells)]
    condition_map = {f"S{i}": "ctrl" if i % 2 == 0 else "treat" for i in range(n_samples)}
    adata.obs["condition"] = adata.obs["sample"].map(condition_map)
    adata.obs["cell_type"] = rng.choice(["A", "B"], size=n_cells)
    adata.layers["counts"] = counts.copy()
    return adata


def _probabilities(table, column):
    if column not in table:
        raise ValueError(f"DE output requires canonical column {column!r}")
    try:
        values = pd.to_numeric(table[column], errors="raise").to_numpy(dtype=float, na_value=np.nan)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"DE output {column} must contain numeric probabilities or NaN") from exc
    if np.isinf(values).any() or ((values < 0) | (values > 1)).any():
        raise ValueError(f"DE output {column} must contain probabilities in [0, 1] or NaN")
    return values


def _replicate_metrics(result: pd.DataFrame, alpha: float = 0.05) -> dict[str, Any]:
    """Summarize one global-null family; NaN is excluded, never treated as p=1.

    Canonical p/q columns must have identical finite support. Missing columns,
    malformed probabilities and duplicate genes are implementation failures.
    An empty/all-NaN family is non-estimable, with undefined FDP rather than 0.
    """
    _validate_alpha(alpha)
    if not isinstance(result, pd.DataFrame):
        raise ValueError("DE result must be a DataFrame")
    if not result.empty and (
        "names" not in result or result.names.isna().any() or result.names.duplicated().any()
    ):
        raise ValueError("DE output requires unique nonmissing gene names")
    if result.empty:
        raw = adjusted = np.array([], dtype=float)
    else:
        raw, adjusted = _probabilities(result, "pvals"), _probabilities(result, "pvals_adj")
    finite = np.isfinite(raw)
    if not np.array_equal(finite, np.isfinite(adjusted)):
        raise ValueError("DE pvals and pvals_adj must have the same finite support")
    n_tested = int(finite.sum())
    raw_rejections = int((raw[finite] <= alpha).sum())
    bh_rejections = int((adjusted[finite] <= alpha).sum())
    return {
        "status": "ok" if n_tested else "non_estimable",
        "reason": "" if n_tested else "no_finite_tested_genes",
        "n_genes_returned": len(result),
        "n_genes_tested": n_tested,
        "n_non_estimable_genes": len(result) - n_tested,
        "raw_rejections": raw_rejections,
        "bh_rejections": bh_rejections,
        "raw_p_type1_error": raw_rejections / n_tested if n_tested else np.nan,
        "bh_rejection_fraction": bh_rejections / n_tested if n_tested else np.nan,
        "null_fdp": float(bh_rejections > 0) if n_tested else np.nan,
    }


def _summarize_replicates(replicates: pd.DataFrame, *, alpha: float) -> pd.DataFrame:
    """Average independent experiments, retaining failures in the planned family.

    Primary estimates are NA when any planned replicate is failed/non-estimable;
    no successes-only FDR is substituted. FDR has a 95% exact binomial Monte
    Carlo interval because each global-null FDP is Bernoulli. Other rates use
    replicate-level Monte Carlo SE, not a binomial model for correlated genes.
    """
    _validate_alpha(alpha)
    n_replicates = len(replicates)
    n_evaluable = int((replicates.status == "ok").sum())
    complete = n_replicates > 0 and n_evaluable == n_replicates
    rows = []
    for metric, column in (
        ("empirical_fdr", "null_fdp"),
        ("mean_raw_p_type1_error", "raw_p_type1_error"),
        ("mean_bh_rejection_fraction", "bh_rejection_fraction"),
    ):
        values = replicates.loc[replicates.status == "ok", column].astype(float)
        low = high = np.nan
        if complete and metric == "empirical_fdr":
            successes = int(values.sum())
            low = (
                float(beta.ppf(0.025, successes, n_replicates - successes + 1))
                if successes
                else 0.0
            )
            high = (
                float(beta.ppf(0.975, successes + 1, n_replicates - successes))
                if successes < n_replicates
                else 1.0
            )
        rows.append(
            {
                "metric": metric,
                "value": float(values.mean()) if complete else np.nan,
                "mc_standard_error": (
                    float(values.std(ddof=1) / np.sqrt(n_replicates))
                    if complete and n_replicates > 1
                    else np.nan
                ),
                "mc_ci_low": low,
                "mc_ci_high": high,
                "mc_ci_level": 0.95 if metric == "empirical_fdr" else np.nan,
                "alpha": alpha,
                "status": "estimated" if complete else "incomplete",
                "n_replicates": n_replicates,
                "n_evaluable_replicates": n_evaluable,
                "n_failed_replicates": int((replicates.status == "failed").sum()),
                "n_non_estimable_replicates": int((replicates.status == "non_estimable").sum()),
                "scientific_validation": "NOT_EVALUATED",
            }
        )
    return pd.DataFrame(rows)


def _json_value(value):
    if isinstance(value, dict):
        return {str(key): _json_value(item) for key, item in value.items()}
    if isinstance(value, (list, tuple, np.ndarray)):
        return [_json_value(item) for item in value]
    if isinstance(value, np.generic):
        return _json_value(value.item())
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


def run(
    output_dir: Path,
    n_genes: int = 500,
    n_samples: int = 6,
    seed: int = 42,
    *,
    n_replicates: int = 100,
    n_cells: int = 600,
    alpha: float = 0.05,
) -> dict[str, Path]:
    """Run the fixed Welch/logCPM null benchmark in a new or empty directory."""
    _validate_generator(n_cells, n_genes, n_samples, seed)
    _integer(n_replicates, "n_replicates", 2)
    _validate_alpha(alpha)
    output_dir = Path(output_dir)
    if output_dir.is_symlink() or (
        output_dir.exists() and (not output_dir.is_dir() or any(output_dir.iterdir()))
    ):
        raise ValueError("Use a new or empty output directory; existing evidence is immutable")
    config = PseudobulkDEConfig(
        sample_col="sample",
        experimental_unit_col="sample",
        condition_key="condition",
        contrasts=[("ctrl", "treat")],
        groupby=None,
        layer="counts",
        use_raw=False,
        method="welch_logcpm",
        min_samples_per_condition=2,
        min_cells_per_sample=5,
        min_counts=10,
        p_adjust_method="fdr_bh",
        fallback_to_cell_level=False,
        hierarchical_correction=False,
        n_jobs=1,
    )
    output_dir.mkdir(parents=True, exist_ok=True)
    rows, gene_tables, audits = [], [], []
    for replicate_id in range(n_replicates):
        replicate_seed = int(seed + replicate_id)
        adata = _generate_null_adata(n_cells, n_genes, n_samples, replicate_seed)
        try:
            result = run_pseudobulk_de(adata, config=config)
            if isinstance(result, pd.DataFrame):
                gene_tables.append(result.assign(replicate_id=replicate_id, seed=replicate_seed))
            metrics = _replicate_metrics(result, alpha)
        except Exception as exc:
            metrics = _replicate_metrics(pd.DataFrame(), alpha)
            metrics.update(status="failed", reason=f"{type(exc).__name__}: {exc}")
        rows.append({"replicate_id": replicate_id, "seed": replicate_seed, **metrics})
        audits.append(
            {
                "replicate_id": replicate_id,
                "seed": replicate_seed,
                "status": metrics["status"],
                "reason": metrics["reason"],
                "design": adata.uns.get("sclucid", {})
                .get("analysis", {})
                .get("de", {})
                .get("pseudobulk_de_design"),
            }
        )
    replicates = pd.DataFrame(rows)
    summary = _summarize_replicates(replicates, alpha=alpha)
    paths = {
        "de_results": output_dir / "pseudobulk_de_null_results.tsv",
        "replicate_summary": output_dir / "pseudobulk_de_null_replicates.tsv",
        "fdr_summary": output_dir / "pseudobulk_de_fdr_summary.tsv",
        "audit": output_dir / "pseudobulk_de_null_audit.json",
    }
    genes = (
        pd.concat(gene_tables, ignore_index=True)
        if gene_tables
        else pd.DataFrame(columns=["names", "pvals", "pvals_adj", "replicate_id", "seed"])
    )
    genes.to_csv(paths["de_results"], sep="\t", index=False)
    replicates.to_csv(paths["replicate_summary"], sep="\t", index=False)
    summary.to_csv(paths["fdr_summary"], sep="\t", index=False)
    repository = Path(__file__).resolve().parents[2]
    audit = {
        "schema_version": "pseudobulk_null_benchmark_v2",
        "status": "complete" if (replicates.status == "ok").all() else "incomplete",
        "data_role": "engineering_simulation",
        "scientific_validation": "NOT_EVALUATED",
        "simulation": {
            "model": "iid_poisson",
            "mean": 2.0,
            "n_cells": n_cells,
            "n_genes": n_genes,
            "n_samples": n_samples,
            "n_replicates": n_replicates,
            "seed": seed,
            "seed_rule": "seed + zero_based_replicate_id",
            "all_genes_null": True,
        },
        "config": config.model_dump(mode="json"),
        "replicates": audits,
        "metrics": {
            "alpha": alpha,
            "rejection_rule": "p <= alpha",
            "raw_column": "pvals",
            "adjusted_column": "pvals_adj",
            "multiplicity_family": "finite tested genes within each independent replicate; one contrast, no group",
            "empirical_fdr": "mean(I(any BH rejection)) across all planned independent global-null replicates",
            "missing_replicate_policy": "primary estimates NA if any replicate fails or has no finite tests",
            "mc_interval": "FDR: 95% two-sided Clopper-Pearson; rate SE: independent replicate sample SD/sqrt(B)",
        },
        "limitations": [
            "No sample random effects, donor heterogeneity, batch effects or mixed alternatives simulated",
            "No power or confidence-interval coverage assessment under this all-null design",
            "No acceptance threshold or method winner is inferred from closeness to alpha",
            "No external biological generalization evaluated",
        ],
        "versions": {name: version(name) for name in ("numpy", "pandas", "scipy", "anndata")},
        "source_sha256": {
            name: hashlib.sha256((repository / name).read_bytes()).hexdigest()
            for name in (
                "validation/analysis/run_pseudobulk_de_type1_error_benchmark.py",
                "src/scLucid/analysis/config.py",
                "src/scLucid/analysis/differential_expression/de_core.py",
            )
        },
        "artifact_sha256": {
            key: hashlib.sha256(path.read_bytes()).hexdigest()
            for key, path in paths.items()
            if key != "audit"
        },
    }
    paths["audit"].write_text(json.dumps(_json_value(audit), indent=2, allow_nan=False) + "\n")
    return paths


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-dir", type=Path, default=Path("validation_outputs/analysis_pseudobulk_de")
    )
    parser.add_argument("--n-genes", type=int, default=500)
    parser.add_argument("--n-samples", type=int, default=6)
    parser.add_argument("--n-cells", type=int, default=600)
    parser.add_argument("--n-replicates", type=int, default=100)
    parser.add_argument("--alpha", type=float, default=0.05)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    paths = run(
        args.output_dir,
        n_genes=args.n_genes,
        n_samples=args.n_samples,
        seed=args.seed,
        n_replicates=args.n_replicates,
        n_cells=args.n_cells,
        alpha=args.alpha,
    )
    for name, path in paths.items():
        print(f"{name}: {path}")
    return 0 if json.loads(paths["audit"].read_text())["status"] == "complete" else 1


if __name__ == "__main__":
    raise SystemExit(main())
