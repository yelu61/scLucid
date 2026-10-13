"""Bounded Q1 paired-t numerical checks; Gaussian-null calibration is not tumor performance."""
from __future__ import annotations

import argparse
import hashlib
import json
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binom, binomtest, t, ttest_1samp

from scLucid.analysis import compare_sample_scores


def paired_frame(before, differences):
    n = len(before)
    return pd.DataFrame({"sample": [f"Pre_{i}" for i in range(n)] + [f"Post_{i}" for i in range(n)],
                         "patient": list(range(n)) * 2, "condition": ["Pre"] * n + ["Post"] * n,
                         "score": np.r_[before, before + differences]})


def compare(frame):
    return compare_sample_scores(
        frame, score_keys=["score"], sample_col="sample", condition_col="condition",
        contrasts=[("Pre", "Post")], experimental_unit_col="patient", pairing_col="patient",
        method="paired_t", min_samples_per_condition=3,
    ).iloc[0]


def run(output_dir):
    root = Path(output_dir)
    root.mkdir(parents=True, exist_ok=False)
    design = {"seed": 20261005, "simulations": 1000, "patients": 15, "alpha": 0.05,
              "generation": "Independent patients: Pre ~ N(0,1), delta ~ N(0,1), Post = Pre + delta",
              "estimand": "Equal-patient mean Post-minus-Pre; true value zero",
              "method": "paired_t, two-sided 95% CI, one prespecified score/contrast",
              "numeric_reference": "Closed-form mean/SE/t interval and scipy ttest_1samp(delta,0)",
              "rate_reporting": "Rejection/coverage rates with exact 95% binomial Monte Carlo intervals",
              "decision": "PASS requires numeric/edge contracts, not a chosen rejection rate; do not change seed",
              "scope": "Assumption-matched Gaussian simulation only; no tumor-data method performance claim"}
    # This specification is written BEFORE drawing the first simulated observation.
    (root / "frozen_design.json").write_text(json.dumps(design, indent=2) + "\n")
    rng = np.random.default_rng(design["seed"])
    records = []
    for number in range(1, design["simulations"] + 1):
        before = rng.normal(size=design["patients"])
        frame = paired_frame(before, rng.normal(size=design["patients"]))
        observed = compare(frame)
        delta = frame.score.iloc[15:].to_numpy() - frame.score.iloc[:15].to_numpy()
        effect = float(delta.mean())
        margin = float(t.ppf(0.975, 14) * delta.std(ddof=1) / np.sqrt(15))
        p = float(ttest_1samp(delta, 0).pvalue)
        np.testing.assert_allclose([observed.difference, observed.ci_low, observed.ci_high, observed.p_value],
                                   [effect, effect - margin, effect + margin, p], rtol=1e-10, atol=1e-12)
        assert observed.status == "ok" and observed.n_pairs == 15
        assert observed.p_value == observed.q_value  # the single prespecified test is its own family
        records.append({"simulation": number, "n_pairs": int(observed.n_pairs),
                        "effect": observed.difference, "ci_low": observed.ci_low, "ci_high": observed.ci_high,
                        "p_value": observed.p_value, "reference_p": p, "reference_effect": effect,
                        "reference_ci_low": effect - margin, "reference_ci_high": effect + margin,
                        "reject_005": bool(observed.p_value < 0.05),
                        "ci_covers_zero": bool(observed.ci_low <= 0 <= observed.ci_high)})
    simulations = pd.DataFrame(records)
    simulations.to_csv(root / "simulation_results.csv", index=False)
    edges = []
    for name, n, delta, expected in [("exact_zero", 15, 0, "degenerate_variance"),
                                    ("constant_nonzero", 15, 2, "degenerate_variance"),
                                    ("insufficient_pairs", 2, 2, "insufficient_pairs")]:
        result = compare(paired_frame(np.arange(n, dtype=float), np.full(n, delta)))
        assert result.status == expected and result.difference == delta and result.n_pairs == n
        assert result[["p_value", "q_value", "ci_low", "ci_high"]].isna().all()
        edges.append({"case": name, "status": result.status, "difference": result.difference,
                      "n_pairs": int(result.n_pairs), "contract": "PASS"})
    pd.DataFrame(edges).to_csv(root / "edge_results.csv", index=False)
    rates = {}
    for label in ["reject_005", "ci_covers_zero"]:
        count = int(simulations[label].sum())
        interval = binomtest(count, 1000).proportion_ci(confidence_level=0.95, method="exact")
        rates[label] = {"count": count, "n_simulations": 1000, "rate": count / 1000,
                        "monte_carlo_binomial_95ci": [interval.low, interval.high]}
    expected_counts = binom.ppf([0.025, 0.975], 1000, 0.05).astype(int).tolist()
    sources = [Path(__file__).resolve(), Path(compare_sample_scores.__code__.co_filename).resolve()]
    result = {"status": "PASS", "scope": design["scope"], "numerical_comparisons": 1000,
              "edge_contracts": len(edges), "rates": rates,
              "null_reference_95pct_rejection_count_range": expected_counts,
              "observed_rejections_in_reference_range": bool(
                  expected_counts[0] <= rates["reject_005"]["count"] <= expected_counts[1]),
              "software": {name: version(name) for name in ["scLucid", "numpy", "pandas", "scipy"]},
              "sources": [{"path": str(path), "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
                          for path in sources],
              "outputs": [{"path": str(path.resolve()), "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
                          for path in sorted(root.iterdir()) if path.is_file()]}
    (root / "verification.json").write_text(json.dumps(result, indent=2) + "\n")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    print(json.dumps(run(parser.parse_args().output_dir), indent=2))
