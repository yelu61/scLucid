"""Independent metric oracles and a real numerical DE null benchmark replay."""

import json

import numpy as np
import pandas as pd
import pytest
from scipy.stats import beta

from validation.analysis import run_pseudobulk_de_type1_error_benchmark as benchmark


def result(pvals, qvals):
    return pd.DataFrame(
        {"names": [f"g{i}" for i in range(len(pvals))], "pvals": pvals, "pvals_adj": qvals}
    )


def test_null_fdr_is_probability_of_any_rejection_not_fraction_of_genes():
    first = benchmark._replicate_metrics(result([0.001, 0.03, 0.7, 0.9], [0.004, 0.06, 0.9, 0.9]))
    second = benchmark._replicate_metrics(result([0.03, 0.4, 0.7, 0.9], [0.12, 0.8, 0.9, 0.9]))
    summary = benchmark._summarize_replicates(pd.DataFrame([first, second]), alpha=0.05)
    metrics = summary.set_index("metric")
    assert metrics.loc["empirical_fdr", "value"] == 0.5
    assert metrics.loc["mean_bh_rejection_fraction", "value"] == 0.125
    assert metrics.loc["mean_raw_p_type1_error", "value"] == 0.375
    assert metrics.loc["empirical_fdr", "mc_ci_low"] == pytest.approx(beta.ppf(0.025, 1, 2))
    assert metrics.loc["empirical_fdr", "mc_ci_high"] == pytest.approx(beta.ppf(0.975, 2, 1))
    assert set(summary.status) == {"estimated"}


def test_canonical_q_column_is_used_even_if_legacy_alias_disagrees():
    table = result([0.4, 0.8], [0.8, 0.8]).assign(padj=0.0)
    metrics = benchmark._replicate_metrics(table)
    assert metrics["bh_rejections"] == 0
    assert metrics["null_fdp"] == 0.0
    assert metrics["status"] == "ok"
    with pytest.raises(ValueError, match="pvals_adj"):
        benchmark._replicate_metrics(table.drop(columns="pvals_adj"))


@pytest.mark.parametrize("column", ["pvals", "pvals_adj"])
@pytest.mark.parametrize("invalid", [np.inf, -np.inf, -0.01, 1.01, "bad"])
def test_invalid_probability_is_rejected_clearly(column, invalid):
    table = result([0.2, 0.4], [0.4, 0.4])
    table[column] = pd.Series([invalid, 0.4])
    with pytest.raises(ValueError, match=column):
        benchmark._replicate_metrics(table)


def test_nan_is_explicit_nonestimability_not_zero_false_discovery():
    metrics = benchmark._replicate_metrics(result([np.nan], [np.nan]))
    assert metrics["status"] == "non_estimable"
    assert metrics["n_genes_tested"] == 0
    assert metrics["n_non_estimable_genes"] == 1
    assert pd.isna(metrics["null_fdp"])
    valid = benchmark._replicate_metrics(result([0.5], [0.5]))
    summary = benchmark._summarize_replicates(pd.DataFrame([metrics, valid]), alpha=0.05)
    assert summary.value.isna().all()
    assert set(summary.status) == {"incomplete"}
    assert set(summary.n_evaluable_replicates) == {1}
    assert set(summary.n_non_estimable_replicates) == {1}


def test_partial_nan_retains_tested_and_untestable_denominators():
    metrics = benchmark._replicate_metrics(result([0.001, np.nan, 0.8], [0.002, np.nan, 0.8]))
    assert metrics["n_genes_returned"] == 3
    assert metrics["n_genes_tested"] == 2
    assert metrics["n_non_estimable_genes"] == 1
    assert metrics["bh_rejection_fraction"] == 0.5
    assert metrics["null_fdp"] == 1.0
    table = result([0.1, np.nan], [0.2, 0.2])
    with pytest.raises(ValueError, match="finite|support"):
        benchmark._replicate_metrics(table)


def test_zero_rejections_is_estimated_with_nonzero_upper_uncertainty():
    metrics = benchmark._replicate_metrics(result([0.5, 0.8], [0.8, 0.8]))
    summary = benchmark._summarize_replicates(pd.DataFrame([metrics] * 10), alpha=0.05)
    fdr = summary.set_index("metric").loc["empirical_fdr"]
    assert fdr["value"] == 0.0
    assert fdr["status"] == "estimated"
    assert fdr["mc_ci_low"] == 0.0
    assert fdr["mc_ci_high"] == pytest.approx(1 - 0.025 ** (1 / 10))


def test_duplicate_genes_do_not_change_the_family_denominator():
    table = result([0.1, 0.4], [0.2, 0.4])
    table["names"] = ["same", "same"]
    with pytest.raises(ValueError, match="unique"):
        benchmark._replicate_metrics(table)


def test_failed_replicate_is_retained_and_blocks_complete_family_estimate(tmp_path, monkeypatch):
    calls = 0

    def controlled_failure(adata, config):
        nonlocal calls
        calls += 1
        if calls == 2:
            raise RuntimeError("deliberate backend failure")
        return result([0.5, 0.6], [0.6, 0.6])

    monkeypatch.setattr(benchmark, "run_pseudobulk_de", controlled_failure)
    paths = benchmark.run(tmp_path / "run", n_genes=2, n_samples=4, seed=1, n_replicates=3)
    repeats = pd.read_csv(paths["replicate_summary"], sep="\t")
    assert list(repeats.status) == ["ok", "failed", "ok"]
    assert "deliberate backend failure" in repeats.loc[1, "reason"]
    summary = pd.read_csv(paths["fdr_summary"], sep="\t")
    assert summary.value.isna().all()
    assert set(summary.n_failed_replicates) == {1}
    assert set(summary.n_replicates) == {3}
    assert json.loads(paths["audit"].read_text())["status"] == "incomplete"


def test_real_de_replicates_roundtrip_seed_replay_and_history_preservation(tmp_path):
    options = dict(n_genes=48, n_samples=6, seed=39, n_replicates=3, n_cells=120)
    paths = benchmark.run(tmp_path / "first", **options)
    genes = pd.read_csv(paths["de_results"], sep="\t")
    replicates = pd.read_csv(paths["replicate_summary"], sep="\t")
    summary = pd.read_csv(paths["fdr_summary"], sep="\t").set_index("metric")
    audit = json.loads(paths["audit"].read_text())
    assert len(genes) == 3 * 48
    assert len(replicates) == 3
    assert replicates.seed.nunique() == 3
    assert set(replicates.status) == {"ok"}
    assert set(genes.inference_level) == {"sample_level"}
    assert set(genes.n_experimental_units_condition1) == {3}
    assert set(genes.n_experimental_units_condition2) == {3}
    any_rejection = genes.groupby("replicate_id").pvals_adj.apply(
        lambda values: (values <= 0.05).any()
    )
    assert summary.loc["empirical_fdr", "value"] == pytest.approx(any_rejection.mean())
    assert audit["config"]["layer"] == "counts"
    assert audit["scientific_validation"] == "NOT_EVALUATED"
    assert audit["data_role"] == "engineering_simulation"
    assert audit["status"] == "complete"
    second = benchmark.run(tmp_path / "second", **options)
    for name in ("de_results", "replicate_summary", "fdr_summary"):
        pd.testing.assert_frame_equal(
            pd.read_csv(paths[name], sep="\t"), pd.read_csv(second[name], sep="\t")
        )
    before = {path: path.read_bytes() for path in paths.values()}
    with pytest.raises(ValueError, match="new|empty|existing"):
        benchmark.run(tmp_path / "first", **options)
    assert all(path.read_bytes() == contents for path, contents in before.items())


def test_nonempty_output_rejected_before_execution(tmp_path, monkeypatch):
    marker = tmp_path / "keep.txt"
    marker.write_text("history")
    monkeypatch.setattr(
        benchmark, "run_pseudobulk_de", lambda *args, **kwargs: pytest.fail("history overwritten")
    )
    with pytest.raises(ValueError, match="new|empty|existing"):
        benchmark.run(tmp_path, n_genes=5, n_samples=4, seed=42)
    assert marker.read_text() == "history"


@pytest.mark.parametrize(
    "kwargs", [{"n_samples": 5}, {"n_samples": 2}, {"n_genes": 0}, {"n_cells": 3}]
)
def test_generator_rejects_invalid_experiment_before_allocating(kwargs):
    with pytest.raises(ValueError):
        benchmark._generate_null_adata(**kwargs)
