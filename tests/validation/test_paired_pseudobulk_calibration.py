"""Independent small calibration checks for the frozen paired M1b design."""

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from validation.analysis import diagnose_paired_pseudobulk_calibration as diag
from validation.analysis import run_paired_pseudobulk_de_benchmark as bench


@pytest.mark.parametrize("n", [8, 12])
def test_complete_pair_leverage_and_native_hc3(n):
    c, m, _, _ = bench._simulate(n, 20, "mixed_alt", 17)
    a = diag.paired_ols(c, m.sample(frac=1, random_state=2))
    b = bench.run_pseudobulk_de_from_counts(c, m, bench._config("linear_model_logcpm", "Rscript"))
    actual = b["table"].set_index("gene").loc[c.columns]
    np.testing.assert_allclose(a.hc_beta, actual.log2fc, atol=1e-11)
    np.testing.assert_allclose(a.hc_p, actual.pvals, atol=1e-11)
    np.testing.assert_allclose(a.hc_se, actual.log2fc / actual.statistic)
    np.testing.assert_allclose(a.hc_se / a.paired_se, np.sqrt(2 * n / (n - 1)))
    log_cpm = np.log2(c.div(c.sum(axis=1), axis=0) * 1e6 + 0.5).values
    np.testing.assert_allclose(a.paired_p, stats.ttest_rel(log_cpm[1::2], log_cpm[::2]).pvalue)
    with pytest.raises(ValueError, match="complete"):
        diag.paired_ols(c.iloc[:-1], m.iloc[:-1])


def test_native_trend_trace_and_wald_match_public_fit():
    pytest.importorskip("pydeseq2")
    c, m, _, _ = bench._simulate(8, 100, "mixed_alt", 72)
    trace, g = diag.native_deseq(c, m)
    check = bench.run_pseudobulk_de_from_counts(c, m, bench._config("deseq2", "Rscript"))
    actual = check["table"].set_index("gene").loc[c.columns]
    np.testing.assert_allclose(g.py_beta, actual.log2fc, rtol=1e-8)
    np.testing.assert_allclose(g.py_p, actual.pvals, atol=1e-12)
    np.testing.assert_allclose(g.py_p, 2 * stats.norm.sf(abs(g.py_z)), atol=1e-12)
    assert trace["trend"] in {"parametric", "mean"} and trace["trend_calls"] >= 1
    assert trace["trend"] == "parametric" or (trace["boundary"] or not trace["optimizer_ok"])


def test_diagnostics_leave_nan_out_of_bh_and_count_zero_discovery():
    y = np.array([0, 0, 1, -1])
    r = diag.rates(np.array([0.001, np.nan, 0.005, 0.65]), y)
    assert r["fdp"] == r["power"] == 0.5
    assert r["raw_type1"] == 1 and r["n_tested"] == 3
    assert diag.rates(np.array([0.9] * 4), y)["fdp"] == 0
    assert np.isnan(diag.rates(np.array([np.nan] * 4), y)["fdp"])
    assert diag.interval([0] * 20, "global_null")[1] > 0
    assert np.isnan(diag.interval([0] * 20, "mixed_alt")[1])


def test_replay_detects_changed_or_duplicate_historical_records():
    first = pd.DataFrame({"seed": [1, 2], "effect": [0.4, 0.7]})
    expanded = pd.DataFrame({"seed": [3, 2, 1], "effect": [-0.1, 0.7, 0.4]})
    diag._compare_rows(first, expanded, ["seed"], ["effect"])
    with pytest.raises(AssertionError):
        diag._compare_rows(first, expanded.assign(effect=[-0.1, 0.7001, 0.4]), ["seed"], ["effect"])
    with pytest.raises(ValueError, match="Duplicate"):
        diag._compare_rows(first, pd.concat([expanded, expanded]), ["seed"], ["effect"])


def test_abundance_groups_keep_the_full_gene_bh_family():
    p = np.array([0.04, 0.7, 0.8, 0.9])
    g = pd.DataFrame(
        {
            "scenario_id": "global_null_n8",
            "replicate_id": 0,
            "seed": 17,
            "true_log2fc": 0.0,
            "py_p": p,
            "py_z": stats.norm.isf(p / 2),
            "base_mean": [1.0, 2.0, 3.0, 4.0],
            "dispersions": 0.1,
        }
    )
    result = diag.by_abundance(g)
    assert len(result) == 4 and result.false_BH_calls.sum() == 0
    assert result.raw_type1.tolist() == [1, 0, 0, 0]


def test_interval_coverage_uses_truth_and_weights_replicates_equally():
    genes = pd.DataFrame(
        {
            "scenario_id": "mixed_alt_n8",
            "replicate_id": [0, 0, 1, 1, 1],
            "seed": [42, 42, 43, 43, 43],
            "true_log2fc": [0.0, 1.0, 0.0, 0.0, -1.0],
            "hc_beta": [2.1, 1.0, 0.0, 0.0, -1.0],
            "py_beta": [2.1, 1.0, 0.0, 0.0, -1.0],
            "hc_se": 1.0,
            "paired_se": 0.8,
            "py_se": 1.0,
            "hc_p": 0.1,
            "paired_p": 0.1,
            "py_p": 0.1,
            "t_ref_p": 0.1,
        }
    )
    tags = genes[diag.KEY].drop_duplicates().assign(phase=["original", "new_only"], n_patients=8)
    cover = diag.coverage_by_truth(genes, tags).set_index(["method", "phase", "truth_class"])
    assert cover.loc[("wald", "all", "null"), "coverage95"] == 0.5
    assert cover.loc[("wald_t", "all", "null"), "coverage95"] == 1
    assert cover.loc[("hc3", "all", "null"), "coverage95"] == 1
    assert cover.loc[("paired_t", "all", "null"), "coverage95"] == 0.5
    assert cover.loc[("wald", "all", "alternative"), "coverage95"] == 1
    assert cover.loc[("wald", "new_only", "null"), "n_gene_intervals"] == 2
