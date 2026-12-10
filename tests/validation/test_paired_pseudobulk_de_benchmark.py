"""Hand-calculated paired benchmark oracles and a small real five-path replay."""

import hashlib
import json
import shutil
import subprocess

import numpy as np
import pandas as pd
import pytest

from validation.analysis import run_paired_pseudobulk_de_benchmark as bench


def _table(p, q, effects):
    return pd.DataFrame(
        dict(names=[f"g{i}" for i in range(len(p))], pvals=p, pvals_adj=q, logfoldchanges=effects)
    )


def test_mixed_fdr_is_mean_fdp_including_zero_discovery_replicates():
    truth = pd.Series([0, 0, 0, 1, -1], index=[f"g{i}" for i in range(5)])
    first = _table(
        [0.001, 0.04, 0.7, 0.005, 0.8], [0.005, 1 / 15, 0.8, 0.0125, 0.8], truth.values / 2
    )
    row = bench._metrics(first.iloc[::-1], truth)
    assert row["raw_p_type1_error"] == pytest.approx(2 / 3)
    assert row["bh_rejection_fraction"] == 0.4
    assert row["fdp"] == row["power"] == 0.5
    assert row["log2fc_rmse"] == pytest.approx(np.sqrt(0.1))
    assert row["alt_log2fc_rmse"] == 0.5
    assert row["bias_up"] == -0.5 and row["bias_down"] == 0.5
    assert row["log2fc_pearson"] == pytest.approx(1)
    second = bench._metrics(_table([0.5] * 5, [0.5] * 5, truth.values), truth)
    assert second["fdp"] == second["power"] == 0
    summary = bench._summarize(pd.DataFrame([row, second]).assign(runtime_s=1), "mixed_alt")
    assert summary["empirical_fdr"] == 0.25
    assert summary["mc_se"] == pytest.approx(0.25)
    assert summary["power"] == 0.25
    assert summary["mean_bh_rejection_fraction"] == 0.2


def test_global_null_finite_support_failure_and_zero_rejection_interval():
    truth = pd.Series(0.0, index=["g0", "g1", "g2"])
    table = _table([0.025, np.nan, 0.6], [0.05, np.nan, 0.6], [0.3, np.nan, 0.2])
    row = bench._metrics(table, truth)
    assert row["n_tested"] == 2 and row["n_non_estimable_genes"] == 1
    assert row["raw_p_type1_error"] == row["bh_rejection_fraction"] == 0.5
    assert row["fdp"] == 1 and np.isnan(row["power"])
    zero = bench._metrics(_table([0.7] * 3, [0.7] * 3, [0] * 3), truth)
    summary = bench._summarize(pd.DataFrame([zero] * 10).assign(runtime_s=1), "global_null")
    assert summary["empirical_fdr"] == 0
    assert summary["mc_ci_high"] == pytest.approx(1 - 0.025**0.1)
    missing = bench._metrics(_table([np.nan] * 3, [np.nan] * 3, [np.nan] * 3), truth)
    assert missing["status"] == "non_estimable" and np.isnan(missing["fdp"])
    for invalid in [missing, {"status": "failed", "reason": "backend failure"}]:
        summary = bench._summarize(pd.DataFrame([row, invalid]).assign(runtime_s=1), "global_null")
        assert summary["status"] == "incomplete" and summary["n_evaluable"] == 1
        assert np.isnan(summary["empirical_fdr"]) and np.isnan(summary["mean_raw_p_type1_error"])
    for bad in [
        table.drop(columns="pvals_adj"),
        table.assign(pvals_adj=[0.05, 1, 0.6]),
        table.assign(names=["g0", "g0", "g2"]),
        table.iloc[:2],
        table.assign(pvals=[1.5, np.nan, 0.6]),
        table.assign(pvals_adj=[0.01, np.nan, 0.6]),
    ]:
        with pytest.raises(ValueError):
            bench._metrics(bad, truth)


def test_paired_generator_replays_cells_and_sums_with_known_truth():
    counts, meta, truth, cells = bench._simulate(8, 100, "mixed_alt", 72)
    replay = bench._simulate(8, 100, "mixed_alt", 72)
    np.testing.assert_array_equal(cells, replay[3])
    assert (meta.groupby(["patient", "condition"]).size() == 1).all()
    assert len(meta) == 16 and meta.n_cells.nunique() > 1 and meta.library_size.nunique() > 1
    assert (truth > 0).sum() == (truth < 0).sum() == 5
    assert counts.columns.equals(truth.index)
    assert counts.index.tolist() == meta["sample"].tolist()
    starts = np.r_[0, meta.n_cells.cumsum().values[:-1]]
    np.testing.assert_array_equal(np.add.reduceat(cells, starts, axis=0), counts)
    np.testing.assert_array_equal(counts.sum(axis=1), meta.library_size)
    assert (bench._simulate(8, 100, "global_null", 72)[2] == 0).all()


def test_power_does_not_drop_untestable_alternatives():
    truth = pd.Series([0, 1, -1], index=["g0", "g1", "g2"])
    table = _table([0.8, 0.01, np.nan], [0.8, 0.02, np.nan], [0.1, 0.9, np.nan])
    row = bench._metrics(table, truth)
    assert row["power"] == 0.5 and row["n_tested_alt"] == 1
    assert row["non_estimable_fraction"] == pytest.approx(1 / 3)
    assert row["fdp"] == 0 and row["bh_rejection_fraction"] == 0.5


def test_gate_requires_every_paired_stratum_and_invalid_null_reference():
    rows = [
        dict(
            scenario_id=f"{scenario}_n{n}",
            scenario=scenario,
            n_patients=n,
            backend=method,
            n_planned=50,
            status="estimated",
            role=bench.INVALID if method == bench.REFERENCE else "PAIRED",
            empirical_fdr=0.8 if method == bench.REFERENCE else 0.05,
        )
        for scenario in bench.SCENARIOS
        for n in (8, 12)
        for method in (*bench.PAIRED, bench.REFERENCE)
    ]
    assert bench._gate(rows)["status"] == "PASS"
    assert bench._gate(rows[:-1])["status"] == "INCOMPLETE"
    rows[0]["empirical_fdr"] = 0.05001
    failed = bench._gate(rows)
    assert failed["status"] == "NO_GO"
    assert failed["paired_above_nominal"] == ["global_null_n8/linear_model_logcpm"]
    rows[0]["empirical_fdr"] = 0.05
    rows[4]["empirical_fdr"] = 0.04
    assert bench._gate(rows)["status"] == "NO_GO"


@pytest.mark.optional
def test_real_five_paths_small_run_and_immutable_outputs(tmp_path):
    pytest.importorskip("pydeseq2")
    rscript = shutil.which("Rscript")
    check = 'stopifnot(all(sapply(c("edgeR","limma","statmod","jsonlite"),requireNamespace,quietly=TRUE)))'
    if (
        not rscript
        or subprocess.run([rscript, "--vanilla", "-e", check], capture_output=True).returncode
    ):
        pytest.skip("Requires the Q04 R stack")
    out = tmp_path / "smoke"
    paths = bench.run(
        out,
        patients=(8,),
        n_genes=100,
        null_replicates=1,
        mixed_replicates=1,
        seed=121,
        workers=1,
        rscript=rscript,
    )
    audit = json.loads(paths["summary"].read_text())
    assert audit["scientific_validation"] == "NOT_EVALUATED"
    assert audit["c1_gate"]["status"] != "PASS"
    rows = pd.read_csv(paths["replicates"])
    assert audit["status"] == "complete", rows.reason.tolist()
    assert len(rows) == len(audit["summary"]) == 10
    assert rows.groupby("scenario_id").backend.nunique().eq(5).all()
    assert rows.groupby("scenario_id").input_sha256.nunique().eq(1).all()
    assert rows.groupby("scenario_id").n_eligible.nunique().eq(1).all()
    assert (rows.n_tested + rows.n_non_estimable_genes == rows.n_eligible).all()
    invalid = rows.role.eq("INVALID_FAILURE_MODE_REFERENCE")
    assert invalid.sum() == 2 and set(rows[~invalid].backend) == set(bench.PAIRED)
    assert rows.seed.nunique() == 2
    assert len(pd.read_csv(paths["genes"])) == rows.n_eligible.sum()
    for key, digest in audit["artifact_sha256"].items():
        assert hashlib.sha256(paths[key].read_bytes()).hexdigest() == digest
    with pytest.raises(ValueError, match="empty"):
        bench.run(out)
