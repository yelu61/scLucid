"""Paired Q04 models against independently specified native designs."""

import shutil
import subprocess

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy.stats import false_discovery_control

from scLucid.analysis import run_pseudobulk_de, run_pseudobulk_de_from_counts
from scLucid.analysis.de_gene_sets import select_de_gene_set
from scLucid.analysis.differential_expression import de_core

METHODS = ("deseq2", "edger_qlf", "limma_voom")


@pytest.fixture(scope="session")
def q04_rscript():
    executable = shutil.which("Rscript")
    if (
        not executable
        or subprocess.run(
            [
                executable,
                "--vanilla",
                "-e",
                'stopifnot(all(sapply(c("edgeR","limma","statmod","jsonlite"), '
                "requireNamespace, quietly=TRUE)))",
            ],
            capture_output=True,
        ).returncode
    ):
        pytest.skip("Real Q04 R tests require Rscript, edgeR, limma, statmod and jsonlite")
    return executable


@pytest.fixture
def paired_q04():
    rng = np.random.default_rng(912)
    meta = pd.DataFrame(
        {
            "sample": [f"s{i}" for i in range(18)],
            "patient": np.repeat(np.arange(11, 20), 2),
            "arm": ["Pre", "Post"] * 9,
            "score": rng.normal(size=18),
            "batch": [False, True, True, False] * 4 + [False, True],
            "n_cells": [2] * 16 + [1, 1],
        }
    )
    counts = pd.DataFrame(
        rng.negative_binomial(8, 0.1, size=(18, 120)),
        index=meta["sample"],
        columns=["NA", "gene 1", *[f"G{i}" for i in range(2, 120)]],
    )
    counts.iloc[1::2, 0] *= 5
    counts.iloc[::2, 1] *= 4
    # The final pair fails coverage. It cannot rescue a gene below min_counts.
    counts["below"] = [1] * 9 + [0] * 7 + [100, 100]
    counts["boundary"] = [1] * 10 + [0] * 8
    counts["zero"] = 0
    config = dict(
        sample_col="sample",
        condition_key="arm",
        experimental_unit_col="patient",
        block_col="patient",
        design_covariates=["score", "batch"],
        contrasts=[["Pre", "Post"]],
        layer=None,
        use_raw=False,
        min_cells_per_sample=2,
        min_samples_per_condition=2,
        min_counts=10,
        fallback_to_cell_level=False,
    )
    return counts, meta, config


def _cells(counts, meta):
    obs = meta.loc[meta.index.repeat(meta.n_cells)].drop(columns="n_cells").copy()
    obs.index = [f"cell{i}" for i in range(len(obs))]
    first = counts.iloc[:16].to_numpy() // 2
    parts = np.stack([first, counts.iloc[:16].to_numpy() - first], axis=1)
    matrix = np.vstack([parts.reshape(-1, counts.shape[1]), counts.iloc[16:].to_numpy()])
    data = ad.AnnData(np.log1p(matrix), obs=obs, var=pd.DataFrame(index=counts.columns))
    data.layers["counts"] = matrix
    return data


def _native_deseq2(counts, meta):
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats

    meta = meta.set_index("sample").copy()
    # The native formula interface also reconstructs these levels for its contrast.
    meta["patient"] = meta.patient.astype(str)
    meta["arm"] = pd.Categorical(meta.arm, categories=["Pre", "Post"])
    meta["batch"] = meta.batch.astype(str)
    dds = DeseqDataSet(
        counts=counts, metadata=meta, design="~patient + score + batch + arm", n_cpus=1, quiet=True
    )
    dds.deseq2()
    stats = DeseqStats(
        dds, contrast=["arm", "Post", "Pre"], independent_filter=False, n_cpus=1, quiet=True
    )
    stats.summary()
    return stats.results_df[["log2FoldChange", "stat", "pvalue", "padj"]].to_numpy()


def _native_r(counts, meta, method, rscript, tmp_path):
    # Build the contrast from raw metadata with model.matrix, independently of Python.
    np.savetxt(tmp_path / "y.tsv", counts.T.to_numpy(), fmt="%d", delimiter="\t")
    meta.to_csv(tmp_path / "metadata.csv", index=False)
    code = """
    suppressPackageStartupMessages(library(edgeR))
    m <- read.csv("metadata.csv")
    m$arm <- relevel(factor(m$arm), ref="Pre")
    x <- model.matrix(~factor(patient) + score + factor(batch) + arm, data=m)
    y <- calcNormFactors(DGEList(as.matrix(read.delim("y.tsv", header=FALSE))))
    if (commandArgs(TRUE)[1] == "edger_qlf") {
        fit <- glmQLFit(estimateDisp(y, x), x)
        t <- glmQLFTest(fit, coef="armPost")$table
        out <- cbind(t$logFC, t$F, t$PValue, p.adjust(t$PValue, "BH"))
    } else {
        fit <- eBayes(lmFit(voom(y, x, plot=FALSE), x))
        t <- topTable(fit, coef="armPost", number=Inf, sort.by="none", adjust.method="BH")
        out <- cbind(t$logFC, t$t, t$P.Value, t$adj.P.Val)
    }
    write.table(out, "expected.tsv", row.names=FALSE, col.names=FALSE)
    """
    subprocess.run([rscript, "--vanilla", "-e", code, method], cwd=tmp_path, check=True)
    return np.loadtxt(tmp_path / "expected.tsv")


@pytest.mark.parametrize("method", METHODS)
def test_paired_native_design_and_cell_aggregation(paired_q04, method, request, tmp_path):
    counts, meta, config = paired_q04
    config["method"] = method
    included = counts.iloc[:16].drop(columns=["below", "zero"])
    if method == "deseq2":
        pytest.importorskip("pydeseq2")
        reference = _native_deseq2(included, meta.iloc[:16])
    else:
        config["rscript"] = request.getfixturevalue("q04_rscript")
        reference = _native_r(included, meta.iloc[:16], method, config["rscript"], tmp_path)

    result = run_pseudobulk_de_from_counts(counts.astype("Int64"), meta.iloc[::-1], **config)
    table = result["table"].set_index("gene", drop=False).sort_index()
    cells = run_pseudobulk_de(_cells(counts, meta), **{**config, "layer": "counts"})
    pd.testing.assert_frame_equal(table, cells.set_index("gene", drop=False).sort_index())
    assert set(table.index) == set(included.columns)
    assert table.method.eq(method).all() and table.status.eq("ok").all()
    assert table.condition1.eq("Pre").all() and table.condition2.eq("Post").all()
    assert table.contrast.eq("Post_vs_Pre").all() and table.direction.eq("Post - Pre").all()
    assert table.n_samples_condition1.eq(8).all() and table.n_samples_condition2.eq(8).all()
    assert table.loc["NA", "log2fc"] > 1 and table.loc["gene 1", "log2fc"] < -1
    for a, b in [
        ("names", "gene"),
        ("logfoldchanges", "log2fc"),
        ("scores", "statistic"),
        ("pvals", "pval"),
        ("pvals_adj", "padj"),
    ]:
        assert table[a].equals(table[b])
    actual = table.loc[included.columns, ["log2fc", "statistic", "pvals", "pvals_adj"]]
    np.testing.assert_allclose(actual, reference, rtol=1e-7, atol=1e-10)
    audit = result["design"]["contrasts"][0]
    assert audit["n_repeated_units"] == 8 and audit["status"] == "READY"


@pytest.mark.parametrize("method", METHODS)
def test_zero_gene_retained_but_excluded_from_bh_and_q07(paired_q04, method, request):
    if method == "deseq2":
        pytest.importorskip("pydeseq2")
    else:
        request.getfixturevalue("q04_rscript")
    counts, meta, config = paired_q04
    config.update(method=method, min_counts=0)
    result = run_pseudobulk_de_from_counts(counts, meta, **config)
    table = result["table"].set_index("gene")
    zero = table.loc["zero"]
    assert zero.status == "non_estimable" and not zero.valid_for_publication_inference
    assert zero[["log2fc", "statistic", "pvals", "pvals_adj"]].isna().all()
    finite = table.drop(index="zero")
    np.testing.assert_allclose(finite.padj, false_discovery_control(finite.pvals))
    audit = result["design"]["contrasts"][0]
    assert audit["status"] == "REVIEW" and audit["n_non_estimable_genes"] == 1
    selection = select_de_gene_set(
        **result,
        group="all",
        condition1="Pre",
        condition2="Post",
        q_column="pvals_adj",
        q_threshold=0.05,
        min_abs_effect=0,
        direction="both",
    )
    assert selection["background"] == sorted(finite.index)
    assert selection["audit"]["excluded_nonfinite_genes"] == ["zero"]


@pytest.mark.parametrize("method", METHODS)
@pytest.mark.parametrize(
    ("fault", "message"),
    [
        ("missing", "Missing metadata columns"),
        ("empty_block", "block_col must be a nonempty"),
        ("aliased", "rank deficient"),
        ("unscaled", "numerically rank deficient"),
        ("constant", "fewer than two levels"),
        ("single_pair", "at least two complete"),
        ("one_overlap", "at least two complete"),
        ("disjoint", "rank deficient"),
        ("saturated", "no residual degrees"),
        ("lost_library", "no counts after gene filtering"),
    ],
)
def test_invalid_count_design_never_drops_terms_or_samples(paired_q04, method, fault, message):
    counts, meta, config = paired_q04
    config["method"] = method
    if fault == "missing":
        meta = meta.drop(columns="score")
    elif fault == "empty_block":
        config["block_col"] = ""
    elif fault == "aliased":
        meta["score"] = meta.arm.eq("Post").astype(float)
    elif fault == "unscaled":
        meta["score"] += 1e12
    elif fault == "constant":
        meta["score"] = 2
    elif fault == "single_pair":
        meta.loc[2:, "n_cells"] = 1
    elif fault == "one_overlap":
        meta.loc[[2, 5, 6, 9, 10, 13, 15], "n_cells"] = 1
    elif fault == "disjoint":
        meta["patient"] = np.arange(len(meta))
    elif fault == "saturated":
        meta.loc[4:, "n_cells"] = 1
        config["design_covariates"] = ["score"]
    elif fault == "lost_library":
        counts.iloc[0, :] = 0
        counts.loc["s0", "zero"] = 1
    with pytest.raises(ValueError, match=message):
        run_pseudobulk_de_from_counts(counts, meta, **config)


@pytest.mark.parametrize("method", ["auto", "cell_level_fallback", "statsmodels_glm"])
def test_aggregates_require_an_explicit_q04_model(paired_q04, method):
    counts, meta, config = paired_q04
    with pytest.raises(ValueError, match="explicit model"):
        run_pseudobulk_de_from_counts(counts, meta, method=method, **config)


def test_unpaired_sample_index_can_be_the_declared_unit(paired_q04):
    pytest.importorskip("pydeseq2")
    counts, meta, config = paired_q04
    meta = meta.drop(columns="patient")
    config.update(
        block_col=None,
        experimental_unit_col="sample",
        method="deseq2",
        p_adjust_method="bonferroni",
    )
    table = run_pseudobulk_de_from_counts(counts, meta, **config)["table"]
    assert counts.index.name == "sample"
    assert table.n_experimental_units_condition1.eq(8).all()
    np.testing.assert_allclose(table.padj, np.minimum(table.pvals * table.pvals.count(), 1))


def test_degenerate_dispersion_cannot_create_finite_wald_tests(paired_q04):
    pytest.importorskip("pydeseq2")
    counts, meta, config = paired_q04
    with pytest.raises(ValueError, match="dispersion prior"):
        run_pseudobulk_de_from_counts(counts * 0 + 200, meta, method="deseq2", **config)


def test_explicit_backend_error_propagates(paired_q04, monkeypatch):
    counts, meta, config = paired_q04

    def fail(*args, **kwargs):
        raise RuntimeError("declared fit failed")

    monkeypatch.setattr(de_core, "_run_pydeseq2_de", fail)
    with pytest.raises(RuntimeError, match="declared fit failed"):
        run_pseudobulk_de_from_counts(counts, meta, method="deseq2", **config)
    with pytest.raises(FileNotFoundError, match="Rscript"):
        run_pseudobulk_de_from_counts(
            counts, meta, method="edger_qlf", rscript="unavailable-Q04-Rscript", **config
        )
