"""Actual specimen aggregates must agree with cells without inventing replication."""

from copy import deepcopy

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy.stats import ttest_rel

from scLucid.analysis import run_pseudobulk_de, run_pseudobulk_de_from_counts


@pytest.fixture
def paired_counts():
    rng = np.random.default_rng(823)
    rows = [
        {"sample": f"s{p}_{condition}", "patient": f"p{p}", "condition": condition}
        for p in range(6)
        for condition in ["Pre", "Post"]
        for _ in range(5)
    ]
    counts = rng.poisson(20, (len(rows), 8))
    obs = pd.DataFrame(rows, index=[f"c{i}" for i in range(len(rows))])
    counts[obs.condition.eq("Post"), 0] += 30
    cells = ad.AnnData(counts, obs=obs, var=pd.DataFrame(index=[f"G{i}" for i in range(8)]))
    cells.layers["counts"] = counts.copy()
    summed = pd.DataFrame(counts, columns=cells.var_names).groupby(obs["sample"].to_numpy()).sum()
    metadata = obs.groupby("sample", sort=False).first().reset_index()
    metadata["n_cells"] = 5
    config = dict(
        sample_col="sample",
        condition_key="condition",
        experimental_unit_col="patient",
        block_col="patient",
        contrasts=[("Pre", "Post")],
        method="linear_model_logcpm",
        robust_cov_type="nonrobust",
        min_cells_per_sample=2,
        min_samples_per_condition=3,
        min_counts=0,
        pseudocount=0.5,
        layer=None,
        use_raw=False,
        fallback_to_cell_level=False,
    )
    return cells, summed, metadata, config


def test_counts_equal_cell_input_and_independent_paired_t(paired_counts):
    cells, counts, metadata, config = paired_counts
    expected = run_pseudobulk_de(cells, **{**config, "layer": "counts"})
    actual = run_pseudobulk_de_from_counts(counts, metadata.iloc[::-1], **config)
    pd.testing.assert_frame_equal(actual["table"], expected)
    table = actual["table"].set_index("gene").loc[counts.columns]
    logcpm = np.log2(counts.div(counts.sum(axis=1), axis=0) * 1e6 + 0.5)
    pre, post = [logcpm.loc[[f"s{p}_{c}" for p in range(6)]].to_numpy() for c in ("Pre", "Post")]
    np.testing.assert_allclose(table.log2fc, (post - pre).mean(axis=0), atol=1e-12)
    np.testing.assert_allclose(table.pvals, ttest_rel(post, pre).pvalue, atol=1e-12)
    assert actual["design"]["contrasts"][0]["n_repeated_units"] == 6
    assert len(actual["design"]["coverage"]["samples"]) == 12


def test_actual_coverage_and_zero_cells_are_preserved(paired_counts):
    _, counts, metadata, config = paired_counts
    metadata.loc[metadata["sample"].str.startswith("s0_"), "n_cells"] = 0
    counts.loc[["s0_Pre", "s0_Post"]] = 0
    result = run_pseudobulk_de_from_counts(counts, metadata, **config)
    assert result["table"].n_samples_condition1.eq(5).all()
    assert result["design"]["contrasts"][0]["n_repeated_units"] == 5
    coverage = result["design"]["coverage"]["samples"]
    assert len(coverage) == 12 and sum(item["eligible"] for item in coverage) == 10
    too_high = run_pseudobulk_de_from_counts(
        counts, metadata, **{**config, "min_cells_per_sample": 6}
    )
    assert too_high["table"].empty
    assert too_high["design"]["contrasts"][0]["status"] == "BLOCKED"


@pytest.mark.parametrize(
    "fault",
    [
        "missing_sample",
        "duplicate_sample",
        "duplicate_gene",
        "fractional",
        "negative",
        "nan",
        "missing_unit",
        "zero_cells",
        "fractional_cells",
        "missing_cells",
        "complex_counts",
        "bad_library",
        "missing_block",
        "unknown_config",
        "fallback",
        "layer",
        "auto",
        "groupby",
        "duplicate_unit",
    ],
)
def test_invalid_aggregates_fail(paired_counts, fault):
    _, counts, metadata, config = deepcopy(paired_counts)
    if fault == "missing_sample":
        metadata = metadata.iloc[1:]
    elif fault == "duplicate_sample":
        metadata.loc[1, "sample"] = metadata.loc[0, "sample"]
    elif fault == "duplicate_gene":
        counts.columns = ["G0"] * 8
    elif fault in {"fractional", "negative", "nan"}:
        counts = counts.astype(float)
        counts.iloc[0, 0] = {"fractional": 0.5, "negative": -1, "nan": float("nan")}[fault]
    elif fault == "missing_unit":
        metadata.loc[0, "patient"] = None
    elif fault == "zero_cells":
        metadata.loc[0, "n_cells"] = 0
    elif fault == "fractional_cells":
        metadata["n_cells"] = 2.5
    elif fault == "missing_cells":
        metadata["n_cells"] = metadata["n_cells"].astype("Int64")
        metadata.loc[0, "n_cells"] = pd.NA
    elif fault == "complex_counts":
        counts = counts.astype(complex)
        counts.iloc[0, 0] = 1 + 2j
    elif fault == "bad_library":
        metadata["library_size"] = 1
    elif fault == "missing_block":
        config["block_col"] = None
    elif fault == "unknown_config":
        config["typo"] = 2
    elif fault == "fallback":
        config["fallback_to_cell_level"] = True
    elif fault == "layer":
        config["layer"] = "counts"
    elif fault == "auto":
        config["method"] = "auto"
    elif fault == "groupby":
        config["groupby"] = "patient"
    elif fault == "duplicate_unit":
        metadata.loc[metadata.patient.eq("p1"), "patient"] = "p0"
    with pytest.raises(ValueError):
        run_pseudobulk_de_from_counts(counts, metadata, **config)


@pytest.mark.parametrize("route", ["cells", "counts"])
def test_library_lost_after_gene_filter_cannot_inflate_unit_counts(paired_counts, route):
    cells, counts, metadata, config = paired_counts
    counts.iloc[0, :] = 0
    counts.iloc[0, -1] = 1
    counts.iloc[1:, -1] = 0
    config["min_counts"] = 10
    if route == "counts":
        with pytest.raises(ValueError, match="no counts after gene filtering"):
            run_pseudobulk_de_from_counts(counts, metadata, **config)
    else:
        cells.layers["counts"][:] = 0
        for sample in counts.index:
            first = np.flatnonzero(cells.obs["sample"].eq(sample))[0]
            cells.layers["counts"][first] = counts.loc[sample]
        with pytest.raises(ValueError, match="no counts after gene filtering"):
            run_pseudobulk_de(cells, **{**config, "layer": "counts"})
