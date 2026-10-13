"""Regression coverage for repeatable notebook scoring and sample summaries."""

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData

from scLucid.analysis import score_by_gene_sets, summarize_sample_scores


def sample_data():
    obj = AnnData(np.ones((5, 3)))
    obj.var_names = ["A", "B", "C"]
    obj.obs["sample"] = ["s1", "s1", "s2", "s2", "s3"]
    obj.obs["patient"] = ["p1", "p1", "p2", "p2", "p1"]
    obj.obs["condition"] = ["pre", "pre", "pre", "pre", "post"]
    obj.obs["type"] = pd.Categorical(["T", "T", "T", "T", "B"], categories=["T", "B", "absent"])
    obj.obs["score"] = [1.0, 3.0, np.nan, 5.0, 8.0]
    return obj


def test_summary_preserves_missing_coverage_and_repeated_patient():
    result = summarize_sample_scores(
        sample_data(),
        ["score"],
        sample_col="sample",
        groupby="type",
        metadata_cols=["patient", "condition"],
        min_cells=2,
    ).set_index("sample")
    assert len(result) == 3  # no fabricated sample/population combinations
    assert result.loc["s1", "score"] == 2
    assert np.isnan(result.loc["s2", "score"])
    assert result.loc["s3", "score"] == 8  # retained for descriptive export
    assert not result.loc["s3", "eligible"]
    assert result.loc["s1", "patient"] == result.loc["s3", "patient"]


@pytest.mark.parametrize("missing", [False, True])
def test_summary_rejects_inconsistent_or_missing_metadata(missing):
    obj = sample_data()
    obj.obs.loc[obj.obs_names[0], "condition"] = None if missing else "wrong"
    with pytest.raises(ValueError):
        summarize_sample_scores(
            obj, ["score"], sample_col="sample", groupby="type", metadata_cols=["condition"]
        )


def test_rerun_invalidates_skipped_scores_and_preserves_unrequested(monkeypatch):
    obj = sample_data()
    obj.obs["module_score"] = 99.0
    obj.obs["untouched_score"] = 42.0
    score_by_gene_sets(obj, {"module": ["MISSING"]}, layer=None)
    assert "module_score" not in obj.obs
    assert (obj.obs["untouched_score"] == 42).all()
    obj.obs["module_score"] = 99.0

    def fail(*args, **kwargs):
        raise ValueError("No control genes available")

    monkeypatch.setattr("scLucid.analysis.scoring.sc.tl.score_genes", fail)
    score_by_gene_sets(obj, {"module": ["A"]}, layer=None)
    assert "module_score" not in obj.obs
