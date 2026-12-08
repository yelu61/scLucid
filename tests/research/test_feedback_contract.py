"""Execution success must retain non-estimable evidence in research feedback."""

import anndata as ad
import numpy as np
import pandas as pd

from scLucid.research import read_task_output, run_research
from tests.research.test_adapters import pseudobulk_config, specification, task


def test_constant_logcpm_returns_review_feedback_without_claiming_inference(tmp_path):
    # Four independent samples per condition, but identical per-gene abundance
    # in every sample: replication exists, while the gene tests are degenerate.
    obj = ad.AnnData(
        np.ones((40, 3)),
        obs=pd.DataFrame(
            {
                "sample": np.repeat([f"s{i}" for i in range(8)], 5),
                "patient": np.repeat([f"p{i}" for i in range(8)], 5),
                "condition": np.repeat(["control"] * 4 + ["treatment"] * 4, 5),
            },
            index=[f"c{i}" for i in range(40)],
        ),
        var=pd.DataFrame(index=["G1", "G2", "G3"]),
    )
    obj.layers["counts"] = obj.X.copy()
    path = tmp_path / "constant_counts.h5ad"
    obj.write_h5ad(path)
    original = path.read_bytes()
    spec = specification(
        path,
        "h5ad",
        [
            task(
                "pseudobulk_de",
                ["Q04"],
                {"config": pseudobulk_config("welch_logcpm")},
                {"data": {"input": "source"}},
            )
        ],
    )
    root = tmp_path / "store"
    record = run_research(spec, root)
    result = read_task_output(root, record["run_id"], "evidence", "table")
    assert len(result) == 3
    assert result.pvals.isna().all()
    assert not result.valid_for_publication_inference.any()
    assert record["execution_status"] == "COMPLETED"
    assert record["tasks"]["evidence"]["status"] == "COMPLETED"
    assert record["scientific_validation"] == "NOT_EVALUATED"
    assert record["feedback"]["research_status"] == "REVIEW_REQUIRED"
    summary = record["tasks"]["evidence"]["summary"]
    assert summary["table"]["noninferential_rows"] == len(result)
    assert summary["design"]["status_counts"] == {"REVIEW": 1}
    actions = record["feedback"]["actions"]
    assert any(
        action["task_id"] == "evidence"
        and action["output"] == "table"
        and action["reason"] == "coverage_or_estimability"
        for action in actions
    )
    assert path.read_bytes() == original
