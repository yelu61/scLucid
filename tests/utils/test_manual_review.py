"""Tests for manual review finalization helpers."""

import numpy as np
from anndata import AnnData

from scLucid.utils import finalize_manual_review_summary


def test_finalize_manual_review_summary_writes_contract(tmp_path):
    adata = AnnData(np.ones((3, 2)))
    summary = finalize_manual_review_summary(
        adata,
        module="qc",
        workflow_name="manual_test",
        steps=["qc_metrics", "filtering"],
        config={"sample_key": "sampleID"},
        summary={"custom_note": "reviewed"},
        save_dir=tmp_path,
        warnings=["manual warning"],
    )

    qc_ns = adata.uns["sclucid"]["qc"]
    assert qc_ns["workflow_config"] == {"sample_key": "sampleID"}
    assert qc_ns["steps_executed"] == ["qc_metrics", "filtering"]
    assert qc_ns["review_summary"] is summary
    assert summary["module"] == "qc"
    assert summary["workflow_name"] == "manual_test"
    assert summary["steps_executed"] == ["qc_metrics", "filtering"]
    assert summary["data_shape"] == {"n_cells": 3, "n_genes": 2}
    assert summary["warnings"] == ["manual warning"]
    assert summary["data"]["custom_note"] == "reviewed"
    assert (tmp_path / "qc_review_summary.json").exists()
    assert (tmp_path / "qc_review_summary.md").exists()


def _qc_flagged_pair():
    """Small before/after pair where `low_quality` flags mark removal."""
    import pandas as pd

    before = AnnData(np.ones((4, 3)))
    before.obs_names = [f"c{i}" for i in range(4)]
    before.var_names = [f"g{i}" for i in range(3)]
    before.obs["low_quality"] = pd.Series([True, False, False, True], index=before.obs_names)
    before.obs["sample"] = ["s1", "s1", "s2", "s2"]
    after = before[~before.obs["low_quality"]].copy()
    return before, after


def test_qc_review_candidate_happy_path():
    from scLucid.utils import qc_review_candidate

    before, after = _qc_flagged_pair()
    candidate = qc_review_candidate(
        before, after, criteria=["low_quality"], sample_key="sample"
    )
    assert candidate["status"] == "pending_review"
    assert candidate["n_input_cells"] == 4
    assert candidate["n_retained_cells"] == 2
    assert candidate["review_hash"]
    assert "low_quality" in candidate["obs_columns"]


def test_qc_review_candidate_rejects_mismatched_retention():
    import pytest

    from scLucid.utils import qc_review_candidate

    before, _ = _qc_flagged_pair()
    wrong_after = before[before.obs_names[:3]].copy()  # keeps a flagged cell
    with pytest.raises(ValueError, match="rerun filtering"):
        qc_review_candidate(before, wrong_after, criteria=["low_quality"])


def test_qc_review_candidate_rejects_na_flags():
    import pytest

    from scLucid.utils import qc_review_candidate

    before, after = _qc_flagged_pair()
    before.obs["low_quality"] = before.obs["low_quality"].astype(object)
    before.obs.loc["c1", "low_quality"] = None
    with pytest.raises(ValueError, match="complete booleans"):
        qc_review_candidate(before, after, criteria=["low_quality"])


def test_approve_qc_review_binds_hash_reviewer_reason():
    import pytest

    from scLucid.utils import approve_qc_review, qc_review_candidate

    before, after = _qc_flagged_pair()
    candidate = qc_review_candidate(before, after, criteria=["low_quality"])

    with pytest.raises(ValueError, match="QC review required"):
        approve_qc_review(candidate, reviewed_hash="stale", reviewer="rev", reason="ok")
    with pytest.raises(ValueError, match="QC review required"):
        approve_qc_review(
            candidate, reviewed_hash=candidate["review_hash"], reviewer="", reason="ok"
        )

    approved = approve_qc_review(
        candidate, reviewed_hash=candidate["review_hash"], reviewer="rev", reason="ok"
    )
    assert approved["status"] == "reviewed"
    assert approved["reviewer"] == "rev"
    assert approved["approved_at_utc"]


def test_require_qc_review_detects_post_approval_changes():
    import pytest

    from scLucid.utils import approve_qc_review, qc_review_candidate, require_qc_review

    before, after = _qc_flagged_pair()
    candidate = qc_review_candidate(before, after, criteria=["low_quality"])
    approved = approve_qc_review(
        candidate, reviewed_hash=candidate["review_hash"], reviewer="rev", reason="ok"
    )

    with pytest.raises(ValueError, match="completed QC review"):
        require_qc_review(after)

    after.uns["qc_review"] = approved
    review = require_qc_review(after)
    assert review["status"] == "reviewed"

    tampered = after[after.obs_names[:1]].copy()  # drop a cell after approval
    tampered.uns["qc_review"] = approved
    with pytest.raises(ValueError, match="changed after review"):
        require_qc_review(tampered)


def test_qc_review_binds_counts_and_latest_input_after_h5ad_roundtrip(tmp_path):
    import pytest
    from anndata import read_h5ad

    from scLucid.utils import approve_qc_review, qc_review_candidate, require_qc_review

    before, after = _qc_flagged_pair()
    candidate = qc_review_candidate(before, after, criteria=["low_quality"], sample_key="sample")
    after.uns["qc_review"] = approve_qc_review(
        candidate, reviewed_hash=candidate["review_hash"], reviewer="test", reason="fixture"
    )
    path = tmp_path / "cleaned.h5ad"
    after.write_h5ad(path)
    restored = read_h5ad(path)
    require_qc_review(restored, current_input=before)
    restored.X[0, 0] += 1
    with pytest.raises(ValueError, match="changed after review"):
        require_qc_review(restored)
    before.X[0, 0] += 1  # Even a removed cell belongs to the reviewed input.
    with pytest.raises(ValueError, match="QC input changed"):
        require_qc_review(after, current_input=before)


def test_changed_qc_decision_invalidates_downstream_even_with_same_retained_cells():
    import pytest

    from scLucid.utils import approve_qc_review, qc_review_candidate, require_qc_review

    before, cleaned = _qc_flagged_pair()
    candidate = qc_review_candidate(
        before, cleaned, criteria=["low_quality"], config={"threshold": 2}
    )
    cleaned.uns["qc_review"] = approve_qc_review(
        candidate, reviewed_hash=candidate["review_hash"], reviewer="test", reason="first decision"
    )
    downstream = cleaned.copy()
    revised = qc_review_candidate(
        before, cleaned, criteria=["low_quality"], config={"threshold": 3}
    )
    cleaned.uns["qc_review"] = approve_qc_review(
        revised, reviewed_hash=revised["review_hash"], reviewer="test", reason="revised decision"
    )
    with pytest.raises(ValueError, match="QC decision changed"):
        require_qc_review(downstream, current_input=before, current_cleaned=cleaned)


def test_candidate_rejects_changed_counts_before_approval():
    import pytest

    from scLucid.utils import qc_review_candidate

    before, after = _qc_flagged_pair()
    after.X[0, 0] += 1
    with pytest.raises(ValueError, match="differ from the input subset"):
        qc_review_candidate(before, after, criteria=["low_quality"])
