"""Direct malignancy review validates all state before publishing decisions."""

from copy import deepcopy

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData, read_h5ad

from scLucid.tumor.malignancy.interpretation import apply_malignancy_review


def fixture():
    data = AnnData(
        np.arange(4).reshape(2, 2),
        obs=pd.DataFrame({"sample": ["s0", "s1"], "cluster": ["0", "0"]}, index=["a", "b"]),
    )
    data.layers["counts"] = data.X.copy()
    data.uns["existing"] = {"retain": [1, 2]}
    review = pd.DataFrame(
        {
            "sample": ["s0", "s1"],
            "cluster": ["0", "0"],
            "status": ["malignant", "uncertain"],
            "evidence_note": ["genomic evidence", "conflicting evidence"],
        }
    )
    return data, review


@pytest.mark.parametrize(
    "problem",
    [
        "root_namespace",
        "tumor_namespace",
        "duplicate_review_columns",
        "duplicate_obs_columns",
        "source_key_collision",
        "empty_cell_id",
        "cell_id_collision",
        "empty_output_key",
        "derived_grouping_key",
        "grouping_review_field",
    ],
)
def test_invalid_direct_review_cannot_partially_write(problem):
    data, review = fixture()
    parameters = dict(sample_key="sample", cluster_key="cluster", key_added="call")
    if problem == "root_namespace":
        data.uns["sclucid"] = "invalid"
    elif problem == "tumor_namespace":
        data.uns["sclucid"] = {"tumor": []}
    elif problem == "duplicate_review_columns":
        review = pd.concat([review, review[["evidence_note"]]], axis=1)
    elif problem == "duplicate_obs_columns":
        data.obs = pd.concat(
            [data.obs, pd.DataFrame({"extra": [1, 2]}, index=data.obs_names)], axis=1
        )
        data.obs = pd.concat([data.obs, data.obs[["extra"]]], axis=1)
    elif problem == "source_key_collision":
        data.obs["sample"] = [1, "1"]
        review = review.iloc[:1].copy()
        review["sample"] = "1"
    elif problem == "empty_cell_id":
        data.obs_names = [" ", "b"]
    elif problem == "cell_id_collision":
        data.obs_names = pd.Index([1, "1"], dtype=object)
    elif problem == "empty_output_key":
        parameters["key_added"] = " "
    elif problem == "derived_grouping_key":
        data.obs = data.obs.rename(columns={"sample": "call_evidence"})
        review = review.rename(columns={"sample": "call_evidence"})
        parameters["sample_key"] = "call_evidence"
    elif problem == "grouping_review_field":
        data.obs = data.obs.rename(columns={"sample": "status"})
        parameters["sample_key"] = "status"
    data.obs["call"] = "previous"
    data.obs["call_evidence"] = (
        "old evidence" if problem != "derived_grouping_key" else data.obs["call_evidence"]
    )
    before_obs, before_uns = data.obs.copy(deep=True), deepcopy(data.uns)
    before_review = review.copy(deep=True)
    matrix, counts = data.X, data.layers["counts"]
    with pytest.raises((ValueError, TypeError)):
        apply_malignancy_review(data, review, **parameters)
    pd.testing.assert_frame_equal(data.obs, before_obs)
    pd.testing.assert_frame_equal(review, before_review)
    assert data.uns == before_uns
    assert data.X is matrix and data.layers["counts"] is counts


@pytest.mark.parametrize("note", [{}, [], {"nested": "evidence"}, ["evidence"], 0, False])
def test_evidence_requires_an_actual_nonempty_string(note):
    data, review = fixture()
    review.at[0, "evidence_note"] = note
    before_obs, before_uns = data.obs.copy(deep=True), deepcopy(data.uns)
    with pytest.raises(ValueError, match="evidence_note|string"):
        apply_malignancy_review(data, review, sample_key="sample", cluster_key="cluster")
    pd.testing.assert_frame_equal(data.obs, before_obs)
    assert data.uns == before_uns


def test_view_is_rejected_without_materializing_or_changing_parent():
    parent, review = fixture()
    view = parent[:]
    before_obs, before_uns = parent.obs.copy(deep=True), deepcopy(parent.uns)
    with pytest.raises(ValueError, match="view"):
        apply_malignancy_review(view, review, sample_key="sample", cluster_key="cluster")
    assert view.is_view
    pd.testing.assert_frame_equal(parent.obs, before_obs)
    pd.testing.assert_frame_equal(view.obs, before_obs)
    assert parent.uns == before_uns


def test_numeric_review_keys_roundtrip_and_replace_evidence_without_mutation(tmp_path):
    data, review = fixture()
    data.obs["sample"] = ["0", "1"]
    review["sample"] = [0, 1]
    review["cluster"] = 0
    original = review.copy(deep=True)
    apply_malignancy_review(data, review, sample_key="sample", cluster_key="cluster")
    revised = review.copy(deep=True)
    revised["status"] = ["non_malignant", "uncertain"]
    revised["evidence_note"] = ["new genomic review", "still unresolved"]
    returned = apply_malignancy_review(data, revised, sample_key="sample", cluster_key="cluster")
    assert data.obs.malignancy_status.tolist() == ["non_malignant", "uncertain"]
    assert data.obs.malignancy_status_evidence.tolist() == revised.evidence_note.tolist()
    pd.testing.assert_frame_equal(review, original)
    expected = revised.copy(deep=True)
    expected[["sample", "cluster"]] = expected[["sample", "cluster"]].astype(str)
    pd.testing.assert_frame_equal(returned, expected)
    path = tmp_path / "reviewed.h5ad"
    data.write_h5ad(path)
    restored = read_h5ad(path)
    pd.testing.assert_frame_equal(restored.obs, data.obs)
    pd.testing.assert_frame_equal(
        restored.uns["sclucid"]["tumor"]["malignancy_status_review"]["table"], returned
    )
    np.testing.assert_array_equal(restored.layers["counts"], data.layers["counts"])
