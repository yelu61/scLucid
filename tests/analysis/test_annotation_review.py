"""Explicit annotation reviews preserve uncertain states and apply atomically."""

from copy import deepcopy

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData, read_h5ad

from scLucid.analysis.annotation.manual_review import apply_annotation_review


def fixture():
    data = AnnData(
        np.arange(8).reshape(4, 2),
        obs=pd.DataFrame(
            {"sample": ["b", "a", "b", "a"], "cluster": ["0", "0", "1", "1"]},
            index=["001", "NA", "c2", "c3"],
        ),
    )
    data.layers["counts"] = data.X.copy()
    data.uns["existing"] = {"source": "original"}
    review = pd.DataFrame(
        {
            "sample": ["a", "a", "b", "b"],
            "cluster": ["0", "1", "0", "1"],
            "label": ["T", "B", "T candidate", "B"],
            "status": ["accepted", "accepted", "uncertain", "accepted"],
            "evidence_note": ["review A", "review B", "conflicting evidence", "review B"],
            "reviewed_lineage": ["immune"] * 4,
        }
    )
    return data, review


def test_explicit_review_preserves_alignment_uncertainty_and_roundtrip(tmp_path):
    data, review = fixture()
    original_review = review.copy(deep=True)
    matrix = data.X.copy()
    returned = apply_annotation_review(
        data,
        review,
        sample_key="sample",
        cluster_key="cluster",
        key_added="identity",
        lineage_col="reviewed_lineage",
    )
    assert data.obs.identity.tolist() == ["T candidate", "T", "B", "B"]
    assert data.obs.identity_status.tolist() == ["uncertain", "accepted", "accepted", "accepted"]
    assert data.obs.identity_evidence.iloc[0] == "conflicting evidence"
    assert data.obs.identity_lineage.eq("immune").all()
    assert "cell_compartment" not in data.obs
    pd.testing.assert_frame_equal(review, original_review)
    pd.testing.assert_frame_equal(returned, review)
    np.testing.assert_array_equal(data.X, matrix)
    np.testing.assert_array_equal(data.layers["counts"], matrix)
    record = data.uns["sclucid"]["analysis"]["annotation"]["identity_review"]
    assert record["source"] == "manual_review"
    assert record["scientific_validation"] == "NOT_EVALUATED"
    data.write_h5ad(tmp_path / "reviewed.h5ad")
    restored = read_h5ad(tmp_path / "reviewed.h5ad")
    assert restored.obs_names.tolist() == ["001", "NA", "c2", "c3"]
    pd.testing.assert_frame_equal(restored.obs, data.obs)
    pd.testing.assert_frame_equal(
        restored.uns["sclucid"]["analysis"]["annotation"]["identity_review"]["table"], returned
    )


def test_cluster_only_review_has_no_inferred_lineage():
    data, _ = fixture()
    review = pd.DataFrame(
        {
            "cluster": [1, 0],
            "label": ["B", "T"],
            "status": ["accepted", "uncertain"],
            "evidence_note": ["review B", "review T"],
        }
    )
    apply_annotation_review(data, review, cluster_key="cluster", key_added="identity")
    assert data.obs.identity.tolist() == ["T", "T", "B", "B"]
    assert data.obs.identity_status.tolist() == ["uncertain", "uncertain", "accepted", "accepted"]
    assert "identity_lineage" not in data.obs


@pytest.mark.parametrize(
    "problem",
    [
        "missing",
        "extra",
        "duplicate",
        "missing_column",
        "duplicate_column",
        "null_label",
        "empty_label",
        "numeric_label",
        "bad_status",
        "boolean_status",
        "empty_note",
        "null_key",
        "empty_key",
        "review_key_collision",
        "obs_key_collision",
        "duplicate_cells",
        "empty_cells",
        "bad_namespace",
        "key_collision",
        "derived_key_collision",
        "bad_lineage",
        "empty_output_key",
    ],
)
def test_invalid_review_preserves_all_input_state(problem):
    data, review = fixture()
    data.obs["identity"] = "previous"
    data.obs["identity_status"] = "uncertain"
    parameters = dict(sample_key="sample", cluster_key="cluster", key_added="identity")
    if problem == "missing":
        review = review.iloc[1:].copy()
    elif problem == "extra":
        review.loc[0, "sample"] = "absent"
    elif problem == "duplicate":
        review = pd.concat([review, review.iloc[[0]]])
    elif problem == "missing_column":
        review = review.drop(columns="status")
    elif problem == "duplicate_column":
        review = pd.concat([review, review[["label"]]], axis=1)
    elif problem == "null_label":
        review.loc[0, "label"] = None
    elif problem == "empty_label":
        review.loc[0, "label"] = " "
    elif problem == "numeric_label":
        review.loc[0, "label"] = 1
    elif problem == "bad_status":
        review.loc[0, "status"] = "needs_review"
    elif problem == "boolean_status":
        review.loc[0, "status"] = False
    elif problem == "empty_note":
        review.loc[0, "evidence_note"] = "\t"
    elif problem == "null_key":
        review.loc[0, "sample"] = None
    elif problem == "empty_key":
        review.loc[0, "sample"] = " "
    elif problem == "review_key_collision":
        review["sample"] = [1, "1", "b", "b"]
    elif problem == "obs_key_collision":
        data.obs["sample"] = [1, "1", "b", "b"]
    elif problem == "duplicate_cells":
        data.obs_names = ["c", "c", "d", "e"]
    elif problem == "empty_cells":
        data = data[:0].copy()
    elif problem == "bad_namespace":
        data.uns["sclucid"] = {"analysis": "invalid"}
    elif problem == "key_collision":
        parameters["key_added"] = "sample"
    elif problem == "derived_key_collision":
        data.obs = data.obs.rename(columns={"sample": "identity_evidence"})
        review = review.rename(columns={"sample": "identity_evidence"})
        parameters["sample_key"] = "identity_evidence"
    elif problem == "bad_lineage":
        parameters["lineage_col"] = "reviewed_lineage"
        review.loc[0, "reviewed_lineage"] = ""
    elif problem == "empty_output_key":
        parameters["key_added"] = " "
    before_obs, before_uns = data.obs.copy(deep=True), deepcopy(data.uns)
    before_matrix = data.X.copy()
    with pytest.raises((ValueError, TypeError)):
        apply_annotation_review(data, review, **parameters)
    pd.testing.assert_frame_equal(data.obs, before_obs)
    assert data.uns == before_uns
    np.testing.assert_array_equal(data.X, before_matrix)


def test_reapplying_identity_without_lineage_clears_previous_same_key_lineage(tmp_path):
    data, review = fixture()
    apply_annotation_review(
        data,
        review,
        sample_key="sample",
        cluster_key="cluster",
        key_added="identity",
        lineage_col="reviewed_lineage",
    )
    revised = review.drop(columns="reviewed_lineage").copy(deep=True)
    revised["label"] = ["Epithelial", "Fibroblast", "Epithelial", "Fibroblast"]
    original = revised.copy(deep=True)
    apply_annotation_review(
        data, revised, sample_key="sample", cluster_key="cluster", key_added="identity"
    )
    assert "identity_lineage" not in data.obs
    assert data.obs.identity.tolist() == ["Epithelial", "Epithelial", "Fibroblast", "Fibroblast"]
    record = data.uns["sclucid"]["analysis"]["annotation"]["identity_review"]
    assert record["lineage_col"] == ""
    assert "identity_lineage" not in record["applied_columns"]
    pd.testing.assert_frame_equal(revised, original)
    path = tmp_path / "identity_revision.h5ad"
    data.write_h5ad(path)
    restored = read_h5ad(path)
    assert "identity_lineage" not in restored.obs
    pd.testing.assert_frame_equal(restored.obs, data.obs)


def test_identity_review_rejects_view_without_materializing_or_changing_parent():
    parent, review = fixture()
    view = parent[:]
    before_obs, before_uns = parent.obs.copy(deep=True), deepcopy(parent.uns)
    with pytest.raises(ValueError, match="view"):
        apply_annotation_review(view, review, sample_key="sample", cluster_key="cluster")
    assert view.is_view
    pd.testing.assert_frame_equal(parent.obs, before_obs)
    pd.testing.assert_frame_equal(view.obs, before_obs)
    assert parent.uns == before_uns


def test_identity_review_rejects_cell_id_string_collisions_atomically():
    data, review = fixture()
    data.obs_names = pd.Index([1, "1", "c2", "c3"], dtype=object)
    before_obs, before_uns = data.obs.copy(deep=True), deepcopy(data.uns)
    with pytest.raises(ValueError, match="identifiers|IDs"):
        apply_annotation_review(data, review, sample_key="sample", cluster_key="cluster")
    pd.testing.assert_frame_equal(data.obs, before_obs)
    assert data.uns == before_uns
