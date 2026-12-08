"""Reviewed annotations remain cell-aligned artifacts, without classifying cells."""

from copy import deepcopy

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData

from scLucid.research.adapters import _adapter
from scLucid.research.identity_adapters import identity_adapters


@pytest.fixture
def study():
    data = AnnData(
        np.arange(8).reshape(4, 2),
        obs=pd.DataFrame(
            {"sample": ["b", "a", "b", "a"], "cluster": ["0", "0", "1", "1"]},
            index=["001", "NA", "c2", "c3"],
        ),
    )
    data.uns["existing"] = {"note": "preserve input"}
    review = pd.DataFrame(
        {
            "sample": ["a", "a", "b", "b"],
            "cluster": ["0", "1", "0", "1"],
            "label": ["T", "B", "Unknown", "B"],
            "status": ["accepted", "accepted", "uncertain", "accepted"],
            "evidence_note": ["review T", "review B", "mixed evidence", "review B"],
        }
    )
    return data, review


def test_adapter_declarations_require_explicit_parameters():
    adapters = identity_adapters(_adapter)
    assert set(adapters) == {"identity_review", "malignancy_review"}
    for name, adapter in adapters.items():
        assert adapter.obs_only
        assert adapter.inputs == {"data": "h5ad", "review": "table"}
        assert adapter.outputs == {
            "annotations": "cell_annotations",
            "review": "table",
            "audit": "json",
        }
        with pytest.raises(ValueError, match="Declare scientific"):
            adapter.validate({})
        adapter.validate(dict(sample_key="sample", cluster_key="cluster", key_added=name))
    assert adapters["identity_review"].questions == ("Q01",)
    assert adapters["malignancy_review"].questions == ("Q02",)


def test_identity_adapter_retains_full_obs_and_explicit_status_without_mutation(study):
    data, review = study
    original_obs, original_uns = data.obs.copy(deep=True), deepcopy(data.uns)
    result = identity_adapters(_adapter)["identity_review"].function(
        data, review, sample_key="sample", cluster_key="cluster", key_added="identity"
    )
    table = result["annotations"]
    assert table.cell_id.tolist() == ["001", "NA", "c2", "c3"]
    assert table.identity.tolist() == ["Unknown", "T", "B", "B"]
    assert table.identity_status.tolist() == ["uncertain", "accepted", "accepted", "accepted"]
    assert table.identity_evidence.iloc[0] == "mixed evidence"
    pd.testing.assert_frame_equal(
        table.set_index("cell_id")[["sample", "cluster"]].rename_axis(None), original_obs
    )
    assert result["audit"]["applied_columns"] == [
        "identity",
        "identity_status",
        "identity_evidence",
    ]
    assert result["audit"]["scientific_validation"] == "NOT_EVALUATED"
    assert result["audit"]["source"] == "manual_review"
    pd.testing.assert_frame_equal(data.obs, original_obs)
    assert data.uns == original_uns


def test_review_chain_retains_identity_and_three_state_malignancy(study):
    data, review = study
    adapters = identity_adapters(_adapter)
    identity = adapters["identity_review"].function(
        data, review, sample_key="sample", cluster_key="cluster", key_added="identity"
    )
    # Simulate the runtime's explicit, cell-aligned overlay without any expression copy.
    updated = AnnData(obs=identity["annotations"].set_index("cell_id"))
    malignancy = review.drop(columns="label").copy()
    malignancy["status"] = ["non_malignant", "non_malignant", "uncertain", "malignant"]
    result = adapters["malignancy_review"].function(
        updated,
        malignancy,
        sample_key="sample",
        cluster_key="cluster",
        key_added="malignancy_status",
    )
    table = result["annotations"]
    assert table.malignancy_status.tolist() == [
        "uncertain",
        "non_malignant",
        "malignant",
        "non_malignant",
    ]
    assert table.identity_status.tolist() == identity["annotations"].identity_status.tolist()
    assert result["audit"]["applied_columns"] == ["malignancy_status", "malignancy_status_evidence"]
    assert result["audit"]["status_counts"] == {"uncertain": 1, "non_malignant": 2, "malignant": 1}
    assert "malignancy_status" not in updated.obs


@pytest.mark.parametrize("name", ["identity_review", "malignancy_review"])
def test_failed_review_does_not_mutate_original(study, name):
    data, review = study
    if name == "malignancy_review":
        review = review.drop(columns="label")
        review["status"] = "uncertain"
    review = review.iloc[1:]
    original_obs, original_uns = data.obs.copy(deep=True), deepcopy(data.uns)
    with pytest.raises(ValueError):
        identity_adapters(_adapter)[name].function(
            data, review, sample_key="sample", cluster_key="cluster", key_added="reviewed"
        )
    pd.testing.assert_frame_equal(data.obs, original_obs)
    assert data.uns == original_uns


def test_adapter_does_not_overwrite_cell_identifiers(study):
    data, review = study
    with pytest.raises(ValueError, match="cell_id"):
        identity_adapters(_adapter)["identity_review"].function(
            data, review, sample_key="sample", cluster_key="cluster", key_added="cell_id"
        )


def test_identity_adapter_applies_only_explicit_lineage_and_cluster_scope(study):
    data, _ = study
    review = pd.DataFrame(
        {
            "cluster": ["0", "1"],
            "label": ["T", "B"],
            "status": ["uncertain", "accepted"],
            "evidence_note": ["conflicting T", "review B"],
            "reviewed_lineage": ["immune", "immune"],
        }
    )
    result = identity_adapters(_adapter)["identity_review"].function(
        data,
        review,
        sample_key=None,
        cluster_key="cluster",
        key_added="identity",
        lineage_col="reviewed_lineage",
    )
    assert result["annotations"].identity_lineage.eq("immune").all()
    assert result["annotations"].identity_status.tolist() == [
        "uncertain",
        "uncertain",
        "accepted",
        "accepted",
    ]
    assert result["audit"]["applied_columns"][-1] == "identity_lineage"


@pytest.mark.parametrize("problem", ["collision", "numeric_note", "derived_key_collision"])
def test_malignancy_adapter_checks_unambiguous_review_state(study, problem):
    data, review = study
    review = review.drop(columns="label")
    review["status"] = "uncertain"
    parameters = dict(sample_key="sample", cluster_key="cluster", key_added="reviewed")
    if problem == "collision":
        data.obs["sample"] = [1, "1", "b", "b"]
    elif problem == "numeric_note":
        review.loc[0, "evidence_note"] = 123
    else:
        data.obs = data.obs.rename(columns={"sample": "reviewed_evidence"})
        review = review.rename(columns={"sample": "reviewed_evidence"})
        parameters["sample_key"] = "reviewed_evidence"
    before = data.obs.copy(deep=True)
    with pytest.raises(ValueError):
        identity_adapters(_adapter)["malignancy_review"].function(data, review, **parameters)
    pd.testing.assert_frame_equal(data.obs, before)


@pytest.mark.parametrize(
    "name,key_added,existing_column",
    [
        ("identity_review", "identity", "identity_lineage"),
        ("identity_review", "patient", "patient"),
        ("malignancy_review", "patient", "patient"),
        ("identity_review", "reviewed", "reviewed_status"),
        ("malignancy_review", "reviewed_status", "reviewed_status"),
        ("identity_review", "reviewed", "reviewed_evidence"),
        ("malignancy_review", "reviewed", "reviewed_evidence"),
        ("identity_review", "reviewed", "reviewed_lineage"),
    ],
)
def test_adapter_requires_new_output_columns(study, name, key_added, existing_column):
    data, review = study
    data.obs[existing_column] = ["original_a", "original_a", "original_b", "original_b"]
    parameters = dict(sample_key="sample", cluster_key="cluster", key_added=key_added)
    if name == "malignancy_review":
        review = review.drop(columns="label")
        review["status"] = "uncertain"
    elif existing_column.endswith("_lineage") and key_added != "identity":
        review["reviewed_lineage"] = "immune"
        parameters["lineage_col"] = "reviewed_lineage"
    before_obs, before_uns = data.obs.copy(deep=True), deepcopy(data.uns)
    before_matrix = data.X.copy()
    before_review = review.copy(deep=True)
    with pytest.raises(ValueError, match="new output columns"):
        identity_adapters(_adapter)[name].function(data, review, **parameters)
    pd.testing.assert_frame_equal(data.obs, before_obs)
    pd.testing.assert_frame_equal(review, before_review)
    np.testing.assert_array_equal(data.X, before_matrix)
    assert data.uns == before_uns
