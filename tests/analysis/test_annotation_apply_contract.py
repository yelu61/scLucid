"""Annotation application is atomic, conservative and free of stale state."""

from copy import deepcopy

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData, read_h5ad

from scLucid.analysis.annotation import apply_final_annotation, build_annotation_consensus


@pytest.fixture
def cells():
    data = AnnData(
        np.arange(8, dtype=float).reshape(4, 2),
        obs=pd.DataFrame(
            {"cluster": ["0", "0", "1", "1"], "patient": ["p0", "p1", "p0", "p1"]},
            index=["c0", "c1", "c2", "c3"],
        ),
    )
    data.uns["existing"] = {"note": "preserve"}
    return data


def review():
    return pd.DataFrame(
        {
            "cluster": ["0", "1"],
            "final_label": ["T cells", "B cells"],
            "annotation_confidence": [0.9, 0.8],
            "needs_review": [False, True],
            "lineage_label": ["Immune", "Immune"],
            "lineage_confidence": [0.95, 0.85],
            "subtype_label": ["CD8 T", "B cells"],
            "subtype_confidence": [0.8, 0.7],
            "state_label": ["Resting", "Activated"],
            "state_confidence": [0.6, 0.7],
        }
    )


def apply(data, table, **kwargs):
    return apply_final_annotation(data, "cluster", table, key_added="identity", **kwargs)


def assert_unchanged(data, obs, uns, matrix):
    pd.testing.assert_frame_equal(data.obs, obs)
    assert data.uns == uns
    assert data.X is matrix


@pytest.mark.parametrize(
    "mode", ["duplicate", "extra", "collision", "missing_cluster", "duplicate_column"]
)
def test_invalid_review_keys_fail_without_any_mutation(cells, mode):
    table = review()
    if mode == "duplicate":
        table = pd.concat([table, table.iloc[[0]]], ignore_index=True)
    elif mode == "extra":
        table.loc[1, "cluster"] = "unseen"
    elif mode == "collision":
        table["cluster"] = [1, "1"]
    elif mode == "missing_cluster":
        table.loc[1, "cluster"] = pd.NA
    else:
        table = pd.concat([table, table[["lineage_label"]]], axis=1)
    original = table.copy(deep=True)
    obs, uns, matrix = cells.obs.copy(deep=True), deepcopy(cells.uns), cells.X
    with pytest.raises((ValueError, KeyError)):
        apply(cells, table)
    assert_unchanged(cells, obs, uns, matrix)
    pd.testing.assert_frame_equal(table, original)


@pytest.mark.parametrize("bad", ["False", "True", 0, 1, [], {}])
def test_needs_review_accepts_actual_booleans_only(cells, bad):
    table = review().astype({"needs_review": object})
    table.at[0, "needs_review"] = bad
    obs, uns, matrix = cells.obs.copy(deep=True), deepcopy(cells.uns), cells.X
    with pytest.raises(ValueError, match="boolean"):
        apply(cells, table)
    assert_unchanged(cells, obs, uns, matrix)


def test_partial_review_defaults_unmapped_and_missing_status_to_review(cells):
    apply(cells, review())
    partial = pd.DataFrame({"cluster": ["0"], "final_label": ["Monocyte"]})
    original = partial.copy(deep=True)
    assert apply(cells, partial) is cells
    assert cells.obs.identity.tolist() == ["Monocyte", "Monocyte", "Unknown", "Unknown"]
    assert cells.obs.identity_status.eq("needs_review").all()
    assert not any(
        column in cells.obs
        for column in [
            "identity_confidence",
            "identity_lineage",
            "identity_lineage_confidence",
            "identity_subtype",
            "identity_subtype_confidence",
            "identity_state",
            "identity_state_confidence",
        ]
    )
    pd.testing.assert_frame_equal(partial, original)


@pytest.mark.parametrize("label", [None, np.nan, pd.NA, "", " "])
def test_missing_labels_never_become_literal_nan_or_accepted(cells, label):
    table = review()
    table.loc[0, "final_label"] = label
    apply(cells, table)
    assert cells.obs.identity.iloc[0] == "Unknown"
    assert cells.obs.identity_status.iloc[0] == "needs_review"


def test_numeric_cluster_ids_match_and_false_is_only_declared_acceptance(cells, tmp_path):
    table = review()
    table["cluster"] = [0, 1]
    table["needs_review"] = pd.array([False, pd.NA], dtype="boolean")
    original = table.copy(deep=True)
    apply(cells, table)
    assert cells.obs.identity.tolist() == ["T cells", "T cells", "B cells", "B cells"]
    assert cells.obs.identity_status.tolist() == [
        "accepted",
        "accepted",
        "needs_review",
        "needs_review",
    ]
    params = cells.uns["sclucid"]["analysis"]["annotation"]["identity_apply_params"]
    assert params["scientific_review"] == "DECLARED_NOT_INDEPENDENTLY_VERIFIED"
    assert params["scientific_validation"] == "NOT_EVALUATED"
    assert params["status_source"] == "caller_declared_boolean"
    pd.testing.assert_frame_equal(table, original)
    path = tmp_path / "annotations.h5ad"
    cells.write_h5ad(path)
    assert read_h5ad(path).obs.identity_status.tolist() == cells.obs.identity_status.tolist()


def test_missing_hierarchical_labels_and_omitted_confidence_replace_old_values(cells):
    apply(cells, review())
    table = review().drop(columns=["lineage_confidence", "subtype_confidence", "state_confidence"])
    table.loc[0, ["lineage_label", "subtype_label", "state_label"]] = None
    apply(cells, table)
    for layer in ["lineage", "subtype", "state"]:
        assert cells.obs[f"identity_{layer}"].iloc[0] == "Unknown"
        assert f"identity_{layer}_confidence" not in cells.obs


@pytest.mark.parametrize("bad", ["not numeric", np.inf, True])
def test_bad_confidence_fails_before_final_labels_are_written(cells, bad):
    table = review().astype({"state_confidence": object})
    table.loc[0, "state_confidence"] = bad
    obs, uns, matrix = cells.obs.copy(deep=True), deepcopy(cells.uns), cells.X
    with pytest.raises(ValueError, match="confidence|numeric"):
        apply(cells, table)
    assert_unchanged(cells, obs, uns, matrix)


@pytest.mark.parametrize("where", ["sclucid", "analysis", "annotation"])
def test_malformed_namespaces_fail_atomically(cells, where):
    if where == "sclucid":
        cells.uns["sclucid"] = "invalid"
    elif where == "analysis":
        cells.uns["sclucid"] = {"analysis": "invalid"}
    else:
        cells.uns["sclucid"] = {"analysis": {"annotation": "invalid"}}
    obs, uns, matrix = cells.obs.copy(deep=True), deepcopy(cells.uns), cells.X
    with pytest.raises(ValueError, match="namespace"):
        apply(cells, review())
    assert_unchanged(cells, obs, uns, matrix)


@pytest.mark.parametrize(
    "problem",
    [
        "cluster_collision",
        "missing_cluster",
        "duplicate_cells",
        "duplicate_obs_columns",
        "output_grouping",
    ],
)
def test_ambiguous_source_identity_is_rejected(cells, problem):
    if problem == "cluster_collision":
        cells.obs["cluster"] = [0, "0", 1, 1]
    elif problem == "missing_cluster":
        cells.obs.loc["c0", "cluster"] = None
    elif problem == "duplicate_cells":
        cells.obs_names = ["duplicate"] * cells.n_obs
    elif problem == "duplicate_obs_columns":
        cells.obs = pd.concat([cells.obs, cells.obs[["patient"]]], axis=1)
    obs, uns, matrix = cells.obs.copy(deep=True), deepcopy(cells.uns), cells.X
    with pytest.raises((ValueError, KeyError)):
        apply_final_annotation(
            cells,
            "cluster",
            review(),
            key_added="cluster" if problem == "output_grouping" else "identity",
        )
    assert_unchanged(cells, obs, uns, matrix)


def test_consensus_refreshes_lineage_alias_and_then_falls_back_to_current_labels(cells):
    table = review()
    assert (
        build_annotation_consensus(
            cells, "cluster", table, key_added="identity", lineage_key="lineage"
        )
        is table
    )
    assert cells.obs.lineage.eq("Immune").all()
    changed = review()
    changed["lineage_label"] = ["New lineage", "New lineage"]
    build_annotation_consensus(
        cells, "cluster", changed, key_added="identity", lineage_key="lineage"
    )
    assert cells.obs.lineage.eq("New lineage").all()
    minimal = pd.DataFrame({"cluster": ["0", "1"], "final_label": ["A", "B"]})
    build_annotation_consensus(
        cells, "cluster", minimal, key_added="identity", lineage_key="lineage"
    )
    assert cells.obs.lineage.tolist() == ["A", "A", "B", "B"]
    assert "identity_lineage" not in cells.obs
    assert cells.obs.identity_status.eq("needs_review").all()


@pytest.mark.parametrize("alias", ["cluster", "identity_status", "cell_compartment"])
def test_consensus_alias_cannot_overwrite_grouping_or_generated_fields(cells, alias):
    obs, uns, matrix = cells.obs.copy(deep=True), deepcopy(cells.uns), cells.X
    with pytest.raises(ValueError):
        build_annotation_consensus(
            cells, "cluster", review(), key_added="identity", lineage_key=alias
        )
    assert_unchanged(cells, obs, uns, matrix)


def test_consensus_serialization_failure_cannot_leave_applied_labels(cells):
    table = review()
    table["extra_evidence"] = [["a", "b"], "one source"]
    original = table.copy(deep=True)
    obs, uns, matrix = cells.obs.copy(deep=True), deepcopy(cells.uns), cells.X
    with pytest.raises(ValueError):
        build_annotation_consensus(cells, "cluster", table, key_added="identity")
    assert_unchanged(cells, obs, uns, matrix)
    pd.testing.assert_frame_equal(table, original)


@pytest.mark.parametrize(
    "confidence",
    [
        pd.Series([0.8 + 2j, 0.7 + 0j]),
        pd.Series([pd.Timestamp("2020-01-01"), pd.NaT]),
        pd.Series([pd.Timedelta(days=1), pd.NaT]),
    ],
    ids=["complex", "datetime", "timedelta"],
)
def test_nonreal_confidence_is_rejected_without_coercion(cells, confidence):
    table = review()
    table["annotation_confidence"] = confidence
    obs, uns, matrix = cells.obs.copy(deep=True), deepcopy(cells.uns), cells.X
    with pytest.raises(ValueError, match="confidence.*real|real.*confidence"):
        apply(cells, table)
    assert_unchanged(cells, obs, uns, matrix)


@pytest.mark.parametrize("same_key", [True, False])
def test_direct_apply_invalidates_only_its_own_consensus(cells, same_key):
    previous_key = "identity" if same_key else "other_identity"
    build_annotation_consensus(
        cells, "cluster", review(), key_added=previous_key, lineage_key="previous_lineage"
    )
    ns = cells.uns["sclucid"]["analysis"]["annotation"]
    previous_table = ns["annotation_consensus_table"].copy(deep=True)
    previous_params = deepcopy(ns["annotation_consensus_params"])
    ns["unrelated_evidence"] = {"retain": "source"}
    changed = pd.DataFrame({"cluster": ["0", "1"], "final_label": ["Fibroblast", "Endothelial"]})
    apply(cells, changed)
    ns = cells.uns["sclucid"]["analysis"]["annotation"]
    assert cells.obs.identity.tolist() == ["Fibroblast", "Fibroblast", "Endothelial", "Endothelial"]
    assert ns["unrelated_evidence"] == {"retain": "source"}
    if same_key:
        assert "previous_lineage" not in cells.obs
        assert "annotation_consensus_table" not in ns
        assert "annotation_consensus_params" not in ns
    else:
        assert cells.obs.previous_lineage.eq("Immune").all()
        assert cells.obs.other_identity.tolist() == ["T cells", "T cells", "B cells", "B cells"]
        pd.testing.assert_frame_equal(ns["annotation_consensus_table"], previous_table)
        assert ns["annotation_consensus_params"] == previous_params


@pytest.mark.parametrize("nested", [["one"], [], {"source": "one"}, ("one",), np.array(["one"])])
def test_nested_extra_evidence_is_rejected_before_consensus_commit(cells, nested):
    table = review()
    table["extra_evidence"] = pd.Series([nested, "plain evidence"], dtype=object)
    obs, uns, matrix = cells.obs.copy(deep=True), deepcopy(cells.uns), cells.X
    with pytest.raises(ValueError, match="scalar|serializ"):
        build_annotation_consensus(cells, "cluster", table, key_added="identity")
    assert_unchanged(cells, obs, uns, matrix)


def test_consensus_nullable_and_categorical_evidence_roundtrips(cells, tmp_path):
    table = review()
    table["annotation_confidence"] = pd.array([0.9, pd.NA], dtype="Float64")
    table["needs_review"] = pd.array([False, pd.NA], dtype="boolean")
    table["evidence_count"] = pd.array([2, pd.NA], dtype="Int64")
    table["evidence_note"] = pd.array(["manual", pd.NA], dtype="string")
    table["evidence_source"] = pd.Categorical(["manual", None], categories=["manual", "reference"])
    original = table.copy(deep=True)
    assert build_annotation_consensus(cells, "cluster", table, key_added="identity") is table
    pd.testing.assert_frame_equal(table, original)
    assert cells.obs.identity_confidence.iloc[2:].isna().all()
    path = tmp_path / "nullable_consensus.h5ad"
    cells.write_h5ad(path)
    restored = read_h5ad(path)
    saved = restored.uns["sclucid"]["analysis"]["annotation"]["annotation_consensus_table"]
    assert not saved.needs_review.iloc[0]
    assert pd.isna(saved.needs_review.iloc[1])
    assert saved.evidence_count.iloc[0] == 2 and pd.isna(saved.evidence_count.iloc[1])
    assert saved.annotation_confidence.iloc[0] == 0.9 and pd.isna(
        saved.annotation_confidence.iloc[1]
    )
    assert saved.evidence_note.tolist() == ["manual", ""]
    assert saved.evidence_source.dtype == original.evidence_source.dtype
    assert saved.evidence_source.iloc[0] == "manual" and pd.isna(saved.evidence_source.iloc[1])


@pytest.mark.parametrize("operation", ["apply", "consensus"])
def test_mutation_apis_reject_views_before_any_matrix_copy(cells, monkeypatch, operation):
    view = cells[:, :]
    original_obs = cells.obs.copy(deep=True)

    def forbidden(*args, **kwargs):
        raise AssertionError("Annotation must not materialize an AnnData view")

    monkeypatch.setattr(AnnData, "copy", forbidden)
    with pytest.raises(ValueError, match="view"):
        if operation == "apply":
            apply(view, review())
        else:
            build_annotation_consensus(view, "cluster", review(), key_added="identity")
    assert view.is_view
    pd.testing.assert_frame_equal(view.obs, original_obs)
    pd.testing.assert_frame_equal(cells.obs, original_obs)


def test_owned_consensus_keeps_all_expression_objects(cells):
    cells.layers["counts"] = cells.X.copy()
    cells.raw = cells.copy()
    matrix, counts, raw = cells.X, cells.layers["counts"], cells.raw.X
    build_annotation_consensus(cells, "cluster", review(), key_added="identity")
    assert cells.X is matrix
    assert cells.layers["counts"] is counts
    assert cells.raw.X is raw
