"""Reviewed metadata joins bind the source and preserve expression/observation inputs."""

import json

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from scLucid.research.annotations import apply_annotations, read_annotations, write_annotations
from scLucid.research.store import IntegrityError, file_record


@pytest.fixture
def annotated_cells(tmp_path):
    data = ad.AnnData(
        np.array([[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]]),
        obs=pd.DataFrame({"patient": ["p1", "p2", "p2"]}, index=["c1", "c2", "c3"]),
    )
    path = tmp_path / "cells.h5ad"
    data.write_h5ad(path)
    annotations = pd.DataFrame(
        {
            "cell_id": ["c3", "c1", "c2"],
            "reviewed": pd.Categorical(["uncertain", "malignant", "non_malignant"]),
            "patient": ["p2", "p1", "p2"],
        }
    )
    output = tmp_path / "annotations.json"
    write_annotations(output, annotations, source=file_record(path), cells=data.obs_names)
    return data, read_annotations(output), file_record(path), output


def test_annotations_align_by_identifier_and_preserve_source_matrix(annotated_cells):
    data, annotations, source, _ = annotated_cells
    matrix = data.X
    apply_annotations(data, annotations, source=source, columns=["reviewed", "patient"])
    assert data.obs.reviewed.tolist() == ["malignant", "non_malignant", "uncertain"]
    assert data.obs.patient.tolist() == ["p1", "p2", "p2"]
    assert data.X is matrix


@pytest.mark.parametrize(
    "problem",
    [
        "wrong_source",
        "missing_cell",
        "extra_cell",
        "duplicate_cell",
        "wrong_patient",
        "unknown_column",
        "duplicate_column",
    ],
)
def test_annotation_conflicts_fail_atomically(annotated_cells, problem):
    data, annotations, source, _ = annotated_cells
    original = data.obs.copy(deep=True)
    columns = ["reviewed", "patient"]
    if problem == "wrong_source":
        source = {**source, "sha256": "0" * 64}
    if problem == "missing_cell":
        annotations = annotations.iloc[:-1].copy()
    if problem == "extra_cell":
        annotations.loc[0, "cell_id"] = "elsewhere"
    if problem == "duplicate_cell":
        annotations.loc[0, "cell_id"] = annotations.loc[1, "cell_id"]
    if problem == "wrong_patient":
        annotations.loc[0, "patient"] = "p0"
    if problem == "unknown_column":
        columns.append("missing")
    if problem == "duplicate_column":
        columns.append("reviewed")
    with pytest.raises((ValueError, IntegrityError)):
        apply_annotations(data, annotations, source=source, columns=columns)
    pd.testing.assert_frame_equal(data.obs, original)


def test_plain_table_cannot_masquerade_as_bound_annotations(annotated_cells):
    _, _, _, path = annotated_cells
    content = json.loads(path.read_text())
    del content["scLucid_annotations"]
    path.write_text(json.dumps(content))
    with pytest.raises(IntegrityError, match="annotation"):
        read_annotations(path)


def test_sequential_outputs_retain_only_declared_prior_annotations(annotated_cells, tmp_path):
    data, prior, source, _ = annotated_cells
    new = pd.DataFrame({"cell_id": data.obs_names, "identity": ["A", "B", "B"]})
    path = tmp_path / "combined.json"
    write_annotations(
        path,
        new,
        source=source,
        cells=data.obs_names,
        inherited=prior,
        inherited_columns=["reviewed"],
    )
    restored = read_annotations(path)
    assert set(restored) == {"cell_id", "reviewed", "identity"}
    assert restored.set_index("cell_id").loc["c3", "reviewed"] == "uncertain"


def test_identical_missing_metadata_accepts_category_and_nullable_dtypes(annotated_cells, tmp_path):
    data, _, source, _ = annotated_cells
    data.obs["optional"] = pd.Categorical(["p1", None, "p3"])
    frame = pd.DataFrame(
        {"cell_id": data.obs_names, "optional": pd.array(["p1", pd.NA, "p3"], dtype="string")}
    )
    path = tmp_path / "optional.json"
    write_annotations(path, frame, source=source, cells=data.obs_names)
    original = data.obs.copy()
    apply_annotations(data, read_annotations(path), source=source, columns=["optional"])
    pd.testing.assert_frame_equal(data.obs, original)
