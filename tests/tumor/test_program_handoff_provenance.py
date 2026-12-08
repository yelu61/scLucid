"""Frozen discoveries and measurement definitions retain their actual source roles."""

import json

import numpy as np
import pandas as pd
import pytest

from scLucid.tumor.meta_programs import derive_meta_programs
from scLucid.tumor.program_annotation import freeze_program_reference, load_program_reference
from scLucid.tumor.program_features import build_program_sample_features
from scLucid.tumor.programs import run_malignant_programs
from scLucid.tumor.programs_joint import project_malignant_programs, run_joint_malignant_programs
from tests.tumor.test_programs import mixture, settings
from tests.tumor.test_programs_joint_meta import (
    cohort,
    joint_kwargs,
    local_model,
    projection_kwargs,
)


def test_joint_freeze_keeps_declared_discovery_patients_excluded_from_fit(tmp_path):
    data = cohort()
    # Multiple specimens of a fitted patient are not incomplete patient roles.
    data.obs.loc[data.obs.index[data.obs.patient.eq("p0")][:60], "sample"] = "s0_second"
    data.obs.loc[data.obs.patient.eq("p2"), "malignant"] = False
    data.obs.loc[data.obs.index[data.obs.patient.eq("p2")][:5], "malignant"] = True
    options = joint_kwargs(data, tmp_path / "joint")
    options["discovery_patients"] = ["p0", "p1", "p2"]
    fit = run_joint_malignant_programs(data, **options)
    assert fit["eligibility"].loc["p2", "n_fit"] == 0
    source = tmp_path / "joint" / "analysis.json"
    before = source.read_bytes()
    frozen = freeze_program_reference(
        tmp_path / "joint", output_dir=tmp_path / "reference", definition_note="Discovery roles"
    )
    cfg = frozen["manifest"]["settings"]
    assert cfg["discovery_patient_ids"] == ["p0", "p1", "p2"]
    assert cfg["discovery_roles_recorded"] is True
    assert set(frozen["membership"].patient_id) == {"p0", "p1"}
    assert source.read_bytes() == before
    restored = load_program_reference(tmp_path / "reference")
    assert restored["manifest"]["settings"]["discovery_patient_ids"] == cfg["discovery_patient_ids"]


def test_joint_without_declared_roles_never_implies_complete_discovery_provenance(tmp_path):
    data = cohort()
    run_joint_malignant_programs(data, **joint_kwargs(data, tmp_path / "joint"))
    source = tmp_path / "joint" / "analysis.json"
    manifest = json.loads(source.read_text())
    del manifest["settings"]["discovery_patients"]
    source.write_text(json.dumps(manifest))
    frozen = freeze_program_reference(
        tmp_path / "joint", output_dir=tmp_path / "reference", definition_note="Legacy source"
    )
    cfg = frozen["manifest"]["settings"]
    assert cfg["discovery_patient_ids"] == ["p0", "p1"]
    assert cfg["discovery_roles_recorded"] is False


@pytest.fixture
def fitted_reference(tmp_path):
    data, _, _ = mixture()
    run_malignant_programs(data, **settings(data, tmp_path / "fit"))
    reference = freeze_program_reference(
        tmp_path / "fit", output_dir=tmp_path / "reference", definition_note="Real NMF fixture"
    )
    return data, tmp_path / "reference", reference


def test_single_reference_retains_real_patient_and_loads_legacy_metadata(fitted_reference):
    _, directory, reference = fitted_reference
    cfg = reference["manifest"]["settings"]
    assert cfg["discovery_patient_ids"] == ["p1"]
    assert cfg["discovery_roles_recorded"] is True
    path = directory / "analysis.json"
    manifest = json.loads(path.read_text())
    del manifest["settings"]["discovery_patient_ids"]
    del manifest["settings"]["discovery_roles_recorded"]
    path.write_text(json.dumps(manifest))
    loaded = load_program_reference(directory)
    assert "discovery_roles_recorded" not in loaded["manifest"]["settings"]


@pytest.mark.parametrize("patient,recorded", [("p2", True), ("__pooled__", False)])
def test_meta_reference_recovers_real_local_patient_roles(tmp_path, patient, recorded):
    paths = [
        local_model(tmp_path / "a", "p1", "s1", [[10, 9, 0, 0], [0, 0, 10, 0]]),
        local_model(tmp_path / "b", patient, "s2", [[10, 9, 0, 0], [0, 0, 0, 10]]),
    ]
    derive_meta_programs(paths, output_dir=tmp_path / "meta", min_shared_genes=2)
    frozen = freeze_program_reference(
        tmp_path / "meta", output_dir=tmp_path / "reference", definition_note="Source-local roles"
    )
    cfg = frozen["manifest"]["settings"]
    assert cfg["discovery_roles_recorded"] is recorded
    assert cfg["discovery_patient_ids"] == (["p1", "p2"] if recorded else ["p1"])


def test_query_assay_changes_feature_definition_even_when_numbers_match(fitted_reference, tmp_path):
    data, reference, _ = fitted_reference
    outputs = {}
    for label, assay in [("same", "synthetic counts"), ("cross", "synthetic nuclei")]:
        kwargs = projection_kwargs(reference, tmp_path / label)
        kwargs["assay"] = assay
        if label == "cross":
            kwargs.update(
                allow_assay_mismatch=True, assay_transfer_reason="Explicit measurement comparison"
            )
        projection = project_malignant_programs(data, **kwargs)
        features = build_program_sample_features(
            tmp_path / label, reference_dir=reference, output_dir=tmp_path / f"{label}_features"
        )
        outputs[label] = projection, features
    pd.testing.assert_frame_equal(
        outputs["same"][0]["usage_fraction"], outputs["cross"][0]["usage_fraction"]
    )
    same = outputs["same"][1]["manifest"]["settings"]
    cross = outputs["cross"][1]["manifest"]["settings"]
    assert same["feature_definition"] != cross["feature_definition"]
    assert same["reference_assay"] == cross["reference_assay"] == "synthetic counts"
    assert same["query_assay"] == "synthetic counts"
    assert cross["query_assay"] == "synthetic nuclei"
    assert cross["cross_assay_projection"] is True
    assert cross["allow_assay_mismatch"] is True
    assert cross["assay_transfer_reason"] == "Explicit measurement comparison"
    np.testing.assert_allclose(
        outputs["same"][1]["features"].mean_usage_fraction,
        outputs["cross"][1]["features"].mean_usage_fraction,
    )


def test_legacy_same_assay_projection_has_explicit_compatible_defaults(fitted_reference, tmp_path):
    data, reference, _ = fitted_reference
    project_malignant_programs(data, **projection_kwargs(reference, tmp_path / "projection"))
    first = build_program_sample_features(
        tmp_path / "projection", reference_dir=reference, output_dir=tmp_path / "first"
    )
    path = tmp_path / "projection" / "analysis.json"
    manifest = json.loads(path.read_text())
    for key in [
        "reference_assay",
        "query_assay",
        "cross_assay_projection",
        "allow_assay_mismatch",
        "assay_transfer_reason",
    ]:
        del manifest["settings"][key]
    path.write_text(json.dumps(manifest))
    legacy = build_program_sample_features(
        tmp_path / "projection", reference_dir=reference, output_dir=tmp_path / "legacy"
    )
    cfg = legacy["manifest"]["settings"]
    assert cfg["reference_assay"] == cfg["query_assay"] == "synthetic counts"
    assert cfg["cross_assay_projection"] is False
    assert cfg["allow_assay_mismatch"] is False
    assert cfg["assay_transfer_reason"] is None
    assert cfg["feature_definition"] == first["manifest"]["settings"]["feature_definition"]
