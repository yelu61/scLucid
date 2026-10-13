"""GSE236581 metadata contracts without downloading or fabricating expression."""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
from pathlib import Path

import pandas as pd
import pytest

from validation.analysis.prepare_q1_gse236581 import TISSUE_NAMES, prepare


def _samples():
    samples = []
    for patient in range(1, 23):
        code = "II" if patient % 2 else "III"
        samples.extend([(f"CRC{patient:02d}-T-I", "Tumor", "Pre"),
                        (f"CRC{patient:02d}-T-{code}", "Tumor", "Post")])
    # Multiple On biopsies and multiple tissues at the same patient/stage are valid.
    samples.extend([
        ("CRC01-T1-III", "Tumor", "On"), ("CRC01-T2-III", "Tumor", "On"),
        ("CRC02-T-II", "Tumor", "On"), ("CRC01-B-I", "Blood", "Pre"),
        ("CRC01-N-I", "Normal", "Pre"), ("CRC01-TN-I", "TN", "Pre"),
        ("CRC01-LN-II", "LN", "Post"),
    ])
    return samples


def _write_sources(root: Path, samples=None, geo_edit=None, cell_edit=None):
    samples = _samples() if samples is None else samples
    cell_rows, geo_rows = [], []
    for i, (sample, tissue, stage) in enumerate(samples):
        patient, _, time = sample.split("-")
        patient = patient.replace("CRC", "P", 1)
        for cell in range(2):
            cell_rows.append([f"{sample}_BARCODE{cell}", "SeuratProject", "2", "1",
                              sample, patient, time, tissue, "T", "CD8"])
        geo_rows.append({"accession": f"GSM{7558328 + i}", "title": sample.replace("CRC", "P", 1),
                         "patientid": patient, "tissue": TISSUE_NAMES[tissue], "stage": stage})
    if geo_edit:
        geo_edit(geo_rows)
    if cell_edit:
        cell_edit(cell_rows)
    metadata, soft = root / "metadata.txt.gz", root / "family.soft.gz"
    with gzip.open(metadata, "wt") as stream:
        writer = csv.writer(stream, delimiter=" ", quoting=csv.QUOTE_ALL)
        writer.writerow(["orig.ident", "nCount_RNA", "nFeature_RNA", "Ident", "Patient",
                         "Treatment", "Tissue", "MajorCellType", "SubCellType"])
        writer.writerows(cell_rows)
    with gzip.open(soft, "wt") as stream:
        stream.write("^SERIES = GSE236581\n")
        for row in geo_rows:
            stream.write(f"!Series_sample_id = {row['accession']}\n")
        for row in geo_rows:
            stream.write(
                f"^SAMPLE = {row['accession']}\n!Sample_geo_accession = {row['accession']}\n"
                f"!Sample_title = {row['title']}\n"
                f"!Sample_characteristics_ch1 = tissue: {row['tissue']}\n"
                f"!Sample_characteristics_ch1 = patientid: {row['patientid']}\n"
                f"!Sample_characteristics_ch1 = treatment stage: {row['stage']}\n"
            )
    return metadata, soft


def test_official_stage_not_roman_code_controls_pairs_and_tissues_remain_separate(tmp_path):
    metadata, soft = _write_sources(tmp_path)
    out = tmp_path / "new"
    summary = prepare(metadata, soft, out)
    inventory = pd.read_csv(out / "all_sample_inventory.tsv", sep="\t").set_index("sample_id")
    candidates = pd.read_csv(out / "tumor_pre_post_sample_candidates.tsv", sep="\t")
    pairs = pd.read_csv(out / "tumor_pre_post_pair_candidates.tsv", sep="\t")
    assert inventory.loc["CRC01-T-II", "treatment_stage"] == "Post"
    assert inventory.loc["CRC02-T-II", "treatment_stage"] == "On"
    assert inventory.loc["CRC02-T-III", "treatment_stage"] == "Post"
    assert inventory.loc["CRC01-T1-III", "treatment_stage"] == "On"
    assert inventory.loc["CRC01-T2-III", "treatment_stage"] == "On"
    assert inventory.loc["CRC01-B-I", "metadata_tissue_raw"] == "Blood"
    assert inventory.loc["CRC01-B-I", "tissue"] == "Peripheral blood"
    assert inventory.loc["CRC01-N-I", "tissue"] == "Adjacent normal tissue"
    assert inventory.loc["CRC01-TN-I", "tissue"] == "TN"
    assert inventory.loc["CRC01-LN-II", "tissue"] == "LN"
    assert len(candidates) == 44 and len(pairs) == 22
    assert candidates.tissue.eq("Tumor").all()
    assert not candidates.duplicated(["patient_id", "treatment_stage"]).any()
    assert summary["n_metadata_pair_candidates"] == 22
    assert summary["analysis_ready"] is False
    assert summary["clinical_eligibility_reviewed"] is False
    assert summary["expression_validated"] is False
    assert summary["endpoint_selected"] is False
    assert summary["sources"]["cell_metadata"]["sha256"] == hashlib.sha256(metadata.read_bytes()).hexdigest()
    assert not list(out.glob("*.h5ad")) and not (out / "q1_spec.json").exists()
    plan = json.loads((out / "input_plan.json").read_text())
    assert plan["status"] == "NOT_ANALYSIS_READY"
    assert "an expression matrix is not required" in plan["remaining_requirements"]["composition_only"][-1]
    assert plan["remaining_requirements"]["expression_state_additionally"]
    for filename, record in json.loads((out / "artifact_manifest.json").read_text()).items():
        assert record["sha256"] == hashlib.sha256((out / filename).read_bytes()).hexdigest()


@pytest.mark.parametrize(("field", "replacement", "error"), [
    ("title", "P99-T-I", "join must be exhaustive"),
    ("title", "P01-T-II", "must be unique"),
    ("patientid", "P99", "patientid disagrees"),
    ("tissue", "Peripheral blood", "GEO tissue disagrees"),
    ("stage", "II", "Official treatment stage"),
])
def test_wrong_join_or_conflicting_sample_field_fails_without_output(tmp_path, field, replacement, error):
    metadata, soft = _write_sources(tmp_path, geo_edit=lambda rows: rows[0].update({field: replacement}))
    out = tmp_path / "rejected"
    with pytest.raises(ValueError, match=error):
        prepare(metadata, soft, out)
    assert not out.exists()


def test_duplicate_tumor_patient_stage_is_not_implicitly_pooled(tmp_path):
    samples = _samples() + [("CRC01-T1-IV", "Tumor", "Post")]
    metadata, soft = _write_sources(tmp_path, samples)
    with pytest.raises(ValueError, match="Duplicate Tumor patient/stage"):
        prepare(metadata, soft, tmp_path / "duplicate")


@pytest.mark.parametrize(("column", "replacement", "error"), [
    (0, "CRC99-T-I_BARCODE0", "prefix must match"),
    (5, "P99", "must be constant"),
    (6, "II", "must be constant"),
    (7, "Blood", "must be constant"),
])
def test_cell_identity_and_sample_constants_are_checked(tmp_path, column, replacement, error):
    metadata, soft = _write_sources(tmp_path, cell_edit=lambda rows: rows[0].__setitem__(column, replacement))
    with pytest.raises(ValueError, match=error):
        prepare(metadata, soft, tmp_path / "bad_cell")


def test_expected_22_metadata_pairs_is_explicit_not_silent_partial_cohort(tmp_path):
    metadata, soft = _write_sources(tmp_path, [row for row in _samples() if not row[0].startswith("CRC22-")])
    with pytest.raises(ValueError, match="Expected 22.*observed 21 complete / 21 total"):
        prepare(metadata, soft, tmp_path / "partial")


def test_existing_output_is_preserved_before_any_input_read(tmp_path):
    out = tmp_path / "existing"
    out.mkdir()
    marker = out / "keep.txt"
    marker.write_text("keep this result")
    with pytest.raises(FileExistsError, match="choose a new directory"):
        prepare(tmp_path / "missing.gz", tmp_path / "missing.soft.gz", out)
    assert marker.read_text() == "keep this result"
    assert list(out.iterdir()) == [marker]
