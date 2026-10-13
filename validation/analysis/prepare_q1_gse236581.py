"""Validate GSE236581 metadata and prepare technical Tumor Pre/Post pair candidates.

Run with the original GEO downloads, without downloading or inventing expression::

    python validation/analysis/prepare_q1_gse236581.py \
        --cell-metadata /path/GSE236581_CRC-ICB_metadata.txt.gz \
        --geo-soft /path/GSE236581_family.soft.gz --output-dir /path/new_directory

The expected 22 pairs check metadata completeness, NOT clinical eligibility or a
primary analysis cohort. Clinical selection, expression validation, and endpoint
specification remain separate. Existing output directories are never overwritten.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
from pathlib import Path

import pandas as pd

CELL_METADATA_URL = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE236nnn/GSE236581/suppl/"
    "GSE236581_CRC-ICB_metadata.txt.gz"
)
GEO_SOFT_URL = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE236nnn/GSE236581/soft/"
    "GSE236581_family.soft.gz"
)
TISSUE_NAMES = {
    "Blood": "Peripheral blood", "Normal": "Adjacent normal tissue",
    "Tumor": "Tumor", "TN": "TN", "LN": "LN",
}
METADATA_FIELDS = {"Ident", "Patient", "Treatment", "Tissue"}


def _file_record(path: Path, source_url: str | None = None) -> dict:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    record = {"path": str(path.resolve()), "bytes": path.stat().st_size,
              "sha256": digest.hexdigest()}
    if source_url:
        record["dataset_source_url"] = source_url
    return record


def read_geo_samples(path: Path) -> pd.DataFrame:
    """Read the declared GSM records and their official, sample-specific stages."""
    records, declared, series = [], [], []
    current = None
    needed = {"tissue", "treatment stage", "patientid"}
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        for line in stream:
            key, separator, value = line.rstrip("\r\n").partition(" = ")
            if not separator:
                continue
            if key.startswith("^"):
                current = None
            if key == "^SERIES":
                series.append(value)
            elif key == "!Series_sample_id":
                declared.append(value)
            elif key == "^SAMPLE":
                current = {"geo_accession": value}
                records.append(current)
            elif current is not None:
                field = {"!Sample_title": "geo_title_raw",
                         "!Sample_geo_accession": "geo_accession_field"}.get(key)
                if key == "!Sample_characteristics_ch1":
                    characteristic, _, content = value.partition(": ")
                    if characteristic in needed:
                        field, value = characteristic, content
                if field:
                    if field in current:
                        raise ValueError(f"Repeated GEO field {field} in {current['geo_accession']}")
                    current[field] = value
    if series != ["GSE236581"]:
        raise ValueError(f"Expected SOFT series GSE236581; observed {series}")
    required = {"geo_accession", "geo_accession_field", "geo_title_raw", *needed}
    if not records or any(not required.issubset(row) for row in records):
        raise ValueError("Each GEO sample must declare accession, title, patientid, tissue and treatment stage")
    geo = pd.DataFrame(records)
    if geo[list(required)].isna().any().any() or geo[list(required)].eq("").any().any():
        raise ValueError("Required GEO sample fields must be nonempty")
    if not geo.geo_accession.eq(geo.geo_accession_field).all():
        raise ValueError("GEO record accession disagrees with Sample_geo_accession")
    if geo.geo_accession.duplicated().any() or geo.geo_title_raw.duplicated().any():
        raise ValueError("GEO accessions and sample titles must be unique for a one-to-one join")
    if len(set(declared)) != len(declared) or set(declared) != set(geo.geo_accession):
        raise ValueError("SOFT Series_sample_id inventory disagrees with its GSM records")
    if not geo["treatment stage"].isin(["Pre", "On", "Post"]).all():
        raise ValueError("Official treatment stage must be Pre, On or Post")
    return geo.drop(columns="geo_accession_field").rename(columns={
        "patientid": "geo_patient_raw", "tissue": "geo_tissue_raw",
        "treatment stage": "geo_treatment_stage_raw",
    })


def build_sample_inventory(cell_metadata: Path, geo_soft: Path) -> pd.DataFrame:
    """Validate original cell identities/fields before joining per-sample GEO data."""
    cells = pd.read_csv(cell_metadata, sep=r"\s+", index_col=0, dtype=str,
                        keep_default_na=False)
    if not METADATA_FIELDS.issubset(cells.columns) or cells.empty:
        raise ValueError("Cell metadata must contain nonempty Ident/Patient/Treatment/Tissue fields")
    if not cells.index.is_unique or cells.index.hasnans:
        raise ValueError("Cell identifiers must be unique and nonmissing")
    for field in sorted(METADATA_FIELDS):
        values = cells[field]
        if values.isna().any() or values.eq("").any() or not values.eq(values.str.strip()).all():
            raise ValueError(f"Cell metadata {field} contains empty or padded values")
    cell_sample = pd.Series(cells.index, index=cells.index).str.split("_", n=1).str[0]
    if not cell_sample.eq(cells.Ident).all() or not cells.index.str.contains("_").all():
        raise ValueError("Cell identifier prefix must match its Ident sample exactly")
    fields = ["Patient", "Treatment", "Tissue"]
    grouped = cells.groupby("Ident", sort=True)
    if grouped[fields].nunique(dropna=False).gt(1).any().any():
        raise ValueError("Patient/Treatment/Tissue must be constant within each Ident sample")
    inventory = grouped[fields].first()
    inventory["n_cells"] = grouped.size()
    inventory = inventory.reset_index().rename(columns={
        "Ident": "metadata_sample_raw", "Patient": "metadata_patient_raw",
        "Treatment": "metadata_time_code_raw", "Tissue": "metadata_tissue_raw",
    })
    parts = inventory.metadata_sample_raw.str.extract(
        r"^CRC(?P<patient>\d{2})-(?P<site>B|N|T\d*|TN|LN)-(?P<code>I|II|III|IV)$"
    )
    if parts.isna().any().any():
        raise ValueError("Unexpected GSE236581 sample identifier; require original CRC patient/site/time code")
    if not ("P" + parts.patient).eq(inventory.metadata_patient_raw).all():
        raise ValueError("Sample identifier patient disagrees with metadata Patient")
    if not parts.code.eq(inventory.metadata_time_code_raw).all():
        raise ValueError("Sample identifier time code disagrees with metadata Treatment")
    expected_tissue = parts.site.replace({"B": "Blood", "N": "Normal"})
    expected_tissue = expected_tissue.mask(parts.site.str.fullmatch(r"T\d*"), "Tumor")
    if not expected_tissue.eq(inventory.metadata_tissue_raw).all():
        raise ValueError("Sample identifier site disagrees with metadata Tissue")
    inventory["metadata_tissue_standardized"] = inventory.metadata_tissue_raw.map(TISSUE_NAMES)
    # Only the anchored prefix changes. Patient IDs never replace sample IDs.
    inventory["geo_title_join_key"] = inventory.metadata_sample_raw.str.replace(r"^CRC", "P", regex=True)
    geo = read_geo_samples(geo_soft)
    missing = sorted(set(inventory.geo_title_join_key) - set(geo.geo_title_raw))
    extra = sorted(set(geo.geo_title_raw) - set(inventory.geo_title_join_key))
    if missing or extra:
        raise ValueError(f"Sample join must be exhaustive one-to-one; missing GEO={missing}, extra GEO={extra}")
    result = inventory.merge(geo, left_on="geo_title_join_key", right_on="geo_title_raw",
                             how="left", validate="one_to_one")
    if not result.metadata_patient_raw.eq(result.geo_patient_raw).all():
        raise ValueError("Joined GEO patientid disagrees with metadata Patient")
    if not result.metadata_tissue_standardized.eq(result.geo_tissue_raw).all():
        raise ValueError("Joined GEO tissue disagrees with explicitly standardized metadata Tissue")
    result["sample_id"] = result.metadata_sample_raw
    result["patient_id"] = result.geo_patient_raw
    result["tissue"] = result.geo_tissue_raw
    # I-IV are retained as time codes; II and III do not imply one global stage.
    result["treatment_stage"] = result.geo_treatment_stage_raw
    result["metadata_pair_candidate"] = result.tissue.eq("Tumor") & result.treatment_stage.isin(["Pre", "Post"])
    result["selection_reason"] = "other_tissue"
    result.loc[result.tissue.eq("Tumor"), "selection_reason"] = "On_sample_not_in_pre_post_pair"
    result.loc[result.metadata_pair_candidate, "selection_reason"] = "Tumor_Pre_Post_metadata_candidate_only"
    return result.sort_values("sample_id").reset_index(drop=True)


def build_pair_candidates(inventory: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Require one tumor sample per official Pre/Post stage for all 22 patients."""
    candidates = inventory.loc[inventory.metadata_pair_candidate].copy()
    if candidates.duplicated(["patient_id", "treatment_stage"]).any():
        duplicates = candidates.loc[candidates.duplicated(["patient_id", "treatment_stage"], keep=False),
                                    ["patient_id", "treatment_stage", "sample_id"]]
        raise ValueError(f"Duplicate Tumor patient/stage samples cannot be pooled or chosen implicitly: {duplicates.to_dict('records')}")
    stages = candidates.groupby("patient_id").treatment_stage.agg(set)
    all_patients = set(inventory.patient_id)
    complete = set(stages.index[stages.map(lambda value: value == {"Pre", "Post"})])
    if complete != all_patients or len(complete) != 22:
        raise ValueError(
            f"Expected 22 complete Tumor Pre/Post metadata pairs for all patients; observed "
            f"{len(complete)} complete / {len(all_patients)} total; incomplete={sorted(all_patients - complete)}"
        )
    columns = ["patient_id", "sample_id", "geo_accession", "n_cells"]
    pre = candidates.loc[candidates.treatment_stage.eq("Pre"), columns].set_index("patient_id").add_prefix("pre_")
    post = candidates.loc[candidates.treatment_stage.eq("Post"), columns].set_index("patient_id").add_prefix("post_")
    pairs = pre.join(post, validate="one_to_one").reset_index().sort_values("patient_id")
    return candidates.sort_values(["patient_id", "treatment_stage"]), pairs


def prepare(cell_metadata: Path, geo_soft: Path, output_dir: Path) -> dict:
    """Write metadata-only artifacts after validation; never overwrite an existing run."""
    cell_metadata, geo_soft, output_dir = (Path(value).resolve() for value in (cell_metadata, geo_soft, output_dir))
    if output_dir.exists():
        raise FileExistsError(f"Output directory already exists: {output_dir}; choose a new directory")
    inventory = build_sample_inventory(cell_metadata, geo_soft)
    candidates, pairs = build_pair_candidates(inventory)
    sources = {
        "cell_metadata": _file_record(cell_metadata, CELL_METADATA_URL),
        "geo_soft": _file_record(geo_soft, GEO_SOFT_URL),
        "preparation_script": _file_record(Path(__file__)),
    }
    summary = {
        "dataset": "GSE236581", "status": "METADATA_ONLY_VALIDATED",
        "analysis_ready": False, "expression_validated": False,
        "clinical_eligibility_reviewed": False, "endpoint_selected": False,
        "scientific_validation_status": "NOT_RUN", "sources": sources,
        "n_cells": int(inventory.n_cells.sum()), "n_samples": len(inventory),
        "n_patients": int(inventory.patient_id.nunique()), "n_metadata_pair_candidates": len(pairs),
        "n_candidate_samples": len(candidates), "n_candidate_cells": int(candidates.n_cells.sum()),
        "candidate_cells_by_stage": candidates.groupby("treatment_stage").n_cells.sum().to_dict(),
        "time_code_official_stage": inventory.groupby(
            ["metadata_time_code_raw", "treatment_stage"], as_index=False
        ).agg(n_samples=("sample_id", "size"), n_cells=("n_cells", "sum")).to_dict("records"),
        "claim_boundary": "22 technical metadata pairs are not a clinically eligible cohort. No expression, endpoint, effect or biological validation is produced.",
    }
    input_plan = {
        "status": "NOT_ANALYSIS_READY", "runnable_q1_spec": False,
        "metadata_roles": {"sample_col": "sample_id", "experimental_unit_col": "patient_id",
                           "pairing_col": "patient_id", "condition_col": "treatment_stage"},
        "candidate_rule": "Official GEO tissue=Tumor and treatment stage in Pre/Post; clinical inclusion still unreviewed",
        "stage_source": "Each GSM's treatment stage; never a global mapping from I-IV",
        "sample_identity": "Original Ident is sample_id; preserve patient_id separately, and retain every On sample separately",
        "tissue_mapping": TISSUE_NAMES,
        "author_annotation": "MajorCellType/SubCellType are author labels, not independent validation truth; no population endpoint selected",
        "cell_join_requirement": "Join expression cell IDs exactly to original metadata row names, then sample_id to the inventory; full expression/barcode join is NOT validated by this script",
        "remaining_requirements": {
            "composition_only": [
                "Review sourced clinical eligibility before defining the analysis cohort",
                "Verify author label provenance and specify populations, fixed denominator and contrast",
                "Use the real cell metadata for composition; an expression matrix is not required for counting annotated cells",
            ],
            "expression_state_additionally": [
                "Validate actual expression matrix, genes, all barcodes and raw count semantics",
                "Prespecify state measurements and prepare real annotated expression input plus a reviewed Q1 specification",
            ],
        },
    }
    output_dir.mkdir(parents=True, exist_ok=False)
    for filename, frame in [
        ("all_sample_inventory.tsv", inventory),
        ("tumor_pre_post_sample_candidates.tsv", candidates),
        ("tumor_pre_post_pair_candidates.tsv", pairs),
    ]:
        frame.to_csv(output_dir / filename, sep="\t", index=False)
    for filename, value in [("preparation.json", summary), ("input_plan.json", input_plan)]:
        (output_dir / filename).write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")
    (output_dir / "README.md").write_text(
        "# GSE236581 metadata preparation\n\n"
        f"Validated {len(inventory)} sample records and {len(pairs)} technical Tumor Pre/Post pair candidates "
        f"({int(candidates.n_cells.sum())} metadata cells). These are not clinical eligibility decisions.\n\n"
        "Official stages come from individual GSM records; II/III are not globally mapped to On/Post. "
        "Other tissues and all On samples remain in all_sample_inventory.tsv with exclusion reasons. "
        "TN/LN retain the source names without inferred tissue definitions.\n\n"
        "Status: metadata only. Expression, complete expression-to-cell joins, clinical eligibility and "
        "endpoints are unvalidated or unselected; analysis_ready=false. No H5AD or runnable Q1 spec is created. "
        "See input_plan.json for remaining requirements and preparation.json for source hashes.\n\n"
        "Rerun the CLI shown in the preparation script's docstring with the same two source files "
        "and a new --output-dir. Existing output directories are rejected.\n",
        encoding="utf-8",
    )
    manifest = {path.name: _file_record(path) for path in sorted(output_dir.iterdir())}
    (output_dir / "artifact_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--cell-metadata", type=Path, required=True)
    parser.add_argument("--geo-soft", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    summary = prepare(args.cell_metadata, args.geo_soft, args.output_dir)
    print(json.dumps({key: summary[key] for key in [
        "status", "analysis_ready", "n_samples", "n_patients", "n_metadata_pair_candidates",
        "n_candidate_samples", "n_candidate_cells",
    ]}, indent=2))


if __name__ == "__main__":
    main()
