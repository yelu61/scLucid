#!/usr/bin/env python3
"""Reproduce frozen Kotliarov T-only protein references without fitting models.

Default: verify source hashes and exact equality with the existing reference,
without writing files. --output-dir additionally exports to a new empty folder.
The original construction source is archived byte-for-byte beside the frozen
protocol, preserving its construction_code_sha256; this safe CLI is a later
reproduction wrapper and does not replace the original protocol or source.
"""
from __future__ import annotations

import argparse
import hashlib
import io
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_SOURCE = ROOT / "data/external/kotliarov2020_annotation"
PROTEINS = ["CD3_PROT", "CD19_PROT", "CD4_PROT", "CD8_PROT", "CD45RA_PROT", "CD197_PROT", "CD45RO_PROT"]


def digest(path):
    checksum = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            checksum.update(block)
    return checksum.hexdigest()


def construct_reference(posteriors, original):
    """Apply the frozen predicates; input contains no RNA predictions or counts."""
    if not posteriors.index.is_unique or not original.cell_id.is_unique:
        raise ValueError("Duplicate cell identifiers")
    if posteriors.index.tolist() != original.cell_id.tolist():
        raise ValueError("Posterior and original sample IDs/order disagree")
    if not set(PROTEINS).issubset(posteriors.columns):
        raise ValueError("Missing required frozen protein posterior")
    values = posteriors[PROTEINS].to_numpy()
    available = ~np.isnan(values)
    if np.any(~np.isfinite(values[available])) or np.any((values[available] < 0) | (values[available] > 1)):
        raise ValueError("Posteriors must be in [0,1] or unavailable NaN")
    positive = lambda marker: posteriors[marker].ge(.9).to_numpy()
    negative = lambda marker: posteriors[marker].le(.1).to_numpy()
    t = positive("CD3_PROT") & negative("CD19_PROT")
    cd4 = t & positive("CD4_PROT") & negative("CD8_PROT")
    cd8 = t & positive("CD8_PROT") & negative("CD4_PROT")
    naive = positive("CD45RA_PROT") & positive("CD197_PROT") & negative("CD45RO_PROT")
    memory = positive("CD45RO_PROT") & negative("CD45RA_PROT")
    truth = original[["cell_id", "donor", "time", "sample_id", "split"]].copy()
    for column in ["reference_label", "reference_lineage", "reference_family", "reference_subtype"]:
        truth[column] = ""
    truth["reference_source"] = "independent_protein_T_only_reference_sensitivity"
    truth.loc[t, ["reference_label", "reference_lineage"]] = "T cells"
    for mask, family in [(cd4, "CD4+ T"), (cd8, "CD8+ T")]:
        truth.loc[mask, ["reference_label", "reference_family"]] = family
        for state, suffix in [(naive, "n"), (memory, "m")]:
            truth.loc[mask & state, ["reference_label", "reference_subtype"]] = family + suffix
    if np.any(cd4 & cd8):
        raise ValueError("Conflicting T family gates")
    return truth


def reproduce(source_root, output_dir=None):
    source_root = source_root.resolve()
    protocol_path = source_root / "reference_sensitivity_protocol.json"
    protocol = json.loads(protocol_path.read_text())
    if protocol["version"] != 1 or protocol["unchanged"]["positive_threshold"] != .9 or protocol["unchanged"]["negative_threshold"] != .1:
        raise ValueError("This wrapper implements the frozen version-1 protocol only")
    archived_source = source_root / "reference_sensitivity_construction_original.py"
    if digest(archived_source) != protocol["construction_code_sha256"]:
        raise ValueError("Archived original construction source hash mismatch")
    for relative, expected in protocol["source_sha256"].items():
        if digest(source_root / relative) != expected:
            raise ValueError(f"Frozen source changed: {relative}")
    summary = json.loads((source_root / "t_only_sensitivity_summary.json").read_text())
    if digest(protocol_path) != summary["protocol_sha256"]:
        raise ValueError("Frozen sensitivity protocol hash mismatch")
    existing_path = source_root / "t_only_sensitivity_truth.tsv"
    if digest(existing_path) != summary["truth_sha256"]:
        raise ValueError("Existing frozen reference hash mismatch")
    posteriors = pd.read_csv(source_root / "prepared/protein_posteriors.tsv", sep="\t", index_col=0)
    original = pd.read_csv(source_root / "prepared/truth.tsv", sep="\t", dtype=str, keep_default_na=False)
    metadata = pd.read_csv(source_root / "prepared/source_metadata.tsv", sep="\t", dtype=str, keep_default_na=False)
    if metadata.cell_id.tolist() != original.cell_id.tolist():
        raise ValueError("Source metadata IDs/order disagree")
    if metadata.sampleid.tolist() != original.donor.tolist():
        raise ValueError("Source donor assignments disagree")
    truth = construct_reference(posteriors, original)
    existing = pd.read_csv(existing_path, sep="\t", dtype=str, keep_default_na=False)
    pd.testing.assert_frame_equal(truth, existing, check_exact=True)
    # Require byte equality too: this covers schema, ordering and empty fields.
    buffer = io.StringIO()
    truth.to_csv(buffer, sep="\t", index=False)
    serialized = buffer.getvalue().encode()
    generated_sha = hashlib.sha256(serialized).hexdigest()
    if generated_sha != summary["truth_sha256"]:
        raise ValueError("Labels match but serialized reference bytes changed")
    report = {"status": "EXACT_MATCH", "n_cells": len(truth), "n_donors": int(truth.donor.nunique()),
        "all_columns_exactly_equal": True, "serialized_bytes_exactly_equal": True,
        "truth_sha256": generated_sha, "protocol_sha256": digest(protocol_path),
        "original_construction_source_sha256": digest(archived_source), "reproduction_script_sha256": digest(__file__),
        "label_counts": truth.reference_label.value_counts().to_dict(),
        "posterior_refit": False, "RNA_or_annotation_predictions_read": False,
        "primary_prepared_and_protocol_modified": False}
    if output_dir is not None:
        output_dir = output_dir.resolve()
        if output_dir.exists() and any(output_dir.iterdir()):
            raise ValueError("Output must be a new or empty directory; never overwrite a frozen artifact")
        output_dir.mkdir(parents=True, exist_ok=True)
        (output_dir / "t_only_sensitivity_truth.tsv").write_bytes(serialized)
        (output_dir / "reproduction_report.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-root", type=Path, default=DEFAULT_SOURCE)
    parser.add_argument("--output-dir", type=Path, help="Optional new/empty export directory; default is read-only verification")
    args = parser.parse_args()
    reproduce(args.source_root, args.output_dir)
