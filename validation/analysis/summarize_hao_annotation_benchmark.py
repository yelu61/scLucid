#!/usr/bin/env python3
"""Summarize frozen Hao predictions, including independent protein OOD checks."""
from __future__ import annotations

import argparse
import json
from importlib.metadata import version
from pathlib import Path
import shutil
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from validation.analysis.run_multidonor_annotation_benchmark import (
    SCENARIOS, OOD_CATEGORIES, descendants, score_rejection, donor_equal_and_paired, sha256,
)
import pandas as pd


def summarize(result_dir, prepared_dir, output_dir):
    manifest = json.loads((result_dir / "manifest.json").read_text())
    if manifest["status"] != "COMPLETED":
        raise ValueError("A completed frozen benchmark is required")
    ontology = manifest["ontology"]
    predictions = pd.read_csv(result_dir / "cell_predictions.tsv", sep="\t", keep_default_na=False)
    protein = pd.read_csv(prepared_dir / "protein_truth.tsv", sep="\t", keep_default_na=False).set_index("cell_id")
    records = []
    for (donor, method, scenario), group in predictions.groupby(["donor", "method", "scenario"]):
        ids = group.cell_id.tolist()
        reference = protein.loc[ids]
        predicted = group.set_index("cell_id").raw_prediction
        root = SCENARIOS[scenario]
        removed = descendants(root, ontology) if root else set()
        record, _ = score_rejection(reference, predicted, ontology, removed, available_nodes=set(ontology) - removed)
        record.update(donor=donor, method=method, scenario=scenario, reference_source="protein_posthoc", level="ontology_rejection")
        records.append(record)
    protein_rejection = pd.DataFrame(records)
    protein_rejection.to_csv(result_dir / "protein_donor_rejection.tsv", sep="\t", index=False)
    measures = [f"{category}_rate" for category in OOD_CATEGORIES] + ["in_panel_strict_unknown_rate", "in_panel_family_rejection_rate"]
    summary, paired = donor_equal_and_paired(protein_rejection, measures=measures)
    summary.to_csv(result_dir / "protein_equal_rejection_summary.tsv", sep="\t", index=False)
    paired.to_csv(result_dir / "protein_paired_rejection_differences.tsv", sep="\t", index=False)
    per_class = pd.read_csv(result_dir / "per_class_metrics.tsv", sep="\t")
    selected = per_class[(per_class.scenario == "full_panel") & (per_class.reference_source == "author_multimodal_reference")
        & (per_class.evaluation_scope == "all_reference") & (per_class.level == "subtype") & (per_class.support > 0)]
    selected.groupby(["reference_class", "method"]).agg(donor_equal_f1=("f1", "mean"),
        total_support=("support", "sum"), n_donors=("donor", "nunique")).reset_index().to_csv(result_dir / "subtype_summary.tsv", sep="\t", index=False)
    output_dir.mkdir(parents=True, exist_ok=True)
    # Small aggregate evidence only; raw matrices and individual predictions stay local.
    filenames = ["donor_metrics.tsv", "donor_rejection.tsv", "donor_equal_summary.tsv", "paired_differences.tsv",
        "donor_equal_rejection_summary.tsv", "paired_rejection_differences.tsv", "cluster_purity_ceiling.tsv",
        "subtype_summary.tsv", "protein_donor_rejection.tsv", "protein_equal_rejection_summary.tsv", "protein_paired_rejection_differences.tsv"]
    for filename in filenames:
        shutil.copyfile(result_dir / filename, output_dir / filename)
    for filename in ["protein_gate_coverage.tsv", "protein_gate_diagnostics.json", "preparation_manifest.json"]:
        shutil.copyfile(prepared_dir / filename, output_dir / filename)
    record = {key: value for key, value in manifest.items() if key != "method_parameters"}
    record["full_manifest"] = str(result_dir / "manifest.json")
    record["full_manifest_sha256"] = sha256(result_dir / "manifest.json")
    record["summarizer_source_sha256"] = sha256(Path(__file__))
    record["result_sha256"] = {name: sha256(result_dir / name) for name in filenames}
    record["packages"] = {name: version(name) for name in ["anndata", "scanpy", "pandas", "numpy", "scipy", "scikit-learn", "leidenalg", "igraph"]}
    for info in record["input_hashes"].values():
        info["path"] = str(Path(info["path"]).relative_to(ROOT))
    (output_dir / "run_record.json").write_text(json.dumps(record, indent=2, ensure_ascii=False) + "\n")
    print(summary[summary.scenario.eq("without_cd8")].pivot(index="method", columns="metric", values="donor_equal_mean").to_string())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--result-dir", type=Path, required=True)
    parser.add_argument("--prepared-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    summarize(args.result_dir, args.prepared_dir, args.output_dir)
