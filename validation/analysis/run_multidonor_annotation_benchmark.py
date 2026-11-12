#!/usr/bin/env python3
"""Frozen donor-wise hierarchy and held-out-panel rejection benchmark.

Only test donors are evaluated. Development labels and optional protein labels
never enter annotation inputs or parameter selection. Six-donor summaries are
descriptive donor-equal means and paired differences, not significance tests.
"""
from __future__ import annotations

import argparse
from copy import deepcopy
import json
from pathlib import Path
import sys
from time import perf_counter

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "src"))
from validation.analysis.run_public_annotation_benchmark import (
    METHODS, PREPROCESSING, prepare_counts, sha256, cluster_purity_ceiling,
)
import anndata as ad
import numpy as np
import pandas as pd
from scLucid.analysis.annotation import run_annotation_evidence, run_marker_annotation_evidence
from scLucid.utils.manager import Manager

LEVELS = ("lineage", "family", "subtype")
SCENARIOS = {"full_panel": None, "without_nk": "NK cells", "without_cd8": "CD8+ T"}
MISSING = {"", "Unknown", "Unmapped", "None", "nan", "<NA>", "Not_applicable"}
OOD_CATEGORIES = ("strict_unknown", "correct_ancestor_fallback", "incorrect_fine_assignment", "incorrect_coarse_assignment")


def known(value):
    return pd.notna(value) and str(value).strip() not in MISSING


def ancestors(name, ontology):
    """Return proper ancestors, rejecting malformed trees rather than guessing."""
    result, seen = [], {name}
    parent = ontology[name].get("parent")
    while known(parent):
        if parent not in ontology or parent in seen:
            raise ValueError(f"Missing or cyclic ontology parent for {name}: {parent}")
        result.append(parent)
        seen.add(parent)
        parent = ontology[parent].get("parent")
    return result


def descendants(root, ontology):
    if root not in ontology:
        raise ValueError(f"Scenario root missing from ontology: {root}")
    return {name for name in ontology if name == root or root in ancestors(name, ontology)}


def mapped_prediction(name, ontology, level):
    if name == "Unknown":
        return "Unknown"
    if name not in ontology:
        raise ValueError(f"Prediction absent from frozen ontology: {name}")
    value = ontology[name].get(level)
    return str(value) if known(value) else "Unknown"


def resolved_reference_node(row, ontology):
    """Return the deepest confirmed ontology identity and its source field.

    A family/lineage fallback confirms only that resolution. It does not assert
    that an unsupported raw label (e.g. ASDC) is a covered leaf subtype.
    """
    for key in ("reference_subtype", "reference_label", "reference_family", "reference_lineage"):
        value = row.get(key)
        if known(value) and str(value) in ontology:
            return str(value), key
    return None, "unresolved"


def reference_node(row, ontology):
    return resolved_reference_node(row, ontology)[0]


def panel_level_labels(ontology, nodes):
    return {level: {str(ontology[name][level]) for name in nodes if known(ontology[name].get(level))}
        for level in LEVELS}


def classify_ood_prediction(prediction, true_node, ontology):
    """Mutually exclusive four-way result for an ontology-covered OOD cell."""
    if prediction == "Unknown":
        return "strict_unknown"
    if prediction in ancestors(true_node, ontology):
        return "correct_ancestor_fallback"
    if known(ontology[prediction].get("subtype")):
        return "incorrect_fine_assignment"
    return "incorrect_coarse_assignment"


def score_levels(truth, raw_predictions, ontology, *, classes_by_level, panel_labels=None):
    """Evaluate known references; macro-F1 averages this donor's supported classes.

    The union class list is retained for per-class/zero-cell confusion rows.
    Optional panel_labels restricts evaluation to identities supported at the
    same resolution by the remaining panel, never using coarser truth to infer
    that a finer unsupported identity is in panel.
    """
    raw_predictions = pd.Series(list(raw_predictions), index=truth.index, dtype=str)
    metrics_rows, per_class_rows, confusion_rows = [], [], []
    for level in LEVELS:
        ref = truth[f"reference_{level}"]
        known_reference = ref.map(known)
        in_scope = ref.isin(panel_labels[level]) if panel_labels is not None else pd.Series(True, index=ref.index)
        valid = known_reference & in_scope
        prediction = raw_predictions.map(lambda name: mapped_prediction(name, ontology, level))
        n = int(valid.sum())
        row = {"level": level, "n_total": len(truth), "n_evaluable": n,
            "n_unmapped_reference": int((~known_reference).sum()),
            "n_out_of_scope_reference": int((known_reference & ~in_scope).sum()),
            "evaluation_scope": "in_panel" if panel_labels is not None else "all_reference"}
        if n:
            # Retain union classes in tables, but absent truth classes do not
            # penalize this donor's macro-F1. All methods share the same support.
            # Foreign predicted labels remain errors in the full confusion table.
            classes = classes_by_level[level]
            ref_array = ref.loc[valid].astype(str).to_numpy()
            pred_array = prediction.loc[valid].to_numpy()
            from sklearn.metrics import accuracy_score, precision_recall_fscore_support
            precision, recall, f1, support = precision_recall_fscore_support(ref_array, pred_array, labels=classes, zero_division=0)
            covered = pred_array != "Unknown"
            row.update(accuracy=float(accuracy_score(ref_array, pred_array)), macro_f1=float(np.mean(f1[support > 0])), n_macro_f1_classes=int((support > 0).sum()),
                coverage=float(covered.mean()), n_covered=int(covered.sum()), n_rejected=int((~covered).sum()),
                conditional_accuracy=float(accuracy_score(ref_array[covered], pred_array[covered])) if covered.any() else np.nan)
            for label, p, r, f, count in zip(classes, precision, recall, f1, support):
                per_class_rows.append({"level": level, "reference_class": label, "precision": p, "recall": r, "f1": f,
                    "support": int(count), "n_predicted": int((pred_array == label).sum())})
            cols = sorted(set(classes) | set(pred_array) | {"Unknown"})
            table = pd.crosstab(pd.Series(ref_array), pd.Series(pred_array)).reindex(index=classes, columns=cols, fill_value=0)
            for ref_label in table.index:
                for pred_label in table.columns:
                    confusion_rows.append({"level": level, "reference_class": ref_label, "predicted_class": pred_label, "n_cells": int(table.loc[ref_label, pred_label])})
        else:
            row.update(accuracy=np.nan, macro_f1=np.nan, n_macro_f1_classes=0, coverage=np.nan, n_covered=0, n_rejected=0, conditional_accuracy=np.nan)
        metrics_rows.append(row)
    # Cross-lineage errors use every cell with a known lineage as denominator;
    # Unknown predictions are reported separately and are not cross-lineage errors.
    lineage_valid = truth.reference_lineage.map(known)
    predicted_lineage = raw_predictions.map(lambda name: mapped_prediction(name, ontology, "lineage"))
    for row in metrics_rows:
        row_lineage_valid = lineage_valid.copy()
        if panel_labels is not None:
            row_lineage_valid &= truth[f"reference_{row['level']}"].isin(panel_labels[row["level"]])
        wrong_lineage = row_lineage_valid & predicted_lineage.ne("Unknown") & predicted_lineage.ne(truth.reference_lineage)
        row["n_lineage_evaluable"] = int(row_lineage_valid.sum())
        row["n_crosslineage_errors"] = int(wrong_lineage.sum())
        row["crosslineage_error_rate"] = float(wrong_lineage.sum() / row_lineage_valid.sum()) if row_lineage_valid.any() else np.nan
    return pd.DataFrame(metrics_rows), pd.DataFrame(per_class_rows), pd.DataFrame(confusion_rows)


def score_rejection(truth, predictions, ontology, removed, *, available_nodes=None):
    rows = []
    for cell_id, row in truth.iterrows():
        node, resolution_field = resolved_reference_node(row, ontology)
        pred = str(predictions.loc[cell_id])
        is_ood = node in removed if node else False
        rows.append({"cell_id": cell_id, "reference_node": node or "Unmapped", "panel_status_resolution": resolution_field,
            "panel_status": "out_of_panel" if is_ood else "in_panel" if node else "unmapped_reference",
            "ood_category": classify_ood_prediction(pred, node, ontology) if is_ood else "Not_applicable",
            "strict_unknown": pred == "Unknown"})
    cells = pd.DataFrame(rows)
    ood = cells.panel_status.eq("out_of_panel")
    inside = cells.panel_status.eq("in_panel")
    summary = {"n_total": len(cells), "n_ood": int(ood.sum()), "n_in_panel": int(inside.sum()),
        "n_unmapped_reference": int(cells.panel_status.eq("unmapped_reference").sum()),
        "n_in_panel_strict_unknown": int((inside & cells.strict_unknown).sum()),
        "in_panel_strict_unknown_rate": float(cells.loc[inside, "strict_unknown"].mean()) if inside.any() else np.nan}
    # Coarse fallback is not a fine assignment: report within-panel rejection
    # at every reference-supported depth as well as literal Unknown.
    supported = panel_level_labels(ontology, available_nodes if available_nodes is not None else set(ontology) - removed)
    for level in LEVELS:
        ref_col = f"reference_{level}"
        evaluable = truth[ref_col].map(known) & truth[ref_col].isin(supported[level]) if ref_col in truth else pd.Series(False, index=truth.index)
        pred_level = predictions.map(lambda name: mapped_prediction(str(name), ontology, level))
        n_evaluable = int(evaluable.sum())
        n_rejected = int((evaluable & pred_level.eq("Unknown")).sum())
        summary[f"n_in_panel_evaluable_{level}"] = n_evaluable
        summary[f"n_in_panel_rejected_{level}"] = n_rejected
        summary[f"in_panel_{level}_rejection_rate"] = n_rejected / n_evaluable if n_evaluable else np.nan
    for category in OOD_CATEGORIES:
        count = int(cells.loc[ood, "ood_category"].eq(category).sum())
        summary[f"n_{category}"] = count
        summary[f"{category}_rate"] = count / int(ood.sum()) if ood.any() else np.nan
    return summary, cells


def donor_equal_and_paired(metrics, *, measures=None):
    """Unweighted donor summaries; differences use matched evaluable donors only."""
    keys = ["reference_source", "scenario", "level"]
    if "evaluation_scope" in metrics:
        keys.append("evaluation_scope")
    measures = measures or ["accuracy", "macro_f1", "coverage", "conditional_accuracy", "crosslineage_error_rate"]
    aggregate, paired = [], []
    for identity, subset in metrics.groupby(keys, dropna=False):
        base = dict(zip(keys, identity))
        for method, group in subset.groupby("method"):
            for metric in measures:
                values = pd.to_numeric(group[metric], errors="coerce").dropna()
                aggregate.append({**base, "method": method, "metric": metric, "n_donors": len(values),
                    "donor_equal_mean": float(values.mean()) if len(values) else np.nan,
                    "donor_min": float(values.min()) if len(values) else np.nan,
                    "donor_max": float(values.max()) if len(values) else np.nan})
        for comparator in ("C_auroc_flat", "B_overlap_flat"):
            for metric in measures:
                pivot = subset.pivot(index="donor", columns="method", values=metric)
                if "D_auroc_hierarchical" not in pivot or comparator not in pivot:
                    continue
                complete = pivot[["D_auroc_hierarchical", comparator]].dropna()
                difference = complete["D_auroc_hierarchical"] - complete[comparator]
                for donor, value in difference.items():
                    paired.append({**base, "comparison": f"D-minus-{comparator[0]}", "metric": metric,
                        "donor": donor, "difference": float(value), "n_paired_donors": len(difference),
                        "paired_donor_equal_mean": float(difference.mean())})
    return pd.DataFrame(aggregate), pd.DataFrame(paired)


def run(input_h5ad, truth_tsv, marker_toml, ontology_json, output_dir, *, protein_truth_tsv=None,
        evaluation_split="test", reference_source="author_multimodal_reference"):
    started = perf_counter()
    inputs = {name: Path(value).resolve() for name, value in {"input_h5ad": input_h5ad, "truth_tsv": truth_tsv,
        "marker_toml": marker_toml, "ontology_json": ontology_json}.items()}
    if protein_truth_tsv:
        inputs["protein_truth_tsv"] = Path(protein_truth_tsv).resolve()
    out = Path(output_dir).resolve()
    out.mkdir(parents=True, exist_ok=True)
    if any(out.iterdir()):
        raise ValueError("Output directory must be empty")
    truth = pd.read_csv(inputs["truth_tsv"], sep="\t", dtype=str, keep_default_na=False)
    required = {"cell_id", "donor", "split", "reference_label", *[f"reference_{level}" for level in LEVELS]}
    if not required.issubset(truth.columns) or truth.cell_id.duplicated().any():
        raise ValueError("Truth TSV must contain required schema with unique cell_id")
    if truth[["cell_id", "donor", "split"]].apply(lambda col: col.str.strip().eq("").any()).any():
        raise ValueError("cell_id, donor and split must be nonempty")
    if truth.groupby("donor").split.nunique().gt(1).any():
        raise ValueError("A donor cannot cross development/test splits")
    truth = truth.set_index("cell_id", drop=False)
    source = ad.read_h5ad(inputs["input_h5ad"])
    if source.obs_names.has_duplicates or set(source.obs_names) != set(truth.index):
        raise ValueError("Input cell IDs must uniquely and exactly match truth TSV")
    ontology = json.loads(inputs["ontology_json"].read_text())
    if not isinstance(ontology, dict) or not ontology:
        raise ValueError("Ontology must be a nonempty name-to-properties JSON object")
    for name, fields in ontology.items():
        if not isinstance(fields, dict) or not {"parent", *LEVELS}.issubset(fields):
            raise ValueError(f"Ontology node lacks parent/lineage/family/subtype: {name}")
        ancestors(name, ontology)
    panel = Manager(str(inputs["marker_toml"]), case_sensitive=True)
    active = [name for name, cell in panel.CELLS.items() if cell.markers and cell.metadata.get("kind", "cell_type") == "cell_type"
        and cell.metadata.get("use_for_global_annotation", True)]
    if not active or set(active) - set(ontology):
        raise ValueError("All active marker nodes require explicit ontology definitions")
    # Validate annotation hierarchy against the ontology used for evaluation.
    for name in active:
        marker_parent = panel.CELLS[name].parent
        while marker_parent is not None and marker_parent.name not in active:
            marker_parent = marker_parent.parent
        expected = next((ancestor for ancestor in ancestors(name, ontology) if ancestor in active), None)
        if (marker_parent.name if marker_parent else None) != expected:
            raise ValueError(f"Marker tree and ontology disagree for {name}")
    if evaluation_split not in {"test", "development"}:
        raise ValueError("evaluation_split must be test or development")
    test_truth = truth.loc[truth.split.eq(evaluation_split)].copy()
    if test_truth.empty:
        raise ValueError(f"No {evaluation_split} cells; no automatic split fallback is allowed")
    donors = sorted(test_truth.donor.unique())
    protein = None
    if protein_truth_tsv:
        protein = pd.read_csv(inputs["protein_truth_tsv"], sep="\t", dtype=str, keep_default_na=False)
        if not {"cell_id", *[f"reference_{level}" for level in LEVELS]}.issubset(protein) or protein.cell_id.duplicated().any():
            raise ValueError("Protein truth must provide unique cell_id and all three reference levels")
        if set(protein.cell_id) - set(truth.index):
            raise ValueError("Protein truth includes cells absent from input")
        protein = protein.set_index("cell_id")
    classes_by_source = {reference_source: {level: sorted(set(test_truth.loc[test_truth[f"reference_{level}"].map(known), f"reference_{level}"])) for level in LEVELS}}
    if protein is not None:
        protein_test = protein.reindex(test_truth.index).fillna("")
        classes_by_source["protein_posthoc"] = {level: sorted(set(protein_test.loc[protein_test[f"reference_{level}"].map(known), f"reference_{level}"])) for level in LEVELS}
    removals = {scenario: descendants(root, ontology) if root else set() for scenario, root in SCENARIOS.items()}
    sources = [Path(__file__).resolve(), ROOT / "validation/analysis/run_public_annotation_benchmark.py", ROOT / "src/scLucid/utils/manager.py"]
    sources += sorted((ROOT / "src/scLucid/analysis/annotation").glob("*.py"))
    manifest = {"status": "RUNNING", "manual_review_passed": False, "statistical_scope": "descriptive, donor-equal; no significance claims",
        "split_policy": f"explicit {evaluation_split} only; no reference-based cell filtering",
        "evaluation_split": evaluation_split,
        "input_hashes": {name: {"path": str(path), "sha256": sha256(path)} for name, path in inputs.items()},
        "source_hashes": {str(path.relative_to(ROOT)): sha256(path) for path in sources},
        "preprocessing": PREPROCESSING, "methods": METHODS, "scenarios": {key: sorted(value) for key, value in removals.items()},
        "ontology": ontology, "union_classes_for_tables": classes_by_source, "test_donors": donors,
        "macro_f1_policy": "Mean F1 over positive-support truth classes in each donor, reference source, level and evaluation scope; same support across methods. Zero-support union classes are retained in tables only.",
        "evaluation_scopes": {"all_reference": "All known reference labels at this level, including OOD identities.",
            "in_panel": "Only known reference values supported at the same level by remaining active marker nodes; finer unsupported identities are excluded, not promoted by lineage/family fallback."},
        "panel_status_policy": "Ontology-resolved reference identity only, with panel_status_resolution recording the source field. Family/lineage fallback does not establish coverage of an unsupported raw-label leaf.",
        "reference_claim_boundary": "Protein-only phenotype proxy; gated subset, not complete cell-identity truth." if reference_source == "protein_phenotype_reference" else "Author labels combine RNA and protein and are a multimodal silver reference; optional protein phenotypes are evaluated posthoc and are not complete cell-identity ground truth.",
        "ood_reference_source": f"{reference_source}; only ontology-resolved identities",
        "truth_split_counts": truth.split.value_counts().to_dict(), "donor_counts": test_truth.donor.value_counts().to_dict(),
        "historical_A": "NOT_RUN", "comparison_boundary": "B-D combines source-specific scoring/threshold changes; C-D isolates tree routing",
        "annotation_inputs": "fresh AnnData with obs cluster only; no truth, donor, split, protein, or prior predictions",
        "method_parameters": {}, "timings": []}
    manifest_path = out / "manifest.json"
    def save_manifest():
        manifest["total_seconds"] = perf_counter() - started
        manifest_path.write_text(json.dumps(manifest, indent=2, ensure_ascii=False, default=lambda value: value.tolist() if isinstance(value, np.ndarray) else value.item() if isinstance(value, np.generic) else str(value)))
    save_manifest()
    all_metrics, all_per_class, all_confusions, all_predictions, all_rejections, all_purities = [], [], [], [], [], []
    try:
        for donor_number, donor in enumerate(donors):
            donor_truth = test_truth.loc[test_truth.donor.eq(donor)]
            tick = perf_counter()
            # Only counts and anonymous IDs are copied into preparation.
            chosen = source[donor_truth.index]
            counts = ad.AnnData(chosen.X.copy(), obs=pd.DataFrame(index=chosen.obs_names), var=pd.DataFrame(index=source.var_names))
            prepared = prepare_counts(counts)
            donor_dir = out / f"donor_{donor_number:02d}"
            donor_dir.mkdir()
            prepared.obs[["cluster"]].to_csv(donor_dir / "clusters.tsv", sep="\t", index_label="cell_id")
            manifest["timings"].append({"donor": donor, "stage": "preprocessing", "seconds": perf_counter() - tick})
            references = {reference_source: donor_truth}
            if protein is not None:
                references["protein_posthoc"] = protein.reindex(donor_truth.index).fillna("")
            for ref_source, ref in references.items():
                for level in LEVELS:
                    valid = ref[f"reference_{level}"].map(known)
                    if valid.any():
                        ceiling, purity = cluster_purity_ceiling(prepared.obs.loc[valid, "cluster"], ref.loc[valid, f"reference_{level}"])
                        all_purities.append({"donor": donor, "reference_source": ref_source, "level": level,
                            "n_evaluable": int(valid.sum()), "n_unmapped_reference": int((~valid).sum()), "cluster_purity_ceiling": ceiling})
                        purity.to_csv(donor_dir / f"{ref_source}_{level}_cluster_purity.tsv", sep="\t", index=False)
                    else:
                        all_purities.append({"donor": donor, "reference_source": ref_source, "level": level,
                            "n_evaluable": 0, "n_unmapped_reference": len(ref), "cluster_purity_ceiling": np.nan})
            for scenario, removed in removals.items():
                retained = [name for name in active if name not in removed]
                scenario_panel = deepcopy(panel)
                # Entire subtrees are removed so surviving parent pointers agree.
                scenario_panel.CELLS = {name: cell for name, cell in scenario_panel.CELLS.items() if name not in removed}
                for cell in scenario_panel.CELLS.values():
                    cell.minor = [child for child in cell.minor if child.name not in removed]
                flat_panel = scenario_panel.select_cells(retained, include_children=False)
                for method, spec in METHODS.items():
                    tick = perf_counter()
                    work = ad.AnnData(prepared.X, obs=prepared.obs[["cluster"]].copy(), var=pd.DataFrame(index=prepared.var_names))
                    work.layers["lognorm"] = prepared.layers["lognorm"]
                    if spec["hierarchical"]:
                        evidence = run_annotation_evidence(work, "cluster", methods=("marker_manager",), marker_config=scenario_panel,
                            marker_method=spec["method"], hierarchical=True, layer="lognorm", marker_options=spec["marker_options"])
                    else:
                        evidence = run_marker_annotation_evidence(work, "cluster", flat_panel, method=spec["method"], layer="lognorm", **spec["marker_options"])
                    manifest["timings"].append({"donor": donor, "scenario": scenario, "method": method, "stage": "annotation", "seconds": perf_counter() - tick})
                    if evidence.cluster.astype(str).duplicated().any():
                        raise ValueError("Duplicate cluster predictions")
                    mapping = evidence.assign(cluster=evidence.cluster.astype(str)).set_index("cluster").marker_label
                    predicted = prepared.obs.cluster.astype(str).map(mapping).fillna("Unknown").astype(str)
                    if set(predicted) - set(retained) - {"Unknown"}:
                        raise ValueError("Method predicted an excluded or unmapped identity")
                    prediction_rows = donor_truth.copy()
                    prediction_rows["method"], prediction_rows["scenario"] = method, scenario
                    prediction_rows["cluster"] = prepared.obs.cluster.astype(str)
                    prediction_rows["raw_prediction"] = predicted
                    for level in LEVELS:
                        prediction_rows[f"predicted_{level}"] = predicted.map(lambda name: mapped_prediction(name, ontology, level))
                    rejection, rejection_cells = score_rejection(donor_truth, predicted, ontology, removed, available_nodes=retained)
                    rejection.update(donor=donor, method=method, scenario=scenario)
                    all_rejections.append(rejection)
                    prediction_rows = prediction_rows.join(rejection_cells.set_index("cell_id").drop(columns=["strict_unknown"]))
                    all_predictions.append(prediction_rows.reset_index(drop=True))
                    for ref_source, ref in references.items():
                        for scope_panel in (None, panel_level_labels(ontology, retained)):
                            metrics, per_class, confusion = score_levels(ref, predicted, ontology,
                                classes_by_level=classes_by_source[ref_source], panel_labels=scope_panel)
                            for table in [metrics, per_class, confusion]:
                                for key, value in {"donor": donor, "method": method, "scenario": scenario,
                                    "reference_source": ref_source, "evaluation_scope": "all_reference" if scope_panel is None else "in_panel"}.items():
                                    table[key] = value
                            all_metrics.append(metrics)
                            all_per_class.append(per_class)
                            all_confusions.append(confusion)
                    tag = f"{scenario}_{method}"
                    evidence.to_csv(donor_dir / f"{tag}_cluster_evidence.tsv", sep="\t", index=False)
                    namespace = work.uns["sclucid"]["analysis"]["annotation"]
                    manifest["method_parameters"][f"{donor}/{tag}"] = {key: value for key, value in namespace.items() if key.endswith("_params") and isinstance(value, dict)}
                    for key, table in namespace.items():
                        if isinstance(table, pd.DataFrame) and not table.empty:
                            table.to_csv(donor_dir / f"{tag}_{key}.tsv", sep="\t", index=False)
                    del work
            # Save incrementally after each donor, preserving partial evidence on failure.
            pd.concat(all_predictions, ignore_index=True).to_csv(out / "cell_predictions.tsv", sep="\t", index=False)
            pd.concat(all_metrics, ignore_index=True).to_csv(out / "donor_metrics.tsv", sep="\t", index=False)
            pd.DataFrame(all_rejections).to_csv(out / "donor_rejection.tsv", sep="\t", index=False)
            save_manifest()
            del prepared, counts
        metrics = pd.concat(all_metrics, ignore_index=True)
        pd.concat(all_per_class, ignore_index=True).to_csv(out / "per_class_metrics.tsv", sep="\t", index=False)
        pd.concat(all_confusions, ignore_index=True).to_csv(out / "confusion_long.tsv", sep="\t", index=False)
        pd.DataFrame(all_purities).to_csv(out / "cluster_purity_ceiling.tsv", sep="\t", index=False)
        aggregate, paired = donor_equal_and_paired(metrics)
        aggregate.to_csv(out / "donor_equal_summary.tsv", sep="\t", index=False)
        paired.to_csv(out / "paired_differences.tsv", sep="\t", index=False)
        rejection_table = pd.DataFrame(all_rejections)
        rejection_measures = [f"{category}_rate" for category in OOD_CATEGORIES] + ["in_panel_strict_unknown_rate"] + [f"in_panel_{level}_rejection_rate" for level in LEVELS]
        rejection_table["reference_source"] = reference_source
        rejection_table["level"] = "ontology_rejection"
        rejection_summary, rejection_paired = donor_equal_and_paired(rejection_table, measures=rejection_measures)
        rejection_summary.to_csv(out / "donor_equal_rejection_summary.tsv", sep="\t", index=False)
        rejection_paired.to_csv(out / "paired_rejection_differences.tsv", sep="\t", index=False)
        manifest["status"] = "COMPLETED"
    except Exception as error:
        manifest.update(status="FAILED", error=f"{type(error).__name__}: {error}")
        raise
    finally:
        save_manifest()
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ["input-h5ad", "truth-tsv", "marker-toml", "ontology-json", "output-dir"]:
        parser.add_argument(f"--{arg}", type=Path, required=True)
    parser.add_argument("--protein-truth-tsv", type=Path)
    args = parser.parse_args()
    result = run(**vars(args))
    print(json.dumps({"status": result["status"], "test_donors": result["test_donors"]}))


if __name__ == "__main__":
    main()
