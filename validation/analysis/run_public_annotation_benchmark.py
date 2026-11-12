#!/usr/bin/env python3
"""Frozen public-data annotation comparison against an independent label proxy.

B is the current overlap control, C is flat native AUROC/detection evidence,
and D uses the same active identity nodes with their parent hierarchy. Historical
A is NOT_RUN: current overlap is not a reconstruction of the old implementation.
Reference labels are never attached to an object passed to annotation methods.
This runner neither tunes parameters nor approves annotations for downstream use.
"""
from __future__ import annotations

import argparse
import hashlib
from importlib.metadata import PackageNotFoundError, version
import json
import os
import tempfile
from pathlib import Path
import sys
from time import perf_counter

# Keep Numba caches writable when the environment itself is read-only.
os.environ.setdefault("NUMBA_CACHE_DIR", str(Path(tempfile.gettempdir()) / "sclucid_numba_cache"))
os.environ.setdefault("MPLBACKEND", "Agg")
os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "sclucid_matplotlib_cache"))

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from sklearn.metrics import accuracy_score, precision_recall_fscore_support

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from scLucid.analysis.annotation import run_annotation_evidence, run_marker_annotation_evidence
from scLucid.utils.manager import Manager

SEED = 42
PREPROCESSING = {
    "normalize_target_sum": 10000, "hvg_n_top_genes": 2000, "hvg_flavor": "seurat",
    "pca_n_comps": 30, "pca_zero_center": True, "pca_solver": "arpack",
    "scale_genes": False, "n_neighbors": 15, "leiden_resolution": 0.6,
    "leiden_flavor": "leidenalg", "random_state": SEED,
}
NATIVE_STEP2_OPTIONS = {
    "min_overlap": 1, "min_marker_coverage": 0.25, "min_detection": 0.1,
    "min_auc": 0.5, "min_confidence": 0.5, "min_score_margin": 0.05,
    "marker_summary": "max", "top_n_markers": 50,
}
METHODS = {
    "B_overlap_flat": {"method": "overlap", "hierarchical": False,
        "marker_options": {"min_overlap": 1, "min_confidence": 0.05,
            "min_score_margin": 0.0, "min_marker_coverage": 0.0, "top_n_markers": 50}},
    "C_auroc_flat": {"method": "auroc_detection", "hierarchical": False,
        "marker_options": dict(NATIVE_STEP2_OPTIONS)},
    "D_auroc_hierarchical": {"method": "auroc_detection", "hierarchical": True,
        "marker_options": dict(NATIVE_STEP2_OPTIONS)},
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def evaluate_predictions(reference, predicted, classes):
    """Unknown counts as incorrect; all truth classes remain in macro-F1."""
    truth = np.asarray(reference, dtype=str)
    pred = np.asarray(predicted, dtype=str)
    classes = list(classes)
    if not len(truth) or truth.shape != pred.shape:
        raise ValueError("Nonempty equally sized reference/predicted arrays are required")
    if "Unknown" in classes or set(truth) - set(classes):
        raise ValueError("Fixed classes must cover truth and must not contain Unknown")
    if set(pred) - set(classes) - {"Unknown"}:
        raise ValueError("Predictions must be explicitly mapped to a truth class or Unknown")
    precision, recall, f1, support = precision_recall_fscore_support(
        truth, pred, labels=classes, zero_division=0
    )
    covered = pred != "Unknown"
    metrics = {
        "n_cells": len(truth), "n_covered": int(covered.sum()),
        "accuracy": float(accuracy_score(truth, pred)), "macro_f1": float(np.mean(f1)),
        "coverage": float(covered.mean()),
        "conditional_accuracy": float(accuracy_score(truth[covered], pred[covered])) if covered.any() else None,
    }
    per_class = pd.DataFrame({"reference_class": classes, "precision": precision,
        "recall": recall, "f1": f1, "support": support,
        "n_predicted": [int((pred == label).sum()) for label in classes]})
    confusion = pd.crosstab(pd.Series(truth, name="reference_class"), pd.Series(pred, name="predicted_class"))
    confusion = confusion.reindex(index=classes, columns=classes + ["Unknown"], fill_value=0)
    return metrics, per_class, confusion


def cluster_purity_ceiling(clusters, reference):
    """Best possible cell accuracy when each cluster receives one broad label."""
    cross = pd.crosstab(pd.Series(np.asarray(clusters, dtype=str), name="cluster"),
                        pd.Series(np.asarray(reference, dtype=str), name="reference_class"))
    if cross.empty:
        raise ValueError("Cannot calculate purity for empty data")
    per_cluster = pd.DataFrame({"cluster": cross.index, "n_cells": cross.sum(axis=1).values,
        "dominant_reference_class": cross.idxmax(axis=1).values,
        "dominant_n_cells": cross.max(axis=1).values})
    per_cluster["purity"] = per_cluster.dominant_n_cells / per_cluster.n_cells
    return float(cross.max(axis=1).sum() / cross.to_numpy().sum()), per_cluster


def _load_mapping(path):
    mapping = json.loads(path.read_text())
    if not isinstance(mapping, dict) or not mapping or any(
        not isinstance(key, str) or not key.strip() or not isinstance(value, str) or not value.strip()
        for key, value in mapping.items()
    ):
        raise ValueError(f"{path} must contain a nonempty string-to-string JSON mapping")
    return mapping


def prepare_counts(source):
    """Remove all source metadata before fixed, unsupervised preprocessing."""
    if not sparse.issparse(source.X):
        raise ValueError("Input X must be a sparse counts matrix")
    values = source.X.data
    if not np.isfinite(values).all() or (values < 0).any() or not np.allclose(values, np.round(values), rtol=0, atol=1e-6):
        raise ValueError("Input X must contain finite nonnegative integer counts")
    for names in [source.obs_names, source.var_names]:
        if names.has_duplicates or names.empty or any(pd.isna(name) or not str(name).strip() for name in names):
            raise ValueError("Unique nonempty cell and gene-symbol identifiers are required")
    if np.asarray(source.X.sum(axis=1)).ravel().min() <= 0:
        raise ValueError("Zero-count cells must be resolved before this frozen benchmark")
    if min(source.shape) <= PREPROCESSING["pca_n_comps"]:
        raise ValueError("The frozen PCA30 pipeline requires more than 30 cells and genes")
    work = ad.AnnData(source.X.astype(np.float32).tocsr(),
        obs=pd.DataFrame(index=source.obs_names.copy()), var=pd.DataFrame(index=source.var_names.copy()))
    sc.pp.normalize_total(work, target_sum=PREPROCESSING["normalize_target_sum"])
    sc.pp.log1p(work)
    work.layers["lognorm"] = work.X.copy()
    sc.pp.highly_variable_genes(work, n_top_genes=min(2000, work.n_vars), flavor="seurat")
    hvg = work.var["highly_variable"].to_numpy()
    if hvg.sum() <= 30:
        raise ValueError("Fewer than 31 selected HVGs cannot support frozen PCA30")
    reduced = work[:, hvg].copy()
    sc.tl.pca(reduced, n_comps=30, zero_center=True, svd_solver="arpack", random_state=SEED)
    work.obsm["X_pca"] = reduced.obsm["X_pca"]
    sc.pp.neighbors(work, n_neighbors=15, n_pcs=30, use_rep="X_pca", random_state=SEED)
    sc.tl.leiden(work, resolution=0.6, random_state=SEED, flavor="leidenalg", key_added="cluster", directed=True, n_iterations=-1)
    return work


def run(input_h5ad, truth_tsv, marker_toml, label_mapping, prediction_mapping, output_dir,
        *, save_prepared=False, dataset_id="public_dataset", reference_description="external author label proxy"):
    started = perf_counter()
    paths = {name: Path(value).resolve() for name, value in {
        "input_h5ad": input_h5ad, "truth_tsv": truth_tsv, "marker_toml": marker_toml,
        "label_mapping": label_mapping, "prediction_mapping": prediction_mapping}.items()}
    output_dir = Path(output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    if any(output_dir.iterdir()):
        raise ValueError("Output directory must be empty to preserve previous benchmark evidence")
    truth_map = _load_mapping(paths["label_mapping"])
    prediction_map = _load_mapping(paths["prediction_mapping"])
    source = ad.read_h5ad(paths["input_h5ad"])
    truth = pd.read_csv(paths["truth_tsv"], sep="\t", dtype=str, keep_default_na=False)
    if not {"cell_id", "reference_label"}.issubset(truth.columns):
        raise ValueError("Truth TSV requires cell_id and reference_label")
    if truth.cell_id.duplicated().any() or truth.cell_id.str.strip().eq("").any():
        raise ValueError("Truth cell IDs must be unique and nonempty")
    if set(truth.cell_id) != set(source.obs_names):
        raise ValueError("Truth TSV cell IDs must exactly match the input h5ad")
    truth = truth.set_index("cell_id").loc[source.obs_names, "reference_label"]
    missing_truth = set(truth) - set(truth_map)
    if missing_truth:
        raise ValueError(f"Unmapped raw truth labels: {sorted(missing_truth)}")
    broad_truth = truth.map(truth_map)
    classes = sorted(set(broad_truth))
    if "Unknown" in classes:
        raise ValueError("Truth Unknown cannot count as a correct abstention")
    manager = Manager(str(paths["marker_toml"]), case_sensitive=True)
    active = [name for name, cell in manager.CELLS.items() if cell.markers
        and cell.metadata.get("kind", "cell_type") == "cell_type"
        and cell.metadata.get("use_for_global_annotation", True)]
    if not active or set(active) - set(prediction_map):
        raise ValueError(f"Every active identity needs a prediction mapping; missing={sorted(set(active) - set(prediction_map))}")
    if set(prediction_map.values()) - set(classes) - {"Unknown"}:
        raise ValueError("Prediction mapping values must be fixed truth classes or Unknown")
    # Flat methods compete over all active nodes, not just roots. Tree ancestry
    # is the only routing difference for D; marker definitions remain identical.
    flat_manager = manager.select_cells(active, include_children=False)
    source_files = [Path(__file__).resolve(), ROOT / "src/scLucid/utils/manager.py"]
    source_files += sorted((ROOT / "src/scLucid/analysis/annotation").glob("*.py"))
    manifest = {
        "dataset_id": dataset_id, "reference_description": reference_description,
        "reference_is_gold_standard": False, "status": "RUNNING", "manual_review_passed": False,
        "historical_A": {"status": "NOT_RUN", "reason": "historical implementation not reconstructed"},
        "B_is_current_overlap_control": True,
        "native_threshold_source": "existing Step2 notebook preset, frozen before inspecting metrics",
        "comparison_boundary": "B versus C/D compares both the scoring method and its source-specific acceptance thresholds; only C versus D isolates hierarchy routing. Threshold scales are not interchangeable.",
        "preprocessing": PREPROCESSING,
        "methods": METHODS, "active_marker_nodes": active, "truth_classes": classes,
        "truth_label_mapping": truth_map, "prediction_label_mapping": prediction_map,
        "active_marker_definitions": {name: {"positive": manager.CELLS[name].markers,
            "negative": manager.CELLS[name].negative_markers,
            "parent": manager.CELLS[name].parent.name if manager.CELLS[name].parent else None}
            for name in active},
        "label_access": "separate truth TSV evaluated only after each method returns; annotation obs contains cluster only",
        "evaluation_level": "mapped broad label agreement; no fine subtype accuracy claim",
        "inputs": {name: {"path": str(path), "sha256": sha256(path)} for name, path in paths.items()},
        "source_sha256": {str(path.relative_to(ROOT)): sha256(path) for path in source_files},
        "package_versions": {},
    }
    for package in ["scanpy", "anndata", "numpy", "pandas", "scipy", "scikit-learn", "leidenalg", "igraph"]:
        try:
            manifest["package_versions"][package] = version(package)
        except PackageNotFoundError:
            manifest["package_versions"][package] = "unavailable"
    manifest_path = output_dir / "manifest.json"
    manifest_path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2))
    try:
        tick = perf_counter()
        work = prepare_counts(source)
        del source
        manifest["preprocessing_seconds"] = perf_counter() - tick
        manifest["n_cells"], manifest["n_genes"] = work.shape
        manifest["n_hvg_actual"] = int(work.var.highly_variable.sum())
        manifest["n_clusters"] = int(work.obs.cluster.nunique())
        ceiling, purity = cluster_purity_ceiling(work.obs.cluster, broad_truth)
        manifest["cluster_purity_ceiling"] = ceiling
        purity.to_csv(output_dir / "cluster_purity.tsv", sep="\t", index=False)
        predictions = pd.DataFrame({"cell_id": work.obs_names, "cluster": work.obs.cluster.astype(str).values,
            "raw_reference_label": truth.values, "reference_label": broad_truth.values})
        metrics_rows, per_class_rows, timings = [], [], []
        manifest["method_parameters"] = {}
        for name, spec in METHODS.items():
            tick = perf_counter()
            # Construct a fresh, minimal input. No source obs/uns/truth or prior
            # method predictions are accessible to the annotation function.
            method_data = ad.AnnData(work.X, obs=work.obs[["cluster"]].copy(), var=pd.DataFrame(index=work.var_names))
            method_data.layers["lognorm"] = work.layers["lognorm"]
            if spec["hierarchical"]:
                evidence = run_annotation_evidence(method_data, "cluster", methods=("marker_manager",),
                    marker_config=manager, marker_method=spec["method"], hierarchical=True, layer="lognorm",
                    marker_options=spec["marker_options"])
                label_column = "marker_label"
            else:
                evidence = run_marker_annotation_evidence(method_data, "cluster", flat_manager,
                    method=spec["method"], layer="lognorm", **spec["marker_options"])
                label_column = "marker_label"
            elapsed = perf_counter() - tick
            if evidence.cluster.astype(str).duplicated().any():
                raise ValueError(f"{name}: duplicate cluster predictions")
            mapping = evidence.assign(cluster=evidence.cluster.astype(str)).set_index("cluster")[label_column]
            raw_prediction = work.obs.cluster.astype(str).map(mapping).fillna("Unknown").astype(str)
            unknown_labels = set(raw_prediction) - set(prediction_map) - {"Unknown"}
            if unknown_labels:
                raise ValueError(f"{name}: unmapped predicted labels {sorted(unknown_labels)}")
            broad_prediction = raw_prediction.map({**prediction_map, "Unknown": "Unknown"})
            predictions[f"{name}_raw"] = raw_prediction.values
            predictions[name] = broad_prediction.values
            metrics, per_class, confusion = evaluate_predictions(broad_truth, broad_prediction, classes)
            metrics_rows.append({"method": name, **metrics, "cluster_purity_ceiling": ceiling})
            per_class.insert(0, "method", name)
            per_class_rows.append(per_class)
            evidence.to_csv(output_dir / f"{name}_cluster_evidence.tsv", sep="\t", index=False)
            confusion.to_csv(output_dir / f"{name}_confusion.tsv", sep="\t")
            ns = method_data.uns["sclucid"]["analysis"]["annotation"]
            for key, value in ns.items():
                if isinstance(value, pd.DataFrame) and not value.empty:
                    value.to_csv(output_dir / f"{name}_{key}.tsv", sep="\t", index=False)
            manifest["method_parameters"][name] = {key: value for key, value in ns.items()
                if key.endswith("_params") and isinstance(value, dict)}
            timings.append({"method": name, "annotation_seconds": elapsed})
            del method_data
        predictions.to_csv(output_dir / "cell_predictions.tsv", sep="\t", index=False)
        pd.DataFrame(metrics_rows).to_csv(output_dir / "metrics.tsv", sep="\t", index=False)
        pd.concat(per_class_rows, ignore_index=True).to_csv(output_dir / "per_class_metrics.tsv", sep="\t", index=False)
        pd.DataFrame(timings).to_csv(output_dir / "timings.tsv", sep="\t", index=False)
        if save_prepared:
            work.uns["public_annotation_benchmark"] = {"manual_review_passed": False, "purpose": "frozen unsupervised preprocessing only"}
            work.write_h5ad(output_dir / "prepared_unreviewed.h5ad")
        manifest["status"] = "COMPLETED"
    except Exception as exc:
        manifest["status"] = "FAILED"
        manifest["error"] = f"{type(exc).__name__}: {exc}"
        raise
    finally:
        manifest["total_seconds"] = perf_counter() - started
        manifest_path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2,
            default=lambda obj: obj.tolist() if isinstance(obj, np.ndarray) else obj.item() if isinstance(obj, np.generic) else str(obj)))
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ["input-h5ad", "truth-tsv", "marker-toml", "label-mapping", "prediction-mapping", "output-dir"]:
        parser.add_argument(f"--{flag}", type=Path, required=True)
    parser.add_argument("--save-prepared", action="store_true")
    parser.add_argument("--dataset-id", default="public_dataset")
    parser.add_argument("--reference-description", default="external author label proxy, not a gold standard")
    args = parser.parse_args()
    manifest = run(**vars(args))
    print(json.dumps({"status": manifest["status"], "n_cells": manifest["n_cells"],
        "n_clusters": manifest["n_clusters"], "output_dir": str(args.output_dir)}, ensure_ascii=False))


if __name__ == "__main__":
    main()
