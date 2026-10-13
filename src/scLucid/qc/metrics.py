"""
Quality control metrics calculation for single-cell RNA-seq data.

This module provides functions for calculating and visualizing quality control
metrics for single-cell datasets, with robust parameter validation,
auto-detection of sample keys, and user-friendly logging.
"""

import logging
import re
from importlib.metadata import version
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple, Union

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sparse
import seaborn as sns
from anndata import AnnData

from scLucid.plotting.plotting_utils import _show_or_close
from scLucid.utils.helpers import assess_matrix_semantics

from .artifacts import record_qc_artifact_contract
from .config import MetricsReportingConfig

log = logging.getLogger(__name__)

__all__ = ["calculate_qc_metric"]


# --- Helper Functions ---
_NON_QC_VAR_COLUMNS = {
    "highly_variable",
    "highly_variable_nbatches",
    "highly_variable_intersection",
}


def _is_gene_set_var_column(values: pd.Series) -> bool:
    """Return True when a var column can be passed to scanpy as a gene-set mask."""
    if pd.api.types.is_bool_dtype(values):
        return True
    if pd.api.types.is_numeric_dtype(values):
        unique = pd.Series(values.dropna().unique())
        return not unique.empty and unique.isin([0, 1]).all()
    return False


def _coerce_metrics_reporting_config(
    reporting_config: Optional[MetricsReportingConfig],
    kwargs: Dict[str, Any],
) -> MetricsReportingConfig:
    """Merge legacy keyword overrides through Pydantic instead of silent setattr."""
    config_data = reporting_config.to_dict() if reporting_config is not None else {}
    overrides = dict(kwargs)
    if "show" in overrides and "show_plots" not in overrides:
        overrides["show_plots"] = overrides.pop("show")

    valid_fields = set(MetricsReportingConfig.model_fields)
    unknown = sorted(set(overrides) - valid_fields)
    if unknown:
        raise TypeError(
            "Unknown calculate_qc_metric reporting option(s): "
            f"{unknown}. Use MetricsReportingConfig fields: {sorted(valid_fields)}."
        )
    config_data.update(overrides)
    return MetricsReportingConfig(**config_data)


def _assess_count_like_matrix(adata: AnnData) -> Dict[str, Any]:
    """Return lightweight evidence about whether ``adata.X`` looks count-like."""
    result = assess_matrix_semantics(
        adata,
        semantics="raw_counts",
        max_cells=adata.n_obs,
        max_genes=adata.n_vars,
    )
    diagnostics = result.get("diagnostics", {})
    warnings = result.get("warnings", [])
    # Map assess_matrix_semantics warnings to stable machine-readable codes.
    code_map = {
        "Matrix is None": "missing_matrix",
        "Matrix is empty": "empty_matrix",
        "No finite values in matrix": "no_finite_values",
        "Matrix contains negative values": "matrix_contains_negative_values",
        "Matrix contains too many non-integer positive values": "matrix_contains_fractional_positive_values",
        "Matrix is too dense for raw counts": "matrix_has_low_sparsity",
        "Matrix max value": "matrix_max_value_too_small",
    }
    coded_warnings = []
    for w in warnings:
        matched_code = None
        for prefix, code in code_map.items():
            if w.startswith(prefix):
                matched_code = code
                break
        coded_warnings.append(matched_code or w)

    if result["is_count_like"]:
        reason: Optional[str] = None
    elif not coded_warnings:
        reason = "unknown"
    else:
        reason = coded_warnings[0]

    return {
        "count_like": result["is_count_like"],
        "warnings": coded_warnings,
        "reason": reason,
        "min_value": diagnostics.get("min_value"),
        "max_value": diagnostics.get("max_value"),
        "fractional_positive_fraction": diagnostics.get("fractional_positive_rate"),
        "zero_fraction": diagnostics.get("zero_fraction"),
        "matrix_kind": "sparse" if sparse.issparse(adata.X) else "dense",
        "note": (
            "QC metrics are most interpretable on raw or count-like UMI matrices. "
            "Fractional, negative, or unusually dense matrices may already be normalized."
        ),
    }


def _build_gene_set_provenance(
    *,
    validated_patterns: Dict[str, str],
    extra_gene_sets: Optional[Dict[str, Union[str, List[str]]]],
    qc_vars: List[str],
    adata: AnnData,
) -> Dict[str, Dict[str, Any]]:
    """Record how each QC gene-set mask was defined and how many genes matched."""
    provenance: Dict[str, Dict[str, Any]] = {}
    extra_gene_sets = extra_gene_sets or {}
    for name in qc_vars:
        source = "existing_var_column"
        definition_type = "var_mask"
        if name in validated_patterns:
            source = "regex"
            definition_type = "regex"
        elif name in extra_gene_sets and isinstance(extra_gene_sets[name], list):
            source = "provided_gene_list"
            definition_type = "gene_list"

        matched = (
            int(pd.Series(adata.var[name]).fillna(False).astype(bool).sum())
            if name in adata.var
            else 0
        )
        provenance[name] = {
            "source": source,
            "definition_type": definition_type,
            "matched_genes": matched,
        }
        if name in validated_patterns:
            provenance[name]["pattern"] = validated_patterns[name]
        if name in extra_gene_sets and isinstance(extra_gene_sets[name], list):
            provenance[name]["requested_genes"] = len(extra_gene_sets[name])
    return provenance


def _find_sample_key(adata: AnnData, sample_key: Optional[str] = None) -> str:
    """
    Automatically detect the sample key column in adata.obs.

    Returns the first matching column from a list of common names, or raises an error.
    """
    if sample_key and sample_key in adata.obs.columns:
        return sample_key
    # Priority: explicit batch keys first (common in multi-sample designs),
    # then sample keys.
    for key in ["sampleID", "batch", "Batch", "sample", "Sample"]:
        if key in adata.obs.columns:
            log.info(f"Auto-detected sample/group column: {key}")
            return key
    raise ValueError(
        "No valid sample key found in adata.obs. Please provide a sample_key argument."
    )


def _export_qc_stats(
    adata: AnnData,
    sample_key: str,
    percent_top_cols: List[str],
    outdir: Optional[str] = None,
    export_csv: bool = True,
    export_xlsx: bool = False,
    print_summary: bool = True,
) -> Dict[str, pd.DataFrame]:
    """
    Export per-sample and global QC statistics as CSV/XLSX tables.

    Args:
        adata: AnnData object with calculated QC metrics.
        sample_key: obs key used for grouping samples.
        percent_top_cols: obs keys for percent of top genes.
        outdir: Directory for saving summary tables.
        export_csv: Whether to save CSV files.
        export_xlsx: Whether to save XLSX file.
        print_summary: Whether to print summaries to the log.

    Returns:
        Dictionary with per-sample and global summary DataFrames.
    """
    # Define standard metrics to look for
    standard_metrics = [
        "total_counts",
        "n_genes_by_counts",
        "pct_counts_mt",
        "pct_counts_ribo",
        "pct_counts_hb",
    ]

    # Filter metrics to only include columns that actually exist in adata.obs
    metrics = [metric for metric in standard_metrics if metric in adata.obs.columns]
    if percent_top_cols:
        metrics.extend([col for col in percent_top_cols if col in adata.obs.columns])

    if not metrics:
        log.warning("No QC metrics found to export.")
        return {}

    # Calculate per-sample and global statistics
    sample_stats = adata.obs.groupby(sample_key, observed=False)[metrics].describe()
    global_stats = adata.obs[metrics].describe().T

    if outdir:
        Path(outdir).mkdir(parents=True, exist_ok=True)
        if export_csv:
            sample_stats.to_csv(Path(outdir) / "qc_stats_per_sample.csv")
            global_stats.to_csv(Path(outdir) / "qc_stats_global.csv")
        if export_xlsx:
            with pd.ExcelWriter(Path(outdir) / "qc_stats.xlsx") as writer:
                sample_stats.to_excel(writer, sheet_name="per_sample")
                global_stats.to_excel(writer, sheet_name="global")

    if print_summary:
        log.info("==== Global QC Metrics Summary ====")
        log.info(global_stats)
        log.info("==== Per Sample QC Metrics (head) ====")
        log.info(sample_stats.head(10))

    return {"sample": sample_stats, "global": global_stats}


def _get_outlier_thresholds(tissue_type: Optional[str] = None) -> Dict[str, float]:
    """Return review-only warning thresholds that respect tissue context.

    Tumor tissues often carry elevated mitochondrial signal as a biological
    feature rather than a purely technical artifact, so the mitochondrial
    warning threshold is relaxed. These thresholds only generate reviewer tips;
    formal filtering is handled by the filtering module.
    """
    is_tumor = bool(tissue_type) and any(
        hint in str(tissue_type).lower() for hint in ("tumor", "cancer", "carcinoma")
    )
    return {
        "mt_percent": 25.0 if is_tumor else 15.0,
        "min_median_genes": 1000.0,
        "top_gene_percent": 60.0,
    }


def _detect_qc_outliers(
    adata: AnnData,
    sample_key: str,
    percent_top_cols: List[str],
    outdir: Optional[str] = None,
    tissue_type: Optional[str] = None,
) -> List[str]:
    """
    Detect and log potential review-only outlier samples/metrics.

    This helper does not create ``.obs`` filtering labels and does not affect
    downstream cell filtering. It only records reviewer-facing warnings.

    Args:
        adata: AnnData object with QC metrics.
        sample_key: obs key for grouping.
        percent_top_cols: obs keys for percent of top genes.
        outdir: Directory to save tips/warnings.
        tissue_type: Optional tissue hint used to pick MT threshold.

    Returns:
        List of textual warnings or suggestions.
    """
    tips = []
    warn = log.warning
    thresholds = _get_outlier_thresholds(tissue_type)
    mt_threshold = thresholds["mt_percent"]
    min_gene_threshold = int(thresholds["min_median_genes"])
    top_gene_threshold = thresholds["top_gene_percent"]

    # Mitochondrial percentage warning
    if "pct_counts_mt" in adata.obs.columns:
        mt_stats = adata.obs.groupby(sample_key, observed=False)["pct_counts_mt"].mean()
        for s, v in mt_stats.items():
            if v > mt_threshold:
                warn(
                    f"[QC Alert] Sample {s} has a high mean mitochondrial content: {v:.1f}%. "
                    f"Threshold for this tissue context is {mt_threshold:.1f}%."
                )
                tips.append(f"{s} mt_mean={v:.1f}%")

    # Loop through all top gene columns for outlier detection
    for col in percent_top_cols:
        if col in adata.obs.columns:
            m = re.search(r"pct_counts_in_top_(\d+)_genes", col)
            top_n = int(m.group(1)) if m else "N"
            top_gene_stats = adata.obs.groupby(sample_key, observed=False)[col].mean()
            for s, v in top_gene_stats.items():
                if v > top_gene_threshold:
                    warn(
                        f"[QC Alert] Sample {s} has a high mean Top-{top_n} gene fraction: {v:.1f}%. "
                        "This could indicate low-complexity libraries or technical artifacts."
                    )
                    tips.append(f"{s} top{top_n}_mean={v:.1f}%")

    # Detected gene number warning
    if "n_genes_by_counts" in adata.obs.columns:
        gene_stats = adata.obs.groupby(sample_key, observed=False)["n_genes_by_counts"].median()
        for s, v in gene_stats.items():
            if v < min_gene_threshold:
                warn(
                    f"[QC Alert] Sample {s} has a low median of genes detected: {int(v)}. Possible low quality."
                )
                tips.append(f"{s} median_n_genes={int(v)}")

    if outdir and tips:
        with open(Path(outdir) / "qc_outlier_tips.txt", "w") as f:
            f.write("\n".join(tips))
    return tips


def _sample_context_metadata(
    adata: AnnData,
    *,
    sample_key: str,
    sample_context_key: Optional[str],
    tissue_type: Optional[str],
) -> Dict[str, Any]:
    """Summarize sample-level context metadata for QC review."""
    metadata: Dict[str, Any] = {
        "global_tissue_type": tissue_type,
        "sample_context_key": sample_context_key,
        "source": "global_tissue_type_only",
        "available": False,
        "note": (
            "Global tissue_type describes project context only. Use sample_context_key "
            "for sample-level roles such as tumor, normal, adjacent, or control."
        ),
    }
    if sample_context_key is None:
        return metadata
    if sample_context_key not in adata.obs.columns:
        metadata["source"] = "missing_obs_column"
        metadata["missing_column"] = sample_context_key
        return metadata

    metadata["available"] = True
    metadata["source"] = "obs_column"
    metadata["value_counts"] = {
        str(k): int(v) for k, v in adata.obs[sample_context_key].value_counts(dropna=False).items()
    }
    if sample_key in adata.obs.columns:
        grouped = (
            adata.obs[[sample_key, sample_context_key]]
            .astype(str)
            .drop_duplicates()
            .groupby(sample_key, observed=False)[sample_context_key]
            .apply(lambda values: sorted(set(values)))
        )
        metadata["sample_context_by_sample"] = {
            str(sample): [str(v) for v in values] for sample, values in grouped.items()
        }
    return metadata


def _produced_qc_columns(adata: AnnData) -> Dict[str, List[str]]:
    """Classify QC columns produced or preserved by metrics calculation."""
    metric_cols = [
        col
        for col in adata.obs.columns
        if col in {"total_counts", "n_genes_by_counts", "log1p_total_counts", "log1p_n_genes_by_counts"}
        or col.startswith("pct_counts_")
        or col.startswith("log1p_")
    ]
    downstream_consumed = [
        col
        for col in [
            "total_counts",
            "n_genes_by_counts",
            "log1p_total_counts",
            "log1p_n_genes_by_counts",
            "pct_counts_mt",
            "pct_counts_hb",
            "pct_counts_in_top_20_genes",
        ]
        if col in adata.obs.columns
    ]
    return {
        "produced_obs_columns": sorted(metric_cols),
        "downstream_consumed_obs_columns": downstream_consumed,
        "review_only_obs_columns": [
            col
            for col in sorted(metric_cols)
            if col.startswith("pct_counts_in_top_") or col == "pct_counts_ribo"
        ],
    }


def _sample_for_plotting(
    adata: AnnData,
    max_cells: int = 50000,
    sample_key: str = "sampleID",
    min_cells_per_sample: int = 100,
    random_state: int = 61,
) -> AnnData:
    """
    Sample cells for plotting when the dataset is too large.

    Samples are represented in proportion to their size, with a small floor to
    keep rare samples visible. If ``sample_key`` is absent, simple random
    sampling is used.

    Args:
        adata: Input AnnData object.
        max_cells: Maximum number of cells to sample for plotting.
        sample_key: Key to stratify sampling by samples.
        min_cells_per_sample: Minimum cells retained per sample.
        random_state: Random state for reproducibility.

    Returns:
        Sampled AnnData object.
    """
    if adata.n_obs <= max_cells:
        return adata

    log.info(
        f"Large dataset detected ({adata.n_obs} cells), sampling {max_cells} cells for visualization..."
    )

    rng = np.random.default_rng(random_state)

    # Stratified sampling by sample, proportional to sample size.
    if sample_key in adata.obs.columns:
        sample_counts = adata.obs[sample_key].value_counts()
        n_samples = len(sample_counts)
        available_budget = max_cells - min_cells_per_sample * n_samples
        if available_budget < 0:
            min_cells_per_sample = max(1, max_cells // n_samples)
            available_budget = max_cells - min_cells_per_sample * n_samples

        sampled_indices = []
        for sample, n_cells in sample_counts.items():
            sample_mask = adata.obs[sample_key] == sample
            sample_indices = np.where(sample_mask)[0]
            sample_budget = min_cells_per_sample + int(available_budget * (n_cells / adata.n_obs))
            sample_budget = min(sample_budget, len(sample_indices), max_cells)
            if len(sample_indices) <= sample_budget:
                sampled_indices.extend(sample_indices)
            else:
                selected = rng.choice(sample_indices, size=sample_budget, replace=False)
                sampled_indices.extend(selected)

        sampled_indices = np.unique(sampled_indices)
        remaining_slots = max_cells - len(sampled_indices)
        if remaining_slots > 0:
            all_indices = set(range(adata.n_obs))
            available_indices = list(all_indices - set(sampled_indices))
            if available_indices:
                additional = rng.choice(
                    available_indices,
                    size=min(remaining_slots, len(available_indices)),
                    replace=False,
                )
                sampled_indices = np.unique(np.concatenate([sampled_indices, additional]))

    else:
        # Simple random sampling if no sample key
        sampled_indices = rng.choice(adata.n_obs, size=max_cells, replace=False)

    return adata[sampled_indices].copy()


def _plot_qc_joint_scatter(
    adata: AnnData,
    sample_key: str = "sampleID",
    save_dir: Optional[str] = None,
    show: bool = True,
    max_cells_for_plotting: int = 50000,
    random_state: int = 61,
) -> Optional[plt.Figure]:
    """Plot a joint total_counts vs n_genes_by_counts scatter, colored by MT%."""
    if "total_counts" not in adata.obs.columns or "n_genes_by_counts" not in adata.obs.columns:
        log.warning("Cannot create joint QC scatter: required metrics missing.")
        return None

    adata_plot = _sample_for_plotting(
        adata,
        max_cells=max_cells_for_plotting,
        sample_key=sample_key,
        random_state=random_state,
    )

    fig, ax = plt.subplots(figsize=(10, 8), facecolor="white")
    color = (
        adata_plot.obs["pct_counts_mt"]
        if "pct_counts_mt" in adata_plot.obs.columns
        else "lightgray"
    )
    scatter = ax.scatter(
        adata_plot.obs["total_counts"],
        adata_plot.obs["n_genes_by_counts"],
        c=color,
        cmap="YlOrRd",
        alpha=0.6,
        s=3,
        rasterized=True,
    )
    if "pct_counts_mt" in adata_plot.obs.columns:
        cbar = fig.colorbar(scatter, ax=ax)
        cbar.set_label("% Mitochondrial")

    ax.set_xlabel("Total Counts")
    ax.set_ylabel("Number of Genes")
    ax.set_title("Joint QC Scatter (colored by mitochondrial %)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    fig.tight_layout()

    if save_dir:
        save_path = Path(save_dir) / "qc_joint_scatter.png"
        fig.savefig(save_path, dpi=300, bbox_inches="tight")
        log.info(f"Saved joint QC scatter to {save_path}")

    _show_or_close(fig, show=show)
    return fig


def _plot_top_genes_distribution(
    adata: AnnData,
    sample_key: str = "sampleID",
    percent_top_col: str = "pct_counts_in_top_20_genes",
    thresholds: List[float] = [50, 60, 65, 70],
    save_dir: Optional[str] = None,
    show: bool = True,
    max_cells_for_plotting: int = 50000,
    random_state: int = 61,
) -> Optional[Tuple[plt.Figure, plt.Figure, plt.Figure]]:
    """
    Plot detailed distribution of pct_counts_in_top_X_genes to help determine appropriate thresholds.
    Optimized for large datasets with intelligent sampling.

    Args:
        adata: AnnData object with QC metrics calculated.
        sample_key: The key in adata.obs to identify different samples.
        percent_top_col: Column name in adata.obs containing the percentage of counts in top X genes.
        thresholds: List of thresholds to mark in the plots.
        save_dir: Directory to save plots. If None, plots are not saved.
        show: Whether to display the plots.
        max_cells_for_plotting: Maximum number of cells to use for plotting (optimization for large datasets).
        random_state: Random state for reproducible sampling.
        percent_top_col: Column name in adata.obs containing the percentage of counts in top X genes.

    Returns:
        Tuple of Figure objects for the three plots (histogram, boxplot, scatter) if show=True
    """
    if percent_top_col not in adata.obs.columns:
        log.warning(f"{percent_top_col} not found in adata.obs. Skipping its distribution plot.")
        return

    m = re.search(r"pct_counts_in_top_(\d+)_genes", percent_top_col)
    main_top_n = int(m.group(1)) if m else "N"

    log.info(f"Plotting detailed distribution for 'pct_counts_in_top_{main_top_n}_genes'...")

    adata_plot = _sample_for_plotting(
        adata,
        max_cells=max_cells_for_plotting,
        sample_key=sample_key,
        random_state=random_state,
    )

    if adata_plot.n_obs < adata.n_obs:
        log.info(
            f"Using {adata_plot.n_obs} sampled cells for visualization, "
            f"but statistics computed on all {adata.n_obs} cells"
        )

    # Calculate summary statistics on full dataset
    if sample_key in adata.obs.columns:
        stats = adata.obs.groupby(sample_key, observed=False)[percent_top_col].describe()
        log.info(f"Summary statistics for {percent_top_col} by sample:\n{stats}")

        # For each threshold, calculate percentage of cells above it
        for threshold in thresholds:
            counts = adata.obs.groupby(sample_key, observed=False)[percent_top_col].apply(
                lambda x, thr=threshold: (x > thr).sum()
            )
            percentages = counts / adata.obs.groupby(sample_key, observed=False).size() * 100
            threshold_stats = pd.DataFrame({"counts": counts, "percentage": percentages})
            log.info(f"Cells above {threshold}% threshold:\n{threshold_stats}")
    else:
        stats = adata.obs[percent_top_col].describe()
        log.info(f"Summary statistics for {percent_top_col}:\n{stats}")

    # 1. Histogram with density curves by sample
    fig1, ax1 = plt.subplots(figsize=(12, 8), facecolor="white")

    if sample_key in adata_plot.obs.columns:
        samples = adata_plot.obs[sample_key].unique()
        for sample in samples:
            sample_data = adata_plot[adata_plot.obs[sample_key] == sample].obs
            if len(sample_data) > 0:  # Only plot if sample has data
                sns.kdeplot(
                    data=sample_data,
                    x=percent_top_col,
                    label=f"Sample {sample}",
                    ax=ax1,
                )
    else:
        sns.kdeplot(
            data=adata_plot.obs,
            x=percent_top_col,
            ax=ax1,
        )

    # Add vertical lines for thresholds
    for threshold in thresholds:
        ax1.axvline(
            x=threshold,
            linestyle="--",
            color="red",
            alpha=0.7,
            label=f"{threshold}% threshold",
        )

    # Add percentile markers (90th, 95th, 99th) - use full dataset for percentiles
    percentiles = [90, 95, 99]
    for p in percentiles:
        val = np.percentile(adata.obs[percent_top_col], p)
        ax1.axvline(
            x=val,
            linestyle=":",
            color="green",
            alpha=0.7,
            label=f"{p}th percentile: {val:.1f}%",
        )

    ax1.set_title("Distribution of Percentage Counts in Top Genes by Sample", fontsize=14)
    ax1.set_xlabel(f"Percentage of counts in top {main_top_n} genes (%)", fontsize=12)
    ax1.set_ylabel("Density", fontsize=12)
    ax1.legend(title="Sample / Threshold", bbox_to_anchor=(1.05, 1), loc="upper left")
    plt.tight_layout()

    if save_dir:
        plt.savefig(
            Path(save_dir) / f"pct_top_{main_top_n}_genes_distribution.png",
            dpi=300,
            bbox_inches="tight",
        )

    # 2. Boxplot by sample
    fig2, ax2 = plt.subplots(figsize=(12, 8), facecolor="white")

    if sample_key in adata_plot.obs.columns:
        sns.boxplot(data=adata_plot.obs, x=sample_key, y=percent_top_col, ax=ax2)
    else:
        sns.boxplot(data=adata_plot.obs, y=percent_top_col, ax=ax2)

    # Add horizontal lines for thresholds
    for threshold in thresholds:
        ax2.axhline(
            y=threshold,
            linestyle="--",
            color="red",
            alpha=0.7,
            label=f"{threshold}% threshold",
        )

    ax2.set_title("Boxplot of Percentage Counts in Top Genes by Sample", fontsize=14)
    if sample_key in adata_plot.obs.columns:
        ax2.set_xlabel("Sample", fontsize=12)
        plt.xticks(rotation=45)
    ax2.set_ylabel("Percentage of counts in top genes (%)", fontsize=12)
    ax2.legend(title="Threshold", bbox_to_anchor=(1.05, 1), loc="upper left")
    plt.tight_layout()

    if save_dir:
        plt.savefig(
            Path(save_dir) / f"pct_top_{main_top_n}_genes_boxplot.png",
            dpi=300,
            bbox_inches="tight",
        )

    # 3. Scatter plot: pct_counts_in_top_X_genes vs n_genes_by_counts
    fig3, ax3 = plt.subplots(figsize=(10, 8), facecolor="white")

    if sample_key in adata_plot.obs.columns:
        sc.pl.scatter(
            adata_plot,
            x="n_genes_by_counts",
            y=percent_top_col,
            color=sample_key,
            ax=ax3,
            show=False,
        )
    else:
        ax3.scatter(
            adata_plot.obs["n_genes_by_counts"],
            adata_plot.obs[percent_top_col],
            alpha=0.6,
            s=1,
        )

    # Add horizontal lines for thresholds
    for threshold in thresholds:
        ax3.axhline(
            y=threshold,
            linestyle="--",
            color="red",
            alpha=0.7,
            label=f"{threshold}% threshold",
        )

    ax3.set_title("Relationship between Gene Counts and Top Genes Percentage", fontsize=14)
    ax3.set_xlabel("Number of genes detected", fontsize=12)
    ax3.set_ylabel("Percentage of counts in top genes (%)", fontsize=12)
    ax3.legend(title="Threshold", bbox_to_anchor=(1.05, 1), loc="upper left")
    plt.tight_layout()

    if save_dir:
        plt.savefig(
            Path(save_dir) / f"pct_top_{main_top_n}_genes_scatter.png",
            dpi=300,
            bbox_inches="tight",
        )

    log.info(f"Analysis of {percent_top_col} complete.")

    _show_or_close(fig1, fig2, fig3, show=show)

    return (fig1, fig2, fig3) if show else None


def _plot_qc_violin(
    adata_view: AnnData,
    keys: List[str],
    sample: str,
    save_dir: Optional[str] = None,
    show: bool = False,
    max_cells_for_plotting: int = 10000,
    random_state: int = 61,
) -> None:
    """
    Internal helper to plot QC violin plots for a sample.
    Optimized for large datasets.
    """
    # Sample data if too large
    if adata_view.n_obs > max_cells_for_plotting:
        log.info(f"Sampling {max_cells_for_plotting} cells from {adata_view.n_obs} for violin plot")
        rng = np.random.default_rng(random_state)
        indices = rng.choice(adata_view.n_obs, max_cells_for_plotting, replace=False)
        adata_plot = adata_view[indices]
    else:
        adata_plot = adata_view

    fig, axs = plt.subplots(1, len(keys), figsize=(5 * len(keys), 4), facecolor="white")
    axs = [axs] if len(keys) == 1 else axs

    for ax, key in zip(axs, keys):
        if key in adata_plot.obs.columns:
            sc.pl.violin(adata_plot, key, ax=ax, show=False)
            ax.set_title(key.replace("_", " ").title())
            ax.set_ylabel(key)
            plt.setp(ax.get_xticklabels(), visible=True)
        else:
            ax.text(
                0.5,
                0.5,
                f"'{key}' not found",
                ha="center",
                va="center",
                transform=ax.transAxes,
            )
            ax.set_title(f"{key} (not available)")

    fig.suptitle(f"QC Metrics for Sample: {sample}", fontsize=16)
    plt.tight_layout(rect=[0, 0.03, 1, 0.95])

    if save_dir:
        plt.savefig(
            Path(save_dir) / f"{sample}_qc_violin.png",
            dpi=300,
            bbox_inches="tight",
        )
    _show_or_close(fig, show=show)


def _plot_qc_scatter(
    adata_view: AnnData,
    sample: str,
    save_dir: Optional[str] = None,
    show: bool = False,
    max_cells_for_plotting: int = 10000,
    random_state: int = 61,
) -> None:
    """
    Plot total_counts vs n_genes_by_counts scatter for a sample.
    """
    # Sample data if too large
    if adata_view.n_obs > max_cells_for_plotting:
        log.info(
            f"Sampling {max_cells_for_plotting} cells from {adata_view.n_obs} for scatter plot"
        )
        rng = np.random.default_rng(random_state)
        indices = rng.choice(adata_view.n_obs, max_cells_for_plotting, replace=False)
        adata_plot = adata_view[indices]
    else:
        adata_plot = adata_view

    fig, ax = plt.subplots(figsize=(8, 6), facecolor="white")

    if "pct_counts_mt" in adata_plot.obs.columns:
        sc.pl.scatter(
            adata_plot,
            x="total_counts",
            y="n_genes_by_counts",
            color="pct_counts_mt",
            ax=ax,
            show=False,
        )

        # Add colorbar
        for im in ax.get_images():
            if im.get_cmap():
                cbar = fig.colorbar(im, ax=ax)
                cbar.set_label("% Mitochondrial")
                break
    else:
        ax.scatter(
            adata_plot.obs["total_counts"],
            adata_plot.obs["n_genes_by_counts"],
            alpha=0.6,
            s=1,
        )

    ax.set_title(f"Sample: {sample} - Basic QC")
    ax.set_xlabel("Total Counts")
    ax.set_ylabel("Number of Genes")
    fig.subplots_adjust(left=0.12, right=0.88, bottom=0.12, top=0.9)

    if save_dir:
        plt.savefig(
            Path(save_dir) / f"{sample}_qc_scatter.png",
            dpi=300,
            bbox_inches="tight",
        )
    _show_or_close(fig, show=show)


def _get_default_gene_patterns() -> Dict[str, str]:
    """Get default gene patterns for standard gene sets."""
    return {
        "mt": r"^(?:MT|Mt|mt)-",
        "ribo": r"^(?:RP[SL]|Rp[sl])",
        "hb": r"^(?:HB|hb)[^Pp]",
    }


def _validate_gene_patterns(gene_patterns: Dict[str, str], var_names: pd.Index) -> Dict[str, str]:
    """
    Validate gene patterns and warn if no genes match.

    Args:
        gene_patterns: Dictionary of gene patterns
        var_names: Gene names from AnnData

    Returns:
        Validated gene patterns dictionary
    """
    validated_patterns = {}

    for gene_type, pattern in gene_patterns.items():
        try:
            matches = var_names.str.contains(pattern, regex=True, na=False)
            n_matches = matches.sum()

            if n_matches == 0:
                log.warning(
                    f"No genes found matching pattern '{pattern}' for gene type '{gene_type}'"
                )
            else:
                log.info(
                    f"Found {n_matches} genes matching pattern '{pattern}' for gene type '{gene_type}'"
                )
                validated_patterns[gene_type] = pattern

        except Exception as e:
            log.error(f"Invalid regex pattern '{pattern}' for gene type '{gene_type}': {e}")

    return validated_patterns


# --- Main Functions ---
def calculate_qc_metric(
    adata: AnnData,
    sample_key: Optional[str] = None,
    extra_gene_sets: Optional[Dict[str, Union[str, List[str]]]] = None,
    max_cells_for_plotting: int = 50000,
    random_state: int = 61,
    percent_top: Optional[Union[int, List[int]]] = None,
    calculate_cell_cycle: bool = False,
    cell_cycle_species: str = "human",
    cell_cycle_kwargs: Optional[dict] = None,
    reporting_config: Optional[MetricsReportingConfig] = None,
    tissue_type: Optional[str] = None,
    sample_context_key: Optional[str] = None,
    **kwargs,
) -> AnnData:
    """
    Calculate and plot QC metrics for each sample in the AnnData object.

    Args:
        adata: AnnData object containing single-cell data.
        sample_key: The key in adata.obs to identify different samples.
        extra_gene_sets: Dictionary of additional gene sets to calculate metrics for.
            Can contain either regex patterns (str) or gene lists (List[str]).
        max_cells_for_plotting: Maximum number of cells to use for plotting (large dataset optimization).
        random_state: Random state for reproducible sampling.
        percent_top: List of top gene percentages to calculate. Default is [20, 50, 100],
            clipped to the number of genes in the dataset.
        calculate_cell_cycle: Also compute cell cycle scores.
        cell_cycle_species: Species for cell cycle scoring.
        cell_cycle_kwargs: Extra kwargs for cell cycle scoring function.
        reporting_config: MetricsReportingConfig controlling exports and plots.
        tissue_type: Optional tissue hint (e.g. 'lung_tumor') to adjust outlier thresholds.
        sample_context_key: Optional obs column containing sample-level roles such as
            tumor, normal, adjacent, control, or unknown.

    Returns:
        AnnData object with QC metrics added to .obs and .var.
    """
    cfg = _coerce_metrics_reporting_config(reporting_config, kwargs)

    # --- Basic sanity checks ---
    sample_key = _find_sample_key(adata, sample_key)

    if adata.n_obs == 0:
        raise ValueError("Input AnnData object is empty")

    if adata.X is None:
        raise ValueError("Input AnnData object has no expression matrix")

    log.info(f"Calculating QC metrics for {adata.n_obs} cells and {adata.n_vars} genes...")
    count_like_input = _assess_count_like_matrix(adata)
    if not count_like_input.get("count_like", False):
        log.warning(
            "Input matrix may not be raw/count-like: %s",
            ", ".join(count_like_input.get("warnings", []))
            or count_like_input.get("reason", "unknown"),
        )

    # --- Prepare gene sets for QC ---
    gene_patterns: Dict[str, str] = {}

    # Add standard gene patterns if requested
    if cfg.include_standard_qc:
        gene_patterns.update(_get_default_gene_patterns())
        log.info("Including standard QC gene sets: mitochondrial, ribosomal, hemoglobin")

    # Add extra gene sets
    if extra_gene_sets:
        for gene_set_name, gene_set_def in extra_gene_sets.items():
            if isinstance(gene_set_def, str):
                # It's a regex pattern
                gene_patterns[gene_set_name] = gene_set_def
            elif isinstance(gene_set_def, list):
                # It's a gene list - create boolean mask directly
                gene_mask = adata.var_names.isin(gene_set_def)
                n_found = gene_mask.sum()
                if n_found == 0:
                    log.warning(f"No genes found for gene set '{gene_set_name}' from provided list")
                else:
                    log.info(
                        f"Found {n_found}/{len(gene_set_def)} genes for gene set '{gene_set_name}'"
                    )
                    adata.var[gene_set_name] = gene_mask
            else:
                log.warning(
                    f"Invalid gene set definition for '{gene_set_name}'. Must be str (regex) or List[str] (gene list)"
                )

    # Validate and apply regex patterns
    validated_patterns: Dict[str, str] = {}
    if gene_patterns:
        validated_patterns = _validate_gene_patterns(gene_patterns, adata.var_names)

        for gene_type, pattern in validated_patterns.items():
            adata.var[gene_type] = adata.var_names.str.contains(pattern, regex=True, na=False)

    # --- Dynamically determine the primary top-gene column name ---
    if percent_top is None:
        percent_top_list = [20, 50, 100]
    elif isinstance(percent_top, int):
        percent_top_list = [percent_top]
    else:
        percent_top_list = sorted(list(set(percent_top)))  # Ensure unique and sorted
    percent_top_list = sorted({n for n in percent_top_list if 0 < n <= adata.n_vars})
    if not percent_top_list:
        percent_top_list = [adata.n_vars]

    percent_top_cols = [f"pct_counts_in_top_{n}_genes" for n in percent_top_list]
    log.info(f"Will calculate and analyze top gene percentages for: Top {percent_top_list}")

    # --- Calculate QC metrics with scanpy ---
    requested_qc_vars = set(validated_patterns)
    requested_qc_vars.update(
        name
        for name, gene_set_def in (extra_gene_sets or {}).items()
        if isinstance(gene_set_def, list)
    )
    existing_gene_set_vars = {
        col
        for col in adata.var.columns
        if col not in _NON_QC_VAR_COLUMNS and _is_gene_set_var_column(adata.var[col])
    }
    qc_vars = sorted(requested_qc_vars | existing_gene_set_vars)

    if qc_vars:
        log.info(f"Calculating QC metrics for gene sets: {qc_vars}")
        sc.pp.calculate_qc_metrics(
            adata,
            qc_vars=qc_vars,
            inplace=True,
            percent_top=percent_top_list,
            log1p=True,
        )
    else:
        log.warning("No valid gene sets found. Calculating basic QC metrics only.")
        sc.pp.calculate_qc_metrics(
            adata,
            inplace=True,
            percent_top=percent_top_list,
            log1p=True,
        )

    log.info("QC metrics calculation complete.")

    # Ensure standard percentage columns exist even when no genes matched the
    # corresponding pattern. Keep zero-valued compatibility columns, but record
    # missing feature coverage separately: zero matched genes is not measured zero.
    for col in ("pct_counts_mt", "pct_counts_ribo", "pct_counts_hb"):
        if col not in adata.obs.columns:
            adata.obs[col] = 0.0

    # --- Centralized .uns storage ---
    metrics_uns = adata.uns.setdefault("sclucid", {}).setdefault("qc", {}).setdefault("metrics", {})
    produced_columns = _produced_qc_columns(adata)
    params = {
        "sample_key": sample_key,
        "tissue_type": tissue_type,
        "sample_context": _sample_context_metadata(
            adata,
            sample_key=sample_key,
            sample_context_key=sample_context_key,
            tissue_type=tissue_type,
        ),
        "matrix_source": "X",
        "matrix_layer": None,
        "count_like_input": count_like_input,
        "include_standard_qc": cfg.include_standard_qc,
        "extra_gene_sets_provided": bool(extra_gene_sets),
        "qc_vars": qc_vars,
        "gene_set_provenance": _build_gene_set_provenance(
            validated_patterns=validated_patterns,
            extra_gene_sets=extra_gene_sets,
            qc_vars=qc_vars,
            adata=adata,
        ),
        "metric_availability": {
            name: name in qc_vars and bool(adata.var[name].fillna(False).astype(bool).any())
            for name in ("mt", "ribo", "hb")
        },
        "percent_top_calculated": percent_top_list,
        **produced_columns,
        "plot_sampling_policy": {
            "max_cells_for_plotting": int(max_cells_for_plotting),
            "random_state": int(random_state),
            "stratified_by": sample_key,
            "triggered_only_when_n_obs_exceeds_max_cells": True,
            "sampling_applied": bool(adata.n_obs > max_cells_for_plotting),
        },
        "review_only_warning_thresholds": _get_outlier_thresholds(tissue_type),
        "review_only_warning_note": (
            "QC outlier tips are reviewer warnings only. Formal filtering labels are "
            "created by the filtering module, not by calculate_qc_metric."
        ),
        "reporting_config": cfg.to_dict(),
        "scanpy_version": version("scanpy"),
    }
    metrics_uns["params"] = params
    if not params["metric_availability"]["mt"]:
        log.warning(
            "Mitochondrial fraction is unavailable: no mitochondrial features matched. "
            "The compatibility pct_counts_mt=0 column is not evidence of low mitochondrial content."
        )
    metrics_uns.setdefault("runs", []).append(dict(params))
    record_qc_artifact_contract(adata)

    # --- Optional: Cell cycle scoring ---
    if calculate_cell_cycle:
        if cell_cycle_kwargs is None:
            cell_cycle_kwargs = {}
        try:
            from .cycle import score_cell_cycle
        except ImportError as exc:
            adata.uns["sclucid"]["qc"]["cell_cycle_error"] = {
                "error_type": type(exc).__name__,
                "message": str(exc),
            }
            raise ImportError("cycle.py not found or not importable in the current module.")
        log.info("Automatic cell cycle scoring enabled.")
        try:
            adata = score_cell_cycle(
                adata,
                species=cell_cycle_species,
                plot=cfg.show_plots,
                save_dir=cfg.save_dir,
                **cell_cycle_kwargs,
            )
            log.info("Cell cycle scores and phase added to .obs.")
        except (ValueError, RuntimeError, KeyError) as exc:
            log.warning(f"Cell cycle scoring failed: {exc}")
            adata.uns["sclucid"]["qc"]["cell_cycle_error"] = {
                "error_type": type(exc).__name__,
                "message": str(exc),
            }

    # --- Export parameters and QC statistics ---
    if cfg.export_stats and cfg.save_dir:
        _export_qc_stats(
            adata,
            sample_key=sample_key,
            percent_top_cols=percent_top_cols,
            outdir=cfg.save_dir,
            export_csv=True,
            export_xlsx=cfg.export_xlsx,
            print_summary=cfg.print_stats,
        )

    # --- Detect and log outlier warnings ---
    review_tips = _detect_qc_outliers(
        adata,
        sample_key=sample_key,
        percent_top_cols=percent_top_cols,
        outdir=cfg.save_dir if cfg.save_dir else None,
        tissue_type=tissue_type,
    )
    metrics_uns["review_only_outlier_tips"] = review_tips

    # --- Plotting ---
    if cfg.save_dir:
        Path(cfg.save_dir).mkdir(parents=True, exist_ok=True)

    if cfg.export_plots:
        if cfg.plot_top_genes:
            for col_name in percent_top_cols:
                _plot_top_genes_distribution(
                    adata,
                    sample_key=sample_key,
                    percent_top_col=col_name,
                    save_dir=cfg.save_dir,
                    show=cfg.show_plots,
                    max_cells_for_plotting=max_cells_for_plotting,
                    random_state=random_state,
                )

        _plot_qc_joint_scatter(
            adata,
            sample_key=sample_key,
            save_dir=cfg.save_dir,
            show=cfg.show_plots,
            max_cells_for_plotting=max_cells_for_plotting,
            random_state=random_state,
        )

        if cfg.plot_violin or cfg.plot_scatter:
            # Determine which metrics to plot
            keys_to_plot = ["total_counts", "n_genes_by_counts"]
            # Gather all potential pct_counts_* columns that exist in adata.obs
            potential_metrics = [c for c in adata.obs.columns if c.startswith("pct_counts_")]
            keys_to_plot.extend(
                [metric for metric in potential_metrics if metric in adata.obs.columns]
            )
            # We don't want to plot all 50 top gene %s, so we exclude them here.
            keys_to_plot = [k for k in keys_to_plot if "in_top" not in k]

            # Limit to reasonable number for plotting
            if len(keys_to_plot) > 6:
                log.info(f"Too many metrics ({len(keys_to_plot)}), selecting first 6 for plotting")
                keys_to_plot = keys_to_plot[:6]

            for sample in adata.obs[sample_key].unique():
                log.info(f"Plotting QC for sample: {sample}")
                adata_view = adata[adata.obs[sample_key] == sample]

                if adata_view.n_obs == 0:
                    log.warning(f"No cells found for sample {sample}, skipping plots")
                    continue

                if cfg.plot_violin:
                    _plot_qc_violin(
                        adata_view,
                        keys_to_plot,
                        sample,
                        save_dir=cfg.save_dir,
                        show=cfg.show_plots,
                        max_cells_for_plotting=max_cells_for_plotting,
                        random_state=random_state,
                    )
                if cfg.plot_scatter:
                    _plot_qc_scatter(
                        adata_view,
                        sample,
                        save_dir=cfg.save_dir,
                        show=cfg.show_plots,
                        max_cells_for_plotting=max_cells_for_plotting,
                        random_state=random_state,
                    )

    return adata
