"""
Copy number variation (CNV) analysis for single-cell RNA-seq data.

This module provides functions for inferring copy number variations from
scRNA-seq data, which is particularly useful for identifying tumor cells and
analyzing genomic aberrations in cancer samples.
"""

import logging
import os
from typing import List, Optional, Tuple, Union

import anndata as ad
import infercnvpy as cnv
import matplotlib.pyplot as plt
import numpy as np

# Configure logging
log = logging.getLogger(__name__)

# Export public functions
__all__ = [
    "run_cnv_analysis",
    "find_tumor",
]


# --- Main Functions ---
def find_tumor(
    adata: ad.AnnData,
    cnv_score_key: str = "cnv_score",
    alpha: float = 2.0,
    key_added: str = "tumor",
    percentile_threshold: Optional[float] = None,
    min_tumor_fraction: float = 0.05,
    max_tumor_fraction: float = 0.8,
    plot: bool = False,
    copy: bool = False,
) -> ad.AnnData:
    """
    Identify tumor cells based on CNV scores.

    This function classifies cells as tumor or non-tumor based on their copy number
    variation scores. It uses either a data-driven threshold based on the distribution
    of CNV scores or a user-specified percentile threshold.

    Args:
        adata: AnnData object with CNV scores in obs
        cnv_score_key: Column name in adata.obs containing CNV scores
        alpha: Number of standard deviations for identifying tumor threshold
        key_added: Name of the column to add with tumor classification (0/1)
        percentile_threshold: Optional percentile to use as threshold (e.g., 0.75)
        min_tumor_fraction: Minimum fraction of cells that should be classified as tumor
        max_tumor_fraction: Maximum fraction of cells that should be classified as tumor
        plot: Whether to plot the CNV score distribution with threshold
        copy: Whether to return a copy of adata or modify in place

    Returns:
        AnnData object with added tumor classification column

    Raises:
        ValueError: If CNV score column is not found in adata.obs
    """
    if copy:
        adata = adata.copy()

    # Check if CNV score exists
    if cnv_score_key not in adata.obs_keys():
        log.error(f"'{cnv_score_key}' not found in adata.obs")
        raise ValueError(f"'{cnv_score_key}' not found in adata.obs, please run infercnvpy first")

    log.info(f"Identifying tumor cells based on '{cnv_score_key}'")

    # Get CNV scores
    cnv_scores = adata.obs[cnv_score_key].values

    # Determine threshold
    if percentile_threshold is not None:
        # Use percentile-based threshold
        threshold = np.percentile(cnv_scores, percentile_threshold * 100)
        log.info(f"Using {percentile_threshold:.2f} percentile as threshold: {threshold:.4f}")
    else:
        # Use distribution-based threshold
        # First, find the largest gap in sorted CNV scores
        sorted_scores = np.sort(cnv_scores)
        gaps = np.diff(sorted_scores)

        if len(gaps) > 0:
            # Find the index of the largest gap
            gap_idx = np.argmax(gaps)
            candidate_threshold = sorted_scores[gap_idx + 1]

            # Now check if this threshold results in a reasonable tumor fraction
            tumor_fraction = np.mean(cnv_scores >= candidate_threshold)

            if tumor_fraction < min_tumor_fraction:
                # Too few tumor cells, use a lower threshold
                log.warning(
                    f"Gap-based threshold would classify only {tumor_fraction:.2%} of cells as tumor"
                )
                threshold = np.percentile(cnv_scores, 100 - min_tumor_fraction * 100)
                log.info(
                    f"Using lower threshold to ensure {min_tumor_fraction:.2%} tumor cells: {threshold:.4f}"
                )
            elif tumor_fraction > max_tumor_fraction:
                # Too many tumor cells, use a higher threshold
                log.warning(
                    f"Gap-based threshold would classify {tumor_fraction:.2%} of cells as tumor"
                )
                threshold = np.percentile(cnv_scores, 100 - max_tumor_fraction * 100)
                log.info(
                    f"Using higher threshold to limit to {max_tumor_fraction:.2%} tumor cells: {threshold:.4f}"
                )
            else:
                # Gap-based threshold is reasonable
                threshold = candidate_threshold
                log.info(
                    f"Using gap-based threshold: {threshold:.4f} ({tumor_fraction:.2%} tumor cells)"
                )
        else:
            # Fall back to a simple statistical threshold
            mean_score = np.mean(cnv_scores)
            std_score = np.std(cnv_scores)
            threshold = mean_score + alpha * std_score
            log.info(f"Using statistical threshold (mean + {alpha} SD): {threshold:.4f}")

    # Classify cells
    adata.obs[key_added] = (adata.obs[cnv_score_key] >= threshold).astype(int)
    tumor_fraction = adata.obs[key_added].mean()
    log.info(
        f"Classified {tumor_fraction:.2%} of cells ({np.sum(adata.obs[key_added])}/{len(adata)}) as tumor cells"
    )

    # Plot if requested
    if plot:
        fig, ax = plt.subplots(figsize=(10, 6))

        # Plot histogram of CNV scores
        ax.hist(cnv_scores, bins=50, alpha=0.7, color="lightblue", edgecolor="black")

        # Add vertical line for threshold
        ax.axvline(x=threshold, color="red", linestyle="--", linewidth=2)

        # Add text annotation
        ax.text(
            x=threshold + 0.05 * (max(cnv_scores) - min(cnv_scores)),
            y=0.9 * ax.get_ylim()[1],
            s=f"Threshold: {threshold:.4f}\nTumor cells: {tumor_fraction:.2%}",
            color="red",
            bbox=dict(facecolor="white", alpha=0.8),
        )

        # Set labels
        ax.set_xlabel("CNV Score", fontsize=12)
        ax.set_ylabel("Number of Cells", fontsize=12)
        ax.set_title("Distribution of CNV Scores", fontsize=14)

        # Show grid
        ax.grid(True, alpha=0.3)

        plt.tight_layout()
        plt.show()

    return adata


# --- Main Functions ---
def run_cnv_analysis(
    adata: ad.AnnData,
    sample_key: Optional[str] = None,
    ref_obs: str = "cell_type",
    ref_keys: Union[str, List[str]] = "Immune",
    window_size: int = 250,
    step: int = 1,
    plot_heatmap: bool = True,
    heatmap_groupby: Optional[str] = None,
    plot_umap: bool = True,
    plot_tumor: bool = True,
    figsize: Tuple[float, float] = (15, 4),
    find_tumor_cells: bool = True,
    tumor_finding_alpha: float = 2.0,
    percentile_threshold: Optional[float] = None,
    save_dir: Optional[str] = None,
    key_added: str = "cnv",
    copy: bool = False,
    *,
    layer: Optional[str] = None,
    score_groupby: Optional[str] = "cnv_leiden",
    lfc_clip: float = 3.0,
    dynamic_threshold: Optional[float] = 1.5,
    exclude_chromosomes: Optional[Tuple[str, ...]] = ("chrX", "chrY"),
    chunksize: int = 5000,
    n_jobs: Optional[int] = None,
    min_reference_cells: int = 1,
) -> ad.AnnData:
    """Run infercnvpy on normalized, log-transformed full-gene expression.

    ``X`` (or ``layer``) must be nonnegative normalized log expression, not
    raw counts, scaled expression, or an integrated/HVG-only matrix. ``var``
    must contain chromosome, start and end coordinates on a common genome
    assembly. This adapter does not normalize or remap genes.

    Each sample is inferred against its own reference cells. Every requested
    reference category must have at least ``min_reference_cells`` in each
    sample. All samples use the same gene/window axis; inconsistent backend
    axes raise an error. Results are attached only after all samples succeed.

    ``score_groupby='cnv_leiden'`` builds CNV PCA/neighbors/Leiden *before*
    calling infercnvpy's cluster-mean absolute score. With a custom prefix,
    this default resolves to ``{key_added}_leiden``. Another existing obs
    column can define score groups. ``score_groupby=None`` instead reports
    each cell's mean absolute CNV-window deviation, without clustering.
    These two scores have different aggregation levels; neither is a
    calibrated probability or proof of malignancy.

    Returns the input object (or a copy), with ``obsm['X_{key_added}']``
    containing signed CNV windows, ``uns[key_added]['chr_pos']`` containing
    chromosome offsets, and ``obs['{key_added}_score']`` containing scores.
    Per-sample CNV Leiden labels are sample-prefixed when copied back.
    CNV graphs/UMAPs are computed locally for plots and are not concatenated
    across independently fitted samples. RNA embeddings/layers are preserved.

    The legacy ``find_tumor_cells=True`` option applies a score-distribution
    heuristic, including fraction constraints; it is not a validated malignant
    cell classifier. Set it and ``plot_tumor`` to False for evidence review.
    When disabled, no tumor labels are created (stale labels are removed).
    Figures are saved to ``save_dir`` directly, or shown when it is None.
    Other inference parameters are passed to infercnvpy.tl.infercnv unchanged.
    """
    import json
    from importlib.metadata import version
    from urllib.parse import quote

    import pandas as pd
    import scanpy as sc
    from scipy import sparse

    if adata.is_view and not copy:
        raise ValueError("Pass an actual AnnData object or use copy=True, not a view.")
    if adata.n_obs == 0 or not adata.obs_names.is_unique or not adata.var_names.is_unique:
        raise ValueError("CNV input must be nonempty with unique cell and gene identifiers.")
    required_obs = [ref_obs] + ([sample_key] if sample_key is not None else [])
    for name in required_obs:
        if name not in adata.obs or adata.obs[name].isna().any():
            raise ValueError(f"Missing or incomplete obs column: {name}")
    if not {"chromosome", "start", "end"}.issubset(adata.var):
        raise ValueError("var must contain chromosome, start and end coordinates.")
    ref_keys = [ref_keys] if isinstance(ref_keys, str) else list(ref_keys)
    if not ref_keys or len(set(ref_keys)) != len(ref_keys):
        raise ValueError("Provide at least one distinct reference category.")
    for name, value in {
        "window_size": window_size,
        "step": step,
        "chunksize": chunksize,
        "min_reference_cells": min_reference_cells,
    }.items():
        if not isinstance(value, (int, np.integer)) or value < 1:
            raise ValueError(f"{name} must be a positive integer.")
    if not key_added or not isinstance(key_added, str):
        raise ValueError("key_added must be a nonempty string.")
    if layer is not None and layer not in adata.layers:
        raise ValueError(f"Input layer {layer!r} is missing.")
    matrix = adata.X if layer is None else adata.layers[layer]
    values = matrix.data if sparse.issparse(matrix) else np.asarray(matrix)
    if not np.isfinite(values).all() or np.any(values < 0):
        raise ValueError("CNV requires finite, nonnegative normalized log expression.")
    included = adata.var["chromosome"].notna()
    if exclude_chromosomes is not None:
        included &= ~adata.var["chromosome"].isin(exclude_chromosomes)
    coordinates = adata.var.loc[included, ["start", "end"]].apply(pd.to_numeric, errors="coerce")
    if (
        not included.any()
        or not np.isfinite(coordinates.to_numpy()).all()
        or (coordinates["start"] < 0).any()
        or (coordinates["end"] < coordinates["start"]).any()
    ):
        raise ValueError("Included genes must have valid, finite genomic coordinates.")
    cluster_key = f"{key_added}_leiden"
    score_key = f"{key_added}_score"
    tumor_key = f"{key_added}_tumor"
    score_groupby = cluster_key if score_groupby == "cnv_leiden" else score_groupby
    heatmap_groupby = heatmap_groupby or ref_obs
    need_graph = (
        score_groupby == cluster_key
        or plot_umap
        or (plot_tumor and find_tumor_cells)
        or (plot_heatmap and heatmap_groupby == cluster_key)
    )
    for name in [score_groupby, heatmap_groupby if plot_heatmap else None]:
        if name is not None and name != cluster_key:
            if name not in adata.obs or adata.obs[name].isna().any():
                raise ValueError(f"Missing or incomplete grouping column: {name}")

    samples = list(pd.unique(adata.obs[sample_key])) if sample_key is not None else [None]
    partitions, reference_audit = [], []
    # Preflight every sample before an expensive inference or any output mutation.
    for sample in samples:
        positions = (
            np.flatnonzero(adata.obs[sample_key].eq(sample).to_numpy())
            if sample_key is not None
            else np.arange(adata.n_obs)
        )
        counts = adata.obs.iloc[positions][ref_obs].value_counts().reindex(ref_keys, fill_value=0)
        if (counts < min_reference_cells).any():
            raise ValueError(f"Sample {sample!r}: insufficient reference cells: {counts.to_dict()}")
        partitions.append(positions)
        reference_audit.append(
            {
                "sample": str(sample) if sample is not None else "all",
                "n_cells": len(positions),
                "reference_counts": {str(k): int(v) for k, v in counts.items()},
            }
        )
    if save_dir is not None:
        os.makedirs(save_dir, exist_ok=True)

    def finish_figure(fig, filename):
        if save_dir is not None:
            fig.savefig(os.path.join(save_dir, filename), bbox_inches="tight", dpi=300)
        else:
            plt.show()
        plt.close(fig)

    matrices, observations, row_positions = [], [], []
    common_chr_pos = None
    for sample, positions, audit in zip(samples, partitions, reference_audit):
        log.info("Running infercnvpy for sample %s (%d cells)", audit["sample"], len(positions))
        # Do not copy large raw/layers or unrelated RNA graphs into each sample.
        data = ad.AnnData(
            X=matrix[positions].copy(), obs=adata.obs.iloc[positions].copy(), var=adata.var.copy()
        )
        data.var.loc[included, ["start", "end"]] = coordinates
        cnv.tl.infercnv(
            data,
            reference_key=ref_obs,
            reference_cat=ref_keys,
            window_size=window_size,
            step=step,
            key_added=key_added,
            lfc_clip=lfc_clip,
            dynamic_threshold=dynamic_threshold,
            exclude_chromosomes=exclude_chromosomes,
            chunksize=chunksize,
            n_jobs=n_jobs,
        )
        windows = sparse.csr_matrix(data.obsm[f"X_{key_added}"])
        chr_pos = {str(k): int(v) for k, v in data.uns[key_added]["chr_pos"].items()}
        if windows.shape[1] == 0 or not np.isfinite(windows.data).all():
            raise ValueError(f"Sample {sample!r}: empty or nonfinite CNV output.")
        if common_chr_pos is None:
            common_chr_pos = chr_pos
        elif chr_pos != common_chr_pos or windows.shape[1] != matrices[0].shape[1]:
            raise ValueError("CNV window axes differ between samples; cannot concatenate results.")
        if need_graph:
            n_comps = min(30, min(windows.shape) - 1)
            if n_comps < 2 or data.n_obs < 4:
                raise ValueError(
                    "Too few cells/windows for CNV graph; use score_groupby=None and disable UMAP."
                )
            cnv.tl.pca(data, use_rep=key_added, key_added=f"{key_added}_pca", n_comps=n_comps)
            cnv.pp.neighbors(
                data,
                use_rep=f"{key_added}_pca",
                key_added=f"{key_added}_neighbors",
                n_neighbors=min(15, data.n_obs - 1),
                n_pcs=n_comps,
                random_state=0,
            )
            cnv.tl.leiden(
                data, neighbors_key=f"{key_added}_neighbors", key_added=cluster_key, random_state=0
            )
        if score_groupby is None:
            data.obs[score_key] = np.asarray(abs(windows).mean(axis=1)).ravel()
        else:
            cnv.tl.cnv_score(data, groupby=score_groupby, use_rep=key_added, key_added=score_key)
        if not np.isfinite(data.obs[score_key].to_numpy()).all():
            raise ValueError(f"Sample {sample!r}: nonfinite CNV scores.")
        if find_tumor_cells:
            find_tumor(
                data,
                cnv_score_key=score_key,
                key_added=tumor_key,
                alpha=tumor_finding_alpha,
                percentile_threshold=percentile_threshold,
            )
        sample_name = quote(audit["sample"], safe="")
        if plot_heatmap:
            limit = max(float(np.max(np.abs(windows.data))) if windows.nnz else 0.0, 1e-6)
            for group in dict.fromkeys([heatmap_groupby] + ([cluster_key] if need_graph else [])):
                axes = cnv.pl.chromosome_heatmap(
                    data, groupby=group, use_rep=key_added, vmin=-limit, vmax=limit, show=False
                )
                finish_figure(
                    axes["heatmap_ax"].figure,
                    f"cnv_heatmap_{sample_name}_{quote(group, safe='')}.png",
                )
        if plot_umap or (plot_tumor and find_tumor_cells):
            cnv.tl.umap(
                data,
                neighbors_key=f"{key_added}_neighbors",
                key_added=f"{key_added}_umap",
                random_state=0,
            )
            colors = [cluster_key, score_key, heatmap_groupby] if plot_umap else []
            colors += [tumor_key] if plot_tumor and find_tumor_cells else []
            fig, axes = plt.subplots(1, len(colors), figsize=figsize, squeeze=False)
            for ax, color in zip(axes.ravel(), colors):
                # infercnvpy.pl.umap hard-codes cnv_umap; Scanpy supports custom prefixes.
                sc.pl.embedding(data, basis=f"X_{key_added}_umap", color=color, ax=ax, show=False)
            finish_figure(fig, f"umap_cnv_{sample_name}.png")
        columns = [score_key] + ([tumor_key] if find_tumor_cells else [])
        columns += [cluster_key] if need_graph else []
        obs_result = data.obs[columns].copy()
        if need_graph and sample_key is not None:
            obs_result[cluster_key] = sample_name + ":" + obs_result[cluster_key].astype(str)
        observations.append(obs_result)
        matrices.append(windows)
        row_positions.append(positions)

    # Restore original barcode order, including when samples were interleaved.
    merged_windows = sparse.vstack(matrices, format="csr")[
        np.argsort(np.concatenate(row_positions))
    ]
    merged_obs = pd.concat(observations).reindex(adata.obs_names)
    stats = {
        "method": "infercnvpy",
        "backend_version": version("infercnvpy"),
        "window_size": window_size,
        "step": step,
        "lfc_clip": lfc_clip,
        "dynamic_threshold": "disabled" if dynamic_threshold is None else dynamic_threshold,
        "chunksize": chunksize,
        "n_jobs": "default" if n_jobs is None else n_jobs,
        "exclude_chromosomes": list(exclude_chromosomes or []),
        "sample_key": sample_key or "all",
        "reference_key": ref_obs,
        "reference_cell_types": ref_keys,
        "min_reference_cells": min_reference_cells,
        "reference_audit_json": json.dumps(reference_audit),
        "input_layer": layer or "X",
        "score_method": (
            "per_cell_mean_abs_windows" if score_groupby is None else "group_mean_abs_windows"
        ),
        "score_groupby": score_groupby or "none",
        "classification": "legacy_score_heuristic" if find_tumor_cells else "not_run",
        "mean_cnv_score": float(merged_obs[score_key].mean()),
        "min_cnv_score": float(merged_obs[score_key].min()),
        "max_cnv_score": float(merged_obs[score_key].max()),
    }
    if find_tumor_cells:
        stats.update(
            tumor_cell_count=int(merged_obs[tumor_key].sum()),
            tumor_cell_fraction=float(merged_obs[tumor_key].mean()),
        )
    result = adata.copy() if copy else adata
    for name in [tumor_key, cluster_key]:
        if name not in merged_obs and name in result.obs:
            del result.obs[name]
    # Old CNV embeddings/graphs describe a previous inference, not these windows.
    for name in [f"X_{key_added}_pca", f"X_{key_added}_umap"]:
        result.obsm.pop(name, None)
    for name in [f"{key_added}_neighbors_connectivities", f"{key_added}_neighbors_distances"]:
        result.obsp.pop(name, None)
    result.uns.pop(f"{key_added}_neighbors", None)
    for name in merged_obs:
        result.obs[name] = merged_obs[name]
    result.obsm[f"X_{key_added}"] = merged_windows
    result.uns[key_added] = {"chr_pos": common_chr_pos}
    result.uns[f"{key_added}_stats"] = stats
    return result
