"""
Enhanced scoring module with comprehensive gene set management and visualization.
"""

import logging
from importlib.metadata import version
from typing import Dict, List, Literal, Optional, Tuple, Union

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
from anndata import AnnData
from scipy.stats import mannwhitneyu, ttest_ind, ttest_rel
from scipy.stats import t as student_t

from ..utils import sanitize_for_hdf5
from ..utils.manager import Manager

log = logging.getLogger(__name__)

EXPRESSION_LAYER_ALIASES = {
    "normalized": ("normalized", "log1p_norm"),
    "log1p_norm": ("normalized", "log1p_norm"),
}

__all__ = [
    "score_by_gene_sets",
    "run_module_scoring_workflow",
    "summarize_sample_scores",
    "compare_sample_scores",
    "calculate_signature_matrix",
    "plot_signature_heatmap",
    "plot_delta_heatmap",
    "batch_plot_delta_heatmap",
    "plot_score_violin_with_stats",
    "batch_compare_scores",
]


# ===================== Helper Functions =====================


def _ensure_scoring_namespace(adata: AnnData) -> dict:
    """Ensure the scoring namespace exists in adata.uns and return it."""
    return adata.uns.setdefault("sclucid", {}).setdefault("analysis", {}).setdefault("scoring", {})


def _coerce_gene_sets(gene_sets: Union[Dict[str, List[str]], Manager]) -> Dict[str, List[str]]:
    """Accept either a plain gene-set mapping or the unified marker Manager."""
    if isinstance(gene_sets, Manager):
        return gene_sets.to_gene_sets()
    return gene_sets


def _cohens_d(x: np.ndarray, y: np.ndarray) -> Optional[float]:
    """Compute Cohen's d for two independent samples (unequal n)."""
    try:
        x = np.asarray(x, dtype=float)
        y = np.asarray(y, dtype=float)
        nx, ny = len(x), len(y)
        if nx < 2 or ny < 2:
            return None
        sx, sy = x.std(ddof=1), y.std(ddof=1)
        if sx == 0 and sy == 0:
            return 0.0
        sp = np.sqrt(((nx - 1) * sx**2 + (ny - 1) * sy**2) / (nx + ny - 2))
        if sp == 0:
            return None
        return (x.mean() - y.mean()) / sp
    except Exception:
        return None


def _validate_score_column(
    adata: AnnData, score_key: str, expected_source: str = "score_genes"
) -> bool:
    """
    Validate if a score column exists and was generated correctly.

    Parameters
    ----------
    adata : AnnData
        Annotated data matrix
    score_key : str
        Score column name
    expected_source : str
        Expected generation method

    Returns:
    -------
    bool
        True if valid, False otherwise
    """
    if score_key not in adata.obs.columns:
        return False

    # Check if it's numeric
    if not pd.api.types.is_numeric_dtype(adata.obs[score_key]):
        log.warning(f"Score '{score_key}' is not numeric")
        return False

    # Check for suspicious values
    score_data = adata.obs[score_key].dropna()
    if len(score_data) == 0:
        log.warning(f"Score '{score_key}' has no valid values")
        return False

    # Check if values are reasonable (scores from score_genes are typically -5 to 5)
    if expected_source == "score_genes":
        if score_data.min() < -10 or score_data.max() > 10:
            log.warning(
                f"Score '{score_key}' has unusual range [{score_data.min():.2f}, {score_data.max():.2f}]. "
                f"Expected range for score_genes is typically [-5, 5]."
            )

    return True


def _effective_use_raw(adata: AnnData, use_raw: bool) -> bool:
    """Use raw only when requested and available."""
    if use_raw and adata.raw is None:
        log.warning("use_raw=True but adata.raw is not set; using adata.X instead.")
        return False
    return use_raw


def _resolve_expression_layer(adata: AnnData, layer: Optional[str]) -> Optional[str]:
    """Resolve canonical expression-layer aliases for downstream scoring."""
    if layer is None or layer in adata.layers:
        return layer
    for candidate in EXPRESSION_LAYER_ALIASES.get(layer, ()):
        if candidate in adata.layers:
            log.warning(
                "Layer '%s' not found; using compatible expression layer '%s'.",
                layer,
                candidate,
            )
            return candidate
    raise ValueError(f"Layer '{layer}' not found in adata.layers.")


def _assign_mean_gene_score(
    adata: AnnData,
    genes: List[str],
    score_name: str,
    *,
    use_raw: bool,
) -> None:
    """Fallback score: mean expression of available genes."""
    source = adata.raw if use_raw and adata.raw is not None else adata
    X = source[:, genes].X
    if hasattr(X, "toarray"):
        X = X.toarray()
    adata.obs[score_name] = np.asarray(X).mean(axis=1)


def _safe_abs_max(values: np.ndarray) -> float:
    """Return a positive symmetric scale for heatmaps."""
    arr = np.asarray(values, dtype=float)
    if arr.size == 0 or np.isnan(arr).all():
        return 1e-6
    return max(float(np.nanmax(np.abs(arr))), 1e-6)


# ===================== Core Scoring Functions =====================


def score_by_gene_sets(
    adata: AnnData,
    gene_sets: Union[Dict[str, List[str]], Manager],
    layer: Optional[str] = "normalized",
    use_raw: bool = False,
    ctrl_size: int = 50,
    score_name_suffix: str = "_score",
    preserve_missing: bool = True,
    min_genes_required: int = 1,
    **kwargs,
) -> AnnData:
    """
    Score cells for multiple gene sets and add columns to adata.obs.

    Parameters
    ----------
    adata : AnnData
        Annotated data matrix
    gene_sets : Mapping or Manager
        Dictionary of {set_name: [genes]} or a marker Manager
    layer : str, optional
        Expression layer when use_raw=False
    use_raw : bool
        If True, score on adata.raw
    ctrl_size : int
        Control gene set size for scanpy.tl.score_genes
    score_name_suffix : str
        Suffix for new obs columns
    preserve_missing : bool
        If True, allow partial matches; if False, skip sets without all genes
    min_genes_required : int
        Minimum number of found genes to attempt scoring
    **kwargs
        Additional arguments passed to scanpy.tl.score_genes

    Returns:
    -------
    AnnData
        Modified AnnData with scores added to .obs
    """
    if ctrl_size < 1:
        raise ValueError(f"ctrl_size must be >= 1, got {ctrl_size}")
    if min_genes_required < 1:
        raise ValueError(f"min_genes_required must be >= 1, got {min_genes_required}")
    if not score_name_suffix:
        log.warning("score_name_suffix is empty, scores will overwrite each other!")

    ns = _ensure_scoring_namespace(adata)

    gene_set_metadata = {}
    if isinstance(gene_sets, Manager):
        # Preserve resource interpretation and explicit symbol changes in the
        # scoring record before converting the Manager into plain gene lists.
        provenance_keys = (
            "source_ids", "evidence_role", "use_for", "not_for",
            "score_interpretation", "symbol_resolution",
        )
        gene_set_metadata = {
            name: {key: cell.metadata[key] for key in provenance_keys if key in cell.metadata}
            for name, cell in gene_sets.CELLS.items()
        }
    gene_sets = _coerce_gene_sets(gene_sets)

    if use_raw:
        if adata.raw is None:
            raise ValueError("adata.raw is not set, but use_raw=True.")
        source_adata = adata.raw
        target_layer = None
    else:
        source_adata = adata
        target_layer = layer
        if target_layer is None:
            log.warning("layer=None and use_raw=False; using adata.X for scoring.")
        else:
            target_layer = _resolve_expression_layer(adata, target_layer)

    total_sets = len(gene_sets)
    scored_count = 0
    skipped_sets: List[str] = []
    per_set_stats: Dict[str, Dict[str, int]] = {}

    log.info(
        f"Scoring cells for {total_sets} gene sets (use_raw={use_raw}, layer={target_layer})..."
    )

    # A rerun owns the requested output columns, including skipped modules.
    # Invalidate all of them first so a partial failure cannot expose old scores.
    for set_name in gene_sets:
        score_name = f"{set_name}{score_name_suffix}"
        if score_name in adata.obs:
            del adata.obs[score_name]

    for set_name, genes in gene_sets.items():
        genes = [g for g in genes if isinstance(g, str) and len(g) > 0]
        if len(genes) == 0:
            log.warning(f"Gene set '{set_name}' is empty. Skipping.")
            skipped_sets.append(set_name)
            per_set_stats[set_name] = {"n_input": 0, "n_found": 0, "scored": 0}
            continue

        found = [g for g in genes if g in source_adata.var_names]
        n_input, n_found = len(genes), len(found)
        per_set_stats[set_name] = {"n_input": n_input, "n_found": n_found, "scored": 0}

        if n_found < min_genes_required:
            log.warning(
                f"Gene set '{set_name}': found {n_found}/{n_input} (<{min_genes_required}). Skipping."
            )
            skipped_sets.append(set_name)
            continue

        if not preserve_missing and n_found < n_input:
            log.warning(
                f"Gene set '{set_name}': partial match {n_found}/{n_input} and preserve_missing=False. Skipping."
            )
            skipped_sets.append(set_name)
            continue

        score_name = f"{set_name}{score_name_suffix}"
        try:
            sc.tl.score_genes(
                adata,
                found,
                score_name=score_name,
                use_raw=use_raw,
                layer=target_layer,
                ctrl_size=ctrl_size,
                **kwargs,
            )
            per_set_stats[set_name]["scored"] = 1
            scored_count += 1
        except KeyboardInterrupt:
            raise
        except RecursionError:
            log.error(
                f"RecursionError while scoring '{set_name}': this likely indicates a bug in the gene set or scanpy."
            )
            raise
        except Exception as e:
            # Distinguish expected failures (too few control genes, etc.)
            # from unexpected ones. Unexpected errors should propagate.
            err_str = str(e).lower()
            expected_msgs = [
                "not enough",
                "too few",
                "control genes",
                "all genes",
                "at least",
                "insufficient",
            ]
            is_expected = any(msg in err_str for msg in expected_msgs)
            if is_expected:
                log.warning(f"Expected failure scoring '{set_name}': {e}")
                skipped_sets.append(set_name)
            else:
                log.error(f"Unexpected failure scoring '{set_name}': {e}")
                raise RuntimeError(
                    f"Failed to score gene set '{set_name}'. "
                    f"This may be a bug or incompatibility. Error: {e}"
                ) from e

    ns["gene_set_scoring"] = sanitize_for_hdf5(
        {
            "n_sets_input": total_sets,
            "n_sets_scored": scored_count,
            "n_sets_skipped": len(skipped_sets),
            "skipped_sets": skipped_sets,
            "per_set_stats": per_set_stats,
            "gene_set_metadata": gene_set_metadata,
            "params": {
                "use_raw": use_raw,
                "layer": layer,
                "ctrl_size": ctrl_size,
                "score_name_suffix": score_name_suffix,
                "preserve_missing": preserve_missing,
                "min_genes_required": min_genes_required,
                "scanpy_version": version("scanpy"),
            },
        }
    )
    log.info(
        f"Completed scoring: {scored_count}/{total_sets} sets scored, {len(skipped_sets)} skipped."
    )
    return adata


def summarize_sample_scores(
    adata: AnnData,
    score_keys: List[str],
    *,
    sample_col: str,
    groupby: str,
    metadata_cols: Optional[List[str]] = None,
    min_cells: int = 1,
) -> pd.DataFrame:
    """Observed sample-by-group score means with coverage and metadata.

    Missing populations are not filled with zeros. Low-coverage means remain
    descriptive (``eligible=False``); callers must mask them before inference.
    Any nonfinite cell score makes that sample/group score missing. Metadata
    must be nonmissing and constant within each sample. This does not pool
    multiple samples from one biological unit or choose a statistical design.
    """
    if min_cells < 1:
        raise ValueError("min_cells must be positive")
    keys = list(dict.fromkeys([sample_col, groupby]))
    metadata_cols = list(dict.fromkeys(metadata_cols or []))
    metadata_cols = [c for c in metadata_cols if c not in keys]
    if not score_keys or len(score_keys) != len(set(score_keys)):
        raise ValueError("score_keys must be nonempty and unique")
    if set(score_keys) & set(keys + metadata_cols + ["n_cells", "eligible"]):
        raise ValueError("Score columns must not overlap grouping, metadata or coverage columns")
    obs = adata.obs
    missing = set(keys + metadata_cols + score_keys) - set(obs.columns)
    if missing:
        raise KeyError(f"Columns not found in adata.obs: {sorted(missing)}")
    if obs[keys + metadata_cols].isna().any().any():
        raise ValueError("Sample, group and metadata columns must be nonmissing")
    for col in metadata_cols:
        if obs.groupby(sample_col, observed=True)[col].nunique().gt(1).any():
            raise ValueError(f"Metadata '{col}' is inconsistent within sample '{sample_col}'")
    grouped = obs.groupby(keys, observed=True, sort=True)
    means = grouped[score_keys].agg(
        lambda x: x.mean() if np.isfinite(x.to_numpy(dtype=float)).all() else np.nan
    )
    result = means.join(grouped.size().rename("n_cells")).reset_index()
    if metadata_cols:
        metadata = obs[[sample_col, *metadata_cols]].drop_duplicates()
        result = result.merge(metadata, on=sample_col, how="left", validate="many_to_one")
    result["eligible"] = result["n_cells"].ge(min_cells)
    return result


def run_module_scoring_workflow(
    adata: AnnData,
    modules: Union[Dict[str, List[str]], Manager],
    *,
    groupby: Optional[str] = None,
    sample_col: Optional[str] = None,
    condition_col: Optional[str] = None,
    layer: Optional[str] = "normalized",
    use_raw: bool = False,
    ctrl_size: int = 50,
    score_name_suffix: str = "_score",
    preserve_missing: bool = True,
    min_genes_required: int = 2,
    copy: bool = False,
    **kwargs,
) -> Tuple[AnnData, Dict[str, pd.DataFrame]]:
    """
    Score user-defined modules and return standardized summary tables.

    This is a thin workflow wrapper over ``score_by_gene_sets`` intended for
    curated state-program analysis in notebooks and reports.

    Returns:
    -------
    tuple
        ``(adata, results)`` where ``results`` contains:
        - ``module_summary``: per-module gene matching summary
        - ``group_mean_scores``: mean scores by ``groupby`` if provided
        - ``sample_mean_scores``: mean scores by ``sample_col`` if provided
        - ``condition_mean_scores``: mean scores by ``condition_col`` if provided
        - ``sample_group_scores``: observed sample-by-group means, with condition
        - ``condition_group_scores``: equal-sample means by condition and group;
          produced only when sample, condition and group columns are provided
    """
    if copy:
        adata = adata.copy()

    modules = _coerce_gene_sets(modules)

    adata = score_by_gene_sets(
        adata,
        modules,
        layer=layer,
        use_raw=use_raw,
        ctrl_size=ctrl_size,
        score_name_suffix=score_name_suffix,
        preserve_missing=preserve_missing,
        min_genes_required=min_genes_required,
        **kwargs,
    )

    scoring_ns = _ensure_scoring_namespace(adata)
    gene_set_meta = scoring_ns.get("gene_set_scoring", {})
    per_set_stats = gene_set_meta.get("per_set_stats", {})

    summary_rows = []
    score_columns: List[str] = []
    for module_name in modules.keys():
        stats = per_set_stats.get(module_name, {})
        score_col = f"{module_name}{score_name_suffix}"
        scored = bool(stats.get("scored", 0)) and score_col in adata.obs.columns
        if scored:
            score_columns.append(score_col)
        summary_rows.append(
            {
                "module": module_name,
                "score_col": score_col,
                "n_input_genes": int(stats.get("n_input", 0)),
                "n_found_genes": int(stats.get("n_found", 0)),
                "scored": scored,
            }
        )

    module_summary = pd.DataFrame(summary_rows)
    results: Dict[str, pd.DataFrame] = {"module_summary": module_summary}

    def _mean_table(obs_cols: List[str], key_name: str) -> None:
        if not obs_cols or not score_columns:
            return
        missing_cols = [col for col in obs_cols if col not in adata.obs.columns]
        if missing_cols:
            raise KeyError(f"Columns not found in adata.obs: {missing_cols}")
        table = (
            adata.obs[obs_cols + score_columns]
            .groupby(obs_cols, observed=True)[score_columns]
            .mean()
            .reset_index()
        )
        results[key_name] = table

    if groupby is not None:
        _mean_table([groupby], "group_mean_scores")
    if sample_col is not None:
        sample_keys = [sample_col]
        if (
            condition_col is not None
            and condition_col != sample_col
            and condition_col in adata.obs.columns
        ):
            sample_keys.append(condition_col)
        _mean_table(sample_keys, "sample_mean_scores")
    if condition_col is not None:
        _mean_table([condition_col], "condition_mean_scores")
    if sample_col is not None and groupby is not None:
        sample_group_keys = list(dict.fromkeys([*sample_keys, groupby]))
        _mean_table(sample_group_keys, "sample_group_scores")
        if condition_col is not None and "sample_group_scores" in results:
            results["condition_group_scores"] = (
                results["sample_group_scores"]
                .groupby(list(dict.fromkeys([condition_col, groupby])), observed=True)[
                    score_columns
                ]
                .mean()
                .reset_index()
            )

    scoring_ns["module_scoring_workflow"] = {
        "module_summary": module_summary,
        "results_available": sorted(results.keys()),
        "params": sanitize_for_hdf5(
            {
                "groupby": groupby,
                "sample_col": sample_col,
                "condition_col": condition_col,
                "use_raw": use_raw,
                "layer": layer,
                "score_name_suffix": score_name_suffix,
                "min_genes_required": min_genes_required,
            }
        ),
    }
    for key, value in results.items():
        scoring_ns["module_scoring_workflow"][key] = value

    return adata, results


def compare_sample_scores(
    table: pd.DataFrame,
    *,
    score_keys: List[str],
    sample_col: str,
    condition_col: str,
    contrasts: List[Tuple[str, str]],
    groupby: Optional[str] = None,
    experimental_unit_col: Optional[str] = None,
    pairing_col: Optional[str] = None,
    method: Literal["welch", "paired_t"] = "welch",
    min_samples_per_condition: int = 2,
    p_adjust_method: str = "fdr_bh",
) -> pd.DataFrame:
    """Compare pre-aggregated sample scores without treating cells as replicates.

    Parameters
    ----------
    table
        One row per sample and optional group. Sample metadata must be complete
        and consistent across groups. Repeated experimental units within a
        condition must be explicitly aggregated by the caller, not here.
    score_keys
        Numeric score columns. Non-finite values are excluded separately for
        each score and their counts are reported.
    sample_col, condition_col
        Sample identifier and condition columns. Samples have equal weight.
    contrasts
        Pairs of (reference, target); effects are target minus reference.
    groupby
        Optional cell type/state column; each observed group is tested separately.
    experimental_unit_col
        Independent-unit identifier, such as mouse. Defaults to pairing_col for
        paired tests and sample_col otherwise. Duplicate units are rejected.
    pairing_col
        Matching identifier, required for method='paired_t'. Only complete pairs
        are tested; unmatched finite samples are counted, not imputed.
    method
        'welch' for independent samples or 'paired_t' for matched samples.
    min_samples_per_condition
        Minimum independent samples or complete pairs, at least two.
    p_adjust_method
        statsmodels multiplicity method applied to all finite p-values across
        scores, groups and contrasts in this call as one testing family.

    Returns:
    -------
    pandas.DataFrame
        Effects, two-sided 95% t confidence intervals, effective sample/unit
        counts, p_value/q_value and status/reason. Insufficient or degenerate
        comparisons retain descriptive effects with missing inference fields.

    Raises:
    ------
    ValueError
        For duplicate samples/units, inconsistent metadata, unmodelled pairing
        or malformed contrasts. No automatic pooling or cell-level fallback.
    """
    from statsmodels.stats.multitest import multipletests

    if method not in {"welch", "paired_t"}:
        raise ValueError("method must be 'welch' or 'paired_t'")
    if (method == "paired_t") != (pairing_col is not None):
        raise ValueError("Use method='paired_t' with pairing_col; Welch must not ignore pairing")
    if not isinstance(min_samples_per_condition, int) or min_samples_per_condition < 2:
        raise ValueError("min_samples_per_condition must be an integer of at least 2")
    if not score_keys or len(set(score_keys)) != len(score_keys):
        raise ValueError("score_keys must be a non-empty list of unique columns")
    if not contrasts or any(len(pair) != 2 or pair[0] == pair[1] for pair in contrasts):
        raise ValueError("contrasts must contain (reference, target) pairs of different conditions")
    if len(set(map(tuple, contrasts))) != len(contrasts):
        raise ValueError("Duplicate contrasts are not allowed")
    unit_col = experimental_unit_col or pairing_col or sample_col
    meta_cols = list(
        dict.fromkeys(
            [sample_col, condition_col, unit_col] + ([pairing_col] if pairing_col else [])
        )
    )
    group_cols = [groupby] if groupby else []
    required = list(dict.fromkeys([*meta_cols, *group_cols, *score_keys]))
    missing = [col for col in required if col not in table.columns]
    if missing:
        raise KeyError(f"Columns not found in score table: {missing}")
    if set(score_keys) & set(meta_cols + group_cols):
        raise ValueError("Score columns must differ from metadata columns")
    if table[meta_cols + group_cols].isna().any().any():
        raise ValueError("Sample, condition, group and unit identifiers must not be missing")
    if table.duplicated([sample_col, *group_cols]).any():
        raise ValueError(
            "Duplicate sample/group rows: supply a sample-level score table, not cells"
        )
    for col in meta_cols:
        if table.groupby(sample_col, observed=True)[col].nunique().gt(1).any():
            raise ValueError(f"Sample metadata '{col}' is inconsistent across groups")
    levels = set(table[condition_col])
    for pair in contrasts:
        if not set(pair).issubset(levels):
            raise ValueError(f"Contrast {pair} references unobserved conditions")
    # Validate even if every score is missing, so a typo is never silently ignored.
    multipletests([1.0], method=p_adjust_method)

    rows = []
    grouped = table.groupby(groupby, observed=True, sort=False) if groupby else [("all", table)]
    for group, frame in grouped:
        for reference, target in contrasts:
            selected = frame.loc[frame[condition_col].isin([reference, target])]
            if selected.duplicated(list(dict.fromkeys([unit_col, condition_col]))).any():
                raise ValueError(
                    "Repeated experimental units within condition; aggregate explicitly first"
                )
            if (
                method == "welch"
                and selected.groupby(unit_col, observed=True)[condition_col].nunique().gt(1).any()
            ):
                raise ValueError(
                    "Experimental units cross conditions; use an explicit paired design"
                )
            if pairing_col:
                if selected.duplicated([pairing_col, condition_col]).any():
                    raise ValueError(
                        "Each pairing identifier must have at most one sample per condition"
                    )
                if selected.groupby(unit_col, observed=True)[pairing_col].nunique().gt(1).any():
                    raise ValueError("Experimental units cannot occur in multiple pairs")
            for score in score_keys:
                finite = pd.to_numeric(selected[score], errors="coerce")
                valid = np.isfinite(finite.to_numpy(dtype=float, na_value=np.nan))
                values = selected.loc[valid, meta_cols].copy()
                values[score] = finite.loc[valid].to_numpy(dtype=float, na_value=np.nan)
                left = values.loc[values[condition_col] == reference]
                right = values.loc[values[condition_col] == target]
                n_left, n_right = len(left), len(right)
                n_pairs, unmatched_left, unmatched_right = 0, 0, 0
                if pairing_col:
                    pairs = left[[pairing_col, score]].merge(
                        right[[pairing_col, score]],
                        on=pairing_col,
                        suffixes=("_ref", "_target"),
                        validate="one_to_one",
                    )
                    x = pairs[f"{score}_ref"].to_numpy()
                    y = pairs[f"{score}_target"].to_numpy()
                    n_pairs = len(pairs)
                    unmatched_left, unmatched_right = n_left - n_pairs, n_right - n_pairs
                else:
                    x, y = left[score].to_numpy(), right[score].to_numpy()
                mean_left = float(x.mean()) if len(x) else np.nan
                mean_right = float(y.mean()) if len(y) else np.nan
                row = {
                    "group": group,
                    "score": score,
                    "condition1": reference,
                    "condition2": target,
                    "contrast": f"{target}_vs_{reference}",
                    "direction": f"{target} - {reference}",
                    "method": method,
                    "mean_condition1": mean_left,
                    "mean_condition2": mean_right,
                    "difference": mean_right - mean_left,
                    "ci_low": np.nan,
                    "ci_high": np.nan,
                    "confidence_level": 0.95,
                    "standard_error": np.nan,
                    "degrees_of_freedom": np.nan,
                    "statistic": np.nan,
                    "p_value": np.nan,
                    "q_value": np.nan,
                    "n_samples_condition1": n_left,
                    "n_samples_condition2": n_right,
                    "n_units_condition1": len(x),
                    "n_units_condition2": len(y),
                    "n_pairs": n_pairs,
                    "n_nonfinite_condition1": int(
                        ((selected[condition_col] == reference) & ~valid).sum()
                    ),
                    "n_nonfinite_condition2": int(
                        ((selected[condition_col] == target) & ~valid).sum()
                    ),
                    "n_unpaired_condition1": unmatched_left,
                    "n_unpaired_condition2": unmatched_right,
                    "status": "ok",
                    "reason": "",
                }
                if min(len(x), len(y)) < min_samples_per_condition:
                    row["status"] = "insufficient_pairs" if pairing_col else "insufficient_samples"
                    row["reason"] = (
                        f"Fewer than {min_samples_per_condition} independent observations per condition"
                    )
                else:
                    if pairing_col:
                        variance = float(np.var(y - x, ddof=1) / len(x))
                        df = float(len(x) - 1)
                    else:
                        vx, vy = np.var(x, ddof=1) / len(x), np.var(y, ddof=1) / len(y)
                        variance = float(vx + vy)
                        df = (
                            float(variance**2 / (vx**2 / (len(x) - 1) + vy**2 / (len(y) - 1)))
                            if variance > 0
                            else np.nan
                        )
                    if not np.isfinite(variance) or variance <= 0:
                        row["status"], row["reason"] = (
                            "degenerate_variance",
                            "No finite positive variance for a t interval",
                        )
                    else:
                        se = float(np.sqrt(variance))
                        test = ttest_rel(y, x) if pairing_col else ttest_ind(y, x, equal_var=False)
                        margin = float(student_t.ppf(0.975, df) * se)
                        row.update(
                            standard_error=se,
                            degrees_of_freedom=df,
                            ci_low=row["difference"] - margin,
                            ci_high=row["difference"] + margin,
                            statistic=float(test.statistic),
                            p_value=float(test.pvalue),
                        )
                rows.append(row)
    result = pd.DataFrame(rows)
    if not result.empty:
        valid_p = np.isfinite(result["p_value"])
        if valid_p.any():
            result.loc[valid_p, "q_value"] = multipletests(
                result.loc[valid_p, "p_value"], method=p_adjust_method
            )[1]
    result.attrs.update(
        direction="condition2 - condition1",
        confidence_level=0.95,
        p_adjust_method=p_adjust_method,
        multiplicity_family="all comparisons in this call",
        experimental_unit_col=unit_col,
        pairing_col=pairing_col,
        groupby=groupby,
    )
    return result


# ===================== Matrix-based Analysis =====================


def calculate_signature_matrix(
    adata: AnnData,
    gene_sets: Union[Dict[str, List[str]], Manager],
    groupby: str,
    subset_cells: Optional[List[str]] = None,
    use_raw: bool = False,
    ctrl_size: int = 50,
    z_score: bool = True,
) -> pd.DataFrame:
    """
    Calculate mean signature scores per group with optional z-score normalization.

    Parameters
    ----------
    adata : AnnData
        Annotated data matrix
    gene_sets : Mapping or Manager
        Gene sets to score
    groupby : str
        Column in adata.obs to group by
    subset_cells : list, optional
        Subset of cell types/groups to include
    use_raw : bool
        Use adata.raw for scoring
    ctrl_size : int
        Control size for scoring
    z_score : bool
        Apply z-score normalization row-wise

    Returns:
    -------
    pd.DataFrame
        Matrix of signature scores (signatures × groups)
    """
    gene_sets = _coerce_gene_sets(gene_sets)
    use_raw = _effective_use_raw(adata, use_raw)
    if groupby not in adata.obs.columns:
        raise KeyError(f"'{groupby}' not found in adata.obs")
    source_var_names = (
        adata.raw.var_names if (use_raw and adata.raw is not None) else adata.var_names
    )

    # Filter valid gene sets
    valid_sets = {k: [g for g in v if g in source_var_names] for k, v in gene_sets.items()}
    valid_sets = {k: v for k, v in valid_sets.items() if v}

    if not valid_sets:
        raise ValueError("None of the signature genes found in adata.var_names")

    # Subset cells if requested
    if subset_cells is not None:
        adata_ = adata[adata.obs[groupby].isin(subset_cells)].copy()
    else:
        adata_ = adata.copy()
    if adata_.n_obs == 0:
        raise ValueError("No cells available after subsetting")

    # Calculate scores
    for sig, genes in valid_sets.items():
        try:
            sc.tl.score_genes(
                adata_,
                gene_list=genes,
                score_name=sig,
                ctrl_size=min(len(genes), ctrl_size),
                use_raw=use_raw,
            )
        except RuntimeError as exc:
            if "No control genes found" not in str(exc):
                raise
            log.warning(
                f"Scanpy control-gene scoring failed for '{sig}'; using mean expression fallback."
            )
            _assign_mean_gene_score(adata_, genes, sig, use_raw=use_raw)

    # Aggregate by group
    df = adata_.obs.groupby(groupby, observed=False)[list(valid_sets.keys())].mean().T

    # Apply z-score normalization if requested
    if z_score:
        row_mean = df.mean(axis=1)
        row_std = df.std(axis=1, ddof=0).replace(0, np.nan)
        df = df.sub(row_mean, axis=0).div(row_std, axis=0).fillna(0.0)

    return df


# ===================== Visualization Functions =====================


def plot_signature_heatmap(
    matrix: pd.DataFrame,
    cmap: str = "RdBu_r",
    center: float = 0,
    title: str = "Functional Signature Heatmap",
    figsize: Optional[Tuple[float, float]] = None,
    annot: bool = True,
    fmt: str = ".2f",
    save: Optional[str] = None,
    **kwargs,
) -> plt.Axes:
    """
    Plot a heatmap of signature scores.

    Parameters
    ----------
    matrix : pd.DataFrame
        Signature matrix (signatures × groups)
    cmap : str
        Colormap name
    center : float
        Value to center the colormap at
    title : str
        Plot title
    figsize : tuple, optional
        Figure size (auto-calculated if None)
    annot : bool
        Show values in cells
    fmt : str
        Format string for annotations
    save : str, optional
        Path to save figure
    **kwargs
        Additional arguments for sns.heatmap

    Returns:
    -------
    plt.Axes
        Matplotlib axes object
    """
    if figsize is None:
        figsize = (max(8, matrix.shape[1] * 0.9), max(4, matrix.shape[0] * 0.6))

    plt.figure(figsize=figsize)
    ax = sns.heatmap(
        matrix,
        cmap=cmap,
        center=center,
        linewidths=1.5,
        linecolor="white",
        annot=annot,
        fmt=fmt,
        cbar_kws={"label": "Z-score"},
        **kwargs,
    )
    ax.set_title(title, fontsize=16, pad=20)
    ax.set_yticklabels(ax.get_yticklabels(), rotation=0)
    ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha="right")
    plt.tight_layout()

    if save:
        plt.savefig(save, dpi=300, bbox_inches="tight")
        log.info(f"Saved heatmap to {save}")

    plt.show()
    return ax


def plot_delta_heatmap(
    adata: AnnData,
    gene_sets: Union[Dict[str, List[str]], Manager],
    groupby: str,
    compare_group: str,
    ref_group: str,
    target_group: str,
    cmap: str = "RdBu_r",
    title: Optional[str] = None,
    figsize: Tuple[float, float] = (8, 6),
    use_raw: bool = True,
    ctrl_size: int = 50,
    save: Optional[str] = None,
    **kwargs,
) -> Tuple[plt.Axes, pd.DataFrame]:
    """
    Plot a delta heatmap showing score differences between two groups.

    This is particularly useful for comparing functional remodeling across
    different conditions (e.g., treatment vs control).

    Parameters
    ----------
    adata : AnnData
        Annotated data matrix
    gene_sets : Mapping or Manager
        Gene sets to score
    groupby : str
        Column for cell subsets (e.g., 'celltype')
    compare_group : str
        Column for conditions to compare (e.g., 'treatment')
    ref_group : str
        Reference group name (e.g., 'Control')
    target_group : str
        Target group name (e.g., 'Treated')
    cmap : str
        Colormap (diverging recommended)
    title : str, optional
        Plot title (auto-generated if None)
    figsize : tuple
        Figure size
    use_raw : bool
        Use adata.raw for scoring
    trl_size : int
        Control gene set size for scanpy.tl.score_genes (default: 50)
    save : str, optional
        Path to save figure
    **kwargs
        Additional arguments for sns.heatmap

    Returns:
    -------
    tuple
        (matplotlib axes, delta DataFrame)
    """
    gene_sets = _coerce_gene_sets(gene_sets)
    use_raw = _effective_use_raw(adata, use_raw)
    missing_cols = [col for col in [groupby, compare_group] if col not in adata.obs.columns]
    if missing_cols:
        raise KeyError(f"Columns not found in adata.obs: {missing_cols}")

    source_var_names = (
        adata.raw.var_names if (use_raw and adata.raw is not None) else adata.var_names
    )

    # Calculate scores if not already present
    valid_sigs = []
    for sig, genes in gene_sets.items():
        genes_in = [g for g in genes if g in source_var_names]
        if len(genes_in) > 0:
            if sig not in adata.obs.columns:
                sc.tl.score_genes(
                    adata,
                    gene_list=genes_in,
                    score_name=sig,
                    use_raw=use_raw,
                    ctrl_size=min(len(genes_in), ctrl_size),
                )
            else:
                if not _validate_score_column(adata, sig, "score_genes"):
                    log.warning(
                        f"Existing column '{sig}' may not be a valid score. " f"Recalculating..."
                    )
                    sc.tl.score_genes(
                        adata,
                        gene_list=genes_in,
                        score_name=sig,
                        use_raw=use_raw,
                        ctrl_size=min(len(genes_in), ctrl_size),
                    )
            valid_sigs.append(sig)

    if not valid_sigs:
        raise ValueError("No valid signatures found.")

    # Extract data
    obs_data = adata.obs[[groupby, compare_group] + valid_sigs].copy()

    # Calculate means for each group
    mean_ref = (
        obs_data[obs_data[compare_group] == ref_group]
        .groupby(groupby, observed=True)[valid_sigs]
        .mean()
    )
    mean_target = (
        obs_data[obs_data[compare_group] == target_group]
        .groupby(groupby, observed=True)[valid_sigs]
        .mean()
    )

    # Align subclusters
    common_subclusters = mean_ref.index.intersection(mean_target.index)
    if len(common_subclusters) == 0:
        raise ValueError(f"No common '{groupby}' values for {target_group} vs {ref_group}")
    mean_ref = mean_ref.loc[common_subclusters]
    mean_target = mean_target.loc[common_subclusters]

    # Calculate delta
    delta_df = mean_target - mean_ref

    # Plot
    plt.figure(figsize=figsize)
    max_val = _safe_abs_max(delta_df.values)

    ax = sns.heatmap(
        delta_df,
        cmap=cmap,
        center=0,
        vmin=-max_val,
        vmax=max_val,
        annot=True,
        fmt=".2f",
        linewidths=1,
        linecolor="white",
        cbar_kws={"label": f"Δ Score ({target_group} - {ref_group})"},
        square=True,
        **kwargs,
    )

    if title is None:
        title = f"Functional Remodeling: {target_group} vs {ref_group}"

    ax.set_title(title, fontsize=14, pad=20)
    ax.set_xlabel("")
    ax.set_ylabel("")
    plt.xticks(rotation=45, ha="right")
    plt.tight_layout()

    if save:
        plt.savefig(save, dpi=300, bbox_inches="tight")
        log.info(f"Saved delta heatmap to {save}")

    plt.show()
    return ax, delta_df


def batch_plot_delta_heatmap(
    adata: AnnData,
    gene_sets: Union[Dict[str, List[str]], Manager],
    groupby: str,
    compare_group: str,
    condition_pairs: List[Tuple[str, str]],
    ncols: int = 2,
    figsize_per_plot: Tuple[float, float] = (6, 5),
    use_raw: bool = True,
    ctrl_size: int = 50,
    save_prefix: Optional[str] = None,
    **kwargs,
) -> List[Tuple[pd.DataFrame, Dict]]:
    """
    Plot multiple delta heatmaps for different condition pairs.

    Parameters
    ----------
    condition_pairs : list of tuples
        List of (ref_group, target_group) pairs to compare
    ncols : int
        Number of columns in the subplot grid
    figsize_per_plot : tuple
        Size of each individual subplot
    save_prefix : str, optional
        Prefix for saved figures

    Returns:
    -------
    list of tuples
        List of (delta_df, stats_dict) for each comparison

    Examples:
    --------
    >>> results = batch_plot_delta_heatmap(
    ...     adata,
    ...     sig_manager,
    ...     groupby='celltype',
    ...     compare_group='treatment',
    ...     condition_pairs=[('Control', 'Drug_A'), ('Control', 'Drug_B')],
    ...     save_prefix='delta_analysis'
    ... )
    """
    gene_sets = _coerce_gene_sets(gene_sets)
    missing_cols = [col for col in [groupby, compare_group] if col not in adata.obs.columns]
    if missing_cols:
        raise KeyError(f"Columns not found in adata.obs: {missing_cols}")

    n_pairs = len(condition_pairs)
    nrows = (n_pairs + ncols - 1) // ncols

    # Calculate figure size
    total_width = figsize_per_plot[0] * ncols
    total_height = figsize_per_plot[1] * nrows

    fig, axes = plt.subplots(
        nrows, ncols, figsize=(total_width, total_height), squeeze=False  # ✅ 确保返回 2D 数组
    )

    results = []

    # Pre-calculate all delta matrices (避免重复计算)
    use_raw = _effective_use_raw(adata, use_raw)
    source_var_names = (
        adata.raw.var_names if (use_raw and adata.raw is not None) else adata.var_names
    )

    # Calculate scores once for all comparisons
    valid_sigs = []
    for sig, genes in gene_sets.items():
        genes_in = [g for g in genes if g in source_var_names]
        if len(genes_in) > 0:
            if sig not in adata.obs.columns:
                sc.tl.score_genes(
                    adata,
                    gene_list=genes_in,
                    score_name=sig,
                    use_raw=use_raw,
                    ctrl_size=min(len(genes_in), ctrl_size),
                )
            valid_sigs.append(sig)

    if not valid_sigs:
        raise ValueError("No valid signatures found.")

    obs_data = adata.obs[[groupby, compare_group] + valid_sigs].copy()

    # Plot each comparison
    for idx, (ref, target) in enumerate(condition_pairs):
        row = idx // ncols
        col = idx % ncols
        ax = axes[row, col]

        # Calculate delta for this pair
        mean_ref = (
            obs_data[obs_data[compare_group] == ref]
            .groupby(groupby, observed=True)[valid_sigs]
            .mean()
        )
        mean_target = (
            obs_data[obs_data[compare_group] == target]
            .groupby(groupby, observed=True)[valid_sigs]
            .mean()
        )

        common_groups = mean_ref.index.intersection(mean_target.index)
        if len(common_groups) == 0:
            log.warning(f"No common groups for {ref} vs {target}")
            ax.text(
                0.5,
                0.5,
                f"No data\n{ref} vs {target}",
                ha="center",
                va="center",
                transform=ax.transAxes,
            )
            ax.axis("off")
            continue

        mean_ref = mean_ref.loc[common_groups]
        mean_target = mean_target.loc[common_groups]
        delta_df = mean_target - mean_ref

        # Plot on subplot
        max_val = _safe_abs_max(delta_df.values)

        sns.heatmap(
            delta_df,
            cmap=kwargs.get("cmap", "RdBu_r"),
            center=0,
            vmin=-max_val,
            vmax=max_val,
            annot=True,
            fmt=".2f",
            linewidths=1,
            linecolor="white",
            cbar_kws={"label": "Δ Score"},
            square=True,
            ax=ax,
        )

        ax.set_title(f"{target} vs {ref}", fontsize=12, pad=10)
        ax.set_xlabel("")
        ax.set_ylabel("")
        ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha="right", fontsize=9)
        ax.set_yticklabels(ax.get_yticklabels(), rotation=0, fontsize=9)

        # Save individual if requested
        if save_prefix:
            fig_individual = plt.figure(figsize=figsize_per_plot)
            ax_individual = fig_individual.add_subplot(111)
            sns.heatmap(
                delta_df,
                cmap=kwargs.get("cmap", "RdBu_r"),
                center=0,
                vmin=-max_val,
                vmax=max_val,
                annot=True,
                fmt=".2f",
                linewidths=1,
                linecolor="white",
                cbar_kws={"label": f"Δ Score ({target} - {ref})"},
                square=True,
                ax=ax_individual,
            )
            ax_individual.set_title(f"Functional Remodeling: {target} vs {ref}")
            plt.tight_layout()
            plt.savefig(f"{save_prefix}_{ref}_vs_{target}.pdf", dpi=300, bbox_inches="tight")
            plt.close(fig_individual)

        results.append((delta_df, {"ref": ref, "target": target, "n_groups": len(common_groups)}))

    # Hide unused subplots
    for idx in range(n_pairs, nrows * ncols):
        row = idx // ncols
        col = idx % ncols
        axes[row, col].axis("off")

    plt.tight_layout()

    if save_prefix:
        plt.savefig(f"{save_prefix}_combined.pdf", dpi=300, bbox_inches="tight")
        log.info(f"Saved combined figure to {save_prefix}_combined.pdf")

    plt.show()
    return results


def plot_score_violin_with_stats(
    adata: AnnData,
    score_key: str,
    groupby: str,
    group1: str,
    group2: str,
    subset_key: Optional[str] = None,
    subset_value: Optional[str] = None,
    test: Optional[Literal["wilcoxon", "ttest"]] = "wilcoxon",
    palette: Optional[List[str]] = None,
    figsize: Tuple[float, float] = (6, 7),
    show_points: bool = True,
    sig_thresholds: Tuple[float, float, float] = (0.05, 0.01, 0.001),
    save: Optional[str] = None,
) -> Tuple[plt.Axes, Dict[str, float]]:
    """
    Plot violin plot with statistical test results.

    Parameters
    ----------
    adata : AnnData
        Annotated data matrix
    score_key : str
        Score column in adata.obs
    groupby : str
        Column to group by
    group1 : str
        First group name
    group2 : str
        Second group name
    subset_key : str, optional
        Additional column to subset (e.g., 'celltype')
    subset_value : str, optional
        Value to subset on
    test : str, optional
        Statistical test ('wilcoxon' or 'ttest'). Use None for a descriptive
        cell-distribution plot without significance testing or annotation;
        compare_sample_scores provides sample-level inference separately.
    palette : list, optional
        Color palette for groups
    figsize : tuple
        Figure size
    show_points : bool
        Overlay individual points
    sig_thresholds : tuple of floats
        Thresholds for *, **, *** significance markers (default: 0.05, 0.01, 0.001)
    save : str, optional
        Path to save figure

    Returns:
    -------
    tuple
        (matplotlib axes, statistics dict)
    """
    # Subset data if requested
    required_cols = [score_key, groupby]
    if subset_key:
        required_cols.append(subset_key)
    missing_cols = [col for col in required_cols if col not in adata.obs.columns]
    if missing_cols:
        raise KeyError(f"Columns not found in adata.obs: {missing_cols}")

    plot_df = adata.obs.copy()
    if subset_key and subset_value:
        plot_df = plot_df[plot_df[subset_key] == subset_value]
        title_suffix = f" in {subset_value}"
    else:
        title_suffix = ""

    if plot_df.empty:
        raise ValueError("No data available after subsetting")

    # Extract group data
    group1_data = plot_df[plot_df[groupby] == group1][score_key].dropna()
    group2_data = plot_df[plot_df[groupby] == group2][score_key].dropna()
    minimum = 1 if test is None else 2
    if len(group1_data) < minimum or len(group2_data) < minimum:
        raise ValueError(
            f"Need at least {minimum} observations per group; got {group1}={len(group1_data)}, "
            f"{group2}={len(group2_data)}"
        )

    # Perform statistical test
    if test == "wilcoxon":
        stat, pval = mannwhitneyu(group1_data, group2_data, alternative="two-sided")
        test_name = "Mann-Whitney U"
    elif test == "ttest":
        stat, pval = ttest_ind(group1_data, group2_data, equal_var=False)
        test_name = "Welch's t-test"
    elif test is None:
        stat, pval = np.nan, np.nan
        test_name = "None (descriptive only)"
    else:
        raise ValueError("test must be 'wilcoxon', 'ttest' or None")

    # Calculate effect size
    cohens_d = _cohens_d(group1_data.values, group2_data.values) if test is not None else None

    # Store statistics
    stats = {
        "statistic": float(stat),
        "pvalue": float(pval),
        "n_group1": len(group1_data),
        "n_group2": len(group2_data),
        "mean_group1": float(group1_data.mean()),
        "mean_group2": float(group2_data.mean()),
        "cohens_d": float(cohens_d) if cohens_d is not None else None,
        "test": test_name,
    }

    # Print statistics
    log.info("\n=== Statistical Test Results ===")
    log.info(f"Test: {test_name}")
    log.info(f"Group 1 ({group1}): n={stats['n_group1']}, mean={stats['mean_group1']:.4f}")
    log.info(f"Group 2 ({group2}): n={stats['n_group2']}, mean={stats['mean_group2']:.4f}")
    log.info(f"Statistic: {stats['statistic']:.4f}")
    log.info(f"P-value: {stats['pvalue']:.6f}")
    if cohens_d is not None:
        log.info(f"Cohen's d: {stats['cohens_d']:.4f}")
    log.info("=" * 32)

    # Plot
    if palette is None:
        palette = ["#40CCB2", "#E04110"]

    fig, ax = plt.subplots(figsize=figsize)

    # Violin plot
    sns.violinplot(
        data=plot_df,
        x=groupby,
        y=score_key,
        order=[group1, group2],
        palette=palette,
        ax=ax,
    )

    # Overlay points if requested
    if show_points:
        sns.stripplot(
            data=plot_df,
            x=groupby,
            y=score_key,
            order=[group1, group2],
            color="black",
            jitter=0.1,
            size=2.5,
            alpha=0.5,
            ax=ax,
        )

    if test is not None:
        # Add statistical annotation only when a test was requested.
        y_max = plot_df[score_key].max()
        y_min = plot_df[score_key].min()
        y_range = max(float(y_max - y_min), 1e-6)
        line_height = y_max + 0.05 * y_range
        ax.plot([0, 1], [line_height, line_height], "k-", linewidth=1.5)

        if pval < sig_thresholds[2]:
            sig_text = "***"
        elif pval < sig_thresholds[1]:
            sig_text = "**"
        elif pval < sig_thresholds[0]:
            sig_text = "*"
        else:
            sig_text = "ns"

        ax.text(
            0.5,
            line_height + 0.02 * y_range,
            f"{sig_text}\np={pval:.4f}",
            ha="center",
            va="bottom",
            fontsize=10,
        )

    # Set labels and title
    ax.set_title(f"{score_key}{title_suffix}", fontsize=16)
    ax.set_xlabel("Group", fontsize=12)
    ax.set_ylabel("Score", fontsize=12)

    plt.tight_layout()

    if save:
        plt.savefig(save, dpi=300, bbox_inches="tight")
        log.info(f"Saved violin plot to {save}")

    plt.show()
    return ax, stats


# ===================== Optional Functions =====================


def _calculate_group_stats(
    adata: AnnData,
    score_key: str,
    groupby: str,
    group1: str,
    group2: str,
    method: Literal["ttest", "wilcoxon"] = "wilcoxon",
) -> pd.DataFrame:
    """
    Calculate statistics comparing two groups for a given score.

    Parameters
    ----------
    adata : AnnData
        Annotated data matrix
    score_key : str
        Score column in adata.obs
    groupby : str
        Column to group by
    group1 : str
        First group name (or "rest" for one-vs-rest)
    group2 : str
        Second group name (or "rest" for one-vs-rest)
    method : str
        Statistical test method ('ttest' or 'wilcoxon')

    Returns:
    -------
    pd.DataFrame
        Single-row DataFrame with comparison statistics

    Examples:
    --------
    >>> stats = _calculate_group_stats(
    ...     adata, 'Cytotoxicity_score', 'tissue', 'Tumor', 'Normal', 'wilcoxon'
    ... )
    >>> print(stats[['group1', 'group2', 'pvalue', 'cohens_d']])
    """
    # Validate input
    if score_key not in adata.obs.columns:
        log.warning(f"Score '{score_key}' not found in adata.obs")
        return pd.DataFrame()

    if groupby not in adata.obs.columns:
        log.warning(f"Groupby column '{groupby}' not found in adata.obs")
        return pd.DataFrame()

    # Handle "rest" comparison (one-vs-rest)
    if group2 == "rest":
        mask1 = adata.obs[groupby] == group1
        mask2 = ~mask1
        g2_label = "rest"
    else:
        # Validate both groups exist
        available_groups = adata.obs[groupby].unique()
        if group1 not in available_groups:
            log.warning(f"Group '{group1}' not found in {groupby}")
            return pd.DataFrame()
        if group2 not in available_groups:
            log.warning(f"Group '{group2}' not found in {groupby}")
            return pd.DataFrame()

        mask1 = adata.obs[groupby] == group1
        mask2 = adata.obs[groupby] == group2
        g2_label = group2

    # Extract data
    data1 = adata.obs.loc[mask1, score_key].dropna()
    data2 = adata.obs.loc[mask2, score_key].dropna()

    # Check sample sizes
    if len(data1) < 2 or len(data2) < 2:
        log.warning(
            f"Insufficient data for '{score_key}': "
            f"{group1} (n={len(data1)}) vs {g2_label} (n={len(data2)}). "
            f"Minimum 2 samples required per group."
        )
        return pd.DataFrame()

    # Perform statistical test
    try:
        if method == "wilcoxon":
            stat, pval = mannwhitneyu(data1, data2, alternative="two-sided")
            test_name = "Mann-Whitney U"
        elif method == "ttest":
            stat, pval = ttest_ind(data1, data2, equal_var=False)
            test_name = "Welch's t-test"
        else:
            raise ValueError(f"Unknown method: {method}. Use 'ttest' or 'wilcoxon'.")
    except Exception as e:
        log.warning(f"Statistical test failed for '{score_key}' ({group1} vs {g2_label}): {e}")
        return pd.DataFrame()

    # Calculate effect size
    effect_size = _cohens_d(data1.values, data2.values)

    # Calculate fold change (for log-transformed data, this is additive difference)
    mean_diff = float(data1.mean() - data2.mean())

    # Return results as single-row DataFrame
    return pd.DataFrame(
        [
            {
                "score": score_key,
                "group1": group1,
                "group2": g2_label,
                "n_group1": int(len(data1)),
                "n_group2": int(len(data2)),
                "mean_group1": float(data1.mean()),
                "mean_group2": float(data2.mean()),
                "std_group1": float(data1.std()),
                "std_group2": float(data2.std()),
                "mean_diff": mean_diff,
                "statistic": float(stat),
                "pvalue": float(pval),
                "cohens_d": float(effect_size) if effect_size is not None else np.nan,
                "method": test_name,
            }
        ]
    )


def batch_compare_scores(
    adata: AnnData,
    score_keys: List[str],
    groupby: str,
    group_pairs: Optional[List[Tuple[str, str]]] = None,
    method: Literal["ttest", "wilcoxon"] = "wilcoxon",
    adjust_pvalues: bool = True,
) -> pd.DataFrame:
    """
    Batch differential comparison for multiple scores and group pairs.

    Parameters
    ----------
    adata : AnnData
        Annotated data matrix
    score_keys : list of str
        List of score column names in adata.obs
    groupby : str
        Column name to group by
    group_pairs : list of tuples, optional
        List of (group1, group2) pairs to compare.
        If None, performs one-vs-rest for all groups.
        Use "rest" as group2 for explicit one-vs-rest.
    method : str
        Statistical test method ('ttest' or 'wilcoxon')
    adjust_pvalues : bool
        If True, apply FDR correction (requires statsmodels).
        If False, return uncorrected p-values.

    Returns:
    -------
    pd.DataFrame
        Combined results with columns: score, group1, group2, pvalue, cohens_d, etc.

    Examples:
    --------
    >>> # Compare all signatures between two conditions
    >>> results = batch_compare_scores(
    ...     adata,
    ...     score_keys=['Cytotoxicity_score', 'Exhausted_score', 'M1_score'],
    ...     groupby='tissue',
    ...     group_pairs=[('Tumor', 'Normal')],
    ...     method='wilcoxon'
    ... )
    >>>
    >>> # Filter significant results
    >>> sig = results[(results['pvalue'] < 0.01) & (results['cohens_d'].abs() > 0.5)]
    >>> print(sig[['score', 'pvalue', 'cohens_d']])
    """
    ns = _ensure_scoring_namespace(adata)

    # Validate score keys
    available_scores = [s for s in score_keys if s in adata.obs.columns]
    missing_scores = [s for s in score_keys if s not in adata.obs.columns]

    if missing_scores:
        log.warning(f"Missing score columns (skipped): {missing_scores}")

    if len(available_scores) == 0:
        log.warning("No valid score columns found. Returning empty DataFrame.")
        return pd.DataFrame()

    # Generate group pairs if not provided
    if group_pairs is None:
        groups = adata.obs[groupby].astype(str).unique()
        group_pairs = [(g, "rest") for g in groups]
        log.info(f"Auto-generated {len(group_pairs)} one-vs-rest comparisons")

    # Batch compare
    results = []
    total_comparisons = len(available_scores) * len(group_pairs)

    log.info(
        f"Running {total_comparisons} comparisons ({len(available_scores)} scores × {len(group_pairs)} pairs)..."
    )

    for score in available_scores:
        for g1, g2 in group_pairs:
            df = _calculate_group_stats(adata, score, groupby, g1, g2, method)
            if not df.empty:
                results.append(df)

    # Combine results
    if results:
        all_results = pd.concat(results, ignore_index=True)

        if adjust_pvalues:
            try:
                from statsmodels.stats.multitest import multipletests

                _, pvals_corrected, _, _ = multipletests(
                    all_results["pvalue"],
                    method="fdr_bh",
                )
                all_results["pvalue_adjusted"] = pvals_corrected
                all_results = all_results.sort_values("pvalue_adjusted")
                log.info("✅ Applied FDR correction (Benjamini-Hochberg)")

            except ImportError:
                log.warning(
                    "⚠️ statsmodels not installed. Skipping FDR correction. "
                    "Install with: pip install statsmodels"
                )
                all_results = all_results.sort_values("pvalue")
        else:
            all_results = all_results.sort_values("pvalue")

        # Save to namespace
        ns["batch_compare_results"] = sanitize_for_hdf5(
            {
                "data": all_results.to_dict(orient="records"),
                "n_comparisons": len(all_results),
                "method": method,
                "fdr_corrected": adjust_pvalues and "pvalue_adjusted" in all_results.columns,
            }
        )

        log.info(f"✅ Completed {len(all_results)} comparisons")
        return all_results
    else:
        log.warning("No valid comparisons produced.")
        return pd.DataFrame()
