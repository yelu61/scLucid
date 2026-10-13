"""Independent notebook steps for the 2026-08-31 API patch.

Import this example and call only the step needed for your current stage.
Nothing runs or reads data on import. Inputs and output locations are supplied
by the caller; the functions do not choose a biological comparison design.
See docs/notebook_unification_20260831.md for compatibility and inference limits.
"""

from pathlib import Path

import numpy as np
import pandas as pd
from anndata import AnnData

import scLucid as scl


# %% Doublet detection: independent capture IDs and raw UMI counts.
def strict_doublet_calls(adata, *, expected_doublet_rate):
    """Return a copy with completed algorithm calls; incomplete captures raise."""
    work = adata.copy()
    work.X = work.layers["counts"].copy()
    config = scl.qc.DoubletConfig(
        method="scrublet",
        detection_group_key="library_id",
        on_algorithm_failure="raise",
        expected_doublet_rate=expected_doublet_rate,
        use_heuristics=False,
        final_label_strategy="algorithm_label",
        plot_summary=False,
        plot_bar=False,
        plot_scatter=False,
        plot_upset=False,
        export_stats=False,
        show_plots=False,
    )
    return scl.qc.predict_doublets(work, config, sample_key="library_id")


# %% Scale a temporary feature subset; preserve full-gene expression and counts.
def scale_discovery_features(adata, feature_mask):
    """Return a scaled discovery object, without changing the original AnnData."""
    discovery = adata[:, feature_mask].copy()
    discovery.X = discovery.layers["normalized_full"].copy()
    config = scl.pp.ScalingConfig(max_value=10, regress_in_scale=False)
    return scl.pp.scale_data(
        discovery, config=config, max_value=8, plot=False, report=False
    )  # max_value=8 overrides the config; covariates are not regressed implicitly.


# %% Program scores: observed sample × state, followed by independent-unit tests.
def score_and_compare_states(adata, modules, *, min_cells=20):
    """One library per mouse per condition; the contrast is treated - control."""
    scored, tables = scl.al.run_module_scoring_workflow(
        adata,
        modules,
        groupby="state",
        sample_col="sample_id",
        condition_col="condition",
        layer="normalized_full",
        use_raw=False,
        min_genes_required=2,
        random_state=42,
        copy=True,
    )
    score_keys = tables["module_summary"].loc[tables["module_summary"].scored, "score_col"].tolist()
    if not score_keys:
        raise ValueError("No modules were scored; inspect module_summary before inference.")
    metadata = scored.obs[["sample_id", "mouse_id"]].drop_duplicates()
    coverage = (
        scored.obs.groupby(["sample_id", "state"], observed=True)
        .size()
        .rename("n_cells")
        .reset_index()
    )
    sample_state = (
        tables["sample_group_scores"]
        .merge(metadata, on="sample_id", validate="many_to_one")
        .merge(coverage, on=["sample_id", "state"], validate="one_to_one")
    )
    # Preserve low-coverage identities, but exclude their values from inference.
    sample_state.loc[sample_state.n_cells.lt(min_cells), score_keys] = np.nan
    tables["sample_group_scores"] = sample_state
    tables["condition_group_scores"] = (
        sample_state.groupby(["condition", "state"], observed=True)[score_keys].mean().reset_index()
    )
    comparisons = scl.al.compare_sample_scores(
        sample_state,
        score_keys=score_keys,
        sample_col="sample_id",
        condition_col="condition",
        experimental_unit_col="mouse_id",
        groupby="state",
        contrasts=[("control", "treated")],
        method="welch",
        min_samples_per_condition=2,
    )
    # For matched conditions instead: method="paired_t", pairing_col="mouse_id".
    # q_value covers all scores × states × contrasts in this call only.
    return scored, tables, comparisons


# %% Relative cell-type composition: each sample contributes equal weight.
def compare_proportions(adata, out_dir=None):
    """Require exactly control/treated and independent mice in each condition."""
    config = scl.al.ProportionConfig(
        celltype_col="cell_type",
        sample_col="sample_id",
        condition_col="condition",
        experimental_unit_col="mouse_id",
        contrast=("control", "treated"),
        auto_configure=False,
        test_method="clr-t-test",
        min_samples_per_condition=2,
        plot_types=["alluvial"],
        out_dir=str(out_dir) if out_dir is not None else None,
        export_data=out_dir is not None,
    )
    return scl.al.celltype_proportion_analysis(adata, config)


# %% One DE partition: strict ORA background, full GSEA ranking and full exports.
def strict_enrichment(de, gmt_path, out_dir):
    """DE uses unique names, scores, logfoldchanges, pvals and pvals_adj columns."""
    gmt_path, out_dir = Path(gmt_path), Path(out_dir)
    if not gmt_path.is_file():
        raise FileNotFoundError(gmt_path)
    if de.empty or not de.names.is_unique:
        raise ValueError("Supply a nonempty DE partition with unique gene names.")
    for key in ("group", "contrast"):
        if key in de and (de[key].isna().any() or de[key].nunique() != 1):
            raise ValueError(f"Supply exactly one nonmissing {key}.")
    tested = np.isfinite(pd.to_numeric(de.pvals, errors="raise"))
    background = de.loc[tested, "names"].astype(str).tolist()
    # Keep the DE table intact: independent filtering can leave pvals_adj missing.
    holder = AnnData(var=pd.DataFrame(index=de.names.astype(str)))
    holder.uns["sclucid"] = {"analysis": {"de": {"pseudobulk_de": de.copy()}}}
    config = scl.al.EnrichmentConfig(
        de_key="pseudobulk_de",
        key_added="program_enrichment",
        method="both",
        mode="offline",
        organism="mouse",
        custom_gene_sets=str(gmt_path),
        strict_mode=True,
        background=background,
        ora_selection="de_threshold",
        max_padj=0.05,
        min_abs_log2fc=1,
        ora_direction="both",
        min_genes_for_ora=10,
        rank_col_gsea="scores",
        prefer_score_for_enrichment=True,
        gsea_permutations=1000,
        gsea_min_size=15,
        gsea_max_size=500,
        gsea_seed=42,
        gsea_processes=1,
        cutoff_pval=None,
        save_dir=str(out_dir),
    )
    results = scl.al.run_enrichment(holder, config=config)
    rank = pd.to_numeric(de.set_index("names").scores, errors="raise")
    rank = rank[np.isfinite(rank)].sort_values(ascending=False, kind="mergesort")
    out_dir.mkdir(parents=True, exist_ok=True)
    rank.rename_axis("gene").rename("scores").to_csv(out_dir / "rank.csv")
    pd.DataFrame({"gene": background}).to_csv(out_dir / "background.csv", index=False)
    audit = holder.uns["sclucid"]["analysis"]["de"]["program_enrichment"]
    return results, rank, audit
