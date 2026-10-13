# Notebook API patch: 2026-08-31

This additive patch supports explicit, auditable notebook steps. It does not
choose a biological design or rerun existing notebooks. At that checkpoint,
callable examples were in `examples/02_simple_api/notebook_unification.py`
(historical repository path); importing that file did not run an analysis.

## Data and inference boundaries

- Keep raw UMI counts in `layers["counts"]` and the full expression space in
  `layers["normalized_full"]`. Score programs on log-normalized full-gene data;
  scale only a separate discovery-feature object used for PCA/embedding.
- `sample_id` denotes the sampled library; `mouse_id` denotes the independent
  biological unit. `library_id` identifies an independent capture for doublet
  detection. These are different concepts even when their values coincide.
- Cell-level scores are descriptive. Treatment comparisons use one row per
  independent sample and cell type/state. Do not count cells, multiple captures,
  or left/right samples from one mouse as independent replicates.
- Paired effects, interaction models, side-specific estimands and cross-omics
  matching remain the caller's design responsibility. This patch adds no
  project-specific model API.

## Doublet failures are explicit

```python
cfg = scl.qc.DoubletConfig(
    method="scrublet", on_algorithm_failure="raise",
    use_heuristics=False, final_label_strategy="algorithm_label",
)
scl.qc.predict_doublets(counts_adata, cfg, sample_key="library_id")
```

Supply raw counts in `.X` to this example. Any requested capture with fewer than
50 cells, a backend failure, incomplete output or invalid scores raises before
final calls are merged. Other backend-specific data requirements still apply.
The audit remains available after a strict failure at
`uns["sclucid"]["qc"]["doublet_params"]["algorithm_runs"]`.

Inspect `obs["doublet_algorithm_status"]` and `obs["doublet_call_valid"]`.
A placeholder `predicted_doublet=False` is not evidence of a valid singlet call.
An explicit `run_algorithm=False` is recorded as `disabled`, not a failed
requested run; a valid heuristic-only workflow is still supported.

**Compatibility:** `on_algorithm_failure="warn"` remains the default. It
continues execution but marks incomplete algorithm calls for review. Previously
stored calls are invalidated before a new run, preventing stale success flags.

## Scaling keyword overrides work

```python
cfg = scl.pp.ScalingConfig(max_value=10, regress_in_scale=False)
scl.pp.scale_data(discovery, config=cfg, max_value=8, plot=False, report=False)
```

Known keyword arguments now override either default or supplied configuration;
the supplied config is not mutated. Unknown keys are warned about and ignored.
Covariate names alone do not enable regression: `regress_in_scale=True` is
required. Scaling still changes `.X` in place and, by default, writes
`layers["scaled"]`. This is not a full-gene expression source for gene scoring
or a count source for differential expression.

## Score cells, aggregate samples, compare independent units

`scl.al.run_module_scoring_workflow(..., groupby="state", sample_col="sample_id",
condition_col="condition", layer="normalized_full", use_raw=False)` now adds:

- `sample_group_scores`: observed sample × state means, with condition metadata.
- `condition_group_scores`: the equal-sample mean of those sample × state means.

The existing `group_mean_scores`, `sample_mean_scores` and
`condition_mean_scores` remain unchanged for compatibility. In particular, the
last of these is a pooled-cell summary, not the equal-sample inferential input.
Absent sample/state combinations are not fabricated or filled with zero.

```python
comparison = scl.al.compare_sample_scores(
    sample_state_table, score_keys=["inflammation_score"],
    sample_col="sample_id", condition_col="condition", groupby="state",
    experimental_unit_col="mouse_id", contrasts=[("control", "treated")],
    method="welch", min_samples_per_condition=2,
)
```

Add consistent mouse metadata and apply declared sample/state coverage rules
before comparison, as shown in the example. `difference` and its 95% t interval
are **treated − control**. Reversing the contrast reverses the effect and interval
while preserving the two-sided p-value. `q_value` adjusts all finite p-values
across scores, states and contrasts **in this one call**; record that testing
family. Separate calls do not share a correction family automatically.

For matched conditions, use `method="paired_t", pairing_col="mouse_id"`.
Complete pairs are matched by identifier; unmatched and nonfinite observations
are counted. Duplicate sample/state rows, repeated units within a condition,
inconsistent metadata and unmodelled pairing are rejected. Insufficient samples
or degenerate variance retain explicit `status`/`reason` rows with missing
inference fields. There is no automatic cell-level fallback. Two units per arm
meet the computational minimum but provide limited precision and power.

## Explicit proportion directions and equal-sample plots

```python
cfg = scl.al.ProportionConfig(
    celltype_col="cell_type", sample_col="sample_id", condition_col="condition",
    experimental_unit_col="mouse_id", contrast=("control", "treated"),
    test_method="clr-t-test", auto_configure=False, plot_types=["alluvial"],
)
proportions, statistics = scl.al.celltype_proportion_analysis(adata, cfg)
```

Both public `ProportionConfig` import paths accept `(reference, test)`.
The contrast must match the two observed conditions; a third condition is not
silently discarded. Signed results use test − reference, including CLR OLS
with the declared categorical reference. `auto_configure=False` preserves the
selected method. Alluvial plots use the mean of sample proportions within each
condition, giving each sampled unit equal weight rather than pooling its cells.

**Compatibility:** omitted contrasts preserve observed-order behavior and are
labelled `contrast_source="observed_order"`. Use explicit contrasts for new
notebooks. `auto_configure=True` remains the default. CLR effects describe
relative composition, not absolute cell abundance; sample metadata must first
establish that samples are valid independent units or explicitly paired.

## Strict ORA and complete GSEA results

```python
cfg = scl.al.EnrichmentConfig(
    de_key="pseudobulk_de", method="both", mode="offline", organism="mouse",
    custom_gene_sets="references/mouse_symbols.gmt",
    background=tested_gene_names, strict_mode=True,
    ora_selection="de_threshold", max_padj=0.05, min_abs_log2fc=1,
    ora_direction="both", min_genes_for_ora=10,
    rank_col_gsea="scores", prefer_score_for_enrichment=True,
    gsea_permutations=1000, gsea_seed=42, gsea_processes=1,
    cutoff_pval=None, key_added="program_enrichment",
)
results = scl.al.run_enrichment(adata, config=cfg)
```

Verify the local GMT exists before calling. Strict ORA requires a nonempty,
unique **list of tested gene names**; the list itself, not its length, is passed
to GSEApy. Selected genes outside the universe raise. A practical pseudobulk
universe is genes with finite raw `pvals`; preserve existing DESeq2/BH
`pvals_adj`, including independent-filtering NaNs. Threshold selection uses
`pvals_adj < max_padj` and strict signed effect thresholds. Up and down are tested
separately; each direction with fewer than `min_genes_for_ora` genes is skipped
with its selected-gene audit. Backend errors raise under `strict_mode=True`.

GSEA ranking is independent of ORA selection: use every finite Wald `scores`,
including nonsignificant genes and genes with missing adjusted p-values. The
library sorts once in descending order with stable `mergesort`, retaining input
order for tied scores, then passes `ascending=None` to GSEApy. Its standard
weight is 1, and the default overlapping-set bounds remain 15–500. Record the
actual input ranking and GMT version/hash when reconstructing running-score
plots; do not jitter tied scores. Duplicate gene names retain the first row in
the library for compatibility; new notebook inputs should be unique.

The return structure stays `{partition: {"ora": DataFrame, "gsea": DataFrame}}`.
Partitions retain separate group × contrast results. At
`uns["sclucid"]["analysis"]["de"]["program_enrichment"]`, `results_all` always
holds every returned backend row, including q=1 and NaN, alongside `results`,
`params`, `background_genes` and `selection_audit`. `cutoff_pval=None` returns
these full tables too; the default 0.05 display filter is unchanged. Native
exports add `*_enrichment_all.csv` without replacing legacy filenames. ORA
backend tables contain terms with query overlap, not invented zero-overlap rows.

**Compatibility:** `ora_selection="top_n"`, `ora_direction="up"` and
`strict_mode=False` remain defaults. GSEA no longer reorders tied scores
arbitrarily, so tied-rank results can differ from older runs. Neither this patch
nor these examples recompute upstream DE adjusted p-values or define correction
families across separate notebook calls.

## Validation scope

Synthetic regression tests cover capture failures and h5ad audits, scaling
overrides, sample-score aggregation/paired tests, shuffled and reversed
contrasts, exact ORA background probabilities, full result round trips and
offline GSEA rankings/ES. They do not certify a dataset's biological design,
annotation or upstream preprocessing. Existing notebook outputs are historical
until the user explicitly reruns the revised source.
