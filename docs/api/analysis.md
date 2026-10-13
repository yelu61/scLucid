# Analysis API

This page is generated at build time with `mkdocstrings`. The Markdown source is
intentionally small; the rendered documentation below is pulled from the current
Python objects and docstrings.

The stable user entrypoint is `run_standard_analysis`. Lower-level modules are
included for clustering review, annotation, differential expression, proportion
analysis, and analysis review contracts.

## Workflow

::: scLucid.analysis.workflow
    options:
      show_root_heading: true

## Configuration

::: scLucid.analysis.config
    options:
      show_root_heading: true

## Clustering

::: scLucid.analysis.clustering
    options:
      show_root_heading: true

## Annotation

::: scLucid.analysis.annotation
    options:
      show_root_heading: true

## Differential expression and enrichment

Use these public APIs in notebooks instead of redefining large helper functions:

- `PseudobulkDEConfig` + `run_pseudobulk_de` for sample-level pseudobulk DEG.
- `EnrichmentConfig` + `run_enrichment` for ORA/GSEA-style pathway review.
- `visualize_markers`, `plot_grouped_marker_dotplot`, and
  `plot_categorized_gene_heatmap` for marker/program visualization.

::: scLucid.analysis.differential_expression
    options:
      show_root_heading: true

::: scLucid.analysis.differential_expression.enrichment
    options:
      show_root_heading: true

## Composition analysis

Use `ProportionConfig` + `analyze_celltype_proportion` for composition testing.
Use `summarize_composition_shift`, `plot_composition_shift_bubble`, and
`plot_composition_shift_effect` for LVA-style effect display. These plotting
helpers visualize existing sample-level results; they do not perform a new
statistical test.

::: scLucid.analysis.proportion
    options:
      show_root_heading: true

## Sample-level research features

The Q1 helpers are callable research prototypes with regression and non-tumor
technical-control evidence. Their independent tumor-cohort validation is pending;
see the [task catalog](../CLAIM_EVIDENCE_MAP.md) and
project example (`examples/02_key_api/q1_composition_state.py` in the repository).

The project's `# %%` sections bind their input observations and computed tables.
Reloading input or rebuilding features invalidates downstream effects and
sensitivity results; changed input/specification files require a reload. Final
execution records are written only after the current tables and figures have
been exported and checked. These are example-level lifecycle checks, not a new
statistical method or a generic execution engine.

- `build_population_features` preserves the complete sample × population grid,
  fixed population universe, denominator and state-coverage threshold. Absent
  populations have zero observed abundance and missing state; low state coverage
  does not remove an abundance observation.
- `compare_population_features` requires that complete table, including its
  persisted definitions after CSV export. It supports explicit two-condition
  Welch or paired-t comparisons and adjusts all finite tests in the call by BH.
  It does not fit covariate-adjusted or general longitudinal models.
- Both helpers require nonempty, real `score_keys`. For composition-only work,
  use `compute_celltype_proportion`, `composition_transform` and
  `compare_sample_scores` with an explicit sample-level design.
- `leave_one_unit_out_scores` reports sensitivity without selecting patients
  for removal. `compare_paired_changes` compares two observed visits across two
  groups; it does not establish causal treatment benefit.

::: scLucid.analysis.sample_features
    options:
      show_root_heading: true
