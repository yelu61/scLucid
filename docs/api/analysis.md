# Analysis API

## Preaggregated sample counts

`run_pseudobulk_de_from_counts` accepts real specimen-by-gene raw sums and sample
metadata including `n_cells`, condition and biological unit. It uses the same
five explicit Q04 models as cell-input `run_pseudobulk_de`, retains actual coverage
and returns a table/design pair for Q04→Q07. See the
[input contract and example](research.md#pseudobulk-differential-expression-to-gene-set-interpretation).

::: scLucid.analysis.pseudobulk_counts
    options:
      show_root_heading: true

## Frozen binary prediction and independent evaluation

Q18 exposes three functions with no model fitting:

```python
from scLucid.analysis import (
    prepare_prediction_features,
    predict_frozen_logistic,
    evaluate_frozen_binary,
)

prepared = prepare_prediction_features(measurements, roster, **feature_parameters)
predicted = predict_frozen_logistic(prepared["predictors"], prepared["audit"], model)
evaluated = evaluate_frozen_binary(
    predicted["predictions"], predicted["model"], predicted["audit"], outcomes,
    evaluation_plan=evaluation_plan,
)
```

The exact roster has `unit_id,index_sample_id`; outcomes have `unit_id,outcome`
for that complete roster, with numeric 0/1 or missing values. Measurements contain
only declared identifier/feature columns and `eligible,n_cells`. All features
must have a fixed external definition and be known at the index specimen.
Missing specimens, features and outcomes remain explicit in coverage and
participant tables. Prediction does not receive outcomes.

The portable `frozen_logistic_v1` JSON records feature order, coefficients,
centers/scales, intercept, baseline incidence in [0,1], endpoint/window,
measurement identity and seven development roles with unit identifiers.
Known overlap with any evaluation-roster unit is rejected before exclusions;
unknown development provenance prevents independent evaluation. No feature
selection, imputation, threshold tuning or recalibration occurs.

Evaluation returns `metrics`, `thresholds`, `calibration`, `participants`,
`bootstrap` and `audit`. Model and baseline share the same matched patients;
the fixed plan specifies thresholds, bin edges, support and iid patient bootstrap.
ROC AUC, average precision, Brier, log loss and calibration summaries have
separate meanings and retain undefined values. Intervals condition on the frozen
model; no winning model or clinical validity is inferred.

See the [exact Q18 contract](research.md#frozen-binary-prediction-and-evaluation-q18)
and complete runnable `examples/02_key_api/research_prediction.py`. This branch
does not implement training, frozen-program transport, continuous or survival
prediction evaluation. Scientific validation remains `NOT_EVALUATED`.

::: scLucid.analysis.prediction
    options:
      show_root_heading: true

::: scLucid.analysis.prediction_evaluation
    options:
      show_root_heading: true

## Baseline patient-level outcome association

`prepare_outcome_cohort` and `analyze_outcomes` separate measurement selection
from fitting. The first consumes sample features and a clinical table with an
explicit index sample per unique patient. It returns cohort, selection, coverage
and audit records without pooling repeated visits. Missing populations/scores
remain missing. The second fits one prespecified numeric feature at a time with
the declared numeric and reference-coded categorical covariates.

Supported models are OLS with HC3 covariance, binary logistic regression and
static-baseline right-censored Cox PH with Efron/Breslow ties. Effects refer to
explicit positive increments; all 95% intervals use normal Wald inference.
Logistic separation and Cox monotone likelihood are checked using linear
feasibility over outcome margins and event-risk-set contrasts respectively;
nonconvergence, missing risk-set information and rank deficiency retain NA
inference with reasons. Cox risk-set checks currently build a dense contrast
matrix and are not optimized for very large clinical cohorts.

All declared features remain in the BH family, including failed fits. Per-feature
complete-case participation is reported separately from source sample selection.
See the [complete Q17 contract](research.md#patient-level-clinical-outcome-association-q17)
for exact required fields, timing declarations and the source-bound scheduler.
Direct functions return plain tables/audits; the research layer owns storage,
reuse, provenance and R/Q feedback. The legacy bulk clinical correlation helper
remains an exploratory unadjusted component; it does not implement this contract.

The statistical backend is documented by statsmodels:
[HC3 covariance](https://www.statsmodels.org/v0.14.6/generated/statsmodels.regression.linear_model.OLSResults.HC3_se.html),
[PHReg right-censored models](https://www.statsmodels.org/v0.14.6/generated/statsmodels.duration.hazard_regression.PHReg.html)
and [rank/convergence limitations](https://www.statsmodels.org/v0.14.6/pitfalls.html).
Separation and monotone likelihood are described by
[Albert and Anderson (1984)](https://doi.org/10.1093/biomet/71.1.1) and
[Heinze and Schemper (2001)](https://doi.org/10.1111/j.0006-341X.2001.00114.x).
No penalized fallback is applied. Timing, model assumptions, censoring and
outcome-free feature selection are not independently validated. Association
results do not establish prediction performance, causality or clinical utility;
scientific validation remains `NOT_EVALUATED`.

## Applying annotation evidence

`apply_final_annotation` returns the original AnnData;
`build_annotation_consensus` returns the supplied review table and updates
AnnData metadata. These mutation APIs require an owned AnnData rather than a
view, so updating labels does not silently materialize expression matrices.
Partial reviews remain supported: omitted clusters, empty
labels or absent review status yield `Unknown`/`needs_review`. Status values must
be actual booleans, not strings or 0/1. Duplicate or extra clusters, ambiguous
columns and malformed result namespaces fail before any update.

Reapplication clears omitted confidence/lineage/subtype/state fields for the
same output key and invalidates its stale consensus metadata; consensus refreshes
the requested lineage alias. Confidence must be real numeric values or missing;
complex and date/time values are rejected. Stored review-table fields must be
serializable scalar values. Explicit
`needs_review=False` retains the legacy `accepted` label as a caller declaration,
recorded as `DECLARED_NOT_INDEPENDENTLY_VERIFIED` and `NOT_EVALUATED`. For the
strict complete-review contract and source-bound scheduler handoff, use
`apply_annotation_review` and the research `identity_review` adapter.

## Proportion configuration profiles

`scLucid.analysis.config.ProportionConfig` owns the shared fields and validators.
`scLucid.analysis.ProportionConfig` and
`scLucid.analysis.proportion.config.ProportionConfig` expose the direct-analysis
subclass. Both now retain all reporting/ordering fields and can be supplied to
`AnalysisWorkflowConfig.proportion`. Existing defaults are preserved: the workflow
profile includes `alluvial` in its default plot list, while the direct profile
does not. Select `plot_types` explicitly when an identical plotting plan is needed.
This consolidation does not change the supported statistical designs.

This page is generated at build time with `mkdocstrings`. The Markdown source is
intentionally small; the rendered documentation below is pulled from the current
Python objects and docstrings.

The stable user entrypoint is `run_standard_analysis`. Lower-level modules are
included for clustering review, annotation, differential expression, proportion
analysis, and analysis review contracts.

## Workflow

### Experimental research orchestration

`scLucid.research.plan_research/run_research` provide versioned typed task graphs
and retain the original coupled Q03/Q06 pilot. `get_catalog()` exposes exact
supported adapters and remaining component-only routes; `InputRegistry`,
`ArtifactStore`, `read_task_output` and `revise_research` provide source lineage,
verified outputs and explicit feedback revisions. See the maintained
[research execution reference](research.md) for scope and examples.

### Evidence tables

`summarize_target_coverage` reports RNA coverage by sample/population with
missing genes and low-coverage groups retained. `overrepresentation_table`
performs offline ORA against an explicit measured background and preserves all
eligible terms and the declared multiplicity family. Both are available from
`scLucid.analysis`; the scheduler uses the same functions.

::: scLucid.analysis.evidence_tables
    options:
      show_root_heading: true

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

## Marker annotation evidence and review

`run_marker_annotation_evidence(..., method="auroc_detection")` adds a native,
optional marker AUROC/detection backend. Existing `method="overlap"` remains
available. Select an explicit unintegrated, nonnegative log1p expression source:
`layer="normalized_full", use_raw=False`, or `layer=None, use_raw=True` for a
verified full-gene raw snapshot. Without either argument, X is selected; it is
never replaced implicitly by raw. Numerical checks cannot prove normalization
or full-gene provenance. Backed/lazy matrices must be loaded explicitly.

```python
review = scl.al.run_annotation_evidence(
    adata, "cluster", methods=("marker_manager",),
    marker_config="project_markers.toml",
    marker_method="auroc_detection", hierarchical=True,
    layer="normalized_full", use_raw=False, sample_col="sample_id",
    marker_options={"min_overlap": 2, "min_marker_coverage": 0.5,
                    "min_detection": 0.1, "min_auc": 0.5,
                    "min_confidence": 0.5, "min_score_margin": 0.05},
)
```

Thresholds above are examples, not validated biological cutoffs. Single-marker
parent nodes need a consciously selected `min_overlap=1` or a richer marker
panel. The native score is `(aggregate(AUROC) + aggregate(pct_in)) / 2`, with
`marker_summary="max"` (default) or `"mean"`. Supporting markers must have
AUROC greater than `min_auc`, adequate detection, and positive detection-rate
difference. Missing markers count against coverage. Negative-marker conflicts,
insufficient support, exact ties and small winning margins prevent assignment.
The two maxima may come from different genes; inspect the per-gene table.
Expression difference is recorded as mean log1p difference, **not logFC**.

`method="auroc_consensus"` is an additional, experimental evidence scorer.
It averages `clip(2*AUROC-1, 0, 1) * pct_in` across the **expected** positive
signature, counting missing genes as zero. Negative evidence uses the same
mean and a bounded soft penalty (`negative_penalty`, default 0.25), rather than
the legacy any-hit veto. `min_support_fraction` (default 0.5) counts supporting
genes against the expected signature, alongside `min_overlap`, coverage,
absolute score and margin gates. Neither absolute score nor support eligibility
changes just because another candidate is removed. This reduces a known
forced-assignment mechanism; it is not a calibrated open-set detector.
`marker_summary` affects the diagnostic AUROC/detection columns only for this
method; its score always uses the signature mean. Scores are not probabilities.

The development-selected PBMC example uses `min_overlap=2`,
`min_marker_coverage=0.25`, `min_detection=0.1`, `min_auc=0.55`,
`min_confidence=0.25`, `min_support_fraction=0.4`, `min_score_margin=0.05`,
`negative_penalty=0.25`, and `marker_summary="mean"`. These are task-specific,
not universal biological cutoffs. The default public method remains `overlap`.
Step2's optional marker block demonstrates consensus but remains disabled until
explicitly enabled. Its candidate output still requires human review.
See the [development and independent validation report](../user/annotation_consensus_validation.md)
for improvements, losses in fine resolution, and protein-reference limitations.

The annotation namespace under `adata.uns['sclucid']['analysis']['annotation']`
retains `marker_annotation_evidence`, `*_marker_table`, `*_candidates`,
`*_sample_markers` and `*_params`. Optional sample tables retain comparisons
with no within-sample controls as missing AUROC rather than zero support.
A single-sample cluster is flagged by its composition metrics, never discarded.
Computation densifies at most one feature column, not the full expression matrix.

With `hierarchical=True`, the marker-manager identity tree determines the
candidate hierarchy. Each refinement is recomputed within its supported parent
population. Unsupported refinements retain the parent; a parent with only one
cluster has no within-parent comparator and cannot receive an automatic finer
label. Evidence is retained as `hierarchical_marker_evidence`, `*_stages`,
`*_marker_table`, `*_candidates`, `*_sample_markers`, and `*_params`.
State/program and tumor-evidence nodes are excluded from identity competition.
For an already reviewed parent annotation, the direct evidence function also
accepts `parent_key` plus an explicit `candidate_parents` mapping.

Optional `marker_options` keys `refinement_min_confidence` and
`refinement_min_score_margin` override only non-root stages; `None` inherits
the root threshold. Stage parameters and requested options are both retained.
The flat evidence API rejects non-None refinement overrides. Step2 filters
these options when hierarchy is disabled and exports requested/effective
configurations. Development experiments did not select relaxed refinement
thresholds because the gain in resolution increased out-of-panel errors.

All labels remain review candidates. `merge_annotation_evidence` preserves each
source score, rejects conflicting marker/reference candidates, and does not let
LLM self-confidence choose a biological label. LLM evidence and marker-derived
suggestions are not independent votes. Legacy `min_final_confidence` and
`prefer_llm_when_confident` arguments remain accepted but no longer authorize
cross-source score comparison. `annotation_confidence` is a retained source
score for compatibility, not a combined probability; `needs_review=True` is
preserved. The legacy workflow's summary may use NaN where no single source
score is appropriate. Apply final labels only after review.
Reference candidates are filtered separately by model score (default
`min_reference_confidence=0.5`) and cluster majority fraction (default
`min_reference_majority=0.6`). When no model score is available, the reference
score is its majority fraction. These configurable defaults are not calibrated
accuracy estimates; original predictions remain available for review.

`AnnotationConfig(expression_layer=..., use_raw=..., min_score_margin=...)`
forwards the same matrix and margin choices through the legacy annotation
workflow. `score_cell_types` now defaults to explicit X (`layer=None`) and
requires a requested layer/raw to exist. `annotate_clusters` accepts `layer`;
its positive-evidence and margin rules apply to every selection method. Only
scores belonging to the current marker manager compete. Exact ties yield
Unknown. Existing scaled-X callers must select a valid log-expression source.
`lineage_marker_config` selects the same local marker resource for scoring and
candidate assignment in the flat and hierarchical workflows. A missing explicit
file fails rather than loading the built-in registry. The default Scanpy scorer
requires at least three measured markers per scored type.

Standard-workflow marker discovery forwards `AnalysisWorkflowConfig.de.layer`
and `.de.use_raw` into `find_markers`; `marker_method` still chooses its method.
Select a valid log-expression layer or full-gene raw when X has been scaled.
Conflicting layer/raw selections and missing explicitly selected sources fail
before Scanpy writes a partial ranking result.

In `run_lineage_state_annotation`, subtype candidates require
`AnnotationConfig(subtype_parent_map={"CD4_T": "T", "B_memory": "B"})`,
`parent_lineage` metadata, or ancestry in the marker tree. An explicit mapping
excludes all unmapped candidates. A flat project marker file without parent
information can instead be scoped to one explicit `target_lineage`; it cannot
be reused indiscriminately across parents. Unresolved parent mappings retain
the coarse label and record `no_eligible_subtypes`.

The standard analysis workflow exposes the new backend through
`AnnotationConfig(evidence_marker_method="auroc_detection",
evidence_hierarchical=True, expression_layer="normalized_full",
evidence_marker_options={"min_marker_coverage": 0.5})`. These evidence options
are separate from the legacy `marker_method` used to assign its initial labels.
Explicit reference label/score columns must exist; missing model scores do not
fall back to majority fractions. Disabling the reference method also removes
that source from LLM context and consensus.

Step2 centralizes optional CellTypist/marker settings before the two evidence
cells, including expression layer and reference score/majority thresholds.
After changing input, clustering, local marker/model files or settings, rerun
CellTypist (also when disabled), marker evidence, manual mappings, and final
review/save in that order. Disabling or failing a rerun invalidates previous
review state. Candidate `final_label` remains a proposal; manual mappings alone
determine the saved identity labels, including explicit Unknown values.

The run directory contains candidate, gene, sample, hierarchy-stage and manual
decision CSVs, `annotation_evidence_config.json` (executed settings and source
checksums), and `annotation_review.json` (review note and evidence binding).
The final H5AD retains the evidence and review records. Stale evidence or labels
block saving/exporting; downstream loading verifies the saved binding. The
split branch preserves parent evidence separately and requires fresh subtype
review. Engineering tests exercise this full handoff on synthetic data.

### Method provenance and limits

This backend is an independent scLucid implementation inspired by marker
AUROC/detection evidence and recursive annotation in
[He et al., Nature 2024](https://doi.org/10.1038/s41586-024-08172-8).
It is not an exact reproduction of Snapseed: the paper describes a product,
whereas the [HNOCA-tools implementation](https://github.com/devsystemslab/HNOCA-tools/blob/main/src/hnoca/snapseed/auroc.py)
uses a weighted average; [Xu et al., Nature Genetics 2025](https://doi.org/10.1038/s41588-025-02182-6)
describes AUC/fold-change aggregation. scLucid's formula and rejection rules are
explicit above and recorded with the marker-definition hash. No Snapseed code,
JAX dependency, automatic model download, or external service is incorporated.
Synthetic correctness and serialization tests do not establish improved tumor
annotation accuracy. That requires independently reviewed labels and evaluation
across held-out patients, including unknown and rare populations.
