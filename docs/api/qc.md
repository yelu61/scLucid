# QC API

When `calculate_qc_metric` finds no matching mitochondrial features, it retains
the zero-valued percentage column for compatibility and records
`metrics.params.metric_availability["mt"] = False`. This is unavailable evidence,
not a measured zero mitochondrial fraction. The review/apply policy respects
that distinction and binds coverage changes to a fresh review. Existing external
MT measurements without an internal missing-coverage record remain usable.

This page is generated at build time with `mkdocstrings`. The Markdown source is
intentionally small; the rendered documentation below is pulled from the current
Python objects and docstrings.

The stable user entrypoints are the workflow functions and configuration
objects. Lower-level modules are included so reviewers can inspect the decision
engine, contamination scoring, doublet calling, and filtering contracts.

## Recommended Workflow Contract

For new analyses, use
`recommend_qc_policy(adata, context=context)` followed by an explicit
`apply_qc_policy(adata, review.policy)`. Recommendation is read-only and returns
a `DecisionCard`; execution returns `RunEvidence`. `run_qc()`,
`run_iterative_qc()`, and `run_standard_qc()` remain compatibility paths for one
minor release.

Calling `recommend_qc_policy(adata)` without context intentionally preserves the
legacy dictionary result during migration. Use
`save_run_evidence_h5ad(qc_result, path, card=review)` to retain the complete
card, policy and run in a verified sidecar bundle; see
[Planning And Run Review API](decision.md#qcpreprocess-evidence-persistence).

Marking has a single general entrypoint: `mark_low_quality_cell()` accepts fixed
thresholds, MAD ladders, and (via `MarkingConfig.adaptive_*`) batch-adaptive
thresholds. `mark_low_quality_cells_adaptive()` remains as a deprecated shim that
delegates to it. Read-only advisors such as `recommend_intelligent_qc()` live in
`scLucid.recommendation`; the `scLucid.qc` alias emits a `DeprecationWarning`.

The maintained QC path is:

1. calculate QC metrics and optional cell-cycle evidence;
2. recommend threshold policy from count/percentage metrics;
3. resolve threshold decisions and mark evidence columns;
4. standardize reviewer evidence columns such as `ambient_fraction`,
   `doublet_score`, `cell_probability`, and `empty_droplet_probability`;
5. build `qc_decision`, `qc_remove`, `qc_reason`, and `qc_confidence`;
6. call `filter_cells()` only after final evidence exists;
7. optionally run quick biology review on a temporary normalized/HVG/PCA/UMAP
   view for cluster-level QC, stress, ambient, and doublet review;
8. review `qc_review_summary.json`, `qc_review_summary.md`, and
   `qc_benchmark.md` when `save_dir` is set.

The benchmark and review summaries are evidence for human review, not proof that
the filtered object is biologically correct. Treat `status="fail"` as a stop
signal, `status="review_required"` as a manual-review signal, and `status="pass"`
as supporting evidence to archive with downstream preprocessing records.

Important review locations:

- `adata.uns["sclucid"]["qc"]["review_summary"]["data"]`
- `review_summary["qc_reviewer_table"]`
- `review_summary["ambient_evidence_summary"]`
- `review_summary["doublet_evidence_summary"]`
- `review_summary["post_annotation_qc_review"]`
- `review_summary["qc_benchmark_scorecard"]`
- `review_summary["decision_table"]`
- `review_summary["benchmark_summary"]["assessment"]`
- `review_summary["evidence_bundle"]`

## Workflow

::: scLucid.qc.workflow
    options:
      show_root_heading: true

## Artifact Contract

::: scLucid.qc.artifacts
    options:
      show_root_heading: true

## Configuration

::: scLucid.qc.config
    options:
      show_root_heading: true

## Policy And Decisions

::: scLucid.qc.policy.reviewer
    options:
      show_root_heading: true

::: scLucid.qc.policy.thresholds
    options:
      show_root_heading: true

::: scLucid.qc.policy.decisions
    options:
      show_root_heading: true

::: scLucid.qc.policy.benchmark
    options:
      show_root_heading: true

## Metrics And Filtering

::: scLucid.qc.metrics
    options:
      show_root_heading: true

::: scLucid.qc.filtering
    options:
      show_root_heading: true

## Contamination

::: scLucid.qc.ambient
    options:
      show_root_heading: true
