# scLucid Examples

This directory contains runnable scripts and project-style notebooks organized by
**analysis layer**. The examples are meant to demonstrate how the same scLucid
contracts can serve users with different levels of control.

The layers share analytical functions and matrix conventions. Workflow scripts
write module-level review summaries; the canonical notebooks preserve explicit
QC and annotation decisions and upstream stage identities. See
[`03_notebooks/README.md`](03_notebooks/README.md) for their handoff and rerun rules.

## Recommended Path Through the Examples

Install `scLucid[analysis,de]` for the canonical notebook defaults (or
`pip install -e ".[analysis,de]"` from the working checkout). Optional integration,
CNV and other backends have separate extras; see the
[installation guide](../docs/user/installation.md).

| User need | Start here | Why |
|---|---|---|
| Recommended first screen | `02_key_api/qc_preprocess_review.py` | Uses the four-action read-only review → explicit apply contract. |
| Compatibility pipeline | `01_workflow/basic_pipeline.py` | Preserves the previous QC → preprocessing → analysis entrypoint during migration. |
| Cell-by-cell project analysis | `03_notebooks/Step1-Data_preprosessing.ipynb` then Step2–4 | Inspect parameters and diagnostics, select results and resume from stage outputs. |
| Annotation review | `03_notebooks/Step2-Celltype_annotation.ipynb` | Inspect markers and annotation choices, with optional malignancy evidence. |

## 00_data_io/ — Input Preparation

For users who need to turn raw files into a scLucid-ready AnnData before running
any workflow.

| Script | Current role |
|---|---|
| `prepare_data.py` | Data I/O reference for 10x inputs and existing `.h5ad` objects. It is not the canonical workflow example and should not define package policy. |

## 01_workflow/ — One-Call Baselines

For **beginners and standard projects**. Load data, configure, run.

| Script | Current role |
|---|---|
| `basic_pipeline.py` | Compatibility minimal end-to-end example: QC → preprocess → cluster → annotate in one call. |
| `plugin_development.py` | Extension reference. It should not imply arbitrary registered plugins are executed by `run_custom_analysis()` unless the package implements that registry bridge. |

**When to use**: You have a standard dataset and want a reproducible first pass.
**Primary APIs**: `scl.run_pipeline()`, `scl.qc.run_standard_qc()`, `scl.pp.run_preprocessing()`, `scl.al.run_standard_analysis()`.

Workflow examples use the maintained light-dependency QC/preprocess path. R
bridges, ScDblFinder wrappers, CellBender/SoupX/DecontX, and project-level
ambient RNA correction are not part of these defaults.

## 02_key_api/ — Composable, Reviewable Steps

For **analysts who need control**. Inspect, tweak, or replace individual stages.

| Script | Current role |
|---|---|
| `qc_preprocess_review.py` | Canonical DecisionCard/QCPolicy/PreprocessPolicy/RunEvidence example. |
| `qc_step_by_step.py` | Manual QC teaching example. It should be paired with a manual review finalizer before being used as a project template. |
| `preprocess_step_by_step.py` | Manual preprocessing teaching example. It preserves full-gene `counts`/`normalized_full`, limits scaling to the temporary discovery matrix, and writes a review contract. |
| `intelligent_qc.py` | Read-only DecisionCard context-sensitivity example; candidate impacts are not a scalar quality score. |
| `intelligent_preprocess.py` | Read-only PreprocessPolicy example with optional explicit application and RunEvidence. |
| `annotation_workflow.py` | Curated annotation recipe for marker/enrichment evidence, manual mapping, module scoring, and composition plots. |
| `annotation_report.py` | Reviewer-facing annotation report export. |
| `qc_evaluation.py` | QC decision evaluation and benchmark-style reporting. |
| `q1_composition_state.py` | Explicit project specification → fixed population features → separate abundance/state effects, unit sensitivity, figures and source records. Supports sequential `# %%` execution. |
| `sample_research_tasks.py` | Synthetic demonstration of Q1, paired changes and Q2; its fixture-specific assertions are not a real-project template. |

**When to use**: You want to understand what each step does and adjust parameters.
**Primary policy APIs**: `scl.recommend_qc_policy()`, `scl.apply_qc_policy()`, `scl.recommend_preprocess_policy()`, `scl.apply_preprocess_policy()`.

The low-level teaching scripts additionally show maintained composable calls
such as `calculate_qc_metric()`, `filter_cells()`, `normalize_data()`, and
`find_hvgs()`, but they do not define product defaults.

Manual scripts should preserve the applied parameters and input/output
provenance. `finalize_manual_review_summary()` is available for scripts that
need a workflow-compatible module review; it is not a substitute for checking
that a notebook's saved upstream stage is still current.

Optional enhancements such as scran, Harmony, scVI/scANVI, BBKNN, SOLO, or
DoubletDetection should be enabled only when their dependencies and biological
rationale are explicit.

## 03_notebooks/ — Full Transparency

For **real exploratory projects** where every decision must be auditable.

Use the single canonical stepwise sequence:

| Notebook | What it shows |
|---|---|
| `Step1-Data_preprosessing.ipynb` | Input, QC review, full-gene counts and preprocessing; `Step1-sce_cleaned.h5ad` and `Step1-sce_preprocessed.h5ad`. |
| `Step2-Celltype_annotation.ipynb` | Clustering, marker evidence, annotation review and optional malignancy; `Step2-sce_annotated.h5ad`. |
| `Step3-Composition_Pseudobulk_DE.ipynb` | Sample-level composition, pseudobulk comparisons and optional enrichment. |
| `Step4-Optional_Advanced_Analyses.ipynb` | Selected program scores, candidate genes and supporting analyses. |

The former split audit series is archived under
`.archive/notebook_consolidation_20260921/`; it is not a second maintained path.

QC and preprocessing are `REVIEW` layers, not scientifically locked `CORE`
modules. Bounded Q1/Q2 prototypes and necessary repairs may proceed under the
[roadmap](../docs/roadmap/index.md), without passing or changing the full
scientific release gates. Doublet-heavy,
high-mitochondrial, stress-high, and low tumor-purity signals should first be
surfaced as review evidence, then acted on after project-specific manual
confirmation.

Downstream examples must keep inference levels explicit:

- cell-level marker discovery is for annotation and exploratory biology, not
  formal condition DE
- publication-grade condition DE should use `run_pseudobulk_de()` with
  biological samples as replicates
- when batch, donor, patient, or paired structure exists, use
  `method="linear_model_logcpm"` with `design_covariates` / `block_col`
- raw proportion `t-test` / `wilcoxon` outputs are legacy exploratory summaries;
  prefer CLR sample-level proportion tests or a compositional backend
- ambient RNA and empty-droplet checks in examples are diagnostics only unless a
  project explicitly registers an external correction result

**When to use**: You are doing research where every threshold, diagnostic, and
override must remain visible and reviewable.

## 04_publication_figures/ — Journal-Ready Figures

For **manuscript figure preparation**. Self-contained scripts that produce one
publication-quality PDF each, with TrueType-embedded fonts (`pdf.fonttype=42`) so
every label can be edited in Illustrator before submission.

| Script | Figure type |
|---|---|
| `01_umap_annotation.py` | UMAP scatter colored by cell type — Nature-themed. |
| `02_marker_heatmap.py` | Per-cell-type marker expression heatmap. |
| `03_volcano_de.py` | Differential expression volcano with top-hit labels. |
| `04_cnv_heatmap.py` | Chromosome-ordered CNV profile by cell group. |

## Scope Rules

Examples should stay:

- short, runnable, and scenario-based
- aligned with package defaults documented in `docs/`
- explicit about required inputs near the top of the file
- clear about whether they are canonical, teaching references, or legacy references

Examples should not become the only place where package policy is defined. If a
recommended workflow changes, update `docs/user/usage_layers.md`, then
keep examples consistent with it.

## Maintenance Checklist

Before treating an example as product-facing, verify that it:

- runs against an installed scLucid package without ad hoc `sys.path` edits
- has at least one lightweight smoke test or golden-path test
- writes or inspects the expected scLucid review contract
- does not imply unsupported plugin or registry behavior
- avoids project-specific heavy tools unless explicitly framed as optional
