# Examples

The `examples/` directory contains short runnable scripts. These scripts
are templates, not the authoritative source of package policy. The
recommended defaults are defined in `quickstart` and `best_practices`.

## Current Example Set

`examples/00_data_io/prepare_data.py`

Data I/O reference for loading 10x-style inputs, attaching metadata, and
ensuring `adata.layers["counts"]` is present before a workflow starts.

`examples/01_workflow/basic_pipeline.py`

Minimal end-to-end QC -\> preprocessing -\> clustering -\> annotation
flow.

`examples/01_workflow/plugin_development.py`

Minimal plugin extension example for users who need custom steps.

`examples/02_key_api/qc_step_by_step.py`

Composable QC path: metrics, recommendations, doublets, marking,
filtering, and report export.

`examples/02_key_api/preprocess_step_by_step.py`

Composable preprocessing path:

- standard default path
- intelligent preprocessing with review summary
- manual step-by-step path

`examples/02_key_api/intelligent_qc.py`

Focused demonstration of data-driven QC recommendation concepts.

`examples/02_key_api/intelligent_preprocess.py`

Focused demonstration of recommendation generation and review summary
usage.

`examples/02_key_api/annotation_report.py`

Export reviewer-facing annotation reports and sidecars.

`examples/02_key_api/annotation_workflow.py`

Show how to replace long notebook cells with reusable API calls for
marker review, manual mapping, scoring, and composition plots.

`examples/02_key_api/q1_composition_state.py`

Q1 project entrypoint with sequential `# %%` sections. Supply an explicit study
specification, reviewed H5AD input and precomputed state scores. It exports
separate abundance/state effects, coverage, unit sensitivity, figures and source
records; it has no synthetic fallback. See the [Q1 catalog](../CLAIM_EVIDENCE_MAP.md)
for supported comparisons and evidence limits. For composition alone, use the
existing proportion/comparison APIs without adding a dummy state score.

`examples/02_key_api/sample_research_tasks.py`

Synthetic demonstration of sample summaries, two-visit changes and Q2
co-variation. Its fixture assertions are not a real-project template or
independent biological validation.

`examples/03_notebooks/`

The canonical stepwise analysis chain: one maintained sequence
with explicit per-cell parameter review. The product-facing sequence is:

- `Step1-Data_preprosessing.ipynb` - manifest-driven input, QC metrics,
  threshold recommendation and explicit approval, doublets, hash-bound
  QC review, normalization, HVG, optional integration; writes
  `Step1-sce_cleaned.h5ad` and `Step1-sce_preprocessed.h5ad`
- `Step2-Celltype_annotation.ipynb` - clustering, marker review,
  annotation mapping with explicit Unknown labels
- `Step3-Composition_Pseudobulk_DE.ipynb` - sample-level composition,
  proportion analysis, pseudobulk differential expression, optional
  enrichment
- `Step4-Optional_Advanced_Analyses.ipynb` - module scoring, candidate
  gene review, optional CNV analysis

The earlier split audit series (`Step1A/Step1B` and companions) is
archived in Git history under `.archive/notebook_consolidation_20260921/` (pre-`sprint-r04-baseline`); its
scientifically necessary content (QC reporting, cell-cycle evidence,
integration diagnostics, handoff validation) was merged into the
canonical chain above.

`scripts/run_pbmc_golden_path.py`

Maintained real-data acceptance script. This is longer than an example
because it writes a manifest, figures, review artifacts, and final
`.h5ad`.

## Layer Mapping

Use these files to demonstrate the three-layer product design:

- Workflow layer: `examples/01_workflow/basic_pipeline.py`
- Simple API layer: `examples/02_key_api/qc_step_by_step.py` and
  `examples/02_key_api/preprocess_step_by_step.py`. For the
  QC/preprocess benchmark path, use
  `examples/02_key_api/qc_preprocess_review.py`.
- Notebook layer:
  `examples/03_notebooks/Step1-Data_preprosessing.ipynb`,
  `examples/03_notebooks/Step2-Celltype_annotation.ipynb`,
  `examples/03_notebooks/Step3-Composition_Pseudobulk_DE.ipynb`,
  `examples/03_notebooks/Step4-Optional_Advanced_Analyses.ipynb`,
  and `scripts/run_pbmc_golden_path.py`

## How To Maintain Examples

- each example should remain runnable as a standalone script
- each example should demonstrate one supported usage pattern clearly
- examples should link back to the recommended path, not redefine it
- if an example demonstrates an advanced or experimental route, say so
  explicitly
- downstream examples must label cell-level marker discovery as
  exploratory and use `run_pseudobulk_de` for formal condition DE
- raw-proportion `t-test` / `wilcoxon` examples should be framed as
  legacy exploratory summaries; prefer CLR sample-level proportion tests
- ambient RNA and empty-droplet examples are diagnostics unless an
  external correction result is explicitly registered
