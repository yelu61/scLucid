# scLucid Stepwise Notebooks

This directory contains the maintained cell-by-cell project templates. Parameters,
diagnostic plots and scientific choices stay visible; reusable calculations,
input checks and stage handoffs use package functions. These templates are not
evidence that every optional branch or biological use has been validated.

The intended split in this repository is:

- `docs/`: stable explanations, API reference, recommended defaults, and layer policy
- `examples/01_workflow/`: one-call or stage-level workflow scripts
- `examples/02_key_api/`: composable stage-level scripts and teaching references
- `examples/03_notebooks/`: full analysis narratives with richer intermediate review

For a publication-oriented package, notebooks should be used to show:

- real-data or project-style analyses
- full QC → preprocess → analysis flows
- reviewer-facing outputs and interpretation checkpoints
- longer result narratives that would be too verbose for `docs/` or short examples
- module maturity checks, compact audit summaries, and step-level evidence when a notebook implements a benchmark-grade module path

## Canonical Stepwise Chain

This directory holds the single canonical stepwise analysis chain (merged
2026-09-21 from the former root templates and the Step1A/Step1B audit
series, which are archived under `.archive/notebook_consolidation_20260921/`):

1. `Step1-Data_preprosessing.ipynb`
2. `Step2-Celltype_annotation.ipynb`
3. `Step3-Composition_Pseudobulk_DE.ipynb`
4. `Step4-Optional_Advanced_Analyses.ipynb`

All four read the project-level `sample_manifest.csv` (one row per sample:
`sample_id, experimental_unit, condition, batch, capture_id, matrix_path`).
Copy the chain into a project root, prepare the manifest, and work cell by
cell: change parameters, rerun the current cell, inspect the output.

## Decisions And Stage Handoffs

The canonical notebooks retain QC and annotation review records, applied
parameters, sample metadata and upstream stage identities. A saved file must
match the upstream decisions used to produce it before a later stage consumes
it. A missing or stale record calls for review or rebuilding that stage; it must
not be filled with an invented approval.

`scLucid.utils.finalize_manual_review_summary()` remains available when a custom
script needs a workflow-compatible module summary. The canonical chain does not
require an additional copy of every decision in that format. A complete summary
does not by itself establish that a saved result is current or scientifically valid.

## Step Boundaries

Step1 contains separate input/QC and preprocessing sections. Rerunning QC starts
from the unfiltered QC input; rerunning preprocessing starts from the selected
cleaned counts. Inspect and save a new stage result before continuing downstream.
CellBender/SoupX/DecontX and other ambient correction tools remain explicit
upstream or project-specific extensions. Optional doublet and integration
backends require their own environment and justification.

Changing QC decisions requires rebuilding preprocessing and its descendants.
Changing the selected representation requires rebuilding its graph and reviewing
the resulting annotation. Plot styling alone does not change an analytical stage.
The notebooks retain visible review pauses and are not unattended one-click runs.

Step3 and Step4 also recheck the current saved annotation before final export.
Their output design records describe the parameters actually executed. Changing
design/scoring parameters requires rerunning the corresponding parameter cell
and downstream calculations; this starts a new result directory and preserves
earlier outputs. Changing only reporting thresholds requires rerunning the
dependent reporting/enrichment cells before export.

After restarting a kernel, run the imports, project setup and parameter cells,
then resume at the relevant saved boundary:

| Change or resume point | Start from | Continue through |
| --- | --- | --- |
| QC thresholds or filtering criteria | QC marking, which reloads `Step1-qc_input.h5ad` | Filtering, QC review and cleaned-counts save |
| Input matrices, QC metrics or doublet settings | Input loading and QC metrics | Doublet stage, QC marking and review |
| HVG, PCs, regression, integration or neighbors | Preprocessing load of `Step1-sce_cleaned.h5ad` | Normalization, feature selection, graph and preprocessing save |
| Cell annotation | Step2 load of the current preprocessing result | Annotation review and save |

The template starts with integration disabled and the Python Scrublet doublet
backend selected. These are editable starting choices, not evidence of a best
method for a particular tumor dataset. The R scDblFinder option remains explicit.
`REMOVE_PREDICTED_DOUBLETS` separately controls whether detected flags participate
in filtering. Set it to `False` for a justified diagnostic-only run; record why
flagged cells remain and review sensitivity. Missing mitochondrial features
likewise mean that MT quality is unmeasured, not that the cells have low MT RNA.
Review records created before counts/source binding must be reviewed again; the
notebooks do not silently upgrade them or delete the old saved results.

Tumor purity, malignancy evidence, CNV interpretation, stress-state biology, and
doublet-heavy cluster interpretation belong in Step2 and the analysis/tumor
modules, where they can be reviewed with annotation and biological context.
Step2 should treat these signals as review evidence first; automatic deletion
belongs only after project-specific manual confirmation.

## Recommended Maintenance Rules

- keep notebooks narrative and result-oriented
- keep package policy and recommended defaults in `docs/`, not only in notebooks
- keep short runnable scripts in `examples/01_workflow/` and `examples/02_key_api/`
- use real or representative datasets, and make expected inputs explicit near the top of each notebook
- retain the selected parameters, review decisions and upstream identities at stage handoffs
- validate the canonical files with `scripts/smoke_standard_notebooks.py`; synthetic smoke checks do not replace real-project or optional-backend acceptance
- mark legacy notebooks as references when they are retained for comparison
- do not let notebook-local helpers drift into de facto package APIs without moving them into `src/scLucid/`
