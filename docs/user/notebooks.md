# Notebooks

Project notebooks are intentionally kept outside the documentation
source tree. In the current repository layout they live under
`examples/03_notebooks/`.

## Why Notebooks Are Separate

Notebooks serve a different purpose from docs and examples:

- **docs** explain the supported package interface
- **examples** provide short runnable scripts
- **notebooks** show complete analysis stories, often with real data,
  richer plots, intermediate reasoning, and reviewer-facing outputs

For a package that is being prepared for publication, this separation
helps keep the stable documentation concise while still preserving full
analysis narratives.

## Recommended Notebook Scope

Use notebooks for:

- real-data walkthroughs
- manuscript-style analysis flows
- detailed parameter exploration
- outputs that are valuable to inspect but too long for docs or examples

Do not use notebooks as the only place where the recommended package
path is defined. That guidance should remain in `quickstart` and
`best_practices`.

## Current Notebook Directory

`examples/03_notebooks/` holds the single canonical stepwise analysis
chain. Each notebook is designed for "change parameters -> rerun the
current cell -> inspect the result" use and reads the project-level
`sample_manifest.csv`:

- `Step1-Data_preprosessing.ipynb` - manifest-driven input and raw-count
  validation, QC metrics and threshold recommendation, per-capture
  doublet detection, explicit threshold approval with a hash-bound QC
  review record, filtering with sample/group retention audit and QC
  report export, then normalization, HVG selection, scaling/PCA,
  optional integration with risk diagnostics, and a validated handoff
  contract. Writes `data/processed/Step1-sce_cleaned.h5ad` and
  `data/processed/Step1-sce_preprocessed.h5ad`.
- `Step2-Celltype_annotation.ipynb` - clustering, marker review,
  annotation mapping with explicit Unknown labels.
- `Step3-Composition_Pseudobulk_DE.ipynb` - composition, proportion,
  pseudobulk differential expression, optional enrichment.
- `Step4-Optional_Advanced_Analyses.ipynb` - module scoring, candidate
  gene review, optional CNV analysis.

The maintained notebook instructions (`examples/03_notebooks/README.md` in the repository)
define saved boundaries, kernel-restart steps and which downstream stages must
be rebuilt after parameter changes. Counts and review/source identities are
checked at handoffs; old records without the required binding need fresh review.
Integration starts disabled, and Scrublet is the editable doublet default.
Synthetic smoke checks cover execution behavior; real-project acceptance and
optional-backend validation remain separate. The notebook workflow retains
visible parameters and scientific review pauses.

The previous split audit series (`Step1A-QC_Audit.ipynb`,
`Step1B-Preprocessing_Audit.ipynb`, and companions) is archived in Git history under
`.archive/notebook_consolidation_20260921/` (pre-`sprint-r04-baseline`). Its benchmark-grade
elements that are scientifically necessary for every project (QC
reporting, retention audit, cell-cycle evidence, integration risk
diagnostics, handoff validation) were merged into the canonical chain;
project-specific audit extras should live in project notebooks, not in
the package template.

If these notebooks evolve into a publication-facing tutorial set, keep
them in `examples/03_notebooks/` and maintain this README-style scope
note.
