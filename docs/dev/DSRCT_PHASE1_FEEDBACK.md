# DSRCT Phase 1 integration feedback

2026-11-18; bounded project integration, not an upgrade of scientific maturity.

## Reused capabilities

DSRCT Phase1 notebooks use editable scLucid from scrna-env for QC metrics/doublet diagnostics, normalization/HVG/integration, safe AnnData writing, joint malignant expression programs and frozen-basis projection. Clinical cohort definitions and review/selection records remain project-specific. Existing `scLucid.research` implements only its documented experimental task subset; it is not treated as the entire Phase1 runner. Existing unrelated uncommitted work was preserved.

## Implemented generic extension

`scLucid.tumor.programs_joint.project_malignant_programs` now supports keyword-only `allow_assay_mismatch=False` and `assay_transfer_reason=None`. A different assay is still rejected by default. Explicit transfer requires a nonempty rationale; species and measured-gene/basis-coverage guards remain strict. Settings record reference/query assay, the transfer flag and rationale, with exploratory cross-assay scope. No factorization, normalization, or inference claim changes. The API does not itself correct scRNA/snRNA measurement bias or prove transportability.

Four new behavioral tests cover default rejection, missing rationale, preserved numerical projection and frozen model bytes, and species/coverage protections. Before implementation the three opt-in tests failed on the missing API, as intended. After implementation, 34 focused projection/program tests passed, including official cNMF cases after installing cnmf 1.7.1 and palettable 3.3.3 with no existing core dependency upgrades. This was a focused `--no-cov` run, not a repository-wide coverage claim.

Tests: `tests/tumor/test_program_assay_transfer.py`, `test_programs_joint_meta.py`, `test_program_zero_variance.py`, `test_program_annotation_features.py`.

## Project adapters and boundaries

- Sparse selected-row ingestion of an immutable public Step0 archive is project input adaptation, not a replacement scLucid QC algorithm.
- Exact input/code/output bindings and human-selected stage receipts are project orchestration. The generic WorkflowCheckpoint is not silently redefined; the experimental ArtifactStore has a different current flat-table scope.
- Public Step0 metadata changed after a clinical review: check immutable capture/matrix identities before applying updated labels. Do not regenerate matrices merely to refresh clinical metadata.
- GR11 remains one paired RNA–ATAC patient. Query labels, frozen program projections and peak-count summaries need actual modality QC and biological assessment before interpretation.
- RCTD/cell2location deconvolution and fragment/TSS/FRiP QC remain separately gated capabilities, not established by marker scores or paired-barcode checks.
- Synthetic engineering checks do not establish DSRCT biological validity, independent validation, or clinical prediction.

No commit, push, release or external data upload was performed.

## Final project acceptance

The project adapters passed 51 scoped checks (15 orchestration, 12 QC/atlas, 24 downstream) and actual notebook-kernel review-boundary checks. Real public QC processed 90,921 called cells into an unapproved 47,403-cell candidate; subsequent execution reused it. No real joint model or clinical inference was run.

A project-side cached-rank adapter now adopts an existing official cNMF consensus spectrum into an N4 frozen reference, without rerunning factorization or modifying its parent. It currently uses version-bound private serialization helpers; a supported public cached-rank adoption API is a future package feedback item, not claimed as implemented here.

An independent review caught project summaries bypassing projected-cell minimums. Both export paths now preserve zero/insufficient coverage as NA, apply the per-specimen threshold, and export full patient eligibility. Clinical tests and partitioning consume those gated summaries. This was a project adapter correction; no new scLucid numerical source change was made after the focused package test run.
