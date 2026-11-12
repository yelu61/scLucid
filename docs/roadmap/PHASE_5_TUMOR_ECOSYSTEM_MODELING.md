# Phase 5: Tumor Ecosystem Relationships

**Updated**: 2026-10-14 (malignant-program handoff design linked; no new Q2 run).
**Role**: Q2 prototype in M2 and independent evaluation in M3; use the
[Roadmap](index.md) for scheduling and the [claim map](../CLAIM_EVIDENCE_MAP.md)
for the canonical task specification. All new task behavior remains proposed.

## Objective and entry conditions

Evaluate relationships between malignant-cell and microenvironment states across
biological samples, linking composition, within-population programs and optional
external evidence. Reuse the Q1 sample-summary work.

Do not wait for all unrelated phase checklists to finish. Require suitable
specimen/unit metadata, interpretable population/program measurements and valid
inputs for the selected analysis. Existing ecosystem helpers are starting points,
not evidence that a validated multi-sample task already exists.

## M2 implementation sequence

### 1. Assemble interpretable sample features

Keep specimen/region/time point as observations with explicit patient/mouse
membership. Maintain separately:

- lineage abundance among captured cells;
- state abundance within a declared lineage;
- within-population program activity and its uncertainty;
- annotation/malignancy support, capture depth and relevant quality diagnostics;
- provenance and missingness for every feature.

Metadata and outcomes are annotations, not automatic inputs to unsupervised
state/ecosystem discovery. Keep lineage identity separate from overlapping
program activity. A missing lineage, unmeasured feature and observed zero have
different meanings. Do not call residual unclassified cells malignant.

Prototype with ordinary source tables and existing module outputs; freeze any
new storage schema only after real-project reuse and serialization review.

For de novo malignant programs, follow the
[Phase 4 NMF/cNMF and meta-program design](PHASE_4_TUMOR_INTERPRETATION_CASE_STUDIES.md#malignant-expression-programs-nmf-cnmf-and-meta-programs).
Both single-specimen and joint paths must hand off a shared, versioned feature
definition before cross-patient comparison; independently numbered local factors
cannot become corresponding Q2 columns. Keep signature scores distinct from
frozen-basis usages and declare compositional constraints of normalized usage.
The current co-variation implementation requires one row per independent unit:
repeated specimens need an explicit scientific aggregation/selection rule or a
separately designed repeated-measures analysis. Freeze program discovery and
annotation before validation; Q2 does not supply missing Q4 recurrence evidence.

### 2. Specify relationships and comparators

Choose a primary association or module question. Examine denominator sensitivity,
compositional closure, shared patient/site/batch drivers and annotation uncertainty.
Use an analysis suitable for the design; adding covariates cannot recover a fully
confounded contrast. Repeated samples remain nested within the biological unit.

Compare composition alone with composition plus cell-state/program information.
Add network/module/subtype complexity only when it provides independently
supported value for the question. Continuous axes or no stable module are valid
outcomes. Do not require a fixed number of ecotypes.

### 3. Evaluate uncertainty and transport

- Resample or hold out biological units/studies, not random cells from the same
  patient on both sides of validation.
- Test known/null/shared-driver scenarios and feature/denominator sensitivity.
- Carry relevant alternative QC, identity and representation choices through to
  the association; report workflow sensitivity separately from statistical CIs.
- Freeze features, programs, transformations and assignment rules before external
  validation; audit overlap with published atlases and reference models.
- Examine cancer/assay/model transport only in separately declared evaluations.

### 4. Link figures and independent evidence

The default evidence sequence is sample×feature distribution, association/effect
table, compact network or continuous structure, robustness, and independent
replication. Each panel retains sample coverage and source-data links.

Network edges explicitly mean co-abundance, adjusted association, candidate
ligand–receptor relation or independently supported spatial/functional relation.
An edge does not gain causal meaning from its visual style.

Attach spatial coordinates, distances and neighborhood tests only when measured.
Keep protein, receiver response and perturbation evidence separate by source and
claim; shared RNA inputs do not become independent evidence by using more tools.

## Acceptance and failure criteria

A prototype passes when sample features, denominators, unit nesting, missingness,
association meaning, source figures and sensitivities are correct and reviewable.
Ecotype production or clinical significance is not required.

Scientific contribution requires frozen independent evaluation of incremental
value over simpler summaries, including uncertainty and failure cases. Stable
clusters or agreement with a published label alone do not establish validity.
No stable structure, loss of associations after appropriate design checks, or
failure to replicate must remain visible in the final report.

Existing QC/preprocess release gates remain unchanged. A Q2 example using external
preprocessing validates neither those selectors nor universal ecosystem recovery.

## Deferred scope

General spatial platforms, automated mechanism claims, fixed pan-cancer subtypes,
receptor reconstruction and new communication algorithms remain optional future
work. Import suitable external evidence when the chosen question requires it.
