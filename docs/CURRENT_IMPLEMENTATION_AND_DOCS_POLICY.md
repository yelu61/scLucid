# Current Implementation And Documentation Policy

**Status**: current documentation governance; research-entry design synchronization 2026-11-11, existing implementation/evidence statuses retained

**Purpose**: keep scLucid documentation from mixing current implementation,
active plans, developer audits, and historical design notes at the same level.

## Source-Of-Truth Layers

Use this order when documents appear to disagree:

1. **Code and tests**
   - `src/scLucid/**`
   - `tests/**`
   - These define what is actually implemented.

2. **User-facing API and best-practice docs**
   - `docs/api/*.md`
   - `docs/user/best_practices.md`
   - `docs/user/quickstart.md`
   - These define the maintained user contract.

3. **Current implementation snapshot**
   - this file
   - `docs/README.md`
   - These explain how to read the documentation tree.

4. **Strategic and phase plans**
   - `docs/SCLUCID_STRATEGIC_IMPLEMENTATION_PLAN.md`
   - `docs/roadmap/*.md`
   - These describe intended direction and acceptance gates, not guaranteed
     implementation.

5. **Developer audits**
   - `docs/dev/*.md`
   - These are useful engineering notes but can become stale after
     implementation rounds. Treat unchecked gap items as prompts to verify
     against code, not as current truth.

6. **Archive**
   - `docs/archive/**`
   - Historical provenance only.

The root `README.md` should stay stable: identity, core differentiators,
quickstart, and documentation links. It should not track module-by-module
implementation status.

## Current Module Feature Map

| Module | Core Differentiator | Current Maintained Surface | Next Focus |
|--------|---------------------|----------------------------|------------|
| Decision layer | Explicit project design and prioritized cross-stage actions | `ProjectContext`, `plan_analysis`, `review_run`, analysis plan and run-review audit panels; strict QC/Preprocess card-policy-run sidecar persistence and H5AD linkage | AK112/LPJ-like applied-override acceptance feedback |
| QC | Reviewer-first filtering with tumor-aware guardrails | `run_qc`, QC review summary, decision/reviewer tables, doublet and contamination evidence; `run_standard_qc` for compatibility/step control | More real-data ambient/doublet calibration and report polish |
| Preprocess | Explicit layer and inference handoff | `run_preprocessing`, normalization policy, layer contract, preprocess reviewer table | More real-data layer/HVG/batch benchmarks and docs examples |
| Analysis | Conservative interpretation boundary | `run_standard_analysis`, replicate-aware proportion/pseudobulk design audits, fail-closed metadata and contrast contracts, analysis inference policy, output contract, decision summary, reviewer table | Dedicated pseudobulk reviewer summary, richer annotation evidence, and broader real-data acceptance |
| Annotation | Multi-evidence consensus rather than black-box labeling | marker/reference/LLM evidence merge, consensus labels, review table | clearer examples for lineage/subtype/state workflows |
| Tumor | Tumor-context interpretation on top of stable analysis outputs | malignancy/CNV/program/TME helpers and tumor workflow scaffold; experimental N1–N4 single/joint NMF/cNMF, local meta-programs, frozen reference projection, functional ORA and specimen-level Q1/Q2 handoff; N5 adds bounded Lee CRC reuse, explicit zero-column retention and 94-configuration sampling/optimizer evaluation | Independent malignancy/biological validation and general sampling robustness remain open; balancing is not uniformly more numerically stable and cross-organ partial projection does not establish transport; consume analysis contracts more tightly |
| Tools / Bulk / Spatial | Support evidence rather than core product sprawl | selected bulk, spatial, deconvolution, R/Python parity helpers | dependency isolation and evidence-contract integration |
| Marker Resources | Source-aware biological knowledge | marker registry, curation contract, quality summaries | provenance completion and mouse/tumor parity |

## Current Design and Development Order

The initial 2026-11-10 M0 checkpoint adds study-design branches, figure roles
and conditional E1/E2 extensions to Q1–Q6. The subsequent translational
follow-up promotes E1/E2 into planned Q7/Q9 and adds planned Q8 for perturbation
response. It does not add public task classes, algorithms or a maturity upgrade. The
[literature matrix](M0_LITERATURE_PARADIGM_MATRIX_20261110.md) is supporting
evidence; the claim map owns task definitions and the roadmap owns status.

Current-source inspection distinguishes the Q1 example (Welch/paired t) from
the separate two-visit `compare_paired_changes` helper. The latter is not a
general mixed model or a completed Q1 response workflow. Existing trajectory
helpers likewise do not establish the proposed plasticity task: the current
`analyze_tumor_progression` computes normalized root distance in an embedding.
The [M0 audit](roadmap/index.md#current-implementation-and-evidence-audit)
records these limits and scoped historical-source checks without a new run.

The positioning-aligned module audit in `docs/dev/API_TRIAGE.md` (2026-11-10)
retains the shared module boundaries and proposes targeted API cleanup. Its
open findings cover duplicate proportion configuration, dispatcher contracts,
automatic evidence-label promotion, overstated trajectory/therapy names and
support-backend inconsistencies. These are static findings and migration
proposals, not implemented fixes. The priority is accurate task inputs and
outputs, followed by a smaller recommended surface; no source deletion or
runtime performance gain is established by the audit.

The [strategic plan](SCLUCID_STRATEGIC_IMPLEMENTATION_PLAN.md) defines the
research-task direction. The [claim map](CLAIM_EVIDENCE_MAP.md) defines Q1–Q9,
decision scenarios and candidate contributions. The canonical schedule lives
only in [Roadmap](roadmap/index.md).

The 2026-09-09 revision permits bounded Q1/Q2 prototypes and necessary fixes
while deferring broader Analysis/Tumor expansion. Task input and design checks
still apply. Existing QC/preprocess full scientific and real-project gates,
thresholds, status semantics and saved results remain unchanged.

Q1 has callable sample-feature APIs, an explicit project example and a Kang
non-tumor real-data control with independently checked numerical summaries.
GSE236581 has a completed source-verified development application with separate
composition and fixed T-lineage expression estimates, independent numerical
checks and sensitivity results. The unchanged Q1 project entrypoint has also
completed paired Lee CRC tumor/adjacent-normal reuse, with non-estimable rows
retained and every patient-omission estimate checked. Paired-estimator simulations
test only their declared Gaussian assumptions. The roadmap owns the scope, stage
status and evidence locations; stage 5 local packaging/replay is complete with
explicit repository-wide style and strict-docstring limitations.
Q2 has callable prototype APIs and synthetic checks, without independent real-cohort validation.
See the [claim map](CLAIM_EVIDENCE_MAP.md) for exact scope and the
[initial-preview checklist](roadmap/index.md#initial-usable-preview) for remaining
delivery work. Documentation updates do not supply scientific performance evidence.
Current `ProjectContext` pairing and experimental-unit fields are already
implemented; their existence does not establish a complete longitudinal task.
The existing `decision.py` RunEvidence is for QC/preprocess; the broader research
handoff remains a draft to adapt without creating conflicting APIs.

### Canonical ownership

The 2026-11-11 R01–R06 researcher-entry layer is documentation design. R01/R02
have detailed cards; Q1–Q9 IDs and supported branches are unchanged. Entry
selection, evidence alignment and claim review still require researcher judgment;
no automatic router, cross-modal execution engine or scientific maturity upgrade
is implied. R entries, Q tasks, S risks and C contribution claims have separate
namespaces. The roadmap records the bounded case/reuse evaluation still needed.

| Question | Canonical file |
| --- | --- |
| What is the product and intended scope? | `SCLUCID_STRATEGIC_IMPLEMENTATION_PLAN.md` |
| What do research entries, Q tasks, evidence checks and candidate claims mean? | `CLAIM_EVIDENCE_MAP.md` |
| What is implemented? | Code/tests, maintained API and workflow documentation |
| How do scientific intent and executed evidence connect? | `user/scientific_reasoning_contracts.md` (draft research handoff) |
| What work runs next? | `roadmap/index.md`; numbered phase files give topic details |
| How is a work item scoped, executed and closed? | `roadmap/index.md` § Development operating logic (claim-bounded, question-sliced, evidence-closed) |
| What has actually passed? | Executable validation contracts plus intact, source-bound run artifacts; release bindings and local pilot manifests have different scopes |

Update these existing files instead of creating competing positioning, task or
phase documents. README stays concise and distinguishes design intent from
validated capabilities. Preserve dated evidence when schedules change.

## Cleanup Rules

- Do not delete historical notes unless they are duplicated generated clutter.
  Move or label them as archive instead.
- Do not let `docs/dev` gap audits serve as user-facing truth after a gap is
  implemented; update the audit status or link to the current API docs.
- Do not add new phase documents when an existing phase can be updated.
- Every new core-module feature should update:
  - the relevant API `.md`
  - `docs/user/best_practices.md` if behavior changes user guidance
  - this policy if it changes the module feature map or stage plan
  - tests that validate the stored review contract

## Current cleanup and remaining review

The 2026-11-12 cleanup removed superseded Sphinx/design drafts, relocated program
evidence runners to `validation/tumor/`, consolidated proportion configuration
fields while retaining the two historical plot profiles, and updated navigation.
The [cleanup record](dev/REPOSITORY_STRUCTURE_AND_CLEANUP.md#positioning-aligned-cleanup-2026-11-12)
owns the bounded action/verification list. Existing research and module acceptance
states are unchanged. Remaining API proposals are not implied to be resolved.

- Review `docs/dev/QC_MODULE_BENCHMARK_GAP_AUDIT.md` and mark implemented
  items as superseded by current QC review/decision code.
- Review `docs/dev/CORE_WORKFLOW_COVERAGE_MATRIX.md` after each public API
  reorganization.
- Keep `docs/user/qc_preprocess_maturity.md` as the benchmark-maturity page,
  but avoid duplicating every implementation detail already covered by API docs.
- Keep `docs/validation/qc_preprocess_evidence_pilot.md` only as a historical
  proxy-evidence log; `validation/evidence_run_index.json` and
  `validation_outputs/current/` define the release-gate evidence surface.
  Dated Q1 pilot manifests record local execution only, as explained in
  repository validation guidance (`validation/README.md`). Missing indexed artifacts
  cannot be treated as a currently verified pass; preserve historical snapshots
  and report availability separately.
