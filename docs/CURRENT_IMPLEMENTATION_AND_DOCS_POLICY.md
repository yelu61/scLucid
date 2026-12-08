# Current Implementation And Documentation Policy

**Status**: current documentation governance; execution scope synchronized 2026-12-02, historical design and scientific-evidence statuses retained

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

**2026-12-03 research-chain update:** README and the documentation home now use
8R + custom / 18Q explicitly, with the old 6R/9Q diagram retained as history.
The [generated catalog](research_catalog.md) is checked by the lightweight gates.
`export_research_review` and `read_research_review` add immutable draft answers,
verified table-row bindings and SVG/PDF/PNG figures without promoting scientific
status. [Two frozen real CRC cases](roadmap/CORE_RESEARCH_CHAINS.md) exercise
current Q03/Q06 execution, exact repeat reuse and explicit coverage revisions.
Their two-gene inputs do not support a full-gene candidate-mechanism run.


**2026-12-03 Q16 development update:** a project-side runner now executes eight
donor-held-out CD4 folds on the registered Kang input. Training-only gene panels,
no-change and donor-mean baselines, an adapted author scGen backend, sealed
predictions and separate response evaluation are documented in the
[pilot record](roadmap/Q16_KANG_DEVELOPMENT_PILOT.md). scGen does not improve mean
RMSE over the donor-mean baseline on either panel in this fixed configuration.
The catalog remains at 35 adapters across 17 Q families: no Q16 scheduler
adapter, independent perturbation benchmark, ADC transport or scientific
maturity upgrade is supplied by this development result.

**2026-12-02 Q18 update:** three bounded adapters separate outcome-free fixed
features, portable frozen logistic predictions and independent binary evaluation.
Full unit rosters, all seven development roles, explicit source ancestry, fixed
thresholds/bins, same-cohort incidence baselines and paired iid-unit bootstrap
remain auditable. The public two-candidate example uses synthetic outcomes and
separately declared development labels; it is not a trained clinical model or an
independent biological benchmark. Current coverage is 35 adapters across 17 Q
families. Q16 still lacks an applicable perturbation model/weights; Q18 training,
continuous/survival evaluation and independent scientific validation remain open.

Legacy therapy functions now preserve absent evidence as NA, handle sparse
inputs, retain target coverage and recompute descriptive cell strata from the
actual input. Unsupported hybrid response and drug-combination methods fail
explicitly. These corrections do not add a Q16 model. See
[the compatibility notes](api/tumor.md#therapy-expression-evidence-corrected-legacy-contracts).

**2026-12-02 Q08 update:** two bounded adapters now separate preparation of
sample/population mean log-expression profiles from actual decoupler 2.1.6
ULM/MLM execution on a versioned signed prior. Complete sample/TF coverage,
full measured-gene backgrounds and native P-value semantics remain explicit.
Same-producer content bindings support shared preparation, method/coverage
revisions and source-bound annotation changes. An explicit Q06 unit-aware score
comparison can follow activity; method competition never turns unavailable TF
truth into accuracy or chooses a winner. That increment reached
32 adapters across 16 Q families; Q18 is added above. De novo GRN, Q16 and
independent scientific validation remain unfinished; the wider goal is active.

**2026-12-03 execution update:** [Research workflows](api/research.md) now expose
the versioned capability catalog, typed task DAG, thirty-six bounded adapters across
Q01/Q02/Q03/Q04/Q05/Q06/Q07/Q08/Q09/Q10/Q11/Q12/Q13/Q14/Q15/Q17/Q18, no-copy file/directory input lineage,
verified artifact reuse and immutable R/Q feedback
revisions. This extends the historical v0.1 pilot; it does not promote unsupported
catalog branches or change scientific acceptance. The earlier fourteen-adapter
snapshot was a historical increment. The latest Q04 addition accepts actual sample
aggregates and shares the cell-input inference engine. The full-gene GSE236581
Q04→Q07 case retains a nondetection result for Hallmark instead of upgrading it to
a mechanism claim. The current additions also include native Q01 marker candidates with explicit
expression/resource provenance and mandatory review, alongside strict manual
Q01 identity and Q02 malignant/non_malignant/uncertain review application, with new
output columns and uncertainty retained. Source-bound annotations carry the
original H5AD hash/size and exact cell IDs; explicitly selected columns can feed
H5AD tasks without copying the H5AD or changing existing observation fields.
Selecting labels must also preserve their status/evidence context; the handoff
does not automatically filter uncertain cells or approve an identity.

Q02 `malignancy_candidates` now executes the owning interpretation function with
an explicit versioned tumor-context resource, expression/count selections and
requested evidence provenance. Its seven table/JSON ports preserve unavailable
evidence and require review; none is a reviewed-annotation port. A real synthetic
Q01 reviewed-identity → Q02 evidence chain exercises repeat reuse and resource
revision feedback. Generated CNV/signature evidence is restricted to human
inputs; declared external scores are not independently verified. The tumor
workflow binds unspecified expression sources to this preprocessing run's
log1p raw and CNV to its declared counts layer, preserving explicit choices.

Q12 now connects prespecified numeric features to section-specific geometry,
autocorrelation, missingness and independent-unit support tables. It never pools
sections into a patient-level P value. Metadata tasks read only obs and explicitly
selected obsm arrays; selected HDF5 metadata cannot reference external storage
outside the registered file hash. Corrected Moran/Geary permutations preserve
undefined statistics as missing and report actual execution counts.

Q17 now joins fixed or frozen-program sample measurements to an explicit index
sample per patient, preserving missingness, source coverage and actual frozen
definitions. Adjusted continuous, binary and right-censored outcome models retain
failed tests in their declared family. Paired cohort/audit and program
table/coverage/measurement ports cannot be mixed across producers. Internal
table handoffs restore verified attributes; complete-case exclusions feed R
review. Timing and clinical assumptions remain declarations, not validation.

Standalone Q03 provides complete sample × population counts/proportions/CLR,
including zero combinations, and biological-unit comparisons without Q06 scores.
Its BH family contains composition tests only; legacy coupled Q03/Q06 inference
is unchanged. Q04 → Q07 now binds a complete pseudobulk table and design audit to
explicit adjusted-P/effect selection and a finite tested-gene background for ORA.
Task-produced pairs must share the same pseudobulk parent; external pair origins
remain researcher declarations. Empty selections yield non-estimable enrichment,
and source inference levels are retained. All runs still report
`scientific_validation=NOT_EVALUATED`.

Existing direct analysis functions provide target RNA coverage and
explicit-background ORA. Spatial Geary C and
non-self/section-specific neighbor contracts are corrected; CNV input completeness
no longer automatically promotes proxy evidence to `validated_core`.
The NMF/cNMF program chain now connects Q05 discovery and freezing to Q06/Q14
projection, sample-level measurement/comparison and Q07 annotation, with explicit
discovery/evaluation roles and actual frozen-reference bindings. Directory tables
retain round-trip floating-point precision. The pySCENIC wrapper now has tested
resource, command and Loom/CSV handoff contracts; external pySCENIC execution remains unvalidated; the later fixed-prior Q08 route below is separate.

The next native-function increment corrects Q09 identity alignment, explicit-root
graph distances and actual permutations; Q10 NJ/UPGMA matrix updates and
unit-local longitudinal clone coverage; and Q13 empty pooled LR results and
isolated legacy CellPhoneDB execution/output contracts. These are component
repairs, with compatibility changes documented in [Tools](api/tools.md) and
[Tumor](api/tumor.md). The Python trajectory module remains an independent MST
prototype. CellPhoneDB verification uses protocol fixtures, not its absent real
backend. That repair checkpoint did not add adapters or scientific maturity upgrades.

The subsequent Q09 increment adds two real R backends, Monocle3 and Slingshot,
with explicit roots, complete native results, portable saved models and typed
adapters. External R/package/runtime content fingerprints bind task reuse;
safe failed workspaces and original backend errors remain in sealed history.
That increment registered 27 adapters across branches of 13 Q families. The limited shared-
representation signal/null comparison retains all candidates and NA; it does
not select a default winner. See [Research API](api/research.md) and the
[method competition contract](roadmap/METHOD_COMPETITION_AND_BENCHMARK.md).
At that checkpoint Q08/Q16/Q18 and independent scientific evaluation remained unfinished; the later Q08 activity increment is described below.

**2026-12-02 competition update:** a reusable numeric comparison API now freezes
candidate workflows and reference/input/software identities, executes separate
runs in a shared store and preserves failures. Frozen-only evaluation retains
complete component/unit coverage and separate immutable outputs, with exact
repeat reuse and explicit metric revisions. Method adoption and maintenance are
recorded declarations; categorical/topology/survival evaluators, independent
multi-dataset benchmarks and default-method selection remain unfinished. See
[Research API](api/research.md) and the
[implementation contract](roadmap/METHOD_COMPETITION_IMPLEMENTATION.md).

**2026-12-02 Q13 update:** that increment registered 28 bounded adapters across branches of
14 Q families. `liana_interactions` executes the actual installed LIANA
CellPhoneDB/Connectome implementations per sample, retaining a complete
sample/pair/resource ledger, native diagnostics and independent-unit support.
The two-method example has unavailable biological truth and returns NA accuracy,
with no winner. Backend identities are frozen before all competition fits and
checked against returned runs. This addition does not validate the legacy
standalone CellPhoneDB wrapper or Python CellChat prototype. Independent
communication benchmarks and patient-level contrasts remain unfinished.

**2026-12-02 Q10 update:** the measured-clone/state summary and bound sample
comparison add two adapters, bringing that checkpoint to 30 across 15 Q
families. The metadata-only path retains accepted/uncertain assignment evidence,
unit-local clone identities and complete missing/empty sample coverage. It uses
descriptive Cramer's V and explicit same-unit assigned-abundance/conditional-state
contrasts, including Jensen–Shannon distance with separate eligibility. Source-bound
annotations and exact output-content handoffs protect reviewed labels and revisions.
No clone caller, cross-patient clone matching, selection or causal transition is
inferred; RNA-CNV proxies and independent biological validation remain separate.

| Module | Core Differentiator | Current Maintained Surface | Next Focus |
|--------|---------------------|----------------------------|------------|
| Decision layer | Explicit project design and prioritized cross-stage actions | `ProjectContext`, `plan_analysis`, `review_run`, analysis plan and run-review audit panels; strict QC/Preprocess card-policy-run sidecar persistence and H5AD linkage | AK112/LPJ-like applied-override acceptance feedback |
| QC | Reviewer-first filtering with tumor-aware guardrails | `run_qc`, QC review summary, decision/reviewer tables, doublet and contamination evidence; `run_standard_qc` for compatibility/step control | More real-data ambient/doublet calibration and report polish |
| Preprocess | Explicit layer and inference handoff | `run_preprocessing`, normalization policy, layer contract, preprocess reviewer table | More real-data layer/HVG/batch benchmarks and docs examples |
| Analysis | Conservative interpretation boundary | `run_standard_analysis`, replicate-aware proportion/pseudobulk design audits, standalone composition APIs, source-level DE-to-ORA selection, fail-closed metadata and contrast contracts, analysis inference policy, output contract, decision summary, reviewer table | Dedicated pseudobulk reviewer summary, richer annotation evidence, and broader real-data acceptance |
| Annotation | Multi-evidence consensus and explicit reviewed interpretation | marker/reference/LLM evidence merge, consensus labels, review table; strict Q01/Q02 manual-review adapters and source-bound annotation handoffs | richer evidence generation and project-specific validation; supplied review is not independent approval |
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
research-task direction. The [claim map](CLAIM_EVIDENCE_MAP.md) defines the versioned
R/Q catalog alongside historical Q1–Q9 evidence, decision scenarios and candidate
contributions. The canonical schedule lives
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
The existing `decision.py` RunEvidence is for QC/preprocess. The broader scientific
reasoning contract remains a draft; implemented `research-v0.2` handoffs are
documented in [Research workflows](api/research.md), without replacing RunEvidence.

### Canonical ownership

**Historical 2026-11-17 scoped addition:** `scLucid.research` introduced an experimental
explicit `R-custom → eligibility → coupled Q03/Q06 → shared functions → evidence`
route and a local content-addressed artifact store. It reuses legacy Q1 inference
and preserves the joint BH family. The v2 8R/18Q catalog remains design coverage;
other tasks, free-text routing, QC/preprocess/cluster artifact adapters and automatic
cleanup are not implemented by this addition. The claim map owns versioned catalog
definitions/migration; `user/scientific_reasoning_contracts.md` documents the actual
pilot schema separately from broader conceptual contracts. The current v0.2
execution scope is recorded above. Historical ID bindings
and scientific maturity are unchanged. The following paragraph describes the
earlier documentation-only entry layer.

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
