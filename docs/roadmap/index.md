# Roadmap

**Updated**: 2026-10-05 (five-stage local preview completed with documented limitations).
This is the canonical execution schedule.
[Strategy](../SCLUCID_STRATEGIC_IMPLEMENTATION_PLAN.md) defines scope;
[Claim–Evidence Map](../CLAIM_EVIDENCE_MAP.md) defines Q1/Q2 and candidate claims.
The existing numbered phase files are topic work plans, not eight sequential
prerequisites or eight mandatory chapters of a paper.

## Current starting point

- Q1 (composition and within-population change) has an executable project
  example. Q2 (malignant-state/TME relationships) has callable prototype APIs
  and synthetic checks.
- Existing composition, pseudobulk, scoring, review and plotting interfaces are
  support the scoped foundation and Q1 acceptance completed below. Broader
  optional-method coverage and independent scientific evaluation remain pending.
- Q1 now has an explicit project example and a non-tumor real-data execution
  control: Kang batch2 singlets, 8 paired donors, 16 observations and 23,883 cells.
  Count/CLR/state summaries and one prespecified paired effect/CI/p were checked
  independently. Capture and condition coincide, so this does not isolate a
  treatment effect or establish scientific performance.
- GSE236581 has an audited development design: 15 CRC patients receiving
  neoadjuvant PD-1 monotherapy, 30 paired samples and 144,532 cells. The complete
  1,310,816,895-entry matrix now passes count/coordinate/gzip checks; all 975,275
  cell library sizes and detected-feature counts match the author metadata.
  The frozen T-lineage score and composition application have completed with
  independent numerical checks and the prespecified sensitivity analyses.
  Independent scientific evaluation remains unassigned.
- Existing QC/preprocess acceptance contracts and saved results remain unchanged;
  full scientific readiness has not been established by this document.

## Initial usable preview

The next delivery target is a **usable research preview**: a researcher can
follow the canonical Step1–Step4 notebooks, inspect decisions, resume from saved
boundaries, and complete one explicit treatment-related Q1 composition/state
analysis with source-linked tables, figures and limitations. Scientific review
remains visible in notebook cells. A generic workflow engine, a new public task
schema, and complete coverage of every optional method are outside this target.
Existing package version metadata (`0.1.0`) does not establish that this target
has been completed or published.

The catalog in the claim map is the question-level entrypoint. It links required
inputs, supporting functions, failure conditions and evidence; it is not a
parallel collection of new implementations. Q1 is the initial worked task.
Q2, broader ecosystem claims and mouse-model validation retain their own scope
and evidence requirements. Human examples do not validate mouse use.

Five acceptance stages define this delivery. Current completion is recorded
below; these are deliverables, not five chat messages or five fixed-duration jobs.

### Sequential execution status

The user authorized execution of all five stages in order. Stage 1 is **PASS**:
entrypoint/API audit, Q1 and Step3/4 stale-export repairs, default dependency
declarations, focused regressions and all 58 canonical notebook code cells
(synthetic smoke with CellTypist/split) passed. The checks have overlapping test
sets and must not be summed. Evidence and source hashes are in
`validation_outputs/initial_preview_20261005/step1/acceptance.json`.
Stage 2 is **PASS / REAL_DATA_EXECUTION_AND_HANDOFF_ONLY**: the local Moncada
3,659-cell, 19,736-gene author-filtered dataset completed all four notebooks,
counts/metadata roundtrip, fresh-process resume and stale-output rejection.
Official source-file identity remains unverified; this does not establish QC
or annotation accuracy. Evidence is in the sibling `step2/acceptance.json`.
Stage 3 is **PASS**: the complete GSE236581 matrix, fixed 15-patient composition
and T-lineage expression proxy, independent effect/CI/p/BH checks, sensitivity
tables and source-linked figures are recorded in `step3/acceptance.json`.
Stage 4 is **PASS**: unchanged Q1 reuse on 10 Lee CRC patient pairs, a current-source
Kang control replay, independent numerical/LOO checks and 1,000 Gaussian-null
simulations are recorded in `step4/acceptance.json`. Stage 5 is **PASS_WITH_DOCUMENTED_LIMITATIONS**: the installed wheel ran all 58
notebook code cells and reproduced all six Lee Q1 CSV files exactly. The CI test
selection passed (1,748 passed, 6 skipped, 73 deselected; 66.14% coverage), and
37 targeted integration/smoke tests passed with one skip. Ordinary documentation
build and 73 maintained links/anchors passed. The wheel, source snapshot, compact
evidence bundle and replay instructions are indexed by `step5/delivery_manifest.json`
and `DELIVERY.md`; exact checks are in `step5/acceptance.json`. Tests overlap and
must not be summed. Installation reused existing dependencies on Python 3.11.14;
fresh dependency resolution and the cross-platform version matrix are untested.
This is a local scoped preview;
no publication or all-repository-CI pass is claimed. Repository-wide Ruff/Black
style debt is recorded separately and is not erased by focused tests.
Existing scientific gates and historical results remain unchanged.

Stage 5 documentation checks exposed a stale API collection path and repository
links that could not resolve in the generated site; those references are repaired.
The strict site build still reports 21 cross-reference warnings originating in
existing source docstrings (dictionary indexing parsed as links). These are
reported, not suppressed; ordinary site generation is checked separately.
Repository-wide style checking reports 296 Ruff findings in files unchanged
since this run's baseline, and Black would reformat 167 files (157 unchanged,
10 changed/new). Scoped behavioral acceptance does not imply all CI gates pass.
Exact build, test and packaging results belong in `step5/` under the run root.

| Stage | Work | Observable completion criterion |
| --- | --- | --- |
| 1. Consolidate the scoped product surface | Review the functions actually used by Step1–Step4 and Q1; keep canonical entrypoints, use compatibility wrappers for demonstrated duplicates, and defer unrelated modules | One documented route per supported operation; defaults and outputs agree across API/example/notebook; no speculative engine or removal of unrelated code |
| 2. Accept the real tumor foundation | Run a suitable counts-based tumor project through input checks, QC, preprocessing, annotation and saved handoffs; exercise kernel restart and changed-parameter reruns | Counts/layers and biological-unit metadata remain valid; stale outputs are rejected; retained/excluded cells and manual interventions are recorded; no unexplained execution or handoff blocker |
| 3. Complete the Q1 tumor application | Execute the frozen GSE236581 15-patient composition design and sensitivity analyses; freeze at least one justified within-population program before inspecting its effects, then verify expression input and run it | Separate abundance/state estimates, uncertainty, coverage, non-estimable results, source tables and figures agree; leave-one-patient and pseudocount checks are reported; no novelty/significance requirement |
| 4. Verify reuse and scientific support for the scoped path | Use a second distinct project handoff to check parameterization and reuse; verify estimators against independent calculations/reference cases and relevant null/edge cases | No cohort-specific assumptions hidden in shared functions; supported designs, failure behavior and analyst interventions are documented; promote task APIs only after demonstrated reuse; this is not a superiority benchmark |
| 5. Package and replay the preview | Check installation from the candidate artifact, compatibility, relevant regressions, notebook execution/resume, docs/API links and source/output availability; prepare release notes and reproducibility materials | A reviewable local package and walkthrough reproduce the claimed outputs; every claimed pass has retrievable evidence; unavailable evidence and maturity limits remain explicit; publishing is a separate action |

This authorized run executes the five stages in order; independent subtasks
within a stage may run concurrently. Author-filtered application data may
support Q1 but cannot stand in for validation of scLucid's QC decisions. Keep
abundance-only analysis usable through existing proportion/comparison APIs;
do not invent state scores just to satisfy the joint Q1 interface.

This preview does not close M3/M4 or promote QC/preprocess to `CORE`. The full
locked scientific endpoints and three real-project usability gates remain in
force for that promotion. The later manuscript program additionally needs its
chosen Q2/ecosystem evidence, independent comparisons/ablations, and an
evidence-supported narrative. A new biological discovery can strengthen that
program, but is not an initial-preview completion criterion.

### Current evidence availability

The current scoped evidence is under
`validation_outputs/initial_preview_20261005/`. Each acceptance record must be
read with its source hashes, output files and stated limitations.

| Evidence | Current record | Scope |
| --- | --- | --- |
| Entry and notebook repairs | `step1/acceptance.json` | Scoped regressions and 58-cell synthetic notebook smoke; overlapping tests are not additive |
| Real notebook foundation | `step2/acceptance.json` | Moncada counts/metadata preservation, explicit annotation review and restart/stale-output checks; no QC/annotation accuracy claim |
| GSE236581 application | `step3/acceptance.json` | Complete count input and fixed 15-patient composition/T-expression application; separate inferential families |
| Distinct-project reuse and estimator support | `step4/acceptance.json` | Lee reuse, current-source Kang replay and Gaussian-null/edge checks; no treatment replication or superiority claim |
| Packaging/documentation | `step5/acceptance.json` and `step5/delivery_manifest.json` | Installed-wheel notebook/Q1 replay, regression coverage, generated docs and local bundles; full style and strict-docstring checks retain explicit failures |
| Full scientific release evidence | `validation_outputs/current/` remains outside this preview | The pre-execution audit found the tree absent and 16 indexed artifacts missing; this run does not reconstruct historical PASS labels or waive release gates |

The pre-execution audit and 2026-09-25 pilot outputs remain historical evidence.
Missing `/tmp` logs were replaced by newly executed, source-bound checks in this
run, not recovered or retroactively certified. Local artifacts must be included
or reproducibly regenerated in the scoped delivery; their presence in a developer
checkout does not mean they are shipped on GitHub or PyPI.

## Milestones

| Milestone | Work | Evidence needed to exit | Relevant phases |
| --- | --- | --- | --- |
| M0: scope and data | Audit Q1/Q2 inputs; select one primary application question, development data and independent test role; specify candidate C1/C2 endpoints | Unit/contrast/assay/annotation/overlap manifest; feasible comparison or explicit stop; justified comparator and endpoint plan | 1, 4, 5 |
| M1: Q1 pilot | Reuse existing APIs for composition and within-population estimates, paired effects where supported, and linked figures; fix only demonstrated blockers | End-to-end source-linked result; relevant design/statistical checks; failure examples; recorded analyst interventions | 1, 3, 4; task-relevant 2 |
| M2: Q2 pilot | Reuse sample summaries for co-variation and sensitivity; compare composition-only with added state information | Denominator and shared-driver audit; patient-level stability; network/distribution/source tables agree; no forced ecotypes | 4, 5; task-relevant 2/3 |
| M3: independent evaluation | Freeze task definitions/thresholds; run realistic standard and expert comparators, component ablations, held-out studies and usability evaluation | C1/C2/C3 effects and uncertainty, failures, coverage/review burden and intended-use scope; no discovery/test overlap | 2, 3, 4, 5, 8 |
| M4: supported release and paper | Extract only reusable behavior, complete applicable release gates, document and package the supported claim set | Compatible APIs if promoted, reproducible figures/source data, evidence-linked manuscript and visible limitations | 1, 8; 6/7 only if needed |

M0 can conclude that a dataset is unsuitable. M2 can conclude that no stable
module exists. Neither outcome is repaired by forcing a result. Calendar and
compute estimates follow the data audit rather than the number of modules.

## Reusable task checklist and later research backlog

The first four rows below are already exercised for the scoped Q1 application
and reuse runs. They remain checks for each new task or cohort, not an instruction
to repeat completed preview work. All five local-preview delivery stages are complete;
Q2 and independent evaluation remain later research work.

| Order | Item | Concrete deliverable | Dependency/acceptance |
| --- | --- | --- | --- |
| 1 | Dataset feasibility audit | Manifest of accession/project, assay, specimen, unit, condition, time/pairing, site, available truth and access constraints | Required before data-dependent Q1/Q2 execution; do not invent missing clinical metadata |
| 2 | Q1 analysis specification | Primary abundance and within-population contrasts, denominator/layer/program definitions, sensitivity scope and candidate endpoints | One answerable question; independent test set kept outside tuning |
| 3 | Q1 reusable example | Existing-API script/notebook plus source tables and evidence figures | Correct biological units, missingness and contrast handling; necessary fixes tested |
| 4 | Task blocker repair | Small changes to QC, preprocessing, annotation, statistics or reporting that the example demonstrates are necessary | Each fix tied to a scenario and changed-behavior check; preserve unrelated changes |
| 5 | Q2 reusable example | Sample feature tables, association analysis, distribution/network views and sensitivity results | Composition-only baseline, unit-level resampling and explicit edge meaning |
| 6 | Independent validation | Prespecified comparison/ablation runs and separate usability record | Locked task definitions; overlap audit; report negative and non-evaluable results |
| 7 | Public API decision | Reuse evidence from at least two distinct project handoffs; compatibility and serialization plan | Promote only demonstrated repeated behavior; research contracts remain drafts until then |
| 8 | Paper scope decision | Two or three supported claims mapped to evidence and figures | Scope follows observed results; a novel biological discovery is optional |

The initial application may use one cancer with separate discovery and validation
cohorts. Public reference labels, independently measured truth, simulations,
own-project usability and cross-species transport have different evidence roles.
Human results alone do not validate a mouse-model claim. A mouse task does not
require automatic human–mouse integration.

### Historical data feasibility (2026-09-25) {#current-data-feasibility-2026-09-25}

The following paragraphs preserve the **2026-09-25 pre-execution audit**. Their
not-downloaded/not-run statements describe that date, not current status. Full
input and Q1 execution were subsequently completed in the 2026-10-05 stage 3
artifacts; stage 4 adds reuse and estimator checks as recorded above. The clinical
selection rules and interpretation limits remain applicable.

Local readback found Lee CRC tumor/normal pairs but no therapy comparison;
Zilionis lung tumor/blood requires explicit tissue/label harmonization. Local
Moncada has two patients and one tumor condition; Lin and Schlesinger lack an
eligible two-condition, annotated unit-level design for this Q1 task. Registration
and publication-wide cohort size do not establish the content of a local file.

The next treatment candidate is [GSE236581](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE236581),
which lists CRC anti-PD-1 longitudinal samples and separate metadata/matrix files.
The official cell metadata and GEO SOFT records were downloaded and audited:
975,275 cells, 169 samples and 22 patients; all sample identifiers join one-to-one
after replacing only the initial `CRC` prefix with `P`. Patient fields match;
tissue labels agree after explicitly mapping Blood to Peripheral blood and
Normal to Adjacent normal tissue.
**Treatment codes I–IV cannot be mapped globally to Pre/On/Post**: both II and III
contain On and Post samples. Use each GSM's official `treatment stage`.
Restricting to Tumor and those official Pre/Post stages gives exactly one pair
per patient: 22 patients, 44 samples and 212,862 cells. On-treatment observations,
including P01's unresolved multiple sampling sites, are outside that inventory.

The subsequent clinical audit used the [original article](https://www.sciencedirect.com/science/article/pii/S1535610824002344)
and [Table S1](https://ars.els-cdn.com/content/image/1-s2.0-S1535610824002344-mmc2.xlsx).
All 22 patient rows and 169 nonempty sample rows join to the metadata. The cohort
contains 20 CRC and two duodenal carcinoma patients; P02 received second-line
immunotherapy, and five patients received PD-1 plus CapeOx. For the first
development application, select CRC with neoadjuvant PD-1 monotherapy, without
filtering on response: **15 patients, 30 paired samples, 144,532 cells**.
The remaining patients are retained with explicit scope-exclusion reasons;
22 technical pairs do not establish 22 scientifically interchangeable units.

Table S1 now supplies regimen, separate MMR/MSI fields, original Response/TRG,
sampling approach and reported cycles. Preserve these original measurements:
the author's Response combines clinical/pathological criteria and must not be
renamed pure RECIST or pCR. Text/table discrepancies in regimen totals and P24's
response are recorded, not silently repaired. All 15 selected Pre specimens are
Colonoscopy; Post contains 13 Surgery and two Colonoscopy specimens, after
1–7 reported cycles. Paired analysis cannot separate treatment, elapsed time,
sampling and recovery. `Epi` denotes mixed epithelial annotations, not malignancy;
Post Tumor labels do not prove the presence of viable malignant cells.

At that audit, all 975,275 public barcodes matched the cell metadata in order. The 36,027
feature rows and a bounded matrix-header read agree on dimensions; the header
declares 1,310,816,895 stored entries. Both feature identifier columns contain
the same symbols, not stable Ensembl IDs. The complete matrix was not downloaded,
and header inspection does not validate count values or full-file integrity.
Use streaming/sparse input preparation if expression analysis is pursued.

Source files, hashes and audits are local execution evidence under
`validation_outputs/gse236581_metadata_20260925/`,
`validation_outputs/gse236581_clinical_20260925/` and
`validation_outputs/gse236581_input_audit_20260925/`.
The metadata preparation CLI (`validation/analysis/prepare_q1_gse236581.py`)
rebuilds the technical pair candidates from original cell metadata and GEO SOFT,
retains excluded observations and requires a new output directory. Its metadata
status does not perform clinical selection or authorize an analysis.
Thirteen focused regression checks passed, and a replay of the original metadata
reproduced all 169 samples and 22 technical pairs; source/output hashes are
recorded in `validation_outputs/gse236581_q1_preparation_20260925_verified/`.
The selected/excluded patient inventory, source-linked samples, state coverage
and reviewed analysis design are in
`validation_outputs/gse236581_q1_design_20260925/`.
At the 2026-09-25 checkpoint, composition was the next executable scope and
expression programs still required frozen definitions and verified input; no
effects had been computed. Those execution gaps are superseded by stage 3. The
cohort remains development/application material, not a held-out performance
benchmark; independent evaluation and the broader M3/M4 gates remain open.

## Scheduling and gate semantics

Q1/Q2 design and bounded exploratory prototypes proceed alongside reliability
work. Broad Analysis/Tumor expansion remains deferred. Inputs and identifiable
contrasts must satisfy task-specific checks before dependent estimates run.
Using provenance-checked external preprocessing is allowed for a task pilot,
but does not validate scLucid's preprocessing decisions.

This replaces the blanket feature freeze as a scheduling rule. It does not
change `validation/qc_preprocess/acceptance_contract.json`, its thresholds,
dataset portfolio, result statuses or the requirements for QC/preprocess CORE.
A pilot pass, manuscript scope reduction or simulation result cannot silently
satisfy the full scientific release gate. Any future change to a locked gate
needs a versioned rationale and preserved original evidence.

The maturity report records this distinction under `development_scope`.
Its compatibility field `downstream_feature_development` refers to broad feature
expansion; `FROZEN` does not prohibit bounded Q1/Q2 prototypes or necessary fixes.
Neither permission supplies missing task inputs nor promotes scientific readiness.

## Topic work plans

- [Phase 1: Core API And Contracts](PHASE_1_CORE_API_AND_CONTRACTS.md)
- [Phase 2: QC Evidence Benchmark](PHASE_2_QC_EVIDENCE_BENCHMARK.md)
- [Phase 3: Preprocess Analysis Validation](PHASE_3_PREPROCESS_ANALYSIS_VALIDATION.md)
- [Phase 4: Tumor Research Tasks](PHASE_4_TUMOR_INTERPRETATION_CASE_STUDIES.md)
- [Phase 5: Ecosystem Relationships](PHASE_5_TUMOR_ECOSYSTEM_MODELING.md)
- [Phase 6: Knowledge Evidence Infrastructure](PHASE_6_KNOWLEDGE_EVIDENCE_INFRASTRUCTURE.md)
- [Phase 7: Support Evidence And R/Python Parity](PHASE_7_SUPPORT_EVIDENCE_AND_R_PYTHON_PARITY.md)
- [Phase 8: Release And Manuscript](PHASE_8_RELEASE_MANUSCRIPT_AND_SUBMISSION.md)

Phase 6/7 resources are added only when the chosen task needs them. Retained
phase estimates and candidate checklists do not override this schedule or the
machine-readable validation contracts.
