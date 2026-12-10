# Roadmap

**Updated 2026-12-08.** `G0` baseline freeze (`sprint-r04-baseline`, `852d1d0`)
and `M0-Lock` for the focused R04 treatment-response sprint are complete.
The frozen binary prediction checkpoint includes a current-source replay. Q16 now has an executed eight-donor CD4 development pilot:
adapted scGen plus two frozen baselines, without a public task adapter or
scientific maturity promotion.
This is the canonical execution schedule.
[Strategy](../SCLUCID_STRATEGIC_IMPLEMENTATION_PLAN.md) defines scope;
[Claim–Evidence Map](../CLAIM_EVIDENCE_MAP.md) defines the current R/Q catalog and
preserves the legacy Q1–Q9 numbering. Historical task status does not override
the bounded execution scope documented below.
The existing numbered phase files are topic work plans, not eight sequential
prerequisites or eight mandatory chapters of a paper.

The [research-entry plan](#research-entry-plan) connects the clarified product
description to the existing M0–M4 schedule. Its first deliverable is documentation;
case execution, user evaluation and independent scientific validation remain
separate work. It does not restart completed QC/preprocess or Q1 preview stages.

The [development operating logic](#development-operating-logic-2026-11-12) is the
default working contract for scoping, executing and closing work under this
schedule; every work item below is read through it.

## Active sprint: R04 M0-Lock (2026-12-08)

The [R04 sprint lock memo](M0_R04_SPRINT_LOCK.md) narrows near-term execution
from broad horizontal expansion to a single 6-week vertical spine (`R04`:
`Q03` + `Q06` + multi-backend `Q04` competition + `Q07` + `R` review export):

- **Baseline & freeze list:** Anchored at `sprint-r04-baseline` (`852d1d0`).
  New Q adapters (including Q16), other Q-family expansions, legacy 83 QC/PP
  gate backfills, and non-chain `API_TRIAGE.md` items remain frozen until `M3b`
  completes.
- **Locked Q04 comparators:** `linear_model_logcpm`, paired `pydeseq2` (`0.5.3`),
  R `edgeR-QLF` (`4.10.1`), and R `limma-voom` (`3.68.4`).
- **Untouched independent cohort (`M0-Lock`):** `GSE123813` (Yost 2019 BCC
  anti-PD-1, `11` complete pre/post pairs, `33,106` T cells, all `11/11` pairs
  `>= 91` T cells per specimen) audited from **metadata only**
  (`METADATA_ONLY_UNTOUCHED`); expression counts remain untouched until the
  post-Week-3 protocol freeze. `scientific_validation` remains `NOT_EVALUATED`.

## Current increment: core research chains (2026-12-03)

The [core-chain record](CORE_RESEARCH_CHAINS.md) connects the synchronized catalog,
R/Q execution, source-linked review drafts and two frozen real-data applications.
Lee CRC exercises coupled Q03/Q06 with its historical joint testing family;
GSE236581 keeps composition and prespecified state families separate. Repeat and
coverage-revision runs retain prior history and selective reuse. The mechanism
branch now has a separate full-gene Q04→Q07 extension using the same GSE236581
cohort: 30 real sample aggregates, 18,966 tested genes, 24 up / 38 down selected
genes, and no Hallmark term passing the prespecified corrected threshold.
The new sample-count adapter shares the cell-input model engine. Source-bound
volcano/enrichment panels and explicit nondetection assessments return this
bounded result to R review. Q08 and mechanism validation remain unassessed.

## R/Q execution and function contracts (2026-12-01)

The [implementation plan](RQ_EXECUTION_IMPLEMENTATION.md) and maintained
[execution reference](../api/research.md) extend the original pilot with a
machine-readable 8R + custom / 18Q capability catalog, typed task DAG, thirty-six
bounded adapters, upstream file/directory registration and explicit feedback revisions.
Direct module additions are sample-level RNA target coverage and
explicit-background ORA. Correctness fixes cover spatial Geary C, non-self and
section-isolated neighbors, and the boundary between CNV input completeness and
scientific validation. The original v0.1 runner remains compatible.

Supported scheduler branches cover Q01/Q02/Q03/Q04/Q05/Q06/Q07/Q08/Q09/Q10/Q11/Q12/Q13/Q14/Q15/Q17/Q18.
Actual NMF/cNMF discovery→freeze→measurement, reviewed identity/malignancy→
composition and DE→gene-set interpretation now have explicit handoffs.
Source-bound cell annotations avoid copying the expression matrix and preserve
uncertainty; review declarations remain the researcher's responsibility.
Q01 native marker candidates now preserve explicit expression/resource provenance,
missing-marker coverage and mandatory review, separate from reviewed annotations.
Q02 now generates native malignancy candidates from source-bound Q01 reviewed
identity and explicit versioned resources. Its seven evidence ports retain
missingness and mandatory review; repeat/revision runs exercise verified reuse
and unresolved feedback. Full tumor-workflow source handoffs preserve explicit
choices and bind default expression/count sources to the current preprocessing
run. The implementation record separates this increment from earlier skipped
whole-workflow checks.
Q12 now executes section-specific feature autocorrelation with explicit geometry,
missingness, null model and independent-unit support. A prespecified graph
revision can return non-estimable feedback without discarding sections. Metadata
loading reads only requested arrays and rejects dependencies outside the input
hash. Patient-level spatial contrasts and interaction/niche branches remain open.
Q17 now executes explicit index-sample cohort preparation and adjusted patient
outcome association. Its fixed-score and frozen-program handoffs preserve actual
measurement provenance, participant exclusions and non-estimable features.
Clinical timing and model assumptions still need separate review, and no Q18
prediction performance is inferred.
Q09 now has real Monocle3 and Slingshot adapters with native saved models,
backend content identities, explicit roots and full lineage/NA coverage. The
limited synthetic comparison uses shared Monocle3-derived coordinates and
separate reference truth; it does not establish a default winner. Candidate
selection and independent evaluation follow the
[method competition contract](METHOD_COMPETITION_AND_BENCHMARK.md).
The numeric competition API now freezes candidates/reference, preserves separate
failed runs, shares computation caches and evaluates frozen tables without
refitting or selecting a winner. Its coverage-policy example and exact schema
are documented in the [implementation contract](METHOD_COMPETITION_IMPLEMENTATION.md).
Multi-dataset accuracy benchmarks and nonnumeric endpoints remain unfinished.
Q13 now runs the installed LIANA implementations of CellPhoneDB and Connectome
per sample. Six outputs preserve the full declared coverage, native diagnostics,
expression/resource identity and repeated-specimen unit support. A prespecified
two-method example exercises exact-repeat reuse and a one-method coverage revision;
unknown communication truth remains NA and no winner is selected. Competition
execution freezes external backend identities before fitting and verifies each
returned run against them. Original external CLIs and patient-level interaction
contrasts remain outside this addition.
Q10 now separates metadata-only measured-clone/state summaries from explicit
within-unit sample comparisons. Full sample/clone/state rosters retain uncertain
assignments, missing visits and empty samples. Both stages bind source definitions
and exact output content; changing the comparison can reuse the summary, while
changed reviewed labels invalidate affected descendants. The descriptive association
and distribution differences do not establish lineage, selection or state causality.
Q08 separates sample/population mean-log-expression preparation from real
decoupler ULM/MLM activity on a frozen signed prior. Shared profile inputs retain
all measured genes and sample/TF coverage, and downstream Q06 compares explicit
independent units. Native gene-model P values remain separate from unit-level
comparison; no independent TF truth or de novo GRN validation is claimed.
Q18 separates fixed feature preparation, portable frozen logistic prediction and
independent binary evaluation. All declared patients and development roles remain
visible; a fixed incidence baseline shares the same matched cohort. Prespecified
thresholds, probability bins and paired iid-patient bootstrap report support and
undefined values. The synthetic two-candidate example is an arithmetic and
execution check, not clinical accuracy. Continuous/survival evaluation remains open.
Therapy helpers now retain missing evidence and target denominators and reject
unsupported hybrid prediction/combinations explicitly; they do not implement Q16.
Other component-only routes need their own task adapters, resource
contracts and tests; Q16 needs an applicable perturbation model/data/weights.
The catalog reports these gaps explicitly. The bounded development pilot below
does not add public task support or change biological/clinical validation status.

The [Q18 engineering checkpoint](RQ_EXECUTION_IMPLEMENTATION.md#frozen-binary-prediction-checkpoint-2026-12-03)
records the 1,186-test replay and the public example's repeat and threshold-only
revisions. The [Q16 input check](RQ_EXECUTION_IMPLEMENTATION.md#q16-input-feasibility-2026-12-03)
identifies which Kang captures support donor-held-out development. The subsequent
[Q16 pilot](Q16_KANG_DEVELOPMENT_PILOT.md) freezes all eight folds and compares
no change, training-donor mean response and a source-pinned scGen backend with
a tested compatibility bridge. scGen reduces RMSE relative to no change but
does not beat the mean-response baseline on either prespecified panel's mean
RMSE. Its whole-panel MAE and rank correlation improve, so this is no blanket
method ranking. Capture confounding, known-dataset development and overlapping
training folds limit interpretation. Next: audit an independent eligible
perturbation dataset and demonstrate reuse before extracting a general Q16 API;
do not tune on these scored donor responses and relabel that as fresh evaluation.

## Research orchestration vertical slice (2026-11-17)

The immediate goal is a reviewable path from an explicit research question to
existing computations and source-bound evidence, before adding more task catalog
entries. The [converged catalog](../CLAIM_EVIDENCE_MAP.md#rq-convergence-and-executable-boundary-2026-11-17)
keeps design coverage separate from executable support.

| Deliverable / owning files | Implemented boundary | Observable verification |
| --- | --- | --- |
| Versioned R/Q definitions and migration in `CLAIM_EVIDENCE_MAP.md` | 8R + custom / 18Q design target; no global historical renumbering | Explicit per-task evidence boundary, reference review and legacy bridge |
| `src/scLucid/research/contracts.py`, legacy Q1 example | Shared existing Q1 validation, unchanged numerical methods | Legacy example regression checks |
| `src/scLucid/research/runner.py`, `examples/02_key_api/research_run.py` | R-custom, declared reviews, input/support checks, coupled Q03/Q06, evidence report | Unsupported/missing inputs blocked; numerical parity and visible failures |
| `src/scLucid/research/store.py` | Content-addressed tables, code/input/parameter binding, reuse, immutable runs, disk inventory | Dependency invalidation, corruption detection, partial failure, direct/transitive reference protection |
| `validation/analysis/run_research_lee_pilot.py` | Frozen paired CRC input, baseline/repeat/parameter-change runs | Five tables match old output; selective recomputation; inputs/history preserved |

The first local pilot used 39,197 cells, 20 specimens and 10 paired patients.
It starts from the frozen reviewed score input, **not** from raw/QC counts. It
does not rerun annotation, authenticate author matrices independently, infer
malignancy or validate treatment response. The full existing Q1 denominator and
joint multiplicity family are preserved, including non-estimable state rows.

The run is a development integration/replay result. Independent scientific
performance remains `NOT_EVALUATED`. Generated specs, three run records, reports,
dependency inventory and verification are local under
`validation_outputs/work/research_vertical_slice_20261117_v1/`; later final-source
replays are recorded below. Artifacts are not committed datasets.

**Final-source verification:**
`validation_outputs/work/research_vertical_slice_20261117_verified/verification.json`
records PASS for the bounded replay. Its `research_spec.json` is the concrete
editable entrypoint; `store/runs/20261117T142329Z-b0101a7dbe59/report.md` is the
baseline report. Three runs share five unique computed nodes (140,516 bytes,
including node manifests; excludes run records and existing input). All five
legacy tables match within `rtol=1e-10, atol=1e-12`. There are 7 estimable and 5
non-estimable effect rows; none were dropped. The latter reflect the intentionally
T-cell-only fixed score, not five silently successful state comparisons.

The focused research/legacy-example suite passed **35 tests**. Repository
lightweight gates passed **101 tests, 1 skipped** (smoke, core/config and integration).
Source compile and focused fatal-error lint checks passed. These checks establish
the scoped engineering behavior only; the old scientific release gates are unchanged.
The final-source manifest matches the installed working-tree package. CLI plan
and inventory checks passed; MkDocs built successfully without link/anchor warnings.

Historical next steps at the end of the v0.1 pilot (the current execution scope
above supersedes their implementation status):

1. Register existing QC/preprocess persisted evidence and reviewed identity as
   immutable upstream references. Verify count/representation/annotation lineage
   on a real project before calling this a counts-to-R full-chain application.
2. Adapt a frozen Q05 program result into a Q06 measurement contract, preserving
   program definition, discovery cohort and evaluation role. Do not rerun NMF just
   to demonstrate dispatch or label N1–N5 as an implemented research adapter.
3. Add standalone Q03/Q06 branches and Q04 with explicit multiplicity/design
   contracts; only then broaden scheduling. Add interaction models separately.
4. Expand inventory to upstream AnnData/cluster artifacts and external manuscript
   pins before implementing deletion. Current inventory is disk usage, not RAM.
5. Switch public catalog/navigation once adapters and compatibility checks support
   the change; retain old IDs in historical provenance, not as a competing live UI.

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
- After the Stage D engineering work, the unchanged `paired_two_condition / 1`
  entrypoint was replayed on the frozen Kang and Lee specifications. The focused
  91-test Q1 suite and independent identity/denominator/raw-count-score/paired-effect/
  export-hash audits passed; both output tables matched their frozen prior values.
  Scientific performance remains NOT_EVALUATED. These are numerical/export replays
  on frozen historical inputs, not a QC/PP-to-Q1 handoff. Record:
  `validation_outputs/work/qc_preprocess_acceptance_20261111_stage_e_q1_regression_v1/`.
- GSE236581 has an audited development design: 15 CRC patients receiving
  neoadjuvant PD-1 monotherapy, 30 paired samples and 144,532 cells. The complete
  1,310,816,895-entry matrix now passes count/coordinate/gzip checks; all 975,275
  cell library sizes and detected-feature counts match the author metadata.
  The frozen T-lineage score and composition application have completed with
  independent numerical checks and the prespecified sensitivity analyses.
  Independent scientific evaluation remains unassigned.
- Existing QC/preprocess acceptance contracts and saved results remain unchanged;
  full scientific readiness has not been established by this document.

### QC/Preprocess acceptance checkpoint (2026-11-11)

- **Stage A technical baseline complete; scientific release blocked.** The
  current v1.2 contract covers 25 heads and 83 exact endpoint–dataset bindings.
  Sixty-eight bindings have no run; all 15 historical QC/Preprocess index rows
  have missing artifacts. Historical results, including two FAILs, are retained
  separately from current evidence availability. No historical PASS was restored
  as current evidence.
- Registry artifacts now require content, metric, contract, input/code and hash
  bindings. Full-head reports verify exact upstream bindings and contract hashes;
  maturity requires the complete report chain. QC and Preprocess module states
  are independent, the real-project UX gate remains shared, and Analysis is not
  promoted by this acceptance route.
- The run-local contract audit records unresolved metric mappings, candidate
  eligibility, exact sensitivity-variant binding, dataset aliases, data roles,
  real-project unit coverage and threshold-rationale gaps. It does not revise
  v1.2 or relax a criterion after an observed failure.
- **Stage B engineering persistence implemented.** Complete DecisionCard,
  concrete policy and RunEvidence sidecars support strict export, verification
  and reload. H5AD readback, relative links, completion records, joint-move and
  tamper tests cover QC→Preprocess linkage. Compact retains scientific evidence
  until the linked export verifies successfully.
- Stage B was exercised on a deterministic synthetic engineering fixture with
  persisted QC and Preprocess H5AD/bundle/delivery records and successful strict
  reload: `validation_outputs/work/qc_preprocess_acceptance_20261111_stage_b_v1/`.
  The focused persistence, compact, canonical-example and policy suite passed
  71 tests. The run is explicitly `ENGINEERING_PERSISTENCE_ONLY`.
- **Stage C executed engineering and development regression.** The QC/Preprocess
  engineering suite passed 692 tests with three skips. Candidate-assumption
  eligibility, exact preregistered sensitivity variants, per-project UX coverage,
  versioned metric/dataset semantics and input/code file hashes are now enforced.
  Three verified endpoint envelopes replaced their active index entries without
  duplicates; the previous index and a portable Stage A fixture are preserved.
- Mixology selector regret passed all three exact variants, but remains explicitly
  development-scoped. E-MTAB-2600 damage classification remains FAIL with zero
  damaged-cell recall; the scoped Kang doublet run remains REVIEW. At Stage C the
  83-binding state was 68 NOT_RUN, 12 MISSING_ARTIFACT, one development PASS, one
  FAIL and one REVIEW. No threshold was changed and no module was promoted.
- **Stage D completed a controlled/PBMC engineering work package.** Controlled QC
  passed input/policy contracts but retained simulation-only scalability; controlled
  Preprocess passed 19/19 execution checks and input/policy contracts but representative
  real-scale scalability remains BLOCKED. Canonical PBMC3K execution verified exact
  counts, read-only review, linked H5AD/bundle persistence and repeat-run agreement.
  Nine artifacts were validated before replacing active bindings: seven engineering
  PASS, one BLOCKED and one SIMULATION_PASS_NOT_EXTERNAL.
- At the Stage D checkpoint the 83-binding state was 65 NOT_RUN, 6 MISSING_ARTIFACT, eight PASS (seven
  engineering and one Mixology development), one FAIL, one REVIEW, one BLOCKED and
  one SIMULATION_PASS_NOT_EXTERNAL. All 12 available active artifacts were VALID then.
  The focused Stage D suite passed 88 tests; QC, Preprocess and Analysis remain REVIEW,
  and combined scientific release remains BLOCKED.
- **P1/P2 corrective revalidation completed without promoting the modules.** Strict
  envelope/native-artifact checks, content-bound apply output fingerprints, current-object
  compact identity, QC→PP lineage, module-local integrity, same-source sensitivity and
  source-linked UMI eligibility are now covered by negative regression tests. Ten
  rebound artifacts were VALID before activation; the index and verified candidate at that checkpoint
  had SHA-256 `6722321e2e5912dd7b1d40bdc0894930a725ff3777f6a66582e521d8d9f359f9`.
  Both candidate and activated report chains returned the expected exit 2; combined
  release remains BLOCKED.
- **Stage E now has an actual saved QC/PP→Q1 engineering chain.** The final controlled
  run executes six preregistered QC/PP variants on six paired synthetic donors, saves and
  reloads both stages, verifies lineage/output fingerprints, recomputes the declared score
  and independently audits sample/population counts, CLR, pairing, effects and export hashes.
  All six completed; all 24 effect rows were retained, including 12 degenerate-variance
  abundance results. No variant was selected. Identical Q1 estimates are expected for these
  discovery-only PP alternatives and zero-removal QC alternatives, not biological robustness
  evidence. The earlier incompatible residual/Scanpy-HVG failures remain in v1. Final record:
  `validation_outputs/work/qc_preprocess_acceptance_20261111_stage_e_q1_handoff_v3/`.
- **Follow-up review repairs and current-source PBMC rerun.** Full-head internal
  statuses, duplicate bindings and unresolved blockers now fail closed. Maturity uses
  each module's own artifact integrity; compact compares complete RunEvidence; absent
  `X` with valid counts survives apply and evidence roundtrip. Reloaded H5AD arrays are
  normalized only for evidence comparison; unknown or changed records are retained.
  The final focused suite passed 242 tests. Three stale PBMC bindings were replaced only after a fresh canonical run,
  repeat, readback and artifact validation. Input/representation and execution passed;
  scalability is now FAIL because HVG input diagnosis densifies the full 2,700 × 32,738
  matrix on each apply. The failure was retained without changing the threshold.
  Current totals: **65 NOT_RUN, 6 MISSING_ARTIFACT, 7 PASS, 2 FAIL, 1 REVIEW, 1 BLOCKED,
  1 SIMULATION_PASS_NOT_EXTERNAL**. Twelve available artifacts validate; all four
  report-chain commands return the expected BLOCKED exit 2. Record:
  `validation_outputs/work/qc_preprocess_acceptance_20261111_review_fixes_v3/execution_summary.json`.
  The prior startup/audit failures remain in `.../qc_preprocess_acceptance_20261111_review_fixes_v1/`.
  Next bounded engineering work is sparse HVG input diagnosis and its affected rerun;
  independent scientific evaluation and three-project UX acceptance remain outstanding.
- Runs: `validation_outputs/work/qc_preprocess_acceptance_20261111_stage_a_v1/`,
  `.../qc_preprocess_acceptance_20261111_stage_b_v1/`,
  `.../qc_preprocess_acceptance_20261111_stage_c_v1/`,
  `.../qc_preprocess_acceptance_20261111_stage_d_v1/`,
  `.../qc_preprocess_acceptance_20261111_p1_p2_rebind_v3/`, and
  `.../qc_preprocess_acceptance_20261111_stage_e_q1_handoff_v3/`. These checks do not establish
  biological reliability across the required portfolio, independent performance,
  real-project usability or scientific `CORE` status. Next work is independent
  evaluation and failure-driven endpoint completion, not broader task expansion.

## Phased manuscript development plan (2026-11-02)

The development target is a question-driven tumor research framework with a
claim set suitable for evaluation against Genome Biology / Nature Communications
methods and software papers. These are intended venues, not an assessment of
current submission readiness. The sequence below operationalizes M0–M4; it does
not create a second milestone system or restart the completed local preview.

The 2026-11-03 catalog discussion qualifies the initial Q1-centered manuscript
recommendation: Q1 remains the leading executable pilot candidate, while the
primary paper question is selected after M0 literature calibration and data
feasibility. For a Q1-centered application, Q4 can supply program features when
justified and Q2 can add a bounded ecosystem question when supported by the
data. Q1 can begin with prespecified existing signatures. De novo programs,
all six catalog questions, pan-cancer coverage and human–mouse transport are
not prerequisites for that first task. A program-discovery or ecosystem claim
does require its own evaluation if included.

### Existing work to reuse

- The five initial-preview stages have saved acceptance records under
  `validation_outputs/initial_preview_20261005/`. They document the scoped
  notebook path, real-data handoff, Q1 application/reuse and packaging.
- GSE236581 and Lee CRC have already informed development. Their existing runs
  can supply development/application evidence, not a newly independent final
  test of choices made using those results. Lee tumor/adjacent-normal reuse is
  not treatment-response replication; Kang remains a technical control.
- Q4 N0–N5 provides bounded implementation and reuse evidence. Independent
  biological recurrence/transport is unresolved. Q2 remains a prototype with
  synthetic checks and no independent real-cohort validation.
- The acceptance files were read back on 2026-11-02 for planning. This is not a
  replay against all current source changes. Reuse still-applicable evidence;
  rerun affected checks when code, data, environment or the claimed use changes.

### Remaining sequence and exit decisions

The table below defines the manuscript sequence. The
[2026-11-10 checkpoint](#m0-checkpoint-2026-11-10) records completed literature
and catalog-design work within M0; M0 as a whole remains open. The existing
foundation is credited in the second step; no new method or benchmark is asserted.

| Step / milestone | Work and concrete deliverable | Exit decision |
| --- | --- | --- |
| 1 / M0: calibrate the catalog, then select the contribution and data roles | Build a representative literature-paradigm matrix, review Q1–Q6 coverage and question composition, then select one primary tumor question and main comparative contribution in the existing claim map. Specify competing workflows, endpoints and a falsifier. Audit development, independent-test, orthogonal-reference and usability roles, including patient/study/reference-model overlap. | The question follows the literature and feasible inputs; catalog decisions and remaining gaps are explicit; the increment, competent comparator and independent evaluation route are defined or the intended claim is narrowed. |
| 2 / M1: complete the research-question module | Reuse the notebook foundation and applicable Q1 components to deliver a coherent question → design → analysis → linked tables/figures → interpretation route for the task selected in M0. Fix only gaps affecting that task. Use fixed signatures where adequate; connect existing Q4 outputs if de novo programs are needed. | The supported task runs from declared inputs on development data and can be reused through configuration. Units, denominators, missingness, effects, sensitivity and figure sources agree; remaining unsupported designs are explicit. |
| 3 / early M3: test the proposed increment on development resources | Run a bounded controlled/semi-synthetic comparison, competent standard/expert workflow and same-backend component ablations. Evaluate relevant error/bias/coverage/power, fragile-result detection and accepted-result coverage; retain simple baselines and compute/review costs. | Decide whether evidence justifies broader evaluation, requires a specific revision or supports only a narrower software contribution. This is development evidence; a negative result is not repaired by changing the final-test endpoint after inspection. |
| 4 / M2: add the bounded ecosystem application | Where relevant to the selected paper and feasible, connect eligible Q1/Q4 features to one prespecified malignant-state/TME question. Compare composition-only summaries with added state/program information; examine shared drivers, denominator effects and biological-unit dependence. | The application is interpretable and its incremental question is evaluable. If inputs are inadequate, omit/defer the Q2 claim and retain the selected core task. A null or nonreplicating relationship remains a valid result. New components receive development checks before final testing. |
| 5 / M3: freeze and independently evaluate | Freeze the selected task, code, feature/program definitions, comparators, endpoints and analysis rules before final testing. Run the independent task comparison, source-linked tumor application/replication and a separate usability evaluation. Add protein, genetic, spatial or perturbation support only for the claim it addresses. | Quantify benefits, uncertainty, nonreplication, coverage and practical costs in the stated intended-use scope. Failed external evaluation narrows the claim; revisions informed by that test require a new untouched confirmation resource for a renewed independent claim. |
| 6 / M4: package the supported paper | Build the manuscript and figures from the supported claims, provide source data, benchmark scripts, versioned environments and a reproducible task walkthrough. Recheck affected installation, notebook, API and scientific behavior; complete release gates applicable to promoted capabilities. | A second analyst can reproduce the claimed outputs from the declared release candidate, and every manuscript claim maps to inspectable evidence. Select the journal from the resulting contribution; submission/publication remains a separate action. |

The early M3 comparison intentionally precedes the optional M2 expansion. This
tests the value of the central design before investing in a larger application.
Data discovery and external-reference acquisition can proceed during module
development, but final-test outcomes remain outside tuning. Record development
application findings separately from frozen independent tests.

### Immediate next assignment: M0 contribution and evaluation specification

The discussion recorded on 2026-11-03 changed the order within M0 without
creating a new milestone system. Six
[catalog-calibration seeds](../CLAIM_EVIDENCE_MAP.md#literature-calibration-record-2026-11-03)
started the work. The requirements below remain the exit criteria; progress
against them is recorded in the 2026-11-10 checkpoint rather than inferred from
the presence of a paper or an executable helper.

1. **Build the representative corpus.** Start with approximately 20–30 primary
   studies from 2024 through the recorded search cutoff in 2026, covering
   treatment, progression/metastasis, ecosystem organization, plasticity and
   clinical translation. Use Nature, Nature Cancer, Cancer Cell, Cancer Research,
   Cell and other relevant journals; add earlier foundational work as needed.
   Record search sources/date, selection rules and exclusions, and sample across
   cancer types and study designs. The count is a work estimate, not a quota or
   proof of comprehensive coverage. Do not infer field-wide frequencies from
   a purposive sample. Appraise the original design and evidence, not journal
   reputation alone.
2. **Extract the research-paradigm matrix.** For each study record the primary
   question, sampling/comparison design, independent unit, essential inputs,
   analytical steps, single-cell contribution, research outputs, additional
   validation, limitations and reusable components. Distinguish abstract-level
   checks from full-text extraction; use the latter for definitive task designs.
   Keep source citations and extraction detail with the existing claim map.
3. **Review the catalog.** Record which entries to retain, refine, compose or
   consider adding, preserving Q1–Q6 IDs and existing maturity evidence. Evaluate
   the proposed progression/metastasis, functional-driver/vulnerability and
   clinical-translation gaps. For each question separate the scRNA-seq-plus-
   metadata version from extensions requiring other evidence, and map current
   implementation versus gaps. No candidate becomes a new module by appearing
   in the literature alone.
4. **Select the paper question, contribution and feasible data roles.** Compare
   close published workflows on question/design support, outputs and demonstrated
   evidence. Combine scientific value, reuse needs, available data and a
   testable increment; retain Q1 as the leading executable candidate rather
   than a predetermined paper topic. Define a main claim, endpoint, comparator,
   ablation, falsifier and meaningful benefit/cost boundary on development
   resources. Evaluate C1/C2 as existing hypotheses and C3 as separately measured
   usability; explicitly specify any alternative claim selected by the review.
   Complete the development/test/orthogonal/usability overlap audit, including
   independent patients, matching contrasts, population/program coverage and
   access. Missing metadata cannot be supplied by assuming a paper's overall
   cohort matches a local file. Data-access reconnaissance can proceed during
   literature review, with final selection after both are adequate.

M0 ends with a source-linked paradigm matrix, reviewed catalog decisions,
selected question/contribution, comparator/endpoint plan and data-role
assignment in the existing records. The 2026-11-10 checkpoint advances the
literature and design components; it does not complete M0, assign a final
independent cohort or start a benchmark.
Statistical correctness alone is supporting evidence unless a comparative
methodological improvement is demonstrated.
Calendar, compute and experimental estimates follow that audit. There is no
fixed cancer count, cell count, figure count or required positive biological
finding. Design-required adjusted/repeated-measures analyses are added only
when justified; the current two-condition interfaces do not imply such support.

### M0 checkpoint (2026-11-10)

**State:** literature/design checkpoint complete within its stated access
scope; **M0 remains in progress**. No new analysis, independent validation or
release acceptance ran. The
[matrix](../M0_LITERATURE_PARADIGM_MATRIX_20261110.md) contains 20 primary-study
examples (one is a proteogenomic translational-support example), six additional
method comparators, source-access levels and search/exclusion provenance.

| M0 component | Observed progress | Remaining requirement |
| --- | --- | --- |
| Representative corpus | 20 examples: nine direct-section, seven indexed-section and four abstract-only reads; corrections/version differences recorded | This is not full-text appraisal of every article/supplement or comprehensive coverage. Reopen primary material when a specific design depends on uninspected details. |
| Catalog decisions | Q1–Q6 retained; study-design and figure roles added; plasticity composition and E1/E2 specified as candidates | No new task implementation or maturity promotion follows from these definitions. |
| Development task | Q1 paired treatment-associated composition and fixed within-population score changes selected for the next bounded development specification | Main paper claim and final evaluation scope remain conditional on independent-data feasibility and comparative benefit. |
| Contribution and comparators | C2 sensitivity/evidence-handoff increment is a candidate to test; C1 correctness is required support, C3 practical reuse is separately measurable; competent workflows and same-backend ablations specified in the claim map | Numeric margins, scenario distribution, frozen feature definitions and independent endpoint protocol still need development calibration and a final freeze. |
| Data roles | Existing development/reuse/control roles reconfirmed; two longitudinal candidates screened for access/design | Untouched final cohort, orthogonal reference and independent usability roles remain unassigned. |

#### Current implementation and evidence audit

The source inspection confirms that the Q1 example accepts `welch`/`paired_t`
only and rejects unsupported covariate fields. A separate
`compare_paired_changes` helper already computes two-visit patient changes and
compares two groups; it is not a general adjusted/multi-visit model and is not
connected to the Q1 entrypoint. Q2 and Q4 retain their bounded prototype scopes.

The Q1 entrypoint now labels and validates `independent_two_condition` v1 and
`paired_two_condition` v1, records the resolved branch in run/figure outputs,
and retains old specifications through an explicitly labeled method mapping.
This is execution-scope enforcement; it adds no estimator or supported clinical
design. The [branch table](../CLAIM_EVIDENCE_MAP.md#q1-task-card-paired-treatment-associated-change-02-draft-2026-11-10)
is the current support reference. Historical run records are not rewritten.

The existing `tumor/evolution/trajectory.py` helper normalizes distance from a
root cell in an embedding (UMAP by default). Its existence does not establish
a branch, velocity, fate or validated plasticity workflow. No such new task was
promoted or implemented during this checkpoint.

The follow-up module/API audit in `docs/dev/API_TRIAGE.md` (2026-11-10)
retains shared computation and records targeted contract, interpretation and
compatibility findings. Those fixes have not been executed. Select remediation
by the paths a task actually consumes; broad namespace or package cleanup is
not a prerequisite for completing M0.

Historical preview and Q4 acceptance records are locally readable. The full
release tree `validation_outputs/current/` is still absent. A whole-file hash
change in `analysis/scoring.py` was compared against the exact frozen entry in
`validation_outputs/initial_preview_20261005/step5/sclucid-preview-source.zip`:
the archived hash matches the GSE236581 acceptance binding, and the only changed
top-level function is `score_by_gene_sets` (additional provenance metadata),
which is not used by that frozen Q1 numerical path. This resolves that specific
source-change concern; it is not a fresh run or full environment/output audit.
The nine Python files bound by the latest Q4 N5 stability acceptance also match
their recorded hashes. Historical pass states retain their original scope/date.

#### Data-role assignment and candidate disposition

| Resource | Role for this task | Evidence and limits |
| --- | --- | --- |
| GSE236581 | Development/application, not untouched evaluation | Frozen 15-patient/30-sample paired CRC subset and existing verification record are readable. Pre/post sampling method is imbalanced; fixed T score may mix substates. Whole-paper mixed diagnosis/treatment metadata must not replace subset eligibility. |
| Lee CRC / GSE132465 | Cross-project configuration reuse and Q4 development | Q1 tumor/adjacent reuse is not treatment-response replication. Later N5 checks matched author annotations and a bounded count probe; this is not full official-matrix identity verification. |
| Kang / GSE96583 | Non-tumor execution/numerical control | Existing eight-donor paired example; capture and condition coincide. Not an external tumor-performance cohort. |
| Moncada / GSE111672 | Q4 development | Local two-patient subset, not the full registered study; candidate labels and too few units for the Q2 handoff do not establish biological recurrence. |
| A08 ESCC / HRA003591 | Candidate design-stress example; no holdout assignment | Primary report has only five matched scRNA patients; access is restricted and response/metadata workbook has not been parsed. |
| A05 NeoLetExe / EGAS50000001362 | Candidate longitudinal portability study; no holdout assignment | Three visits and treatment-sequence crossover require different modeling from a simple paired treatment contrast; public count-page statement is not a verified usable download. |
| Untouched final evaluation / orthogonal reference / independent usability | Unassigned | Requires actual eligibility, access, patient/study/reference overlap and intended-use matching. A new accession alone cannot fill these roles. |

Local evidence anchors are the existing
`validation_outputs/initial_preview_20261005/step3/q1_application/complete_final/verification.json`,
`validation_outputs/nmf_n5_20261014/acceptance.json` and
`validation_outputs/nmf_n5_stability_20261014/acceptance.json`. They are not
public availability claims. A prior registry role such as
`external_tumor_generalization` does not override later development use for the
present claim. Frozen references/atlases can also contain nominally external
patients, so textual ID disjointness alone is insufficient.

#### Next bounded action and exit decision

Catalog definition is adequate for the next bounded implementation. Concentrate
on an evaluable **Q1 paired-two-condition v1** loop; Q1 is the next development
task, C2 is a candidate increment, and neither is a frozen paper conclusion.
The subsequent user-requested [Q1–Q9 card completion](../CLAIM_EVIDENCE_MAP.md#task-card-navigation)
provides all six contract fields for every question. This supersedes the earlier
choice to defer card drafting; it does not schedule all nine implementations.
Q7–Q9 remain planned. Project-specific data roles, numerical endpoints and
acceptance margins still require a freeze before evaluation; the Q1 priority
and M0 exit requirements are unchanged.

| Contract stage | Concrete next work / existing function chain | Completion evidence |
| --- | --- | --- |
| Target quantity | Fix target-minus-reference abundance CLR and fixed within-population score changes, population universe, eligible patient set per endpoint, uncertainty and multiplicity family | Versioned endpoint definitions; measured zero and unmeasurable state remain distinct. These are association estimands, not causal treatment effects. |
| Eligible design and data roles | Audit actual candidate patient/specimen/visit mappings, treatment/response timing, site, assay, missingness, feature coverage and patient/study/reference overlap; distinguish same-context replication from transport | Source-linked role assignment for development, untouched evaluation, orthogonal evidence and independent usability as required by the selected claim; missing roles remain unassigned, not filled by accession labels |
| Function chain | Existing `q1_composition_state.py`: `validate_spec` → `validate_sample_metadata` → `build_population_features` → `compare_population_features` (shared `compare_sample_scores`) → `leave_one_unit_out_scores` → source/figure/run export | Replay the selected branch with frozen inputs and settings; repair only failures on this chain. State scores must already be defined/computed upstream; no implicit scoring, annotation or new response model. |
| Outputs | Existing `sample_design.csv`, `population_features.csv`, `abundance_state_effects.csv`, `sensitivity_*.csv`, specification, figures/legends and `run.json` | Account for all declared endpoints, eligible units, missingness, failures, branch/version and source bindings; execution status stays separate from scientific acceptance |
| Validation and freeze | Competent patient-level workflow plus same-backend component ablation; prespecified composition-only/state-only/null controls for C1; C2 sensitivity flags evaluated against independent reliability evidence, with false alarms and retained-result coverage; C3 effort measured separately | On development data, freeze scenarios, comparator settings, diagnostic rules, numerical endpoint formulas, meaningful benefit/cost margins and uncertainty procedure before inspecting final-test outcomes. Record why each margin matters; do not invent a universal cutoff. |
| Stop rule | Do not start final evaluation while required data roles, overlap audit, endpoint/comparator definitions or margins remain open; do not choose a workflow by its best significance | If no suitable evaluation route exists, explicitly narrow the claim or stop that claim. If C2 flags are uninformative or gains require deferring essentially all results, reject C2 rather than expand the catalog. |

The next unresolved action is the candidate-data eligibility/overlap audit,
followed by development calibration and protocol freeze. The function chain
already exists; labeling its branches is not completion of that evaluation.
Connect the two-visit group-change helper or add a model only if the selected
question and eligible data require it. Use the existing data-role table above
and [C1–C3 comparison plan](../CLAIM_EVIDENCE_MAP.md#bounded-evaluation-design-after-catalog-review-2026-11-10)
as the owning records, without creating another positioning document.

M0 can close only when the independent evaluation route and data roles are
adequate for the selected claim, or the claim is explicitly narrowed to an
evaluable software/reuse contribution with its own evidence plan. The current
checkpoint does not silently satisfy that remaining gate.

### Translational catalog follow-up (2026-11-10)

The user's follow-up makes the earlier E1/E2 exits visible in the main catalog
as **planned Q7 / target prioritization** and **planned Q9 / clinical-cohort
transport and evaluation**, and adds **planned Q8 / perturbation response and
intervention prioritization**. Q1–Q6 identities are retained. E1/E2 remain
historical aliases; the original M0 corpus and its access counts are unchanged.
The targeted literature addendum is a separate supporting record.

This is a product-design update. It does not change existing maturity gates,
complete M0, assign independent evaluation data or implement any of the three
tasks. Virtual-cell methods are candidate optional Q8 adapters. Existing
therapy-signature scores do not establish this capability.

Define task inputs, outputs, evidence and module handoffs before individual
function changes. For translational development, begin with Q7 candidate
evidence tables or Q9 frozen-feature transport where appropriate data actually
exist; a Q8 prototype first needs one supported perturbation context, explicit
controls, simple baselines and a frozen evaluation split. New-patient or new-
tissue transfer is a separate claim. Backend diversity and foundation-model
training are not entry requirements.

Measured evidence and predictions must remain distinguishable through
QC/preprocess, state/program definition, model input and saved output. Preserve
unresolved upstream risks through save/reload. Q6 can inform biological-model
selection, while Q9 can proceed independently of Q8. Candidate prediction is
not independent functional or clinical confirmation.

These planned exits do not require every project or the first paper to cover
all nine questions. The active task and available evidence continue to govern
implementation scope; fixes affecting those paths take priority over broad
package reorganization.

### Research-entry plan

**2026-11-11 scope:** clarify the product, preserve Q1–Q9, define R01/R02 cards
and plan their evaluation. This update executes no new data analysis, package
installation, benchmark or external publication. R03–R06 are overview entries;
neither spatial/repertoire/perturbation expansion nor a general routing engine
is an automatic consequence of the cards.

Canonical definitions: [strategy](../SCLUCID_STRATEGIC_IMPLEMENTATION_PLAN.md#research-entry-design-and-task-composition-2026-11-11)
and [entry cards/evidence checks](../CLAIM_EVIDENCE_MAP.md#research-entry-cards).
The schedule below refines existing milestones rather than introducing a new
milestone hierarchy. Execution owners and dates are not assigned here.

| Existing milestone / bounded work | Inputs and dependency | Deliverable in existing records | Observable completion / status |
| --- | --- | --- | --- |
| M0 · Entry definitions | Two discussion rounds; current task cards and executable branch scope | Strategy/README wording; R01/R02 v0.1 cards and R03–R06 overview in the claim map | Documentation drafted in this update; no automated routing or usability acceptance claimed |
| M0 · Case and evaluation specification | Actual patient/site/time/assay/identity/label audit; existing development and reuse records; candidate-data and overlap audit still required | Instantiated R01/R02 question/design mapping linked from this roadmap's data-role record; frozen case/diagnostic/comparator specification before evaluation | One eligible primary branch or an explicit narrower question; discovery, development, untouched evaluation and any orthogonal/usability roles distinguished. Pending |
| M1 · One complete entry-to-evidence case | Eligible specification; intact, compatible existing results or a scoped execution if genuinely needed | Question → eligibility → Q choice → sample-level source tables/figures → alternatives, limitations and next evidence, linked to the existing case/run manifest | All steps traceable; implemented, manual and planned steps labeled; both a valid analysis and an unanswerable/reframed scenario inspectable. Pending as an entry-card demonstration; prior Q1 execution remains complete |
| M3 · Second-context reuse and user evaluation | Frozen cards/rules; a different research context; user/analyst not involved in their design; independent data if making a scientific generalization claim | Evaluation evidence linked from the existing C1–C3/data-role records; measured decisions, errors, completion and active effort | Appropriate routing and stopping, valid-result retention, interpretation quality and task-specific edits evaluated against a competent workflow. No benefit threshold invented after results. Pending |
| M2/M4 · Conditional extension and supported delivery | A repeated, demonstrated unmet need after bounded evaluation; applicable module release gates | Only required shared behavior, revised cards and evidence-supported release scope | Extend spatial, repertoire, perturbation or clinical models only with a distinct question, inputs and evaluation route; otherwise retain the narrower scope. Not scheduled |

Immediate order: (1) instantiate R01/R02 against current development-case
metadata and source artifacts; (2) finish the candidate eligibility/overlap audit
and freeze the bounded comparison; (3) demonstrate one complete case, then assess
second-context reuse. Reuse earlier results only when their input, feature,
code and provenance bindings remain suitable; the card update itself does not
justify rerunning them. DSRCT, CosMx and other own projects are candidate contexts,
not assigned execution datasets. Existing Lee reuse is not automatically new
independent scientific or unassisted-user evidence.

Evaluation should distinguish three questions:

- Can a new user identify an eligible design and an unanswerable or unsupported
  branch without the developer supplying the missing scientific reasoning?
- Do the checks detect specified design/interpretation failures while retaining
  valid usable results? Count false alarms, unnecessary stops and incorrect
  confident conclusions, not just the number of warnings produced.
- Does reuse reduce total active effort at comparable result quality, including
  setup, configuration, interpretation and review? A successful rerun alone
  does not answer this question.

These endpoints refine the existing candidate C1 correctness, C2 sensitivity/
evidence usefulness and C3 practical-effort hypotheses; they are not new proven
contributions. Calibrate and freeze scenarios, scoring, comparator, benefit/cost
margins and uncertainty before final evaluation. Preserve supported negative or
inconclusive outcomes. If a card requires bespoke developer interpretation in
each project, revise or narrow it before expanding the catalog. If C2/C3 show
no useful increment, report that result rather than adding methods to rescue it.
M0's independent-evaluation requirements and all existing release gates remain.

### Scope control while completing the paper

Keep the stepwise notebooks, shared computational implementations and visible
scientific decisions. Repair QC/preprocessing/annotation issues that affect
the selected task while preserving their full scientific acceptance records.
Unrelated cleanup, new wrapper families, general agent orchestration and wider
Q3/Q5/Q6 implementation stay outside this manuscript sequence unless M0 exposes
a concrete need. Narrowing the paper does not waive existing release gates or
upgrade exploratory modules. If only practical reuse benefits survive the
comparison, retain that contribution and reassess the manuscript target.

## Development operating logic (2026-11-12)

This section is the default working contract for all development under the
current positioning. It organizes how work is scoped, executed and closed; it
does not add milestones, change claim definitions or relax any gate.

### Organizing principle

Work is bounded by **claims** (the T1/T2/T3 tiers and C1–C3 candidate
contributions in the claim map), executed as **question-sliced vertical
cuts**, and closed only by **recorded evidence** — never by code completion
alone. The old module-by-module sequence (perfect QC, then preprocess, then
analysis) is superseded: product value lives in the connections between
layers (eligibility checks, unit/denominator consistency, RunEvidence
handoffs, sensitivity feedback), so the work unit must cross the layers.

A vertical cut is one closure of:

```text
question instantiation -> design/eligibility check -> shared function chain
  -> sample-level evidence tables -> sensitivity/alternatives
  -> interpretation boundary, including non-estimable branches
```

The existing package modules remain the shared implementation layer beneath
the cut. Two tracks run in parallel: **task prototypes** (the cuts) and
**reliability repair** (fixes the cuts demonstrate are necessary), per the
[scheduling rule](#scheduling-and-gate-semantics).

### Work-item lifecycle

1. **Bound.** Name the Q entry and branch it serves, the claim tier it
   inherits, and the evidence level that tier owes. If these cannot be
   stated, the item is out of scope.
2. **Cut.** Assemble the closure in a project-side example from existing
   functions, keeping parameters, diagnostics and scientific choices
   visible. Do not design new public APIs upfront.
3. **Triage failures.** Every failure on the cut is one of:
   - *Design blocker* (confounding, unidentifiable contrast, missing
     pairing): not a code defect. Record the branch as non-estimable; that
     is a legitimate outcome.
   - *Implementation defect* (wrong arithmetic, contract fails to reject an
     illegal input): repair on the reliability track, then replay affected
     frozen checks.
   - *Unsupported branch* (the question needs a design the chain does not
     serve, e.g. an adjusted multi-visit model): do not implement by
     default. Extend only when the selected question plus audited eligible
     data actually require it.
   Repair only demonstrated blockers on paths the selected task consumes;
   record everything else without acting on it.
4. **Archive evidence.** Execution status and scientific acceptance are
   recorded separately, with input, source-hash and branch/version bindings
   (the acceptance/verification record pattern of the preview and N5 runs).
   A runnable example, checked arithmetic or cross-project reuse is never
   relabeled `Validated`.
5. **Decide.** Behavior repeated across projects is extracted into a shared
   API only after reuse is demonstrated. Evidence that meets the frozen
   protocol closes the item; evidence that does not narrows the claim, and
   the narrowing is itself the recorded result.

### Per-function accuracy burden

The claim tier sets the debt; the same function never owes more:

- **T1 (QC/preprocess decision points):** preregistered endpoints, the
  locked acceptance contract and the full dataset portfolio.
- **T2 (supporting analyses):** enforced inference contracts, correct units,
  denominators and fail-closed metadata/contrast handling. No external
  accuracy benchmark is owed.
- **T3 (convenience surface):** engineering tests only.

Within its tier, each function is verified on four levels: unit tests;
invariant/property checks (input immutability, unit and denominator
semantics); numerical reference comparison against a pinned published
backend or hand-checked values where a reference exists; and frozen replay
(re-execution on frozen inputs and settings with source-hash binding).
Replay is the only mechanism that distinguishes "the code is done" from
"the result still holds" after source, data or environment changes.

### Feedback between tasks and modules

The handshake surface is the decision layer's RunEvidence and review
contracts. The research handoff is adapted onto the existing QC/preprocess
RunEvidence pattern; no competing class or parallel evidence schema is
created. Failures flow from task executions to the reliability track
through the triage rule above, and reliability repairs flow back through
regression replay of the affected frozen checks. Task records must preserve
unresolved upstream risks across save/reload, and task-level status never
promotes or demotes a module-level gate.

### Benchmark discipline

Comparative evaluation runs in two stages with a hard boundary:

1. **Development calibration** (early M3): on development resources,
   calibrate and freeze scenarios, comparator settings, endpoint formulas,
   diagnostic rules and meaningful benefit/cost margins, each with a stated
   reason. Ablations and null/composition-only/state-only controls belong
   here.
2. **Frozen final testing** (M3): only after the freeze, on untouched,
   role-assigned data. A final-test failure narrows the claim; it is never
   repaired by revising the endpoint after inspecting the outcome.

A flag set that defers essentially all valid results, or a reuse gain that
requires bespoke developer interpretation per project, is a negative C2/C3
result to report — not a signal to add methods or expand the catalog.

### Explicit non-goals

No general workflow language, universal task engine or ontology platform; no
upfront module redesign or directory migration; no new Q implementations
beyond the scheduled bounded work; no automatic routers or agent
orchestration as scientific evidence; no maturity relabeling from
documentation, labeling, execution scope or scheduling changes. The phase
files remain topic references; this logic and the claim map govern what is
actually built.

## Next bounded work: malignant expression programs

The following N0–N5 record describes the program work already undertaken and
its remaining scientific limits. Current manuscript scheduling is owned by the
[phased plan above](#phased-manuscript-development-plan-2026-11-02).

The initial 2026-10-14 audit found ordinary NMF in CNV and specialized tool workflows,
plus reusable scoring/sample-feature support, but no malignant single-cell
cNMF or cross-patient meta-program implementation. The
archived Phase 4 design and acceptance plan (`docs/archive/roadmap_phases/PHASE_4_TUMOR_INTERPRETATION_CASE_STUDIES.md`)
retains both single-specimen discovery followed by patient-level matching and
joint patient-balanced discovery followed by frozen-basis projection. Q4 supplies
versioned program features to Q1/Q2; it does not replace their statistical units
or independent-evidence requirements.

Execution order: N0 contract/data/backend audit → N1 single-specimen engine →
N2 joint path and N3 cross-patient meta-programs → N4 annotation/Q1/Q2 handoff →
N5 distinct-project reuse and independent evaluation. N3 can start from N1 without
waiting for N2. Detailed deliverables, dependencies and acceptance are owned by
Phase 4; the [claim map](../CLAIM_EVIDENCE_MAP.md#q4-specification-recurrent-malignant-expression-programs)
owns the scientific specification. This is the next scoped tumor work item,
not authorization for the deferred broader methods backlog.

Current status: **N0–N4 scoped engineering acceptance complete**. The experimental
single-specimen implementation, pinned author backend, reference checks and
Moncada PDAC-A execution/replay are described in the
archived N0/N1 record (`docs/archive/roadmap_phases/PHASE_4_TUMOR_INTERPRETATION_CASE_STUDIES.md`).
Patient-balanced joint discovery, frozen projection and private-preserving
meta-program matching are described in the
archived N2/N3 record (`docs/archive/roadmap_phases/PHASE_4_TUMOR_INTERPRETATION_CASE_STUDIES.md`).
The two-patient pilot yields no recurrent candidate at cosine 0.85, and its
LOO residuals do not support reliable transport. Frozen annotation/ORA and
specimen-level Q1/Q2 handoff are described in the
archived N4 record (`docs/archive/roadmap_phases/PHASE_4_TUMOR_INTERPRETATION_CASE_STUDIES.md`).
N5 now adds bounded Lee CRC reuse of both paths and frozen dictionaries; see the
archived N5 record (`docs/archive/roadmap_phases/PHASE_4_TUMOR_INTERPRETATION_CASE_STUDIES.md`).
Official annotation/count-probe checks support input compatibility. Candidate
tumor epithelial labels lack independent malignancy evidence; CRC held-out
patients are within-study, and PDAC-to-CRC projection is a cross-organ stress
test. Independent biology, stable API promotion and release gates remain open.
The archived N5 stability extension (`docs/archive/roadmap_phases/PHASE_4_TUMOR_INTERPRETATION_CASE_STUDIES.md`)
adds opt-in retention of measured all-zero genes, independent sampling/optimizer
seeds and 94 fixed-panel configurations. All runs complete, but basis/activity
sensitivity persists; balancing is not a universal numerical-stability guarantee.

## Initial usable preview

The scoped delivery recorded here is a **usable research preview**: a researcher can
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
| M0: catalog, scope and data | Build the literature-paradigm matrix, review the catalog, then select the application question, contribution and development/independent-test roles | Source-linked catalog decisions; unit/contrast/assay/annotation/overlap manifest; feasible comparison or explicit stop; justified comparator and endpoint plan | 1, 4, 5 |
| M1: selected task pilot (Q1 candidate) | Reuse existing APIs and notebook foundation; for Q1, connect composition and within-population estimates, supported paired effects and linked figures; fix only demonstrated blockers | End-to-end source-linked result for the selected question; relevant design/statistical checks; failure examples; recorded analyst interventions | 1, 3, 4; task-relevant 2 |
| M2: bounded Q2 extension where justified | Reuse sample summaries for co-variation and sensitivity when relevant to the selected paper; compare composition-only with added state information | Denominator and shared-driver audit; patient-level stability; network/distribution/source tables agree; no forced ecotypes; defer if unsupported | 4, 5; task-relevant 2/3 |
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

## Topic work plans (archived)

These historical topic phase notes are archived under `docs/archive/roadmap_phases/` and superseded for active sprint execution by [Design Freeze Charter](../DESIGN_FREEZE.md) and [M0 R04 Sprint Lock](M0_R04_SPRINT_LOCK.md):

- Phase 1: Core API And Contracts (`docs/archive/roadmap_phases/PHASE_1_CORE_API_AND_CONTRACTS.md`)
- Phase 2: QC Evidence Benchmark (`docs/archive/roadmap_phases/PHASE_2_QC_EVIDENCE_BENCHMARK.md`)
- Phase 3: Preprocess Analysis Validation (`docs/archive/roadmap_phases/PHASE_3_PREPROCESS_ANALYSIS_VALIDATION.md`)
- Phase 4: Tumor Research Tasks (`docs/archive/roadmap_phases/PHASE_4_TUMOR_INTERPRETATION_CASE_STUDIES.md`)
- Phase 5: Ecosystem Relationships (`docs/archive/roadmap_phases/PHASE_5_TUMOR_ECOSYSTEM_MODELING.md`)
- Phase 6: Knowledge Evidence Infrastructure (`docs/archive/roadmap_phases/PHASE_6_KNOWLEDGE_EVIDENCE_INFRASTRUCTURE.md`)
- Phase 7: Support Evidence And R/Python Parity (`docs/archive/roadmap_phases/PHASE_7_SUPPORT_EVIDENCE_AND_R_PYTHON_PARITY.md`)
- Phase 8: Release And Manuscript (`docs/archive/roadmap_phases/PHASE_8_RELEASE_MANUSCRIPT_AND_SUBMISSION.md`)

Phase 6/7 resources are added only when the chosen task needs them. Retained
phase estimates and candidate checklists do not override this schedule or the
machine-readable validation contracts.
