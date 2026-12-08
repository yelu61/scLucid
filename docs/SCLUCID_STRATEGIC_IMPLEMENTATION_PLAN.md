# scLucid Strategic Implementation Plan

**Updated**: 2026-12-03 (36 registered adapters across 17 Q families; full-gene Q04→Q07 extension, sample-count input and source-bound research figures; scientific validation unchanged).
**Status**: current design and development direction; implemented prototypes and scientific validation have distinct status in the claim map.
**Execution order**: [Roadmap](roadmap/index.md).
**Claims and scenarios**: [Claim–Evidence Map](CLAIM_EVIDENCE_MAP.md).

The [initial usable preview](roadmap/index.md#initial-usable-preview) records
the completed scoped local delivery of the stepwise foundation and a worked Q1
task, with its documented limitations. The
[phased manuscript plan](roadmap/index.md#phased-manuscript-development-plan-2026-11-02)
defines subsequent work while retaining the full scientific release and
manuscript requirements.

## 1. Positioning and intended use

> scLucid is a research framework that starts from tumor single-cell data and
> connects biological and clinical questions to study design, reusable analysis
> tasks and reviewable evidence. It aims to help researchers determine what
> their data can answer, choose compatible analyses, inspect patient/animal-level
> results and identify the evidence needed for further validation.

Chinese positioning:

> scLucid 是以单细胞数据为起点、面向肿瘤研究问题的分析与证据组织框架。
> 它旨在帮助研究者将生物学或临床现象转化为可检验问题，判断数据与设计能
> 回答什么，组合分析任务，并形成可追溯、可复核且解释边界明确的患者／动物级证据。

The positioning confirmed on 2026-11-02 makes the research question the primary
unit of product organization. A module represents a reusable question family;
a particular cancer, treatment, population and comparison instantiate that
module in a project. A research module can use several methods, and the same
method can support several research modules. Existing Python package modules
remain the shared implementation layer.

### Executable convergence (2026-12-03)

The [execution reference](api/research.md) now documents `research-v0.2`: a
machine-readable R/Q/function capability catalog, explicit typed task DAG,
per-task eligibility declarations, thirty-six bounded adapters, no-copy upstream
file/directory references, verified result reuse and linked review revisions.
Seventeen questions have supported branches: Q01–Q15, Q17 and Q18.
Q16 has a separate development pilot but no public scheduler adapter. The remaining catalog routes retain their explicit component-only
or unimplemented status. Standard R entries
and R-custom share the scheduler without automatic scientific synthesis.

Q09 now executes actual R Monocle3 and Slingshot with explicit source/root
contracts, native model artifacts, full lineage/NA outputs and content-bound
backend identities. Reuse and failure diagnostics share the cross-module run
layer. The [method competition contract](roadmap/METHOD_COMPETITION_AND_BENCHMARK.md)
separates adoption/maintenance, numerical correctness and independent accuracy.
The first signal/null comparison is a bounded shared-representation example,
not a method ranking or an independent scientific acceptance.

The strict Q01/Q02 adapters apply supplied manual identity and three-state
malignancy reviews; they neither generate candidates nor approve biological
interpretations. They require new output columns and retain uncertain labels.
Their typed annotations bind the original H5AD hash/size and exact cell IDs;
downstream H5AD tasks select annotation columns explicitly, preserve existing
observation fields and avoid copying the expression matrix into annotation
artifacts. Standalone Q03 counts complete sample × population combinations,
including zeros, and compares CLR values with declared biological units. It
requires no Q06 scores and keeps a composition-only BH family; the legacy
coupled Q03/Q06 family is unchanged.

The separate Q01 `marker_candidates` adapter executes native AUROC/detection
evidence with an explicit expression source and versioned local resource. It
retains all marker coverage, including unmeasured genes, and requires review.
It outputs tables and audit records, never reviewed cell annotations. Changing
the resource version changes the computation identity even when marker lists
are unchanged.

Q02 `malignancy_candidates` adds native review-required evidence generation with
a versioned tumor-context resource and explicit expression/CNV/signature sources.
Q01 reviewed annotations can feed it through the same source-bound overlay.
Repeat runs reuse verified artifacts; a resource revision recomputes Q02 while
retaining Q01, and unavailable evidence returns unresolved feedback. Generated
CNV/signature evidence currently supports human inputs only. The full tumor
workflow now carries this run's preprocessing sources into downstream consumers,
preserves explicit selections and binds automatic CNV reuse to a successful
producer from the same run. These contracts do not validate heuristic labels.

The Q04 → Q07 `de_enrichment` handoff selects a declared contrast using recorded
adjusted P values and effects, retains the complete finite tested-gene universe,
and preserves source inference/claim levels. Task-produced DE tables and design
audits must come from the same pseudobulk node. Empty selections stay
non-estimable for enrichment; thresholds are not relaxed. External table/design
origins remain review declarations rather than independently verified evidence.

The [implementation record](roadmap/RQ_EXECUTION_IMPLEMENTATION.md) defines this
engineering scope. The Q05 discovery→freeze→Q06/Q14 projection→measurement→comparison
chain now executes actual NMF/cNMF functions and can feed Q07 annotation. It binds
directory outputs, frozen definitions, assays and discovery/evaluation unit roles;
repeated runs reuse verified outputs and review revisions recompute affected descendants.
The remaining task-specific adapters still need their own source, unit, assay,
measurement and scientific-review contracts. The original pilot below remains compatible.
The fourteen-adapter snapshot from 2026-11-23 is a historical increment, superseded
by this execution scope. All current runs retain `scientific_validation=NOT_EVALUATED`;
execution coverage does not establish scientific readiness for all eighteen Qs.

Q12 adds within-section organization of prespecified obs features, with geometry
edges, complete section-by-feature results and patient/animal support counts.
Missingness uses an induced subgraph, and every non-estimable row is retained.
Each sample/section is a distinct coordinate frame; the method does not pool
fields of view as independent patients. Graph-sensitivity revisions produce new
auditable runs. Metadata-only execution reads just obs and declared coordinates,
while rejecting file-external HDF5 dependencies not covered by source lineage.

Q17 now separates index-sample cohort preparation from patient-level adjusted
outcome association. Fixed Q06 scores and frozen program measurements have
distinct bound handoffs; neither repeated visits nor missing populations inflate
the patient denominator. OLS(HC3), logistic and baseline right-censored Cox
models retain non-estimability and the full declared feature family. This adds
association evidence only; Q18 prediction evaluation remains unimplemented.

### Original vertical slice (2026-11-17)

The [versioned R/Q catalog](CLAIM_EVIDENCE_MAP.md#rq-convergence-and-executable-boundary-2026-11-17)
defines the 8R + custom / 18Q design target. Two cross-module responsibilities
are now prototyped separately under `scLucid.research`:

1. `runner.plan_research/run_research`: explicit research declaration, per-domain
   eligibility, a bounded function plan, task-to-evidence bindings and a report
   returning evidence/limits to the original question.
2. `store.ArtifactStore`: input/parameter/code/environment keys, shared artifacts,
   verified reuse, immutable completed run records and dependency-aware storage
   inventory. It never copies the H5AD input or deletes historical results.

The first implemented route is `R-custom → Q03/Q06`, using existing Q1 functions
and its unchanged joint multiplicity family. The runnable example is
`examples/02_key_api/research_run.py`; the local real-data pilot is
`validation/analysis/run_research_lee_pilot.py`. Contracts and use are documented
in [scientific reasoning contracts](user/scientific_reasoning_contracts.md#executable-research-pilot-research-v01).

This is the first R-to-evidence vertical slice, **not** a generic 18-Q scheduler,
a replacement for QC/preprocess `RunEvidence`, or a complete data lifecycle manager.
The then-planned upstream artifact registration and Q05 frozen-program adapter
are implemented in the v0.2 increment above. Each additional adapter still needs
its own input, dependency and evaluation contract before being marked executable. Broad cleanup,
automatic re-execution after arbitrary notebook edits, concurrent writers, and
live AnnData RAM accounting remain outside this pilot.

### Research entry, design and task composition (2026-11-11)

This subsection retains the historical v1 catalog names; the versioned v2
design and executable bridge above supersede its documentation-only boundary.

The researcher-facing surface has two levels: tumor/clinical research entries
(R01–R06) and composable analytical questions (Q1–Q9). A visible design and data
eligibility review connects them. R entries may overlap; they are not six new
software modules or a mandatory sequence. C1–C3 remain candidate contribution
IDs, and S IDs remain analytical-risk scenarios.

An entry family must be instantiated as a research question with purpose,
population, competing explanations and evidence needs. A Q defines the bounded
analysis evidence that a supported design branch can produce. Both are scientific
questions at different scopes; “clinical versus computational” is not the boundary.
An entry can use one or several Qs, and a Q can serve multiple entries. A task is
neither a single algorithm nor a complete scenario. The
[conditional mapping](CLAIM_EVIDENCE_MAP.md#entry-to-task-mapping) owns the detailed
responsibilities, handoff requirements and result-to-question synthesis.

```text
Biological or clinical observation
  -> research entry and intended use
  -> testable subquestions, required evidence and design/data eligibility
  -> compatible Q tasks and existing/external methods
  -> patient/animal-level results, uncertainty and sensitivity
  -> synthesis answering the original question, unresolved alternatives and next validation
```

Three capabilities define the intended reusable contribution:

- **Question translation:** distinguish the researcher's broad concern from
  an identifiable comparison or a bounded descriptive objective. A researcher
  reviews the translation; no autonomous natural-language routing is claimed.
- **Evidence design:** make measurement, biological units, alternatives,
  stopping/reframing rules and permissible conclusions affect the task choice
  and interpretation, rather than leaving them as generic warnings.
- **Evidence across data sources:** assign single-cell, bulk, spatial, clinical,
  genetic and perturbation results explicit roles within the same question.
  Preserve measurement compatibility, patient overlap, discovery/evaluation use,
  missing links and contradictory findings. No universal multimodal embedding,
  scalar evidence score or requirement to collect every modality is implied.

The [canonical entry cards and shared evidence checks](CLAIM_EVIDENCE_MAP.md#research-entry-cards)
own these definitions. R01 (patient state/ecosystem heterogeneity) and R02
(treatment response, residual disease and recurrence) are the first detailed
documentation cards. R03–R06 remain overview entries. Q1 has scoped executable
branches; Q2/Q4 remain bounded prototypes and Q7–Q9 remain planned. Card
completion does not implement a router, validate a workflow or close M0.

The first evaluation should ask whether other researchers can choose an eligible
branch, recognize an unanswerable question, interpret evidence correctly and
reuse the task with acceptable effort. A failed or inconclusive scientific
hypothesis can still be a successful task outcome. Comparative benefit and
novelty require the existing C1–C3 evaluation; a clearer catalog alone proves
neither. The [bounded schedule](roadmap/index.md#research-entry-plan) preserves
completed preview work and separates documentation, case execution and external
evaluation.

### Figure communication: show the mapping, not duplicate catalogs

The supplied v5 overview increases the entry layer's area, but its upper
composition/program questions still resemble Q1/Q4 and its common downward arrow
does not explain task selection. This is a communication assessment, not a claim
that an updated figure was generated. A revision should:

- Lead with research purpose: for example, “Which tumor/microenvironment features
  are associated with patients' clinical/pathological differences?” and “Which
  states are associated with residual disease or response differences?” These
  are entry examples; their answerable parts depend on actual design and labels.
- Make the intervening step visible as **Decompose the question & check evidence
  eligibility**, not just a metadata checklist. Show at least one explicit branch:
  true pairs permit a scoped within-patient contrast; absent response labels leave
  response association unanswered. Unsupported implementation and unidentifiable
  science must not share one undifferentiated status.
- Show a small selected task composition with edge labels such as “estimate fixed
  feature change” (Q1), “define programs if needed” (Q4), and “test sample-level
  co-variation” (Q2). Use Q IDs once as shared task nodes or references. Do not draw
  six mandatory scenario-specific pipelines or connect every entry to every Q.
- Separate task estimates from **Answer to the research question**: show supported
  interpretation, conflicting/missing evidence and next validation, with a return
  link to the original question. A generic figures/tables box does not express
  that synthesis. It may conclude that only part of the question is answerable.
- Keep the full Q catalog and shared computations visually secondary; retain
  task/branch maturity, researcher review, illustrative-data and local-publication
  caveats. Keep “Research questions” / “Analysis tasks” as display labels and R/Q
  as internal IDs; C1–C3 remain contribution hypotheses.

The existing README asset and the supplied external v5 are not automatically the
same file. The text revision does not replace either image or claim to update the
external editable PPT/SVG; a future figure should be checked against these rules.

The intended benefit is to help researchers answer tumor research questions
with complete, interpretable and reusable analyses. QC, preprocessing,
annotation, statistical safeguards and decision records support those tasks.
Their value must be connected to the resulting biological estimates,
conclusions and practical research effort. Recommendation assists individual
decisions within a task; the question catalog defines the product surface.

Primary users are tumor researchers and analysts working with multiple patients
or animals. The initial scope is scRNA-seq with known assay and count provenance,
biological-unit metadata, and a defined comparison. Human and mouse projects
are separate intended-use strata: success in one does not establish the other.
Cross-species mapping is an additional task, not a default integration step.
Treatment response, residual disease and resistance are priority application
contexts within the broader tumor research scope. ADC, bispecific-antibody and
combination-treatment projects can instantiate or motivate question modules;
each additional design or claim needs its own supported analysis and evidence.

The product vision is broader than the first paper. The first paper should
support two or three bounded claims using a coherent research application;
it does not need a superiority benchmark for every function or a mechanism
experiment for every state. No publication venue or outcome is guaranteed.

## 2. Research tasks define the product surface

The current development candidates are:

| Task | Question | Initial priority |
| --- | --- | --- |
| Q1 | Does treatment or progression change cellular composition, within-cell-type programs, or both? | First task prototype |
| Q2 | Which malignant and microenvironment states co-vary across biological samples, and which associations replicate? | Second prototype, reusing Q1 summaries |
| Q3 | Which features differ between tumor, adjacent tissue and healthy reference tissue? | Later task or Q1/Q2 reference design |
| Q4 | Which malignant programs recur across patients and independent studies? | Supporting analysis for Q1/Q2; independent task later |
| Q5 | How do genetic clones, receptor clonotypes or lineage labels relate to expression states? | External evidence when available |
| Q6 | Which patient features are represented in models, and which model findings transfer to human disease? | Separate fidelity/transport evaluation after within-system validation; cross-species mapping where needed |
| Q7 | Which targets merit intervention testing given specificity, patient coverage and normal-tissue expression risk? | Planned translational exit; formerly E1 |
| Q8 | What response is predicted for an explicit perturbation in a defined cellular context, and which candidates merit experiments? | Planned perturbation task; optional model adapters require scoped evaluation |
| Q9 | Do frozen single-cell features transfer to independent clinical cohorts and retain the intended outcome relevance? | Planned translational exit; formerly E2 |

Q1 remains the leading executable pilot candidate, with Q4/Q2 available as
bounded extensions. The first paper question is selected after the M0 literature
calibration and data-feasibility review; existing implementation alone does not
settle that choice. Dataset selection follows metadata and evidence audit. If the
available data cannot identify the proposed comparison, record that result and
change the question or dataset explicitly; do not silently substitute pseudotime
for real time, cells for patients, or association for mechanism.

Each task has a versioned specification: question, target quantity, sampling
unit, independent unit, input requirements, contrasts, analytical prerequisites,
alternatives, sensitivity analyses, output tables, figure roles, claim boundary,
and acceptance evidence. The canonical specifications live in the
[claim map](CLAIM_EVIDENCE_MAP.md), not in a new parallel catalog.

### Literature-calibrated catalog direction (2026-11-03)

The catalog is grounded in recurring tumor research questions, study designs
and evidence chains. Use recent primary research in Nature, Nature Cancer,
Cancer Cell, Cancer Research, Cell and other relevant journals to identify
those needs, with earlier foundational work where necessary. Journal prestige
does not establish design validity, and representative examples do not measure
the frequency of a paradigm across the field.

Three complementary sources determine the product direction:

- Tumor research papers establish questions worth answering and the evidence
  needed for their conclusions.
- Comparable methods/software papers establish existing capabilities and the
  specific increment scLucid would need to demonstrate.
- Real projects establish data feasibility, practical effort and reuse needs.

The [catalog calibration record](CLAIM_EVIDENCE_MAP.md#literature-calibration-record-2026-11-03)
contains the initial six literature examples and proposed refinements. Preserve
Q1–Q6 IDs and their maturity while reviewing question granularity and composition.
Progression/metastasis, functional drivers/vulnerabilities and clinical
translation are coverage-review candidates, not newly implemented modules or
mandatory additions to the first paper.

Each question should distinguish what scRNA-seq plus study metadata can answer
from extensions requiring spatial, genetic/lineage, perturbation, protein or
clinical-outcome evidence. Define the research output and validation route for
each supported version. Functional experiments are required by functional claims,
not uniformly by every descriptive or association task. A complete catalog may
be broader than the set selected for implementation and manuscript evaluation.

### What constitutes a research-question module

| Component | Required definition |
| --- | --- |
| Question and use | A recurring tumor research question, intended user decision and target quantity or descriptive objective |
| Study design and inputs | Eligible specimens and patients/mice, actual pairing, conditions, populations, expression representation and required evidence |
| Analysis path | A visible sequence using shared functions or established backends, with supported design branches and researcher decisions |
| Research outputs | Linked estimates or descriptive summaries, relevant uncertainty, source tables and a coherent figure set addressing the question |
| Interpretation | What the results support, competing explanations, missing evidence and meaningful negative or non-estimable outcomes |
| Evaluation | Correctness checks for supporting methods and task-level evidence for each claimed benefit |
| Reuse and maturity | Project-specific configuration, executable examples where available, and separate design, implementation, execution and scientific-validation status |

For example, Q1 asks whether composition, within-population expression or both
differ between declared conditions. A paired CRC treatment study is one Q1
instance; its data, population, program and contrast choices do not create a
new generic module. Q4 can supply frozen program features to Q1, and Q2 can use
sample-level features from either task. This reuse requires compatible units,
feature definitions and evidence; modules do not form a mandatory linear pipeline.

The catalog is the user-facing map of these modules. A planned entry describes
intended scope; an executable entry additionally requires a working example and
supported design. First implementations should use stepwise notebooks and short
project examples that call shared functions, keeping parameters, diagnostics and
scientific choices visible. Repeated use can justify a stable convenience API.
The definition does not require a separate Python class, folder or orchestration
engine for every question.

### Study-design refinement and task composition (2026-11-10)

The [M0 literature matrix](M0_LITERATURE_PARADIGM_MATRIX_20261110.md) supplies
representative primary-study evidence and separates inspected full-text sections
from abstract-only or indexed-section access. It informs product requirements;
it is not an exhaustive review, a frequency estimate, a journal requirement or
evidence of scLucid performance. Detailed catalog decisions and figure roles
remain in the [claim map](CLAIM_EVIDENCE_MAP.md#study-design-and-figure-map-2026-11-10).

Retain Q1–Q6 IDs. A distinct reference design or interpretation can justify a
task even when it shares statistical methods with another task. Conversely,
one task can use several admissible methods. Mathematical orthogonality is not
a requirement for the catalog.

- Q1 separates baseline response association, within-unit longitudinal change
  and between-group differences in change. Response-stratified follow-up is
  not automatically a randomized factorial experiment or a causal treatment
  contrast. A within-population average can still mix changing substates.
- Q2 separates cross-sample co-variation, spatial organization and candidate
  signaling. Do not require co-abundance before every signaling analysis or
  force a discrete ecotype when continuous variation/no stable grouping fits.
- Q3 requires reference compatibility and organ/site-aware comparisons;
  atlas projection does not automatically subtract organ background or identify
  a tumor-induced field effect.
- Q4 evaluates recurrence, patient specificity and technical/CNV dependence.
  Within-sample decomposition is one strategy, not proof of CNV independence;
  stress/cycle programs are audited rather than automatically erased.
- Q5 retains clone/lineage–state questions. Candidate plasticity analyses can
  combine Q1/Q4/Q5, but trajectory geometry alone does not establish state
  transitions, reversibility, genetic independence or resistance function.
- Q6 includes human-to-model fidelity and model-to-human transport. Same-species
  organoid fidelity and cross-species ortholog mapping are different branches;
  matching expression does not establish matching drug response or mechanism.

Candidate-state transitions retain a Q1/Q4/Q5 composition. The subsequent
translational discussion makes target prioritization and clinical cohort
bridging visible as planned Q7 and Q9, preserving E1/E2 as historical aliases,
and adds planned Q8 for perturbation response. These entries are neither
implemented task entrypoints nor release commitments. Targets require
normal-tissue risk assessment and modality-specific follow-up; clinical
bridging distinguishes measurement transfer, association, prediction and utility.
None is mandatory for a complete descriptive/association task.

### Translational task architecture (2026-11-10)

Organize the exits by the research decision, with the
[Q7–Q9 definitions and Q8 task card](CLAIM_EVIDENCE_MAP.md#candidate-transitions-and-translational-task-definitions)
as the canonical specifications:

- **Q7 / target nomination:** connect reviewed patient states/programs with
  target coverage, localization/modality evidence and suitable normal references.
- **Q8 / conditional perturbation response:** connect a specified genetic,
  chemical or signaling intervention and control to model-predicted responses
  and experimental priorities in a declared cellular context.
- **Q9 / clinical transport:** test frozen features against independent
  patient-level clinical evidence, with the outcome-specific evaluation design.

The architecture follows question → input/output and evidence contract → shared
capabilities or optional adapters → specific functions. A virtual-cell model
is one method family within Q8. Its relevance does not make a foundation-model
training platform the scLucid product. Start with one eligible backend plus
simple baselines, preserve exact versions and training-context provenance, and
evaluate the proposed use before adding more backends. Existing therapy scores
are not interchangeable with perturbation models.

Q1/Q4 can supply measured states/programs; Q3 supplies suitable reference
comparisons; Q6 informs model suitability. These are composable dependencies,
not a compulsory pipeline. Q9 can evaluate a Q1/Q2/Q4 feature without Q8, and
Q8 predictions cannot act as independent validation of the features used to
condition or choose the model. Functional/clinical evidence must be measured
at its own level. Candidate ranking may remain the final supported output.

QC/preprocess continue to own usable count/expression representations and
their provenance. A Q8 adapter must meet its model-specific input requirements
without replacing measured counts with generated expression. Task records
must preserve unresolved upstream risks across save/reload. Preprocessing is
also usable with externally reviewed inputs; no new Q8 dependency is added to
the core preparation path.

### Shared task stages and evidence outputs (design contract)

| Stage | Required behavior | Boundary |
| --- | --- | --- |
| A — Design and eligibility | Declare estimand, biological unit, specimen mapping, conditions, needed pairing/time, provenance and relevant covariates; check identifiable contrasts and missingness | Required fields depend on the design. Complete confounding blocks the affected effect estimate; a warning cannot rescue it. |
| B — Analysis | Reuse existing calculations or suitable external backends; preserve feature definitions, denominators, scales and supported design branches | A backend's availability is not task-level validation; no new universal `ResearchTask` engine is required. |
| C — Sensitivity and influence | Prespecify plausible alternatives and assess patient influence, measurement/identity choices, sampling and feature stability where they affect the question | Report separate dimensions and costs. Leave-one-unit influence is not predictive cross-validation; stability is not correctness. |
| D — Evidence-linked outputs | Link design/eligibility tables, estimates and intervals, figure source rows, sensitivity findings, alternatives, missing evidence and non-estimable results | Figures have evidence roles, not fixed manuscript numbers. No automatic mechanism, safety-window or clinical-utility conclusion. |

Implement the stages first in a stepwise task example and its existing output
tables. Extract a convenience API only after repeated use identifies shared
behavior. Do not impose a universal scalar stability score or a common arbitrary
parameter grid across all questions. An optional agent may route questions and
explain records; its interpretation is not experimental evidence.

Implementation, execution, technical checks and independent scientific evaluation
are recorded separately for each supported design/use. T1/T2/T3 in the claim map
remain claim-specific evidence obligations, not maturity grades. A runnable
example, checked arithmetic or cross-project reuse must not be relabeled
`Validated` or imply that all branches of its Q entry are ready.

Develop a new question module when a recurring research need introduces a
distinct comparison, evidence requirement or interpretation that existing
modules cannot express clearly. Add a shared function when an actual task
requires it, and retain one maintained implementation of that calculation.
The product can support a wider catalog than the bounded claims evaluated in
its first paper.

## 3. Architecture adjustment: connect existing modules

This is a target design, not a new public API or a directory migration.

```text
Scientific question and study design
  -> task specification (Q1/Q2; scoped inputs, contrasts and evidence needs)
  -> existing ProjectContext / AnalysisPlan and relevant feasibility checks
  -> QC / preprocess / annotation / analysis / tumor components
  -> sample-level composition, state and program summaries
  -> contrasts, uncertainty, sensitivities and external evidence
  -> linked evidence tables, figures and review of the research conclusion
```

Mature external methods remain optional computational backends or evidence
providers. Reports and plots consume the same estimates and sample selections
as the analysis. Study metadata and outcomes stay separate from discovery
features to prevent outcome leakage.

### Responsibilities and reuse

| Responsibility | Existing surface to reuse | Bounded change to investigate |
| --- | --- | --- |
| Scientific intent | Project-side brief; scientific reasoning contract draft | Write Q1/Q2 examples before adding public models |
| Sample design | `ProjectContext`, `AnalysisPlan`, inference metadata propagation | Preserve specimen, patient/mouse, condition, pair and batch roles; add task-specific mappings only if examples require them |
| Reliable execution | QC/preprocess review and apply paths; analysis/annotation/tumor functions | Fix demonstrated task blockers and test changed behavior |
| Research summaries | Proportion, pseudobulk, scoring and tumor evidence | Join results by explicit sample, population, program and contrast identifiers |
| Ecosystem analysis | Existing composition and ecosystem helpers | Distinguish abundance, within-population activity and cross-sample association; test uncertainty and replication |
| Evidence presentation | Existing proportion/DE plots and run reviews | Linked task figures with consistent denominators, units, effects and missing-value semantics |
| External support | Selected CNV, bulk, spatial, receptor and functional results | Preserve source independence, assay scope and limits |

The conceptual research handoff is described in
[Scientific Reasoning Contracts](user/scientific_reasoning_contracts.md).
`decision.py` already has a QC/preprocess `RunEvidence`; the proposed research
handoff must adapt to it without assuming that its stage coverage already
includes analysis or tumor tasks. Avoid a competing class with the same name.

Do not build a general workflow language, ontology platform, new task engine,
or broad wrapper collection to start these prototypes. Use the existing APIs
in project-side examples, then extract only repeated, validated behavior.

### Measurement and figure contract

A task result must retain the biological unit, aggregation rule, population,
denominator, expression representation, program definition/version, contrast,
estimate, interval type, multiplicity scope and missingness reason where
applicable. These are conceptual requirements, not frozen field names.

- Cells, specimens and patients/mice are distinct counts.
- State abundance within a lineage and lineage abundance within captured cells
  answer different questions; capture fractions are not absolute tissue counts.
- A missing population or time point is not automatically a biological zero.
- Program activity and population abundance remain separate measurements.
- Integrated embeddings are not expression matrices for count-based inference.
- Technical and biological uncertainty are reported separately; a spread across
  chosen workflows is not automatically a statistical confidence interval.
- Figure panels share identifiers and inclusion rules with their source tables.
  Paired lines require real pairing; network edges retain their evidence meaning.
- Discovery, tuning and final validation are split by independent units/studies,
  including overlap checks for external reference models and atlas resources.

### Tumor ecosystem scope

Ecosystem analysis organizes composition, cell-intrinsic programs and relationships
between populations at sample or region level. Continuous axes and associations
are valid outputs; a fixed number of ecotypes is not required.

The first comparison is whether composition plus state information adds
reproducible information beyond composition alone. More complex network or
subtype models are justified only by an explicit question and validation.
Co-abundance does not establish a spatial niche; ligand/receptor expression
does not establish functional communication. Spatial or perturbation evidence
is attached only when it exists and addresses the same claim.

## 4. Scope and evidence rules

### Two development tracks with a shared dependency check

1. **Task prototypes**: specify Q1/Q2, audit datasets and execute bounded
   examples with explicit input feasibility and known limitations.
2. **Reliability and validation**: repair the QC, representation, annotation,
   statistics and reporting failures that affect those tasks, while maintaining
   the existing full QC/preprocess validation program.

Task specification and exploratory prototypes need not wait for every QC and
preprocess portfolio head to pass. An invalid input or non-identifiable contrast
still blocks the affected analysis. Verified external preprocessing may be used
with provenance; it does not validate scLucid's QC or preprocessing selectors.

The 2026-09-09 scheduling change replaces the blanket Analysis/Tumor feature
freeze with bounded Q1/Q2 work and necessary fixes. Broad expansion remains
deferred. It does not change the locked acceptance contract, thresholds,
dataset requirements, status semantics, or saved validation outcomes.
QC/preprocess remain `REVIEW` until their existing full gates pass.
A task pilot passing cannot promote the whole module to scientific `CORE`.

### Claims determine validation burden

- Comparative scientific claims require a specified endpoint, realistic baselines,
  held-out evaluation, uncertainty, ablations and failure-boundary analysis.
- Supporting statistics and annotations require correctness and calibration
  appropriate to their use; no novel-superiority claim is required.
- Utility functions require relevant engineering checks. A wrapper used as
  scientific evidence inherits the evidence requirements of that use.
- Simulations can establish calibration or bias under stated assumptions;
  they do not alone establish external tumor performance.
- Literature establishes motivation, published labels may provide a reference,
  and own-project incidents establish relevance. None independently proves
  scLucid's benefit or serves as a universal gold standard.

Existing machine-readable validation records remain authoritative for executed
results. New Q1/Q2 endpoints must be justified on development data, frozen before
independent testing and recorded separately. Any future rebaselining of an
existing gate requires an explicit versioned rationale and retention of the
original results; thresholds are not changed to convert failures to passes.

## 5. Development milestones and exit criteria

The following order supersedes the older sequential P0/P1/P2 schedule.
Phase numbers remain topic identifiers; detailed work lives in existing phase
files, with the schedule maintained only in [Roadmap](roadmap/index.md).

| Milestone | Deliverable | Observable exit criterion |
| --- | --- | --- |
| M0: calibrate, define and audit | Literature-paradigm matrix, reviewed catalog, selected question/contribution and dataset/metadata/truth audit | The paper question follows literature calibration and data feasibility; comparison, evidence route and stop rule are explicit; unresolved choices are recorded |
| M1: complete the selected task (Q1 candidate) | One end-to-end example reusing existing modules and source-linked figures | The chosen question is answered within its supported design; for Q1, composition and within-population change are separated; relevant checks pass and unsupported branches are identified |
| M2: bounded Q2 extension where justified | Sample-level ecosystem summaries and association/sensitivity example when relevant to the selected paper | Association meaning, denominator effects and patient dependence are inspectable; no forced ecotypes or unsupported spatial claims; defer if unsupported |
| M3: independent evaluation | Frozen endpoints, expert/standard workflow comparisons and ablations | Benefit or lack of benefit is measured on held-out studies; human/mouse scope and uncertainty are reported |
| M4: package supported work | Stable reusable task entrypoints if justified, docs, paper and reproducibility assets | Claimed scope matches passing evidence; known failures and nonpassing full gates remain visible |

Calendar estimates follow the data audit. Larger cell counts, more cancer types,
more figures, or a biological discovery are not substitute completion criteria.
One cancer with independent cohorts can be the first application; pan-cancer
and cross-species claims require their own transport evidence.

## 6. Paper strategy and deferred work

Genome Biology / Nature Communications are development targets for the selected
question-driven framework contribution, not current readiness or acceptance
claims. The 2026-11-03 catalog discussion qualifies the earlier Q1-centered
paper recommendation: retain Q1 as the leading pilot candidate, then select
the main question after literature calibration and data-feasibility review.
For a Q1-centered paper, use Q4 where a program definition is needed and include
a bounded Q2 application when its design and evidence support it. The roadmap
places a development-stage comparison before broader ecosystem expansion and
final independent evaluation. The final paper scope and venue follow the
observed scientific and practical benefits.

Candidate method contributions are task-level inference correctness, measured
sensitivity of biological conclusions to workflow choices, and reusable analysis
with reduced analyst effort. The claim map specifies the hypotheses and their
falsifiers; none is asserted as achieved.

Organize figures by evidence role: problem and comparison, method, controlled
and external evaluation, real application, replication and practical utility.
Figure numbering follows the validated story. A novel biological finding can
strengthen the work but does not compensate for weak method validation.

Defer new algorithm families, general spatial/multi-omics platforms, blanket
R-to-Python ports, automatic drug-sensitivity claims, broad knowledge-manager
infrastructure and agent interfaces unless a chosen task demonstrates a need.
Keep source-aware program and marker resources needed by Q1/Q2 small and versioned.
Existing compatible workflows remain available; this design is not an API
removal, package reorganization, deployment or publication action.
