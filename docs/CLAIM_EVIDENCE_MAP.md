# scLucid Claim–Evidence Map

**Updated**: 2026-12-03 (36 bounded adapters across 17 Q families; full-gene Q04→Q07 development case added; Q16 remains a separate pilot without public adapter or scientific promotion; historical task IDs preserved).
**Status**: current task and candidate-claim design; no new performance result.
**Purpose**: connect research questions, decision scenarios, implementation,
validation and figure roles. Strategy lives in
[Strategic Implementation Plan](SCLUCID_STRATEGIC_IMPLEMENTATION_PLAN.md);
execution order lives in [Roadmap](roadmap/index.md).

Existing acceptance thresholds and saved outputs are unchanged. Release status
requires the bindings in `validation/evidence_run_index.json` and
`validation/dataset_evidence_registry.json` plus intact generated artifacts in
`validation_outputs/current/`. That output tree is absent in the current checkout
at the 2026-10-05 audit; index snapshots alone do not verify a current pass.
The old S1–S10 table below remains a dated snapshot, not a new assessment.
Q1 has source-bound real-data application and distinct-project reuse evidence,
current-source technical-control replay, and assumption-matched estimator checks.
Q2 has limited prototype/synthetic evidence. Neither has completed independent
scientific validation. See the
[roadmap](roadmap/index.md) for current artifact availability and delivery scope.

## R/Q convergence and executable boundary (2026-11-17)

The design target is **R → candidate Q selection → per-Q Eligibility → shared
Functions → evidence returned to R**. Eligibility is not a single global switch.
The logical scheduler translates an explicit research specification into a plan;
the run/artifact manager binds its execution to inputs, parameters, code and outputs.
These are different responsibilities, even where one small pilot implements both.

`rq-v2-draft` names the converged **design catalog** below. As of 2026-12-03,
`research-v0.2` provides a typed task graph for any explicitly declared R entry,
with thirty-six bounded adapters covering branches of seventeen questions:
Q01/Q02/Q03/Q04/Q05/Q06/Q07/Q08/Q09/Q10/Q11/Q12/Q13/Q14/Q15/Q17/Q18. File/directory registration and immutable
feedback revisions preserve input and result lineage. This supersedes the
historical fourteen-adapter snapshot from 2026-11-23. The program route
executes discovery, freezing, projection, sample-level measurement/comparison and
annotation, checking actual definition bindings and discovery/evaluation roles.
The [execution reference](api/research.md)
and `scLucid.research.get_catalog()` own exact supported branches and remaining
gaps. The `research-v0.1` coupled Q03/Q06 legacy-Q1 route remains compatible.
Not all 18 catalog questions have executable branches; automatic free-text
translation remains outside the implementation.
Definitions, execution, observed applications and scientific evaluation remain
separate evidence dimensions; new engineering work does not supply scientific validation.

Q09's real R Monocle3/Slingshot routes preserve native models, root mappings,
lineage coverage and missingness. Their external backend identities bind reuse
and their safe failed workspaces remain auditable. The limited shared-
representation signal/null example does not establish trajectory existence,
biological direction or method superiority. Tool adoption and maintenance are
candidate-selection evidence, separate from the independent accuracy criteria in
the [method competition contract](roadmap/METHOD_COMPETITION_AND_BENCHMARK.md).

The Q01/Q02 manual-review branches apply complete supplied reviews, with new
output columns, explicit evidence and retained uncertain states. They do not
generate identity candidates, establish malignancy or independently approve a
review. Typed annotation artifacts bind the original H5AD hash/size and exact
cell identifiers. Downstream tasks explicitly select label/status/evidence
columns, preserve existing observations and share metadata without an H5AD copy;
the handoff does not automatically remove uncertain cells.

Q08 now provides actual decoupler ULM/MLM activity on the arithmetic mean
log-expression profile for each sample/population, with a declared signed prior
and all measured genes retained. This estimand differs from mean per-cell
activity and from scoring a differential-expression contrast. The complete
sample/TF grid and prior/measured target counts remain visible. Native gene-model
P fields have method-specific multiplicity and do not establish patient-level
differences. An explicit Q06 paired-unit comparison is a separate task. Published
method adoption, arithmetic checks and same-prior method competition do not
establish TF truth, new regulatory edges, causal drivers or biological superiority.
Independent perturbation truth is unavailable in the example, so accuracy stays
NA and no winner is selected.

The separate Q01 `marker_candidates` branch now executes native offline marker
evidence with a versioned resource and declared expression provenance. Candidate
and gene-level tables retain missing markers and require review; they have no
typed reviewed-annotation output. Source and resource revisions participate in
artifact identity. This is engineering execution of descriptive evidence, not
independent annotation accuracy or biological validation.

The Q02 `malignancy_candidates` branch likewise produces review-required tables
and audits, never reviewed cell annotations. It executes the owning native
interpretation function with a versioned tumor-context resource and explicit
expression/CNV/signature selections. Q01 reviewed identity can feed this branch;
resource revisions preserve unchanged ancestors and recompute affected evidence.
Missing requested evidence remains unresolved. Generated CNV/signature evidence
is currently human-only; externally supplied score provenance is declared and
unverified. Full tumor-workflow default sources are bound to the current
preprocessing run, with explicit user selections retained.

Standalone Q03 uses the full observed sample × population universe, zero counts,
declared denominator/pseudocount and biological-unit CLR comparisons. It has no
Q06 score dependency and corrects composition tests as one BH family; the legacy
coupled abundance/state family remains separate and unchanged. Q04 → Q07 uses
the actual pseudobulk table and design, explicit adjusted-P/effect selection and
the finite tested-gene universe. Task-produced table/design pairs must bind the
same pseudobulk parent. Empty selections yield non-estimable enrichment and
source inference/claim levels are retained. External pair origins remain
researcher provenance/review declarations, not independently verified lineage.
All these branches retain `scientific_validation=NOT_EVALUATED`.

The Q12 `spatial_organization` branch estimates Moran/Geary statistics separately
within declared sample/section coordinate frames, under an explicit random-label
null. It retains feature missingness and non-estimable sections, reports a fixed
section-by-feature testing family and counts support by independent unit. It does
not combine section P values, compare patients/conditions, discover niches or
establish spatial contact, signalling or causation. Coordinate registration,
feature meaning and within-section exchangeability remain review assumptions.

Q17 now binds an explicit index-sample cohort to prespecified adjusted continuous,
binary or baseline right-censored survival association. Program measurements
retain exact upstream coverage/definition provenance and evaluation roles.
Missing data, separation, monotone likelihood and other non-estimable cases
remain visible. Timing, selection and model assumptions are declared; neither
finite estimates nor engineering checks establish prediction, causation or
clinical validity. Q18 now separately executes frozen binary prediction and
evaluation with outcome-free external-fixed measurements, full patient rosters,
all-role development overlap checks, a fixed incidence baseline and paired iid
patient bootstrap. Discrimination, probability error and fixed-bin calibration
are separate outputs. Its synthetic competition verifies arithmetic and handoffs;
it does not establish clinical accuracy, identity/provenance completeness or
superiority. Continuous/survival evaluation and frozen-program transport remain
unimplemented; the current Q17 association is not independent Q18 evidence.

The [Q16 Kang pilot](roadmap/Q16_KANG_DEVELOPMENT_PILOT.md) now executes one
known-stimulus, held-out-donor development scenario with a source-pinned scGen
backend and two baselines. All eight CD4 folds completed and saved-model
predictions replayed exactly. The fixed configuration did not improve mean
response RMSE over the training-donor mean on either prespecified gene panel.
This adds source-bound execution evidence, not a public Q16 adapter, an
independent benchmark, unseen-drug prediction or an ADC claim.

### Research entries: synthesis and research decisions

R entries can overlap. Each instantiated R, including custom, has seven fields:
**(1)** concrete question/population/intended use; **(2)** minimum observations and
design; **(3)** bounded subquestions; **(4)** conditional Q/evidence mapping;
**(5)** alternatives; **(6)** stop/narrow criteria; **(7)** synthesis, unresolved
claims and next evidence needed. The compact catalog below is a common card
skeleton, not a claim that eight full clinical decision guides are completed.

| ID / research entry | Question and intended decision | Minimum design / subquestions / conditional Q | Alternatives and stop/narrow rule | Synthesis returned to R |
| --- | --- | --- | --- | --- |
| R01 · 图谱、身份与恶性界定 | Which cells/states are present, and which labels are sufficiently supported for this use? | Representative sampling; marker/reference evidence Q01; malignancy evidence Q02 only where needed | Technical mixture, doublets, normal analogues; preserve uncertain labels when evidence conflicts | Reviewed identities, coverage, uncertainty and permitted downstream populations |
| R02 · 肿瘤与微环境异质性 | Which reproducible differences characterize tumors/patients and their environments? | Patient/sample structure; composition Q03, expression Q04, discovery Q05, fixed features Q06, interpretation Q07; Q11 when co-variation is relevant | Site, patient and capture effects; describe only when independent comparisons are unavailable | Complementary axes of variation and limits of generality |
| R03 · 发生、进展与转移 | Which changes accompany disease context or dissemination beyond organ/reference differences? | Explicit site/stage/therapy and eligible normal references; Q03/Q04/Q06, optional Q05/Q07/Q10/Q14 | Organ background, different treatment and sampling; do not assign a metastasis effect when site and disease are inseparable | Context-qualified differences and unresolved progression/organ explanations |
| R04 · 治疗响应、残留与复发 | Which changes accompany treatment and distinguish response courses? | Patient, lesion, visit, treatment and response; Q03/Q04/Q06, optional Q05/Q07/Q08/Q09/Q10/Q13 | Sampling/recovery, composition, baseline imbalance; two-condition paired change cannot answer response-by-time interaction | Associated changes, residual phenotypes and evidence still needed for response mechanisms |
| R05 · 状态可塑性与调控 | Which state structures and candidate regulators merit longitudinal or perturbation tests? | Q05/Q06/Q08/Q09; Q10 only with eligible clone/lineage evidence; Q04/Q07 for complementary contrasts | Selection versus transition, stress, cell cycle; no lineage direction from static geometry alone | State structure and regulator candidates with explicit temporal/causal gaps |
| R06 · 生态组织与互作 | Which cellular relationships have evidence at sample, spatial or signaling levels? | Q11 needs independent samples; Q12 spatial coordinates/section hierarchy; Q13 expression and interaction prior; Q03/Q06 for covariates | Composition, shared exposures, distance and library bias; do not substitute one evidence type for another | Separate association, neighborhood and candidate communication evidence, including disagreement |
| R07 · 靶点、干预与实验优先级 | Which candidates warrant which experiment, for which population? | Combine Q02/Q04/Q06/Q08/Q13/Q15, Q16 where models are applicable, plus external perturbation/normal-tissue evidence | Expression versus dependency, normal-tissue risk, model mismatch; withhold efficacy/safety conclusions without corresponding evidence | Evidence-linked candidate and experiment priorities, not a single ranking as an answer |
| R08 · 临床测量与患者分层 | Can a defined measurement support the specified clinical use? | Frozen feature/assay Q14; association Q17; held-out predictive evaluation Q18; upstream discovery separately recorded | Leakage, cohort/platform shift, clinical confounding; no predictive/clinical claim from training-cohort association | Measurement feasibility, use-specific evidence and remaining validation |
| R-custom | A project question outside or across these entry families | Same seven fields; compose eligible existing tasks and explicit external/manual evidence | Unsupported branches stay visible; custom does not bypass gates | A bounded answer and an explicit list of unanswered components |

### Analysis tasks: bounded questions and evidence outputs

Groups below are navigation only; they do not introduce another dispatch layer.
Q definitions are method-independent. Functions implement methods and may be
shared by several Qs; one Q may require several functions.

| Group | ID | Bounded analytical question | Evidence output / key boundary |
| --- | --- | --- | --- |
| 基础界定 | Q01 | What identities or states distinguish these cells? | Marker/reference support, labels, uncertainty; marker discovery is not a condition-effect test |
| 基础界定 | Q02 | Which cells have evidence of malignancy? | Integrated evidence and unresolved labels; negative CNV alone does not establish normal identity |
| 分布与差异 | Q03 | Do captured population abundances differ under the declared design? | Fixed denominator, sample-level estimates and uncertainty; not absolute tissue abundance |
| 分布与差异 | Q04 | Which genes differ within a defined population across conditions? | Gene effects/ranks and design/replicate support; descriptive cell contrasts and sample-level inference are explicit different branches |
| 分布与差异 | Q05 | Which expression programs can be discovered and how stable are their definitions? | Program weights/gene sets, recurrence, stability, discovery provenance and frozen definition |
| 分布与差异 | Q06 | How do predefined features vary or differ across samples/conditions? | Fixed feature measurements, coverage, sample-level contrasts; gene set may be external or previously frozen with discovery/evaluation roles recorded |
| 分布与差异 | Q07 | Which functions are represented in this defined gene set or ranking? | ORA/GSEA interpretation with source role, tested universe/rank coverage, direction and database version |
| 动态与调控 | Q08 | Which regulators/networks are associated with a defined state? | Candidate regulatory relations and activity; expression-derived networks are not causal drivers |
| 动态与调控 | Q09 | What continuous state structure is supported by these observations? | Geometry/ordering, uncertainty and sensitivity; not elapsed time, lineage or observed transition |
| 动态与调控 | Q10 | How are measured clones/lineages related to states? | Clone/state association and coverage; requires relevant clone/lineage evidence |
| 生态与互作 | Q11 | Which sample-level cellular features co-vary? | Independent-unit associations, covariates and sensitivity; not spatial contact or signaling |
| 生态与互作 | Q12 | Which spatial neighborhoods/organizations are supported? | Spatial unit and null-model-specific evidence; needs coordinates and section/sample hierarchy |
| 生态与互作 | Q13 | Which ligand–receptor interactions are plausible or differ? | Prior-supported expression candidates and comparative support; not confirmed communication |
| 迁移与转化 | Q14 | Can a frozen measurement transfer across cohorts/platforms/systems? | Coverage, calibration/comparability and shift; cell identity reference mapping belongs to Q01, with Q14 only for transfer evaluation |
| 迁移与转化 | Q15 | Where is a candidate target covered and what normal-tissue evidence exists? | Tumor/state/patient coverage and normal-reference gaps; not efficacy or safety |
| 迁移与转化 | Q16 | What perturbation response does an applicable model predict? | Model-bound predictions, uncertainty and applicability; needs experimental validation |
| 迁移与转化 | Q17 | Is a defined feature associated with a clinical outcome? | Design-adjusted association where supported; not prediction performance |
| 迁移与转化 | Q18 | How well does a frozen predictor perform for its intended use? | Independent evaluation, calibration and discrimination; feature/model fitting must stay outside evaluation data |

Q05 and Q06 remain separate: defining a program changes the object measured;
scoring/comparing a fixed program uses that definition. Splitting the IDs does
**not** itself prevent double-dipping: discovery cohort, frozen definition and
evaluation role must be bound to actual artifacts and enforced by each branch.

Q07 is a **dependent evidence transformation**, not an unconditioned new biological
comparison. It may consume frozen Q01 markers, Q04 contrasts, Q05 weights or
qualified external inputs; restricting it to two source IDs would exclude valid
descriptive uses. Marker enrichment remains marker characterization. It cannot
upgrade descriptive markers to patient-level condition effects. Q06 directly
compares sample measurements; Q04 → Q07 interprets a gene-level contrast.

### Eligibility and implementation boundaries

- **Scientific design:** units, pairing/site/time, reference comparability,
  feature discovery/evaluation roles and intended inference. Cross-organ,
  adjacent/healthy and atlas comparisons explicitly review tissue/site, collection,
  assay/platform and residual confounding. Missing data can narrow the claim;
  they cannot be repaired by a successful function call.
- **Input readiness:** required metadata, counts/normalization, score definitions,
  reviewed identity and (only for relevant branches) malignancy evidence, with
  provenance. Reuse Q01/Q02 artifacts when suitable; do not recursively run R01.
- **Implementation support:** exact task/design/version, installed method support
  and permitted output contract. An eligible unimplemented design is distinct
  from a non-identifiable comparison. The pilot reports review declarations as
  `DECLARED_NOT_INDEPENDENTLY_VERIFIED`, never as independent scientific approval.

### Migration bridge (explicit versions, no historical relabeling)

| Historical ID | Design-catalog destination | Migration rule |
| --- | --- | --- |
| Q1 | Q03 + Q06 | Executable coupled evidence views; preserve the original joint BH family |
| Q2 | Q11 | Existing sample covariation prototype only; Q12/Q13 need separate implementations |
| Q3 | Reference-design branches of Q03/Q04/Q06 and Eligibility | Preserve organ/reference review explicitly |
| Q4 | Q05; frozen measurements can feed Q06 | Explicit NMF/cNMF discovery, freeze and fixed-measurement adapters; recurrence and independent scientific validation remain separate |
| Q5 | Q10 | Q09 is a separate state-geometry task, not a substitute for clone evidence |
| Q6 | Q14 | Model/measurement transfer scope must be checked per method |
| Q7 | Q15 | Current bounded RNA-coverage evidence; does not establish target efficacy or safety |
| Q8 | Q16 | Separate development pilot; no public scheduler adapter |
| Q9 | Q14 + Q17 + Q18 | Separate measurement transfer, association and predictive evaluation |

Historical R01→new R02; R02→R04 (with R05 when relevant); R03→R06;
R04→R03; R05→R07; R06→R08. New R01/R05 add explicit entry coordinates.

Existing example filenames, tests, N1–N5 records and `run.json` values retain
their historical IDs. Research specifications declare `catalog_version` and
`schema_version`. The v0.1 run record retains `legacy_task_id="Q1"`; v0.2 tasks
declare exact versioned `question_ids`. Unversioned new IDs are not accepted.
Before promoting v2 to the sole public catalog, switch
README/navigation/examples together and retain historical aliases only in
compatibility/provenance sections. This bounded pilot is not that global switch.

The remaining sections document the **legacy Q1–Q9/R01–R06 implementation and
evidence contracts**. Their numeric IDs are not interchangeable with v2 IDs.

## 1. Claim-specific evidence requirements

Assign tiers to a claim or use, not permanently to an entire Python module.
One module can provide both ordinary support and a separately evaluated method.

| Tier | Responsibility | Required evidence |
| --- | --- | --- |
| T1 | A comparative scientific or methodological contribution | Defined scope, frozen endpoint, realistic comparators, independent evaluation, uncertainty, ablation and failure analysis |
| T2 | Scientifically usable supporting estimates or classifications | Relevant implementation checks, design validity, calibration/reference accuracy and real-data checks; no superiority contest required |
| T3 | IO, rendering and convenience behavior | Relevant correctness, data preservation, compatibility and output checks |

A wrapper used to support a scientific conclusion must meet the corresponding
T2/T1 burden; its location under `tools/` does not exempt it. Engineering success
is not accuracy evidence. Simulations can demonstrate statistical calibration
under specified assumptions but cannot alone establish external performance.
Existing `NOT_EVALUABLE`, `CONTRACT_PASS_NOT_PERFORMANCE` and
`SIMULATION_PASS_NOT_EXTERNAL` statuses retain their current gate meanings.

Motivation is distinct from benefit: literature can establish a failure mode;
reference data can characterize it; scLucid needs comparative evidence for its
own claimed improvement. Own-project incidents are valuable product evidence,
not a necessary condition for every scientific claim.

## Research-entry cards

**Historical v1 cards below:** R01–R06 here retain the old meanings. Current
entries are R01–R08 + R-custom in the [generated catalog](research_catalog.md).
In particular, historical R01 maps to current R02, and historical R02 maps to
current R04. These cards are design history, not current adapter-availability tables.

**Status: documentation design, version 0.1, 2026-11-11.** These entries connect
researcher intent to eligible Q tasks. They are not implemented routing APIs or
new biological findings. R IDs identify overlapping research contexts; Q IDs
identify composable analytical questions, S IDs risks, and C1–C3 candidate
software/method contributions. This section owns entry/card definitions; the
[roadmap](roadmap/index.md#research-entry-plan) owns their execution and evaluation.

The following 2026-11-12 clarification distinguishes the scenario layer from the
task layer. R01–R06 are entry families, not fully specified study questions. Each
project instantiates an entry with a population, phenomenon, intended use and
claim. The informal “C layer” in figure discussions means this research-scenario
layer, not the existing C1–C3 contribution hypotheses. Keep R IDs in repository
records and use “Research questions” / “Analysis tasks” as the figure labels.

| Entry | Researcher's question | Candidate tasks, conditional on design | Card maturity |
| --- | --- | --- | --- |
| R01 · 患者间状态与生态异质性 / Patient heterogeneity | Which malignant or microenvironment states recur, which are patient-specific, and how are they distributed across patients? | Q4 for needed program discovery; Q1 for eligible fixed-feature comparisons; Q2 for sample-level relationships | Detailed design card below; component evidence does not validate the full entry |
| R02 · 治疗反应、残留与复发 / Treatment-associated states | What baseline features relate to response, and which states persist or change after treatment? | Q1/Q4; Q5 only with suitable clone/lineage data; later Q7/Q8/Q9 only for separately supported uses | Detailed design card below; only the scoped two-condition Q1 path is currently executable through its example |
| R03 · 肿瘤生态系统与空间组织 / Ecosystem and spatial organization | Which states co-occur, occupy related neighborhoods or have evidence consistent with signaling? | Q2 sample-level prototype; spatial and communication branches require separate inputs/methods and validation | Overview only; no complete spatial/communication task declared |
| R04 · 疾病进展、侵袭与转移 / Progression and metastasis | How do primary, metastatic, recurrent or stage-specific tissues differ? | Q1 comparisons, Q3 references, Q4 programs; Q5 with appropriate genetic/lineage evidence | Overview only; pairing, organ and treatment confounding require review |
| R05 · 靶点与干预选择 / Target and intervention priorities | Which candidates merit experiments in which patients/states, with what normal-tissue evidence gaps? | Q6 model applicability; planned Q7/Q8 | Overview only; no efficacy or safety claim from expression/prediction |
| R06 · 患者分层与临床测量 / Clinical measurement and stratification | Can a frozen feature be measured independently and retain its intended clinical relevance? | Features from Q1/Q2/Q4; planned Q9 | Overview only; association, prognosis, prediction, treatment benefit and assay feasibility are distinct uses |

### Entry-to-task mapping

| Responsibility | Research entry / instantiated scenario | Q task / supported branch |
| --- | --- | --- |
| Scientific scope | Why this question matters, in which population/context, and what decision or understanding is sought | The bounded analytical question and evidence object that can address one part of that concern |
| Design | Subquestions, alternative explanations, required observations and whether the overall evidence route is feasible | Eligible units, measurements, contrast/target quantity, assumptions and unsupported designs |
| Output | Synthesis: what answers the original question, what conflicts, what remains unknown and which evidence is needed next | Estimates/descriptive summaries, uncertainty, coverage, sensitivity, provenance and non-estimable outcomes |
| Evaluation | Appropriate task selection and handoffs, evidence sufficiency, interpretation and user effort | Component correctness plus task/version/design/use-specific performance; no blanket “Q validated” label |

Entries and tasks have a **conditional many-to-many mapping**. A connection means
“this task can supply the named evidence if the design/input is eligible,” not
ownership, mandatory execution, or automatic scientific validation. A narrow
research question may need only one Q. A more complex question may require
several Qs and evidence outside scLucid; no number of successful Q runs fills a
missing comparison, intervention or independent evaluation.

For each instantiated subquestion, record:
**subquestion → required evidence → eligible Q branch or external/manual step →
output/source rows → supported interpretation → unresolved alternatives**.
Use this mapping in the existing case specification/report; no new generic
engine or duplicate task registry is required. An eligible but unimplemented
branch is different from a scientifically unidentifiable comparison.

The following examples explain the links, rather than prescribing pipelines:

| Research purpose | Testable subquestion / requested evidence | Conditional task mapping | Return to the research question |
| --- | --- | --- | --- |
| R01: relate patient clinical/pathological differences to tumor and microenvironment features | Which measured features differ across eligible patient groups? | Q1 with fixed features and a supported contrast; no group test if the objective is only a patient distribution | A scoped group association or descriptive heterogeneity, not an automatically discovered clinical subtype |
| R01 or R02: determine whether a candidate state definition is reusable | Which programs recur and which are patient-specific? | Q4 only when discovery/recurrence analysis is needed; compatible frozen features can be reused directly | Recurrence/coverage evidence contributes to generality; it does not explain clinical differences by itself |
| R02: characterize states associated with residual disease or response differences | Do fixed composition/state measurements change within genuinely paired patients? | Q1 paired-two-condition branch with actual site/time/identity review | Treatment-associated change; response association remains unanswered without response labels/design, and causation remains unestablished |
| R02 or R03: assess a candidate microenvironment explanation | Do defined tumor and microenvironment features co-vary? | Optional Q2 sample-level prototype; spatial/communication evidence has separate requirements | Association supports a candidate explanation, not proof of a spatial niche or causal signaling |
| R02 or R04: investigate a clone-related explanation | Are measured states related to genetic clones or lineage evidence? | Q5 only with suitable evidence and a scoped implementation; expression alone is insufficient | Clone–state association may constrain an explanation; selection versus induction is not automatically resolved |

Baseline response association, paired change, residual-only description and
comparative-treatment benefit retain the distinct branches in the R02 card.
For R05/R06, target/intervention/clinical-use purposes similarly require multiple
evidence roles, even where the entry title resembles Q7/Q8/Q9. Q7's prioritization
output does not establish drug safety/efficacy, and a Q9 association or transport
result does not establish a deployable clinical assay.

Task handoffs must preserve feature versions, patient/specimen mapping,
population definitions, denominators, coverage and discovery/evaluation roles.
Q4 discovery followed by Q1 exploration in the same cohort is not automatically
invalid; label it exploratory and account for any outcome-informed selection.
Do not call that reuse independent confirmation.

The scenario-level result should mark each original subquestion as **supported
within scope, challenged, inconclusive, not assessed, or not identifiable**,
with evidence pointers and a reason. These are proposed report categories,
not new runtime statuses or a replacement for the existing gate vocabulary.
Missing evidence is not a negative result. Evidence synthesis closes the loop
back to the research purpose; a task-completion checklist does not.

### Shared card and evidence checks

Every instantiated card records the following fields. Missing requirements
change the supported question or result, rather than merely adding a disclaimer.
These are review requirements; automated enforcement must be labeled separately.

| Field | Required decision or record |
| --- | --- |
| Question and use | Clinical/biological observation, primary question, target quantity or descriptive objective, intended decision and claim type |
| Design and minimum inputs | Assay/provenance, population, patient/animal, specimen/site, condition, actual time/pairing, biological replication, labels and missingness; enough coverage for the named estimator, not a universal patient-count cutoff |
| Task selection and maturity | Q/version/design branch, compatible inputs, required human choices, external methods and unsupported steps; method availability is not task validation |
| Outputs | Unit-level estimates and uncertainty when estimable, denominators, sample/feature coverage, excluded/non-estimable rows, source-linked figures and execution provenance |
| Alternatives and falsifiers | Plausible measurement, composition, identity, patient/site/batch and causal alternatives; results or experiments that distinguish them |
| Evidence profile | Measurement/identity, design identifiability, robustness/replication, mechanism support and transport/intended use assessed separately; no universal maturity ladder or scalar score |
| Cross-source alignment | Evidence source, assay, patient/specimen/site/time mapping, feature definition, contrast/outcome match, measured versus inferred status, reference overlap and uncertainty; alignment may be impossible and must remain visible |
| Data use and independence | Which patients/outcomes/references informed discovery, fitting, selection, thresholds and evaluation; orthogonal measurement on the same specimen is different from independent-patient replication |
| Stop, narrow or reframe | Identify the affected estimate/claim, reason, permitted descriptive fallback and evidence needed to resume; do not silently switch question or treat missing evidence as a negative result |
| Interpretation and next evidence | Supported, exploratory and unsupported statements; conflicting evidence retained; the smallest next measurement, cohort or intervention that addresses the remaining question |

Task-specific consequences of these shared checks:

- **Q1:** keep captured-cell composition separate from fixed within-population
  state measurements. Pseudobulk cannot manufacture independent replicates;
  multiple specimens/captures from one patient retain their hierarchy.
- **Q4:** patient differences are not automatically technical batches. Report
  recurrent and credible patient-specific programs, coverage and technical/CNV
  sensitivity. Do not force integration or rediscover programs when a suitable
  frozen definition already exists. Marker/program labels do not prove function
  or malignancy, and held-out evaluation must not influence feature selection.
- **Q2:** sample co-occurrence, spatial organization and candidate communication
  are distinct evidence types. Spatial work needs coordinates, patient/section/FOV
  hierarchy, relevant boundaries and a justified null model. Neither positive
  abundance correlation nor a fixed 20–50 micrometer radius is a universal
  eligibility rule. Several scores from the same RNA matrix are not independent
  experimental confirmations. Inconsistent evidence remains reportable.
- **Q5:** malignant genetic clones, T/B receptor clonotypes and lineage labels
  have different meanings. Shared clonotypes, pseudotime or two snapshots alone
  do not establish migration direction, state conversion or selection versus
  induction. Evidence requirements follow the actual claim.
- **Q7/Q8:** distinguish RNA coverage, protein/localization, functional
  dependency, normal-reference coverage and measured perturbation from model
  predictions. Undetected expression is not proven absence or safety; an inferred
  regulator is not automatically a functional driver.
- **Q9:** distinguish association, prognosis, prediction, incremental value,
  treatment-benefit prediction and measurement feasibility. Outcome-informed
  discovery makes that cohort part of development, even if it is an external
  bulk cohort. Freeze features before independent evaluation; evaluate leakage,
  calibration and clinical-baseline comparisons where prediction is claimed.

### R01 card: patient state and ecosystem heterogeneity

**Question/use:** Which measured states/programs recur across patients, which
remain patient-specific, and how are their distributions related to a declared
clinical/pathological grouping? Start with description; add a group contrast or
ecosystem association only when it is identifiable. Automatic clinical subtype
discovery and mechanism claims are outside the initial branch.

**Minimum design:** verified patient/specimen mapping, appropriate expression
input, reviewed population identity (including unresolved malignancy), site and
technical-batch information, feature coverage and actual clinical-label provenance.
Repeated specimens remain nested within patients. Discovery and evaluation roles
must be recorded before claiming recurrence in an independent cohort.

**Bounded path:** use frozen program/state definitions when suitable. If discovery
is necessary, use the scoped Q4 prototype with its current limits, freeze the
features and preserve patient-specific findings. Summarize patient/specimen
coverage and distributions. For a prespecified eligible two-condition comparison,
use Q1's existing independent or genuinely paired branch. Add Q2 only for a
declared sample-level association; it does not infer spatial contact. Without a
valid grouping, retain descriptive summaries rather than inventing a Q1 contrast.

**Outputs:** feature definitions/provenance; identity and coverage tables;
patient/specimen distributions; separate composition and within-population
effects where estimable; relevant patient-influence and measurement sensitivity;
source-linked plots; unresolved alternatives and next-evidence record.

**Alternatives/falsifiers:** unequal cell sampling, uncertain identity, CNV,
site and technical structure may explain apparent programs or group differences.
A program restricted to one patient or lost under justified sensitivity checks
weakens a recurrence claim but does not automatically invalidate a patient-specific
observation. An adequately measured independent failure to replicate challenges
generalization; inadequate assay coverage makes replication inconclusive.

**Stop/reframe:** no defensible malignancy identity means no malignant-specific
claim; insufficient biological replication limits inference to eligible
descriptive results; complete site/group confounding blocks attribution to the
group. Next evidence is selected from independent patients, orthogonal identity
measurement or a better matched design, according to the unresolved alternative.

**Current delivery status:** design card only. Existing Q1/Q4 execution/reuse
records are component evidence; no new R01 case, independent validation or
unassisted-user evaluation was performed for this update.

### R02 card: treatment response, residual disease and recurrence

**Question/use:** separate baseline response association, within-patient change,
residual-state description, treatment-benefit prediction and functional resistance.
The initial executable branch estimates treatment-associated two-condition
composition and fixed-score differences. It does not estimate a causal treatment
effect merely because the conditions are called pre/post treatment.

| Available design | Answerable direction to assess | Current route / limitation |
| --- | --- | --- |
| Baseline samples with later response labels | Baseline feature–response association | An independent two-condition Q1 contrast may support an unadjusted association if eligible; it is not a validated response predictor |
| Genuine pre/post pairs with matched context | Within-patient composition/fixed-score change | Existing `paired_two_condition / 1` Q1 example; no general multi-visit or covariate-adjusted model in this entrypoint |
| Residual samples only | Residual-state description; a comparison only with a defensible reference | Descriptive/manual review; neither treatment enrichment nor state transition can be inferred without the necessary comparison |
| Appropriate comparative-treatment design and outcome | Differential treatment benefit | Requires a suitable interaction/causal or predictive design and evaluation; not implemented by the Q1 example; Q9 remains planned |
| Genetic/lineage or controlled functional evidence | Clone–state relationships or context-specific mechanism tests | Conditional Q5 or separately evaluated perturbation evidence; no automatic causal upgrade or implemented Q8 promise |

**Minimum design:** patient/specimen IDs; actual therapy/exposure and sampling
times; tissue/site; response definition and measurement timing; genuine pairing;
reviewed populations and fixed score definitions; biological-unit coverage and
missingness. Assess both site/time confounding and missing post-treatment samples.
No treatment-response labels or pairing may be inferred from expression.

**Task composition/output:** optional Q4 discovery precedes feature freezing;
Q1 yields separate abundance/state effects, intervals, denominators, coverage,
patient-level observations and leave-one-unit influence for its supported design.
Q2 may add a separately scoped association. Q5, Q7/Q8 and Q9 require additional
data/designs; they are not compulsory subsequent steps. Link each interpreted
finding to result rows, sensitivity, remaining alternatives and the next evidence.

**Alternatives/falsifiers:** changes may reflect specimen/site, sampling,
composition, exposure or patient selection. A change driven by one patient
weakens a general claim; discordant patient trajectories are valid findings,
not a failure to find a universal resistance program. Repeated snapshots and
expression geometry alone do not distinguish selection from induction.

**Stop/reframe:** invalid pairing, non-identifiable contrast or unsupported
adjustment blocks that estimate. Lack of lineage/function data blocks state-
conversion or resistance-mechanism claims while permitting eligible association
results. If no valid comparator exists, report residual-state description.
Choose independent clinical replication, additional temporal/lineage sampling
or functional perturbation only for the particular remaining question.

**Current delivery status:** design card only; existing Q1 applications are
development/reuse evidence, not a newly executed R02 case or independent
treatment validation. DSRCT is a candidate context subject to actual data audit;
its mention does not select a dataset, authorize project analysis or fix the
paper theme.

### Basis and limits of this refinement

The 2026-11-11 user discussions motivate the entry/task separation and evidence
checks. The supplied five-theme oncology overview is a source of candidate
scenarios, not a systematic field survey or a validated protocol. Journal/impact-
factor tiers, algorithm-count prescriptions, universal spatial radii and claims
of automatic causal inference are not adopted. No new literature corpus or
method benchmark is claimed by this documentation update. Targeted primary-source
checks from the discussion support the following bounded distinctions:

- [Squair et al.](https://pubmed.ncbi.nlm.nih.gov/34584091/): biological-replicate
  handling in differential expression; no universal superiority claim for scLucid.
- [NicheNet](https://pubmed.ncbi.nlm.nih.gov/31819264/): expression and prior-network
  ligand–target prediction; it does not replace causal validation in the study.
- [Milo](https://pubmed.ncbi.nlm.nih.gov/34594043/) and
  [EcoTyper](https://pmc.ncbi.nlm.nih.gov/articles/PMC8526411/): graph-neighborhood
  differential abundance and cell-state/ecosystem discovery are distinct tasks.
- [Scissor](https://www.nature.com/articles/s41587-021-01091-3): phenotype-informed
  discovery. The no-reuse-as-independent-validation rule above is a design
  requirement derived from that data use, not a new reported result of the paper.

## 2. Research-task catalog

**Historical Q1–Q9 catalog below:** these IDs are not the zero-padded current
Q01–Q18 IDs. Use the [migration map](research_catalog.md#historical-identifiers)
and current executable catalog for new specifications; preserve historical runs.

Implementation update (2026-09-18): sample-level abundance/state tables, two-visit change comparisons, leave-one-unit sensitivity, and frozen-pair ecosystem validation now have callable APIs and synthetic regression checks. See [implementation scope and evidence](sample_research_tasks_20260918.md). This does not establish real-cohort performance or complete Q1/Q2 scientific validation.

This catalog is the canonical map of scLucid's composable analytical questions.
The [research entries](#research-entry-cards) provide the upper-level context;
design eligibility determines which Q branches can actually be used.
A Q entry specifies a reusable biological question and its comparison or
descriptive objective. A project instantiates it with a particular study design,
population, program and contrast. The
[module definition](SCLUCID_STRATEGIC_IMPLEMENTATION_PLAN.md#what-constitutes-a-research-question-module)
connects question, design, shared analysis, research outputs, interpretation,
evaluation and reuse. Existing entries retain their IDs and maturity; newly
added entries are explicitly planned. Catalog membership alone does not imply
an executable or scientifically validated module.

S scenarios identify analytical risks within a research task, while C claims
specify candidate benefits to evaluate. Shared functions can serve several Q
modules. Treatment or drug-specific applications instantiate suitable questions;
new designs and scientific claims require explicit additional support.

All nine task cards below now specify **target quantity → eligible design →
function chain → outputs → validation → stop rule** (2026-11-10 follow-up).
They are design contracts, not nine implemented workflows. Existing functions
are named only where reusable within their current contracts; steps labeled
planned and their stop rules still need implementation and verification.
Project-specific inputs, numerical thresholds, comparators and data roles must
be frozen before the corresponding evaluation; this card completion does not
assign them or close M0. Q1 remains the next development task; Q7–Q9 stay planned.

| ID | Research question | Required comparison and output | Supporting scenarios | Priority/status |
| --- | --- | --- | --- | --- |
| Q1 | Does treatment/progression alter composition, within-population programs, or both? | Biological-unit contrasts, explicit denominators, paired effects where real pairing exists, sensitivity and evidence-linked figures | S1–S5, S8, S10–S13 | Executed CRC application, distinct-project reuse and scoped estimator checks; independent scientific validation pending |
| Q2 | Which malignant and TME states co-vary, and which relationships replicate? | Sample-level features, adjusted/stratified associations, stable modules or continuous axes, external replication | S1–S9, S11–S14 | Second prototype; not validated |
| Q3 | Which states are tumor-associated relative to adjacent and healthy tissue? | Distinct reference groups, same-lineage comparison, tissue/assay checks | S1, S6, S8, S10, S11 | Later/reference design |
| Q4 | Which malignant programs recur across patients? | Patient coverage, within-patient variation, independent study validation, technical/CNV sensitivity | S1, S6–S9, S11 | N1–N4 two-patient PDAC development execution plus N5 bounded Lee CRC single/joint reuse and frozen projection; candidate labels and within-study held-out patients do not establish independent biological validity |
| Q5 | How do clones or lineage labels relate to expression states? | Clone×state overlap, real time/lineage evidence and uncertainty | S3, S8, S11, S13 | External-evidence task, deferred |
| Q6 | Which patient features are represented in models, and which model findings transfer to human disease? | Within-system validation, feature coverage, ortholog mapping where needed, program-level transport and discordance | S8, S11, S15 | Separate later evaluation |
| Q7 | Which targets merit intervention testing, given target-population coverage and normal-tissue expression risk? | Patient-resolved target coverage, specificity, modality/localization evidence and normal-reference gaps | Q1/Q3/Q4 features; target-specific evidence | Planned translational task; formerly E1; no executable task declared |
| Q8 | How might a specified perturbation change a defined cell population, and which candidate interventions merit experiments? | Context/control-specific predicted responses, applicability, baseline comparison and experimental priorities | Q1/Q4 states, Q6 model suitability and perturbation evidence | Planned task; no validated perturbation-prediction backend integrated |
| Q9 | Do frozen single-cell features transfer to independent clinical cohorts and retain the intended outcome association or predictive value? | Measurement-transfer diagnostics, patient-level outcome evaluation, clinical comparators and explicit failure/discordance | Q1/Q2/Q4 features; independent clinical evidence | Planned translational task; formerly E2; no executable task declared |

Q7–Q9 are first-class **planned questions**, not new implementation or maturity
claims. They make the translational exits visible in the main catalog. Earlier
records using E1/E2 remain valid historical aliases: **E1 → Q7; E2 → Q9**.
Q8 adds a distinct perturbation-response question. Existing Q1–Q6 IDs and run
bindings are unchanged. The three exits are optional and need not form a
sequence; a Q9 cohort association can start directly from Q1/Q2/Q4 features.

### Study-design and figure map (2026-11-10)

This refinement implements the current positioning/design discussion. The
[source-linked M0 matrix](M0_LITERATURE_PARADIGM_MATRIX_20261110.md) records
representative studies, access depth, observed study outputs and proposed reuse.
The earlier calibration below remains a dated seed record. Neither publication
prestige nor a repeated figure style establishes a universal research standard.
These specifications do not upgrade the implementation/evidence status above.

| Task | Eligible study-design archetypes and branches | Research outputs / figure roles | Evidence needed for stronger interpretation |
| --- | --- | --- | --- |
| Q1 | Independent-condition cohorts; real paired visits; baseline response association; between-response-group differences in two-visit changes | Eligibility and pairing coverage; separately labeled abundance/state effects with intervals; paired observations; influence and sensitivity displays | Causal intervention effects require an identifying design; treatment-benefit prediction requires a treatment comparison. Baseline association is not a validated predictor. |
| Q2 | Cross-patient tumor/TME features; repeated regions nested within patients; spatial neighborhoods when measured | Feature/denominator table; adjusted or stratified associations; continuous axes or supported ecotypes; frozen external replication; spatial views only for spatial inputs | Co-variation, proximity, ligand/receptor transcripts and functional signaling are separate evidence types. Co-abundance is neither required nor sufficient for signaling. |
| Q3 | Healthy versus adjacent tissue; matched tumor/adjacent tissue; primary/metastatic lesions with organ/site-aware references | Same-lineage/reference contrasts; reference coverage and mismatch table; site-stratified effects; missing comparison cells | Adjacent is not necessarily healthy. Organ/platform confounding is not removed merely by atlas mapping; cross-sectional stages do not establish progression trajectories. |
| Q4 | Multi-patient program discovery; fixed program projection; independent-study recurrence | Program definitions/versions; patient-by-program coverage and usage; private/unassigned programs; discovery/projection separation; sampling/CNV sensitivity | Within-patient factorization does not prove CNV independence. Shared genes or mixed usages do not establish a new discrete clone, state transition or mechanism. |
| Q5 | Genetic clones, receptor clonotypes or experimentally traced lineages linked to expression; temporal selection/transition hypotheses | Clone/lineage-by-state tables; ancestry source/confidence; time/withdrawal/tracing evidence when present; competing explanations | RNA-inferred CNV is not orthogonal genotype truth. A clone can contain multiple states; selection and induction can coexist. |
| Q6 | Human-to-model feature coverage; model-to-human transfer; distinct same-species organoid and cross-species branches | Target-state coverage and missing components; program preservation and discordance; assay/ortholog coverage; task-specific model suitability | Expression similarity does not establish functional or pharmacologic fidelity. Species, culture and absent immune/stromal compartments require explicit assessment. |
| Q7 | Target nomination in a reviewed population across patients, with suitable normal references and a specified therapeutic modality | Target coverage/specificity table; patient heterogeneity; localization/protein evidence; normal-tissue risk and missing evidence | RNA nomination does not establish accessible protein, internalization, efficacy or a therapeutic window. A predictive model is not independent target validation. |
| Q8 | Genetic, compound or signaling perturbations with declared context, comparator, strength/dose and time; separate observed and predicted evidence | Intervention-by-population gene/program effects; supported distribution summaries; applicability/coverage; baseline comparison; prioritized validation experiments | KO, CRISPRi, activation and drug exposure are distinct interventions. Transcriptomic response does not establish killing, resistance reversal, combination synergy or clinical benefit. |
| Q9 | Frozen signatures/ecotypes transported to independent bulk, spatial or single-cell clinical cohorts with suitable endpoint data | Assay/feature transfer checks; eligible patient coverage; outcome effects or predictive performance; clinical-baseline comparison; calibration where applicable | Prognosis, response prediction, treatment-benefit prediction and clinical utility need separate designs. Final-test outcomes cannot select features, thresholds or models. |

Task separation follows questions, eligible comparisons and interpretation, not
unique mathematical algorithms. Methods may be shared across Q entries. Q1's
generic condition comparison remains available; a treatment narrative does not
replace other supported uses. Q6's bidirectional design refines its intended
scope without declaring new implementation. Preserve original IDs in all
existing runs, tests and evidence links.

#### Candidate transitions and translational task definitions

The initial M0 pass treated E1/E2 as extensions. The translational follow-up
on the same date promotes their question definitions into Q7/Q9 and adds Q8;
all three remain planned. The
[targeted literature addendum](M0_LITERATURE_PARADIGM_MATRIX_20261110.md#translational-and-perturbation-follow-up-2026-11-10)
records the supporting sources and access limits separately from the original
20-study corpus. A virtual-cell model is an optional method for Q8, not a
question, readiness grade or guarantee of biological realism.

| Candidate | Inputs and bounded output | Added evidence / stop rule | Current status |
| --- | --- | --- | --- |
| State-transition/plasticity task composition (Q1/Q4/Q5) | Reviewed identity, expression and actual time/lineage information where available; candidate gradients, state relationships and alternative explanations | Pseudotime is not real time. DTP/transition/reversibility claims need appropriate exposure, survival, temporal/lineage or withdrawal/rechallenge evidence; regulator function needs perturbation. | Design candidate, no new Q ID or validated task. Existing trajectory helpers are not evidence of a complete branch/transition workflow. |
| Q7 — Target prioritization and normal-tissue expression risk (formerly E1) | Defined target population/program, patient coverage, surface/localization priors and suitable normal references; candidate table with heterogeneity and evidence gaps | RNA does not establish accessible surface protein, internalization, efficacy or therapeutic window. On-target off-tumor risk differs from off-target binding; safety depends on therapeutic modality and exposure. | Planned; no executable Q7 task declared. |
| Q8 — Perturbation response and intervention prioritization | Reviewed baseline population, an explicit intervention/control, model-specific inputs and training/evaluation provenance; conditional predicted effects and experiment priorities | Observational atlases define states but do not alone establish intervention-response relationships. Unsupported contexts stay unsupported. Generated cells do not increase biological replication. | Planned; no validated Q8 adapter or response-prediction task declared. |
| Q9 — Feature transport and clinical-outcome evaluation (formerly E2) | Frozen feature definition, assay mapping and patient-level outcome/censoring/treatment metadata; measurement-transfer diagnostics and eligible outcome evaluation | No feature/cutpoint selection on final test data. Bulk association does not confirm a rare cell identity/function. Prognosis, response prediction, treatment-benefit prediction and clinical utility need different evaluations. | Planned; no executable Q9 task declared. |

Do not automatically delete proliferation, stress or broadly expressed genes
to create a supposedly purified signature. State the intended measurement,
compare plausible alternatives, and report when a modified signature measures
a different quantity. Similarly, atlas projection cannot guarantee background
subtraction and cNMF cannot guarantee technical-artifact removal.

#### Task evidence and maturity reporting

For each design branch, report four separate facts: implementation coverage,
actual execution/resource, technical checks and independent scientific
evaluation. T1/T2/T3 in section 1 retain their evidence-obligation meanings.
They must not be reused as a green/yellow/white maturity scale.

Keep patient influence, sampling stability, feature-definition sensitivity,
model assumptions and external replication as separate results. Prespecify a
small question-relevant set of plausible analyses, retain negative and
non-estimable outputs, and state when changes alter the estimand. Do not turn
agreement across arbitrary parameter choices into a confidence interval or
universal stability score. Leave-one-unit sensitivity is not predictive LOOCV.

### Task-card navigation

| Task | Card | Implementation scope |
| --- | --- | --- |
| Q1 | [Composition/state change](#q1-task-card) | Two supported execution branches; independent scientific validation pending |
| Q2 | [Ecosystem covariation](#q2-task-card-ecosystem-covariation) | Bounded prototype |
| Q3 | [Tissue-reference comparisons](#q3-task-card-tissue-reference-comparisons) | Later/reference design |
| Q4 | [Recurrent programs](#q4-task-card-recurrent-expression-programs) | Bounded development/reuse/projection |
| Q5 | [Clone–state relationships](#q5-task-card-clonestate-relationships) | Deferred external-evidence task |
| Q6 | [Patient–model fidelity](#q6-task-card-patientmodel-fidelity-and-transport) | Separate later evaluation |
| Q7 | [Target prioritization](#q7-task-card-target-prioritization-and-normal-tissue-risk) | Planned |
| Q8 | [Perturbation response](#q8-design-card-perturbation-response-01-draft-2026-11-10) | Planned |
| Q9 | [Clinical feature transport](#q9-task-card-clinical-feature-transport-and-outcome-evaluation) | Planned |

<a id="q1-task-card"></a>

### Q1 task card: paired treatment-associated change (0.2-draft, 2026-11-10)

This is the selected next **development-design scope**, not a frozen final
paper claim or a newly executed analysis. The current runnable two-condition
example is credited below. Source observations support the task's relevance;
they do not establish a scLucid benefit.

**Executable design branches (entrypoint contract v1, 2026-11-10):** Q1's
biological scope is broader than the supported execution branches below.
Branch versioning is separate from this task card's draft version and from
scientific validation status. Each declared contrast compares two conditions.

| Branch ID / version | Required method and design | Entry support |
| --- | --- | --- |
| `independent_two_condition` / `1` | `welch`; genuinely independent biological units, no pairing | Runnable; no adjusted model or validated response predictor |
| `paired_two_condition` / `1` | `paired_t`; actual complete pairs per endpoint, declared pairing column | Runnable; selected next development branch |
| Between-group two-visit change | Eligible longitudinal groups and `compare_paired_changes` | Helper only; not a supported Q1 entrypoint branch |
| Adjusted, multi-visit or treatment-benefit design | Design-specific model and evaluation required | Unsupported by the current entrypoint |

New project specifications should include the top-level field
`"design_branch": {"id": "paired_two_condition", "version": 1}` (or the
independent branch), matching `design.method`. Existing specifications without
this field remain compatible: the entrypoint records `legacy_method_mapping`
from their explicit method. Explicit invalid/mismatched branches or versions
are rejected before input loading/output creation. The resolved branch and
declaration source appear in `run.json` and figure legends; the original
specification is preserved. This checks the declared execution contract, not
the truth of patient identity or clinical eligibility.

- **Target quantity:** patient-averaged target-minus-reference changes in
  captured-cell abundance CLR and fixed within-population scores, estimated
  separately for eligible complete pairs per endpoint. Population means can
  change through substate mixing; they are not composition-free cell-intrinsic
  effects. Non-random missingness limits extrapolation to enrolled patients.
- **Eligible design:** reviewed patient/specimen/visit mapping, genuine pairs,
  assay and annotation provenance, fixed score genes/method/layer, population
  universe, denominator, minimum-cell rules and site/batch metadata. Independent
  contrasts use the separate Welch branch above. Missing populations/visits,
  measured zero abundance and unmeasurable scores remain distinct. Do not infer
  response or pairing from names or a publication's cohort-wide description.
- **Function chain:** existing `q1_composition_state.py` validates the spec and
  branch → `utils.validate_sample_metadata` →
  `analysis.sample_features.build_population_features` →
  `compare_population_features` (shared `analysis.scoring.compare_sample_scores`)
  → `leave_one_unit_out_scores` → source/figure/run export. Scores must already
  be computed upstream. `compare_paired_changes` is a separate two-visit,
  between-group helper, not connected here; adjusted/multi-visit models and
  pseudobulk gene DE are separate endpoints, not implied by this chain.
- **Outputs:** existing sample-design and population-feature tables, separate
  abundance/state effects with intervals and joint multiplicity accounting,
  whole-patient omissions, source-linked figures, specification and `run.json`
  with branch/version. Display eligible-pair coverage, patient trajectories,
  influence and all failures. External replication panels require an assigned
  independent cohort; execution completion is not scientific validation.
- **Validation:** compare with a competent patient-level workflow using the
  same estimands; test composition-only, score-only and null controls, malformed
  pairings, interval coverage and numerical agreement. Assess patient omission,
  eligibility, feature/annotation and denominator sensitivities separately.
  QC sensitivity needs suitable upstream inputs; filtered data cannot measure
  recovery of discarded cells. Freeze C2 diagnostic rules, comparators,
  meaningful margins and independent data roles before final evaluation.
- **Stop rule:** reject unsupported or internally inconsistent designs; retain
  non-estimable endpoints with reasons. Source auditing is still required for
  plausible but wrong identities and unreported confounders. Do not start final
  evaluation with unresolved required data roles/protocol fields. Reject a C2
  benefit claim if flags are uninformative, essentially all results are deferred,
  or competent comparisons show no meaningful advantage. Paired association
  does not establish absolute expansion, proliferation, causal adaptation, DTP
  identity or treatment benefit; Ki67 alone cannot resolve recruitment.

### Q2 task card: ecosystem covariation

**Card:** 0.1-draft, 2026-11-10. **Implementation:** bounded prototype with
synthetic checks; independent scientific validation pending. The existing
[Q2 specification](#q2-specification-malignant-state-and-microenvironment-relationships)
provides complementary design detail.

- **Target quantity:** a prespecified association between patient-level
  abundance/program features, optionally conditional on declared covariates.
  Continuous axes and candidate ecotypes are distinct outputs; neither is a
  required clustering result or proof of functional signaling.
- **Eligible design:** independent biological units with reviewed population,
  malignancy, feature/denominator, site and batch definitions. The current path
  requires one row per unit; repeated regions/visits need a justified upstream
  selection/summary or a separately evaluated model. Spatial proximity requires
  measured coordinates and a separate within-patient design.
- **Function chain:** existing `build_population_features` or compatible frozen
  Q4 summaries → explicit one-row-per-unit feature table →
  `tumor.microenvironment.covariation.analyze_ecosystem_covariation` → frozen
  feature/edge definitions → `validate_ecosystem_covariation` in independent
  data. Ecotype discovery and restricted ligand/receptor testing remain
  conditional extensions; the association chain does not implement them.
- **Outputs:** feature/denominator and missingness tables; all declared edge
  estimates, uncertainty and multiplicity results; patient-resampling stability,
  confounder diagnostics and frozen replication results. Keep spatial,
  ligand/receptor and functional evidence separately sourced when available.
- **Validation:** known-null/shared-driver controls; composition-only versus
  composition-plus-program comparisons; denominator, covariate and feature
  sensitivity; patient/study holdouts and actual source-overlap audit. Freeze
  edges before external testing. Co-abundance is neither necessary nor sufficient
  for signaling, and discovery on the same data can bias subsequent selection.
- **Stop rule:** no interpretable cross-unit contrast means no population-level
  network inference. Preserve insufficient/rank-deficient associations as
  non-estimable. No stable module or failed replication is a valid outcome;
  do not force ecotypes or replace absent functional evidence with a network.

### Q3 task card: tissue-reference comparisons

**Card:** 0.1-draft, 2026-11-10. **Implementation:** later/reference design;
shared comparison primitives exist, no complete Q3 task is declared.

- **Target quantity:** same-lineage abundance/state differences for separately
  named tumor-versus-adjacent, adjacent-versus-healthy or lesion-versus-organ
  reference contrasts. Site-specific contrasts may inform a subsequent
  cross-organ comparison; an atlas does not automatically subtract organ effects.
- **Eligible design:** reviewed tissue, organ, pathology, collection site,
  patient/pairing, assay and reference provenance, with comparable lineages and
  measurement coverage. Adjacent and healthy are separate reference groups.
  Matched and independent comparisons are separate branches; a disease effect
  fully confounded with organ/study/platform is not identifiable from these data.
- **Function chain:** planned reference-role/coverage audit → same-lineage
  selection and fixed measurements → reuse `build_population_features` and
  `compare_population_features` only for eligible Welch/paired contrasts →
  site/reference sensitivity → evidence export. Reference matching, multi-factor
  models and cross-organ contrast synthesis require further implementation;
  do not relabel a generic comparison as a complete Q3 workflow.
- **Outputs:** reference eligibility/mismatch matrix; patient/site coverage;
  separate contrast effects and intervals; reference-choice sensitivity;
  measured-zero/unmeasured distinctions and unsupported comparison rows.
  Candidate field effects remain associations, not proof of premalignancy.
- **Validation:** matched-lineage/assay controls, alternative normal references,
  leave-study/site-out analyses and compatible independent tissue replication.
  Check negative-control contrasts and measurement shifts; use orthogonal
  pathology/protein evidence for claims about lesions or tissue identity.
- **Stop rule:** if a required reference or overlap is absent, withhold that
  contrast rather than impute normality. If technical/site effects cannot be
  separated from disease, retain descriptive context only. Cross-sectional
  stages cannot establish temporal progression, and mapping alone cannot
  establish removal of organ background.

### Q4 task card: recurrent expression programs

**Card:** 0.1-draft, 2026-11-10. **Implementation:** bounded N1–N5 development,
reuse and projection evidence; independent biological recurrence pending.
See the [Q4 specification](#q4-specification-recurrent-malignant-expression-programs).

- **Target quantity:** frozen program activity, within-patient variation and
  deduplicated patient support for recurring versus private expression programs.
  Gene-weight similarity and restart consensus are not recurrence probabilities,
  genetic clones or evidence of a state transition.
- **Eligible design:** reviewed malignant selection, count/assay provenance,
  gene coverage and specimen-to-patient mapping; multiple independent patients
  for recurrence. Regions, ranks and restarts do not increase patient N.
  Discovery genes/ranks and holdout roles are selected without test outcomes.
- **Function chain:** existing `tumor.programs.run_malignant_programs` per
  specimen → `tumor.meta_programs.derive_meta_programs`; alternatively
  `tumor.programs_joint.run_joint_malignant_programs` for joint discovery with
  separate patient-resolved support. Then
  `tumor.program_annotation.freeze_program_reference` →
  `tumor.programs_joint.project_malignant_programs` →
  `tumor.program_features.build_program_sample_features`. The latter requires
  an exact N4 frozen-reference projection; joint fits are not local independent
  inputs to `derive_meta_programs`. Annotation remains supporting evidence.
- **Outputs:** eligibility/convergence diagnostics, spectra and usages with
  explicit scales, local-to-meta membership, patient support, private/unassigned
  programs, frozen reference/version, projection coverage/residuals and
  specimen-level features. Preserve missing/out-of-scope usage as unavailable.
- **Validation:** backend parity and known shared/private/null controls;
  rank/seed/depth/gene-coverage and malignant-selection sensitivity; single versus
  joint and balanced versus unbalanced discovery; CNV, lineage, cycle and stress
  alternatives; patient holdouts followed by frozen independent-study projection.
  Within-study holdouts and current reuse checks do not prove external recurrence.
- **Stop rule:** invalid matrices/selection block fitting; low coverage,
  non-convergence or insufficient patient support limit the affected outputs.
  Accept the absence of recurrent programs as a valid result. NMF/cNMF or within-patient fitting
  does not guarantee removal of CNV/technical effects; withhold disease-specific,
  causal or clinical claims without their separate evidence.

### Q5 task card: clone–state relationships

**Card:** 0.1-draft, 2026-11-10. **Implementation:** external-evidence task,
deferred; existing clone/trajectory utilities are not a validated Q5 chain.

- **Target quantity:** within-patient clone/lineage-by-state occupancy and
  association, including uncertainty in both assignments. A temporal branch
  estimates changes in clone/state representation; selection, induction and
  reversibility are separate hypotheses requiring discriminating evidence.
- **Eligible design:** matched genetic or experimental lineage labels and
  expression states, with patient, sample, time, exposure and coverage metadata.
  RNA-inferred CNV, DNA clones, receptor clonotypes and tracing barcodes carry
  different meanings and must not be interchanged. Time/withdrawal/tracing is
  required when the claim concerns transitions or reversibility.
- **Function chain:** planned lineage-source/identity audit → align qualified
  clone assignments with frozen Q4/Q1 states → within-patient contingency and
  uncertainty summaries → design-preserving null/sensitivity analysis →
  cross-patient synthesis and temporal evidence review. Existing CNV, clone or
  trajectory outputs are candidate inputs after audit, not ancestry ground truth;
  no new callable Q5 API is declared by this card.
- **Outputs:** clone×state counts and conditional frequencies, unassigned cells,
  assay/detection coverage, association estimates, patient-level evidence and
  competing-model table. Phylogenetic signal is conditional on a supported tree;
  do not manufacture a lineage tree from expression similarity.
- **Validation:** known independent/coupled controls; sparse-category, clone
  resolution and assignment-error sensitivity; nulls preserving patient/design;
  orthogonal genotype or tracing checks, independent patients and, when relevant,
  pretreatment detection, time course, withdrawal/rechallenge or perturbation.
- **Stop rule:** missing credible ancestry prevents a genetic-selection claim;
  missing temporal/lineage evidence prevents transition-direction inference.
  Keep cross-sectional coupling descriptive where valid. Shared states across
  clones do not prove induction, and lack of detected mutation does not prove a
  non-genetic mechanism. Selection and plasticity can coexist.

### Q6 task card: patient–model fidelity and transport

**Card:** 0.1-draft, 2026-11-10. **Implementation:** separate later evaluation;
no general model-fidelity task is declared executable.

- **Target quantity:** coverage and preservation of a specified human state,
  program or response in a candidate model, or transport of a model-derived
  feature to human disease. Declare direction, intended experiment and reference;
  there is no universal model-fidelity score.
- **Eligible design:** independent human donors and model biological replicates,
  with organ, disease, treatment, assay and compartment metadata. Separate
  same-species organoid/PDX branches from cross-species branches; identify host
  versus graft and immune/stromal compartments. Ortholog mapping, paralogs and
  missing genes need explicit coverage rules where applicable.
- **Function chain:** planned source/ortholog/assay audit → frozen feature
  mapping and within-system summaries → bidirectional coverage/discordance
  comparisons → experiment-specific model suitability report. Reuse qualified
  Q1/Q4 measurements only within their representation/species/assay contracts;
  current Q4 projection is not a cross-species adapter. Mapping and fidelity
  evaluation need their own implementation and validation.
- **Outputs:** patient/model×feature coverage and preserved/discordant/missing
  components; mapping losses, biological-unit uncertainty, candidate models for
  the named experiment and unresolved evidence. Distinguish absent compartment
  from failed measurement and quantitative difference from non-comparability.
- **Validation:** donor/model holdouts, same-system positive controls,
  alternative mapping/measurement choices and matched condition comparisons;
  use protein, histology or actual perturbation responses for corresponding
  fidelity claims. Audit shared sources and training/reference overlap.
- **Stop rule:** inadequate target-state or measurement coverage prevents an
  affirmative suitability claim for that experiment; preserve the mismatch as
  a result. Expression similarity alone cannot establish pharmacologic efficacy,
  functional equivalence or human safety. A negative model audit can guide a
  different experiment without invalidating every other use of that model.

### Q7 task card: target prioritization and normal-tissue risk

**Card:** 0.1-draft, 2026-11-10. **Implementation:** planned; formerly E1,
no executable Q7 task declared.

- **Target quantity:** patient-resolved target-population coverage, expression
  and specificity relative to other disease and normal compartments, combined
  with modality-specific evidence for experimental prioritization. These are
  separate evidence dimensions, not an estimated therapeutic window.
- **Eligible design:** frozen target population/program, biological-unit and
  tissue metadata, suitable normal references, feature/assay coverage and a
  specified intervention modality. Surface targeting needs localization/protein
  accessibility evidence; intracellular targeting needs its own engagement and
  dependency evidence. Missing normal tissue is not evidence of safe expression.
- **Function chain:** planned versioned target/localization annotation join →
  sample-level expression/detection and specificity summaries → patient coverage
  → Q3-compatible normal-reference audit → modality-aware evidence/ranking table.
  Q1/Q4 can supply reviewed populations and features; database adapters,
  scoring/ranking rules and Q7 export remain to be implemented. Do not rank genes
  as targets solely because they belong to a therapy-signature gene set.
- **Outputs:** candidate table with patient heterogeneity, target/non-target
  expression, normal-organ coverage/gaps, localization/protein/dependency evidence,
  uncertainty and explicit ranking rationale. Separate on-target off-tumor
  expression risk from off-target binding; list required follow-up experiments.
- **Validation:** assay/annotation/normal-reference sensitivity, independent
  patient coverage and reference-target controls; compare with a simple
  expression/specificity ranking before claiming added value. Validate relevant
  protein accessibility, engagement/internalization, function and normal-tissue
  effects experimentally as required by the therapeutic modality.
- **Stop rule:** inadequate normal coverage withholds a safety comparison, not
  necessarily all target nomination. Missing localization or engagement evidence
  limits the modality-specific claim. RNA or Q8 predictions cannot establish
  efficacy, accessible surface protein, internalization or a therapeutic window;
  retain conflicting evidence and candidates with insufficient support.

### Q8 design card: perturbation response (0.1-draft, 2026-11-10)

**Implementation:** planned; no validated perturbation-prediction adapter
integrated. Virtual-cell models are optional backends, not task maturity.

- **Target quantity:** for a declared population/context, intervention, matched
  control and time, predict gene-expression or frozen-program changes.
  Distributional changes require backend-specific support and evaluation.
  Rankings prioritize experiments, not treatment recommendations; Q8 predictions
  do not independently validate Q1/Q4 states or Q7 targets used as inputs.
- **Eligible design:** explicit KO/CRISPRi/CRISPRa/overexpression, compound or
  signaling exposure, applicable dose/strength, duration, control, species,
  assay, baseline state and true experimental unit. Record backend/checkpoint,
  modality/vocabulary/scale, training sources, supported contexts, adaptation
  and use terms. Protein- or cell-line-trained models are not automatically
  eligible for patient scRNA. Unspecified exposure cannot become a model default
  reported as an observed patient treatment.
- **Function chain:** planned model/input-domain and overlap audit → one
  optional adapter plus simple baselines → intervention/control predictions →
  frozen gene/program summaries → applicability/uncertainty evaluation →
  experimental-priority export. Reuse eligible representations without replacing
  authoritative counts. First evaluate one supported public perturbation context;
  no foundation-model training platform or new public API is implied. Existing
  therapy-signature scoring is not a perturbation-response backend.
- **Outputs:** intervention×population predicted effects, measured controls in
  separate tables, supported distribution summaries, applicability/unavailable
  rows, uncertainty status, checkpoint/input provenance and experiment priorities.
  Model agreement or sampling variability is not calibrated uncertainty;
  simulated cell pairs do not establish individual cell fate or add biological N.
- **Validation:** freeze splits for claimed unseen interventions, contexts,
  donors, combinations or dose/time; audit training/reference overlap and real
  biological replication. Compare applicable no-change, mean/linear and
  combination-additive baselines using response deltas, effect sizes, rankings
  and claimed distribution metrics, not whole-profile correlation alone. Test
  outcomes score frozen predictions, never select models/features/metrics.
  Experimental follow-up addresses engagement, viability/function, dose/time
  and, when required, orthogonal perturbation/rescue; Q6 can guide model choice.
- **Stop rule:** unsupported input/intervention/context must be declined or
  explicitly limited to unevaluated hypothesis generation. Unresolved overlap
  precludes an independent-performance claim. Failure against suitable baselines
  rejects the claimed improvement. Observational-only simulation does not
  establish intervention response; predicted state loss is not cell death,
  genetic perturbation is not drug exposure, and synergy needs its own reference
  model/data. Patient-tumor transfer and clinical benefit require separate evidence.

### Q9 task card: clinical feature transport and outcome evaluation

**Card:** 0.1-draft, 2026-11-10. **Implementation:** planned; formerly E2,
no executable Q9 task declared. Q9 may start directly from Q1/Q2/Q4 without Q8.

- **Target quantity:** measurement transport of a frozen single-cell feature
  and its prespecified patient-level outcome association or predictive
  performance. Distinguish prognosis, response prediction within a treatment
  setting, comparative treatment benefit and clinical decision utility.
- **Eligible design:** independent patients with compatible bulk/spatial/scRNA
  measurements and endpoint, time-origin, follow-up/censoring, treatment and
  clinical-covariate metadata. Declare baseline versus on-treatment intended use;
  postbaseline features need an appropriate landmark/time-dependent design.
  Spatial spots/cells are not additional outcome replicates. Treatment-benefit
  claims require an identifying treatment comparison, not a single treated arm.
- **Function chain:** planned feature/assay coverage and source-overlap audit →
  frozen mapping/scoring or eligible deconvolution → patient-level feature and
  outcome table → prespecified association/prediction model → independent
  evaluation against clinical baselines. Q1/Q2/Q4 supply frozen features;
  measurement-transfer, endpoint models and validation orchestration still need
  implementation. Existing bulk/survival helpers are not a validated Q9 chain.
- **Outputs:** feature/model versions, coverage and excluded/unmeasurable cases,
  eligible patient/event counts, effect estimates and uncertainty; discrimination
  and calibration for predictive claims, clinical-baseline comparisons and
  subgroup/transport failures. Report outcome association separately from evidence
  that a bulk signature actually measures the intended rare cell state.
- **Validation:** freeze features, preprocessing, model and any decision-required
  threshold without final-test outcomes; nest development tuning and split by
  patient/study. Check measurement specificity and abundance/state confounding,
  missingness/censoring assumptions and compatible independent-cohort replication.
  Do not automatically remove proliferation/shared genes: assess whether proposed
  purification changes the estimand. Prespecify endpoint/multiplicity scope and
  meaningful incremental benefit over clinical covariates before final testing.
- **Stop rule:** unresolved leakage/overlap or incompatible measurement blocks
  an independent transport claim; inadequate endpoint information limits the
  corresponding analysis. No significance-driven cutpoint or feature rescue on
  the test cohort. Prediction does not establish treatment benefit or clinical
  utility; absent independent evidence retains exploratory status. Failed
  transport/calibration is reported, not hidden by relabeling the signature.


### Literature calibration record (2026-11-03)

This checkpoint records the 2026-11-02 discussion and its representative
literature checks. The six examples below were checked through publisher pages
and/or PubMed/PMC abstracts and available article text. They are a seed set for
catalog design, not a systematic review, a frequency estimate or a completed
full-text critical appraisal of every study. Recording them does not establish
scLucid performance. The broader corpus and catalog revision remain M0 work.

#### Representative research paradigms and sources

The paper evidence and proposed scLucid adaptation are separate columns.

| Paradigm | Primary study | Evidence available in the paper | Proposed catalog implication |
| --- | --- | --- | --- |
| Treatment response and dynamic remodeling | Chen et al., *Cancer Cell* (2024), [Spatiotemporal single-cell analysis decodes cellular dynamics underlying different responses to immunotherapy in colorectal cancer](https://pubmed.ncbi.nlm.nih.gov/38981439/). DOI: `10.1016/j.ccell.2024.06.009` | Serial patient samples connect local/systemic immune states and coordinated cellular changes with PD-1-blockade response. | Refine Q1 into treatment-associated change, response-associated differences in change, and baseline response-associated features, each with its own design. |
| Shared and context-dependent programs | Tyler et al., *Nature Cancer* (2025), [The Curated Cancer Cell Atlas provides a comprehensive characterization of tumors at single-cell resolution](https://pubmed.ncbi.nlm.nih.gov/40341230/). DOI: `10.1038/s43018-025-00957-8` | Cross-study tumor data support an updated map of recurrent malignant expression programs and context-dependent expression patterns. | Refine Q4 around shared versus patient-specific programs, context and cross-study recurrence; a successful factorization alone does not answer those questions. |
| Spatial ecosystem organization | Greenwald et al., *Cell* (2024), [Integrative spatial analysis reveals a multi-layered organization of glioblastoma](https://pubmed.ncbi.nlm.nih.gov/38653236/). DOI: `10.1016/j.cell.2024.03.029` | Spatial transcriptomics and protein imaging characterize recurring tissue organization. The paper discusses the lack of direct causal proof for the proposed hypoxia-driven organization. | Separate Q2 cross-sample co-variation from within-tissue adjacency, spatial structure and functional interaction; each requires distinct evidence. |
| Clonal selection and state plasticity | Oliveira et al., *Cancer Research* (2025), [Epigenetic Heritability of Cell Plasticity Drives Cancer Drug Resistance through a One-to-Many Genotype-to-Phenotype Paradigm](https://pubmed.ncbi.nlm.nih.gov/40499006/). DOI: `10.1158/0008-5472.CAN-25-0999` | Longitudinal drug perturbation of patient-derived organoids, lineage tracking and single-cell multiomics examine clonal selection and phenotypic plasticity. | Refine Q5 around clone/state relationships and selection-versus-transition questions when the necessary time and lineage evidence exists. |
| Functional role of a candidate state | Chan et al., *Nature* (2026), [Critical role for a high-plasticity cell state in lung cancer](https://pubmed.ncbi.nlm.nih.gov/41565826/). DOI: `10.1038/s41586-025-09985-x` | In vivo lineage tracing and ablation test the role of a high-plasticity state in lung tumor progression and therapy resistance. | Define how candidate-state discovery connects to functional evidence and intervention outcomes; a state score alone cannot establish its causal role. |
| Cell-specific features and patient outcomes | Tang et al., *Cancer Cell* (2026), [Mapping cell type-resolved transcriptomic profiles to patient survival in pancreatic cancer](https://pubmed.ncbi.nlm.nih.gov/42276047/). DOI: `10.1016/j.ccell.2026.05.012` | Cell-type-resolved profiles are linked to patient survival, with spatial characterization and experimental follow-up of a candidate target. | Review the need for distinct outcome-association, prediction and target-prioritization tasks; prognostic association does not establish treatment-benefit prediction. |

Publication years above follow the publication record, not the year embedded
in a DOI. This seed set spans 2024–2026 and was checked in the discussion on
2026-11-02; it is not a claim of exhaustive coverage through that date.

#### Refinements to evaluate before changing the catalog

Preserve the existing question IDs, specifications and maturity records while
reviewing the granularity of each entry. Q1/Q3 describe comparisons, Q4 defines
programs, Q2 studies relationships and Q6 studies transport. Their independent
research uses and composition should be explicit; shared calculations do not
require duplicated implementations.

For example, a project asking why residual tumor persists after treatment
could use Q1 to localize composition/state changes, Q4 to define relevant
programs, Q2 to examine microenvironment associations and Q5 to examine clonal
selection versus state change when lineage evidence is available. This is a
proposed question composition, not a demonstrated end-to-end mechanism workflow
or a mandatory sequence for every project.

Three coverage gaps require review before adding, splitting or expanding entries:

- **Progression and metastasis**: transitions or differences across normal,
  premalignant, primary, invasive, metastatic and recurrent disease. Determine
  what Q1/Q3/Q5 already express and where a distinct question is necessary;
  cross-sectional stages alone do not establish longitudinal transitions.
- **Functional drivers and therapeutic vulnerabilities**: candidate programs,
  regulators or cell relationships to prioritize for intervention, with explicit
  perturbation, dependency or functional evidence requirements.
- **Clinical association and translation**: cell-specific outcome associations,
  predictive performance and treatment-benefit questions, with separate designs
  and evaluation endpoints.

These are proposed review directions, not new Q7–Q9 modules or implementation
commitments. Add a module only when a recurring, distinct research question,
feasible input design and useful output cannot be expressed adequately by an
existing entry or bounded composition. Assess scientific value, reuse demand,
data access, evidence requirements and increment over available tools together.

For each retained or proposed entry, record the version answerable from
scRNA-seq plus study metadata and any extension needing spatial, lineage/genetic,
perturbation, protein or clinical-outcome data. Required evidence follows the
claim; every descriptive task does not need a mechanism experiment. The
[M0 assignment](roadmap/index.md#immediate-next-assignment-m0-contribution-and-evaluation-specification)
owns the corpus-building and review sequence. Q1 remains an executable pilot
candidate; the first manuscript question is selected after that calibration
and the data-feasibility audit.

### Q1 specification: composition and within-population change

- **Target**: a defined population's relative abundance and its within-population
  expression/program change between declared conditions. These are separate
  quantities, with separate denominator and expression-scale definitions.
- **Unit**: patient or mouse; specimen/region/time point is an observation nested
  within that unit. Technical replicates require explicit aggregation.
- **Inputs**: assay/count provenance, specimen and unit mapping, condition,
  eligible population labels, program definition/version, and actual pairing
  where present. Time, treatment and response are separate roles when used.
- **Design**: prespecify the contrast and population. For response-associated
  dynamics, test the difference in change with an identifiable design; do not
  compare whether two separate within-group p-values cross a threshold.
- **Alternatives**: composition-only change, state-definition drift, patient or
  batch dominance, missing biopsies, sampling site, QC/capture bias and cell depth.
  Covariates are selected for the question/design, not adjusted indiscriminately.
- **Outputs**: eligibility/replicate table; abundance and within-population effects;
  intervals and multiplicity scope; paired/sample-level plots; effect heatmap;
  leave-one-unit and relevant upstream-policy sensitivity; limitations.
- **Checks**: composition-only and expression-only controlled cases, null contrasts,
  missing/incorrect pairing, imbalance, rank-deficient designs and absent populations.
  Use valid unit-level resampling/permutation where the design permits it.
- **Boundary**: no cell-level pseudo-replication, no pseudotime substituted for
  actual follow-up, no causal treatment claim from observational before/after
  data alone. Prognostic association is not treatment-benefit prediction.
- **Stop rule**: invalid provenance or an unidentifiable contrast blocks that
  estimate. Missing independent validation limits generalization; descriptive
  outputs may remain available with their own scope.

#### Current executable scope (2026-10-05)

Q1 project example (`examples/02_key_api/q1_composition_state.py`) uses the
existing feature, score-comparison and leave-one-unit APIs. It accepts reviewed
AnnData with precomputed `obs` scores; it does not choose annotations, programs,
pairing or an adjusted model. Execute its `# %%` sections in order, or set
`SCLUCID_Q1_SPEC` and `SCLUCID_Q1_OUT` and run the same file.

The specification is an ordinary JSON object, not a new package contract class:

| Field | Required content |
| --- | --- |
| `question`, `input_path` | The actual question and reviewed H5AD; relative paths resolve against the specification file |
| `provenance` | `source`, `assay`, `annotation`, `evidence_role`, `design_limitations`, and `score_definitions` mapping every score to its features/method/expression source/version |
| `design` | `sample_col`, `population_col`, `condition_col`, `experimental_unit_col`, `score_keys`, `contrasts` as reference/target pairs, `method`, `min_samples_per_condition`; `pairing_col` only for actual paired-t comparisons |
| `features` | Prespecified `min_cells`, `pseudocount`, and a textual `denominator` definition |

The output includes sample design, complete population features, effect/status
and sensitivity tables, paginated observation/effect figures with legends, and
input/specification/source hashes. Only Welch and paired-t comparisons are
supported here. Changing the specification or analysis-relevant observations
requires reloading; rebuilding features invalidates downstream effects and
sensitivity. Modified/absent outputs cannot be recorded as a completed run, and
completed output directories are preserved. Older feature exports without
`population_universe` and `state_min_cells` must be rebuilt. A missing population
row is rejected; a measured zero-count row remains zero abundance with missing
state. Tests cover CSV and categorical H5AD round trips and independent arithmetic.

The reproducible Kang technical-control runner (`validation/analysis/run_q1_kang_pilot.py`)
prepares its full specification and independently checks count/CLR/score tables
and a prespecified paired effect/CI/p. It is non-tumor execution evidence, not a
tumor-treatment benchmark: the selected captures coincide with ctrl/stim.
The source is [GSE96583](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583)
and [Kang et al.](https://www.nature.com/articles/nbt.4042). C1–C3 remain unvalidated.

#### First tumor application: design fixed before expression analysis

The [historical GSE236581 audit and cohort choice](roadmap/index.md#current-data-feasibility-2026-09-25)
supports a composition-first development task in 15 paired CRC patients receiving
neoadjuvant PD-1 monotherapy. The source-linked design and inclusion/exclusion
tables are in `validation_outputs/gse236581_q1_design_20260925/`.

| Measurement | Definition and current role |
| --- | --- |
| Major-lineage composition | Six author MajorCellType labels; denominator is all author-retained cells per selected Tumor specimen. Primary estimand is the patient-average Post−Pre natural-log CLR difference after adding 0.5 to counts. Raw fractions/counts remain descriptive source tables. |
| Within-lineage state-label composition | A separately declared author-label numerator and fixed lineage denominator; not yet specified/executed. It is not an intrinsic expression-program measurement. |
| Within-population expression program | The initial measurement is a frozen T-lineage GZMA/PRF1 expression proxy: per-cell mean of the two `log1p(UMI / full-feature library UMI * 10000)` values, then a specimen-level mean. Full input verification and execution are complete; both 20/50-cell thresholds retain all 15 paired patients. |

For composition, keep all 15 patients and observed zeros without applying the
state-cell threshold. Executed inference uses paired t estimates, 95% intervals
and one BH family across six populations and one contrast. Prespecified checks
include leave-one-patient-out and count pseudocounts 0.1/1, with the same fixed
population universe. State coverage at 20/50 cells is recorded separately and
must expose which patients become unobservable. A surgery-post subset remains
biopsy-to-surgery and does not remove sampling confounding.

The frozen expression specification (`validation/analysis/gse236581_expression_spec.json`)
uses the two cytolytic effector genes from [Rooney et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC4856474/).
Its single-cell UMI score is an explicit adaptation, not the original bulk TPM
CYT statistic or a validated killing assay. The only prespecified state contrast
is within author-labeled T cells, with a one-test family separate from the six
composition tests. Changes may include T-subtype mixture and technical effects;
they do not establish cell-intrinsic reprogramming or treatment causality.
Full-feature totals must be computed before extracting score genes. A two-gene
export is a score input only and cannot stand in for a full preprocessing matrix.

An obs-only AnnData is sufficient for the composition subtask using existing
`compute_celltype_proportion`, `composition_transform` and `compare_sample_scores`.
The joint Q1 feature entry currently requires actual state scores: do not invent
a score to satisfy it. This application can check input adaptation, denominators
and patient-level execution. It cannot validate scLucid QC/annotation superiority,
drug causality, a uniform pCR endpoint or external performance.

The application runner (`validation/analysis/run_q1_gse236581.py`) now produces
source-linked sample/effect/coverage tables and figures. Full matrix validation
checked all 1,310,816,895 stored entries and recovered author library sizes and
detected-gene counts for every cell. All seven primary effect/CI/p/BH rows,
leave-one-patient estimates and prespecified pseudocount/coverage checks have
independent numerical references. The completed run is under
`validation_outputs/initial_preview_20261005/step3/q1_application/complete_final/`.
B and Epi have opposite CLR shifts with stable signs across patient omissions;
the fixed T proxy interval crosses zero and its small mean shift can change sign
under omission. These are development-cohort associations, with sampling and
subtype-mixture alternatives retained; no original-paper replication, novel
discovery or mechanistic validation is asserted.

#### Cross-project reuse and estimator support (2026-10-05)

The unchanged Q1 project example was applied to the local Lee CRC tumor/adjacent-
normal handoff: 10 patients, 20 specimens and 39,197 cells. It retained all 12
abundance/state result rows, including five non-estimable state rows, and checked
all 120 patient-omission rows (70 estimable, 50 insufficient-pair results) against
independent calculations. The example's ordinary joint BH family contained seven
finite tests; this is distinct from the separately frozen GSE236581 six-test
composition and one-test state families. It demonstrates cross-project reuse,
not treatment replication. Local Lee identity against official matrices remains
unverified; author-labeled T cells include NK and unknown subtypes. See
`validation_outputs/initial_preview_20261005/step4/lee_reuse/verification.json`.
The current-source Kang replay is in the sibling `kang_replay/verification.json`.

The paired-estimator check froze seed 20261005, 1,000 simulations and 15 independent
patients before execution. Every effect, interval and p-value matched its
independent t-reference. At nominal alpha 0.05, 59/1,000 tests rejected
(Monte Carlo exact binomial 95% CI 4.52%–7.54%); interval coverage was 941/1,000
(95% CI 92.46%–95.48%). Exact-zero/constant-nonzero differences preserve
`degenerate_variance`; insufficient pairs preserve their missing inference.
Existing focused tests additionally cover one-sided missingness, duplicate units,
zero abundance versus missing state, and stale result reuse. This is calibration
under the specified Gaussian assumptions, not robustness to tumor-specific
violations or external performance. Evidence is in the sibling
`estimator_checks/verification.json` and `estimator_contract_tests.log`.

### Q2 specification: malignant-state and microenvironment relationships

- **Target**: a prespecified cross-sample association between population abundance
  or within-population programs, conditional on a defined sampling/design context.
- **Inputs**: Q1-style sample summaries; malignancy/identity evidence; population
  and program definitions; denominators; specimen, unit, tissue and batch metadata.
- **Design**: distinguish whole-sample composition from within-lineage state
  fractions. Examine compositional closure, patient dependence, tissue/assay
  confounding, zeros and missingness. Keep outcomes outside discovery features.
- **Comparators**: composition alone; composition plus programs; optional modules
  or networks only when the added complexity addresses the question.
- **Outputs**: sample×feature tables and annotations; effect/association tables;
  compact network with explicit edge meaning; patient/tissue distribution heatmap;
  resampling and upstream-policy sensitivity; held-out replication when available.
- **Checks**: known shared-driver and null scenarios, denominator sensitivity,
  patient/study-level holdouts, feature-definition stability, independent cohort
  mapping and overlap audit. Frozen definitions precede final validation.
- **Boundary**: co-variation is not functional cooperation, a spatial niche or
  directional communication. Continuous structure is acceptable; no fixed number
  of ecotypes is required. Spatial/protein/perturbation evidence is attached by
  source and claim, not collapsed into an uncalibrated confidence score.
- **Stop rule**: no interpretable cross-unit comparison means no population-level
  network claim. No stable module is a valid result, not a reason to force clustering.

### Q4 specification: recurrent malignant expression programs

- **Target**: overlapping expression programs varying within malignant-cell
  populations and recurring across distinct patients. Quantities include frozen
  program activity, eligible-patient coverage and within-patient variation;
  discovery similarity and recurrence support are not calibrated probabilities.
- **Inputs/unit**: reviewed malignant selection, explicit counts/transformation,
  gene identity/coverage, specimen-to-patient mapping and technical/assay metadata.
  Regions, time points, NMF ranks and restarts do not create independent patients.
- **Paths**: retain per-specimen NMF/cNMF followed by cross-patient matching, and
  joint patient-balanced discovery with frozen-basis projection. Local private
  programs remain available. A joint factor is a cohort program until separate
  patient-resolved support establishes recurrence; cNMF restart consensus alone
  does not establish a meta-program.
- **Comparators/alternatives**: plain NMF, single-specimen versus joint discovery,
  balanced versus unbalanced cells; lineage, CNV, stress/cell cycle, quality,
  technical batch, selection uncertainty and gene-coverage effects. Program
  annotations are hypotheses; a recurrent stress or lineage program is not
  automatically a tumor-specific mechanism.
- **Outputs**: eligibility and fit diagnostics, gene spectra/cell usage with
  declared scales, local-to-meta membership, deduplicated patient support,
  private/unassigned programs, annotation evidence and Q1/Q2 sample features.
- **Checks**: reference-backend parity; known shared/private and null fixtures;
  repeated-region counting, missing genes, rank/seed/cell-depth sensitivity;
  patient holdout and frozen independent-study evaluation without reference or
  patient overlap. API reuse and scientific transport have separate evidence.
- **Boundary/stop rule**: programs are neither exclusive cell types nor genetic
  clones; ITH dispersion is not their ground truth. Invalid matrix/selection
  contracts block fitting. Low coverage and no supported recurrent program
  remain explicit results. Outcome-free discovery does not establish prognosis,
  treatment benefit or causal cooperation with TME states.

The [Phase 4 work plan](roadmap/PHASE_4_TUMOR_INTERPRETATION_CASE_STUDIES.md#malignant-expression-programs-nmf-cnmf-and-meta-programs)
owns the source audit, N0–N5 design, output contracts and acceptance criteria;
the [roadmap](roadmap/index.md#next-bounded-work-malignant-expression-programs)
owns scheduling. The [N0/N1 execution record](roadmap/PHASE_4_TUMOR_INTERPRETATION_CASE_STUDIES.md#n0n1-execution-record-2026-10-14)
documents the experimental single-specimen subset. The
[N2/N3 execution record](roadmap/PHASE_4_TUMOR_INTERPRETATION_CASE_STUDIES.md#n2n3-execution-record-2026-10-14)
documents patient-balanced joint discovery, frozen projection and patient-weighted
local meta-program matching, retaining private/unassigned programs. In the two-patient
development pilot, both NMF and cNMF yield no recurrent candidate at cosine 0.85;
the prespecified 0.75 sensitivity yields one two-patient candidate. LOO relative
residuals around 0.963 do not establish reliable cross-patient transport. This is
engineering and descriptive discovery evidence. The
[N4 execution record](roadmap/PHASE_4_TUMOR_INTERPRETATION_CASE_STUDIES.md#n4-execution-record-2026-10-14)
adds frozen count-space reference projection, background-explicit ORA and
specimen-level features retaining source/private and missingness statuses.
Annotation does not upgrade recurrence evidence. With two patients Q2 remains
non-estimable; no real-data condition contrast was supplied for Q1. The
[N5 execution record](roadmap/PHASE_4_TUMOR_INTERPRETATION_CASE_STUDIES.md#n5-execution-record-2026-10-14)
adds a source-audited Lee CRC engineering pilot. CMS1–4 tumor epithelial labels
remain candidates without orthogonal malignancy validation. Within-study held-out
projection, normal epithelial controls and descriptive technical correlations do
not establish independent recurrence or clinical transport. PDAC projection into
CRC explicitly relaxes measured-gene coverage and keeps the original dictionary;
its feature definition differs from full-coverage projection. Independent
scientific validation remains outstanding.
The [N5 stability extension](roadmap/PHASE_4_TUMOR_INTERPRETATION_CASE_STUDIES.md#n5-stability-extension-2026-10-14)
resolves explicit all-zero-column handling without deleting genes or changing
frozen projection coverage. Its 94 configurations and 272 within-design pairs
separate optimizer, sampling and patient-allocation effects. cNMF is insensitive
to the tested optimizer seeds at fixed cells, yet sampling still shifts programs
and held-out usages. Pairwise seeds are dependent perturbations of two discovery
patients; these results do not supply independent patient recurrence evidence.

### Required record for any new task

Record task/version, primary question, estimand, population, experimental unit,
assay and input constraints, contrasts, assumptions, alternatives, admissible
methods, sensitivity checks, primary/secondary endpoints, truth/reference role,
figure roles, falsifier and allowed claims. Link the record to execution and
figure source data. These requirements extend the existing
[research handoff draft](user/scientific_reasoning_contracts.md); they do not
introduce implemented Python classes.

The catalog-facing record should make the following chain readable:
question → eligible design → required inputs → analysis steps → research outputs
→ allowed conclusions → validation route → current support. Link supporting
research paradigms and competing workflows; distinguish the scRNA-seq version
from extensions requiring additional evidence. Keep proposed design,
implementation, execution and scientific-validation status separate.

## 3. Decision scenarios and evidence scope

Classify motivation precisely: S1–S5 are general technical risks that can be
amplified in tumor specimens; S6–S10 are broadly relevant representation and
inference risks. Malignant identity and clone/state ambiguity supply more direct
tumor-specific challenges. Their prevalence and impact in target cohorts need
measurement rather than an assumption that all standard pipelines fail.

### Existing S1–S10 register: 2026-08-24/25 snapshot

The following original endpoints, numeric targets and recorded results are
retained for traceability. They are not updated by this design revision. Check
the executable contract and full-readiness reports before citing current status.
The Own column is an incident-log opportunity, not a universal acceptance gate.

| # | Scenario | Ecosystem stakes | Naive default failure | Expert judgment encoded | scLucid evidence head / API | Locked endpoint & threshold | Lit | Pub | Own | Status |
|---|----------|------------------|----------------------|-------------------------|-----------------------------|------------------------------|-----|-----|-----|--------|
| S1 | **Stress/high-MT injury**: dissociation stress and tumor epithelial physiology raise MT%; viable stressed cells are not dead | Removing stressed/fragile cells systematically biases TME composition estimates — stressed epithelial/malignant fractions are undercounted | Fixed 5–10% MT filter removes viable stressed tumor/epithelial cells and erases stress programs | Per-sample MT distribution + joint RNA–MT modeling; MT high ≠ dead | `qc_profile_selection`, `qc_damage_classification`; miQC-family candidate (currently sensitivity proxy) | `qc_selector_superiority`: KEEP false removal ≤2%, recall gain ≥5 pt vs both MAD baselines, 95% CI lower bound >0 | van den Brink 2017 (dissociation stress); Hippen 2021 (miQC) | E-MTAB-2600 (damage labels) — currently **FAIL** | TODO(owner): which project showed this | **FAIL — top repair target** |
| S2 | **Catastrophic sample failure**: an entire library is degraded and quietly poisons integration | One failed library can turn ecotype clustering into batch/quality clustering | Sample enters pooling/integration; batch structure is artifact | Sample-level gate before cell-level filtering | `qc_catastrophic_sample_detection` | detection rate 1.0; locked high-quality false-block rate 0.0 | Macnair & Robinson 2023 (SampleQC) | lin2020 PDAC (GSM4679533 must be blocked) — currently **BLOCKED** | TODO(owner) | **BLOCKED** |
| S3 | **Doublets vs. real transition/rare states**: EMT-like, cycling, or fragile lineages look doublet-like | Killing transition/rare states erases EMT-like or cycling compartments from the ecosystem composition vector | Fixed-rate doublet removal kills rare/transitional populations | Calibrate per sample; check marker coherence before removal; rare-population guard | `qc_doublet_calibration`, `qc_rare_population_preservation`; scDblFinder parity | Kang demuxlet + cell-hashing (GSE108313) + HGMM; AUPRC/calibration thresholds per full protocol | Kang 2018 (demuxlet); Germain 2022 (scDblFinder) | Kang **REVIEW** (AUPRC 0.605); HGMM **PASS** | TODO(owner) | **REVIEW — calibration gap** |
| S4 | **Ambient RNA contamination**: necrotic tumor tissue has high ambient; marker reads are contaminated (e.g. HBB/Ig signal in epithelium) | Contaminated counts blur tumor/stroma/immune boundaries; marker-based annotation and program scores are polluted | Marker interpretation and DE on contaminated counts | Estimate contamination fraction; correct conservatively or flag; never silent | `qc_ambient_correction` | HGMM mixture truth; contamination reduction ≥50% (full protocol) | Young & Behjati 2020 (SoupX); Fleming 2023 (CellBender) | HGMM **FAIL**; CellBender tiny fixture = plumbing only | TODO(owner) | **FAIL — top repair target** |
| S5 | **Low-RNA biology vs. damaged cells**: neutrophils/platelets have genuinely low RNA | Dropping low-RNA biology (neutrophils/platelets) leaves the TME immune compartment systematically incomplete | `nFeature` floor removes real low-RNA cell types | Distinguish empty / damaged / low-RNA-biology before filtering | `qc_cell_calling`, `qc_damage_classification` | E-MTAB-2600 microscopy labels; true-cell recall ≥95%, empty FDR ≤1% | Ilicic 2016 (microscopy QC labels) | **BLOCKED** (no scLucid call output; no low-RNA truth subset) | TODO(owner) | **BLOCKED** |
| S6 | **Integration necessity**: not every dataset needs integration; overcorrection erases tumor-vs-normal / patient biology | Overcorrection erases real patient-to-patient ecosystem differences; ecotypes reflect batch, not biology | Always integrate (Harmony/scVI by default) | Test batch–biology confounding first; Cramér's V ≥0.7 blocks auto-integration; complex method must Pareto-dominate unintegrated baseline | `pp_integration_need_confounding`, `pp_integration_pareto` | Mixology: PASS_BASELINE (Harmony did not dominate); multi-dataset Pareto portfolio per contract | Luecken 2022 (scIB benchmark) | Mixology **PASS_BASELINE**; multi-dataset portfolio not run | TODO(owner) | **Partial — extend beyond Mixology** |
| S7 | **Preprocessing choice regret**: tutorial defaults copied across datasets | A wrong representation warps the neighborhood graph that all program and composition readouts are built on | Same normalization/HVG/PC settings everywhere | Held-out protocol evaluation; regret-bounded selection | `pp_selector_regret` | Mixology leave-one-protocol-out: regret ≤5%, biology loss ≤2% — **PASS** (regret ≈0.49%) | Tian 2019 (scMixology); Mereu 2020; Ding 2020 | **PASS** (Mixology); Mereu/Ding/scIB not acquired | — | **PASS on one dataset — portfolio incomplete** |
| S8 | **Tumor structure preservation**: preprocessing/integration must not distort malignant programs or TME structure | The ecosystem feature matrix is computed directly on the structure preprocessing may have destroyed | Method ranked on batch-mixing metrics only | Identity/program/structure retention audited alongside mixing | `pp_tumor_structure_preservation`, `pp_identity_preservation` | lin2020/moncada2020 PDAC, zilionis2019 NSCLC, lee2020 CRC; biology/program/graph losses ≤2% | Luecken 2022 (scIB bio-conservation vs batch-removal trade-off) | Not run | TODO(owner) | **Not run** |
| S9 | **Graph/clustering instability**: neighborhoods and clusters unstable under resampling or parameter jitter | Unstable graphs make ecotype assignments irreproducible | One clustering presented as the structure | Stability quantified; unstable regions flagged for review | `pp_graph_stability` | Per full protocol thresholds; primary tissue datasets | Duò 2018 (clustering-method evaluation) | Not run | — | **Not run** |
| S10 | **Cell-level exploration ≠ sample-level conclusion** (pseudo-replication) | Cell-level conclusions make sample-level ecosystem–clinical associations statistically invalid | Cell-level DE p-values read as biological evidence | Replicate-aware pseudobulk; fail closed without replicates; inference level labeled | `an_pseudobulk_de`, analysis inference contracts | Squair compendium empirical FDR ≤0.06, sign concordance ≥95%; muscat simulations | Squair 2021 (pseudo-replication); Crowell 2020 (muscat) | **CONTRACT_PASS_NOT_PERFORMANCE** (contract only); external benchmarks not acquired | ✓ (design intent from own projects) | **Contract pass — performance unverified** |


Evidence limitations to preserve when using this register:

- E-MTAB-2600 damage labels are not tumor-state or empty-droplet truth by default.
- HGMM measures only its identifiable mixture components; it does not establish
  homotypic-doublet detection or whole-tumor ambient-correction accuracy.
- A named sample expected to fail needs independent evidence for that expectation.
- Marker retention, patient separation and agreement between RNA-CNV tools are
  proxies, not independent proof of viability, biological truth or DNA identity.
- A score/threshold used to select a policy cannot also serve as independent
  truth for evaluating its benefit. Fixed confounding cutoffs are screening rules,
  not identifiability proofs.
- Already-filtered matrices cannot evaluate recovery of cells missing from that
  input; captured-cell fractions do not directly measure absolute tissue abundance.

### Additional candidate scenarios required by research tasks

| ID | Scenario | Decision and evidence need | Status |
| --- | --- | --- | --- |
| S11 | Malignant/normal identity and clone/state ambiguity | Preserve unresolved calls; use independent genetic/protein/pathology evidence where suitable; test low-CNV and reference mismatch cases | Candidate; no new endpoint locked |
| S12 | Composition versus within-population change | Declare denominators and scales; test known composition-only versus expression-only changes and absent-population handling | Candidate; no new endpoint locked |
| S13 | Paired/longitudinal and response comparisons | Map specimen and unit roles; test identifiable contrasts, missingness and effect-of-time differences; pairing metadata already exists in scLucid | Candidate; task workflow not validated |
| S14 | Cross-cell association versus shared drivers | Evaluate composition, site, patient and batch dependence; independent replication; spatial/function evidence only where measured | Candidate; no new endpoint locked |
| S15 | Human–mouse transport | Audit assay/ortholog coverage, model context and within-species evidence; retain nonconserved results | Deferred; no endpoint locked |

**Verified literature anchors for S1–S10 (OpenAlex pass 2026-08-25; DOIs
included where verified):**

- **S1** — Hippen 2021 *PLoS Comput Biol* (miQC; doi:10.1371/journal.pcbi.1009290);
  Subramanian 2022 *Genome Biol* (biology-inspired data-driven QC;
  doi:10.1186/s13059-022-02820-w); van den Brink 2017 *Nat Methods*
  (dissociation-induced stress)
- **S2** — Macnair & Robinson 2023 *Genome Biol* (SampleQC;
  doi:10.1186/s13059-023-02859-3)
- **S3** — Kang 2018 *Nat Biotechnol* (demuxlet); Germain 2021 *F1000Research*
  (scDblFinder)
- **S4** — Young & Behjati 2020 *GigaScience* (SoupX;
  doi:10.1093/gigascience/giaa151); Fleming 2023 *Nat Methods* (CellBender;
  preprint verified doi:10.1101/791699); Janssen 2023 *Genome Biol* (effect
  of background noise and its removal; doi:10.1186/s13059-023-02978-x);
  Slyper 2020 *Nat Med* (fresh/frozen tumor toolbox;
  doi:10.1038/s41591-020-0844-1)
- **S5** — Ilicic 2016 *Genome Biol* (microscopy-based low-quality cell
  labels; doi:10.1186/s13059-016-0888-1); Lun 2019 *Genome Biol* (emptyDrops;
  doi:10.1186/s13059-019-1662-y)
- **S6** — Luecken 2022 *Nat Methods* (scIB integration benchmark;
  doi:10.1038/s41592-021-01336-8)
- **S7** — Tian 2019 *Nat Methods* (scMixology); Mereu 2020 *Nat Biotechnol*;
  Ding 2020 *Nat Biotechnol* (multi-platform method comparison)
- **S8** — Luecken 2022 *Nat Methods* (bio-conservation vs batch-removal
  trade-off is the scIB anchor; tumor-specific structure-preservation
  demonstration still to be found — candidate: tumor-atlas integration case
  studies, verify manually)
- **S9** — Duò 2018 *F1000Research* (systematic evaluation of clustering
  methods; doi:10.12688/f1000research.15666.2)
- **S10** — Squair 2021 *Nat Commun* (pseudo-replication false discoveries;
  doi:10.1038/s41467-021-25960-2); Crowell 2020 *Nat Commun* (muscat)

## 4. Candidate paper claims and validation plan

These are hypotheses to evaluate, not current README performance promises.
Start with at most two scientific contributions plus supporting usability evidence.

| ID | Candidate contribution | Comparison and endpoints to specify | Falsifier | Evidence/figure role |
| --- | --- | --- | --- | --- |
| C1 | Q1's explicit design and measurement handling reduces specified inference errors | Same backend/data with task safeguards versus documented standard and expert workflows; null error, effect bias, interval coverage, power; realistic misspecification cases | No gain over competent comparison or unacceptable loss of power/coverage | Controlled evaluation plus external research task |
| C2 | Propagating QC/identity/representation choices identifies fragile Q1/Q2 conclusions and helps retain externally supported ones | Same candidate analyses with/without the relevant sensitivity/decision components; held-out estimate error or replication, false alarms and accepted-result coverage; no selecting the most significant workflow | Flags fail to identify unreliable results, stable results are wrong, or everything is deferred | Decision ablation plus independent tumor application |
| C3 | Reusable task outputs reduce analyst effort at equivalent result quality | Defined task/time accounting versus an existing expert workflow; active analyst time, interventions, task-specific patches, completion quality and compute cost | Time is merely shifted to setup/review or scientific quality falls | Real-project usability and reproducibility |

Endpoint definitions and practically meaningful margins are set using development
resources, justified and frozen before independent testing. Clinical effects,
network structure and methods are not selected using the final validation set.
A passed pilot establishes workflow feasibility, not any C1/C2/C3 claim.

### Bounded evaluation design after catalog review (2026-11-10)

The paired Q1 task card is the next development scope. The candidate increment
to investigate is C2: whether question-relevant sensitivity and evidence outputs
help identify fragile findings while retaining usable results. C1 numerical and
design correctness is necessary support; C3 measures practical benefit separately.
None is selected as an already-supported paper conclusion. Final numerical
margins and independent evaluation resources are not yet frozen.

| Comparison | What must be held comparable | Endpoint and falsification |
| --- | --- | --- |
| Competent manual/expert task workflow | Same eligible patients, population universe, fixed scores, denominator, contrasts and missingness; genuine patient-level statistics | Numerical agreement for the same calculation; complete evidence/figure outputs and measured analyst effort. Equal results are expected and cannot support superiority by themselves. |
| Same-backend component ablation | Same inputs and estimands, with/without one declared safeguard or sensitivity/report component | Known-effect/null error, bias and interval coverage where truth is defined; correctly rejected malformed designs and valid-design completion. A cell-wise invalid baseline is only a failure example. |
| C2 sensitivity evaluation | Prespecified plausible perturbations; keep diagnostic selection outside the final test | Detection of known-error/fragile cases, false alarms and retained-result coverage; external replication/estimate concordance is separate from simulated ground-truth accuracy. Fails if flags are uninformative or essentially every result is deferred. |
| C3 task reuse/usability | Same research task and result-quality criteria, accounting for setup, configuration, review and compute | Active time, interventions, task-specific code and reproduction completeness. Fails if effort is shifted elsewhere or result quality deteriorates. |

The [method comparison](M0_LITERATURE_PARADIGM_MATRIX_20261110.md#existing-method-comparison)
includes muscat/Dreamlet for differential state and propeller for abundance;
they become actual comparators only for compatible endpoints/designs. Do not
compare gene-level DE directly with the current scalar-score tests or equate
different abundance scales. CoVarNet, LIANA+, Spatial EcoTyper, PATH and SCAN-ACT
inform later Q2/Q5 and planned Q7–Q9 increments and are not mandatory dependencies.

No new endpoint replaces locked QC/preprocess gates. Development/application,
untouched evaluation, orthogonal reference and usability roles are recorded in
the [M0 checkpoint](roadmap/index.md#m0-checkpoint-2026-11-10), including still
unassigned roles. Selection of new data, a new model or a benchmark execution
must follow that assignment rather than silently reusing development cohorts.

### Validation responsibilities by module

| Module/use | Required checks for selected tasks | Additional evidence if a comparative claim is made |
| --- | --- | --- |
| QC | Provenance, task-relevant contamination/damage/retention sensitivity, safe execution | Existing locked portfolio plus independent task-level consequences |
| Preprocess | Counts/representation semantics, no-integration baseline, task-relevant biology and design checks | Held-out selection and integration performance under the applicable contract |
| Annotation/malignancy | Reference/assay compatibility, unknown labels, accuracy adequate for the task | Independent identity evidence, calibration and false-call/abstention tradeoffs |
| DE/proportion/programs | Correct units/contrasts, denominators, layer use, calibration, known-effect and real-data checks | Comparative C1 endpoints and ablations if claimed |
| Ecosystem | Feature/denominator provenance, known/null relationships, unit-level stability and external mapping | Independent replication and incremental value over simpler summaries |
| Plot/report | Correct source rows, units, effects, interval labels, inclusion rules and missingness | Task-quality/time study only if improved interpretation or efficiency is claimed |
| External evidence | Source independence and matching population, assay, contrast and outcome | Validation appropriate to deconvolution, spatial, genetic or functional claims |

Existing QC/preprocess release requirements remain in force. Selecting a narrower
paper claim does not erase those records or promote a module to CORE. New task
benchmarks have separate prespecified protocols until formally registered.

### Paper organization

Use evidence roles before assigning figure numbers: (1) task and failure mode,
(2) method and alternatives, (3) controlled plus external comparison,
(4) biological application and independent replication, (5) practical utility.
A biological discovery can strengthen the application but does not replace
method validation. The application question is selected during M0; it is not
postponed until all module benchmarks pass.

## 5. Prior research leads and open decisions

The earlier R1–R11 research directions remain leads, not an implementation queue:
R1/R5/R8 inform Q2; R2 informs Q4; R3/R7/R9 inform Q5; R4/R6 inform Q1;
R10 informs Q3. R11 therapeutic-target prioritization stays deferred until its
own evidence and intended use are specified. Q6 explicitly adds human–mouse
transport. Generic paired inference metadata already exists; full longitudinal
research workflows and validation remain to be demonstrated.

Next decisions follow the
[M0 contribution and evaluation assignment](roadmap/index.md#immediate-next-assignment-m0-contribution-and-evaluation-specification).
The existing GSE236581 application and Lee reuse remain development/application
evidence. This is not a request to restart those runs or expand every module:

- Confirm the primary paper question and whether the existing Q1 development
  resources support its design and scope; audit an independent test cohort
  separately for assay, unit, condition, pairing, access and sample coverage.
- Define whether Q2 can reuse those samples and which association is primary.
- Record the public and own-project roles, including a mouse evaluation if a
  mouse intended-use claim is made. Do not assume the required metadata exist.
- Choose C1/C2 scope, comparator settings and endpoint definitions before coding
  new decision behavior; treat C3 as separately measured practical evidence.
- Keep selected program resources small, versioned and independent of test data.

The 2026-11-03 refinement required a literature-paradigm matrix and catalog
review before final paper selection. The six-study
[seed record](#literature-calibration-record-2026-11-03) is now supplemented by
the [2026-11-10 matrix](M0_LITERATURE_PARADIGM_MATRIX_20261110.md), revised design
branches and a bounded Q1 development task. Final paper contribution, independent
data assignment and evaluation freeze remain open. C1–C3 are hypotheses to
assess, not mandatory conclusions. If evaluation supports a different/narrower
contribution, record its evidence requirements before final testing.

The dated literature leads below are retained from the earlier draft for
provenance, not freshly verified recommendations or evidence of implementation.
The 2026-09-09 design does not ratify their original R6/application preference.

**Representative recent literature (verification pass 2026-08-25, OpenAlex
search; 2024–2026, top-journal primary studies preferred; metadata reliable
for title/journal/year/DOI — re-check before quoting in a manuscript):**

- **R1** — Subramanian 2024 *Nat Cancer* (sarcoma TME ecotypes → prognosis &
  ICB response; doi:10.1038/s43018-024-00743-y); Zeng 2024 *npj Precis Oncol*
  (pan-cancer ecosystem subtype predicting ICB response;
  doi:10.1038/s41698-024-00703-w); Deng 2024 *Cell Rep Med* (multicellular
  ecotypes in GGO→advanced LUAD; doi:10.1016/j.xcrm.2024.101489)
- **R2** — Swanton 2024 *Cell* ("Embracing cancer complexity", cell states &
  heterogeneity; doi:10.1016/j.cell.2024.02.009); Bhat 2024 *Cancer
  Metastasis Rev* (plasticity → heterogeneity → drug resistance;
  doi:10.1007/s10555-024-10172-z). ⚠ 2024+ primary-study exemplar still weak
  — keep Gavish 2023 as anchor, verify manually.
- **R3** — George 2024 *Nature* (SCLC evolutionary trajectories under
  therapy; doi:10.1038/s41586-024-07177-7); Laplane & Maley 2024 *Nat Rev
  Cancer* (evolutionary theory of cancer; doi:10.1038/s41568-024-00734-2);
  Watson 2024 *Nat Genet* (chromosome evolution screens, aneuploidy;
  doi:10.1038/s41588-024-01665-2)
- **R4** — Ikeda 2025 *Nature* (immune evasion via mitochondrial transfer in
  TME; doi:10.1038/s41586-024-08439-0); Espinosa-Carrasco 2024 *Cancer Cell*
  (intratumoral immune triads required for ICB elimination;
  doi:10.1016/j.ccell.2024.05.025); Morotti 2024 *Nature* (PGE2 blocks TIL
  expansion; doi:10.1038/s41586-024-07352-w)
- **R5** — Armingol 2024 *Nat Rev Genet* (diversification of CCI methods;
  doi:10.1038/s41576-023-00685-8); Su 2024 *STTT* (cell–cell communication,
  clinical implications; doi:10.1038/s41392-024-01888-z)
- **R6** — Chen 2024 *Cancer Cell* (spatiotemporal single-cell dynamics of
  differential ICB response in CRC; doi:10.1016/j.ccell.2024.06.009); Mathew
  2024 *Science* (JAK inhibition + PD-1 in NSCLC; doi:10.1126/science.adf1329);
  Verschoor 2024 *Nat Med* (neoadjuvant atezolizumab PANDA trial, gastric;
  doi:10.1038/s41591-023-02758-x)
- **R7** — Andrews 2024 *Cell* (LAG-3/PD-1 synergy driving exhaustion;
  doi:10.1016/j.cell.2024.07.016); Lacher 2024 *Nature* (PGE2 limits
  stem-like CD8 effector expansion; doi:10.1038/s41586-024-07254-x)
- **R8** — Singhal 2024 *Nat Genet* (BANKSY tissue-domain segmentation;
  doi:10.1038/s41588-024-01664-3); Ng 2024 *Science* (deterministic
  neutrophil reprogramming in tumors; doi:10.1126/science.adf6493)
- **R9** — França 2024 *Nature* (cellular adaptation to therapy along a
  resistance continuum — the DTP exemplar; doi:10.1038/s41586-024-07690-9);
  Loh & Ma 2024 *Cell Stem Cell* (hallmarks of cancer stemness;
  doi:10.1016/j.stem.2024.04.004)
- **R10** — Deng 2024 *Cell Rep Med* (GGO→LUAD progression ecotypes,
  cross-listed with R1); Huang 2024 *eLife* (S100A4⁺ alveolar macrophages
  accelerate premalignant AAH; doi:10.7554/eLife.101731); Zhang 2024 *STTT*
  (tumor initiation & early tumorigenesis review;
  doi:10.1038/s41392-024-01848-7)
- **R11** — Peidli 2024 *Nat Methods* (scPerturb harmonized perturbation
  data; doi:10.1038/s41592-023-02144-y); Passaro 2024 *Cell* (cancer
  biomarkers; doi:10.1016/j.cell.2024.02.041). Boundary marker: Bunne 2024
  *Cell* (virtual cell with AI; doi:10.1016/j.cell.2024.11.015) exemplifies
  the explicitly out-of-scope foundation-model line.
