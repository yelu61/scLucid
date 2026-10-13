# scLucid Claim–Evidence Map

**Updated**: 2026-10-05 (initial-preview execution; see the roadmap for stage status).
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

## 2. Research-task catalog

Implementation update (2026-09-18): sample-level abundance/state tables, two-visit change comparisons, leave-one-unit sensitivity, and frozen-pair ecosystem validation now have callable APIs and synthetic regression checks. See [implementation scope and evidence](sample_research_tasks_20260918.md). This does not establish real-cohort performance or complete Q1/Q2 scientific validation.

One task identifies a biological question and a comparison. S scenarios identify
analytical risks within that task. No one-to-one function-to-task mapping is required.

| ID | Research question | Required comparison and output | Supporting scenarios | Priority/status |
| --- | --- | --- | --- | --- |
| Q1 | Does treatment/progression alter composition, within-population programs, or both? | Biological-unit contrasts, explicit denominators, paired effects where real pairing exists, sensitivity and evidence-linked figures | S1–S5, S8, S10–S13 | Executed CRC application, distinct-project reuse and scoped estimator checks; independent scientific validation pending |
| Q2 | Which malignant and TME states co-vary, and which relationships replicate? | Sample-level features, adjusted/stratified associations, stable modules or continuous axes, external replication | S1–S9, S11–S14 | Second prototype; not validated |
| Q3 | Which states are tumor-associated relative to adjacent and healthy tissue? | Distinct reference groups, same-lineage comparison, tissue/assay checks | S1, S6, S8, S10, S11 | Later/reference design |
| Q4 | Which malignant programs recur across patients? | Patient coverage, within-patient variation, independent study validation, technical/CNV sensitivity | S1, S6–S9, S11 | Q1/Q2 support; standalone later |
| Q5 | How do clones or lineage labels relate to expression states? | Clone×state overlap, real time/lineage evidence and uncertainty | S3, S8, S11, S13 | External-evidence task, deferred |
| Q6 | Which mouse-model findings transfer to human disease? | Within-species validation, ortholog coverage, program-level transport and discordance | S8, S11, S15 | Separate later evaluation |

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

### Required record for any new task

Record task/version, primary question, estimand, population, experimental unit,
assay and input constraints, contrasts, assumptions, alternatives, admissible
methods, sensitivity checks, primary/secondary endpoints, truth/reference role,
figure roles, falsifier and allowed claims. Link the record to execution and
figure source data. These requirements extend the existing
[research handoff draft](user/scientific_reasoning_contracts.md); they do not
introduce implemented Python classes.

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

Next decisions are operational, not a request to expand every module:

- Select the Q1 discovery/application dataset after assay, unit, condition,
  pairing, access and sample-coverage audit; identify an independent test cohort.
- Define whether Q2 can reuse those samples and which association is primary.
- Record the public and own-project roles, including a mouse evaluation if a
  mouse intended-use claim is made. Do not assume the required metadata exist.
- Choose C1/C2 scope, comparator settings and endpoint definitions before coding
  new decision behavior; treat C3 as separately measured practical evidence.
- Keep selected program resources small, versioned and independent of test data.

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
