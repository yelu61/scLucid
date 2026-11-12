# Phase 4: Tumor Research Tasks and Case Studies

**Updated**: 2026-10-14 (N0–N4 implementation and scoped engineering acceptance).
**Role**: Q1 prototype and real application in M0/M1/M3; scheduling lives in
[Roadmap](index.md). Includes the bounded Q4 program-discovery work supporting
Q1/Q2. This is a work plan, not an implemented task API.
**Specification**: [Research questions and candidate claims](../CLAIM_EVIDENCE_MAP.md).

**Runner location update (2026-11-12):** current N1–N5 program runners are under
`validation/tumor/`, with unchanged filenames. Dated execution records below
retain the original `scripts/` paths and source identities; use the current
[Tumor API examples](../api/tumor.md) for new invocations. Relocation does not
re-execute or revalidate the historical experiments.

## Objective

Complete a defined tumor research comparison with linked estimates, figures,
sensitivities and claim limits. Start with Q1: composition change versus
within-population expression/program change during treatment or progression.
The first example determines which existing functions need repair or connection.
A fixed list of three cancers or a malignancy/TME/ecotype figure in every case
is not an acceptance requirement.

## M0: question and dataset audit

Record a primary question and the quantity to estimate before choosing methods.
For each candidate dataset, audit:

- assay, counts/normalization provenance and available pre-filtering data;
- specimen, patient/mouse and technical-replicate mapping;
- actual conditions, time points, treatment, response definition and pairing;
- site/region, batch, missing observations and population coverage;
- annotation/program source, available orthogonal evidence and its resolution;
- discovery/test/reference-model overlap and access/reuse constraints.

Separate discovery, validation and usability roles. Start with one appropriate
cancer/application; select an independent cohort for the intended claim.
Own projects are candidates, not assumed to contain the needed clinical fields.
Use human and mouse data as separate scope checks if both are claimed.

## M1: implement a project-side Q1 example

1. Map supported fields to `ProjectContext`; keep the complete question and
   task-specific metadata mapping in the project-side brief.
2. Run input/design checks and relevant QC/preprocess review. Block invalid
   inputs or non-identifiable contrasts; keep descriptive branches explicit.
3. Verify population identities and version program definitions. Keep uncertain
   identity assignments available for a prespecified sensitivity analysis.
4. Estimate composition with explicit denominators and within-population
   expression/program change with the appropriate representation and unit.
5. For repeated observations, use the actual patient/mouse pairing. Where the
   question is differential change by response, test that contrast directly.
6. Evaluate prespecified alternatives: composition-only effects, patient/site
   dominance, capture/quality differences, program definition and missingness.
7. Produce figures from the same source tables and inclusion rules as inference.
   Record analyst interventions and any project-specific code changes.

Reuse the current proportion, pseudobulk, annotation, scoring and plotting
interfaces. Add only missing behavior demonstrated by the example. The current
research `ReasoningBrief`/`WorkflowReview` handoff is a documentation draft;
public-model expansion follows the existing two-project compatibility gate.

## Output and verification list

| Output | Verification |
| --- | --- |
| Sample eligibility and design table | Specimen/unit/condition/pair mapping, replicate counts and exclusions are explicit |
| Population abundance estimates | Whole-capture and within-lineage denominators are distinguished; missing is not automatically zero |
| Within-population expression/program effects | Appropriate counts/normalized representation; no integrated latent values used as counts; known program definition |
| Effect and uncertainty tables | Contrast, independent unit, interval meaning and multiplicity scope are explicit |
| Patient/mouse plots and effect heatmap | Source rows, pairing, sample coverage and effect scale match inference |
| Sensitivity and evidence review | Relevant QC/identity/design alternatives, unsupported claims and missing validation remain visible |

Meaningful controlled cases include composition-only change, within-population
change, a null contrast, unequal cell depth, patient imbalance, missing pairs,
absent populations and rank-deficient designs. Use simulations for bias and
calibration under declared assumptions; use real independent evidence for
external validity. Original-paper replication is a reproducibility check, not
an automatic gold standard.

## M3: evaluate the task contribution

- Freeze task definitions, endpoints and comparison settings before final testing.
- Compare a documented competent standard/expert workflow with the task workflow;
  share computational backends when measuring the value of orchestration.
- Ablate the relevant design checks or upstream-sensitivity components.
- Measure error, effect bias/coverage/power as appropriate, accepted-result
  coverage, review burden, active analyst time and compute cost.
- Evaluate independent studies/units; report nonreplication and failed cases.
- Use external spatial, genetic, bulk or perturbation data only for claims they
  directly address. Absence of these modalities does not block unrelated outputs.

## Exit criteria and limits

M1 passes only when the chosen example runs reproducibly, relevant behavior
checks pass, source-linked outputs are inspectable and limitations are explicit.
That pass does not establish C1/C2 superiority or full QC/preprocess readiness.
M3 requires independent comparative evidence for the selected paper claims.

Longitudinal association is not automatically treatment causation; a state
observed after therapy is not proven to have been induced. Without a suitable
comparative design, an outcome association is not a treatment-benefit predictor.
No generalization to another species, assay or cancer is asserted without evidence.

## Malignant expression programs: NMF, cNMF and meta-programs

This section owns the implementation design and acceptance criteria. The
[Q4 specification](../CLAIM_EVIDENCE_MAP.md#q4-specification-recurrent-malignant-expression-programs)
owns the scientific question and claim boundaries. N0–N5 below are sub-deliverables
within the existing M0–M3 schedule, not replacements for those milestones.
Status on 2026-10-14: N0 input/backend contract, N1 single-specimen implementation
and N2–N4 joint/projection/meta-program/annotation/handoff helpers have scoped
engineering acceptance; see the execution records below. N5 now adds bounded
distinct-project engineering reuse. Independent biological validation remains
**not established**; this does not close every N5 scientific gate.

### Existing implementation audit

Initial, pre-implementation audit basis: working tree at `11404ed` plus pre-existing
uncommitted changes. The table records that starting point, not the post-N1 surface.

| Existing component | Observed behavior | Reuse and missing behavior |
| --- | --- | --- |
| `tumor/cnv/cnv_signature.py::CNVSigExtractor.fit` | One scikit-learn NMF fit on `obsm[cnv_key]`, or PCA; exposes signatures and exposures | CNV decomposition only. It does not implement expression cNMF, restart consensus, rank selection or cross-patient meta-programs |
| `tools/pyBayesPrism/embedding.py::BayesPrismEmbedding.run_nmf`; spatial zones and CellChat pattern helpers | Single NMF fits on deconvolved tumor expression, spatial features or communication features | Different input/observation semantics. They are not a malignant single-cell cNMF engine; copying their matrix preparation or component labels would not supply the missing contracts |
| `tumor/malignancy/interpretation.py::apply_malignancy_review` | Applies explicit sample/cluster review as malignant, non-malignant or uncertain | Reuse reviewed selection and evidence notes; do not turn an unsupervised factor into a malignancy classifier |
| `analysis/scoring.py::score_by_gene_sets` | Scores supplied gene sets; separate sample-score summarization exists | Reuse frozen-signature scoring and coverage. Scoring reference signatures is not de novo program discovery or NMF usage estimation |
| `analysis/sample_features.py` | Builds abundance/state summaries and supports two-condition Welch/paired-t comparisons, paired changes and leave-one-unit sensitivity | Reuse eligible sample features. Current comparisons are not general adjusted, hierarchical or survival models |
| `analysis/differential_expression/enrichment.py::run_enrichment` | Expects DE results and appropriate effect/p-value or ranking columns | Reuse resources and lower-level enrichment behavior through a program-specific adapter; never fabricate DE statistics for NMF loadings |
| `tumor/microenvironment/covariation.py` | Pearson/partial Pearson, unit bootstrap and validation of a frozen edge family; exactly one row per independent unit | Reuse Q2 handoff after explicit aggregation/selection of repeated specimens; no automatic repeated-measures model |
| Single-cell cNMF and meta-program integration | No matching implementation found in the source search or tumor tests; `cnmf` is not declared in `pyproject.toml` and is absent from the inspected `scrna-env` | Add a bounded optional backend adapter and focused tests. Existing CNV/ITH/scoring checks do not validate this new path |

### Method choices and two retained paths

The primary cNMF reference is
[Kotliar et al., eLife 2019](https://doi.org/10.7554/eLife.43803), with the
[author implementation](https://github.com/dylkot/cNMF). It estimates overlapping
expression programs and cell usages using repeated factorizations and consensus;
error and stability inform rank choice. Prefer a version-pinned adapter to that
implementation, with plain NMF as a transparent baseline. Missing optional cNMF
support must fail explicitly, never silently substitute a single NMF fit.

[Gavish et al., Nature 2023](https://doi.org/10.1038/s41586-023-06130-4) motivates
cross-tumor recurrent programs. The
[author workflow](https://github.com/tiroshlab/3ca/tree/main/ITH_hallmarks)
uses per-sample NMF across ranks and filters redundant/non-robust programs before
meta-program construction. This is distinct from cNMF restart consensus. An
initial scLucid cNMF-to-meta-program adapter is an explicitly versioned adaptation,
not a claim of exact Gavish reproduction. N0 must pin the relevant upstream
versions/commits and inspect preprocessing and matching rules before implementation.

| Path | Discovery and intended use | Required checks |
| --- | --- | --- |
| A. Single specimen, then across patients | Fit NMF/cNMF independently in each eligible malignant-cell specimen; retain stable local programs, match/deduplicate them, then derive recurrent meta-program candidates | Preserve local/private programs; different local component numbers are not aligned features. Multiple regions/time points from one patient contribute one patient-level support vote per candidate |
| B. Joint analysis | Fit a common basis on a declared cohort, using patient-balanced cell selection for discovery; project all eligible cells onto the frozen basis | Save selected cell IDs and per-patient contributions; compare with unbalanced and repeated balanced fits. Audit patient/site/batch dominance and leave-one-patient stability |

Both paths use the same input/output contracts and backend adapter. A single
sample can complete A without producing a cross-patient result. Joint factors
can be useful cohort programs without qualifying as meta-programs; recurrence
requires patient-resolved support, and external transport requires separate
validation. Shared usage across joint-fit patients alone is insufficient: assess
within-patient variation and recovery in held-out patients or independent local
fits. A and B need not yield identical factors; report matched, split/merged,
private and unmatched results rather than force one consensus catalog.

Programs are continuous, overlapping activities. A dominant-program label may
be an optional display, but is not the primary result, a cell type or a genetic
clone. Cell clustering remains a separate exploratory view. A transcriptomic
ITH dispersion score can be a companion sample feature, not a program-recovery
criterion or ground truth for the number of programs.

### Shared input, fitting and result contracts

1. **Selection and unit.** Require explicit specimen and patient keys, reviewed
   malignant selection, unique cell/gene IDs, assay/species and matrix provenance.
   Count excluded/missing/uncertain cells by reason. Keep uncertain cells for a
   declared sensitivity run; do not infer malignant labels by exclusion. Keep
   technical replicates, biological regions and time points distinguishable.
2. **Expression representation.** Start the cNMF adapter from a declared raw-count
   layer, exhaustively validated with existing `assert_raw_counts`; pin the
   backend's normalization, feature selection and gene ordering. Plain NMF must
   declare its nonnegative expression transformation. PCA/Harmony coordinates,
   centered z-score expression and arbitrary latent embeddings are not suitable
   inputs. Non-centering variance scaling prescribed by the chosen backend is
   different and must be recorded. Never clip negative values to make an invalid
   input acceptable.
   Any specialized expression-level batch correction is a separately audited
   recipe; patient identity is not automatically a removable technical batch.
3. **Fit and consensus.** Persist the rank grid, seeds, initialization, objective,
   convergence settings, restart completion and consensus filtering diagnostics.
   Report reconstruction error and stability across ranks; retain the reason for
   the selected rank. Restart stability, across-rank recurrence and cross-patient
   recurrence are separate quantities. Failed/partial restarts cannot masquerade
   as a complete consensus run; changing settings invalidates the corresponding
   cache and its downstream artifacts.
4. **Scale and alignment.** Store cell×program usage and program×gene spectra with
   explicit units. Nonnegative spectra, gene association scores and normalized
   usage are distinct outputs; association scores can be signed. Resolve NMF
   scale/permutation ambiguity before numerical comparison: normalize spectra
   and rescale usage together, preserving their product. Record raw and
   row-normalized usage separately; the latter is compositional. Do not compare
   independently fitted local usage columns as if they share a basis.
5. **Meta-program support.** Match on an explicit measured gene universe and
   specified similarity/top-gene rule. Missing genes are not zero loadings.
   Retain gene coverage, within-sample redundancy, patient support and unmatched
   programs. Deduplicate a patient's restarts/ranks/specimens before counting
   recurrence or constructing a patient-weighted gene consensus. Require core
   similarity, not just transitive graph connectivity; a chain A–B–C must not
   automatically imply A and C represent the same program. Thresholds and their
   sensitivity ranges are frozen before validation. A recurrent candidate must
   have at least two distinct patients by definition; any stronger discovery
   support threshold is a declared design choice, not a universal significance
   cutoff. No supported meta-program is an acceptable output.
   Initial design: compare comparable expression-scale spectra (for example,
   cNMF TPM spectra), not sample-specific variance-scaled loadings; normalize on
   the covered common genes before cosine matching. Use top-gene Jaccard overlap
   as a sensitivity check. Form candidates with complete-linkage similarity
   cuts rather than a fixed required number of meta-programs. After local
   deduplication, weight patients equally in consensus gene support. N0 freezes
   the similarity cut, top-gene count, coverage threshold and aggregation rule
   using development fixtures; these are scLucid design choices, not an exact
   reproduction of Gavish's clustering algorithm.
6. **Projection and annotation.** Freeze gene IDs, preprocessing, spectra,
   similarity/assignment thresholds and reference versions before projecting new
   patients. Program gene-set scores remain distinct from usage obtained by
   fitting a frozen basis. Inspect coverage and reconstruction residuals to
   flag out-of-scope cells; a forced projection is not evidence of recurrence.
   Enrichment uses an explicit tested-gene background and multiplicity family;
   ranked analysis identifies its ranking statistic. Keep reference labels,
   analyst labels and unannotated programs separate. Annotate cell cycle, stress,
   lineage, CNV-associated and technical associations without automatically
   removing them or calling them tumor-specific mechanisms.
7. **Sample features and uncertainty.** Export specimen-level activity with
   patient membership, denominator, eligible cell counts and status. Abundance,
   activity and thresholded active-cell fractions are separate estimands. Low
   coverage retains a `non_estimable` row with reason and NaN, not a zero.
   Patient resampling supports population uncertainty; repeated seeds, cell
   subsampling and workflow alternatives measure different kinds of sensitivity.
   Clinical outcomes stay outside feature/rank/program selection. A frozen
   program-to-outcome association is a later patient-level analysis, not a
   prognostic or treatment-benefit claim from this module.

Use ordinary named tables and arrays first, with these minimum outputs:

| Output | Minimum content |
| --- | --- |
| Eligibility and fit diagnostics | All specimens; retained/excluded counts, status/reason, rank/seed completion, error, stability and selected-rank rationale |
| Program spectra and cell usages | Stable IDs scoped to run/specimen, ordered gene/cell IDs, scale and normalization; unknown/unprojectable cells remain traceable |
| Local-to-meta membership and gene consensus | Source program IDs, patient IDs, similarity/coverage, deduplication decisions, patient support and private/unassigned candidates |
| Annotation and sample features | Resource/version/background, annotation evidence, frozen definition ID, units, coverage, denominator and missingness |
| Run manifest and figures | Source/config/backend/seed hashes, reviewed selection, artifact paths, intervention history, runtime/peak memory; rank diagnostics, program-gene map and patient-resolved usages drawn from the saved tables |

Large outputs belong in explicit run directories with compact references in the
project handoff. No new public result class, generic workflow engine or second
`RunEvidence` schema is required. Start the implementation under a bounded tumor
expression-program namespace, distinct from `tumor/cnv`; choose final exported
names after N0 and project reuse. Reuse existing scoring/resources/sample-feature
interfaces with explicit adapters; do not change their meaning globally.

### Staged delivery and observable acceptance

| Stage | Deliverable and dependencies | Acceptance evidence |
| --- | --- | --- |
| N0 — lock the pilot contract | Source/author-code audit; select one multi-patient discovery project, a distinct reuse project and an external-validation role; freeze units, counts, selection, rank/seed settings, support/coverage rules and resource budget | Written source/version and dataset-role records; patient/reference overlap audit; tiny valid and invalid fixtures; no clinical-outcome tuning. Unavailable validation is recorded, not replaced by discovery data |
| N1 — single-specimen NMF/cNMF | Depends on N0; optional pinned backend, plain-NMF baseline, rank/restart diagnostics, saved spectra/usage and resume | All contract edge cases below pass; identical small input/settings agree with the pinned upstream implementation after factor alignment; interrupted and stale runs are detected; one real specimen replays from saved inputs |
| N2 — joint path | Depends on the N1 engine; patient-balanced discovery and frozen-basis projection, cohort and patient diagnostics | Unequal-patient-cell fixture verifies the declared sampling budget and saved IDs; no held-out cells enter fitting/feature selection; balanced/unbalanced and leave-one-patient results are reported; real-cohort source tables distinguish shared and patient-dominated programs |
| N3 — cross-patient meta-programs | Depends on N1; N2 adds a comparison path, not a prerequisite for A. Deduplicate, match and construct patient-weighted consensus with private/unassigned outputs | Exact support counts on repeated-region/rank fixtures; shuffled program order does not change membership after ID alignment; missing genes and graph-chain examples behave as declared; known shared/private and no-recurrence fixtures pass; patient support and threshold sensitivities are inspectable |
| N4 — annotation and Q1/Q2 handoff | Depends on N1 for local annotation and N2/N3 for shared features; frozen reference projection, enrichment, sample tables and source-linked figures | Same frozen definition across patients; usage versus signature score preserved; no fabricated DE statistics; roundtrip keeps IDs/status/NaN/units; hand-calculated sample summaries agree; existing Q1/Q2 constraints remain enforced |
| N5 — reuse and independent evaluation | Depends on N2–N4; complete both paths on the discovery project, reuse on the second project and evaluate the frozen claim on eligible held-out units/study | Backend/config/source-bound replay; report stability, coverage, failures and compute, compare plain NMF and A/B, and test relevant identity/CNV/technical alternatives. Two-project compatibility supports API promotion; independent study evidence is separately required for transport claims |

The first implementation increment is N0→N1, followed by N2 and N3; N4 connects
their outputs to Q1/Q2. This preserves useful single-sample analysis while the
joint and meta-program paths mature. Owners, compute estimates and dataset
assignments are not yet fixed. Existing Moncada/CRC/Kang execution records are
candidates for suitability inspection, not NMF validation evidence.

The following are acceptance requirements, not results already observed:

- **Input and failure fixtures:** missing counts/keys, ambiguous selection,
  duplicate IDs, negative/nonfinite values, all-zero cells/genes, too few cells,
  invalid ranks, missing backend and partial consensus. Invalid contracts error;
  biological coverage failures retain status rows. Test sparse/dense parity on
  a tiny fixture and prohibit unconditional whole-cohort densification.
- **Numerical reference check:** in a pinned deterministic environment, compare
  adapter results to direct upstream output with `rtol=1e-6`, `atol=1e-8` after
  identical scaling and factor alignment. These are engineering tolerances,
  not claims of cross-platform bitwise identity or biological accuracy.
- **Controlled recovery:** freeze a high-signal separable synthetic mixture with
  known overlapping shared and patient-private programs. Proposed minimum for
  the matched true programs is spectra cosine similarity ≥0.90 and usage
  correlation ≥0.90; document generator, ranks and matching before running.
  These thresholds apply only to that fixture. Noise, batch-only, CNV-block,
  imbalanced and homogeneous controls must report limitations and must not turn
  a mathematically forced factorization into a validated biological program.
- **Leakage and counting checks:** reordering observations or duplicating a
  patient's specimen metadata cannot inflate distinct-patient support. A
  held-out patient's values cannot change trained features, selected rank or
  spectra. Splitting random cells from the same patient is not independent
  validation. Freeze all discovery choices before an external-study test.
- **Biological and usability review:** compare A/B agreement without requiring
  identity; report selection/HVG/rank/seed/cell-depth/technical/CNV sensitivity
  relevant to the selected claim. Require traceable figures and replay in a fresh
  process. Failure to recover a claimed recurrent program is a reportable
  scientific result, not a reason to retune on the validation cohort.

New survival modeling, automatic ecotypes, pan-cancer atlas construction,
cross-species transfer, novel factorization algorithms and expanded malignancy
classification are deferred. They require their own design and evidence; they
are not prerequisites for this bounded expression-program workflow.

### N0/N1 execution record (2026-10-14)

**Scope:** engineering contract/reference checks and a single author-annotated
real-specimen execution, not program biology or recurrence validation. The
implementation is `scLucid.tumor.programs.run_malignant_programs` with
`load_program_run`; the [API contract](../api/tumor.md#single-specimen-nmfcnmf-programs-experimental-n1)
owns call/return semantics. No stable top-level tumor API promotion is claimed.

N0 decisions fixed for this increment:

- Backend: scikit-learn plain NMF or optional author `cnmf==1.7.1`, pinned via
  the `programs` extra. Author wheel and installed source hashes are recorded.
  Both use explicit discovery genes, scaled counts (sample SD, no centering),
  random initialization, coordinate descent and Frobenius loss. cNMF has
  `refit_usage=False` so usage/spectra share the scaled-count reconstruction;
  TPM spectra and gene association scores remain separate outputs.
- Input: explicit counts layer, specimen/patient/selection mapping, species,
  assay, selection evidence, count provenance, ordered discovery genes, rank
  grid and selected-rank rationale. No silent malignant/HVG/rank inference.
  Specimen eligibility and failure reasons are preserved. Candidate ranks must
  be below both retained-cell and discovery-gene dimensions.
- Pilot: local Moncada PDAC-A, 296 author-labelled Cancer clone A/B cells; counts
  source hash verified against the existing local H5AD, official matrix identity
  and malignant-classifier accuracy unverified. Use 500 author TPM/Fano HVGs
  selected only within PDAC-A, K=2/3/4, selected K=3 for engineering coverage,
  100 cNMF restarts/rank, seed 42, max 1,000 iterations, density threshold 0.5,
  neighborhood 0.3, one BLAS thread. None is asserted to be a biological optimum.
- Data roles: Moncada is the two-patient development cohort; PDAC-B remains
  outside this fit/feature selection. Lee CRC is a distinct-project reuse
  candidate pending explicit malignant review. Independent validation is
  unassigned and its study/reference overlap audit remains outstanding; this
  limits scientific readiness, not the scoped N1 engineering tests.
- Persistence: source/config/input/backend fingerprints, artifact hashes and
  completed-run reload; failed/interrupted attempts retry in a new subdirectory.
  Partial restart reuse is deliberately unsupported. Large outputs remain on
  disk; no new result class or duplicated research evidence schema was added.

Evidence root: `validation_outputs/nmf_n1_20261014/`.
`moncada_final/design.json` is the prespecified pilot record;
`moncada_final/{nmf,cnmf}/manifest.json` bind final-source runs and artifacts.
`moncada_final/execution.json`, `replay.json` and the sibling
`moncada_reexecution/` record execution, a fresh-process reload and a separate
fresh fit. `acceptance.json` owns exact check counts, hashes and numerical replay
comparisons. Logs/figures and the author wheel are kept with that evidence.
Earlier exploratory artifacts under `moncada/` are not final-source acceptance.

The necessary checks cover ordinary-NMF and author-cNMF numerical parity,
controlled high-signal recovery, input/failure/coverage cases, sparse/dense
equivalence, incomplete restarts, locking, stale/corrupt outputs and retry.
Real cNMF completed all 300 restarts with no convergence warnings; every rank's
diagnostics and the selected rank's spectra/usages were retained. These checks
do not calibrate false discovery of biological programs or verify malignant
labels. The subsequent N2/N3 increment is recorded below; automated across-rank
robustness selection, annotation and independent transport are not established.

### N2/N3 execution record (2026-10-14)

**Scope:** joint discovery, frozen projection and patient-resolved matching have
engineering acceptance. This does not establish independent recurrent biology.
The [N2/N3 API contracts](../api/tumor.md#joint-discovery-and-frozen-projection-experimental-n2)
own calls/returns. The original single-specimen path remains intact. At this
milestone N4/N5 and stable top-level API promotion remained pending; the subsequent
N4 increment is recorded below.

Implemented decisions:

- **Joint discovery:** reuse the pinned N1 NMF/cNMF engine on an explicitly
  selected discovery cohort. Sample equally by patient, pool regions within
  patient, retain sampled cell IDs and eligibility reasons, and offer the
  all-cells unbalanced comparator. At least two eligible discovery patients
  are required. Explicit genes remain the caller's responsibility; fitting,
  variance scaling and sampling budgets exclude held-out patients.
- **Projection:** verify saved model artifacts, freeze spectra/gene SD and fit
  only usages. Require full measured coverage by default; explicitly relaxed
  coverage uses the measured intersection. Save residuals, coverage, raw and
  compositional usages, patient means/within-patient SD, and optional rejection
  flags. Zero-count and insufficient-coverage situations never become evidence
  of program absence. Descriptive patient concentration uses patient mean usage,
  not summed cell counts; joint factors remain `recurrence_not_assessed`.
- **Local matching:** undo training gene SD and use L1-normalized count-scale
  spectra for both backends, instead of comparing sample-specific scaled
  loadings. These are not author TPM-refit spectra. Use measured common genes,
  coverage gates, within-patient complete-linkage/medoid deduplication followed
  by complete-linkage matching across representatives. Exact duplicated regions
  do not weight the medoid. Average representatives within patient then give
  patients equal consensus weight; count distinct patients for support. Preserve
  every original local program and its full gene weights, including private,
  insufficient-support and coverage-unassigned results. Joint fits cannot be
  fed back as independent local evidence. This is not exact Gavish reproduction.
- **Bounds:** each input run contributes its selected rank; separate runs can
  supply rank sensitivity, but automated across-rank robustness filtering is
  not implemented. Pairwise comparison is capped at 1,000 input programs by
  default. N2/N3 stages use new directories, hash-bound tables and parent
  provenance; N1's embedded model remains reloadable. Partial-stage resume and
  large-cohort performance claims are outside this increment.

Evidence root: `validation_outputs/nmf_n23_20261014/`. The executable protocol is
`scripts/validate_joint_meta_programs.py`; `moncada_final/design.json` freezes the
two-patient development pilot before fitting. It uses 635 author-labelled Cancer
clone A/B cells (PDAC-A 296, PDAC-B 339), 500 discovery genes, K=2/3/4, selected
K=3 for engineering coverage, and 100 cNMF restarts per rank. Each patient
contributes 250 cells to balanced discovery, followed by projection of all 635.
The local input/source and malignant-label limitations from N1 still apply.

`moncada_final/execution.json` records both backends, local fits, three prespecified
MP similarity cuts (0.75/0.85/0.95), the unbalanced cNMF comparator, a second
sampling seed and both leave-one-patient projections. LOO feature selection and
scaling see only the retained training patient; these are one-patient fits,
distinct from two-patient joint training. Patient source tables and membership
tables remain alongside the outputs. `replay_final/execution.json` verifies
saved artifact hashes and reproduces all projection and meta-program tables
in a fresh process, with reversed model input order, at 1e-10 tolerance. That
replay binds the final N3 source, including exact-similarity numerical handling
and duplicate-vector medoid weighting; earlier exploratory/failed runs are not
final acceptance. `acceptance.json` owns exact test counts, source hashes and
evidence paths.

Observed results and limits:

- Both methods preserve six local source programs. At cosine 0.85 and 0.95,
  all six candidates are patient-private; at 0.75, one two-patient candidate and
  three private candidates remain. No supported recurrent MP at the primary
  threshold is a valid result, not a trigger to retune the cutoff.
- Joint cNMF selected-rank spectra versus unbalanced fitting have matched
  count-scale cosines 0.970–1.000; changing sampling seed gives 0.993–0.999.
  These are discovery sensitivity checks, not independently validated accuracy.
- Both LOO projections have median relative reconstruction residual about
  0.963. The count-space basis comparison also varies substantially across
  held-out patients. This pilot does **not** demonstrate reliable cross-patient
  transport or separate patient, site, technical and biological effects.
- Focused checks cover patient balancing/holdout exclusion, row-order stability,
  frozen projection versus independent NNLS, missing genes/zero counts/residual
  rejection, categorical IDs, exact patient support under repeated regions,
  private/no-recurrence cases, graph chains and threshold-1 floating-point
  behavior. Existing N1 and ITH regressions are included. Independent biological
  validation and a distinct-project reuse run remain N5 work.

### N4 execution record (2026-10-14)

**Scope:** frozen program dictionaries, functional ORA and specimen-level Q1/Q2
handoff have scoped engineering acceptance. The
[N4 API contract](../api/tumor.md#functional-annotation-and-sample-feature-handoff-experimental-n4)
owns call/return semantics. This does not promote the experimental namespace or
establish biological validity. N5 distinct-project reuse/independent evaluation
remains outstanding.

Implemented decisions:

- `freeze_program_reference` accepts an N1 local fit, N2 joint root or N3 result;
  it preserves local source membership, real patient/specimen IDs, original
  weights and private/unassigned status. The frozen count-space representation
  undoes training gene SD and normalizes basis rows; projection uses unit gene
  scaling. These exposures differ from original N1 scaled-count usages and
  gene-set scores. A reference is self-contained for projection after creation.
- `annotate_programs` accepts explicit offline sets, species/version and a
  background equal to the complete reference gene universe. Positive top-weight
  selection feeds hypergeometric ORA; BH covers all estimable program × term
  tests in one call, including zero hits. Resource contents/coverage, selection,
  p/q, excluded terms and reasons remain inspectable. Reference evidence,
  unannotated/non-estimable states and optional analyst labels are separate.
  Supplied function/cell-cycle/stress/lineage/CNV-associated/technical categories
  annotate evidence without deleting programs or asserting causal mechanisms.
  The existing DE-specific wrapper is not repurposed with invented DE fields.
- `build_program_sample_features` reuses `summarize_sample_scores` for valid-cell
  means and exports all specimen × catalogue rows, including absent/low-cell
  specimens. It retains source and numerical statuses separately, gene/basis and
  cell coverage, selected/valid/excluded counts, denominator, units, within-sample
  SD and optional thresholded activity fraction. Review/insufficient data become
  NaN, not zero. Wide features share a source-bound frozen definition. Private
  programs remain private even when projected outside their source patient.
- Existing Q1 `compare_sample_scores` and Q2 `analyze_ecosystem_covariation` retain
  patient/repeated-measure guards; Q2 adds the explicit `program_usage_fraction`
  scale with [0, 1] validation. No patient pooling, cell-level inference or
  mixing with abundance/score scales occurs automatically. Fraction associations
  remain compositional and cannot establish functional cooperation.

Evidence root: `validation_outputs/nmf_n4_20261014/`. The reproducible runner is
`scripts/validate_program_handoff.py`; `accepted/design.json` records raw input,
resource hash and rules before execution. It reuses the previously saved PDAC
local cNMF, joint cNMF, joint NMF and cosine-0.85 cNMF meta-program outputs without
refitting factors. Each fixed dictionary is projected onto all 635 selected
cells from the two development patients. The bundled human Hallmark v2025 GMT
is content-hashed; its 50 terms use the fixed 500-gene background, top 50 positive
weights, measured-set size 3–500 and global BH at 0.05. Projection allows 10,000
iterations, full gene coverage, no universal residual cutoff; summary rules are
30 valid cells, 0.8 valid fraction and an exploratory activity cutoff >0.2.
These choices are engineering pilot settings, not validated clinical thresholds.

Observed outputs:

- Local cNMF and both joint dictionaries each retain three programs and six
  specimen-feature rows. The N3 dictionary retains six patient-private programs
  and twelve specimen-feature rows. Every source/private state survives annotation
  and handoff. No shared program is inferred from successful projection.
- Each three-program dictionary has 117 testable ORA pairs; the six-program
  dictionary has 234. Each dictionary yields two q≤0.05 pairs supporting one
  program; all other programs remain unannotated. These are resource-conditional
  annotations, not mechanistic or differential-expression findings.
- All four projection runs complete without convergence warnings. Q2 keeps every
  pair as `not_estimable` because only two independent patients are present.
  No genuine condition contrast was supplied for real-data Q1, so that inference
  is recorded as `not_run`; controlled fixtures test its handoff and unit guards.
- Source-linked SVG/PDF/PNG diagnostics show all specimen means and the union of
  top-five positive genes per joint cNMF program. CSVs and display-ID mappings
  are saved beside the figure. No uncertainty interval or inferential difference
  is claimed from these two specimens.

`replay/execution.json` records fresh-process replay of all four references:
annotation, projection and handoff tables agree with accepted outputs at 1e-10
numerical tolerance. `acceptance.json` binds final source/test hashes, exact check
counts, documentation checks and figure QA. Earlier pilot directories are retained
as exploratory history, not substituted for accepted records.

The necessary tests cover ORA hand calculation/global BH, missing backgrounds,
resource species/duplicates, source/private/unassigned retention, reference
integrity and mismatch rejection, hand-calculated means/active fractions,
zero/absent specimens, CSV missingness/ID/unit retention, convergence review,
and existing Q1/Q2 unit and pairing guards, alongside N1/N2/N3 regressions.
Ranked GSEA, automatic CNV/technical inference, gene-set activity scoring and
clinical modeling are not silently added by N4; their separate methods and
required evidence remain explicit. A second project and independent scientific
validation remain N5 requirements.

### N5 execution record (2026-10-14)

**Split acceptance:** bounded two-project engineering reuse is accepted;
independent biological validation is **not established**. This stage uses the
existing N1–N4 implementations without changing their fitting algorithms or
promoting the experimental API. The offline reproducible runner is
`scripts/validate_program_project_reuse.py`; evidence lives under
`validation_outputs/nmf_n5_20261014/`. `accepted_final/design.json` freezes the
input/source/backend identities and analysis settings before fitting;
`accepted_final/execution.json`, `replay_final/execution.json` and `acceptance.json`
are the accepted execution, replay and check records. Earlier attempts remain
diagnostic history, not accepted evidence.

**Second-project audit.** Local `data/lee2020.crc.h5ad` contains 63,689 cells,
33,694 genes, 23 patients and 33 specimens. Its SHA-256 is
`db01608326b29df4d08f1d35bb820ffe59a3e7f03e43a280a80f3268badc12d0`.
All six annotation fields for all cells match the
[official GSE132465 annotation](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132465/suppl/GSE132465_GEO_processed_CRC_10X_cell_annotation.txt.gz),
after explicit condition case normalization. The official matrix header and
first 32 gene rows match all 2,038,048 checked entries. The complete local counts
layer satisfies finite/nonnegative/integer requirements, and original gene
symbols are unique. This is a complete metadata audit plus a bounded count
probe, **not** full official-matrix authentication. The
[Lee et al. primary publication](https://pubmed.ncbi.nlm.nih.gov/32451460/)
includes Korean and Belgian cohorts; the local Korean subset is not the complete
91,103-cell publication dataset.

The 17,469 tumor epithelial cells labeled CMS1–4 are selected as engineering
candidates. There is no independent malignancy/CNV field in this object; normal
epithelial differentiation labels and other cell types remain excluded from the
primary selection. The runner preserves author annotations, adds explicit
uncertainty, qualifies original barcode/specimen/patient IDs with `GSE132465::`,
and never modifies the original H5AD. All 33 specimens remain in eligibility
records. Lee CRC was already used for Q1 T-cell engineering reuse on 2026-10-05,
so it is not an untouched independent validation study.

**Frozen bounded design.** The lexicographically first four patients with ≥250
candidate cells are SMC01–04. SMC01/02 are discovery patients (1,093/352 candidate
cells); SMC03/04 are held out from feature selection, scaling and fitting
(796/307 cells). SMC05, with 13 candidates, is an explicit low-cell challenge.
The five-patient input retains all 17,019 cells from ten normal/tumor specimens;
2,561 candidates enter primary projection. Each joint discovery run samples 250
cells per discovery patient. The 500 discovery features use author TPM/Fano
selection on this training subset, restricted to genes variable in both local
discovery fits. No held-out counts enter feature eligibility. Single-specimen
fits retain all candidates of each discovery specimen.

Both NMF and cNMF run ranks 2/3/4, with rank 3 fixed for the engineering pilot,
seed 42, maximum 2,000 fitting iterations, and 100 restarts per rank for cNMF.
Meta matching uses the prespecified 0.85 primary threshold and 0.75/0.95
sensitivities. Projection allows 10,000 iterations; sample features require 30
valid cells and 0.8 valid fraction, with exploratory activity threshold >0.2.
No universal residual rejection threshold or clinical effect is estimated.

**Observed acceptance and limitations.**

- Both local and joint paths complete with normal rank diagnostics. Eight CRC
  frozen references (four local, two joint, two meta) project all 2,561 candidates
  with full measured-gene coverage and no projection convergence warnings.
  Primary meta matching retains five patient-private groups from six local
  programs for each backend; within-patient consolidation is not cross-patient
  recurrence. No recurrent candidate appears at any of the three thresholds.
- Four previously frozen PDAC dictionaries exercise local cNMF, joint NMF,
  joint cNMF and private meta-program projection. Strict projection rejects
  missing `AC013394.1`, `FMC1`, `FYB1`, `RETREG1`. Explicit 0.99 gene/0.95 basis-mass
  thresholds allow 496/500 measured genes, with every program retaining >0.9984
  of its basis mass. Source reference hashes remain unchanged. Their median
  relative residuals are approximately 0.873–0.888; successful optimization
  does not establish cross-organ conservation or acceptable biological fit.
  These residuals use a different gene universe from CRC dictionaries and are
  not a directly comparable performance benchmark.
- All twelve references retain source/private status through Hallmark ORA and
  specimen features. Five normal specimens have no primary candidates, and the
  SMC05 tumor specimen is below the cell threshold. All six remain non-estimable
  with NaN features. There are 430 specimen × program rows overall, including
  258 non-estimable rows; no clinical Q1 contrast or Q2 network is claimed.
- Balanced joint NMF/cNMF bases have matched count-space cosines approximately
  0.995–1.000 in this pilot. The unbalanced cNMF comparator instead uses
  1,093/352 discovery cells and has matched cosines 0.973/0.719/0.690 versus the
  balanced fit. This is material sampling sensitivity. Seed 43 makes `KRT16`
  constant in the fixed discovery gene set and the backend rejects that run;
  `resampled_failure.json` preserves the reason and sample counts. No gene is
  silently dropped and no replacement stability result is invented.
- A separate normal-epithelial selection tests descriptive specificity without
  changing primary labels or training. All five normal specimens can be
  projected, with median relative residuals approximately 0.558–0.660. Normal
  projection is not proof of malignant specificity. Patient/condition-stratified
  technical correlations are saved for library size, detected genes and
  mitochondrial fraction, without cell-level inferential p values. Absolute
  mitochondrial correlations reach about 0.67; technical effects are not ruled
  out. CNV, batch causation and independently adjudicated malignancy remain open.

The targeted regression suite contains 119 passing tests, including eight N5
source/ID/selection/held-out/replay checks. Fresh-process replay re-audits data,
rebuilds discovery selection, verifies completed fits against the current
input/config/backend, repeats the failed resampling check, and compares all
meta/annotation/projection/feature tables at 1e-10 tolerance. Pandas JSON axis-name
and dtype differences are ignored, while IDs, order and values remain checked.
Replay is distinct from an independent biological replication.

The remaining scientific gate requires an explicit frozen biological claim and
eligible independent study, orthogonal malignancy evidence, stable discovery
under prespecified sampling checks, and relevant lineage/CNV/technical
alternatives. Cross-project software compatibility, within-study held-out cells
and successful fixed-basis optimization alone cannot close that gate.

### N5 stability extension (2026-10-14)

**Acceptance:** explicit all-zero-column retention and the systematic engineering
evaluation pass; general program stability and independent biology are **not
established**. The original N5 failed directories, 500-gene list, discovery/held-out
split and frozen dictionaries are preserved. Evidence root:
`validation_outputs/nmf_n5_stability_20261014/`; accepted fitted grid is `pilot/`,
fresh-process projection/metric replay is `replay/`, and within-design comparisons
are in `pairwise_final/`. `acceptance.json` binds checks, sources and backend
versions. The API contract is documented in
[fixed-gene stability assessment](../api/tumor.md#fixed-gene-sampling-and-stability-assessment).

**Zero-variance decision.** `zero_variance_policy="error"` remains the default.
Explicit `"keep_unexpressed"` keeps measured all-zero columns with observed SD=0,
effective divisor=1, `unexpressed_retained` status and exactly zero fitted weights.
The divisor cannot add signal to a zero column. Constant positive columns still
fail; ranks cannot be padded by constant columns. No pseudocounts, gene deletion,
feature reselection or repeated sampling until success occur. Both NMF and author
cNMF use the same recorded matrix; the adapter checks author normalization and
gene order. Failed attempts retain a hashed variance audit and joint failure
status with sampled cell IDs. Freezing, meta matching and N1 projection consume
the effective divisors while retaining compatibility with old positive-SD tables.
Frozen N4 projection still uses count-space weights/unit scaling. Missing measured
genes are not replaced with zeros, and newly expressed target genes acquire no
new frozen weights. Original strict and partial legacy projection tables agree
at 1e-10 tolerance after the implementation change.

**Design and scope.** The same two CRC discovery patients contain 1,093/352
candidate cells; the same two held-out patients contribute 1,103 candidates.
The panel remains the original 500 genes, K=3, maximum 2,000 fit iterations,
100 cNMF restarts, and 10,000 projection iterations. For each backend:

- Balanced 250/patient and pooled 500 total each use ten sampling seeds 42–51.
- Balanced 100/patient and 350/patient each use five seeds 42–46.
- Balanced 250/patient and all 1,445 discovery cells each use three optimizer
  seeds 42/43/44 with the sampled cells held fixed.
- Each local specimen has a full-cell baseline and five 250-cell subsamples.

This gives 94 configurations across both backends, with optimizer seed 42 fixed
for the sampling comparisons. `sampling_random_state` decouples sampling from
optimizer initialization; omission preserves historical behavior. Pooled 500-cell
draws contain 365–390 SMC01 cells and 110–135 SMC02 cells, versus balanced 250/250.
This isolates patient allocation at equal total size. All-cell comparisons remain
separate because their total size also changes. No held-out result selects genes,
ranks, policies, seeds or budgets. All pairwise comparisons within each design
are included: 272 pairs and 816 program matches. Seeds and pairwise edges are
dependent Monte Carlo perturbations, not 272 biological replicates.

**Observed results.** All 94 runs completed with normal fit/projection diagnostics
and all 500 genes retained. Sixty-eight configurations have all-zero columns
(up to 46 per run) and would fail the strict SD rule. The original seed-43 strict
failure is independently reproduced for both backends in new directories; old
failure hashes are unchanged. KRT16 is detected in only 4/1,093 and 1/352 discovery
cells. Its exact probability of being absent from a balanced draw is 48.75%,
10.24% and 0.12% at budgets 100, 250 and 350/patient; pooled 500 total gives 11.92%.
These are marginal probabilities conditional on observed discovery data. Gene
dropout events are correlated and are not multiplied to estimate whole-panel
failure rates.

Within-design sampling comparisons below use the prespecified **basis-only**
criteria cosine ≥0.85 and top-50 positive-gene Jaccard ≥0.5. All matches remain
in denominators; failures/review states cannot pass. No inferential p values or
biological confidence intervals are computed.

| Backend and sampling arm | Basis matches meeting criteria | Median / minimum cosine | Largest held-out patient mean usage shift |
| --- | --- | --- | --- |
| NMF, balanced 250/patient | 126/135 | 0.993 / 0.664 | 0.293 |
| NMF, pooled 500 total | 104/135 | 0.988 / 0.573 | 0.400 |
| cNMF, balanced 250/patient | 103/135 | 0.989 / 0.631 | 0.353 |
| cNMF, pooled 500 total | 114/135 | 0.987 / 0.749 | 0.400 |

Patient balancing changes the estimated programs; it is not uniformly a numerical
stability improvement. cNMF's within-design pooled matching is more consistent
by this criterion while giving more weight to the cell-rich patient. The fixed
balanced-panel selection and balanced baseline also condition these comparisons;
no global superiority claim follows. At fixed cells, cNMF's optimizer-seed pairs
are nearly identical (cosines round to 1.000 and usage shifts <3e-5), whereas
plain NMF reaches different solutions (minimum cosine 0.657, shift up to 0.311).
Thus restart consensus addresses optimizer variation here but does not remove
sampling variation. The author within-restart silhouette remains a separate
diagnostic, not a substitute for these perturbations.

Larger balanced budgets are also not a universal remedy. NMF at 350/patient has
30/30 pairwise basis matches passing (minimum cosine 0.996), whereas cNMF has
22/30 and a maximum usage shift of 0.315. This budget includes nearly all 352
SMC02 cells, limiting the perturbation range. Both local paths remain available:
SMC01 and SMC02 have 30/30 and 29/30 passing basis matches per backend, but patient
mean usage shifts still reach about 0.343/0.204. High basis cosine alone cannot
certify robust downstream sample features; matching collisions and activity
changes remain visible in the detailed tables.

**Verification.** The targeted suite has 130 passing tests, including eleven
new zero-retention, missing-gene/legacy projection, seed/failure-state and matching
design checks. All 94 projections and resulting run/gene/match/summary tables
agree in a fresh process at 1e-10 tolerance. Pairwise results are separately
replayed; backend/source/config checks and artifact hashes are recorded in
`acceptance.json`. Execution took 399.89 s and primary replay 165.22 s on the
recorded local environment with numerical thread limits set to one; these are
observed pilot costs, not performance benchmarks. No peak-memory claim is made.

Source-linked SVG/PDF/PNG diagnostics show all joint sampling arms at optimizer
seed 42: median similarity to each backend's own fixed balanced baseline and
maximum held-out patient mean shifts. Self-baselines, local fits and optimizer
controls are separate comparisons and remain in the source tables. The figure
is descriptive, has no inferential intervals, and does not equate similarly
numbered programs between backends. The 300 dpi PNG is an engineering preview.
Private-source status is never upgraded by fitting or projection. Independent
malignancy evidence, broader donor robustness and biological replication remain
open scientific gates.
