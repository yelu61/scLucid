# R/Q execution and module contracts

Date: 2026-11-23. Engineering implementation plan for the active scLucid goal.
Positioning is owned by `SCLUCID_STRATEGIC_IMPLEMENTATION_PLAN.md`; question
meaning is owned by the versioned catalog in `CLAIM_EVIDENCE_MAP.md`.

## Requirements and acceptance

1. **Discoverable capabilities**: one machine-readable 8R + custom / 18Q catalog
   connects questions, exact component APIs, executable adapters, evidence limits
   and unsupported branches. A listed component is not a validated task.
2. **Executable composition**: explicit versioned task declarations form a DAG;
   input/output kinds, parameters, reviews and dependencies are checked before
   execution. Standard R entries and R-custom share the same scheduler. The
   legacy research-v0.1 coupled Q03/Q06 calculation remains compatible.
3. **Feedback**: task outputs return coverage/estimability and limitations to the
   original R question. A revised specification records its parent run, rationale
   and decisions; completed runs stay immutable. No automatic significance-driven
   rerouting, scientific approval, or claim of an answered clinical question.
4. **Data lifecycle**: hash-verified external input references, upstream lineage,
   content-addressed computed tables and directory trees, cache verification, complete/failed run
   records and read-only storage inventory. No full expression-matrix copy merely
   for tracking, no deletion, and no outside-project analysis.
5. **Accurate module functions**: correct the confirmed Geary C formula; provide
   sparse-safe sample-level target coverage retaining missing evidence and offline
   ORA with an explicit background and multiplicity family. Existing tested
   population/score/covariation functions remain the computation owners.
6. **Usability**: public Python imports, CLI catalog/plan/run/inspect commands,
   a runnable synthetic example and maintained API/architecture documentation.

## Implementation ownership and sequence

| Files | Contract and verification |
| --- | --- |
| `research/inputs.py`, `tests/research/test_inputs.py` | Immutable no-copy file registration; changed source or parent blocks reuse; path/integrity tests. |
| `analysis/evidence_tables.py`, focused tests | RNA target coverage and explicit-background ORA; hand-calculated/sparse/missingness regression checks. |
| `tools/spatial/autocorr.py`, focused tests | Standard Geary C statistic; independent reference and sparse behavior. |
| `research/catalog.py`, `adapters.py`, `workflow.py`, `feedback.py`, tests | Versioned capabilities, typed DAG execution, scientific-review declarations, immutable feedback revisions and verified cache invalidation. |
| `research/__init__.py`, `__main__.py`, existing runner dispatch | Convenient imports and CLI, old route preserved; end-to-end tests including failure paths. |
| API docs, inventory, claim map, roadmap, example | Executable scope and remaining scientific/implementation gaps match code. |

Input registration and pure functions can proceed independently. The scheduler
consumes their stable interfaces. Adapter parameter validation never chooses
biological thresholds or imputes design fields; callers declare them.

## Checks

Use `/Users/luye/micromamba/envs/scrna-env/bin/python`, `PYTHONPATH=src`, cache
directories under `/tmp`, and `pytest --no-cov` for scoped checks. Run focused
behavior tests first; then existing research, affected analysis/tumor/spatial
regressions, `scripts/run_test_gates.sh`, the API inventory check and a docs build.
An engineering pass does not change `scientific_validation=NOT_EVALUATED`.
External-method benchmarks and independent clinical/biological validation retain
their existing ownership and acceptance requirements.

## First delivered engineering increment

Implemented the capability catalog, eight adapters for six Q families, typed DAG,
per-task declaration checks, sealed run/revision records, no-copy input registry,
CLI, output reader and synthetic end-to-end example. The original v0.1 route is
retained. Meaningful regressions cover absent/unknown coverage, explicit units,
frozen-definition continuity, duplicate cells, exact floating-point handoff,
failed run lineage, corrupt cache, randomized seed declarations and Q04
non-estimability feedback. Independent review findings were integrated.

Observed verification on 2026-11-23:

- Related research/analysis/spatial/CNV/legacy-example regression: **249 passed**.
- Required lightweight repository gates: **101 passed, 1 skipped**.
- Scoped Black/Ruff, API inventory and `git diff --check`: passed.
- MkDocs built successfully with no warning/error messages; unlisted pages are
  informational navigation notices, not new missing links.
- Synthetic example: initial, exact repeat and explicit review-revision runs;
  repeat reuses all three computation nodes, revision reuses feature/coverage
  nodes and recomputes comparison only. Inputs and old runs remain unchanged.

Local evidence: `validation_outputs/work/research_framework_20261123/`
(`demo_summary.json`, `research_spec.json`, `verification.json`, reports and logs).
These are synthetic engineering results; no external study was rerun and
scientific validation remains `NOT_EVALUATED`.

## Program-chain and directory-artifact increment

The second increment adds six adapters, for fourteen total across eight Q families:
`program_discovery`, `program_freeze`, `program_projection`, `program_features`,
`program_comparison` and `program_annotation`. They execute actual NMF/cNMF,
fixed-basis projection, sample-level comparison and offline ORA functions. The
synthetic runnable entry is `examples/02_key_api/research_programs.py`.

- Directory trees are published atomically and verified against their complete
  file/directory inventory. Existing model/reference directories can be registered
  without copying them. Nested model manifests remain usable after publication.
- Projection, features and comparisons bind the same frozen reference. Independent
  evaluation requires complete discovery roles and disjoint declared patient,
  sample and cell identifiers; this is an eligibility check, not scientific validation.
- Coverage and assay-transfer rules participate in the measurement identity.
  Missing measurements stay missing; estimates, role audits and non-estimability
  return to the original R question. Revisions recompute affected descendants.
- Shared table handoffs retain exact finite float values, index and dtype
  metadata; upstream mutation during a downstream task prevents completion.
- The pySCENIC wrapper now distinguishes TF, motif and ranking-database resources,
  passes argv without a shell, writes genuine Loom and checks aligned AUCell CSV.
  Its command boundary is tested with a mocked executable; an external pySCENIC
  computation and a Q08 scheduler adapter are still unvalidated.

Observed verification on 2026-11-23:

- Related research/program/scoring/tool regressions: **248 passed**, including
  real NMF and cNMF discovery→freeze→projection→comparison, cross-store no-copy
  reference reuse, legacy-role rejection, precise paired-statistic handoff,
  direct-API source-change rejection and pySCENIC command/Loom contracts.
- Required lightweight repository gates: **101 passed, 1 skipped**.
- Scoped Black/Ruff, API inventory and diff checks passed; MkDocs built with no
  warning/error messages. Test warning details are retained in the logs.
- The standalone synthetic example completed baseline, repeat and revision.
  Repeat reused all six nodes; increasing the declared `min_cells` from 5 to 20
  recomputed measurement and comparison only. It retained four non-estimable
  sample-program features and two insufficient-sample comparisons without
  changing the frozen reference. Every output was checked through the public
  reader against the final package source fingerprint.

Local evidence: `validation_outputs/work/research_program_chain_20261123/`
(`demo_summary.json`, `research_spec.json`, `verification.json`, reports and logs).
All data in this demonstration are synthetic; scientific validation remains
`NOT_EVALUATED`.

## Delivered increment: reviewed identities and independent task handoffs (2026-11-30)

This increment implements the following handoffs while preserving the original
coupled Q1 comparison and keeping candidate annotations distinct from manual reviews:

1. `analysis/composition.py` owns standalone Q03 complete counts/CLR tables and
   explicit unit-level comparisons; `research/composition_adapters.py` connects
   them to the scheduler. Verify analytic CLR values, zero rows, fixed universe,
   paired/repeated-unit guards and unchanged legacy joint multiplicity.
2. `analysis/annotation/manual_review.py` owns strict atomic manual identity
   application. `research/identity_adapters.py` connects Q01 reviewed labels and
   Q02's existing three-state manual malignancy review, retaining evidence notes.
   Duplicate, incomplete and invalid decisions must fail before mutation.
3. `research/annotations.py` and the task runtime persist hash-bound cell metadata
   overlays. An optional `annotations` port plus explicit `annotation_columns`
   joins on exact cell identifiers. Existing observation columns cannot change;
   source-H5AD mismatch fails. Downstream tasks consume reviewed columns without
   writing a copy of the expression matrix. Cache lineage includes the overlay.
4. `analysis/de_gene_sets.py` and `research/de_adapters.py` connect Q04 outputs to
   Q07 with explicit contrast, direction, q-column, thresholds and tested universe.
   No selected genes or an ineligible source remain visible status outputs; the
   runtime never relaxes thresholds and ORA does not upgrade source inference.
5. Root integration owns exports, the adapter registry/catalog, feedback, a
   synthetic cross-module example and documentation. Module implementers own
   disjoint files and focused tests; final checks cover the real functions,
   immutable inputs, repeat/revision reuse, repository gates and API/docs builds.

At that increment the registry contained **19 adapters across branches of 10 questions**:
Q01/Q02/Q03/Q04/Q05/Q06/Q07/Q11/Q14/Q15. Independent review identified and
regression tests cover infinite DE values that cannot be serialized, malformed
DE bindings, malformed malignancy/Q06 reviews, nullable metadata comparisons,
and attempts to overwrite existing observation fields. Invalid declarations
return blocked plans; invalid numerical source values fail with a specific
error. Missing estimates remain distinct from invalid values.

Observed verification on 2026-11-30:

- Related research, composition, annotation, DE-selection, scoring and program
  regressions: **492 passed**. Existing joint composition/state and NMF/cNMF
  branches are included; test warnings are retained in the log.
- Required lightweight repository gates: **101 passed, 1 skipped**.
- Scoped Black/Ruff and current public API inventory checks passed.
- The two standalone examples completed baseline, repeat and revision. Identity
  review revisions reused the unaffected Q01 node and recomputed its affected
  descendants; DE selection revisions reused Q04 and recomputed Q07 only.
  The identity example retained uncertain calls and zero-count combinations,
  preserved original files and produced no H5AD copies in the store. A stricter
  prespecified DE effect threshold produced explicit empty-selection feedback.

Evidence: `validation_outputs/work/research_review_handoffs_20261130/verification.json`
and the `final/identity/` and `final/expression/` demonstrations. Earlier sibling
demonstrations precede the final planner fixes; final claims use the `final/`
runs and their package source fingerprints. Scientific validation remains
`NOT_EVALUATED`.

## Candidate evidence and caller contracts (2026-12-01)

This historical increment registered `marker_candidates`, for **20 adapters across
the same 10 Q families**. Q01 now has an offline native evidence-generation
branch, separate from strict manual-review application. It uses explicit
X/layer/raw selection, a versioned local JSON resource, declared thresholds and
the existing AUROC/detection or AUROC/consensus scorer. Winner, all-candidate,
gene, sample and coverage tables preserve missing markers. Candidate outputs
always require review and cannot supply a typed reviewed-annotation port.

The standalone `research_candidates.py` example executes actual native scoring,
an exact repeat and a prespecified resource-version revision. Source declarations,
resource identity, immutable history and all seven output ports remain auditable.
Revising only the resource version changes the computation identity even if
the numerical marker scores are unchanged.

Direct annotation application now validates before writing, defaults incomplete
decisions to Unknown/needs_review, rejects ambiguous IDs and non-boolean status,
and removes obsolete same-key derived fields and consensus records. Stored
review tables reject nested unsupported values and preserve supported nullable
types through actual H5AD serialization. Views are rejected before implicit
matrix copying. Complete manual identity/malignancy review also validates
namespaces, string decisions and derived-column collisions atomically.

Malignancy interpretation retains requested-but-missing evidence as NaN/unresolved,
never silently consumes old obs scores, and records explicit source selection,
per-cell completeness and mandatory review. It checks all requested signature
families, keeps CNV counts separate from marker/signature expression and does not
fall back to an all-cell CNV reference. The workflow preserves AnnData while
recording the returned review table, with no evidence-count promotion. Signature
reduction also preserves one score per cell for dense, CSR and CSC matrices.
Real CNV integration exposed and fixed an existing cell-ID alignment bug:
chromosome scores now receive the current fitted cell index explicitly, including
when reusing an analyzer with different cells. Selected counts retain their
explicit layer semantics through the backend; valid low-UMI counts are not
reclassified as normalized expression. Missing evidence cannot trigger a
low-purity message in either the owning function or the standard-analysis summary.
These are engineering contracts for existing heuristics, not their independent
scientific validation.

Observed verification on 2026-12-01:

- Integrated research/annotation/composition/DE/program/tumor/CNV regressions:
  **885 passed, 2 skipped**. One skip lacks the marker database; the legacy
  full tumor-workflow smoke skips after encountering a scaled/negative annotation
  source. That whole-workflow route is not established by this increment.
- Required lightweight repository gates: **101 passed, 1 skipped**.
- Scoped formatting/lint, the **1179-symbol** public API inventory and documentation
  build passed. The CNV source file retains 12 pre-existing lint findings with
  no new diagnostics; unrelated style was preserved.
- The independent candidate example completed baseline, repeat and explicit
  resource-version revision. Repeat reused the computation; the revision
  recomputed it while retaining identical numerical candidate tables. All
  seven ports per run were read through the public reader and bound to the
  final package source fingerprint. Original sources remain unchanged.

Evidence: `validation_outputs/work/research_candidate_evidence_20261201/verification.json`
and `final_verified/candidates/demo_summary.json`. The earlier `final/` run
precedes a formatting-only change; final-source claims use `final_verified/`.
The AST was verified unchanged and affected caller tests rerun after formatting.
Scientific validation remains `NOT_EVALUATED`.

## Q02 candidates and full-workflow sources (2026-12-01)

The subsequent increment registers `malignancy_candidates`, bringing the
executable surface to **21 adapters across the same 10 Q families**. Its strict
configuration declares expression, CNV and signature sources and provenance;
a versioned local resource supplies tumor-marker context. Seven table/JSON
outputs preserve native source availability and require review, with no typed
cell-annotation output. Generated CNV and signatures are human-only; external
score provenance remains an unverified declaration.

`research_malignancy.py` runs real Q01 reviewed-identity → Q02 evidence on
synthetic data. An exact repeat reuses both nodes. A prespecified marker-resource
revision retains Q01, recomputes Q02 and, when every requested marker is
unmeasured, preserves NaN/unresolved evidence without a false low-purity warning.
The original sources and historical run bytes remain immutable.

The complete tumor workflow now copies its caller configuration and binds
unspecified expression sources to this run's full-gene log1p raw. Its separate
CNV step receives the declared preprocessing counts layer. Explicit source
choices, including None/False, survive recommendations. Automatic CNV reuse
requires a successful producer in this run and does not override explicit
interpretation score/layer/reference choices. Explicit CNV X is validated and
bound without native fallback to another layer, including low-count X.

Standard marker discovery now forwards `de.layer/use_raw`; missing/conflicting
sources fail before Scanpy writes partial results. The flat annotation workflow
uses its configured local marker resource for both scoring and candidate
selection. The real core tumor smoke now exercises default combined annotation
and all core steps, replacing its previous catch-all skip. The former 885/2
result above remains a historical snapshot, not a claim about these new sources.
Saving that complete result exposed a TME producer storing a pandas Series in
`uns`. It now persists the same compartment proportions as a scalar mapping,
while direct profiler accessors retain Series. Regression checks cover native
and safe H5AD writing, reloading, unknown compartments and the complete core
workflow result.

Observed verification for this final-source increment:

- Integrated research, annotation, DE, program, tumor and persistence regressions:
  **1040 passed, 1 skipped**. The remaining skip lacks its marker database;
  the complete tumor core workflow now runs and reloads its H5AD result.
- Required repository gates: **101 passed, 1 skipped** (small cell-cycle fixture).
- Scoped Black/Ruff checks, the **1179-symbol** API inventory and documentation
  build passed. Whole-file formatting outside changed regions remains outside
  this increment; the TME test retains one verified pre-existing unused import.
- Independent Q01 → Q02 baseline, repeat and resource revision: **30 outputs**
  publicly reread, input references rehashed and all three runs bound to final
  package source digest `7e45d7d78c228dd011b4a8ae42d4585432cda3e8885b721e98519b55e7ca5ecf`.
  Repeat reuses both nodes; revision reuses identity and recomputes malignancy.
  The 120 complete baseline cells become 120 unresolved cells when all requested
  tumor-context markers are unmeasured, with no false low-purity warning.

Evidence: `validation_outputs/work/research_malignancy_workflow_20261201/verification.json`
and `final/malignancy/demo_summary.json`. These are synthetic engineering checks;
scientific validation remains `NOT_EVALUATED`. Recommendations' source-preservation
rules are tested separately; the core workflow fixture disables recommendation
computation and does not execute optional therapy/external reference backends.

## Q12 section-aware organization and selective reads (2026-12-01)

The next increment registers `spatial_organization`: **22 adapters across
11 Q families**. The Q12 function estimates prespecified obs-feature organization
within each sample/section coordinate frame, retaining the independent-unit
hierarchy. It outputs complete section-by-feature statistics, geometry edges,
section coverage, unit support counts and a design audit. Unit rows are
descriptive; no section P-value combination or patient contrast is inferred.

The focused reasoning contract (`ReasoningBrief 0.2-draft`) is:

- Question/estimand: within a declared coordinate frame, is a fixed numeric
  feature organized relative to the declared binary geometry graph?
- Evidence: within-section Moran/Geary statistic, random-label Monte Carlo test,
  finite-test BH family, feature coverage, geometry and independent-unit support.
- Assumptions: registered coordinates, prespecified meaningful features and
  exchangeability across retained observations within each section, including
  disconnected components and isolates. These are declarations, not verified facts.
- Alternatives/sensitivity: sampling, tissue geometry, compartment composition
  and technical gradients can create patterns. Prespecified graph and missingness
  choices must remain visible, including when they eliminate all testable edges.
- Claim boundary: exploratory within-section organization; no independent
  patient effect, discovered niche, physical contact, communication or mechanism.

Native autocorrelation now validates aligned finite vectors and valid weights,
uses the appropriate fixed null center for two-sided tests, implements both
Moran and Geary random permutations with `(b+1)/(B+1)`, and records requested
versus actual permutation counts. Constant, missing, invalid and zero-edge cases
cannot yield false significant P values. Automatic graph creation respects the
configured coordinate key and leaves the caller unchanged. The high-level
function handles permitted NaNs via an induced subgraph, without rebuilding
neighbors or dropping isolated nodes opportunistically. The adjacent SVG API
now honors its spatial key and explicitly refuses its unimplemented method names.
Method sources are linked in [Tools API](../api/tools.md).

Both research generations now selectively deserialize obs metadata; Q12 adds
only its requested obsm coordinates. X, layers, raw and unrelated embeddings are
not loaded, though the full input file is hashed. Selectors cannot traverse HDF5
paths. Selected metadata must be embedded in the hashed file: soft/external
links, virtual datasets and external raw storage are rejected before execution.
Unused payloads are not dereferenced. The scheduler records declared adapter
data access and backend versions, including scikit-learn/h5py for this route.

Final-source verification:

- Integrated research, analysis, tumor and spatial regressions: **1229 passed,
  1 skipped** (unavailable marker resource). Required repository gates:
  **101 passed, 1 skipped** (small cell-cycle fixture).
- Seventeen complete files and the modified config region passed formatting;
  scoped lint passed with two independently confirmed pre-existing diagnostics
  retained in spatial config/imports. The **1180-symbol** API inventory,
  documentation build and whitespace checks passed.
- The standalone spatial example ran 192 observations, 12 coordinate frames,
  six samples and three units. Baseline produced 288 within-section edges and
  24 finite tests from the 48 declared section-by-feature rows. An exact repeat
  reused its node; the prespecified smaller-radius revision recomputed it,
  retained all 48 non-estimable rows and produced no edges or finite P values.
- All **15 outputs** across three runs were publicly reread and input references
  rehashed against source digest
  `d6f2e79c5624e8ed03c873a2701d6e22f88c087fe518b27c8c5ba4de8de412f3`.
  Original inputs and baseline history remained byte-identical; no H5AD was
  copied into the store. Independent review also reproduced the metadata escape
  and external-storage cases before repair and confirmed rejection afterward.

Evidence: `validation_outputs/work/research_spatial_workflow_20261201/verification.json`
and `final/spatial/demo_summary.json`. Engineering execution remains distinct
from scientific validation (`NOT_EVALUATED`); seven Q families and additional
within-family branches still lack complete scheduling contracts.

## Q17 patient-level outcome association (2026-12-01)

This increment registers three Q17 adapters, bringing execution to **25 adapters
across 12 Q families**. It connects declared Q06 measurements to a single
index sample per independent patient, then to covariate-adjusted outcome
association. It does not evaluate a predictor or clinical utility.

- `analysis.prepare_outcome_cohort` owns exact unit alignment, explicit index
  sample selection, population/feature mapping and retained missingness.
  It emits `cohort`, `selection`, `coverage` and `audit`; no implicit averaging,
  best-sample selection or substitution of a later visit is allowed.
- `analysis.analyze_outcomes` owns one prespecified feature per adjusted model:
  OLS with HC3 normal-Wald inference, binary logistic regression, or baseline
  right-censored Cox proportional hazards. Explicit categorical levels,
  reference coding, feature increments, timing declarations, support thresholds
  and a fixed multiplicity family are required. Rank deficiency, separation,
  monotone likelihood and numerical failure retain non-estimable rows.
- The research adapters own typed ports and source binding. Program feature
  values, coverage and actual frozen measurement metadata must come from the
  same producer; development evidence cannot be relabeled independent.
  Outcome analysis consumes the cohort and audit of one preparation task.
- Native implementations and independent numerical oracles are developed in
  separate owned files; root integration owns exports, adapter/planner checks,
  catalog and documentation. A synthetic Q06→Q17 example exercises reuse and
  a declared revision while preserving input bytes and sealed history.

The model contract includes a fixed complete feature family, explicit missingness
and normal-Wald intervals. Binary separation and Cox monotone likelihood are
checked before fitting; event-risk-set rank and numerical convergence are
separate checks. Independent OLS/HC3, logistic and Cox partial-likelihood oracles
cover numeric results. A second review exposed translation-dependent Cox SEs and
OLS/Logit false failures; centered computation and regression oracles repair that
behavior without changing the reported measurement units.

The scheduler restores table attrs from verified parent task metadata, requires
program values/coverage/measurement to share one producer, and pairs model cohort
and audit ports. The planner checks selected clinical outcome/covariate columns
and index definitions before execution. Model-specific exclusions also reach R
feedback. Direct program cohort calls also reject contradictory discovery/query
patient sets and truncated or inconsistent source coverage; runtime identity
checks do not replace native consistency checks.
The synthetic example has 48 units, 96 source visits and 41 complete
cases for its signal, while retaining constant, missing and separated features.

Final evidence is recorded under
`validation_outputs/work/research_outcomes_workflow_20261201/verification.json`.
The record owns final source identity, test counts and public artifact verification.
All timing, source and design declarations remain caller-supplied;
scientific validation stays `NOT_EVALUATED`.

Observed final verification:

- Q17 native/cohort/adapter/example checks: **162 passed**. Integrated research,
  analysis, tumor and spatial regression: **1624 passed, 4 skipped**. Skips are
  the unavailable marker database, optional louvain/hdbscan packages and missing
  phylogeny metadata in a synthetic fixture.
- Repository gates: **101 passed, 1 skipped** (small cell-cycle fixture).
  Scoped Black/Ruff, whitespace, **1182-symbol** API inventory and strict docs
  build passed.
- **83 outputs across five runs** were publicly reread against final source
  digest `0ae776cf7998677e260bcbff721680bd436a6c0c743b71efc1de5da404a84379`.
  Exact repeats reuse results; the prespecified increment revision reuses the
  measurement/cohort nodes and recomputes only the three outcome nodes.
  Original inputs and sealed history remain unchanged. Q17 adds no H5AD copies;
  the owning NMF discovery function retains its declared selected training-count
  artifact, separately recorded in verification.

## Native-function contract repairs (2026-12-01, verified increment)

The preceding Q17 increment made concrete progress. The next audit covers the
six unscheduled families and the accuracy of existing owning functions before
registering new task wrappers. Current scheduler support remains 25 adapters /
12 Q families until an additional analysis branch is actually implemented.

The initial read-only audit found the following gaps (the concrete native
failures are repaired below; backend and scheduler gaps remain):

- Q08: no pySCENIC/arboreto/ctxcore CLI/backend in the current Python environment;
  existing tests verify wrapper/Loom contracts only.
- Q09: installed R Monocle3 1.4.27 can load, but the repository's pyMonocle3 is an
  independent Python MST/Dijkstra prototype. Its metadata alignment, neighbor
  selection, unreachable-cell handling and advertised permutation execution
  require correction before any scheduler integration.
- Q10: four-leaf neighbor joining fails, requested missing variant input falls
  back to expression, and pooled clonal-sweep frequency can change purely through
  patient sampling imbalance. Patient-local clone namespaces and explicit time
  coverage must remain separate from actual evolutionary claims.
- Q13: the CellPhoneDB backend is absent; R CellChat can load but has no execution
  bridge. The legacy wrapper can read old/absent outputs and silently truncate a
  batch. Native pooled LR expression scores need empty-result/resource coverage
  handling and an explicit pooled, descriptive boundary.
- Q16 has no applicable perturbation model. Signature scores and cell-level
  training predictions are not a replacement.
- Q18 requires a separate frozen-model evaluation contract, not Q17 statistics.
  A proposed first branch applies a declared frozen logistic predictor and
  evaluates patient-level fixed binary probabilities with actual development-role
  disjointness, fixed thresholds/bins, calibration and paired iid-patient bootstrap.
  Outcome-stratified bootstrap changes prevalence-dependent uncertainty; no
  prediction model, threshold or recalibration may be fitted during evaluation.

The owning modules now repair the demonstrated Q09/Q10/Q13 failures:

- Q09 aligns metadata by actual expression IDs, owns nested metadata through
  construction/copy/export, preserves sparse data and records graph identities.
  Non-self kNN/MST forests retain zero-length edges and singleton/disconnected
  coverage. Explicit roots produce exact graph distances and unreachable NA.
  Unsupported fitting options fail; real seeded Moran permutations and BH are
  checked against independent numeric oracles. This remains an MST prototype,
  not an implementation of R Monocle3 principal-graph fitting.
- Q10 corrects active-matrix indexing in NJ and UPGMA, verified with additive-tree
  and ultrametric distance oracles. Requested variant sources fail if missing;
  old builder outputs survive failures. `detect_clonal_sweep` requires an
  independent-unit key and returns unit-local clone/time coverage, retaining
  absent visits as missing and observed zero clones as zero. Its complete-schedule
  endpoint rule is descriptive; neither tree nor frequency output verifies lineage.
- Q13 native LR scoring keeps missing-resource records and schema-bearing empty
  results, with pooled-cell aggregation explicitly distinguished from patient
  support. CellPhoneDB uses fresh child run directories, explicit expression and
  local database declarations, four-table schema/identity checks, resource and
  output hashes, atomic result attachment and complete batch/group status entries.
  The protocol was checked against v3.1.0 producer source. Actual subprocess tests
  run a local protocol fixture, not the unavailable CellPhoneDB backend.

Independent review found a pandas nested-object sharing defect in the first
Q09 revision. The metadata ownership fix passed the original independent probe
and 16 RED-to-GREEN isolation cases before final verification. Existing synthetic
callers now declare roots. Compatibility changes are documented in the tools and
tumor API pages; no new adapters were registered.

Final evidence is in
`validation_outputs/work/native_function_contracts_20261201/verification.json`,
bound to source digest
`a607adb03a853b3e812fd50d0a034e6a10d3ceb56c0db2dd6bde0a30eff906f2`:

- Native scoped checks: **192 passed, 1 skipped**. Integrated research, analysis,
  tumor, spatial and affected tool checks: **1816 passed, 5 skipped**. The skips
  cover the missing marker database, optional louvain in two suites, optional
  hdbscan and an older phylogeny fixture lacking metadata. New numeric phylogeny
  regressions execute rather than relying on that skipped fixture.
- Repository gates: **101 passed, 1 skipped** (small cell-cycle fixture).
  Scoped Black/Ruff, whitespace, **1182-symbol** inventory and strict MkDocs passed.
- A current-source R/Q demo completed three runs and publicly reread all **15
  outputs**. Exact repetition reuses every node; a prespecified feedback revision
  reuses features/coverage and recomputes the comparison. Registered input hashes
  and history after public rereading are unchanged; the demo store has no H5AD
  copies. This rechecks the two cross-module layers without claiming that the
  repaired native functions already have adapters.

Actual external backend execution, new adapters and independent scientific
validation remain separate acceptance steps. Scientific status stays
`NOT_EVALUATED`; the overall goal remains active.

## Real trajectory backends and method comparison (2026-12-01, verified increment)

This increment follows the user's requirement that function backends be
chosen for adoption, suitability and demonstrated accuracy, with multi-method
competition and benchmarks at critical stages. Popularity is a candidate-screening
criterion, not a validation result. Existing benchmark scripts are being audited
before their historical labels are reused.

Current implementation plan and observable acceptance:

1. Provide owning `tools.trajectory` functions for actual R Monocle3 and Slingshot,
   alongside the separate Python MST prototype. Explicit sources, IDs, roots,
   populations and method settings must survive language boundaries. No silent
   root/cluster fallback, unreachable imputation, lineage averaging or backend
   substitution. Retain full native models, warnings, NA and method-specific
   output semantics. Real synthetic R execution and saved-model readback are
   required; process mocks alone are insufficient.
2. Add a shared native-run runtime with content-based R/package/DLL identity,
   input/script/output hashes, fresh owned directories and public verified
   readers. Include packaged R scripts in the research source fingerprint.
   Scheduler environment probes are static declarations in the catalog and
   dynamic identities only when running; identity changes invalidate affected
   task/dependency caches, while unavailable/drifting backends cannot reuse an
   old result or publish a new successful artifact.
3. Register typed Q09 adapters only after the native interfaces execute. Run
   explicit review revisions, repeat reuse, backend/source-change rejection and
   public result rereading. Preserve original data, model provenance and all
   alternatives. No automatic scientific approval or preferred-method promotion.
4. Establish a first traceable comparison using common registered inputs and
   declared method-specific priors. Separate agreement/coverage from accuracy
   against independently stored synthetic reference order. Null, branching,
   disconnected and degenerate cases are separate evidence, including failures.
   A single favorable toy example or historical method ranking cannot choose a
   default backend. Broader held-out dataset/patient benchmarks remain required
   before any superiority or general accuracy claim.

Real probes already show why these contracts matter: Monocle3 root cells map
through principal points to effective anchor cells; Slingshot can silently ignore
an absent starting cluster and uses supplied cluster labels positionally. A null
Slingshot cloud still produces curves. These observations are method-boundary
evidence, not biological validation. Their scripts and native outputs are retained
under `validation_outputs/work/research_trajectory_workflow_20261201/`.

The two owning backends and typed adapters are implemented: **27 adapters across
13 Q families**. Source-bound final verification is recorded in
`validation_outputs/work/research_trajectory_workflow_20261201/verification.json`,
with source digest
`eadbdc59e5d93048ea21b452df83e1327ce9b660690a8d67228a22d1db9b23a0`.

- Integrated regression: **1961 passed, 7 skipped**. Two opt-in real Monocle3
  tests were then explicitly enabled and both passed (native archive/index
  relocation and disconnected/unreachable coverage). The other five skips are
  the unavailable marker database, optional louvain in two suites, optional
  hdbscan and the older phylogeny fixture. Real Slingshot tests execute in the
  integrated suite. Repository gates: **101 passed, 1 skipped**.
- Scoped Black/Ruff, whitespace, **1196-symbol** public API inventory and strict
  MkDocs passed. A wheel was built without installing dependencies; all three
  packaged R scripts matched source hashes, and extracted-package public imports
  worked outside the checkout.
- The final frozen signal/null example completed **8 research runs**, representing
  2 actual Monocle3 fits and 4 actual Slingshot fits. Public readers verified
  **126 output ports and 14 native models**, exact source identity, frozen input
  hashes and unchanged historical outputs. Repeat runs reuse all nodes; the
  prespecified `maxit=25` revision reuses Monocle3 and recomputes only Slingshot.
- Both methods define pseudotime for 192/192 cells in the null fixture as well
  as the signal fixture. Null accuracy is NA because no true order exists.
  Signal order correlations are cell-descriptive, under a Monocle3-derived
  representation and different native root constraints. They do not select a
  winner. Branching, unreachable and failure behavior has separate native tests;
  this two-fixture example does not cover the full predeclared benchmark panel.
- Independent review found and fixed Slingshot numerical-ID collisions
  (`1`/`1.0` and signed zero), which could otherwise reassign patient metadata.
  The shared runtime rejects changed staged parameters, log symlinks and special
  files, and includes the R runtime library tree in its content identity.
- Safe failed task workspaces now move to sealed run diagnostics before temporary
  cleanup. A final-source real R `stop()` probe verified original stdout/stderr,
  exit code, intact prior nodes/inputs, moved-store reading and rejection of
  changed logs or added directories. Rejected symlink/FIFO trees are not copied
  or read; the original exception chain still remains in the sealed run.
- The existing DE all-null benchmark now distinguishes raw-p type-I error, BH
  rejection fraction and across-replicate FDR. **30** focused checks pass. Its
  separate 100-replicate/50,000-test execution retains simulation uncertainty,
  failures and NA; no scientific acceptance is inferred from closeness to alpha.
  Results are in `validation_outputs/work/de_null_benchmark_repair_20261201_v1/`.

The [method competition contract](METHOD_COMPETITION_AND_BENCHMARK.md) records
candidate adoption/maintenance evidence, independent-data roles, frozen metrics
and complete failure denominators. A general multi-method competition API,
simple baselines, broader held-out topology/dataset panels and independent
scientific validation remain unfinished. All results remain `NOT_EVALUATED`.

## Remaining goal work, in dependency order

1. Extend candidate evidence only after its owning functions have complete
   source/design contracts. Bounded Q01 and Q02 native routes are implemented.
   These repairs do not validate every
   legacy identity, malignancy-scoring or classification heuristic. Keep
   supplied reviews distinct from independent validation.
   The core tumor-workflow source handoff now executes on a synthetic fixture;
   optional therapy/reference backends and project-specific input configurations
   still require their own execution and scientific evaluation.
2. Validate external tool execution before scheduling it. The pySCENIC wrapper's
   resource/IO contract is repaired, but backend execution is not established;
   legacy CNV signature reference matching has a placeholder result;
   `tumor.analyze_tumor_progression` is root-distance geometry, not progression.
   Existing tool/component availability must not be reported as complete Q08,
   Q10 or Q13 support. Q09 now has bounded real-backend adapters; complete
   trajectory inference/validation and benchmark coverage remain separate.
3. Define and implement missing measured-clone and held-out prediction branches
   against explicit data/design contracts. Q17 now supports prespecified baseline
   associations; repeated/time-varying designs and independent clinical evaluation
   remain separate contracts. Q16 has no
   applicable perturbation model; a signature score is not an implementation.
   Q12 now has a bounded within-section branch; patient-level spatial contrasts,
   population neighborhoods and niche discovery still need distinct contracts.
4. Evaluate supported routes in separately authorized real projects, then run
   independent scientific validation under the existing locked protocols.

This is a verified framework increment, not completion of every 18-Q method
branch. The user's overall framework/function-completeness goal remains active.

## Reusable numeric method competition (2026-12-02)

The two cross-module layers now expose `plan_method_competition`,
`run_method_candidates`, `read_method_competition`, `evaluate_method_candidates`
and `read_method_evaluation`, with a separate pure `evaluate_numeric_candidates`
helper. The [exact implementation contract](METHOD_COMPETITION_IMPLEMENTATION.md)
and [API reference](../api/research.md) define the bounded numeric schema.
This adds orchestration/evaluation around existing functions, leaving the count
at 27 adapters and 13 Q families.

The driver freezes all candidate declarations, input ancestry, reference bytes
and implementation identities before fitting. Each candidate gets its own
research run in the common store. Ordinary failure is sealed and the next
candidate proceeds; source/input/reference drift invalidates the competition.
The v0.2 runner's new `return_failed=True` is opt-in; default failure behavior and
the legacy v0.1 route are preserved. Candidate metadata must state implementation,
adoption and maintenance evidence, representation/supervision and known training
units. These declarations do not prove popularity or absence of undisclosed
training exposure. Known overlap and registered reference-byte leakage block
declared independent evaluation.

The evaluator reads frozen artifacts only and retains every native component and
unit denominator. Signed Spearman, MAE and RMSE have explicit minimum paired
coverage; failed support is NA. Different quantity/scale/unit forbids error
metrics. It makes no orientation correction, fitted rescaling or winner choice.
Independent review exposed and regression tests now protect exact mixed
integer/float arithmetic, dtype-preserving concatenation, nullable integer table
readback and subnormal numeric boundaries. Completed evaluations are published
only after staging, receipt verification and a final identity recheck; a write
failure can be retried without modifying a completed history.

The public example `examples/02_key_api/research_method_competition.py` compares
two fixed-score coverage policies on eight synthetic units. A deliberate runtime
failure precedes the strict policy; an inapplicable candidate remains in the
ledger. Exact repeat and a predeclared metric-only revision reuse successful
analysis nodes, while each new competition explicitly attempts the failed
candidate once. This is a policy/infrastructure demonstration, not independent
accuracy evidence for different tools.

Current verification belongs under
`validation_outputs/work/method_competition_workflow_20261202/verification.json`.
At source digest
`a8d3d410ecf9207dc6609a820072d6c7ac05e5d59a5c838102c1a3107f77c49f`,
757 related regressions and 101 repository-gate checks passed (one gate skip).
The public example completed three competitions/nine runs/three evaluations,
including three deliberate failures, and preserved 75 history files. Current
readers verified the historical 126 trajectory ports and 14 native models
without a new R fit. Formatting, API inventory and strict docs passed.
The 2026-12-01 trajectory/DE evidence and source digest above remain historical;
current reader compatibility does not relabel those fits as new execution.
Scientific status remains `NOT_EVALUATED`. Categorical/topology/survival endpoints,
multi-dataset accuracy benchmarks, missing Q branches and external validation
remain open under the original framework goal.

## Q13 LIANA sample-level candidate execution (2026-12-02)

Read-only audit found installed LIANA 1.7.1 and usable local resources, while
pySCENIC/CellPhoneDB CLIs are absent. The Python `pyCellChat` prototype is not an
R CellChat bridge and its placeholder permutation values cannot support this
task. Q13 therefore proceeds through explicitly named LIANA implementations of
CellPhoneDB and Connectome. This choice is based on executable local evidence
and the method/resource separation in the
[original comparison](https://www.nature.com/articles/s41467-022-30755-0) and
[LIANA+ study](https://www.nature.com/articles/s41556-024-01469-w), not a popularity
or accuracy ranking. Actual package versions and source bytes bind execution.

### Contract and ownership

Owning function (tool implementer): `tools/liana.py`, with
`tests/tools/test_liana_contract.py`:

```python
run_liana_sample_interactions(
    adata, resource, samples, *, method, sample_key, unit_key, groupby,
    layer, populations, pairs, expr_prop, min_cells, n_permutations,
    random_state, expression_provenance, resource_provenance,
)
```

- One method per call: `cellphonedb` or `connectome`; names explicitly mean
  implementations in the installed LIANA package, not original external CLIs.
- `resource`: exactly `ligand,receptor`, unique nonempty string pairs. Underscores
  delimit complex subunits; empty/repeated subunits are invalid. No resource
  download/default is selected. Both methods see the same complete resource.
- `samples`: exactly `sample_id,unit_id,status`; unique nonempty sample IDs,
  one unit per sample; status `observed` or `missing`. Observed zero-cell samples
  remain `empty_sample`; missing samples must have no cells. Multiple specimens
  from one unit remain separate. No patient/visit pooling.
- H5AD has unique string cell/gene IDs and complete string sample/unit/group
  metadata, agreeing with the roster. Every group belongs to explicit unique
  `populations`. `pairs` is a nonempty list of unique `{source,target}` objects
  from that population universe, including self-pairs only when declared.
- `layer` is explicitly None (X) or a named layer. Selected expression must be
  finite nonnegative real values. No raw/layer fallback or implicit normalization.
  `expression_provenance` has exactly `definition,normalization,scale,species,
  gene_namespace`, all nonempty strings, with `scale=log1p`. This is a declared
  measurement contract, not proof of original preprocessing.
- `resource_provenance` has exactly `resource_id,version,source,species,
  gene_namespace`; all nonempty strings and species/namespace match expression.
- `expr_prop` is a finite number in [0,1]; `min_cells` integer >=2;
  `random_state` a nonnegative integer. CellPhoneDB requires positive
  `n_permutations`; Connectome requires zero because it has no permutation P.

Execute separately on private sample copies with `use_raw=False`,
`spatial_key=None`, `inplace=False`, `n_jobs=1` and `return_all_lrs=False`.
Never use LIANA `by_sample`, which mutates the caller in the installed version.
Canonicalize private sparse storage (sum duplicates/eliminate explicit zeros)
before handing it to LIANA; retain the full measured gene universe for its
preprocessing. Audit the backend's float32 conversion. At least two eligible
groups are required; otherwise return `insufficient_groups`, not specificity.
All observed groups passing min_cells enter the native background even when
only a subset of population pairs is requested. Set native `groupby_pairs=None`:
the installed backend otherwise filters background groups to the selected pair
union. Preserve all genuine native pairs and join only requested pairs into the
complete public ledger.

Native 1.7.1 probing found `return_all_lrs=True` can reassemble below-threshold
complexes incorrectly and fills excluded rows with worst scores. The adapter
must therefore construct its own full sample×declared pair×resource ledger,
then join only genuinely returned native eligible results. Preserve resource
subunit coverage, group counts, expression fractions and reasons. Missing genes,
zero/unavailable groups and low expression produce NA, never imputed scores.
Unexpected duplicate/unknown native identities fail rather than being selected.

Outputs: `table`, `native`, `samples`, `units`, `resource`, `audit`.
`table` has stable `observation_id` (hash of sample/source/target/ligand/receptor),
`sample_id,unit_id,source,target,ligand,receptor,method,score,eligible,status,reason`
plus original native magnitude/specificity fields and explicit coverage columns.
CellPhoneDB's `score=lr_means`; Connectome's `score=expr_prod`. Preserve the native
`cellphone_pvals` or `scaled_weight` separately; do not mix their semantics.
`native` retains all actually returned rows; `samples` retains the roster and
execution status; `units` reports evaluable samples per unit and candidate key,
not pooled P-values or replicated patient counts; `resource` records every
declared LR and subunit availability. `audit` records source/parameter/backend
identities, full denominators and warnings. Unknown native omissions are
`backend_not_returned`; ordinary backend exceptions preserve a failed task.

The implementation includes the Q13 adapter, catalog/exports, documentation,
source-bound verification and a runnable synthetic example, with independent
bounded scientific/numeric code review. The scheduler takes typed `h5ad/table/table`
inputs, fingerprints the LIANA backend, preserves all six outputs and returns
coverage/method failures to R. No patient-level contrast or communication truth
is inferred from expression, permutation P, spatial coordinates or agreement.

### Acceptance evidence

First demonstrate meaningful failures, then implement tests for source selection,
input immutability, exact sample/unit mapping, planned missing/empty samples,
complex minimum-subunit oracle, explicit sparse zeros, below-threshold NA,
full zero/missing group denominators, and genuine outputs of both installed
methods. Numerical parity with LIANA validates extraction; independent mean/
product formulas validate magnitude arithmetic, neither establishes communication.
Run the public R/Q workflow, unchanged repeat, a prespecified resource/coverage
revision, all-port history checks and a two-method frozen numeric comparison
with unavailable biological truth. Evaluation must retain the complete roster,
return NA rather than synthetic accuracy, and perform no refit. Save probe and
final evidence separately under `validation_outputs/work/liana_q13_workflow_20261202/`.
Complete focused regressions, repository gates, API inventory and strict docs.

### Implemented behavior and verification checkpoint

The owning function and `liana_interactions` adapter are implemented, bringing
execution coverage to **28 bounded adapters across 14 Q families**. The
competition driver additionally freezes every external task backend before the
first candidate fit, checks it around execution and matches the returned run's
recorded identity. Initial unavailability blocks only that candidate; a changed
identity invalidates the comparison. Failed runs may retain a consistent subset
of initial probes. History readers use sealed records, including preexisting
histories without a backend-prefreeze field, and never probe current tools.
The direct LIANA audit now fingerprints the aligned sample/unit/group metadata
as well as expression and cell/gene IDs, so relabeling cannot share its audit.

The final source digest is
`ee06949786109ef16bb121e8cf396ac130576a8776ad858b19d09ce086ad9806`.
Current evidence lives in
`validation_outputs/work/liana_q13_workflow_20261202/verification.json`, with
`verify_final.py`, logs, the public example's immutable store and separate native
probe. Earlier competition and trajectory digests remain historical.

- **814 scoped regressions passed**, zero skipped, including 44 owning LIANA
  cases, the real Q13 workflow/example, six backend-freeze regressions and the
  existing research, numeric evaluation and related owning-function contracts.
- Repository gates: **101 passed, one skip**; the skip is retained in the gate
  log. No independent scientific acceptance follows from this engineering check.
- The real example completed three competitions, six research runs and three
  evaluations. Each run exposes six output ports. Two candidates share 60
  reference observations across six specimens and five independent units;
  every accuracy metric remains `reference_unavailable`/NA.
- Unchanged repeat reused both candidates. The prespecified CellPhoneDB
  `min_cells=3→5` revision recomputed that candidate and reused Connectome.
  Exact repeated evaluation reused its frozen output without refitting.
- Current public readers retain all task/evaluation outputs and validate old
  numeric-competition history without refit or rewriting its prior source identity.
  Original inputs and history remain unchanged; no H5AD copy enters the store.
- Source-bound checks include independent mean/minimum-subunit/product arithmetic,
  installed native permutations, strict docs, formatting and the **1,203-symbol**
  API inventory. No packages were installed and no external research dataset ran.

The implemented Q13 branch produces sample-local expression candidates. It does
not establish patient-level interaction differences, calibrated communication
accuracy, original-CLI equivalence or a method-popularity ranking. Q08/Q10/Q16/Q18,
additional within-family branches and independent multi-dataset evaluation remain
open under the original framework goal; `scientific_validation=NOT_EVALUATED`.

## Q10 measured clone/state handoff (2026-12-02)

The existing distance-tree and clone-frequency components do not implement the
catalog question about measured clones and states. This increment adds a
metadata-only two-stage path: fixed measured clone assignments and reviewed
categorical states → complete sample-local summaries → explicitly declared
within-unit sample contrasts. It does not infer clones, reconstruct ancestry,
pool specimens or produce cell-level P values. RNA-CNV proxy labels must remain
in their existing separate component path. CoSpar/Cassiopeia are not installed
locally; a tree/transition backend would answer a different estimation task.

### Exact public interfaces and ownership

The owning module is `src/scLucid/tumor/clone_states.py`, with regression tests
in `tests/tumor/test_clone_states.py`. Two public functions are exported from
`scLucid.tumor`:

```python
summarize_clone_states(
    adata, samples, clone_inventory, *, sample_key, unit_key,
    clone_key, clone_status_key, clone_evidence_key,
    state_key, state_status_key, state_evidence_key,
    states, min_clone_cells, min_joint_cells,
    clone_provenance, state_provenance,
)
compare_clone_states(
    table, samples, audit, *, contrasts, contrast_provenance,
)
```

All keywords are explicit. The root owns `research/clone_adapters.py`, registration,
catalog, public exports, workflow binding checks, adapter tests and maintained
docs. A separate example owner implements `examples/02_key_api/research_clones.py`
and `tests/research/test_clones_example.py`. A read-only reviewer evaluates
source binding, identities, missingness and scientific boundaries before final
verification. No existing temporal/tree function is rewritten in this increment.

### Summary inputs

- AnnData is read only for obs. Cell IDs and obs columns must be unique nonempty
  strings; the eight selected metadata column names must be distinct. Sample/unit
  fields must be complete strings and agree exactly with the sample roster.
- Clone/state status columns contain exactly `accepted` or `uncertain`.
  Evidence fields require nonempty strings for every cell. Accepted clone/state
  labels must be nonempty strings in the declared unit-local clone inventory or
  fixed state universe. Uncertain labels may retain their supplied nonempty string
  or be null; they are preserved in the cell audit and excluded from accepted-label
  counts. Unknown assignments are not an extra biological clone/state, and never
  disappear from the total captured-cell denominator.
- `samples` has exactly `sample_id,unit_id,visit_id,status`, unique sample IDs and
  complete strings. Status is `observed` or `missing`. Missing samples contain no
  cells; observed zero-cell samples remain empty. Multiple samples per unit/visit
  are allowed and remain separate. Visit IDs are labels, not inferred time/order.
  Every cell sample is listed; the full roster may include unobserved units.
- `clone_inventory` has exactly `unit_id,clone_id`, unique string pairs. Each
  roster unit has at least one declared clone and no extra units occur. The same
  clone ID in different units denotes different clones. Declared but unobserved
  clones are retained for every sample of that unit.
- `states` is a nonempty unique list of nonempty strings, including unobserved
  states. `min_clone_cells` is an integer >=1 applied to jointly accepted
  clone/state cells within a clone; `min_joint_cells` is an integer >=2 for the
  sample association summary. Booleans are not integers for these parameters.
- `clone_provenance` has exactly `definition,method,version,source,evidence_type,
  namespace,cross_sample_identity`. `namespace` must be `unit_local`;
  `cross_sample_identity` explicitly declares the measured mapping by which one
  clone ID in that unit denotes the same clone across samples. Matching names
  alone does not independently verify this mapping.
  All fields are nonempty strings; `evidence_type` is `dna_genotype`,
  `mitochondrial_variant`, `lineage_barcode` or `vdj_clonotype`. These are declared
  measurement sources, not independently verified clone accuracy. `rna_cnv_proxy`
  and unspecified inferred labels are refused by this measured-clone interface.
- `state_provenance` has exactly `definition,method,version,source,origin` with
  nonempty strings; `origin` is `external_fixed`, `frozen_discovery` or
  `same_data_derived`. Same-data states remain descriptive and cannot be relabeled
  independent validation. These provenance objects are scientific parameters and
  therefore participate in task identity; plain review prose alone is insufficient.

### Summary outputs and arithmetic

Outputs are exactly `table`, `samples`, `association`, `cells`, `clones`, `audit`.

- `table` retains the complete sample × unit-local clone × declared state grid.
  Required IDs: `sample_id,unit_id,visit_id,clone_id,state_id`. Required counts:
  `n_cells`, `n_clone_accepted`, `n_state_accepted`, `n_joint_accepted` (sample-wide),
  `n_clone_cells`, `n_clone_joint_cells`, `n_clone_unknown_state`, `n_clone_state`.
  The first four denominator columns are repeated for transparent joins.
  `assigned_clone_fraction=n_clone_cells/n_cells` uses all captured cells;
  `clone_fraction_among_assigned=n_clone_cells/n_clone_accepted` is separately named.
  `state_given_clone=n_clone_state/n_clone_joint_cells` requires at least
  `min_clone_cells` jointly accepted cells; no pseudocounts. Raw counts remain
  visible below thresholds. `eligible` applies to the conditional distribution.
  Separate `abundance_eligible` marks whether the assigned clone fraction is
  defined; a zero observed clone count can have an evaluable abundance while its
  state distribution is unavailable. `status/reason` distinguish `measured`, `missing_sample`, `empty_sample`,
  `no_clone_calls`, `clone_not_observed`, `no_state_calls` and
  `insufficient_clone_cells`. Missing samples use nullable missing counts;
  empty observed samples have zero counts and NA proportions. Observed absent
  clones have zero assigned fractions only if the sample has accepted clone calls;
  their conditional state distribution is NA. With no accepted clone calls, both
  clone fractions are NA, rather than interpreting total uncertainty as absence.
- `samples` preserves every input row and all four sample denominators plus
  `n_clone_uncertain,n_state_uncertain,n_both_uncertain`. Original roster status is
  retained as `sample_status`; output `status/reason` describes coverage as
  measured/partial/missing/empty/unavailable, so feedback does not mistake an
  `observed` design label for a calculation failure.
- `association` has one row per declared sample. It computes uncorrected Cramer's V
  using `scipy.stats.contingency.association(method="cramer", correction=False)`
  from jointly accepted clone×state counts, after removing only zero margins for
  this calculation. Require at least `min_joint_cells`, two positive clone rows
  and two positive state columns. Otherwise retain NA with a reason; a one-label
  table is not perfect coupling. Preserve positive clone/state counts and joint
  denominator, with `eligible,status,reason`. No chi-square or cell-level P value
  is published and no patient effect is inferred.
- `cells` preserves aligned cell IDs, selected sample/unit/clone/state metadata,
  both statuses/evidence fields and accepted/joint inclusion flags. `clones`
  preserves the entire declared inventory. These are metadata only.
- `audit` binds selected aligned metadata, roster, inventory, parameters,
  provenance and runtime versions. It binds the serialized content of at least
  `table` and `samples` for direct comparison handoff, using stable exact numeric
  and missing-value encoding that survives the public table writer/reader.
  No expression payload is hashed by the owning function; the scheduler separately
  binds its complete H5AD source. All input objects remain unchanged. Every output
  retains `scientific_validation=NOT_EVALUATED` in its audit/attributes.

### Explicit comparison and typed handoff

`compare_clone_states` verifies the bound `table,samples,audit` schema/content;
stale, mixed or edited inputs fail. `contrasts` is a nonempty list of unique
`{contrast_id,sample_from,sample_to}` objects with complete strings, distinct
endpoints and no repeated directed pair. Both samples must occur in the full
roster and belong to the same unit. Different specimens from one visit are allowed;
direction is explicitly supplied and does not infer temporal/ancestral order.
`contrast_provenance` has exactly `definition,source,rationale`, all nonempty text.

Outputs are `table`, `clones`, `contrasts`, `audit`. `table` retains every contrast
× clone in that unit × state, with endpoint identities, original conditional
probabilities, delta `to-from`, full endpoint counts and status/reasons. `clones`
retains every contrast×clone, endpoint assigned clone fractions and their delta,
plus base-2 Jensen–Shannon **distance** (square root of divergence) between the
conditional state distributions, using `scipy.spatial.distance.jensenshannon`.
The distance/deltas use complete fixed state vectors, never only intersecting
observed states. An absent/low-coverage clone or missing sample makes its
  conditional difference/distance NA; unavailable abundance makes that delta NA.
  Keep `abundance_eligible` and conditional-state `eligible` separate in both
  comparison tables; preserve both endpoint reasons and unknown/accepted counts.
No ratio, pseudocount, significance test, clone matching across units, selection
flag or direction of lineage is inferred. `contrasts` retains every declaration
and summary counts; `audit` retains upstream identities, explicit decisions and
the numerical implementation. No selection of a favorable comparison is automated.

Adapters `clone_state_summary` and `clone_state_comparison` both serve Q10.
The former takes `data:h5ad,samples:table,clone_inventory:table`, with
`obs_only=True` and optional existing source-bound annotations. Every selected
status/evidence field must be consumed and available. The latter takes
`table:table,samples:table,audit:json` from the exact output ports of one
`clone_state_summary` task; external or mixed producer bindings are blocked in
planning. Their owning functions additionally enforce direct content bindings.
  For an annotation overlay, selecting any of a clone/state label-status-evidence
  trio requires selecting all three members of that trio, preventing new labels
  from borrowing old acceptance/evidence fields. The other trio can remain in the
  original H5AD. This path does not require malignancy evidence for non-tumor
  lineage or immune-clonotype studies.

### Acceptance and dependency order

1. Demonstrate missing-function RED tests, implement independent count/probability,
   2×2 Cramer's V, absent/unknown/degenerate and Jensen–Shannon endpoint oracles.
   Verify all input immutability, strict metadata/provenance, cross-unit rejection,
   exact JSON/table roundtrip and tamper rejection before declaring source frozen.
2. Integrate metadata-only loading, source-bound reviewed states, same-producer
   planning checks, explicit source provenance and generic coverage feedback.
   Changing contrast parameters must reuse summary; changing reviewed state
   assignment/definition must invalidate affected summaries and descendants.
3. Public synthetic example retains two patients with colliding clone names,
   repeated specimens, multiple visits, missing and empty samples, uncertain clone
   and state assignments, and absent declared clones/states. Run baseline,
   unchanged repeat and a predeclared contrast-only revision. Read every output,
   verify original sources/history unchanged and no H5AD copy in the store.
4. Save source-bound evidence under
   `validation_outputs/work/clone_state_q10_workflow_20261202/`. Run focused owning
   tests, related research regressions, repository gates, formatting/API inventory
   and strict docs. Verify older Q13/method-competition history remains readable
   without refitting. These checks establish engineering/numeric behavior only;
   independent clone/state accuracy, selection and causal state transition remain
   unvalidated, as do other unfinished Q branches.

### Implemented checkpoint and source-bound evidence

Both owning functions and two Q10 adapters are implemented. The registered
runtime now has **30 bounded adapters across 15 Q families**. The implemented
boundary remains fixed measured clone/state labels and explicit same-unit sample
contrasts; existing CNV proxy and tree components are not silently promoted into
this branch. Source provenance and label reviews remain caller declarations.

Final source digest:
`a141777d966b58e3d7a9824fb7831798cc7fd5a83543c550800c9bec0b72f115`.
Evidence: `validation_outputs/work/clone_state_q10_workflow_20261202/verification.json`,
with `verify_final.py`, frozen example inputs/store, logs and source identities.
Previous Q13 and generic-competition verification records remain historical.

- **879 related regressions passed**, zero skipped. These include 40 owning
  clone/state cases, 21 adapter/handoff cases, four public-example cases and the
  existing research/competition and related owning contracts.
- Repository gates: **101 passed, one skip**. Formatting, API inventory
  (**1,205 symbols**) and strict documentation checks are recorded with this source.
- The public example completes Q01 review → Q10 summary → Q10 comparison in
  three runs. All **39 output ports** are read publicly; the 41-cell fixture keeps
  seven samples, two independent units, six unit-local clone identities and
  three states. Each summary preserves 63 clone/state rows, seven sample
  associations and all 41 cell decisions; each comparison preserves 36 state
  rows and 12 clone rows across four explicit sample contrasts.
- Exact repeat reuses all three tasks. A prespecified comparison endpoint change
  reuses review and summary and recomputes only comparison. Separate regression
  checks verify that changed source-bound clone review or clone/state source
  definition invalidates summary and descendants, and that another H5AD cannot
  lend its annotations even when cell IDs match.
- Original inputs and **42 example history files** remain unchanged. Metadata-only
  execution does not read expression and does not copy H5AD into the artifact
  store. New labels must bring their status/evidence trio; no inherited acceptance
  is substituted. The direct content-bound handoff survives exact table/JSON
  save/read and rejects mismatched or edited inputs.
- Final read-only verification independently reconstructs sample/clone/state
  counts and denominators from the reviewed cell table, Cramer's V from the
  contingency-table formula, and Jensen–Shannon distance from its entropy formula.
  Older Q13 and generic-competition histories are read through current public
  readers without refitting or rewriting their source identity.

These checks establish bounded engineering and numerical behavior. They do not
establish measured clone accuracy, lineage direction, selection, patient-level
significance, causal state transitions or method superiority. Q08/Q16/Q18 and
additional within-family/independent scientific evaluation remain unfinished;
the broader goal stays active and `scientific_validation=NOT_EVALUATED`.

## Q08 fixed-prior regulator activity increment (2026-12-02)

This increment adds a bounded **activity of the mean log-expression profile**
route. It does not equate this estimand with mean per-cell activities, activity
on differential-expression statistics, or de novo regulatory-network discovery.
It keeps the existing pySCENIC CLI contract separate. Installed decoupler 2.1.6
provides real ULM and MLM implementations; pySCENIC/arboreto/ctxcore and the
required cisTarget resources are not available in the checked environment.

### Frozen implementation contract

- `tools.prepare_regulator_profiles(data, samples, *, sample_key, unit_key,
  groupby, populations, layer, min_cells, expression_provenance,
  population_provenance)` creates arithmetic mean profiles of explicitly selected
  nonnegative log1p expression. The complete sample × declared population roster
  remains present, including planned missing samples, observed empty samples,
  absent populations and insufficient coverage. Other/unknown populations stay
  in total captured-cell counts, without entering a declared population profile.
  The sample roster has exact `sample_id`, `unit_id`, `status` columns. Cells
  cannot invent samples, contradict units, or populate a declared missing sample.
  No normalization, gene selection, raw fallback or imputation occurs.
- Profile ports are `profiles`, `observations`, `genes`, `audit`. Stable encoded
  feature columns preserve arbitrary unique gene names and the full measured
  background, including genes outside the network and globally zero genes.
  Exact numeric hashes bind all four ports and source/provenance declarations.
- `tools.run_regulator_activity(profiles, observations, genes, audit, resource,
  *, method, min_targets, resource_provenance)` validates that bound preparation
  before executing real `decoupler.mt.ulm` or `.mlm` with `raw=False` and
  `empty=False`. The local signed prior has exact source/target/weight columns,
  unique nonzero finite edges, species/identifier declarations and a versioned
  source. No resource download or claim of bundled CollecTRI occurs.
- The complete regulator inventory records prior and measured target counts,
  coverage and non-estimable reasons. Insufficient-target regulators retain NA;
  no target or regulator is silently chosen to improve an output. MLM uses the
  joint retained design plus intercept; deficient rank or degrees of freedom
  fail explicitly. ULM is a separate gene-level model per regulator. Both use
  all measured genes as the fixed response background.
- Activity ports are `table`, `sample_table`, `observations`, `regulators`,
  `resource`, `audit`. Stable TF-to-score-column mappings survive method and
  threshold changes. Long results retain all observation × regulator rows,
  including NA, while wide sample scores support explicit unit-aware comparison.
  Native ULM second-return values in 2.1.6 are BH adjusted within each profile;
  MLM second-return values are unadjusted. Separate fields and audit definitions
  prevent relabeling these gene-model values as patient-level significance.
- Runtime adapters `regulator_profiles` and `regulator_activity` bind Q08.
  Activity requires the exact four preparation ports from one producer. Optional
  reviewed annotations use the existing source-bound H5AD overlay. Backend source
  and dependency identity are frozen by the existing runtime/competition layers.
  Q06 `score_comparison` can consume `sample_table` with explicit fixed measurement,
  population contrast, unit and pairing definitions; repeated samples per unit
  still require a declared analysis design and are never relabeled as patients.

### Acceptance and ownership

1. Owning tools/tests: first demonstrate RED, then independent arithmetic-mean,
   OLS/t-statistic and BH oracles against real installed ULM/MLM; test immutability,
   complete missingness, fixed gene background, resource identity, exact table
   roundtrip, tamper rejection, constant profiles and deficient MLM designs.
2. Root: adapters, same-producer planner checks, source-bound annotation/cache
   handoff tests, registration/exports, canonical documentation and final checks.
3. Example: independent writer owns `research_regulators.py` and example tests.
   Prespecify noncollinear multi-TF inputs, ULM/MLM candidates, repeat and coverage
   revision before fitting. Read every output, preserve history/source hashes,
   prove preparation reuse and activity invalidation, and use actual unit-aware
   downstream comparison. A reference with no independent truth stays all NA.
   The generic benchmark currently has one target per observation; different TFs
   must not share fabricated truth or be flattened and pooled into an accuracy
   rank. TF-specific validation needs separate declared target evaluations.
4. Independent reviewer checks scientific/API semantics. Final source-bound
   evidence lives in `validation_outputs/work/regulator_q08_workflow_20261202/`.
   Run related regressions, repository gates, formatting/API inventory and strict
   docs. Retain prior Q10/Q13/competition history without refitting or rewriting.

Adoption and published benchmarks justify including methods, not declaring a
universal best tool. Numeric checks and cross-method agreement do not establish
TF truth, causal regulation, tumor specificity or patient-level accuracy.
Q16/Q18, within-family branches and independent scientific benchmarks remain
outside this increment; the full goal remains active.

### Numerical review corrections

Independent review reproduced and corrected three concrete defects before the
final source freeze: arbitrary/duplicate DataFrame indexes could misassign wide
scores; near-constant expression could yield inaccurate native t statistics;
and full-rank but nearly collinear MLM designs could still give inaccurate
normal-equation results. Outputs now align by stable observation identity and
position. Profiles with `ptp/maxabs <= 64*float64_epsilon` are explicitly NA.
Native scores must agree with a stable QR numerical check at `rtol=1e-6`,
`atol=1e-8`; mismatches reject the candidate, without substituting another method.
Unresolved model residuals retain NA. For ULM a single unresolved model excludes
the complete profile rather than silently shrinking its BH family. These are
numerical validity rules, not biological filters; source preparation remains
unchanged and activity-specific exclusions remain in its output observations.

### Implemented Q08 checkpoint and evidence

The two owning functions and adapters are implemented, bringing the registered
runtime to **32 bounded adapters across 16 Q families**. Final source digest:
`f99106746bef56f7c35c11100280c7c0ce47a475405937afae97949d37fcf66f`.
The source-bound record is
`validation_outputs/work/regulator_q08_workflow_20261202/verification.json`, with
`verify_final.py`, `review.md`, native probes, immutable demo results and check logs.
Earlier Q10/Q13/competition records remain historical snapshots of their sources.

- **971 related regressions passed**, zero skipped, including 41 owning tests,
  23 adapter/handoff tests, four complete-example tests and existing research,
  competition and related owning contracts. Required repository gates passed
  **101 tests with one skip**. API inventory now contains **1,207 symbols**;
  the verification record binds formatting, inventory and documentation logs.
- The frozen public example executes two native methods in **three competitions,
  six runs and three evaluations**. Public readers recover **66 task ports and
  21 evaluation ports**. The fixture has 34 cells, 14 measured genes, six declared
  independent units (four with observed A/B pairs), 12 sample/population profiles
  and four TFs. Every activity result retains all 48 expected rows.
- Both methods share the same preparation. Exact repeat reuses all steps; the
  predeclared `min_targets=3 → 4` revision reuses preparation and recomputes
  activity plus paired comparison. Source-bound label/provenance changes and
  prior-content changes have separate regression checks for affected descendants.
- Independent mean/OLS/BH oracles check the actual method outputs; the largest
  regular-fixture absolute t discrepancy is below `2.5e-15`. Native ULM BH and
  MLM raw gene-model P stay separate from the four-unit paired comparison.
  All accuracy metrics remain `reference_unavailable`; no winner is chosen.
- Original inputs and **116 example history files** remain unchanged. H5AD is
  not copied into the artifact store. Independent review closes the three
  reproduced numerical/index findings and checks 14 final probe combinations,
  including exact equality between eligible reported scores and captured native
  scores. The stable QR check never supplies a replacement score.

Current public readers also check the previous Q10, Q13 and generic numeric
competition histories without refitting or altering their source identity. These
are implementation, arithmetic and lineage checks. Independent biological TF
accuracy, de novo GRN, causal regulation, Q16/Q18 and remaining within-family
branches are unfinished; `scientific_validation=NOT_EVALUATED` and the full goal
remains active.

## Q18 frozen binary prediction increment (2026-12-02, implementation contract)

This increment follows the previously declared first Q18 branch: a frozen
logistic predictor, independent-unit binary evaluation, fixed decisions and
paired iid-unit bootstrap. It does not relabel Q17 association models as
predictors, fit on evaluation outcomes, or substitute binary classification for
survival evaluation. Q16 remains unsupported without an applicable perturbation
model/data/weights; the concurrent therapy-function repairs are separate.

### Owning interfaces and provenance

1. `analysis.prepare_prediction_features(table, roster, *, sample_key, unit_key,
   population_key, feature_specs, index_definition, measurement)` returns
   `predictors`, `selection`, `coverage`, `audit`. The roster has exactly
   `unit_id,index_sample_id`, one declared index specimen per independent unit.
   The source table contains only selectors, declared value columns, `eligible`
   and `n_cells`; no clinical/outcome columns are passed through this interface.
   The full roster is retained, including units entirely missing from source
   measurements. Source units outside the roster, inconsistent identities and
   ambiguous repeated sample/population rows are refused. No imputation or
   data-dependent index-sample selection occurs.
2. `measurement` explicitly records definition/version/source, external-fixed
   origin, unit namespace, prediction time and features known at index. A
   `measurement_id` hashes the complete preparation parameter definition, without
   evaluation patient IDs or numerical content. A separate preparation identity
   binds all exact table content and the full roster. Discovered program
   transport needs its own actual frozen-source integration, not a declaration
   masquerading as independently fixed measurement.
3. `analysis.predict_frozen_logistic(predictors, audit, model)` returns
   `predictions`, the unchanged `model`, and an `audit`. The strict portable JSON
   model declares its source/version/intended use, feature order and frozen
   coefficient/center/scale, intercept, binary outcome definition/window,
   measurement identity, unit namespace, index definition and fixed development
   incidence baseline. Prediction uses the installed SciPy expit on the frozen
   linear predictor, without fitting, recalibration, feature selection or filling
   missing inputs. All expected units retain rows; missing predictors yield NA.
4. The model records seven development roles: feature discovery, preprocessing,
   model fitting, hyperparameter tuning, probability calibration, threshold
   selection and model selection. Each is `recorded`, `not_used` or `unknown`
   with explicit IDs/source. Known overlap with any evaluation-roster unit is
   rejected, including units with missing measurements or outcomes. Unknown
   development provenance permits declared prediction but blocks independent
   evaluation. Disjoint declared IDs do not prove that identities, timing,
   completeness or prior outcome-free choices are independently true.
5. `analysis.evaluate_frozen_binary(predictions, model, prediction_audit,
   outcomes, *, evaluation_plan)` verifies the bound prediction/model/audit and
   only then joins outcomes. Outcomes have exactly `unit_id,outcome`, one numeric
   0/1 or NA value for every roster unit, without an implicit intersection.
   The plan fixes outcome/positive/window definitions, namespace/index/time,
   thresholds, probability-bin edges, support requirements and bootstrap design.

### Evaluation contract

- Outputs are `metrics`, `thresholds`, `calibration`, `participants`, `bootstrap`
  and `audit`. Real scikit-learn binary metrics include ROC AUC, average precision,
  Brier and log loss; event rate, mean probability and their difference expose
  calibration-in-the-large descriptively. Brier alone is not a calibration
  certificate. This increment reports complete fixed-bin calibration rather than
  fitting a calibration model or updating predictions on these outcomes.
- Every threshold uses the predeclared `probability >= threshold` rule. Every bin
  uses left-closed/right-open intervals, with the final right endpoint included.
  Empty bins, zero confusion-matrix denominators, single-class rank metrics and
  insufficient support remain explicit NA/status rows. Native log-loss float64
  epsilon clipping is recorded, not confused with measured finite uncertainty.
- Model and fixed-incidence baseline use the **same** eligible predictor/outcome
  subset; baseline coverage cannot give it a larger, easier denominator. The
  complete participant ledger retains excluded units and their reasons.
- Bootstrap samples independent units iid with replacement and shared indices
  for model, baseline, outcomes and all thresholds. It is not outcome-stratified.
  The percentile interval, seed, confidence level, requested repetitions and
  minimum valid repetitions are prespecified. Each metric retains undefined
  resamples and valid counts; zero repetitions produce no fabricated interval.
  Intervals condition on the frozen model and do not include model-development
  uncertainty. No automatic winner or clinical-utility claim is produced.

### Runtime integration and acceptance

`prediction_features`, `frozen_logistic_prediction` and `binary_prediction_evaluation`
bind Q18. Exact preparation and prediction ports must come from their respective
single producers. Outcomes and their registered ancestry must not feed predictor
ancestors, including aliases with the same content hash. The existing immutable
run/competition layers freeze and reuse predictions; an outcome/evaluation change
recomputes evaluation, while a model/measurement change invalidates prediction
and descendants. Outcome files never become owning predictor arguments.

Meaningful RED tests precede implementation. Required checks cover exact logistic
arithmetic, numerical table roundtrips, immutability, measured/unknown development
roles and overlaps, roster completeness, source/ancestry leakage, calibration-bin
endpoints, hand-computed AUC/Brier/log loss/confusion counts, iid resampling and
metric-specific degeneracy. A public synthetic example freezes candidate models
and decisions before outcomes are evaluated, retains a constant-incidence
baseline and unavailable patients, and proves repeat/revision reuse. Synthetic
engineering truth is not independent clinical validation. Continuous/survival
predictor evaluation, discovered-feature transport and real clinical benchmarks
remain separate unfinished branches of the broader goal.


### Review-driven corrections and current boundary

Independent review reproduced two cross-layer defects before final acceptance:
adding evaluation-only software invalidated the frozen prediction cache, and
conflicting source discovery metadata could be dropped at feature preparation.
Task nodes now bind their own declared optional software plus the conservative
shared runtime/source closure; the complete run dependency union is still
recorded and rechecked. Actual used-dependency changes invalidate its task and
all descendants. External backend probes and program/cNMF-specific identities
remain included. This source change invalidates older computation caches once;
it does not prevent read-only access to their sealed histories.

Feature preparation now retains and hashes recognized source declarations,
refuses known discovery/program origin and conflicts in measurement definition,
namespace or timing, and verifies these declarations through prediction audit
handoff. These checks do not authenticate absent metadata or patient aliases.
Direct and registered transitive outcome ancestry are tested without allowing
planning to write a run. Frozen program transport remains unsupported here.

The concurrent therapy corrections preserve missing signature/target evidence,
measured-gene and comparator denominators, sparse means and actual input cell
identity. Cell strata and group resistance comparisons remain descriptive;
legacy inferred tests and unsupported hybrid/combination outputs no longer
pretend to establish patient response. These are contract repairs, not Q16.

Implementation at this increment: **35 bounded adapters, 17 Q families**. Q16 requires an
applicable perturbation scenario, model/data/weights; binary Q18 does not supply
continuous/survival or discovered-program evaluation. Independent scientific
benchmarks, model selection and general popularity rankings remain unassessed.
The full goal remains active and scientific validation is `NOT_EVALUATED`.


A separate numerical review also reproduced catastrophic cancellation in a
finite frozen linear predictor: contributions `[1e16, 1, -1e16]` were evaluated
as zero instead of one. Stable summation includes the intercept and retains the
small contribution; nonfinite standardization/products and overflowing sums
remain unavailable. The regression includes reordered features and a separate
exact-arithmetic oracle. This does not promise arbitrary-precision input or
recovery of already rounded/overflowed individual products.

### Frozen binary prediction checkpoint (2026-12-03)

The local package and dependency fingerprints match the 2026-12-02 example
after the stable-summation repair. Repeating the original regression selection
gave 1,186 passes with zero skips. The lightweight gates gave 101 passes and
one skip because a smoke fixture had too few marker genes. An additional exact
rational logit and 80-digit decimal probability check covered 12 feature and
intercept arrangements. The largest absolute probability error was
`1.12e-16` or less.

The example retains all 16 synthetic evaluation units. Both candidates produced
predictions for 14 units and had observed outcomes for 13 of those. The public
readers verified 106 task outputs across 10 runs. Repeats reused all tasks.
Changing a decision threshold reused the frozen predictions and recomputed
only their evaluation. All 96 recorded Q18 history files matched their hashes.
The readers also recovered the Q08, Q10, Q13 and numeric competition histories
without refitting. The source fingerprints, command logs and per-run evidence
are recorded in `validation_outputs/work/prediction_q18_workflow_20261202/verification.json`.
Q18 clinical prediction accuracy remains `NOT_EVALUATED`.

### Q16 input feasibility (2026-12-03)

The registered Kang PBMC file contains five captures. In the local annotations,
capture `2.1` contains controls and `2.2` contains stimulated cells from the
same eight donors. Keeping the explicit demuxlet singlet calls yields 12,078
control and 11,811 stimulated cells across these donors. Captures `A`, `B`
and `C` contain only controls from a different donor set. The donor counts,
eight proposed leave-one-donor-out splits and input hash are recorded in
`validation_outputs/work/q16_kang_input_check_20261203/input_check.json`.

These splits support a development comparison for a known IFN stimulus in a
new donor from the same experiment. Each condition has one capture, so this
design cannot estimate the effect of capture separately from stimulation.
The next comparison requires a definition of the expression change to predict
and an applicable model with documented training exposure. Freeze these with
the no-change and training-donor mean-response baselines before scoring held-out
donors. Q16 remains open and the catalog still reports 35 adapters across 17
question families.

### Q16 development execution (2026-12-03)

The input feasibility checkpoint above is now followed by an executed
[CD4 donor-held-out pilot](Q16_KANG_DEVELOPMENT_PILOT.md). The owning project-side
runner is `validation/analysis/run_kang_q16_pilot.py`; no new public task adapter
or foundation-model training surface is added. The protocol freezes one known
IFN exposure, eight donors, training-only gene panels, donor-balanced training
subsampling, fixed architecture/epochs/seeds and separate prediction/evaluation
stages before scoring any held-out response.

An isolated official scGen source snapshot is pinned to commit
`d79e1f04233c30f9a4eb5b8d57718127909807d7`. A reproduced incompatibility between
its posterior keys and scvi-tools 1.4.0.post1 is handled by aliases to the same
native tensors. Source files and model arithmetic are retained; the compatibility
bridge is part of the candidate identity. Models are trained from scratch on
the other seven donors. No held-out donor contributes to fitting or gene
selection, and its control cells enter only the prediction path. Each fold
retains 2,100 sampled training cells and the complete held-out control/stimulated
cell roster. Existing cell labels remain an inherited population assumption.

All eight fits completed 80 epochs. Native encoder/decoder calculations and
saved-model replay matched the original predictions exactly. The final
source-bound record is
`validation_outputs/work/q16_kang_pilot_20261203/verification.json`:

- **20 focused tests passed**, including the actual backend, normalization and
  donor-weighting oracles, held-out-stimulation invariance, deliberately failed
  candidate denominators, frozen-only evaluation and tamper/reuse behavior.
- Required lightweight gates: **101 passed, 1 skipped** (existing small marker
  fixture). The public adapter count and package API are unchanged.
- Independent scalar/rank formulas checked all **144 donor/panel/metric rows**;
  maximum finite metric discrepancy was `1.11e-16`. **216 scalar source-expression
  spot checks** reproduced the selected training and evaluation means exactly.
- Exact repeat reused the eight fits and evaluation; **103 history files** and
  the original H5AD bytes remained unchanged. All 5,071 control and 4,991
  stimulated CD4 cells remain in their respective donor's evaluation roster.

The primary 2,000-gene mean RMSE is 0.241148 for no change, 0.078648 for the
training-donor mean and 0.082365 for adapted scGen. For the secondary 100-gene
training-response panel, the corresponding values are 0.965107, 0.137526 and
0.155522. scGen beats no change in all eight donors but beats the mean-response
baseline in only two donors on each panel. Whole-panel MAE and signed Spearman
favor scGen, so no method is promoted as a blanket winner. These are descriptive
results for one prespecified configuration, not a test of all scGen settings.

Kang was used in scGen's original development; condition/capture confounding,
overlapping training folds and inherited annotations remain explicit. This is
neither independent scientific validation nor an ADC or novel-perturbation
benchmark. Q16 scheduler support remains open. The next step is an independent
dataset applicability audit and a second reuse case before API extraction;
scored donor outcomes must not be repurposed as untouched evaluation after tuning.

## Current-framework and research-review increment (2026-12-03)

The README/documentation home now use the executable catalog vocabulary.
`scripts/sync_research_catalog.py --check` keeps the public R/Q/function reference
bound to code; the lightweight gate invokes it. Historical IDs and figures are
retained with an explicit migration map rather than silently renamed.

`research.review` exports source-bound draft interpretations and figures in a
separate immutable bundle. Task output verification precedes row selection and
publication. The reader checks the export inventory, parent run and source
objects. Draft prose is caller-supplied and does not become a certified research
answer. Figures retain missingness, actual pairing and supplied effect scales.

The [two real-data chains](CORE_RESEARCH_CHAINS.md) exercise the complete bounded
path through replay, cache reuse, report export and explicit revision. Full-gene
expression interpretation is extended in the following increment.

## Full-gene treatment-chain increment (2026-12-03)

Current implementation: **36 bounded adapters across 17 Q families**.
`analysis.run_pseudobulk_de_from_counts` and its Q04 adapter accept actual sample
aggregates with explicit coverage and specimen metadata. They share the existing
cell-input inference engine; sample rows are never represented as artificial cells.
Gene filtering that empties a specimen's library is rejected before replication
counts can overstate the fitted design. Q07 accepts the exact table/design pair
from either Q04 route, retaining the full tested universe and source status.

The GSE236581 development extension streams all 36,027 genes, validates the full
original matrix, and freezes 30 sample aggregates for 65,612 author-labelled T
cells in 15 pairs. The declared paired logCPM model tests 18,966 genes and selects
24 up / 38 down at gene BH q≤0.05 and absolute coefficient ≥0.5. Neither directional
50-term Hallmark family contains a term passing q≤0.05. This supports a bounded
gene-expression result, not mechanism validation or evidence that functional
changes are absent. The local Hallmark file is content-hash versioned; its filename
alone does not establish an official release version.

Research review adds source-bound volcano/enrichment figures and an explicit
`no_association_detected` assessment requiring tested-table evidence. It remains
distinct from an empty selection and from an unrun task. Every eligible Hallmark
term is retained in the table and panel. The 20→50 coverage revision, full repeat,
independent paired-t/ORA recalculation and report export are described in
[Core research chains](CORE_RESEARCH_CHAINS.md). Q08 and scientific validation
remain unassessed for this case; no threshold relaxation or release promotion occurs.
