# API Triage Staging Area

> Developer note: this is a triage log for uncertain, deprecated, or
> private-but-exposed symbols. It is not the current public API contract. Verify
> active user-facing behavior against code, tests, and `docs/api/*.md`.

This document tracks symbols whose public/internal status is uncertain. Each
entry follows the template below. Decisions are made by maintainers and
recorded here; resolved entries are moved to the **Resolved** section.

**Template for new entries:**

| Field | Value |
|-------|-------|
| **Symbol** | `name` |
| **Location** | `module.path` |
| **Current Status** | public / internal / deprecated / uncertain |
| **Concern** | Why is this borderline? |
| **Proposed Action** | promote / demote / keep / remove |
| **Decision Deadline** | YYYY-MM-DD |
| **Decision** | (filled when resolved) |
| **Decision Date** | (filled when resolved) |

---

## Positioning-Aligned Module Audit (2026-11-10)

**Status:** static audit and proposed remediation; no functions were changed,
no tests were executed, and no scientific validation was added by this audit.
Findings refer to the current working tree, including pre-existing local changes.
The dated P0.5 snapshot and earlier deadlines below remain historical records,
not evidence that an API has already been removed or validated.

The existing QC / preprocess / analysis / tumor / tools separation is a useful
computational foundation. The new positioning calls for a small research-task
layer that composes these capabilities around a study design, rather than a
second implementation of each algorithm under Q1–Q6 directories. Keep the
sample-level feature and comparison APIs, Q2 covariation and frozen-edge
validation, Q4 program discovery/freeze/projection, and review/provenance
contracts. Their presence does not establish independent biological validity.

| Layer | Recommended responsibility | Scope of cleanup |
| --- | --- | --- |
| Research tasks | Eligible design, estimand, evidence sources, sensitivity checks and figure/source-table roles | Start with the bounded Q1 task card and existing example; extract shared orchestration only after demonstrated reuse |
| Shared computation | QC/preprocess, annotation, sample features, estimators, programs and plotting | Preserve useful primitives; unify duplicate contracts and fix misleading defaults |
| Support adapters | Bulk, spatial, lineage, external references and specialist backends | Keep optional and method-specific; distinguish supported adapters from experimental ports |
| Advanced / compatibility surface | Trace schemas, low-level methods, old names and import paths | Reduce default documentation exposure first; remove only after a replacement, versioned migration and relevant regression checks |

The static export inventory contains **1,155 namespace exposures and 803
distinct names**, including classes, constants and repeated re-exports; this is
not a count of independent algorithms or successful runtime imports. The source
tree contains 239 Python files and 109,468 physical lines including comments,
docstrings and blank lines. These measurements describe maintenance scope,
not redundancy, installation size or a justified deletion percentage. They
were obtained from the current `scripts/audit_public_api.py` AST parser and a
read-only `src/scLucid/**/*.py` file/line count.

### Remediation order and completion criteria

1. **Protect interpretation and task inputs.** Resolve T014–T016 and the
   patient-unit/coverage part of T018; make the already-known T013 placeholder
   explicitly unavailable before admitting it into research-task outputs.
   Verify configuration preservation, contrast direction, independence units,
   unavailable results and evidence-label propagation with small, meaningful
   regression cases. Engineering checks must not promote biological maturity.
2. **Align method names and results.** Resolve T017 and T019–T022 before these
   functions become default Q/E task components. Keep descriptive computations
   where useful; require actual method/representation contracts for stronger
   names. Do not silently substitute a different algorithm or observation unit.
3. **Narrow the public surface.** Address T023 and existing T002–T010 with a
   fixed required-API contract, optional dependency boundaries and explicit
   compatibility mappings. Choose target versions from the actual release
   plan; elapsed historical deadlines are not permission to remove APIs.
4. **Consider physical deletion last.** Remove duplicate function bodies only
   after canonical behavior and migration tests exist. Repository searches do
   not establish absence of external users. Large-file splitting, lazy imports
   and dependency removal need a concrete maintenance or measured runtime
   reason; no performance gain has been measured here.

The README now distinguishes review/apply preparation, advanced step/resume
control and the existing pipeline example. It does not change their behavior.
The existing `decision.py` `RunEvidence` is scoped to QC/preprocess; a future
research-task handoff should extend or adapt that contract deliberately, not
introduce a conflicting class with the same name. The
[task catalog](../CLAIM_EVIDENCE_MAP.md) owns scientific claims; the
[roadmap](../roadmap/index.md) owns implementation scheduling.

---

## P0.5 Surface Classification Snapshot

**Audited:** 2026-08-14
**Evidence:** current `__all__` declarations, `scripts/audit_public_api.py`, API
docs, import/contract tests, and deprecation warnings. The generated inventory
contains 1,099 exported symbols; its syntactic "stable" label means exported
and unflagged, not that every optional scientific method is release-stable.

| Surface | Stable contract | Experimental / optional | Deprecated / compatibility | Internal or unresolved |
|---|---|---|---|---|
| Top level (`scLucid`) | Context/plan/run-review objects, I/O helpers, `run_pipeline`, and canonical QC/preprocess/analysis entrypoints | Optional submodule aliases when their dependencies are unavailable | None removed in P0.5 | Dynamic placeholder-to-import pattern remains T009 |
| `qc` | `run_qc`, `run_standard_qc`, QC configs, decisions, traces, review summaries | External correction backends and optional R integrations | Compatibility config aliases | Backend probes and workflow implementation helpers |
| `preprocess` | `run_preprocessing`, `run_iterative_preprocessing`, layer contracts, graph/integration diagnostics | Specialized adaptive/quality-aware normalization helpers | `results_dir`, renamed configuration fields, and method aliases | Workflow implementation and backend helpers |
| `analysis` | Clustering, annotation, scoring, proportion, pseudobulk-first and review contracts | Optional proportion backends and support-evidence integrations | Analysis-level malignancy wrapper and `analysis.bulk` shim | Private workflow helpers; malignancy belongs to `tumor` |
| `tumor` | Tumor workflow, malignancy/CNV/TME review surfaces | Therapy/evolution utilities and external-data-dependent helpers | Deprecated aliases recorded by the generated inventory | `AnalysisStep` adapters (T002) and TCGA placeholder (T011) |
| `recommendation` | Public schema and result contract | Recommendation engine remains evidence-expanding; treat outputs as advice requiring review | No removal in P0.5 | Engine implementation modules |
| `tools` | Importable optional support-evidence namespaces | Bulk, spatial, pyMonocle3, deconvolution and communication methods remain optional support evidence | Bulk legacy aliases and `analysis.bulk` compatibility path | Backend-specific implementation modules; unsupported limma branch (T012) |

P0.5 removes no callable API. Symbols that might have external callers remain
importable and are triaged for a versioned deprecation cycle instead of being
deleted from source.

---

## Active Triage Items

### T001: `run_malignancy_interpretation` in `scLucid.analysis`

| Field | Value |
|-------|-------|
| **Symbol** | `run_malignancy_interpretation` |
| **Location** | `scLucid.analysis` |
| **Current Status** | deprecated (public, emits `FutureWarning`) |
| **Concern** | Re-exported from `scLucid.tumor.malignancy` with a deprecation wrapper. Exists for backward compatibility since v0.1. |
| **Proposed Action** | remove in v0.3.0 |
| **Decision Deadline** | 2026-09-01 |
| **Decision** | — |
| **Decision Date** | — |

### T002: Tumor `AnalysisStep` adapters in `scLucid.tumor.steps`

| Field | Value |
|-------|-------|
| **Symbol** | `CNVInferenceStep`, `MalignancyScoringStep`, `MalignancyInterpretationStep`, `TMEDeconvolutionStep`, `TherapyPredictionStep` |
| **Location** | `scLucid.tumor.steps` |
| **Current Status** | public |
| **Concern** | Internal adapters to make tumor functions work with the `AnalysisStep` interface. They are in `__all__` but are not documented. Users may confuse them with user-facing classes. |
| **Proposed Action** | demote to internal (remove from `__all__`, keep importable from submodule) or document clearly |
| **Decision Deadline** | 2026-08-01 |
| **Decision** | — |
| **Decision Date** | — |

### T003: Trace/contract symbols in public `__all__`

| Field | Value |
|-------|-------|
| **Symbol** | `QC_TRACE_SCHEMA_VERSION`, `ANALYSIS_REQUIRED_REVIEW_SECTIONS`, `PREPROCESS_STABLE_ENTRYPOINTS`, `TUMOR_TRACE_SCHEMA_VERSION`, etc. |
| **Location** | `scLucid.qc`, `scLucid.analysis`, `scLucid.preprocess`, `scLucid.tumor` |
| **Current Status** | public |
| **Concern** | Schema constants and validation helpers for the review-summary system. Useful for advanced users but clutter the public API. ~24 symbols across subpackages. |
| **Proposed Action** | keep public but consider grouping under a `trace` sub-namespace (e.g., `scLucid.qc.trace.QC_TRACE_SCHEMA_VERSION`) |
| **Decision Deadline** | 2026-08-15 |
| **Decision** | — |
| **Decision Date** | — |

### T004: `_get_cancer_markers` in `scLucid.utils`

| Field | Value |
|-------|-------|
| **Symbol** | `_get_cancer_markers` |
| **Location** | `scLucid.utils` |
| **Current Status** | private-but-exposed (starts with `_`, in `__all__`) |
| **Concern** | Only symbol in `utils.__all__` with `_` prefix. Likely slipped in by mistake. |
| **Proposed Action** | demote (remove from `__all__`, keep importable from `scLucid.utils.manager`) |
| **Decision Deadline** | 2026-07-01 |
| **Decision** | — |
| **Decision Date** | — |

### T005: `analysis.bulk` shim module

| Field | Value |
|-------|-------|
| **Symbol** | `diagnose_bulk_data_quality`, `BulkDiagnosticsConfig`, `run_bulk_de`, etc. |
| **Location** | `scLucid.analysis.bulk` |
| **Current Status** | public via `_export(..., optional=True)` fallback |
| **Concern** | Canonical implementation moved to `scLucid.tools.bulk`. The `analysis.bulk` submodule is a backward-compatible shim. |
| **Proposed Action** | deprecate and remove in v0.3.0; direct users to `scLucid.tools.bulk` |
| **Decision Deadline** | 2026-09-01 |
| **Decision** | — |
| **Decision Date** | — |

### T006: `tools.bulk` legacy aliases

| Field | Value |
|-------|-------|
| **Symbol** | `differential_abundance`, `run_deconvolution` |
| **Location** | `scLucid.tools.bulk` |
| **Current Status** | public (imported from `_legacy.py`) |
| **Concern** | Aliases to canonical functions (`run_bulk_abundance_test`, `deconvolve_bulk`). Kept for backward compatibility. |
| **Proposed Action** | deprecate in v0.2.0, remove in v0.3.0 |
| **Decision Deadline** | 2026-07-15 |
| **Decision** | — |
| **Decision Date** | — |

### T007: `plotting.main` module

| Field | Value |
|-------|-------|
| **Symbol** | All functions in `plotting.main` |
| **Location** | `scLucid.plotting.main` |
| **Current Status** | internal (module docstring says DEPRECATED) |
| **Concern** | Module still exists but is not in `plotting.__all__`. It may contain stale code. |
| **Proposed Action** | remove module in v0.3.0 |
| **Decision Deadline** | 2026-08-01 |
| **Decision** | — |
| **Decision Date** | — |

### T008: `recommendation` subpackage visibility

| Field | Value |
|-------|-------|
| **Symbol** | `recommend_analysis_parameters`, `RecommendationEngine` |
| **Location** | `scLucid.recommendation` |
| **Current Status** | public |
| **Concern** | Small subpackage (6 symbols). Maturity relative to core workflow is uncertain. Currently aliased as `rc` at the top level. |
| **Proposed Action** | keep public; monitor usage |
| **Decision Deadline** | 2026-09-01 |
| **Decision** | — |
| **Decision Date** | — |

### T009: Top-level workflow placeholders

| Field | Value |
|-------|-------|
| **Symbol** | `run_standard_qc`, `run_preprocessing`, `run_annotation`, `run_standard_analysis`, `run_tumor_analysis`, etc. |
| **Location** | `scLucid` (top-level) |
| **Current Status** | public (set to `None`, then reassigned via `_import_optional`) |
| **Concern** | If optional dependencies fail, these are `None` at runtime. Users get confusing errors when calling them. |
| **Proposed Action** | keep current pattern but add `__getattr__` lazy loading with helpful error messages in a future refactor |
| **Decision Deadline** | 2026-10-01 |
| **Decision** | — |
| **Decision Date** | — |

### T010: `utils` mega-subpackage

| Field | Value |
|-------|-------|
| **Symbol** | ~120 symbols in `scLucid.utils` |
| **Location** | `scLucid.utils` |
| **Current Status** | public |
| **Concern** | `utils` is the largest subpackage by symbol count. It mixes contracts, validation, storage, profiling, marker management, I/O, and workflow utilities. |
| **Proposed Action** | keep for now; consider exposing thematic sub-namespaces (e.g., `utils.contracts`, `utils.storage`) as public subpackages in v0.3.0 |
| **Decision Deadline** | 2026-12-01 |
| **Decision** | — |
| **Decision Date** | — |

### T011: `query_tcga_data` placeholder

| Field | Value |
|-------|-------|
| **Symbol** | `query_tcga_data` |
| **Location** | `scLucid.tumor.utils` |
| **Current Status** | experimental public placeholder |
| **Concern** | Returns a one-row explanatory DataFrame without querying TCGA. Treating it as evidence would violate the source/provenance contract. |
| **Proposed Action** | keep behavior unchanged in P0.5; decide whether to replace it with a connector-backed implementation or deprecate the export |
| **Decision Deadline** | maintainer decision before v0.2.0 |
| **Decision** | — |
| **Decision Date** | — |

### T012: bulk `limma` method option

| Field | Value |
|-------|-------|
| **Symbol** | `BulkDEConfig.method="limma"` |
| **Location** | `scLucid.tools.bulk` |
| **Current Status** | explicit unsupported option (`NotImplementedError`) |
| **Concern** | The config surface accepts a method that is not implemented; older design notes can be read as implying parity. |
| **Proposed Action** | keep the explicit error in P0.5; either implement with validation evidence in a later support-evidence milestone or remove through a documented breaking-change cycle |
| **Decision Deadline** | maintainer decision before v0.2.0 |
| **Decision** | — |
| **Decision Date** | — |

### T013: CNV reference-signature comparison placeholder

| Field | Value |
|-------|-------|
| **Symbol** | `CNVSigExtractor.compare_to_reference` |
| **Location** | `scLucid.tumor.cnv` |
| **Current Status** | experimental public method with placeholder comparison values |
| **Concern** | Returns `best_match="unknown"` and `correlation=0.0` for every reference. It must not be presented as a completed biological comparison. |
| **Proposed Action** | keep unchanged in P0.5 because removal changes public behavior; either implement a validated comparison or deprecate the method with a versioned migration |
| **Decision Deadline** | maintainer decision before tumor validation claims expand |
| **Decision** | — |
| **Decision Date** | — |

---

## New Findings From The 2026-11-10 Audit

Items below were open proposals at the audit date; resolved entries are moved
to the Resolved section. Remaining proposals are not implemented fixes. Source and test
inspection establishes the stated code paths, not numerical correctness or
scientific validity. Existing tests cited below were read, not run in this audit.

### T015: Proportion dispatcher mutates config and varies its return contract

- **Evidence:** [proportion/workflow.py](../../src/scLucid/analysis/proportion/workflow.py)
  overwrites the supplied config's sample/condition/cell-type columns with
  function defaults. Its scCODA branch bypasses the advertised tuple conversion.
  `celltype_proportion_analysis` also refers to different call signatures in
  the package namespace and the workflow submodule.
- **Proposed action:** resolve explicit arguments over copied config over
  defaults; preserve caller config. Provide one clear dispatcher and explicit
  backend functions, with a documented return contract and legacy adapters.
- **Completion evidence:** custom design columns survive an implicit call,
  input config remains unchanged, backend return requests are honored or
  explicitly rejected, and existing numerical results/signatures remain scoped.
  The main analysis workflow explicitly passes columns and avoids this default
  overwrite; that does not protect direct callers.

### T016: Input completeness automatically promotes tumor evidence labels

- **Evidence:** [tumor/steps.py](../../src/scLucid/tumor/steps.py) sets
  `validated_core` for CNV when reference cells and genomic coordinates exist,
  and for malignancy interpretation when at least three evidence sources are
  listed. The [workflow](../../src/scLucid/tumor/workflow.py) propagates step
  evidence levels into `claim_boundary`. These conditions do not bind an
  independent validation dataset or establish independent evidence sources.
- **Proposed action:** separate input completeness, implementation maturity,
  reviewed interpretation and biological validation. Retain the audit record;
  do not automatically turn reference availability or source count into a
  stronger claim. Coordinate the serialized schema, summary and consumers.
- **Completion evidence:** complete but unvalidated synthetic inputs retain an
  inference boundary; correlated RNA evidence is not counted as orthogonal
  validation; old reports remain readable with their original schema meaning.
  Existing workflow tests check label propagation, not biological validity.

### T017: Progression, branch and phylogeny names exceed their computations

- **Evidence:** [trajectory.py](../../src/scLucid/tumor/evolution/trajectory.py)
  calculates normalized Euclidean distance from one root cell in an embedding;
  `method` and `end_cell_type` do not affect it. Branch points are DBSCAN cluster
  centers, and trajectory alignment is binned mean-expression summarization.
  [phylogeny.py](../../src/scLucid/tumor/evolution/phylogeny.py) defaults to clone
  mean-expression distances, can fall back from missing variants to expression,
  and `root_tree` changes attributes rather than topology. Static NJ/UPGMA matrix
  reindexing concerns also need targeted reproduction before relying on trees.
- **Proposed action:** retain explicitly named embedding-distance, bin-summary
  and similarity-tree utilities where useful. Unsupported methods must not be
  silently accepted. Genetic lineage claims require an explicit suitable input
  representation; RNA-derived clone/state agreement is not independent support.
  Align duplicate CNV-clustering entrypoints without silently changing matrix
  keys, cluster defaults or scalar-burden interpretation.
- **Completion evidence:** known distance/root edge cases and small known tree
  topologies, required-input failure cases, compatibility of stored columns and
  explicit proxy metadata. The evolution smoke test can skip arbitrary errors
  and does not establish topology. None of these helpers currently completes a
  DTP/plasticity or genetic-selection task.

### T018: Therapy and clinical-sounding proxies need consistent units and coverage

- **Evidence:** [therapy/prediction.py](../../src/scLucid/tumor/therapy/prediction.py)
  already provides exploratory signature scoring and rejects ML response
  prediction through that entrypoint. However, `stratify_patients` quantiles
  cells without a patient key, and the class can consume training-set ML scores.
  [resistance.py](../../src/scLucid/tumor/therapy/resistance.py) compares cell
  scores as replicates and can encode no marker coverage as zero. The bulk
  purity expression proxy and spatial ICI signature already carry exploratory
  labels, but also need coverage and observation-unit checks.
- **Proposed action:** retain descriptive signature scores and their existing
  safeguards. Name cell quantiles as cell quantiles; a distinct patient-level
  endpoint needs explicit aggregation, design, frozen thresholds and evaluation.
  Route research comparisons through sample/patient-level contracts. Missing
  marker coverage must be unavailable rather than evidence of a low score.
- **Completion evidence:** duplicated cells do not create extra patient
  replicates; empty/partial marker sets have explicit coverage outcomes;
  training predictions cannot escape as validated treatment results; spot and
  region summaries are distinct. Preserve old cell-indexed return schemas
  through a migration instead of silently replacing them with patient rows.

### T019: Unclassified ecosystem residuals are labeled as tumor

- **Evidence:** [ecosystem.py](../../src/scLucid/tumor/microenvironment/ecosystem.py)
  defines `tumor_score = 1 - immune - stromal`; normal epithelial cells and
  unknown labels can therefore become tumor. Overlapping label lists can be
  counted twice. `compare_ecosystems` compares pooled object fractions.
- **Proposed action:** require reviewed malignant labels for tumor fraction,
  retain other/unknown categories and explicit denominators, and check disjoint
  category membership. Keep pooled comparisons descriptive. Preserve existing
  sample-aware composition, exploratory sample clustering and Q2 covariation.
- **Completion evidence:** normal/unknown and overlapping labels, sample versus
  pooled denominators, and repeated-patient guards. Version any changed score
  definition so historical reports retain their original interpretation.

### T020: The default bulk BayesPrism path is a separate simplified implementation

- **Evidence:** [deconvolution.py](../../src/scLucid/tools/bulk/deconvolution.py)
  defaults to `method="BayesPrism"` but calls its local simplified sampler,
  not the package's separate `pyBayesPrism` sampler/class. Each iteration draws
  from gamma shapes based on a fixed expression dot product; `n_chains` does not
  govern the sampling loop and `sample_key` is unused by that branch. Shape tests
  for this path and tests for another sampler do not establish algorithm parity.
- **Proposed action:** identify it as an experimental approximation and keep it
  out of research-task defaults pending a validated method choice. Consolidate
  behind one documented adapter only after specifying reference version,
  representation and algorithm differences. Keep the distinct DWLS path.
- **Completion evidence:** known-mixture recovery, reference-method comparison,
  chain/seed parameter behavior, sparse inputs and coverage failures. Switching
  silently to the other local implementation would not establish parity.

### T021: Duplicate bulk abundance functions reverse effect direction

- **Evidence:** `differential_abundance` in
  [deconvolution.py](../../src/scLucid/tools/bulk/deconvolution.py) reports
  group1/group2 log2FC, whereas
  [abundance.py](../../src/scLucid/tools/bulk/abundance.py) reports group2/group1
  and includes additional inference fields. Package-level legacy aliases already
  point to the latter; deep-module imports still reach the former.
- **Proposed action:** keep one canonical statistical implementation with an
  explicit contrast. Adapt old signatures/direction/schema through a versioned
  migration; fold this into the existing T006 compatibility work.
- **Completion evidence:** known signed contrasts, group labels, required
  result fields and both old import paths. No internal deep-module callers were
  found in the inspected source/tests/examples/API docs, but external use is
  unknown. An alias is not evidence that removal is safe.

### T022: Spatial legacy workflow does not honor its graph/parameter contract

- **Evidence:** [spatial/_legacy.py](../../src/scLucid/tools/spatial/_legacy.py)
  builds a spatial graph, then clusters a separate ordinary Scanpy neighbor
  graph. It does not pass the selected `spatial_key` to graph construction;
  `n_clusters`, `spot_size` and extra arguments do not govern the analysis as
  advertised. Its Scanpy option still requires squidpy, and inferential output
  is spot/cell level. Existing import checks do not protect these semantics.
- **Proposed action:** retain low-level spatial evidence primitives and move
  the legacy orchestration out of recommended task paths. Explicitly select
  graph, coordinates, specimen boundaries and inference unit; reject or
  deprecate unsupported arguments. Do not infer that an unchecked third-party
  call fails on every supported version.
- **Completion evidence:** selected graph/coordinate use, disconnected specimen
  boundaries, parameter effects and dependency-specific behavior. Keep old
  import paths until the documented replacement is verified.

### T023: Dynamic exports can hide missing required APIs

- **Evidence:** root, QC, analysis and tools export helpers catch broad
  exceptions. Required names can disappear from dynamically built `__all__`,
  while checks that only iterate that same list still pass. Some adapter modules
  load during package initialization; optional dependencies use a mixture of
  eager, deferred and availability-gated loading. `spatial-deep` declares dependencies without an
  implementation consumer found in the inspected tree; the `all` extra omits
  some declared extras despite the README's former “everything” description.
- **Proposed action:** fix a small independent required-API contract; distinguish
  required-code errors from missing optional dependencies. Separate task-facing
  adapters, experimental ports and compatibility paths in documentation before
  reducing exports. Audit the unused `de_enrichment` fallback and reserved
  extras against release promises before removal; follow T003/T009/T010 for
  trace and utility namespace organization.
- **Completion evidence:** minimal-dependency import checks, intentional
  required-module failure detection, optional capability errors and old import
  compatibility. A dependency/search audit is not a startup benchmark, and
  this proposal does not promise a measured speed or installation-size gain.

---

## Resolved Triage Items

### T014: Proportion configuration field ownership (resolved 2026-11-12)

- One field/validator schema remains in `analysis.config.ProportionConfig`.
  The direct profile subclasses it and only overrides the historical plot list.
  This preserves both import paths and both default plot profiles without
  silently dropping workflow reporting fields from the direct configuration.
- `analysis.ProportionConfig` still resolves to the direct profile and is
  exported once. Direct objects can now enter `AnalysisWorkflowConfig.proportion`.
- New regression checks reproduced dropped fields, rejected workflow handoff
  and duplicate exports before the change (3 failed, 2 passed); the focused
  configuration/proportion/workflow suite passes after it. No commit created.
- This does not resolve T015 dispatcher mutation or extend any statistical
  design. T023's nonexistent DE fallback was removed, but broader required-API
  and optional-dependency behavior remains open.
