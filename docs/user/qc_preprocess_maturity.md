# QC And Preprocessing Maturity Plan

> **Current release boundary (documentation checked 2026-11-11):** QC and Preprocess are `REVIEW`,
> not `CORE`. A review bundle may be contract-complete while scientific
> superiority remains unvalidated. The locked acceptance contract and three
> real-project usability gates remain unchanged. Bounded Q1/Q2 research-task
> prototypes and necessary fixes may proceed under the [Roadmap](../roadmap/index.md);
> broader Analysis/Tumor expansion remains deferred.

The 2026-11-11 Stage A baseline covers all 83 required endpoint–dataset
bindings: 68 are not run and 15 have historical index rows whose artifacts are
missing. Historical PASS and FAIL states are preserved but none is a currently
verified PASS. The registry, full-head and maturity reports now fail closed on
missing, malformed, stale or source-unbound evidence. QC and Preprocess statuses
are calculated independently, while the shared real-project UX gate still
applies to both; this report does not promote Analysis.

Stage B adds strict sidecar persistence and H5AD readback verification for the
existing review/apply models. A deterministic synthetic engineering run saved,
read back and strictly reloaded linked QC/Preprocess evidence under
`validation_outputs/work/qc_preprocess_acceptance_20261111_stage_b_v1/`;
71 focused persistence, compact, canonical-example and policy tests passed.
This is engineering evidence only. It does not rerun any scientific endpoint,
supply missing labels, establish algorithm superiority or change the v1.2
acceptance thresholds. The run-local baseline and contract issues are under
`validation_outputs/work/qc_preprocess_acceptance_20261111_stage_a_v1/`.

Stage C adds an executed engineering/development checkpoint under
`validation_outputs/work/qc_preprocess_acceptance_20261111_stage_c_v1/`.
The engineering suite passed 692 tests with three skips; the final focused
acceptance/report-chain suite passed 66 tests. Candidate eligibility, exact
sensitivity variants, per-project UX coverage, versioned evaluation semantics
and input/code source-file hashes now fail closed. Three source-bound endpoint
artifacts were verified before their active index entries were replaced.

At Stage C the 83-binding state was 68 NOT_RUN, 12 MISSING_ARTIFACT, one
development-scoped PASS, one FAIL and one REVIEW. Mixology selector regret passed
all three exact preregistered variants; E-MTAB-2600 damage classification still
has zero damaged-cell recall; the scoped Kang doublet run remains REVIEW. These
runs do not establish independent performance or real-project usability. The v1.2
acceptance thresholds were not changed.

Stage D adds a controlled/PBMC engineering checkpoint under
`validation_outputs/work/qc_preprocess_acceptance_20261111_stage_d_v1/`.
Controlled QC passed input/policy engineering contracts, with scalability explicitly
simulation-only. Controlled Preprocess passed 19/19 execution checks and input/policy
contracts, while representative real-scale scalability remains BLOCKED. The canonical
PBMC3K run verified read-only review, exact retained counts, linked H5AD/bundle
persistence and repeat-run agreement for its 2,700-cell local engineering scope.
Nine source-bound artifacts were verified before activation: seven engineering PASS,
one BLOCKED and one SIMULATION_PASS_NOT_EXTERNAL.

At the Stage D checkpoint the 83-binding state was 65 NOT_RUN, 6 MISSING_ARTIFACT, eight PASS (seven
engineering and one Mixology development), one FAIL, one REVIEW, one BLOCKED and one
SIMULATION_PASS_NOT_EXTERNAL. All 12 available active artifacts were VALID then. The focused
Stage D regression suite passed 88 tests. QC, Preprocess and Analysis remain `REVIEW`,
and combined release remains `BLOCKED`; none of these engineering results establishes
independent scientific performance or real-project usability.

The subsequent P1/P2 corrective pass added checks for artifact, native-source, apply-output,
compact-identity, QC→PP-lineage, module-integrity, sensitivity-source and UMI-eligibility
issues. The later review below found residual gaps. Ten rebound artifacts were VALID before the index was
replaced; both candidate and activated report chains remained `BLOCKED` as expected. The
index SHA-256 at that checkpoint was `6722321e2e5912dd7b1d40bdc0894930a725ff3777f6a66582e521d8d9f359f9`.
This pass did not change the v1.2 contract or remove failed endpoints.

Stage E now separately distinguishes two kinds of evidence. Kang/Lee remain frozen-input
Q1 numerical/export replays only. The actual QC/PP apply→QC H5AD reload→PP apply→H5AD/bundle
reload→Q1 chain is recorded under
`validation_outputs/work/qc_preprocess_acceptance_20261111_stage_e_q1_handoff_v3/`.
Six preregistered variants completed with independent identity, counts, score-source,
denominator, pairing, effect and file-hash audits. All non-estimable effects were retained
and no policy was selected by Q1. The synthetic run proves engineering handoff only; its
invariant estimates do not establish scientific sensitivity or biological robustness.

The follow-up review fixes now validate each full-head/dataset status and duplicate
binding, apply module-local artifact integrity through maturity, compare the complete
RunEvidence before compacting, and support counts-only inputs with absent `X`.
H5AD array representations are normalized only for comparison; unknown or changed
content is preserved with a reason, without relaxing strict export validation.
The final focused regression suite passed 242 tests. No persistence schema or scientific
threshold changed.

Three PBMC artifacts had become stale after the canonical example changed. A fresh
canonical run, repeat, H5AD readback and source/hash audit replaced those three bindings;
the old index and runs remain intact. The input/representation and policy execution
endpoints passed. However, observed full-expression densification in
`preprocess/hvg/core.py::_diagnose_input_for_hvg` makes the PBMC scalability endpoint
**FAIL**: both applies converted a 2,700 × 32,738 sparse matrix to dense, in addition to
the permitted 2,000-feature discovery matrix. This was measured, not inferred from
the final sparse storage. The final run took 14.03 seconds and peaked at 2,217,410,560
bytes on this host for the canonical run plus repeat; these are not portable benchmarks.

The current 83-binding state is **65 NOT_RUN, 6 MISSING_ARTIFACT, 7 PASS (six engineering
and one development), 2 FAIL, 1 REVIEW, 1 BLOCKED and 1 SIMULATION_PASS_NOT_EXTERNAL**.
All 12 available artifacts validate, including the explicit failures. The current
index/hash and report chain are recorded in
`validation_outputs/work/qc_preprocess_acceptance_20261111_review_fixes_v3/execution_summary.json`.
The initial environment startup failure and first dense-expansion audit failure are
preserved in `.../qc_preprocess_acceptance_20261111_review_fixes_v1/`.
The intermediate v2 run/index is also retained; v3 reran the canonical path after
the final reload/compact repair and is the current evidence source.
QC/Preprocess remain REVIEW and combined release BLOCKED. A bounded fix and rerun of
the HVG diagnostic is the next engineering action; independent scientific and three-project
UX acceptance remain incomplete.

The P0 dataset portfolio is an additional fail-closed gate. Its accessions,
download/license boundaries, metadata requirements, and preregistered metrics
are maintained in [Validation Dataset Portfolio](validation_dataset_portfolio.md).
Availability is not validation: every required dataset-specific endpoint must
have an intact `RunEvidence` artifact before QC or Preprocess can become `CORE`.

Count-validation, policy-fingerprint and notebook-resume repairs now have scoped
real-data execution/handoff acceptance on the local Moncada author-filtered input.
The fixed GSE236581 application, unchanged-entrypoint Lee CRC reuse, current-source
Kang replay and Gaussian-null checks add their stated numerical and reuse evidence.
They do not validate QC/annotation accuracy or close the full scientific or the
three locked real-project usability gates. Local Moncada/Lee source identity
against official matrices remains unverified. Current artifact availability and the bounded initial-preview checklist
are maintained in the [roadmap](../roadmap/index.md#initial-usable-preview).

This page started as a QC/preprocess maturity plan and now also records
nearby module maturity context. For the compact current module map and
documentation source-of-truth hierarchy, see `module_features_and_plan`.

QC and preprocessing should become the first benchmark modules for
scLucid. They define the user's trust in the rest of the workflow: if
filtering, normalization, feature selection, and graph construction are
not explainable, the later annotation and tumor modules cannot be
trusted.

## Current Maturity Assessment

The table below is a snapshot of where each module stands today. It
should be updated as modules move through the maturity gates described
later in this document.

| Area | Current Level | What Works Now | Main Gaps |
|----|----|----|----|
| QC | **REVIEW; scientific core withheld** | Read-only `DecisionCard`, sample-level fail-closed gate, four candidate families, separate evidence heads, fingerprinted policy execution | Independent blinded labels, real miQC/SampleQC adapters, passing grouped-bootstrap superiority gate, all three real-project UX runs |
| Preprocessing | **REVIEW; scientific core withheld** | Four-space representation contract, simple baseline executor, controlled mixology held-out regret gate, integration Pareto review | External tumor-project method ranking, leave-one-project-out validation, all three real-project UX runs |
| Analysis | **Bounded Q1/Q2 prototype work** | Existing workflows, Q1 sample-feature APIs/project example, non-tumor control and paired CRC application | Independent scientific evaluation and broader task coverage; no maturity promotion from a development application |
| Marker Resources | Strong architectural direction | Unified `Manager`, human/mouse registry resources, tissue/tumor marker views, artifact/program/tumor routing, curation SOP | Source provenance at scale, mouse tissue/tumor parity, atlas-derived marker review |
| Tumor Module | **Bounded Q1/Q2 prototype work** | Existing CNV, malignancy, TME, therapy, and heterogeneity code remains callable for compatibility | Validate task-relevant identity/program/ecosystem outputs; defer unrelated expansion |
| Plotting | Useful foundation | Publication-style themes and domain plots | Task-linked figures with correct units, denominators, effects, uncertainty and source data |
| Tools / Evidence Modules | Expanding tumor support | Python-facing wrappers, bulk deconvolution, bulk/spatial clean-room utilities, R parity scaffolds | Selective method validation, dependency isolation, bulk/spatial tumor use cases |
| Documentation / Examples | Scoped real-data execution and reuse accepted | Four canonical notebooks with restart/stale-output checks; explicit Q1 `# %%` example; GSE236581 application and Lee reuse | Installed-wheel notebook/Q1 replay and ordinary site generation passed; retain full style/strict-docstring limitations and broader scientific gates |

## Target State

The target is not simply "more functions". A mature QC or preprocessing
module should satisfy five standards:

- stable public entrypoints for workflow, simple API, and advanced usage
- explicit AnnData input and output contracts
- review summaries that explain recommendations, applied parameters, and
  user overrides
- real-data golden-path validation on PBMC and tumor datasets
- clear docs and examples that match the maintained code path

The maintained code path is a light-dependency default with optional
enhancements. Defaults should not require R, scVI-tools, Scanorama,
DoubletDetection, or other heavy extras. Those methods remain supported
as explicit opt-in extensions when the dataset and environment justify
them.

## QC As The First Benchmark Module

QC should answer five user questions:

1.  What thresholds were recommended?
2.  Why were they recommended?
3.  What was actually applied?
4.  What biological or technical risk remains after filtering?
5.  What exactly is safe to hand off to preprocessing, and which cells
    must remain in review or sensitivity records?

Required QC outputs:

- `adata.obs` metrics such as `n_genes_by_counts`, `total_counts`, and
  `pct_counts_mt` when available
- low-quality and doublet flags
- `adata.uns["sclucid"]["qc"]["workflow_config"]`
- `adata.uns["sclucid"]["qc"]["review_summary"]`
- `review_summary["policy_flow"]` describing profile -\> threshold
  proposal -\> biological-risk scoring -\> policy choice -\> reviewer
  table -\> optional apply
- `review_summary["doublet_evidence_summary"]` with prediction rates,
  score ranges, doublet risk metadata, and external-evidence notes when
  present
- `review_summary["ambient_evidence_summary"]` with ambient risk,
  correction status, counts-layer contract, `cell_probability`, and
  `ambient_fraction` availability
- `review_summary["post_annotation_qc_review"]` with retained
  stress/ambient/high-MT/doublet signals stratified by annotation and
  sample when labels are available
- `review_summary["qc_benchmark_scorecard"]` summarizing threshold,
  doublet, ambient, retention, and post-annotation sensitivity evidence
- `review_summary["qc_handoff_readiness"]` declaring the recommended
  preprocessing counts layer, retained decision columns, review/sensitivity
  cell fractions, downstream safe-to-continue flags, and blockers
- optional report sidecars under the configured `save_dir`

QC reporting boundary:

- `scLucid.qc.generate_qc_report` is implemented in the reporting layer
  and exported from `scLucid.qc.reporting`.
- Filtering code stays focused on cell filtering. Threshold recommendation
  lives in `scLucid.qc.policy.thresholds`, and report generation lives in
  `scLucid.qc.reporting`.

QC entries that can usually be compacted after review sidecars are
exported:

- detailed benchmark payloads duplicated inside `review_summary`
- doublet diagnostic parameter/evidence payloads when exported tables
  exist
- raw recommendation objects when applied/original configs and review
  summaries are retained

QC hardening tasks:

- keep `recommend_qc_policy` as the canonical read-only first screen and
  `apply_qc_policy` as the explicit execution entrypoint
- keep `run_qc`, `run_standard_qc`, and `recommend_intelligent_qc` callable
  for compatibility, step control, or sensitivity analysis, without presenting
  them as the scientific decision surface
- keep ambient RNA correction diagnostic-only by default, but support
  explicit external CellBender/SoupX/DecontX-style result registration
  into canonical obs columns and the ambient layer contract
- make user overrides explicit in the review summary
- make the threshold `decision_table` reviewer-readable with
  recommended, applied, source, confidence, evidence, review-required
  status, affected cells, biological guardrails, strategy rank,
  recommended-policy status, and risk note
- keep doublet benchmark evidence connected to normal QC reports through
  `doublet_evidence_summary`, rather than requiring users to inspect raw
  doublet parameter payloads
- keep `qc_handoff_readiness` as the QC-to-preprocess contract so real
  projects can distinguish removed cells, review-required cells,
  sensitivity-only cells, and tumor-fragile states before preprocessing
- treat the former QC evidence package as exploratory work under
  `validation_outputs/work/qc_evidence_package/`; only explicitly bound
  endpoint evidence under `validation_outputs/current/` can affect maturity
- test tumor-aware behavior on PDAC data where high mitochondrial
  content may be a warning rather than an automatic removal criterion
- test edge cases: missing mitochondrial genes, single-sample data,
  small cell counts, sparse matrices, and absent `sampleID`
- maintain real-data evidence runners under `validation/qc/` for
  threshold comparison, tumor biological fidelity, doublet evidence, and
  ambient/empty droplet contracts

Current QC evidence status:

- Auditability and execution contracts are implemented, but contract
  completeness is not scientific validation.
- Lin 2020 is a development failure-control dataset, not a high-quality lockbox:
  `GSM4679533` has a catastrophic joint pattern and must be blocked.
- Existing tumor marker/program retention results are proxy evidence only and
  cannot establish correct cell-level QC labels or superiority.
- Kang 2018 supports a limited doublet calibration question, mainly for
  genotype-detectable multiplets; doublets remain a separate review head.
- Public mixology supplies cross-protocol cell-line identity truth for
  preprocessing fidelity. Its released objects were already sample-QC filtered,
  so they are not used as low-quality-cell truth.
- Ambient RNA remains `NOT_EVALUABLE` without appropriate source evidence and
  is never converted into an automatic cell-deletion pass.

## Preprocessing As The Second Benchmark Module

Preprocessing should answer four user questions:

1.  Which expression layer was used at each step?
2.  Why were HVG, PCA, neighbors, and batch-correction parameters
    chosen?
3.  Was biological signal protected from over-correction?
4.  Is the output ready for clustering and annotation?

Required preprocessing outputs:

- authoritative `adata.layers["counts"]`
- full-gene `adata.layers["normalized_full"]` and `adata.raw`
- `adata.var["discovery_feature"]` or the recorded discovery-feature key
- `adata.obsm["X_pca"]`
- neighbors graph and `adata.obsm["X_umap"]` when graph steps run
- `adata.uns["sclucid"]["preprocess"]["workflow_config"]`
- `adata.uns["sclucid"]["preprocess"]["review_summary"]`

The preprocessing review summary should include both a compact
`layer_transition_summary` and a row-wise `layer_transition_table` so a
reviewer can inspect each step's input layer, output slot, `adata.X`
semantics, `adata.raw` semantics, review-required status, and risk note.

Preprocessing entries that can usually be compacted after the handoff to
analysis:

- normalization/HVG/scaling/integration diagnostic dictionaries once
  their summaries are in `review_summary`
- large integration evaluation payloads and temporary
  intelligent-preprocess recommendation details after sidecar export
- redundant layer statistics when counts, normalized layer, PCA,
  neighbors, and review summary are retained

Analysis entries that can usually be compacted before long-term storage:

- full DE, enrichment, proportion, and annotation-review tables after
  exporting them to sidecar files
- intermediate clustering-resolution grids after the chosen cluster
  labels and review summary are retained

Preprocessing hardening tasks:

- keep `recommend_preprocess_policy` and `apply_preprocess_policy` as the
  canonical review/apply entrypoints; retain `run_preprocessing` for compatibility
- make layer transitions explicit in the review summary
- make HVG selection evidence inspectable
- keep regression and batch correction opt-in by default, and document
  when to enable them
- document when to skip regression and why persistent HVG subsetting is not
  part of the four-space policy path
- keep `scanpy.external.pp.scran_normalize` as the only supported
  optional scran path; avoid custom rpy2/Bioconductor execution branches
- warn when tumor data are batch-corrected in a way that may remove
  malignant, clone, patient, or microenvironment signal
- test small datasets where PCA components and neighbors must be clipped
  safely
- maintain real-data evidence runners under
  `validation/preprocess/` for layer contracts, HVG
  marker/program preservation, batch-correction diagnostics, and graph
  handoff stability

## Recommended Implementation Order

1.  Freeze the minimal shared contract. Keep `adata.uns["sclucid"]`,
    review summary envelopes, and canonical keys stable before
    refactoring internals.
2.  Stabilize QC. Run PBMC and PDAC slices, then fix every unclear
    threshold, warning, or report field discovered by those runs.
3.  Stabilize preprocessing. Use the QC output as input, then harden
    normalization, HVG, PCA, neighbors, and optional integration until
    the handoff to analysis is predictable.
4.  Develop the bounded Q1/Q2 examples alongside relevant reliability work;
    use their demonstrated failures to prioritize fixes. This does not waive
    invalid-input/design blockers or the full QC/preprocess release gates.
5.  Build the combined QC/preprocess evidence package from the
    stabilized review summaries, then run it inside active real projects
    as an acceptance loop. Every mismatch between reviewer output and
    analyst expectation should become a contract, default, or document
    improvement.

## Definition Of Done For A Module

A module can be treated as contract-complete when all of the following are
true. It becomes scientific `CORE` only after the additional locked acceptance
contract and real-project usability gates pass:

- the workflow entrypoint passes lightweight tests
- at least one real-data golden path exercises the module
- public examples cover workflow and simple API use
- docs explain default behavior, override behavior, and review artifacts
- review summaries contain enough evidence for another analyst to audit
  the run
- output can be serialized to `.h5ad` after compacting heavy artifacts
- known limitations are documented rather than hidden

## Suggested Test Tiers

- smoke tests: imports, public API availability, config construction
- unit tests: threshold logic, layer selection, HVG behavior, edge cases
- lightweight integration: synthetic or small AnnData through the full
  module
- golden path: PBMC and PDAC subsets with saved artifacts
- project acceptance: active real-world datasets with biological
  plausibility review
