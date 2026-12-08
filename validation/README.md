# scLucid Validation And Research-Task Pilots

This directory contains benchmark scaffolds for turning local real datasets into
reviewable evidence. The goal is not to prove that every default is optimal.
The goal is to make each QC and preprocessing decision inspectable, comparable,
and biologically defensible.

The accession-level source of truth for QC, Preprocess, and current Analysis
validation is `validation/dataset_evidence_registry.json`. Run
`validation/build_dataset_evidence_registry_report.py` to audit acquisition,
license, metadata, and executed-endpoint readiness. A registered or downloadable
dataset is never counted as a scientific pass.

The complete QC release gate is defined in
`docs/user/qc_full_validation_protocol.md`. It uses 13 independent evidence
heads and exact endpoint/dataset bindings. Generate the deterministic mechanism
and engineering controls with
`validation/qc/generate_controlled_qc_truth_suite.py`, verify review/apply
contracts with `validation/qc/run_controlled_qc_contract_benchmark.py`, and
build the no-score head readiness report with
`validation/qc/build_full_qc_validation_report.py`. Simulation-only and
contract-only outcomes never satisfy an external scientific endpoint.

`validation_outputs/current/` is the canonical generated release-gate evidence tree.
Legacy and exploratory runners write to `validation_outputs/work/`; that tree is
not release evidence, but source-bound pilot and sensitivity artifacts are not
automatically disposable. A result enters `current/`
only through an explicit evidence-run binding and a regenerated maturity gate.

Dated research-task pilot directories can retain source-bound local execution
evidence without release promotion. Their manifest, source hashes, output files
and stated scope must be checked together. Do not delete them as disposable
`work/` output or treat their existence as a scientific release pass. Missing
indexed release artifacts are an availability gap, not permission to recreate
PASS labels from metric snapshots. Current availability is recorded in the
[roadmap](../docs/roadmap/index.md#current-evidence-availability).

## Research-task pilots

- [GSE236581 full-gene preparation](analysis/prepare_gse236581_pseudobulk.py) streams
  the original complete matrix into 30 T-cell sample aggregates for the frozen
  15-patient cohort. It retains all 36,027 source genes and verifies full-library
  and prior GZMA/PRF1 sums without copying a cell matrix. The
  [Q04→Q07 runner](analysis/run_gse236581_expression_chain.py) executes the paired
  logCPM model, explicit directional Hallmark ORA, complete-repeat cache reuse,
  and the prespecified coverage revision. It independently checks coefficients,
  intervals, P/BH q and enrichment against sample counts and tested backgrounds.
  Evidence is under `validation_outputs/work/q04_q07_gse236581_20261203/`;
  this is development evidence, without release promotion or mechanism validation.

- [Q16 Kang development runner](analysis/run_kang_q16_pilot.py): eight
  donor-held-out CD4 folds with training-only gene selection, no-change and
  donor-mean baselines, and an adapted official scGen backend. Separate
  `prepare`, `fit`, `evaluate` and `verify` stages retain source/checkpoint
  identities and frozen response errors. The
  [protocol and results](../docs/roadmap/Q16_KANG_DEVELOPMENT_PILOT.md) describe
  the known-stimulus scope, compatibility bridge and capture confounding.
  Evidence is under `validation_outputs/work/q16_kang_pilot_20261203/`.
  This pilot does not add public Q16 support or scientific release evidence.

The N1–N5 program runners now live in `validation/tumor/` (moved from `scripts/`
on 2026-11-12): `validate_malignant_programs.py`, `validate_joint_meta_programs.py`,
`validate_program_handoff.py`, `validate_program_project_reuse.py`,
`validate_program_stability.py` and `summarize_program_stability.py`.
Current invocation examples are maintained in [Tumor API](../docs/api/tumor.md).
Historical manifests/phase records keep original source paths and hashes; the
move does not regenerate evidence or establish exact-source replay of older runs.

- [Q1 project example](../examples/02_key_api/q1_composition_state.py): requires
  an explicit specification, reviewed H5AD input and real precomputed state
  scores. The [Kang runner](analysis/run_q1_kang_pilot.py) was replayed against
  current source in `validation_outputs/initial_preview_20261005/step4/kang_replay/`;
  its `verification.json` and `q1_results/run.json` bind that execution. The older
  `validation_outputs/q1_kang_20260925_final/` remains historical. This is non-tumor
  execution/numerical-agreement evidence,
  not isolated treatment causality or tumor performance.
- [GSE236581 metadata preparation](analysis/prepare_q1_gse236581.py): joins
  original metadata and GEO stage/tissue records without inventing clinical
  eligibility. The verified output manifest is
  `validation_outputs/gse236581_q1_preparation_20260925_verified/preparation.json`.
  Clinical selection and the original frozen analysis design are separate in
  `validation_outputs/gse236581_q1_design_20260925/study_design.json`.
  Neither metadata preparation nor a matrix-header check validates expression
  counts, QC decisions or biological effects.
- [GSE236581 expression preparation](analysis/prepare_gse236581_expression.py)
  streams the entire matrix, verifies coordinates/values/gzip and barcode order,
  and computes full-feature library sums before extracting the frozen GZMA/PRF1
  score. Its two-gene H5AD is a **score subset, not a full preprocessing input**.
  [The application runner](analysis/run_q1_gse236581.py) executes the fixed
  15-patient composition and separate T-lineage expression contrast with numeric
  references, patient omissions, pseudocount and coverage sensitivity, tables
  and figures. Completed evidence is in
  `validation_outputs/initial_preview_20261005/step3/acceptance.json` and
  `step3/q1_application/complete_final/verification.json` under that run root.
  Both counts and detected-feature totals agree with author metadata for all
  975,275 cells; this is input consistency, not independent biological truth.
- [Real notebook foundation runner](analysis/run_preview_foundation.py) runs
  the canonical four notebooks on local Moncada counts, pauses for explicit
  annotation review and resumes from the saved checkpoint. Its `step2` acceptance
  covers counts/metadata preservation, reruns and stale-result rejection.
  Author-filtered inputs and reference-assisted annotation do not measure QC
  or annotation accuracy; official source-matrix identity remains unverified.
- [Lee CRC reuse](analysis/run_q1_lee_reuse.py) executes the unchanged Q1 project
  example on 10 paired tumor/adjacent-normal patients (20 samples, 39,197 cells).
  All 12 result rows, seven finite joint-BH tests and five non-estimable rows are
  retained, together with all 120 patient-omission results. Evidence is under
  `validation_outputs/initial_preview_20261005/step4/lee_reuse/`. This is workflow
  reuse, not therapy replication or verification of author annotations; official
  source-matrix identity remains unverified.
- [Q1 estimator checks](analysis/check_q1_estimators.py) freeze a Gaussian null
  simulation before execution, compare all effects/intervals/p-values with an
  independent reference and retain degenerate/insufficient-pair states. They
  test the specified assumptions and contracts, not tumor-data performance. The
  fixed 1,000 simulations yielded 59 rejections at alpha 0.05 and 941 intervals
  covering the null; exact Monte Carlo intervals and every replicate are retained
  under `validation_outputs/initial_preview_20261005/step4/estimator_checks/`.

These paths are relative to the repository root. Task definitions and scientific
limits belong in the [claim map](../docs/CLAIM_EVIDENCE_MAP.md); the
[roadmap](../docs/roadmap/index.md) owns the remaining acceptance work.

## Dataset Evidence Map

| Dataset | QC evidence | Preprocess evidence | Why it matters |
|---|---|---|---|
| `pbmc3k` | Fixed-threshold baseline, fast smoke path | Layer contract, Scanpy-style baseline | Shows the default path behaves on a familiar non-tumor dataset. |
| `lin2020.pdac` | Tumor-aware QC, sample retention bias | Tumor marker preservation, PDAC golden path | First tumor case for high-mito/high-stress warnings and malignant/TME signal preservation. |
| `schlesinger2020.pdac` | Tumor-aware generalization, single-sample behavior | Tumor marker preservation | Prevents the PDAC claim from depending on one fixture. |
| `moncada2020.pdac` | Patient-aware tumor generalization | Tumor structure and annotation preservation | Adds a multi-patient PDAC silver-standard cohort without treating author labels as QC truth. |
| `zilionis2019.nsclc` | Tumor/blood retention, cell-type retention | TME marker/state preservation | Second cancer type with paired blood control and author labels. |
| `lee2020.crc` | Tumor/normal retention, patient-level retention bias | Patient-aware integration diagnostics, marker preservation | Large patient-diverse tumor dataset for retention and overcorrection evidence. |
| `baron2016.pancreas` | Normal reference | Donor batch diagnostic, integration risk | Tests whether scLucid recommends correction conservatively instead of flipping a default switch. |
| `kang2018.pbmc` | Demuxlet singlet/doublet/ambiguous evidence | Donor/stimulation-aware preprocessing | Makes doublet claims measurable and perturbation structure visible. |
| `public_mixology` | Controlled mixture context; not low-quality-cell truth | Cross-protocol cell-line identity preservation | Provides external identity truth across 10x, CEL-seq2, and Drop-seq without treating post-QC cells as QC failures. |
| `cellbender_tiny` | Ambient RNA and empty-droplet diagnostic contract | Not a preprocess benchmark | Tiny fixture for ambient diagnostic plumbing, not biological performance claims. |

## Phase 2 QC Benchmark

Exploratory outputs live under `validation_outputs/work/qc_*` and may eventually
feed a reviewed QC evidence package. They are not release evidence by default:

- `qc_evidence_package/qc_source_data.tsv`: unified QC source-data
  table with harmonized panels (`2A` ambient contract, `2B` threshold decision
  quality, `2C` tumor program fidelity, `2D` doublet evidence, `2E`
  reviewer-facing tumor narrative).
- `qc_evidence_package/qc_claim_scorecard.tsv`: claim-level evidence status for
  QC auditability, tumor-aware biological fidelity, doublet calibration,
  ambient diagnostic contract, and dataset coverage.
- `qc_evidence_package/qc_evidence_report.md`: compact reviewer-oriented report
  that states which claims are supported, partial, or contract-only.
- `adata.uns["sclucid"]["qc"]["review_summary"]["data"]["qc_handoff_readiness"]`:
  QC-to-preprocess contract with the recommended counts layer,
  review/sensitivity cell fractions, decision-column availability,
  safe-to-continue flags, blockers, and required downstream handling.
- `qc_workflow_decision_table.tsv`: reviewer table with recommended, applied,
  source, confidence, evidence, review_required, affected_cells,
  biological_guardrail, strategy_rank, recommended_policy,
  strategy_composite_score, decision_narrative, and risk_note.
- `retention_marker_fidelity.tsv`: retention rate, sample retention bias,
  cell-type retention bias, marker fidelity before/after QC.
- `qc_strategy_scorecard.tsv`: policy-level scorecard for overall retention,
  stratified retention fairness, marker fidelity, tumor mt-removal safety, and
  composite rank.
- `tumor_program_retention.tsv`: malignant/TME marker and program retention in
  PDAC, NSCLC, and CRC.
- `tumor_qc_strategy_scorecard.tsv`: tumor-aware biological fidelity scorecard
  that flags high-mt removed cells carrying tumor/stress/proliferation signal.
- `tumor_qc_biological_fidelity_narrative.tsv`: reviewer-facing dataset/strategy
  narrative with recommended-policy status, strategy rank, high-mt signal,
  worst retained group, review-required status, and decision rationale.
- `qc_doublet_evidence/doublet_evidence.tsv`: Scrublet, pyscdblfinder,
  algorithm-plus-heuristic fusion, transparent heuristic fallback, and demuxlet
  overlap metrics.
- `qc_ambient_evidence/ambient_evidence.tsv`: ambient/empty-droplet diagnostic
  contract summary.
- `adata.uns["sclucid"]["qc"]["review_summary"]["data"]["doublet_evidence_summary"]`:
  report-layer doublet summary with prediction rates, score ranges,
  heterotypic/homotypic risk metadata, and external-evidence notes.
- `scdblfinder_python_vs_r_reference.tsv`,
  `scdblfinder_python_vs_r_reference_by_group.tsv`, and
  `scdblfinder_python_vs_r_disagreement_cells.tsv`: same-cell parity between
  scLucid's `pyscdblfinder` path and Bioconductor scDblFinder reference output.
- `scdblfinder_python_vs_r_seed_stability.tsv`,
  `scdblfinder_python_vs_r_group_stability.tsv`, and
  `scdblfinder_python_vs_r_full_group_concentration.tsv`: random-seed stability
  and donor/sample/cell-type concentration diagnostics for Python/R
  scDblFinder disagreements.
- `doublet_threshold_calibration.tsv`: demuxlet-grounded score-threshold scan
  for methods with continuous scores, used to diagnose high-AUC/low-recall
  behavior such as conservative Scrublet defaults.
- `doublet_algorithm_weight_recommendation.tsv`: demuxlet-grounded comparison
  of algorithm-only versus algorithm-plus-heuristic fusion rows across candidate
  `algorithm_weight` values. This table is the evidence surface for whether
  scLucid should keep the default 0.7 weight, favor algorithm-only behavior, or
  require manual review for a dataset.
- `doublet_benchmark_report_summary.json`: compact best-method, Python/R
  parity, disagreement-group, threshold-calibration, and algorithm-weight
  payload that can be attached to
  `adata.uns["sclucid"]["qc"]["doublet_benchmark_evidence"]` for normal QC
  reports.

Minimum credible Phase 2 comparisons:

- Scanpy fixed threshold.
- Seurat-style fixed threshold.
- scLucid adaptive recommendation.
- scLucid tumor-aware recommendation for tumor datasets.
- Doublet baselines on `kang2018.pbmc`, with `ambs` reported separately from
  singlet/doublet metrics.

Current claim-scorecard interpretation:

- QC decision auditability: supported by threshold decision tables across the
  local benchmark inventory.
- Tumor-aware biological fidelity: supported as a marker/program-retention
  proxy across PDAC, NSCLC, and CRC.
- Doublet calibration: supported on Kang demuxlet with review required because
  demuxlet mainly validates genotype-detectable donor doublets.
- Ambient diagnostics: contract-only until a full raw 10x ambient benchmark is
  added.

## Phase 3 Preprocess Benchmark

The controlled mixology gate is implemented in
`validation/preprocess/run_mixology_preprocess_benchmark.py`. It evaluates the
actual selected policy by leaving out each protocol in turn, and keeps
integration objectives separate on a Pareto evidence surface. Passing this
controlled task does not satisfy the real-project release gate.

Exploratory outputs live under `validation_outputs/work/preprocess_*` and may
eventually feed the preprocess evidence package:

- `layer_contract_report.tsv`: layer transition table for counts, normalized,
  log, scaled, PCA, neighbors, UMAP, and `.raw` semantics.
- `hvg_marker_preservation.tsv`: standard HVG, custom marker/program masks,
  direct/union/intersection/auto choices, semantic protected-auto, and
  budget-preserving retained marker/program genes.
- `hvg_strategy_summary.tsv` and `hvg_set_overlap.tsv`: strategy-level marker
  fidelity, program retention, HVG budget, and overlap diagnostics.
- `batch_clustering_stability.tsv`: no-correction vs opt-in correction
  diagnostics, biological conservation, marker fidelity, and overcorrection
  warnings.
- `batch_method_comparison.tsv`: no correction, Harmony, BBKNN, and scVI
  method status plus batch mixing and biological conservation metrics.
- `inference_semantics_guardrails.tsv`: handoff checks that downstream
  DE/proportion outputs are marked exploratory/descriptive/inferential.

Minimum credible Phase 3 comparisons:

- scLucid standard preprocessing with no integration.
- scLucid diagnostic-only integration recommendation.
- Opt-in Harmony on batch-heavy datasets when available.
- Scanpy standard workflow baseline.

## Combined Evidence + Real-Project Feedback Loop

The next evidence milestone is a combined QC/preprocess evidence package. It
should consume the stable review-summary contracts rather than re-derive meaning
from raw workflow internals:

- QC contributes threshold decisions, retention/tumor/doublet/ambient evidence,
  `qc_handoff_readiness`, and claim-level status.
- Preprocess contributes layer contracts, HVG preservation, batch/graph
  diagnostics, `analysis_handoff_readiness`, and downstream-use safety flags.
- Real-project acceptance runs should record where the contract was clear,
  where analysts still needed manual interpretation, and which defaults caused
  avoidable review churn.

## Analysis Inference Contract Evidence

`validation/analysis/run_inference_contract_benchmark.py` is the executable
checkpoint for sample, condition, experimental-unit, paired-block, contrast,
and covariate semantics. It writes generated artifacts under
`validation_outputs/work/analysis_inference_contract/` and includes SHA-256 input
provenance in its manifest.

The Kang2018 PBMC path derives one pseudobulk observation per
`donor × condition`, counts eight paired donors as the independent units, and
uses raw counts for gene-level pseudobulk. The Lin2020 PDAC path is evidence for
safe refusal: its single condition and empty cell-type labels are recorded as
BLOCKED instead of being replaced with synthetic metadata.

```bash
python validation/analysis/run_inference_contract_benchmark.py \
  --data-dir /path/to/scLucid/data
```

## First Scripts

Run these lightweight manifest builders before writing heavier benchmarks:

```bash
python validation/qc/build_qc_benchmark_manifest.py
python validation/preprocess/build_preprocess_benchmark_manifest.py
python validation/qc/run_threshold_benchmark.py
python validation/qc/run_tumor_biological_fidelity_benchmark.py
python validation/qc/run_doublet_evidence_benchmark.py
python validation/qc/run_ambient_evidence_benchmark.py
python validation/preprocess/run_layer_contract_benchmark.py
python validation/preprocess/run_hvg_marker_preservation_benchmark.py
python validation/preprocess/run_batch_correction_diagnostic_benchmark.py
python validation/preprocess/run_graph_stability_benchmark.py
python validation/qc/build_qc_evidence_package.py
python validation/preprocess/build_preprocess_evidence_package.py
python validation/qc_preprocess/build_qc_preprocess_evidence_package.py
```

They verify metadata readiness and write disposable dataset/strategy/Figure-panel
plans under `validation_outputs/work/`. The executable runners then add the first
real-data evidence tables for QC threshold decisions, tumor biological
fidelity, demuxlet-grounded doublet evidence, ambient/empty-droplet contracts,
preprocessing layer contracts, HVG marker/program preservation, and
batch-correction diagnostic recommendations, plus PCA/neighbor/cluster handoff
stability evidence.

## Frozen real-data research chains (2026-12-03)

`analysis/run_core_research_cases.py --output NEW_DIRECTORY` replays Lee CRC and
GSE236581 through the current v0.2 graph, independent count/CLR/score and paired
statistic checks, exact repeat reuse, explicit 20/50-cell revisions and source-bound
review exports. It verifies saved input/output hashes and preserves historical
runs. [Scope and remaining gaps](../docs/roadmap/CORE_RESEARCH_CHAINS.md) distinguish
Q03/Q06 application from the unexecuted full-gene mechanism branch. Current local
evidence: `validation_outputs/work/core_research_chains_20261203/final/`.
