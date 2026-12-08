# scLucid Examples

This directory contains runnable scripts and project-style notebooks organized by
**analysis layer**. The examples are meant to demonstrate how the same scLucid
contracts can serve users with different levels of control.

The layers share analytical functions and matrix conventions. Workflow scripts
write module-level review summaries; the canonical notebooks preserve explicit
QC and annotation decisions and upstream stage identities. See
[`03_notebooks/README.md`](03_notebooks/README.md) for their handoff and rerun rules.

## Recommended Path Through the Examples

Install `scLucid[analysis,de]` for the canonical notebook defaults (or
`pip install -e ".[analysis,de]"` from the working checkout). Optional integration,
CNV and other backends have separate extras; see the
[installation guide](../docs/user/installation.md).

| User need | Start here | Why |
|---|---|---|
| Recommended first screen | `02_key_api/qc_preprocess_review.py` | Uses the four-action read-only review → explicit apply contract. |
| Compatibility pipeline | `01_workflow/basic_pipeline.py` | Preserves the previous QC → preprocessing → analysis entrypoint during migration. |
| Cell-by-cell project analysis | `03_notebooks/Step1-Data_preprosessing.ipynb` then Step2–4 | Inspect parameters and diagnostics, select results and resume from stage outputs. |
| Annotation review | `03_notebooks/Step2-Celltype_annotation.ipynb` | Inspect markers and annotation choices, with optional malignancy evidence. |
| Reviewed identity → composition DAG | [research_identity.py](02_key_api/research_identity.py) | Apply supplied Q01/Q02 reviews, retain uncertainty and compare Q03 compositions without state scores. |
| Reviewed identity → malignancy candidates DAG | [research_malignancy.py](02_key_api/research_malignancy.py) | Carry a source-bound Q01 review into actual CNV/signature and marker evidence, retaining missing evidence and mandatory Q02 review. |
| Pseudobulk DE → gene-set interpretation DAG | [research_expression.py](02_key_api/research_expression.py) | Carry Q04 tested-gene scope and source inference into Q07 ORA, including empty selections. |
| Spatial organization within sections | [research_spatial.py](02_key_api/research_spatial.py) | Inspect section-local graphs and feature autocorrelation, retain patient support and exercise an empty-graph sensitivity. |
| Patient-level outcome association | [research_outcomes.py](02_key_api/research_outcomes.py) | Synthetic Q06 → explicit index cohort → adjusted continuous, binary and Cox association; missingness, exact reuse and an effect-increment revision. |
| Real trajectory methods and limited comparison | [research_trajectory.py](02_key_api/research_trajectory.py) | Installed R Monocle3/Slingshot; frozen signal/null inputs, full lineage/NA, exact reuse and explicit sensitivity revision. No method ranking. |

## 00_data_io/ — Input Preparation

For users who need to turn raw files into a scLucid-ready AnnData before running
any workflow.

| Script | Current role |
|---|---|
| `prepare_data.py` | Data I/O reference for 10x inputs and existing `.h5ad` objects. It is not the canonical workflow example and should not define package policy. |

## 01_workflow/ — One-Call Baselines

For **beginners and standard projects**. Load data, configure, run.

| Script | Current role |
|---|---|
| `basic_pipeline.py` | Compatibility minimal end-to-end example: QC → preprocess → cluster → annotate in one call. |
| `plugin_development.py` | Extension reference. It should not imply arbitrary registered plugins are executed by `run_custom_analysis()` unless the package implements that registry bridge. |

**When to use**: You have a standard dataset and want a reproducible first pass.
**Primary APIs**: `scl.run_pipeline()`, `scl.qc.run_standard_qc()`, `scl.pp.run_preprocessing()`, `scl.al.run_standard_analysis()`.

Workflow examples use the maintained light-dependency QC/preprocess path. R
bridges, ScDblFinder wrappers, CellBender/SoupX/DecontX, and project-level
ambient RNA correction are not part of these defaults.

## 02_key_api/ — Composable, Reviewable Steps

For **analysts who need control**. Inspect, tweak, or replace individual stages.

| Script | Current role |
|---|---|
| `qc_preprocess_review.py` | Canonical DecisionCard/QCPolicy/PreprocessPolicy/RunEvidence example. |
| `qc_step_by_step.py` | Manual QC teaching example. It should be paired with a manual review finalizer before being used as a project template. |
| `preprocess_step_by_step.py` | Manual preprocessing teaching example. It preserves full-gene `counts`/`normalized_full`, limits scaling to the temporary discovery matrix, and writes a review contract. |
| `intelligent_qc.py` | Read-only DecisionCard context-sensitivity example; candidate impacts are not a scalar quality score. |
| `intelligent_preprocess.py` | Read-only PreprocessPolicy example with optional explicit application and RunEvidence. |
| `annotation_workflow.py` | Curated annotation recipe for marker/enrichment evidence, manual mapping, module scoring, and composition plots. |
| `annotation_report.py` | Reviewer-facing annotation report export. |
| `qc_evaluation.py` | QC decision evaluation and benchmark-style reporting. |
| `q1_composition_state.py` | Explicit project specification → fixed population features → separate abundance/state effects, unit sensitivity, figures and source records. Supports sequential `# %%` execution. |
| `sample_research_tasks.py` | Synthetic demonstration of Q1, paired changes and Q2; its fixture-specific assertions are not a real-project template. |
| [research_workflow.py](02_key_api/research_workflow.py) | Explicit v0.2 task DAG, verified reuse and review revision using the coupled Q03/Q06 path. |
| [research_identity.py](02_key_api/research_identity.py) | Strict supplied Q01/Q02 reviews → source-bound annotations → standalone Q03 counts/CLR and biological-unit comparison. |
| [research_malignancy.py](02_key_api/research_malignancy.py) | Supplied Q01 review → explicit Q02 marker/CNV/signature candidates, with exact reuse and a prespecified missing-marker resource revision. |
| [research_expression.py](02_key_api/research_expression.py) | Q04 pseudobulk → Q07 ORA with explicit selection, tested-gene universe and retained source inference. |
| [research_spatial.py](02_key_api/research_spatial.py) | Q12 observation-feature organization with section-local graphs/permutations, descriptive patient support, reuse and a no-edge graph revision. |
| [research_programs.py](02_key_api/research_programs.py) | Actual NMF discovery → freeze → projection → measurement/comparison, plus frozen-program annotation. |
| [research_run.py](02_key_api/research_run.py) | Historical v0.1 specification CLI; retained compatibility, not the current generic v0.2 DAG example. |

**When to use**: You want to understand what each step does and adjust parameters.
**Primary policy APIs**: `scl.recommend_qc_policy()`, `scl.apply_qc_policy()`, `scl.recommend_preprocess_policy()`, `scl.apply_preprocess_policy()`.

The low-level teaching scripts additionally show maintained composable calls
such as `calculate_qc_metric()`, `filter_cells()`, `normalize_data()`, and
`find_hvgs()`, but they do not define product defaults.

Manual scripts should preserve the applied parameters and input/output
provenance. `finalize_manual_review_summary()` is available for scripts that
need a workflow-compatible module review; it is not a substitute for checking
that a notebook's saved upstream stage is still current.

Optional enhancements such as scran, Harmony, scVI/scANVI, BBKNN, SOLO, or
DoubletDetection should be enabled only when their dependencies and biological
rationale are explicit.

## 03_notebooks/ — Full Transparency

For **real exploratory projects** where every decision must be auditable.

Use the single canonical stepwise sequence:

| Notebook | What it shows |
|---|---|
| `Step1-Data_preprosessing.ipynb` | Input, QC review, full-gene counts and preprocessing; `Step1-sce_cleaned.h5ad` and `Step1-sce_preprocessed.h5ad`. |
| `Step2-Celltype_annotation.ipynb` | Clustering, marker evidence, annotation review and optional malignancy; `Step2-sce_annotated.h5ad`. |
| `Step3-Composition_Pseudobulk_DE.ipynb` | Sample-level composition, pseudobulk comparisons and optional enrichment. |
| `Step4-Optional_Advanced_Analyses.ipynb` | Selected program scores, candidate genes and supporting analyses. |

The former split audit series is archived under
`.archive/notebook_consolidation_20260921/`; it is not a second maintained path.

QC and preprocessing are `REVIEW` layers, not scientifically locked `CORE`
modules. Bounded Q1/Q2 prototypes and necessary repairs may proceed under the
[roadmap](../docs/roadmap/index.md), without passing or changing the full
scientific release gates. Doublet-heavy,
high-mitochondrial, stress-high, and low tumor-purity signals should first be
surfaced as review evidence, then acted on after project-specific manual
confirmation.

Downstream examples must keep inference levels explicit:

- cell-level marker discovery is for annotation and exploratory biology, not
  formal condition DE
- publication-grade condition DE should use `run_pseudobulk_de()` with
  biological samples as replicates
- when batch, donor, patient, or paired structure exists, use
  `method="linear_model_logcpm"` with `design_covariates` / `block_col`
- raw proportion `t-test` / `wilcoxon` outputs are legacy exploratory summaries;
  prefer CLR sample-level proportion tests or a compositional backend
- ambient RNA and empty-droplet checks in examples are diagnostics only unless a
  project explicitly registers an external correction result

**When to use**: You are doing research where every threshold, diagnostic, and
override must remain visible and reviewable.

## Executable R/Q Examples (2026-12-02)

The current runtime registers 35 bounded adapters across seventeen Q branches:
Q01/Q02/Q03/Q04/Q05/Q06/Q07/Q08/Q09/Q10/Q11/Q12/Q13/Q14/Q15/Q17/Q18. This is explicit task-graph execution,
not automatic free-text scheduling or complete implementation of all 18 catalog
questions. Every example retains `scientific_validation=NOT_EVALUATED`.
The earlier 2026-12-01 21-adapter/10-question snapshot is a historical pre-Q12
baseline; its validation conclusions do not cover this addition.

For reusable numeric candidate comparison, run
`python examples/02_key_api/research_method_competition.py --output-dir /tmp/sclucid-comparison-new`.
It compares two prespecified coverage policies over fixed score summaries in
eight synthetic independent units, keeps runtime-failed and inapplicable
candidates, and checks repeat reuse plus a metric-only revision. It demonstrates
competition and frozen evaluation infrastructure; it does not rank two distinct
tools or establish biological accuracy.

For two real sample-level ligand-receptor methods, run
`python examples/02_key_api/research_liana.py --output-dir /tmp/sclucid-liana-new`.
It requires installed LIANA and executes its CellPhoneDB and Connectome
implementations with an explicit synthetic resource and log1p layer. Six samples
from five units retain repeated specimens, missing/empty samples and missing
groups. All 60 reference observations have unavailable communication truth:
accuracy metrics stay NA and no winner is selected. The unchanged repeat reuses
both methods; a predeclared CellPhoneDB-only coverage change reuses Connectome.

For fixed-prior regulator activity, run
`python examples/02_key_api/research_regulators.py --output-dir /tmp/sclucid-regulators-new`.
It requires the audited decoupler 2.1.6 backend (`scLucid[regulators]`) and compares
real ULM/MLM on the same frozen sample/population mean-log-expression profiles and
synthetic signed prior. The complete roster includes missing/empty samples and
low-target TFs. Explicit unit-paired A/B comparisons follow activity; native
gene-model P values remain separate. Exact repeat reuses all steps and a
predeclared target-coverage revision reuses preparation. Independent TF truth is
unavailable, accuracy stays NA, and neither method is selected as a winner.

For frozen binary prediction and independent evaluation, run
`python examples/02_key_api/research_prediction.py --output-dir /tmp/sclucid-prediction-new`.
It freezes a constant-incidence candidate and a hand-declared two-feature logistic
rule. Eight separate synthetic development labels estimate incidence only; no
optimizer or clinical training occurs. Sixteen evaluation units retain a missing
index specimen, low-coverage measurement and missing outcome, giving 13 matched
units. Generic competition reads frozen probability tables; the dedicated Q18
evaluation reports discrimination, probability error, fixed-bin calibration,
threshold counts and paired iid-patient bootstrap. Adding evaluation, repeating
it and applying predeclared threshold sensitivity reuse predictions. Source
files and history remain bound and readable. This is an engineering fixture,
with no model winner or independent biological/clinical validation.

For measured clone/state evidence with reviewed annotation handoff, run
`python examples/02_key_api/research_clones.py --output-dir /tmp/sclucid-clones-new`.
It passes Q01 reviewed state labels/status/evidence to a metadata-only Q10 summary,
then compares explicitly declared samples within each patient. Same-named clones
from different patients remain distinct. The example retains uncertain labels,
repeated specimens, missing/empty samples and declared unobserved clones/states;
an unchanged repeat reuses every task and a contrast-only revision reuses the
review and summary. No clone calling, patient-level P value or selection claim is
produced. The source clone assignments are synthetic lineage-barcode declarations.

For native marker candidate evidence, run
`python examples/02_key_api/research_candidates.py --output-dir /tmp/sclucid-candidates-new`.
It records expression and marker-resource provenance, unmeasured markers,
mandatory review, exact-repeat cache reuse and an explicit resource revision.
It does not apply or automatically accept the candidate identities.

For reviewed identity and generated malignancy evidence, run
`python examples/02_key_api/research_malignancy.py --output-dir /tmp/sclucid-malignancy-new`.
The source H5AD has no identity labels. A complete supplied synthetic Q01 review
produces source-bound annotations; Q02 explicitly selects identity, status and
evidence columns and runs real human CNV/signature backends on 120 cells with 60
reference cells. It declares separate counts and log1p expression layers, all
source parameters and a versioned tumor-marker resource. Q02 returns seven
table/JSON ports, retains `needs_review=true` and emits no `cell_annotations`.
External provenance declarations and the candidate identities remain unverified.

Exact repeat reuses both tasks. A resource revision declared before baseline
reuses Q01 and recomputes Q02 with entirely unmeasured tumor markers. CNV and
signature remain available, but combined scores become missing and calls
unresolved; `purity_assessment_status=insufficient_evidence` prevents a low-purity
warning and review feedback remains visible. The example reads every port through
the public API, checks unchanged source files and historical artifacts, and
writes cache/resource outcomes to `demo_summary.json`. It requires a new output
directory. See the [Q02 contract](../docs/api/research.md#malignancy-candidates-and-explicit-evidence-sources)
for strict configuration/resource schemas and the human-only generation limit.

For section-local spatial organization, run
`python examples/02_key_api/research_spatial.py --output-dir /tmp/sclucid-spatial-new`.
The example has 192 observations across 12 sections, six samples and three
patients, with the same coordinate grid repeated in every section. Signal,
constant, partly missing and wholly unmeasured obs features retain their own
coverage and estimability. Q12 reads obs and the explicitly selected obsm without
loading X/layers/raw. Graphs and permutations remain within each sample/section;
omitted feature values use an induced subgraph without rebuilding neighbors.
The declared coordinate frame, feature provenance and randomization null remain
unverified assumptions. BH covers all finite section-by-feature tests in the
task; the independent-unit table reports support without patient-level P values.

The radius graph declares `n_neigh=null`. Exact repeat reuses the node; a
smaller-radius sensitivity declared before baseline recomputes Q12 and produces
no edges, missing statistics and review feedback. All five ports (`table`,
`sections`, `units`, `edges`, `audit`) are read publicly, original files and
historical node artifacts remain unchanged, and no H5AD copy enters the store.
The new output directory contains `demo_summary.json` with reuse and revision
outcomes. See the [Q12 contract](../docs/api/research.md#spatial-organization-within-sections)
for all 15 explicit parameters, source boundaries and backend-version cache
identity. This example does not test patient-level associations or infer niches,
contact or signaling.

For the coupled composition/state R/Q feedback path, run
`python examples/02_key_api/research_workflow.py --output-dir /tmp/sclucid-example-new`.
It creates synthetic data in a new directory, runs a declared task graph,
demonstrates verified reuse and writes an explicit review revision. See
the [research API reference](../docs/api/research.md) for real-project input
registration and exact supported branches.
The older `research_run.py` remains the v0.1 specification CLI.

For reviewed identity and standalone composition, run
`python examples/02_key_api/research_identity.py --output-dir /tmp/sclucid-identity-new`.
Q01 and Q02 apply complete supplied manual reviews into new columns; they do not
generate candidates or independently approve labels. The three malignancy
states, including `uncertain`, remain explicit. Typed annotation handoffs bind
the original H5AD hash/size and exact cell IDs, require selected
`annotation_columns`, preserve existing observations and make no H5AD copy.
Carry labels with their status/evidence fields; this handoff never automatically
filters uncertain cells. The example retains them in the denominator, including
zero sample/population combinations. Q03 uses explicit biological units and
composition-only BH, without Q06 scores. A new review file demonstrates reuse of
the unchanged identity node and recomputation of its affected descendants.

For pseudobulk expression and dependent interpretation, run
`python examples/02_key_api/research_expression.py --output-dir /tmp/sclucid-expression-new`.
The Q07 node consumes the same Q04 parent's complete table/design pair, an
explicit adjusted-P/effect selection and a versioned gene-set collection. The
finite tested-gene background and source inference/claim levels are preserved.
An explicit effect-threshold revision reuses Q04 and reports an empty selection
as non-estimable enrichment, without relaxing thresholds or claiming absent
biology. Externally supplied table/design origins remain researcher declarations.

For the actual program discovery and frozen-measurement chain, run
`python examples/02_key_api/research_programs.py --output-dir /tmp/sclucid-programs-new`.
The synthetic NMF example executes discovery, freezing, query projection,
sample-level measurement/comparison and annotation. It demonstrates a six-node
repeat and a prespecified coverage revision that recomputes only measurement
and comparison. Existing output directories are refused. These are engineering
examples; biological validation is not evaluated.

## 04_publication_figures/ — Journal-Ready Figures

For **manuscript figure preparation**. Self-contained scripts that produce one
publication-quality PDF each, with TrueType-embedded fonts (`pdf.fonttype=42`) so
every label can be edited in Illustrator before submission.

| Script | Figure type |
|---|---|
| `01_umap_annotation.py` | UMAP scatter colored by cell type — Nature-themed. |
| `02_marker_heatmap.py` | Per-cell-type marker expression heatmap. |
| `03_volcano_de.py` | Differential expression volcano with top-hit labels. |
| `04_cnv_heatmap.py` | Chromosome-ordered CNV profile by cell group. |

## Scope Rules

Examples should stay:

- short, runnable, and scenario-based
- aligned with package defaults documented in `docs/`
- explicit about required inputs near the top of the file
- clear about whether they are canonical, teaching references, or legacy references

Examples should not become the only place where package policy is defined. If a
recommended workflow changes, update `docs/user/usage_layers.md`, then
keep examples consistent with it.

## Maintenance Checklist

Before treating an example as product-facing, verify that it:

- runs against an installed scLucid package without ad hoc `sys.path` edits
- has at least one lightweight smoke test or golden-path test
- writes or inspects the expected scLucid review contract
- does not imply unsupported plugin or registry behavior
- avoids project-specific heavy tools unless explicitly framed as optional

## Source-bound research reviews

The public `scLucid.research.export_research_review` API exports draft answers,
verified source tables and paired/effect figures from sealed v0.2 task graphs.
See [the API contract](../docs/api/research.md#source-bound-research-review-drafts)
and [two frozen real-data examples](../docs/roadmap/CORE_RESEARCH_CHAINS.md).
The local reproduction runner is `validation/analysis/run_core_research_cases.py`;
its real inputs are not bundled as synthetic example data.
