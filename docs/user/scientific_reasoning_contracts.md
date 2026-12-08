# Scientific Reasoning Contracts

Status: conceptual P0 contracts remain `0.1-draft`; bounded executable research pilot added 2026-11-17.

This page defines how portable scientific-reasoning skills can exchange intent
and evidence with scLucid without changing the current public Python API. The
research-wide objects below are planned contracts, not implemented task APIs.
The existing `decision.py` `RunEvidence` is implemented for QC/preprocess policy
execution. Its proposed research-wide counterpart below is a conceptual mapping,
not a second class or a claim of current analysis/tumor stage coverage.

## Executable research pilot: research-v0.1

The original pilot below remains compatible. For the current typed graph,
supported adapters, upstream input lineage and explicit R/Q feedback revisions,
use the [research-v0.2 execution reference](../api/research.md). Both versions
keep engineering execution separate from scientific validation.

The experimental `scLucid.research.runner` now implements an explicit JSON
research declaration with `catalog_version: rq-v2-draft`. The supported route is
**R-custom with both Q03 and Q06**, as evidence views of legacy Q1. The broad
conceptual classes below are not instantiated by this API. Import it explicitly:

```python
from scLucid.research.runner import plan_research, run_research
from scLucid.research.store import ArtifactStore

plan = plan_research(spec)             # read-only, reports blocked checks
record = run_research(spec, store_root)  # raises before writing if not eligible
inventory = ArtifactStore(store_root).inventory()  # disk usage / refs; no deletion
```

The CLI example `examples/02_key_api/research_run.py` reads the same spec.
`--plan` checks feasibility without writing; `--inventory` lists stored nodes.
The Lee runner `validation/analysis/run_research_lee_pilot.py` generates
a fully populated real-project `research_spec.json` from the existing frozen
project. Run from the repository root in the `scrna-env` environment:

```bash
python validation/analysis/run_research_lee_pilot.py \
  --source validation_outputs/initial_preview_20261005/step4/lee_reuse \
  --output validation_outputs/work/my_research_pilot
python examples/02_key_api/research_run.py \
  --spec validation_outputs/work/my_research_pilot/research_spec.json \
  --store validation_outputs/work/my_research_pilot/store --plan
```

Use a new pilot output directory. After editing the generated specification,
omit `--plan` to execute through the same store: a new research run references
reused or newly computed nodes. Old reports remain pinned to their old evidence.
Merely editing a JSON/notebook does not launch a background rerun.

### Minimum implemented declaration

| Field | Required meaning |
| --- | --- |
| `schema_version`, `catalog_version` | Exactly `research-v0.1`, `rq-v2-draft`; IDs have no meaning without catalog version |
| `research.entry`, `.tasks` | `R-custom`, both `Q03` and `Q06`; individual/other task routes are not supported yet |
| `research.question`, `.intended_use` | Concrete question and `descriptive_association`; no clinical or causal output branch |
| `research.alternatives`, `.unanswered` | Nonempty lists retained in every report |
| `research.requires_malignancy` | Must be false in this pilot; author epithelial labels are not a malignant-cell review |
| `reviews.identity`, `.design`, `.reference` | Status, evidence and limitations; reference also requires a boolean `required`; a non-applicable reference needs a rationale |
| `reviews.feature_origin` | `external_fixed` and evidence for the fixed definition; same-data discoveries need an explicit future exploratory/evaluation branch |
| `analysis` | Existing Q1 specification: absolute input H5AD path, question, provenance, design, features; fixed scores already in `obs` |

Review statuses are `accepted`/`accepted_with_limits`, or `not_applicable` only
for a reference explicitly declared unnecessary. They are **caller declarations**,
reported as `DECLARED_NOT_INDEPENDENTLY_VERIFIED`; field presence does not prove
scientific validity. Identity/reference eligibility does not recursively execute
R01. This pilot records declared evidence, but does not yet verify Q01/Q02 artifact
contracts or detect organ confounding automatically.

Input checks require unique cell IDs, complete string metadata, numerical or
missing scores, consistent sample metadata, observed contrasts, one specimen per
unit/condition and one-to-one paired biological units. Shared functions retain
non-estimable rows and their effective sample sizes. Implemented designs are
two-condition Welch or paired t; interactions, covariates and multiple visits
are not added by this layer. Planning does not guarantee every estimate is estimable.

### Computation and artifact contract

```text
referenced reviewed H5AD (whole-file SHA256; obs read without loading X)
  -> features: sample × population counts / CLR / fixed score means
       -> comparison: joint effects + separate Q03/Q06 evidence views
       -> sensitivity: full / whole-unit omissions / summary
  -> immutable research run: task bindings + provenance + evidence/limits report
```

- Each node key includes its relevant parameters, parent keys, a conservative
  installed-package source digest and Python/numerical dependency versions.
  Input hashing covers the whole H5AD, so even irrelevant matrix edits currently
  invalidate the feature node. This favors reliable reuse over maximal cache hits.
- Changing only research narrative creates a new report and reuses calculations.
  Changing comparison design reuses compatible features; changing feature
  parameters invalidates features and both consumers. Code/environment changes
  conservatively invalidate all nodes. No original H5AD is copied into the store.
- Completed objects contain file hashes and are verified before reuse. A corrupt
  object raises `IntegrityError`; it is not overwritten. Failed runs retain their
  diagnostics and any completed nodes, without a completion claim.
- Every Q binding records the exact node, artifact path and dependencies. Q03
  and Q06 retain one joint BH family; their CSV views are not separately corrected.
- Inventory reports **disk bytes**, including node manifests, and direct/transitive
  run references. It does not measure live RAM. Shared nodes count once in unique
  storage totals; failed and completed run references both protect them. Unreferenced
  objects are preview candidates only; manuscript/external references need separate
  review. No deletion or automatic garbage collection is implemented.
- Local single-process use only. Automatic job scheduling, cache portability across
  platforms, concurrent writers, arbitrary function registration and upstream
  QC/preprocess/cluster lifecycle control are not supported.

Execution completion, current-source numerical parity and independent scientific
evaluation are reported separately. Reports provide all effects/statuses and
links, not an automatically adjudicated biological conclusion.

## Why This Layer Exists

`ProjectContext` records dataset and study metadata. `AnalysisPlan` records
workflow decisions. `RunReview` summarizes evidence already produced by
scLucid. None of these objects should be overloaded with a complete causal
hypothesis, evidence ladder, or clinical claim.

The P0 contract keeps those responsibilities separate:

```mermaid
flowchart LR
    A["scientific-reasoning"] --> B["ReasoningBrief"]
    B --> C["scrna-analysis-core"]
    C --> D["WorkflowReview"]
    D --> E["scLucid execution"]
    E --> F["RunEvidence"]
    F --> G["claim audit and next validation"]
```

## Contract Ownership

| Object | Producer | Responsibility |
| --- | --- | --- |
| `ReasoningBrief` | scientific reasoning | question, estimand, hypotheses, required evidence, alternatives, falsifiers, validation, claim boundary |
| `WorkflowReview` | workflow reviewer | feasibility, stage gates, parameter decisions, diagnostics, result-reading guidance, rerun scope |
| `RunEvidence` | scLucid or another executor | executed method, artifact, result, uncertainty, sensitivity, provenance, evidence status |

A downstream layer may reject or qualify an upstream request, but it must not
silently redefine the scientific question or strengthen the requested claim.

## ReasoningBrief

Required conceptual fields:

```yaml
schema_name: ReasoningBrief
schema_version: 0.1-draft
question_id: Q1
decision_to_inform: null
primary_question: null
context: {}
estimand:
  population: null
  exposure_or_intervention: null
  comparator: null
  outcome: null
  time_frame: null
  experimental_unit: null
design: {}
mechanism_hypotheses: []
required_evidence: []
assumptions: []
alternative_explanations: []
falsifiers: []
validation_ladder: []
claim_boundary:
  supported: []
  exploratory: []
  unsupported: []
smallest_decisive_next_step: null
```

`ReasoningBrief` is scientific intent. It does not select Scanpy, scVI, QC,
integration, clustering, or statistical parameters.

## WorkflowReview

Required conceptual fields:

```yaml
schema_name: WorkflowReview
schema_version: 0.1-draft
review_id: WR1
question_id: Q1
input_reasoning_version: 0.1-draft
overall_status: REVIEW
evidence_coverage: []
stages: []
parameter_decisions: []
results_guide: []
claim_boundary: {}
blockers: []
assumptions: []
prioritized_actions: []
missing_evidence: []
```

`WorkflowReview` determines whether the design and available scRNA-seq
artifacts can generate each requested evidence item. It is a plan or audit, not
evidence that an analysis was run.

## RunEvidence

Required conceptual fields:

```yaml
schema_name: RunEvidence
schema_version: 0.1-draft
evidence_id: E1
question_id: Q1
run_id: null
stage: null
artifact: {}
method:
  name: null
  version: null
  parameters: {}
result:
  summary: null
  effect: null
  uncertainty: null
  experimental_unit: null
sensitivity: []
quality_status: REVIEW
supports: []
challenges: []
limitations: []
```

`RunEvidence` records an executed observation. Scientific reasoning still owns
the later claim audit and must consider alternative explanations and missing
links in the causal chain.

## Mapping To Current scLucid

| Scientific field | Current scLucid surface |
| --- | --- |
| assay | `ProjectContext.assay` |
| tissue or system | `ProjectContext.tissue`, `tissue_type`, `dataset_type` |
| cancer context | `ProjectContext.cancer_type` |
| short objective | `ProjectContext.study_objective` |
| biological sample | `ProjectContext.sample_key` |
| technical batch | `ProjectContext.batch_key` |
| comparison | `ProjectContext.condition_key` |
| experimental unit | `ProjectContext.experimental_unit_key` |
| paired or repeated unit | `ProjectContext.paired_key` |
| planned workflow decisions | `AnalysisPlan` and `DecisionCard` |
| executed cross-stage review | `RunReview` and module review summaries |

Do not store the entire `ReasoningBrief` in `study_objective`. Until a versioned
implementation exists, keep the full brief as a project-side artifact and pass
only current supported metadata into `ProjectContext`.

## Research-task and figure handoff

The initial task specifications are Q1/Q2 in the
[Claim–Evidence Map](../CLAIM_EVIDENCE_MAP.md). They add concrete examples to
this draft; they do not require a new generic workflow engine or public model.

Prototype the following links in project-side tables/manifests:

| Link | Required meaning |
| --- | --- |
| Question to comparison | Task/version, target quantity, population, contrast, specimen and independent-unit roles |
| Comparison to measurement | Population eligibility, abundance denominator, expression layer, program definition and missingness |
| Measurement to estimate | Included samples, aggregation, design, effect, interval type and multiplicity scope |
| Estimate to sensitivity | Prespecified alternative QC/identity/representation/design choices and their consequences |
| Estimate to figure | Source table/rows, same units and contrasts, actual pairing, missing values and interval labels |
| Result to external evidence | Independent source, modality, population/contrast match, support and limitations |

Clinical outcomes remain metadata unless an explicit supervised analysis uses
them. Discovery and validation roles must survive these links. Workflow-policy
sensitivity and sampling uncertainty are different quantities and must not be
silently merged into a confidence interval. Unknown identities and missing
populations are not automatically normal cells or biological zeros.

Reuse the current QC/preprocess `RunEvidence` by referencing its existing IDs
from the project manifest. Its `stage` currently covers QC/preprocess only;
do not feed research-task stages into it or add a same-named parallel model.
Any later extension requires an explicit compatibility and storage decision.

Q1 figures should distinguish abundance from within-population effects, with
patient/mouse-level estimates and actual pairing where available. Q2 figures
link sample distributions, association estimates, compact networks and
replication. A network edge carries its declared evidence meaning; rendering
does not convert association into spatial proximity or function.

Missing spatial, repertoire or perturbation evidence limits only the claims
that require it. A non-identifiable primary contrast blocks that estimate;
an independently valid descriptive view may still be produced with its scope.

## Frozen Analysis Metadata Propagation Matrix

For proportion and pseudobulk inference, field names and statistical roles are
separate contracts. `AnalysisPlan.context` preserves the resolved
`ProjectContext`, while its `sample_level_inference` decision records the
condition, experimental unit, pairing, and observed replicate counts. Execution
must resolve the following matrix without substituting a hard-coded column name:

| Project context | Analysis execution | Proportion config | Pseudobulk config | Statistical role | Fail-closed rule |
| --- | --- | --- | --- | --- | --- |
| `sample_key` | `sample_col` | `sample_col` | `sample_col` | one aggregate observation | each value maps to exactly one condition and one experimental unit |
| `condition_key` | `condition_col` | `condition_col` | `condition_key` | comparison factor | at least two observed levels; every requested contrast level exists |
| `experimental_unit_key` | `experimental_unit_col` | `experimental_unit_col` | `experimental_unit_col` | independent biological replicate | replicate counts use unique units, never cells or technical rows |
| `paired_key` | `pairing_col` / `block_col` | `pairing_col` | `block_col` | repeated-measures identity | a repeated unit across conditions requires an explicit paired/block design |
| `batch_key` | explicit review candidate | `batch_col` | `design_covariates` | technical adjustment candidate | never auto-apply; reject ignored, constant, confounded, or rank-deficient covariates |
| `cell_type_key` | resolved annotation key | `celltype_col` | `groupby` | analysis stratum | labels must be present and non-empty for the cells being analyzed |

`sample_key` does not necessarily mean independent replicate. When a source
column is a capture or library label shared by several donors, derive an
aggregation identifier such as `donor + condition`, record that derivation in
the evidence artifact, and retain `donor` as the experimental unit. Multiple
technical samples for the same experimental-unit/condition pair must be
consolidated explicitly before inference.

The execution audit is stored in
`adata.uns["sclucid"]["proportion"]["design"]` and
`adata.uns["sclucid"]["analysis"]["de"]["<key>_design"]`. A result is not
publication-valid merely because a model returned rows: the design must be
identifiable, biological replication must be sufficient, and the row-level
p-value must be finite.

## Compatibility Rules

1. Existing workflows must remain valid without a `ReasoningBrief`.
2. Preserve `question_id` and `evidence_id` across handoffs.
3. Use explicit missing values; never invent required evidence.
4. Treat `BLOCKED`, `REVIEW`, `READY`, and `NOT_RUN` as use-specific states.
5. A planned analysis is not `RunEvidence`.
6. An executed association is not automatically a mechanism or clinical claim.
7. Promote these contracts to code only after real-project, serialization, and
   backward-compatibility tests.

## Implementation Gate

Before adding public Pydantic models or new arguments to `plan_analysis()` and
`review_run()`:

- complete at least two distinct real-project handoffs;
- show that stable IDs survive planning, execution, and reporting;
- define storage outside and, later, inside `adata.uns["sclucid"]`;
- add round-trip serialization tests;
- demonstrate that existing calls remain unchanged;
- decide which fields are public API versus report-only evidence.

P0 is complete when the semantics are stable enough for real-project testing;
it is not a commitment to implement the draft unchanged.
