# Research execution and evidence feedback

Execution scope checked against the registered adapters on **2026-12-03**.

`scLucid.research` connects an explicit research question to supported analysis
functions, immutable results and a reviewable next decision. The catalog covers
8 research entries plus R-custom and 18 analysis questions. **Catalog coverage is
not execution coverage**: `get_catalog()` lists the exact supported adapters,
component-only routes, limitations and missing implementations.
There are currently 36 bounded adapters covering branches of 17 questions:
Q01/Q02/Q03/Q04/Q05/Q06/Q07/Q08/Q09/Q10/Q11/Q12/Q13/Q14/Q15/Q17/Q18. The scheduler consumes explicit declarations;
it does not translate free-text questions into automatically approved analyses.
The 21-adapter/10-question scope recorded earlier on 2026-12-01 is a historical
pre-Q12 baseline; the subsequent 22-adapter/11-question Q12 record is also historical.
Neither earlier verification record covers the Q17 addition. The subsequent
25-adapter/12-question record predates the two real Q09 trajectory adapters.

```mermaid
flowchart TD
    R[Research question and alternatives] --> E[Per-task eligibility]
    E --> Q[Explicit Q task dependency graph]
    Q --> F[Shared module functions]
    F --> O[Evidence and estimability]
    O --> V[Researcher review]
    V --> N[Revised question or task declaration]
    N --> E
    D[Input references and upstream lineage] --> E
    F --> S[Content-addressed artifact store]
    S --> O
```

## Public entry points

```python
from scLucid.research import (
    ArtifactStore, InputRegistry, get_catalog, plan_research, run_research,
    read_research_run, read_task_output, revise_research,
)

catalog = get_catalog()
plan = plan_research(specification, store_root="project_runs")  # read-only
run = run_research(specification, store_root="project_runs")
effects = read_task_output("project_runs", run["run_id"], "effects", "table")
```

The v0.2 declaration has `schema_version="research-v0.2"`,
`catalog_version="rq-v2-draft"`, `research`, `inputs` and `tasks`.
`research` declares `entry`, `question`, `intended_use` (`exploratory` or
`descriptive_association`), `alternatives`, `unanswered`, and
`requires_malignancy`. R entries suggest candidate questions; they do not
automatically schedule every candidate or certify that the research aim is answered.

Each task has a unique `id`, an `adapter`, the adapter's exact `question_ids`,
typed `inputs`, explicit `parameters`, and a `review`. Input ports use
`{"input": "cells"}` or `{"task": "features", "output": "table"}`.
Order in the JSON file is immaterial: the scheduler resolves a finite DAG.
Cycles, unknown ports/parameters, kind mismatches and unsupported routes block
execution. Each node is executed at most once in that run.

Task reviews declare `status` (`accepted`/`accepted_with_limits`), a nonempty
`evidence` reference and a list of `limitations`; they cover suitability of the
identity, design and inputs for that task. They are **researcher declarations,
not independently verified scientific approval**. Q06 and Q17 additionally require
`review.measurement={definition, origin, evaluation_role}`: a versioned frozen
definition, `external_fixed`/`frozen_discovery`, and `development` or
`independent_evaluation`. Generic precomputed-score adapters permit frozen-discovery
features only for development reuse. The program adapters below additionally
support `independent_evaluation` after checking the actual frozen reference and
query identifiers. Their `parameters.evaluation_role` must match the review.
Connected Q06/Q17 tasks must retain the same declaration. All program adapters and
other malignancy-dependent tasks need `review.malignancy={status,evidence}`;
registering an artifact or providing epithelial labels does not establish
malignancy.

## Build a paired R04 workflow in Python

`build_r04_paired_spec` returns an ordinary `research-v0.2` dictionary. Construction
does not open files, resolve references, probe backends or create a store. Supply
the [input declarations](#data-management-and-reuse) and task reviews separately.
This example uses two registered inputs in `store` and six caller-supplied reviews.

```python
inputs = {"cells": {"reference": cells_key}, "collection": {"reference": collection_key}}
reviews = {
    "composition": composition_review, "composition_effects": composition_effects_review,
    "state": state_review, "state_effects": state_effects_review,
    "de": de_review, "enrichment": enrichment_review,
}
```

Each review must supply its own `status`, `evidence` and `limitations`. Both state
reviews must explicitly include the same `measurement` as defined above. Missing
declarations raise `ValueError`. The 15-line example uses synthetic column names,
a precomputed score and a versioned gene-set collection.

```python
from scLucid.research import build_r04_paired_spec, plan_research, run_research
spec = build_r04_paired_spec(
    question="Which paired changes are observed?", intended_use="descriptive_association",
    alternatives=["Sampling variation"], unanswered=["Response × Time", "Causality"],
    requires_malignancy=False, inputs=inputs, reviews=reviews,
    sample_col="sample", experimental_unit_col="patient", condition_col="condition",
    contrasts=[["before", "after"]], min_samples_per_condition=3,
    population_col="population", denominator="All synthetic cells", pseudocount=0.5,
    score_keys=["fixed_score"], score_min_cells=2,
    de_config=dict(method="linear_model_logcpm", layer="counts", min_cells_per_sample=2,
                   min_counts=0, pseudocount=0.5, robust_cov_type="nonrobust"),
    enrichment=dict(group="all", collection_id="axes-v1", direction="both", q_column="pvals_adj",
                    q_threshold=0.05, min_abs_effect=0.5, min_set_size=1, max_set_size=50))
plan = plan_research(spec, store)
run = run_research(spec, store)
```

The template pairs and blocks on `experimental_unit_col`. Q03 uses
`composition_features` and `composition_comparison`. Q06 uses `sample_summary`
and `score_comparison` within each population. Both comparisons use `paired_t`
with separate testing families. To omit Q06, leave out both score arguments
and both state reviews.

Q04 uses `pseudobulk_de` on the named H5AD layer. To use
`pseudobulk_de_from_counts`, add both `counts` and `metadata` table declarations
to `inputs` and set `de_config["layer"] = None`. Both routes fix `use_raw=False`
and `fallback_to_cell_level=False`. Q07 binds `de.table` and `de.design` together.
For multiple contrasts, specify `condition1` and `condition2` in `enrichment`
to select one declared pair in its original direction.

For a custom graph, pass the six research fields to `ResearchSpecBuilder`.
The following reproduces the two tasks in `examples/02_key_api/research_expression.py`
given its original `manual` specification. The adapter supplies its exact Q IDs.

```python
from scLucid.research import ResearchSpecBuilder

de, ora = manual["tasks"]
builder = ResearchSpecBuilder(**manual["research"])
for name, source in manual["inputs"].items():
    builder.add_input(name, **source)
builder.add_task("de", "pseudobulk_de", inputs={"data": "cells"},
                 parameters=de["parameters"], review=de["review"])
builder.add_task("enrichment", "de_enrichment",
                 inputs={"table": "de.table", "design": "de.design", "collection": "collection"},
                 parameters=ora["parameters"], review=ora["review"])
assert builder.build() == manual
```

Each `build()` returns an independent snapshot. The original planner and runtime
still check eligibility and data. With the same sources, implementation and
environment, an equivalent declaration reuses the same nodes in the same store.
For [method competition](#frozen-method-competition-and-evaluation), assign the
unchanged dictionary to `candidate["workflow"]` and pass the complete
`method-competition-v0.1` declaration to `plan_method_competition`.

## Source-bound research review drafts

`export_research_review(store_root, run_id, output_dir, *, author, findings=(),
figures=())` reads a sealed v0.2 run and exports a separate draft. It never changes
run status, reruns computation, infers a biological answer or copies expression
matrices. `read_research_review(output_dir)` verifies the complete export inventory,
the source run and every referenced source table. Verification needs the original
store; the report and exported tables remain readable separately.

Each caller-supplied finding declares:

| Field | Contract |
| --- | --- |
| `id`, `question`, `answer` | Unique simple ID and explicit question/answer text |
| `assessment` | `observed_association`, `no_association_detected`, `conflicting_evidence`, `not_estimable` or `not_assessed` |
| `evidence` | List of `{task_id, output, where}` references to completed task table outputs; observed, nondetected and conflicting findings require evidence |
| `limitations`, `next_step` | Nonempty limits and an actionable follow-up |

An empty `where` selects the whole table; named scalar selectors must match at
least one row. Exports retain all referenced source-table rows, exact zero-based
row positions and output hashes. JSON tables preserve exact numerical values and
data types; CSV is a convenient view and may need explicit empty-string/NA handling
when imported. The exporter checks references, not whether prose is scientifically
justified. All interpretations remain `CALLER_SUPPLIED_DRAFT`, with
`research_status=REVIEW_REQUIRED` and `scientific_validation=NOT_EVALUATED`.

```python
from scLucid.research import export_research_review, read_research_review

findings = [{
    "id": "state_change",
    "question": "How does the prespecified state measurement differ?",
    "assessment": "observed_association",
    "answer": "Review the supplied paired estimate and interval in the linked table.",
    "evidence": [{"task_id": "effects", "output": "state", "where": {"group": "A"}}],
    "limitations": ["Observational comparison; functional activity is not measured"],
    "next_step": "Review paired coverage and the prespecified sensitivity run",
}]
export_research_review("project_runs", run_id, "new_review", author="Analyst", findings=findings)
review = read_research_review("new_review")
```

Figures are optional explicit recipes. Each has `id`, `kind`, `title`, `axis_label`,
`caption` and one `evidence` reference. `paired` adds `unit_col`, `condition_col`,
`value_col` and two ordered `conditions`; duplicate unit/condition rows are rejected
and missing measurements are retained in coverage counts. `effects` adds
`label_col` and consumes existing `difference`, `ci_low`, `ci_high` columns; it
rejects mixed contrasts/scales and does not recompute intervals. Every figure is
exported as SVG, PDF and PNG, with a link to its source table.

`volcano` adds `effect_col`, `q_col`, `q_threshold` and `min_abs_effect`;
`enrichment` adds `label_col`, `q_col` and `q_threshold`. Both consume existing
adjusted P values and reject pooled contrasts or enrichment families. Enrichment
panels show every selected source row (at most 100), including nonsignificant terms.
Zero P values use a recorded display floor without changing the source table.
Nondetection is reported as `no_association_detected`, with actual tested-table
evidence; it is distinct from an empty selection (`not_estimable`) and an unrun
task (`not_assessed`), and does not establish absence or equivalence.

```bash
python -m scLucid.research export-review RUN_ID --store project_runs \
  --output new_review --author Analyst --declarations review_declarations.json
python -m scLucid.research verify-review new_review
```

The optional declarations file contains only `findings` and `figures` arrays.
Outputs must use a new directory; failed exports do not publish a partial bundle.
Use `revise_research` for subsequent analytical changes. The
[two real-data cases](../roadmap/CORE_RESEARCH_CHAINS.md) demonstrate primary,
repeat, sensitivity, figure and bounded-answer review together.

## Currently executable adapters

| Adapter | Q | Input → output | Supported interpretation |
| --- | --- | --- | --- |
| `marker_candidates` | Q01 | H5AD + versioned JSON marker `resource` → candidate `table`, `genes`, `candidates`, `sample_markers`, `coverage`, `resource`, `audit` | Native offline AUROC/detection evidence; all candidates require review |
| `identity_review` | Q01 | H5AD obs + supplied review `table` → `annotations`, normalized `review`, `audit` | Explicit accepted/uncertain identity decisions; no candidate generation or automatic approval |
| `malignancy_candidates` | Q02 | H5AD + versioned JSON tumor-marker `resource` → `table`, `cells`, `evidence`, `sources`, `summary`, `resource`, `audit` | Explicit marker/CNV/signature evidence; all candidates require review and no reviewed annotations are emitted |
| `malignancy_review` | Q02 | H5AD obs + supplied review `table` → `annotations`, normalized `review`, `audit` | Explicit sample × cluster malignant/non_malignant/uncertain decisions |
| `composition_features` | Q03 | H5AD obs → complete sample × population `table` | Counts, proportions and CLR over the fixed observed universe; zero counts retained |
| `composition_comparison` | Q03 | complete composition `table` → `table` | Explicit biological units and Welch/paired t; composition-only BH family |
| `population_features` | Q03 + Q06 | H5AD obs → sample × population `table` | Fixed denominator, complete population universe, precomputed fixed scores |
| `population_comparison` | Q03 + Q06 | complete feature table → joint `table`, `abundance`, `state` | Explicit Welch or paired t; one joint BH family |
| `sample_summary` | Q06 | H5AD obs → `table` | Fixed score means; low-coverage means masked for downstream inference |
| `score_comparison` | Q06 | unit-aware sample table → `table` | Explicit Welch or paired t; BH within the declared call |
| `pseudobulk_de` | Q04 | H5AD named counts layer → `table`, `design` | Explicit Welch or linear-model logCPM, PyDESeq2, edgeR QLF or limma voom. Cell-level fallback is disabled. |
| `pseudobulk_de_from_counts` | Q04 | specimen × gene `counts` and sample `metadata` tables → `table`, `design` | Actual raw sums and `n_cells`; one population; shared inference engine, explicit units and coverage |
| `de_enrichment` | Q07 | complete DE `table` + `design` + versioned JSON `collection` → `table`, `selection`, `definition`, `audit` | Explicit contrast/adjusted-P/effect selection; tested-gene universe and source inference retained |
| `overrepresentation` | Q07 | JSON gene set/background/collection → `table` | Offline ORA; all eligible terms, including zero overlap, in BH family |
| `regulator_profiles` | Q08 | H5AD selected log1p layer + complete sample roster → `profiles`, `observations`, `genes`, `audit` | Mean log-expression per sample/population; full measured gene background and missingness retained |
| `regulator_activity` | Q08 | exact preparation ports from one producer + signed prior → `table`, `sample_table`, `observations`, `regulators`, `resource`, `audit` | Actual decoupler ULM/MLM; fixed-prior activity, complete TF coverage, distinct native P semantics |
| `monocle3_trajectory` | Q09 | H5AD explicit expression source → native `model`, `cells`, `embedding`, `nodes`, `edges`, `projected_edges`, `roots`, `coverage`, `audit` | Real R Monocle3 geometry; explicit roots and unreachable cells retained |
| `slingshot_trajectory` | Q09 | exact-ID `embedding` + `metadata` → native `model`, `cells`, `embedding`, `cell_lineage`, `lineage_paths`, `curve_geometry`, `mst_edges`, `coverage`, `audit` | Real R Slingshot geometry; all lineages, weights and NA retained |
| `clone_state_summary` | Q10 | H5AD obs + full `samples` roster + unit-local `clone_inventory` → `table`, `samples`, `association`, `cells`, `clones`, `audit` | Fixed measured-clone/reviewed-state counts, conditional distributions and sample-local Cramer's V; no inferred clones or patient-level P |
| `clone_state_comparison` | Q10 | one summary producer's `table`, `samples`, `audit` → `table`, `clones`, `contrasts`, `audit` | Explicit within-unit sample contrasts of assigned abundance and conditional-state distribution, with separate coverage |
| `covariation` | Q11 | one row per independent unit → `edges`, `summary` | Pearson/partial Pearson on a declared feature scale |
| `spatial_organization` | Q12 | H5AD obs + selected coordinate obsm → `table`, `sections`, `units`, `edges`, `audit` | Within-section Moran/Geary evidence and descriptive independent-unit coverage; no patient-level P values |
| `liana_interactions` | Q13 | H5AD + explicit LR `resource` + complete `samples` roster → `table`, `native`, `samples`, `units`, `resource`, `audit` | Actual per-sample LIANA CellPhoneDB/Connectome implementations; full coverage and native diagnostics, no communication truth or patient-level P values |
| `outcome_cohort` | Q17 | fixed-score sample `table` + `clinical` → `cohort`, `selection`, `coverage`, `audit` | Explicit index sample per unit; missing features remain missing |
| `program_outcome_cohort` | Q17 | one program producer’s `table`, `coverage`, `measurement_source` + `clinical` → same cohort ports | Actual frozen definition and evaluation role retained |
| `outcome_association` | Q17 | paired `cohort` + `audit` → `table`, `participants`, `audit` | Prespecified adjusted OLS(HC3), logistic or baseline Cox association; no prediction claim |
| `prediction_features` | Q18 | strict measurement `table` + full index `roster` → `predictors`, `selection`, `coverage`, `audit` | Outcome-free external-fixed features; full independent-unit roster, no imputation |
| `frozen_logistic_prediction` | Q18 | exact `predictors`,`audit` from one preparation + portable `model` → `predictions`, `model`, `audit` | Frozen logistic coefficients and scaling; development-role overlap checks and no fitting |
| `binary_prediction_evaluation` | Q18 | exact prediction/model/audit ports + separate `outcomes` → `metrics`, `thresholds`, `calibration`, `participants`, `bootstrap`, `audit` | Fixed binary evaluation, full coverage, fixed-bin calibration and paired iid-unit bootstrap |
| `target_coverage` | Q15 | H5AD expression layer → `table` | Descriptive sample/population RNA coverage; missing genes remain missing |
| `program_discovery` | Q05 | discovery H5AD → `model` directory, `eligibility`, `sampling`, `diagnostics` | Explicit joint NMF/cNMF discovery patients, genes, rank and sampling policy |
| `program_freeze` | Q05 | `model` → `reference` directory, `catalogue`, `definition` | Freeze the count-space dictionary and retain discovery roles |
| `program_projection` | Q06 + Q14 | query H5AD + `reference` → `projection` directory, `coverage`, `cell_audit`, `summary`, `evaluation` | Fixed-basis projection with assay, coverage and evaluation-role checks |
| `program_features` | Q06 | `projection` + `reference` + specimen `metadata` → `features` directory, `table`, `coverage`, `definitions`, `measurement` | Sample-level frozen usage fractions; insufficient measurements remain missing |
| `program_comparison` | Q06 | `features` + exact `reference` → `table`, `measurement` | Explicit Welch/paired t; recorded `patient_id` is the biological unit |
| `program_annotation` | Q07 | `reference` + JSON `collection` → `annotation` directory, `enrichment`, `annotations`, `query_genes`, `resource_genes` | Offline program ORA with explicit reference-gene background and resource version |

Use `get_catalog()["adapters"][name]` for required parameters and input/output
kinds. Statistical units, count layers, contrasts, measurement definitions and
coverage cutoffs must be explicit. Data-specific checks run in the owning
functions: a successful plan is not a guarantee that a model is estimable.
Pseudobulk has an explicitly declared `PseudobulkDEConfig` under `parameters.config`;
unknown config keys, automatic method selection and cell-level fallback are refused.

The shared functions are also directly callable:
`scLucid.analysis.summarize_target_coverage` and
`scLucid.analysis.overrepresentation_table`. Their results are descriptive RNA
coverage and gene-set interpretation respectively; they do not establish target
protein, efficacy, safety or mechanistic activity.

Q08 supports the fixed-prior ULM/MLM route; de novo GRN/pySCENIC execution remains unverified.
Q16 has no scheduler adapter. A separate
[Kang development pilot](../roadmap/Q16_KANG_DEVELOPMENT_PILOT.md) executes a
source-pinned scGen model with a tested compatibility bridge and two baselines;
this does not establish public Q16 support or independent accuracy. Q18 supports frozen binary
logistic prediction and evaluation; continuous/survival prediction and additional
model classes remain unimplemented. Q14 currently
supports the frozen-program branch above, not every form of cross-platform or
clinical measurement transfer. Q12 currently supports prespecified observation
features within sections, not niche discovery or spatial interaction inference.
The external GRN and legacy CellPhoneDB wrappers have bounded resource/IO
contracts, but actual external calculations and adapter execution remain
unverified. The native trajectory prototype, clone-distance trees and unit-local
frequency summaries have separate descriptive boundaries documented in the
[tools](tools.md) and [tumor](tumor.md) references. These component repairs do not
establish scientific validation. Real Q09 backend adapters are separate from
those prototype repairs.

## Frozen binary prediction and evaluation (Q18)

Q18 separates preparation, frozen prediction and evaluation. It never uses Q17's
same-cohort fitted associations as independent prediction evidence. The public
owning functions are `analysis.prepare_prediction_features`,
`analysis.predict_frozen_logistic` and `analysis.evaluate_frozen_binary`.

`prediction_features` accepts only declared feature/identifier/coverage columns
and an exact `unit_id,index_sample_id` roster. It preserves missing index samples,
ineligible source measurements and missing features as NA. A stable measurement
identity binds the entire feature-preparation definition; a separate content
identity binds the actual roster and numerical tables. This branch accepts
external-fixed measurements. Existing frozen-program transport requires its own
actual source binding before it can be claimed as an independent Q18 feature.

`frozen_logistic_prediction` consumes the exact `predictors` and `audit` ports of
one preparation task and an explicit portable JSON model. The model freezes
feature order, coefficients, centers/scales, intercept, outcome/window, intended
use and a development-incidence baseline. SciPy expit computes probabilities;
no fitting, imputation, feature selection, threshold tuning or recalibration
occurs. Seven development roles record known/not-used/unknown unit provenance.
Known overlap with any evaluation-roster unit is refused, even if that unit has
missing measurements/outcomes. Unknown role provenance permits declaration-only
prediction but prevents independent evaluation.

`binary_prediction_evaluation` consumes all three exact output ports of one
prediction task, plus an external table with exactly `unit_id,outcome`. Outcome
IDs must match the complete prediction roster, with numeric 0/1 or NA outcomes.
The planner rejects outcome-content aliases and registered shared ancestry
feeding any predictor ancestor. Content hashes and checked disjoint identifiers
do not independently verify identity aliases, provenance completeness, timing or
whether a human previously used outcomes to select a feature/model.

Known source measurement/program/discovery metadata cannot be erased by a new
`external_fixed` declaration. Relevant source attributes are retained and bound
in the feature audit; conflicting declarations and unsupported program transport
are rejected. Undeclared provenance still cannot be inferred from numerical values.

The explicit `evaluation_plan` fixes endpoint/positive/window definitions,
namespace/index/prediction time, support requirements, thresholds, bin edges and
bootstrap settings. The model and fixed-incidence baseline use the same eligible
patient subset. Complete participant and per-metric ledgers retain missingness,
class support, empty bins, zero denominators and undefined resamples. Thresholds
use `p >= threshold`; bins are left-closed/right-open except that the final bin
includes 1. Bootstrap samples patient rows iid with replacement, sharing indices
across model/baseline/outcomes/thresholds, and never fixes class counts.

ROC AUC and average precision describe discrimination; Brier/log loss describe
probability error. Neither replaces calibration. Full fixed-bin calibration,
event rate and mean probability accompany the errors; this route does not fit a
recalibration model. Percentile intervals require the prespecified number of
valid repetitions and condition on the already frozen predictor. No automatic
winner, causal effect or clinical utility is inferred. A threshold-only or
outcome-only revision can reuse frozen predictions; model/measurement revisions
invalidate affected descendants. Original sealed runs remain available.

The public `examples/02_key_api/research_prediction.py` freezes an incidence-only
candidate and a hand-declared two-feature logistic rule. Sixteen synthetic units
retain missing index samples, source coverage and outcomes (13 matched units).
It demonstrates generic numeric competition plus the dedicated binary evaluator,
independent arithmetic checks, exact repeat and threshold-only revision, without
training or clinical claims. The complete model/plan schema is also executable
in that example.

The [scikit-learn 1.7 calibration reference](https://scikit-learn.org/1.7/modules/calibration.html),
[data-leakage guidance](https://scikit-learn.org/1.7/common_pitfalls.html) and
[threshold documentation](https://scikit-learn.org/1.7/modules/classification_threshold.html)
support these distinctions. Survival evaluation additionally needs an explicit
time/censoring/IPCW contract; binary evaluation does not substitute for it.

## Fixed-prior regulator activity (Q08)

`regulator_profiles` prepares a complete sample × declared population roster and
the arithmetic mean of the selected log1p expression for all measured genes.
`regulator_activity` requires its exact `profiles`, `observations`, `genes` and
`audit` ports from the same task, plus a versioned signed TF-target prior. The
planner rejects substituted/mixed producers; direct execution checks numerical
content hashes. Source-bound reviewed annotation overlays can provide population
labels, preserving the original H5AD. A label/source change invalidates affected
profiles and activity; a method/target-coverage change can reuse preparation.

Actual decoupler ULM/MLM native scores and diagnostics retain full observation ×
regulator coverage. This is fixed-prior activity on mean expression, not mean
cell activity, a DE-statistic activity, new regulatory edges or causal evidence.
In the audited 2.1.6 release ULM returns within-profile BH values, while MLM
returns raw gene-model P values; neither replaces patient-level inference.
See [Tools](tools.md#fixed-prior-regulator-activity) for exact parameters/ports.

`sample_table` can feed the Q06 `score_comparison` adapter under an explicitly
reviewed fixed measurement. For a paired state contrast, use `condition_col=
population_id`, `sample_col=observation_id`, `experimental_unit_col=unit_id`,
`pairing_col=unit_id`, `method=paired_t`, and a declared A-versus-B contrast.
Use the TF-to-score-column map in `regulators`. Repeated specimens within a unit
require a separate declared design; the scorer refuses ambiguous replication.
Native gene-model P fields and independent-unit comparison P fields stay separate.

The public `examples/02_key_api/research_regulators.py` freezes two native methods
on common expression/prior inputs and demonstrates preparation reuse, activity
revision and coverage-aware feedback. Independent TF truth is unavailable, so
accuracy metrics remain NA and no winner is selected. The numeric competition
schema currently has one reference target per observation; TF-specific truths
must use separate declared evaluations, not a shared or pooled target.

## Measured clone/state summaries and comparisons (Q10)

The Q10 path uses `tumor.summarize_clone_states` and `tumor.compare_clone_states`.
The summary reads only observation metadata and supports existing source-bound
annotation sidecars. Clone and state labels each require explicitly selected
status (`accepted`/`uncertain`) and evidence columns. Selecting any member of a
label/status/evidence trio from a sidecar requires the entire trio, preventing
new labels from inheriting unrelated old approval fields. Uncertain labels remain
in the cell audit and total-cell denominator but do not become biological classes.

The sample roster includes `sample_id,unit_id,visit_id,status`, including missing
and empty samples. Multiple specimens from one visit remain separate. The explicit
clone inventory has `unit_id,clone_id`; a clone name shared by patients denotes
different clones. Provenance must declare `namespace="unit_local"` and the measured
`cross_sample_identity` mapping. Accepted source types are DNA genotype,
mitochondrial variant, lineage barcode and VDJ clonotype. RNA-CNV proxy labels
belong to their separate component route. These declarations are source context,
not independently verified clonality or a requirement for tumor malignancy.

All sample × local clone × state rows are retained. Missing samples have NA
counts; observed empty samples have zero counts and NA proportions. An observed
absent clone can have assigned abundance zero while its state distribution stays
NA. Total unknown clone assignment never becomes evidence of clone absence.
`assigned_clone_fraction` uses all captured cells; `clone_fraction_among_assigned`
has a separately named accepted-clone denominator. `state_given_clone` uses jointly
accepted clone/state cells and an explicit `min_clone_cells`; unknown-state counts
remain visible. The sample-local Cramer's V requires `min_joint_cells` and at least
two positive clone/state margins. Degenerate samples remain NA, without P values.

The comparison consumes exact `table,samples,audit` ports from one summary task.
The owning function additionally verifies content hashes, so direct use cannot
silently mix edited tables and old audits. `contrasts` explicitly lists
`{contrast_id,sample_from,sample_to}` within one unit, with a separate
`contrast_provenance={definition,source,rationale}`. It retains endpoint coverage,
assigned-abundance differences, conditional-state differences and base-2
Jensen–Shannon distance over the complete fixed state universe. Abundance and
state eligibility are separate; no missing distribution is replaced by zeros or
a uniform distribution. No cross-patient clone matching, automatic visit pooling,
selection claim or causal state transition is produced.

All source definitions are parameters included in the computation identity.
Changing a contrast recomputes comparison only; a changed source-bound annotation
or measured definition invalidates summary and its descendants. Review feedback
retains missingness and separate scientific status `NOT_EVALUATED`.

## Sample-level ligand-receptor candidates (Q13)

`liana_interactions` calls `tools.run_liana_sample_interactions` with the exact
parameters documented in [Tools](tools.md). It executes the installed LIANA
implementation of `cellphonedb` or `connectome` separately for each sample.
These names do not invoke the original external CLIs or an R CellChat bridge.
Both methods require the same explicit expression source, log1p provenance,
species/gene namespace, LR resource, sample/unit roster, populations and requested
pairs. CellPhoneDB uses positive `n_permutations`; Connectome requires zero.
Planning validates declarations without loading or probing the backend.

The complete sample × requested pair × resource table retains missing samples,
empty samples, insufficient groups, missing subunits, low expression and unknown
native omissions as NA with reasons. `native` preserves all returned pairs,
including eligible background pairs outside the requested table. `score` is
CellPhoneDB's `lr_means` or Connectome's `expr_prod`; their scales differ.
`cellphone_pvals` and signed `scaled_weight` remain separate diagnostics.
The installed LIANA 1.7.1 permutation P values can be zero and condition complex
permutations on the observed minimum subunit; they are not calibrated patient-level
tests. Repeated specimens remain separate and `units` reports support only.

Backend package/resource source hashes and runtime versions enter task identity.
The owning audit also binds expression, cell/gene IDs, selected observation
metadata, resource, roster, parameters and warnings. Private copies avoid input
mutation, raw/spatial fallback and the installed version's `return_all_lrs=True`
complex-score issue. Native arithmetic uses float32; positive-value loss and
nonfinite conversion are rejected. Coverage feedback returns to R for review.

`examples/02_key_api/research_liana.py` predeclares two real candidates, an unchanged
repeat and a CellPhoneDB-only coverage revision. Its 6-sample/5-unit fixture
includes repeated specimens, a missing group, a missing sample and an empty sample.
The 60-observation reference explicitly has no communication truth: all accuracy
metrics remain NA, no method is selected, and `scientific_validation=NOT_EVALUATED`.

## Real trajectory methods and limited comparison (Q09)

Both adapters call the owning [trajectory functions](tools.md#real-r-trajectory-backends)
and require installed R packages, complete configuration, source/population/root
provenance, sample and independent-unit keys, and an explicit seed. Catalog and
planning calls do not start R. Runtime probes hash R, package trees, loaded DLLs
and the R runtime library tree. The actual external identity enters the task cache
key and each run record; an unavailable or changed backend cannot silently reuse
an older result. Packaged R scripts are part of the implementation fingerprint.

Slingshot can consume Monocle3's `embedding` and `cells` through ordinary task
ports. This compares geometry in a shared **Monocle3-derived** representation,
not two independently comparable end-to-end pipelines. Both root declarations
must be retained: Monocle3 maps cells through principal points to effective
anchors, whereas Slingshot constrains the containing cluster. No common scalar
time or average across Slingshot lineages is synthesized.

The runnable `examples/02_key_api/research_trajectory.py` freezes
signal/null count inputs, roots, method settings and a `maxit` sensitivity before
execution. Synthetic reference order stays outside all analysis inputs. It
compares signed rank agreement, full cell coverage and failure status; repeats
and explicit revisions exercise cache reuse. It does not choose a winner or
claim independent scientific accuracy. Broader comparison and adoption criteria
are specified in the [method benchmark contract](../roadmap/METHOD_COMPETITION_AND_BENCHMARK.md).

Failed task workspaces containing only regular files/directories are moved into
`runs/<run_id>/diagnostics/<task_id>` before staging cleanup. Their hashes are
bound to the sealed run and checked by `read_research_run`, including after store
relocation. They are diagnostic evidence, never reusable completed outputs.
Backend exception chains and stdout/stderr survive even if unsafe staging is
rejected. Use the recorded `tasks[task_id].diagnostics.path`; an error's original
staging path records where execution happened and may no longer exist. The DAG
still stops on task failure; the comparison driver records failed candidates
explicitly rather than dropping them.

## Patient-level clinical outcome association (Q17)

`sample_summary → outcome_cohort → outcome_association` connects fixed Q06
measurements to baseline patient-level association. For discovered programs,
use `program_features → program_outcome_cohort → outcome_association` instead.
Both execute the owning `analysis.prepare_outcome_cohort` and
`analysis.analyze_outcomes` functions. The first route requires `external_fixed`;
the second preserves `frozen_discovery` and the actual upstream evaluation role.

The clinical table has one unique `unit_key` and an explicit `index_sample_key`
per row. Source and clinical unit sets must match exactly (`alignment="exact"`).
Declare `sample_key`, optional `population_key` (explicit `None` for ungrouped
features), `feature_specs=[{name, value_col, population}]`, `clinical_columns`,
`index_definition`, and `measurement` matching the task review. A missing index
sample or target population yields a retained patient with a missing feature;
another visit is never substituted. Other visits remain in `selection` with
their exclusion reason. Generic sample tables require boolean `eligible` and
integer `n_cells`; a cell-count pass does not turn a missing score into a value.

The program route requires `table`, `coverage` and `measurement_source` bound
to the **same** `program_features` task's exact `table`, `coverage` and
`measurement` output ports. Loose external program tables are not supported by
this adapter. Native direct calls check table consistency; runtime producer and
hash checks supply artifact identity. Actual frozen definitions, usage scale,
source status, coverage and reference hash survive the handoff. Direct program
handoffs require the declared discovery/query patient sets to be consistent and
retain the required source counts and coverage fields; a status summary cannot
override contradictory IDs or substitute for missing coverage. Disjoint declared
identifiers do not independently establish outcome-free feature selection.

`outcome_association` binds `cohort` and `audit` from one cohort preparation task.
It requires `unit_key`, `features`, `outcome`, `covariates`, `feature_scales`,
`min_units`, `min_events`, `missing_policy`, `family_id`, `measurement_timing`,
`maxiter` and `tolerance`. No model, cutoff, event coding or covariate is selected
automatically. `covariates={numeric: [...], categorical: {column: [reference, ...]}}`
uses explicit ordered string levels; the first is the reference. Each feature
is fitted separately with all declared covariates. `feature_scales` gives the
positive increment for each reported effect.

| `outcome.kind` | Required outcome fields | Model and reported effect |
| --- | --- | --- |
| `continuous` | `kind`, `column`, `definition` | OLS, HC3 covariance; adjusted mean difference |
| `binary` | previous fields plus `positive_definition` | Explicit 0/1 logistic regression; odds ratio |
| `survival` | `kind`, `time`, `event`, `time_unit`, `time_origin`, `event_definition`, `censoring_rule`, `ties` | Positive duration, explicit 0/1 event; Cox PH hazard ratio, Efron or Breslow ties |

All confidence intervals are 95% normal Wald intervals. `coefficient` and
`standard_error` remain on the linear/log-odds/log-hazard scale for the declared
increment. `measurement_timing` must declare `features="known_at_index"`,
`covariates="known_at_index"`, the preparation task's exact `index_definition`
and an `outcome_window`. Survival `time_origin` must equal that same index
definition. These are caller declarations, not verified timestamps.
The survival branch supports right censoring and static baseline covariates;
delayed entry, repeated events, strata and time-varying effects need other
contracts. A fixed-horizon binary endpoint must be prepared with adequate
follow-up; this function cannot infer whether a recorded zero is valid.

`complete_case` excludes missing data separately for each feature and records
every unit in `participants`; `error` refuses missing selected fields. Rank
deficiency, logistic separation, absent risk-set information, monotone Cox
likelihood and numerical failures retain rows with NA inference and a reason.
The minimum unit/event counts are operational thresholds, not proof of adequate
power. BH includes **all declared features**, with failed tests occupying p=1
internally while keeping public p/q missing. Different model tasks have separate
families; reusing a `family_id` does not merge tests across tasks.

The runtime now restores verified table attributes on internal DAG handoffs,
matching `read_task_output`. Missingness and non-estimability feed the R review;
all runs remain `REVIEW_REQUIRED` / `NOT_EVALUATED`. Model assumptions, treatment
confounding, selection bias, proportional hazards and censoring require separate
scientific assessment. This route does not produce a Q18 performance estimate.

See `examples/02_key_api/research_outcomes.py` for an input-preserving synthetic
Q06→Q17 execution, exact reuse and a prespecified effect-increment revision.

## Candidate identities and explicit review

`marker_candidates` calls the existing native
`analysis.run_marker_annotation_evidence`, with `auroc_detection` or
`auroc_consensus`. It requires a local JSON resource with exactly these fields:

```json
{
  "resource_id": "project-markers",
  "version": "1",
  "species": "human",
  "case_sensitive": true,
  "candidates": [
    {"label": "Type_A", "positive": ["A1", "A2"], "negative": ["B1"]}
  ]
}
```

Under `parameters.config`, declare `cluster_key`, `sample_col`, `species`,
`layer`, `use_raw`, `expression_provenance`, `method`, `min_overlap`,
`min_confidence`, `min_score_margin`, `min_marker_coverage`, `min_detection`,
`min_auc` and `marker_summary`. `auroc_consensus` additionally requires
`min_support_fraction` and `negative_penalty`; `auroc_detection` rejects those
inapplicable options. `layer=null, use_raw=false` explicitly selects X;
`use_raw=true` selects the full raw gene universe. Missing requested sources
never fall back. `sample_col=null` explicitly disables sample summaries.

Supply unintegrated nonnegative log1p expression and describe its origin in
`expression_provenance`. Numerical checks cannot independently establish that
normalization history. The audit retains this declaration, the actual gene
universe, source selector, complete parameters and versioned resource hash.
Gene-level coverage includes unmeasured markers, even for candidates with no
measured genes. Scores are descriptive cluster-versus-rest evidence, not
calibrated identity probabilities or replicate-level inference.

Every winner remains `needs_review=true`, `status=review_required`, and feeds
review feedback to R. This node has **no `cell_annotations` output**. Explicit
manual review is a separate task; candidate tables cannot silently supply
reviewed cell metadata. See `examples/02_key_api/research_candidates.py` for a
real native-scorer demonstration of repeated reuse and resource-version revision.

## Malignancy candidates and explicit evidence sources

`malignancy_candidates` calls `tumor.run_malignancy_interpretation` on the
declared identity and expression sources. Its required inputs are `data: h5ad`
and `resource: json`; the optional source-bound `annotations` input follows the
handoff rules below. The local tumor-marker resource has exactly these fields,
distinct from the Q01 candidate-marker format:

```json
{
  "resource_id": "project-tumor-context",
  "version": "1",
  "species": "human",
  "case_sensitive": true,
  "evidence_role": "tumor_marker_context",
  "genes": ["EPCAM", "KRT8"]
}
```

Resource identifiers, version and species must be nonempty strings; species must
match the configuration. Genes must be nonempty, unique under the declared case
policy and free of surrounding whitespace. `case_sensitive` must be boolean,
`evidence_role` must be `tumor_marker_context`, and unknown fields are rejected.
This resource supplies expression context, not validated malignant identity.

`parameters.config` requires all 17 fields explicitly. For example, a human
dataset with reviewed T-cell references can declare:

```json
{
  "annotation_key": "identity",
  "cluster_key": "cluster",
  "species": "human",
  "cancer_type": null,
  "layer": "log1p",
  "use_raw": false,
  "expression_provenance": "Project unintegrated log1p normalized expression",
  "run_cnv": true,
  "cnv_layer": "counts",
  "cnv_score_key": null,
  "reference_labels": ["T cell"],
  "cnv_provenance": "Project raw counts and explicitly reviewed reference cells",
  "run_malignancy_score": true,
  "precomputed_signature_key": null,
  "signature_provenance": "Native signature scoring of the selected log1p expression",
  "threshold": 0.55,
  "suspect_threshold": 0.35
}
```

Use provenance text that describes the actual project sources. `layer=null,
use_raw=false` selects X, while `use_raw=true` selects the full raw gene universe
and requires `layer=null`. Missing requested expression never falls back. CNV
generation separately selects `cnv_layer` (`null` means X), requires finite,
nonnegative integer-valued counts, chromosome coordinates and enough explicitly
named reference cells for the backend. Generated CNV and native signature
evidence currently support **human inputs only**.

For external CNV, set `run_cnv=false`, supply `cnv_score_key` and nonempty
`cnv_provenance`, and set `cnv_layer=reference_labels=null`. For an external
signature, set `run_malignancy_score=false` and supply
`precomputed_signature_key` plus nonempty `signature_provenance`. Other species
may use these explicitly declared external scores. To disable either source,
set its generation flag to false and its score key and provenance to null.
Generation and an external score cannot be selected together. Existing score
columns are never opportunistically reused. Boolean fields require booleans;
thresholds must be finite with `0 <= suspect_threshold <= threshold <= 1`.

The seven output ports are `table` (group candidates), `cells` (per-cell calls
and completeness), `evidence` (component and combined scores), and the JSON
ports `sources`, `summary`, `resource`, `audit`. Candidate tables remain
`needs_review=true`, `status=review_required`; there is **no `cell_annotations`
output**. The audit records the exact configuration, versioned resource hash,
expression selector and gene universe, native parameters and provenance text.
External provenance, species and identity declarations are not independently
verified: `provenance_verified=false` and
`scientific_validation=NOT_EVALUATED` remain explicit.

Unmeasured marker coverage and unavailable requested evidence remain visible.
Where a requested component is unavailable, the combined score stays missing
and the call unresolved; weights are not redistributed to available components.
Incomplete evidence yields `purity_assessment_status=insufficient_evidence`,
without a low-purity warning. Scores and candidate fractions are descriptive
heuristics, not calibrated probabilities or validated tumor purity. The
scheduler returns an `identity_review` feedback action; applying a supplied
malignancy decision remains the separate `malignancy_review` task.

## Reviewed identity, annotation handoff and standalone composition

`identity_review` calls `analysis.apply_annotation_review`; `malignancy_review`
calls `tumor.apply_malignancy_review`. These adapters apply supplied manual
decisions. Candidate generation, evidence collection and researcher acceptance
remain distinct responsibilities. Q01 review tables contain the declared
grouping keys, `label`, `status` (`accepted`/`uncertain`) and `evidence_note`;
Q02 tables require `sample_key`/`cluster_key` combinations, `status`
(`malignant`/`non_malignant`/`uncertain`) and `evidence_note`. Every observed
grouping combination needs exactly one decision. The explicit `key_added` and
all generated companion fields must be new observation columns, including when
revising an existing interpretation.

The owning direct review functions validate keys, evidence strings and result
namespaces before committing metadata, and reject AnnData views to avoid
implicit expression copies. Reapplying a direct identity review without lineage
clears that output key's old lineage. Scheduler adapters require new output
names, including an existing lineage companion even when omitted from this review.

Adapters with one H5AD input accept an optional `annotations` port of kind
`cell_annotations`. It must be declared together with the nonempty
`parameters.annotation_columns` list. For example, a downstream H5AD task can
consume a prior identity task with:

```python
task["inputs"]["annotations"] = {"task": "identity", "output": "annotations"}
task["parameters"]["annotation_columns"] = [
    "identity", "identity_status", "identity_evidence",
]
```

The typed annotation artifact binds the original H5AD's SHA-256 and byte size,
and must cover exactly its unique cell identifiers. An H5AD with different
contents is rejected even when its cell IDs match. Columns are aligned by cell
ID and only explicitly selected columns are added to the task's working observations. Existing fields,
including patient/sample identifiers and their missing values, cannot change.
Categories and missing annotations are retained. This metadata handoff does not
rewrite the source H5AD or copy its expression matrix into the store. A bare
table with a matching `cell_id` column is not a source-bound annotation artifact. Cache identity
includes the annotation parent artifact, output selector and selected columns.

Carry each label together with its status and evidence fields when selecting
columns. The annotation handoff neither filters uncertain cells nor turns their
labels into accepted identities. A downstream analysis must declare how its
selection and denominator handle them; epithelial labels do not establish
malignancy.

Standalone Q03 uses `analysis.build_composition_features` and
`analysis.compare_composition_features`. It needs no state scores or Q06
measurement review. The caller declares sample/population keys, sample-constant
`metadata_cols`, the captured-cell denominator and a finite positive `pseudocount`.
The complete observed sample × population table retains zero counts, totals,
proportions, natural-log CLR values and the population universe. Missing rows
are rejected at comparison, rather than reconstructed as zero. Declare
`experimental_unit_col`, condition, contrasts, `welch`/`paired_t` and minimum
sample counts explicitly; repeated units cannot silently become independent
replicates. BH covers all finite population × contrast composition tests in
that call. The existing Q03 + Q06 adapters retain their joint abundance/state
BH family.

The repository example `examples/02_key_api/research_identity.py`
([run command](#cli-and-executable-examples)) connects Q01 → Q02 → Q03,
retains uncertain cells in the denominator,
and demonstrates review revision with a new file. The identity node is reused
when only the malignancy review changes; the changed node and its descendants
are recomputed while the original sources and prior results remain available.

## Pseudobulk differential expression to gene-set interpretation

`de_enrichment` connects Q04 `pseudobulk_de` or `pseudobulk_de_from_counts` evidence to Q07 offline ORA through
`analysis.select_de_gene_set` and `analysis.overrepresent_de_genes`. It consumes
the complete DE `table` and its `design`, plus
`collection={collection_id,gene_sets}`. The versioned collection ID must match
`parameters.collection_id`. If table or design comes from a task, both must
bind the same Q04 pseudobulk node's exact `table` and `design` outputs. The graph
rejects cross-node and mixed external/task pairs. External table/design pairs
still undergo content and scope checks; their common origin is a researcher
provenance/review declaration, not independently verified lineage.

Selection requires explicit `group`, `condition1`, `condition2`, `q_column`,
`q_threshold`, `min_abs_effect` and `direction` (`up`/`down`/`both`). It uses the
actual DE fields `names`, `pvals`, `logfoldchanges` and a recorded adjusted-P
column (`pvals_adj`, `padj`, `padj_within_group` or `padj_global_by`). Effects are
`condition2 - condition1`; the selected adjustment is not automatically an FDR
estimate. Group/contrast, method, unit counts and source design must agree.
The design's `n_tested_genes` guards against passing a significance-filtered
table as the complete contrast.

The tested background contains only genes in that contrast with finite raw P,
selected adjusted P and effect, before significance, effect-size or direction
selection. Other groups, other contrasts and count-filtered or failed tests do
not expand it. `selection` records per-gene eligibility and reasons;
`definition` records genes, background and gene sets; `audit` retains source
`inference_level`, `claim_level`, design status, publication-inference flag and
pseudoreplication warning. ORA preserves those fields and uses its complete
eligible-term BH family; it does not upgrade the original evidence.

An empty selection produces an empty enrichment table and a `non_estimable`
annotation audit with reason `empty_selection`; unavailable source testing
likewise remains non-estimable. No threshold is relaxed and no absent-biology
claim is inferred. The executable
repository example `examples/02_key_api/research_expression.py`
([run command](#cli-and-executable-examples)) runs the Q04 → Q07 chain and an
explicitly declared threshold revision
that preserves the tested universe while producing an empty selection.

For already aggregated raw counts, use `analysis.run_pseudobulk_de_from_counts`
or the adapter of the same name. The `counts` DataFrame has unique string sample
IDs as its index and unique gene IDs as columns. `metadata` has a named sample
column, condition, biological unit, actual `n_cells`, and any blocking/covariate
fields. Rows are matched by sample ID; mismatched/duplicate specimens are rejected.
Zero-cell specimens are retained in the input roster with zero counts and fail
the declared coverage threshold. A supplied `library_size` must equal the input
row sum. The returned design includes every specimen's coverage and eligibility.
Supply one population per preaggregated input with `groupby=null`, `group_names=null`,
`layer=null`, `use_raw=false`, `fallback_to_cell_level=false`, an explicit
experimental-unit column and one of the methods below. Results use `group=all`.
Both input routes apply coverage first and keep genes whose summed counts across
the selected specimens reach `min_counts` for that contrast. An empty retained
gene set blocks the contrast. A specimen with zero counts over a nonempty
retained set causes an error. Supply the full count matrix for normalization.

| Method | Model and statistic | Backend identity in research runs and competitions |
| --- | --- | --- |
| `welch_logcpm` | Independent groups only, Welch t on logCPM | Shared Python runtime |
| `linear_model_logcpm` | OLS on logCPM with optional fixed effects | Shared Python runtime |
| `deseq2` | Negative binomial GLM, Wald statistic, `n_cpus=1` | Python runtime and `pydeseq2` distribution |
| `edger_qlf` | TMM normalization, edgeR quasi-likelihood F | R environment and DE script |
| `limma_voom` | TMM normalization, voom weights, moderated t | R environment and DE script |

For paired specimens, identify the patient with `experimental_unit_col` and
`block_col`. The three count backends use one matrix with an intercept,
categorical block indicators, `design_covariates` and a final indicator for
`condition2`. Numeric covariates are continuous. Strings, booleans and categories
are factors. The effect is log2 fold change for `condition2` relative to
`condition1`. These models reject rank deficiency and zero residual degrees of
freedom. They use BH by default with PyDESeq2 independent filtering disabled.
At `min_counts=0`, all-zero genes remain visible as `non_estimable` with missing
test values and are excluded from adjustment and the Q07 background.

Only the two R methods invoke `config.rscript` (default `Rscript` on PATH).
They require locally installed edgeR, limma, statmod and jsonlite. The probe
hashes the executable, scripts, package trees and runtime libraries including
loaded DLLs. The workflow verifies identity before cache reuse and publication.
An explicit fit failure propagates without switching to another model.

```python
from scLucid.analysis import run_pseudobulk_de_from_counts
from scLucid.utils._table_io import write_table

result = run_pseudobulk_de_from_counts(
    counts, metadata,
    sample_col="sample", condition_key="condition", experimental_unit_col="patient",
    block_col="patient", contrasts=[("Pre", "Post")],
    method="linear_model_logcpm", robust_cov_type="nonrobust",
    layer=None, use_raw=False, fallback_to_cell_level=False,
    min_cells_per_sample=20, min_samples_per_condition=3,
    min_counts=10, pseudocount=0.5,
)
# Scheduler table ports use typed table JSON, preserving the specimen index.
write_table("counts.json", counts)
write_table("metadata.json", metadata)
```

The real GSE236581 full-gene execution and its remaining interpretation limits
are described in [Core research chains](../roadmap/CORE_RESEARCH_CHAINS.md).

## Spatial organization within sections

`spatial_organization` calls
`scLucid.tools.spatial.summarize_spatial_organization` with `data: h5ad`.
The task requires these 15 explicit fields directly under `parameters`:

```json
{
  "features": ["signal", "partly_missing"],
  "section_key": "section",
  "sample_key": "sample",
  "unit_key": "patient",
  "spatial_key": "spatial",
  "coordinate_unit": "micrometer",
  "graph": {"method": "radius", "n_neigh": null, "radius": 1.01},
  "mode": "moran",
  "n_permutations": 39,
  "random_state": 73,
  "alternative": "two-sided",
  "missing_policy": "omit",
  "min_observations": 4,
  "max_missing_fraction": 0.5,
  "feature_provenance": {
    "signal": "Prespecified synthetic coordinate gradient",
    "partly_missing": "Same synthetic gradient with one coordinate column unmeasured"
  }
}
```

`features` names unique, nonempty real numeric obs columns; infinite values and
boolean/complex features are rejected. `feature_provenance` maps exactly those
features to nonempty declarations of their source, definition and scale.
The graph object has exactly `method`, `n_neigh` and `radius`. Radius graphs
require a finite positive radius and `n_neigh=null`; kNN graphs require a positive
integer `n_neigh` and `radius=null`. Graphs use binary undirected union edges,
without self-loops or row standardization. `mode` is `moran` or `geary`;
`alternative` is `two-sided`, `greater` or `less`. The permutation count and seed
are nonnegative integers, `min_observations` is an integer of at least three,
and `max_missing_fraction` is finite in `[0, 1]`.

Graphs are built separately for each `(sample, section)`. Every sample must map
to exactly one independent unit; identifiers must be complete and unambiguous.
Coordinates must be finite real values with shape `(n_obs, 2)`, in the declared
unit. Each sample/section must represent one registered coordinate frame.
Fields of view with their own local coordinate origins need separate section
IDs, even when they come from the same tissue section. Coordinate registration,
feature definitions and biological-unit declarations remain researcher
assertions; the audit records `feature_provenance_status=declared_not_verified`.

`missing_policy="error"` rejects missing feature values. With `"omit"`, each
feature uses the induced subgraph on its measured observations: only those nodes
and their existing edges are retained, and neighbors are not rebuilt. Isolates remain in
centering and randomization. Empty graphs, inadequate coverage/observations and
constant features retain `non_estimable` rows with missing statistics and P
values, together with graph and coverage diagnostics. They produce review
feedback without changing the graph or relaxing cutoffs.

The null permutes retained feature values across all retained observations
within that section, including disconnected components and isolates; this
exchangeability assumption needs independent review. No permutation crosses
section boundaries. Two-sided tests measure distance from the fixed null
expectation (`-1/(n-1)` for Moran and `1` for Geary), include ties and use
`(b+1)/(B+1)`. `greater` means a larger statistic; positive spatial association
uses `greater` for Moran and `less` for Geary. Zero requested permutations
retain the statistic with a missing P value. BH correction spans all finite
section-by-feature P values in the task; the audit retains declared, tested and
non-estimable counts.

Five ports preserve the evidence: `table` contains each section-by-feature
result; `sections` contains geometry and eligibility diagnostics; `units`
contains each independent unit's sample/section/observation and eligible-test
support; `edges` contains each original undirected geometry edge once, with cell
IDs, sample/section/unit, distance and weight; `audit` records the parameters,
null, missingness and multiple-testing rules. `edges` describes geometry before
feature-specific missingness. Unit summaries are `descriptive_coverage_only`:
there is no patient-level test or P-value combination, and fields of view do not
become independent patients. Results remain exploratory with
`scientific_validation=NOT_EVALUATED`; they do not establish niches, direct
contact, signaling or causal mechanisms.

## Program discovery, frozen measurement and interpretation

The six program adapters call the existing tumor-module functions; discovery is
an actual factorization, not a placeholder or a relabelled precomputed score.
The executable example `examples/02_key_api/research_programs.py` declares this
graph:

```mermaid
flowchart LR
    D[Q05 program_discovery] --> F[Q05 program_freeze]
    F --> P[Q06 + Q14 program_projection]
    P --> M[Q06 program_features]
    M --> C[Q06 program_comparison]
    F --> M
    F --> C
    F --> A[Q07 program_annotation]
    Q[Query counts and reviewed selection] --> P
    S[Specimen metadata] --> M
    G[Versioned gene sets and background] --> A
```

Discovery, projection and annotation take their scientific settings in
`parameters.config`; output paths and input directories belong to the runtime
and cannot be supplied in that config. Discovery declares the counts layer,
species/assay, selected patients, genes, candidate/selected ranks and rationale,
cell budget, balancing choice, factorization seed and separate sampling seed.
Choose `method="nmf"` or `method="cnmf"` explicitly; the latter requires the
optional `scLucid[programs]` backend `cnmf==1.7.1`. Neither a successful fit nor a
frozen dictionary establishes independently recurrent biological programs.
`n_restarts` is explicit: exactly one for NMF, at least four for cNMF. cNMF also
requires an explicit `density_threshold` in `(0, 2]`. Discovery and query
projection each declare `max_relative_error` (a threshold or `None`).

Projection keeps the frozen basis and its count-space definition fixed. Missing
genes are not imputed to zero. Coverage thresholds and any residual rejection
rule are explicit; cross-assay use requires `allow_assay_mismatch=True` and a
nonempty `assay_transfer_reason`. These permissions do not establish calibrated
transport or make partial-gene measurements equivalent to full-coverage ones.
Specimen features retain coverage denominators and the exact reference/projection
hashes, assay policy and aggregation rules. `program_comparison` uses the stored
feature columns and `patient_id`, rejecting repeated-unit designs that the
selected comparison method cannot support. Usage fractions are not cell-type
abundances or gene-set scores.

`independent_evaluation` is checked against the loaded frozen reference, not just
the review's text. The check requires complete recorded discovery roles and
rejects overlap in declared patient, specimen or training-cell identifiers.
Declared discovery patients remain protected even if they did not contribute
cells to the final fit; renaming cells does not bypass a patient overlap. Legacy
references without complete discovery roles cannot be promoted to this branch.
The audit is preserved in `evaluation`/`measurement` outputs, and the same checks
are applied when deriving features and comparing them. Disjoint declared IDs
are an engineering condition, not independently verified evidence of biological
independence, outcome-free feature selection or clinical validity.

Program annotation consumes the frozen reference directly and requires
`collection={gene_sets,background}` plus resource name/version/species. The
background must match the complete reference-gene universe. Its ORA interprets
program genes; it does not turn those genes into a within-population condition
effect or upgrade discovery evidence.

## Data management and reuse

Direct `inputs` declarations use absolute `path`, `kind` and
`provenance={source,evidence_role,...}`. Data kinds are `h5ad`, `table`, `json` and
the source-bound `cell_annotations`;
directory kinds are `program_fit`, `program_reference`, `program_projection`,
`program_features` and `program_annotation`. A `table` input is pandas
`orient="table"` JSON, retaining identifier/category/boolean types. CSV inference
is deliberately not used at this boundary. H5AD observation-only tasks do not
load the expression matrix. For Q12, the loader reads obs and only the obsm
entry named by `spatial_key`, without deserializing X, layers, raw or other obsm
entries. The complete input file is still hashed for source identity.
The selected coordinate name must be one direct obsm key, not an HDF5 path.
Selected metadata rejects soft/external links, virtual datasets and external
raw storage, because those dependencies are not bound by the registered file's
hash. Unselected payloads are not dereferenced.
Expression-consuming tasks currently load their
H5AD; sparse target coverage avoids densifying the entire matrix. This is not an
out-of-core execution engine or a live RAM manager.

Existing upstream QC, preprocessing and identity review files can be registered
without copying them:

```python
registry = InputRegistry("project_runs")
review = registry.register_file(
    "/absolute/project/identity_review.json", kind="table",
    provenance={"source": "reviewed identity table v2", "evidence_role": "upstream review"},
)
cells = registry.register_file(
    "/absolute/project/reviewed.h5ad", kind="h5ad",
    provenance={"source": "project reviewed cells", "evidence_role": "development"},
    parents={"identity_review": review["key"]},
)
specification["inputs"] = {"cells": {"reference": cells["key"]}}
```

An existing program directory can likewise be bound without copying it:

```python
frozen = registry.register_directory(
    "/absolute/project/frozen_programs", kind="program_reference",
    provenance={"source": "frozen discovery dictionary v1", "evidence_role": "development"},
    parents={"identity_review": review["key"]},
)
specification["inputs"]["reference"] = {"reference": frozen["key"]}
```

References preserve source hashes, size, declarations and parent lineage;
resolution verifies the source and its registered ancestors. Directory hashes
also bind nested relative file names and empty subdirectories. Symlinks and
special files are rejected. Registration is not a backup, so external sources
must remain available. Changed content gets a new reference; old references fail
verification instead of silently pointing to replacement data. Merely declaring
`kind="program_reference"` does not create a valid frozen model: the consuming
adapter still checks the program module's manifest and measurement contract.

Computed nodes are keyed by input lineage, output selectors, parameters,
measurement definitions, package source and numerical library versions. Intact
matching nodes can be reused across runs. A changed comparison parameter reuses
unchanged features and recomputes that comparison and its descendants. Corrupt
nodes are rejected, never silently repaired. Program nodes use opt-in nested
artifact storage; root store manifests and nested model manifests are distinct.
The runtime publishes successful directory trees atomically, verifies parent
nodes before downstream consumption, and rechecks all recorded nodes before
reporting completion. External-input registration copies no H5AD or model tree;
the factorization backend may persist its selected training matrix and diagnostic
files as part of the computed model artifact.
Spatial node identity also includes the installed `scikit-learn` and `h5py`
versions used by its graph and selective H5AD-reading backends. Changing a graph
parameter or feature declaration invalidates reuse for that node and its
descendants; matching numerical settings alone are insufficient after a backend
or implementation change.

`read_task_output` verifies output bindings. Table outputs use round-trip float
serialization and restore attributes such as the ORA universe. `cell_annotations`
outputs are DataFrames retaining their source binding; directory outputs
return a `pathlib.Path` for the existing model loaders:

```python
from scLucid.tumor.program_annotation import load_program_reference

reference_path = read_task_output("project_runs", run["run_id"], "freeze", "reference")
reference = load_program_reference(reference_path)
```

Treat returned artifact paths as immutable. Editing one invalidates its recorded
identity rather than updating historical evidence in place.

Runs store a specification, task states, input references, outputs, feedback,
report and integrity receipt. Completed/failed run records are not overwritten;
failed runs retain completed nodes and diagnostics. `ArtifactStore.inventory()`
reports bytes and transitive run references, including inputs to failed runs.
Cleanup is preview-only. The store is local and single-process; concurrent writers,
remote storage, deletion and external manuscript pin management are not supported.

## R/Q feedback and explicit revision

`run["feedback"]` maps each task's evidence and limitations back to the original
research question. Missing coverage, non-estimability, empty tables and failures
become concrete review actions. Execution `COMPLETED` is distinct from research
`REVIEW_REQUIRED` and `scientific_validation=NOT_EVALUATED`. The scheduler does
not choose an interpretation from a p-value or tune parameters for significance.

```python
revised = revise_research(
    "project_runs", run["run_id"], changed_specification,
    rationale="Evaluate a prespecified minimum-coverage sensitivity",
    decisions=["Keep both estimates and document any disagreement"],
)
next_run = run_research(revised, "project_runs")
```

The new declaration records the parent run hash, rationale and decisions; normal
eligibility is applied again. Reading a run checks its sealed revision ancestry.
Historical results remain available even when the research question changes.

## Frozen method competition and evaluation

`method-competition-v0.1` adds a reusable numeric comparison layer over complete
v0.2 workflows. Candidate functions remain in their owning analysis modules;
the competition driver freezes declarations, reference bytes and input/software
identities, then runs each eligible candidate in the shared store. Each candidate
gets its own sealed run, so ordinary method failure does not stop the next
candidate. Shared inputs and matching computations can reuse existing artifacts.
Before the first fit, the driver also freezes every candidate task's external
backend probe. It rechecks these identities around execution and binds the sealed
run's recorded environments to the freeze, including a consistent subset for a
failed run. An initially unavailable backend blocks only its candidate. Input,
reference, implementation or backend drift invalidates the whole comparison.
History reading never probes current tools; older sealed records remain readable
without claiming a backend prefreeze that they did not record.

```python
from scLucid.research import (
    plan_method_competition, run_method_candidates, read_method_competition,
    evaluate_method_candidates, read_method_evaluation,
)

plan = plan_method_competition(specification, "project_runs")
comparison = run_method_candidates(specification, "project_runs")
result = evaluate_method_candidates("project_runs", comparison["competition_id"])
metrics, coverage = result["metrics"], result["coverage"]
history = read_method_evaluation(
    "project_runs", comparison["competition_id"], result["record"]["evaluation_id"],
)
```

The exact schema is in the [implementation contract](../roadmap/METHOD_COMPETITION_IMPLEMENTATION.md).
Declare at least two candidates, a baseline, adoption/maintenance/implementation
evidence, representation and supervision, output ports, native component
inventory, reference roster and metrics before execution. Evidence fields are
declarations; they do not establish popularity, biological truth or independence.
Known training-unit overlap and byte-identical reference material in registered
input ancestry block a declared independent evaluation. Undocumented model
exposure cannot be ruled out by these checks.

The first evaluator supports signed Spearman correlation, MAE and RMSE.
`within_unit` retains unit-specific metrics; `across_units` requires exactly one
observation per unit. Error metrics require matching quantity, scale and unit.
No orientation correction, fitted calibration, best-lineage selection, confidence
interval, p-value or automatic winner is produced. Categorical, topology,
survival and multi-dataset benchmark evaluators remain outside this first API.

Evaluation reads only frozen results and the owned reference snapshot; it cannot
refit an analysis. It returns `record`, `metrics`, `coverage`, `observations`,
`candidate_status`, `costs`, `audit`, `feedback` and `reused`. Failed candidates,
inapplicable candidates, missing predictions and absent native components keep
their original denominators and reasons; unknown support is NA. Cost records
contain elapsed time and cache mode; peak memory is not measured. Mixed numeric
types retain exact scalar values through comparison and table readback.

Evaluations are separately sealed under `method_evaluations/`. Exact repeat
verifies and reuses the evaluation; changing metric choices requires an explicit
new competition declaration, while its unchanged analysis nodes can still reuse
the shared cache. Interrupted evaluation writes do not occupy the final ID and
can be retried. Readers verify all bound artifacts, including diagnostic ports
not selected for metrics, without needing the original external input files.
The store remains single-process. All feedback retains `REVIEW_REQUIRED`,
`NOT_EVALUATED` and `selection_status=not_performed`.

Each task's reuse identity contains the conservative package source digest,
shared base runtime and its declared adapter dependencies. The run still records
and rechecks the full dependency union. Adding an evaluation-only dependency
therefore need not rerun upstream predictions; changing a used dependency
invalidates that task and its descendants. Program/cNMF-specific dependencies
and external backend content probes remain included. A package source change
still conservatively invalidates all task caches. Earlier sealed runs remain
readable without executing their old environment.

The underlying `run_research(..., return_failed=True)` opt-in returns a sealed
v0.2 failure record to orchestration callers. Its default still raises the
original error; planning failures occur before a run record. The opt-in is not
available for the legacy v0.1 route.

## CLI and executable examples

```bash
python -m scLucid.research catalog
python -m scLucid.research plan research_spec.json --store project_runs
python -m scLucid.research run research_spec.json --store project_runs
python -m scLucid.research show RUN_ID --store project_runs
python -m scLucid.research inputs --store project_runs
python -m scLucid.research inventory --store project_runs
python -m scLucid.research competition-plan competition.json --store project_runs
python -m scLucid.research competition-run competition.json --store project_runs
python -m scLucid.research competition-show COMPETITION_ID --store project_runs
python -m scLucid.research competition-evaluate COMPETITION_ID --store project_runs
python -m scLucid.research evaluation-show COMPETITION_ID EVALUATION_ID --store project_runs
python examples/02_key_api/research_method_competition.py --output-dir /tmp/sclucid-comparison-new
python examples/02_key_api/research_prediction.py --output-dir /tmp/sclucid-prediction-new
python examples/02_key_api/research_workflow.py --output-dir /tmp/sclucid-example-new
python examples/02_key_api/research_programs.py --output-dir /tmp/sclucid-program-example-new
python examples/02_key_api/research_identity.py --output-dir /tmp/sclucid-identity-example-new
python examples/02_key_api/research_expression.py --output-dir /tmp/sclucid-expression-example-new
python examples/02_key_api/research_candidates.py --output-dir /tmp/sclucid-candidates-example-new
python examples/02_key_api/research_malignancy.py --output-dir /tmp/sclucid-malignancy-example-new
python examples/02_key_api/research_spatial.py --output-dir /tmp/sclucid-spatial-example-new
```

`plan` and `competition-plan` exit 2 for a blocked declaration and write no analysis
output. `competition-run` exits 1 for an invalidated comparison or a failed/blocked
candidate while retaining the complete ledger; an intentionally inapplicable
candidate alone does not make execution fail. `revise`
emits a new spec to stdout without running it. These synthetic examples require a
new output directory, generate their own inputs and demonstrate execution,
matching-node reuse and explicit feedback revisions. `research_programs.py`
runs real NMF computations on invented sparse counts with separate discovery and
query units, then freezes, projects, measures, compares and annotates programs.
`research_identity.py` applies explicit identity and malignancy reviews before
standalone composition comparisons; `research_expression.py` uses real
pseudobulk computations and a contrast-specific tested universe for ORA.
`research_malignancy.py` starts with an H5AD without identity labels, applies a
complete supplied synthetic Q01 review, and explicitly passes identity, status
and evidence to Q02. It runs actual CNV and signature backends on 120 synthetic
cells, including 60 reference cells. Exact repeat reuses both tasks; a
prespecified resource-version revision reuses Q01 and recomputes Q02. Replacing
the marker resource with unmeasured genes retains CNV/signature evidence but
leaves combined calls unresolved, with review feedback and no low-purity claim.
Public readers verify every output port, source bindings and preserved inputs
and history; `demo_summary.json` records reuse and revision outcomes.
`research_spatial.py` uses 12 synthetic sections from six samples and three
patients, with overlapping coordinate grids and signal/constant/missing
features. It verifies section-local edges, exact-repeat reuse, descriptive unit
support and a prespecified smaller-radius revision that produces no edges.
That revision recomputes Q12 and preserves non-estimable feedback, source files
and baseline artifacts. All five ports are read through the public API; no
H5AD copy is written into the store.
These are engineering demonstrations, not biomedical studies or independent
scientific validation. Every run retains `scientific_validation=NOT_EVALUATED`.

`research_method_competition.py` compares two coverage policies for fixed score
summaries across eight synthetic independent units. It includes a runtime-failed
candidate before the stricter policy and an explicitly inapplicable candidate,
then checks repeat reuse and a predeclared metric-only revision. It exercises
competition infrastructure, not the relative accuracy of two different tools.

The legacy `research-v0.1` R-custom coupled Q03/Q06 pilot remains compatible
through `plan_research/run_research` and its existing example. Its historical CSV
artifacts and scientific-validation status are unchanged; it is not silently
migrated into the v0.2 graph or revision format.
