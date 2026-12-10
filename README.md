# scLucid

### A question-driven framework for tumor single-cell research

[![PyPI version](https://badge.fury.io/py/sclucid.svg)](https://badge.fury.io/py/sclucid)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Build Status](https://github.com/yelu61/scLucid/actions/workflows/build.yml/badge.svg)](https://github.com/yelu61/scLucid/actions)

**Start with a research question. Connect study design, analysis and evidence.**

scLucid is a Python research framework that starts from tumor single-cell data
and connects biological and clinical questions to study design, reusable analysis
tasks and reviewable evidence. Its intended use is to help researchers decide
what their data can answer, select compatible analyses, inspect sample-level
results and identify the evidence needed for stronger conclusions. Spatial,
bulk, clinical and perturbation evidence can contribute to the same question
when their measurement and study designs are compatible.

**中文定位：** scLucid 是以单细胞数据为起点、面向肿瘤研究问题的分析与证据组织框架。它旨在帮助研究者将生物学或临床现象转化为可检验问题，判断数据与设计能回答什么，组合分析任务，并形成可追溯、可复核且解释边界明确的患者／动物级证据。

The current local development catalog is **`rq-v2-draft`: R01–R08 plus
R-custom, and Q01–Q18**. Executable branches are declared separately from
scientific validation. Published packages and remote snapshots may differ from
this local checkout; this page is not a release announcement.

```mermaid
flowchart TD
    R[Research question and alternatives] --> D[Design and data eligibility]
    D --> Q[Selected Q tasks]
    Q --> F[Module functions and tool adapters]
    F --> E[Estimates, coverage and figures]
    E --> V[Answer, limits and next evidence]
    V -->|Explicit revision| D
    S[Versioned inputs and artifact store] --> F
    E --> S
```

The diagram describes the current relationship between layers. The
[historical v7 concept figure](docs/assets/sclucid_question_driven_framework.svg)
uses the older 6R/9Q vocabulary and is retained as design history.
**Historical Q1 is not current Q01, and historical R02 is not current R02.**
See the [explicit migration map](docs/research_catalog.md#historical-identifiers).

**[Get started](#get-started)** · **[Design freeze](docs/DESIGN_FREEZE.md)** · **[Current catalog](docs/research_catalog.md)** ·
**[Research execution](docs/api/research.md)** · **[Two real-data chains](docs/roadmap/CORE_RESEARCH_CHAINS.md)** ·
**[Roadmap](docs/roadmap/index.md)**

## Research questions

| Entry | Research context |
| --- | --- |
| R01 | 图谱、身份与恶性界定 |
| R02 | 肿瘤与微环境异质性 |
| R03 | 发生、进展与转移 |
| R04 | 治疗响应、残留与复发 |
| R05 | 状态可塑性与调控 |
| R06 | 生态组织与互作 |
| R07 | 靶点、干预与实验优先级 |
| R08 | 临床测量与患者分层 |
| R-custom | 跨入口或自定义研究问题 |

Research entries define the question, intended use, competing explanations and
required evidence. Q tasks provide bounded analytical evidence under declared
designs. Functions own the computations; the scheduler handles dependencies,
provenance and reuse. A completed task does not establish that the research
question is answered. Researcher review connects evidence back to R.

The relationship is conditional and many-to-many. For example, R04 may combine
Q03 composition and Q06 fixed-state comparisons; add Q05 when program discovery
is needed, Q04/Q07 for an eligible gene-level contrast and interpretation, or
Q10 when measured clone/lineage evidence exists. Without appropriate response
labels, response association remains unanswered. A pre/post difference does
not by itself establish treatment causality or a resistance mechanism.

### Reusable Q task catalog

| Task families | Questions |
| --- | --- |
| Q01–Q02 | Identity evidence; malignancy evidence |
| Q03–Q07 | Composition; differential expression; program discovery; fixed features; gene-set interpretation |
| Q08–Q10 | Regulators; continuous state structure; measured clone–state relationships |
| Q11–Q13 | Sample covariation; spatial organization; candidate ligand–receptor interactions |
| Q14–Q18 | Measurement transfer; RNA target coverage; perturbation prediction; outcome association; frozen predictor evaluation |

The [generated catalog](docs/research_catalog.md) lists exact function names,
adapters and limits from the running code. Q16 remains outside the public
scheduler despite its separate development pilot. Bounded execution support
never implies that all methods/designs in a Q family are implemented or that
scientific validation has been completed.

## How the framework works

1. Define the research question, biological units, specimens, conditions,
   pairing, intended use and alternative explanations.
2. Review counts, QC, expression representations, labels and provenance;
   declare which tasks the design and available data support.
3. Compose explicit Q tasks and execute the owning module functions. The
   runtime retains input hashes, parameters, result lineage and verified reuse.
4. Export source-linked estimates and figures, draft answers to each subquestion,
   and state what remains unassessed or non-estimable.
5. Review the evidence and use an explicit revision to change the design,
   inputs or tasks while retaining previous runs.

## What scLucid brings to a project

| Principle | Practical consequence |
| --- | --- |
| **Question-led analysis** | Study design and intended outputs guide which methods to use. |
| **Composition and state stay distinct** | Population abundance and within-population expression answer separate questions and retain their own denominators. |
| **Biological units stay explicit** | Patients or animals, specimens and cells have different roles; more cells do not create more independent replicates. |
| **Reviewable decisions** | QC and preprocessing expose a recommendation before an explicit policy is applied, with parameters, warnings and provenance retained. |
| **Evidence-linked interpretation** | Task outputs connect estimates and figures to source rows, sensitivities and unresolved evidence gaps. |
| **Reusable foundations** | Stepwise examples and existing APIs support project-specific analyses; optional dependencies are added when needed. |

These are design commitments and scoped implementation features. Comparative
benefits require their own evaluation; no universal performance advantage is
claimed.

## Get started

### Install

For an editable installation of the published GitHub snapshot:

```bash
git clone https://github.com/yelu61/scLucid.git
cd scLucid
pip install -e ".[analysis,de]"
```

For a published package installation:

```bash
pip install sclucid
```

The Python import is **`import scLucid as scl`** (capital `L`), matching the
source package directory `src/scLucid/`.

Optional extras cover annotation and clustering (`analysis`), differential
expression (`de`), experimental cNMF programs (`programs`, local development), integration,
CNV, velocity, bulk and spatial support. Install only those required by the
chosen workflow; see the [installation guide](docs/user/installation.md).
Uncommitted local work is available only in its local editable checkout, and
published packages may differ from the current development documentation.

The `velocity` extra supports optional RNA-velocity methods. Their possible
role in candidate state-transition analyses combining Q05/Q06/Q09/Q10
is a design direction, not a validated transition workflow. Velocity or
pseudotime alone does not establish lineage, reversibility or resistance.

### Prepare a dataset

Start from an AnnData object with verified count provenance and real sample
metadata. In this example, `sample`, `patient` and `condition` are existing
columns in `adata.obs`; replace them with the corresponding project columns.
The input must retain raw counts in `layers["counts"]`.

```python
import scanpy as sc
import scLucid as scl

adata = sc.read_h5ad("data/cohort_counts.h5ad")
context = scl.ProjectContext(
    dataset_type="tumor_tissue",
    species="human",
    sample_key="sample",
    experimental_unit_key="patient",
    condition_key="condition",
    input_provenance="filtered_counts",
)

# Review the recommendation, reason and required next action.
qc_review = scl.recommend_qc_policy(adata, context=context)
print(qc_review.status, qc_review.reason, qc_review.next_action)
```

After reviewing the recommendation and resolving any blocking issue, explicitly
apply the policy and review the next stage:

```python
qc_result = scl.apply_qc_policy(adata, qc_review.policy)

pp_review = scl.recommend_preprocess_policy(
    qc_result.adata, context, consumer="exploration"
)
print(pp_review.status, pp_review.reason, pp_review.next_action)

# Apply after reviewing this stage's policy and unresolved issues.
pp_result = scl.apply_preprocess_policy(qc_result.adata, pp_review.policy)
```

Declare `paired_key` when genuine pairing exists and `batch_key` only for a
known technical batch. `recommend_*` leaves its input unchanged; `apply_*`
checks the reviewed input fingerprint and returns the output in `result.adata`.
The exploration representation above is preparation for inspection; each
downstream statistical method still needs its appropriate expression input.
See the [review/apply workflow](docs/user/evidence_calibrated_workflow.md) and
[data contracts](docs/user/data_contracts.md).

### Run a research task

Inspect capabilities, validate a declared graph, then run it:

```bash
python -m scLucid.research catalog
python -m scLucid.research plan /path/to/research_spec.json
python -m scLucid.research run /path/to/research_spec.json --store /path/to/project_runs
```

The specification declares `schema_version="research-v0.2"`,
`catalog_version="rq-v2-draft"`, R question, input references, Q tasks, parameters
and review declarations. It does not guess sample roles, biological thresholds
or score definitions. Start with the
[runnable synthetic example](examples/02_key_api/research_workflow.py) and the
[execution reference](docs/api/research.md).

```python
from scLucid.research import export_research_review, read_task_output

effects = read_task_output("project_runs", run_id, "effects", "table")
export_research_review(
    "project_runs", run_id, "review_draft", author="Analyst name",
    findings=findings, figures=figure_recipes,
)
```

Review exports contain draft answers, exact table-row bindings, source tables,
SVG/PDF/PNG figures and a verifiable manifest. They retain missing evidence and
need researcher review. Use `revise_research` for a traceable follow-up run;
exporting a report does not rerun analysis or change previous evidence.
See the [two real-data cases](docs/roadmap/CORE_RESEARCH_CHAINS.md).

The historical [Q1 example](examples/02_key_api/q1_composition_state.py) and
`research-v0.1` runner remain compatibility paths for coupled Q03/Q06 analyses.
Their original identifiers and joint multiplicity families are preserved.
Current Q03-only and Q06-only adapters support separate prespecified families.

## Evidence and development boundaries

scLucid is under active development. A runnable example, an engineering check
and independent scientific validation establish different things. QC and
preprocessing remain **`REVIEW`** under their existing scientific and
real-project usability gates; scoped task execution does not promote the
whole framework to validated status.

- **Associations retain their meaning.** Co-variation does not establish
  functional communication, spatial proximity or causality.
- **Expression retains its limits.** Cell identity alone does not establish
  malignancy; an RNA program or target score does not establish drug response,
  a therapeutic window or clinical utility.
- **Additional evidence is conditional.** Spatial, lineage, protein,
  perturbation and clinical-outcome data extend a task only when available,
  compatible and relevant to the claim.
- **Generalization is evaluated separately.** Human and mouse studies,
  discovery and independent evaluation, and measurement transfer and outcome
  prediction require their own evidence.

Current implementation and evaluation records are maintained in the
[claim–evidence map](docs/CLAIM_EVIDENCE_MAP.md),
[maturity guide](docs/user/qc_preprocess_maturity.md) and
[roadmap](docs/roadmap/index.md).

## Documentation

These links lead to the currently published documentation snapshot. Its
positioning, roadmap and task coverage predate the local development described
above and will be synchronized with the corresponding code.

| Start here | Reference |
| --- | --- |
| Learn the framework | [Documentation home](docs/README.md) · [Positioning and design](docs/SCLUCID_STRATEGIC_IMPLEMENTATION_PLAN.md) |
| Choose a question | [Current R/Q catalog and scope](docs/research_catalog.md) |
| Prepare and inspect data | [Quickstart](docs/user/quickstart.md) · [Project context](docs/user/project_context.md) · [Reviewing results](docs/user/reviewing_results.md) |
| Work through an analysis | [Examples](docs/user/examples.md) · [Notebooks](docs/user/notebooks.md) · [Best practices](docs/user/best_practices.md) |
| Use specific functions | [API reference](docs/api/) · [Data contracts](docs/user/data_contracts.md) |
| Check scope and progress | [Roadmap](docs/roadmap/index.md) · [Documentation policy](docs/CURRENT_IMPLEMENTATION_AND_DOCS_POLICY.md) |

## Contributing

Contributions that improve task usability, evidence quality, reproducibility or
documentation are welcome. See the [contributing guide](docs/CONTRIBUTING.md)
and [issue tracker](https://github.com/yelu61/scLucid/issues).

## Citation and license

Until a formal methods paper is available, cite the repository and report the
package version or commit used for your analysis. A manuscript citation will be
added when available.

scLucid is released under the [MIT License](LICENSE).
