# scLucid Documentation

scLucid starts from tumor single-cell data and connects biological and clinical
questions to study design, reusable tasks and reviewable patient/animal-level
evidence. Its intended contribution is question translation, evidence design and
the alignment of relevant data sources around one research question.

The [research-entry cards](CLAIM_EVIDENCE_MAP.md#research-entry-cards) add
researcher-facing contexts above Q1–Q9. A design/data eligibility review connects
the two levels: instantiate the research question, identify testable subquestions,
then select the evidence each Q can supply. The relationship is conditional and
many-to-many; task outputs return to the original question for synthesis, rather
than task completion implying a complete answer. See the
[entry/task boundary and mapping](CLAIM_EVIDENCE_MAP.md#entry-to-task-mapping).
R01 patient heterogeneity and R02 treatment-associated states
have detailed documentation cards; R03–R06 are overview entries. These are
documentation-guided choices, not an implemented automatic router or a complete
multimodal workflow. The
[study-design catalog](CLAIM_EVIDENCE_MAP.md#study-design-and-figure-map-2026-11-10)
distinguishes intended task branches from current executable support.
Planned Q7–Q9 make target prioritization, perturbation-response prediction and
clinical-cohort evaluation explicit. Virtual-cell models are candidate Q8
methods; these catalog entries do not add executable capabilities.

Current workflows provide QC/preprocessing review and execution plus analysis
and tumor components. Q1 has an executable project example, a non-tumor
technical control and a completed paired CRC application with full count-input
verification, separate composition/state estimates and sensitivity checks.
The unchanged Q1 entrypoint also has a distinct-project tumor/adjacent-normal
replay, and its paired estimator has assumption-matched null/edge checks. These
do not establish superiority or replicate a treatment result. Q2 has a limited
prototype; independent scientific evaluation remains unfinished.
Scope and completion criteria live
in the [Roadmap](roadmap/index.md) and [Claim–Evidence Map](CLAIM_EVIDENCE_MAP.md).

## Start Here

- [Start From a Tumor Research Question](CLAIM_EVIDENCE_MAP.md#research-entry-cards)
- [Bounded Entry-to-Evidence Plan](roadmap/index.md#research-entry-plan)
- [Installation](user/installation.md)
- [Quickstart](user/quickstart.md)
- [Project Context](user/project_context.md)
- [Reviewing Results](user/reviewing_results.md)
- [Parameter Profiles](user/parameter_profiles.md)
- [Scientific Reasoning Contracts](user/scientific_reasoning_contracts.md)
- [Usage Layers](user/usage_layers.md)
- [Module Features And Stage Plan](user/module_features_and_plan.md)

## Current Documentation Contract

Use these layers in order when documents disagree:

1. Code, tests, and executed notebooks define what is implemented.
2. API pages and maintained workflow guides define the public user-facing
   contract.
3. [Module Features And Stage Plan](user/module_features_and_plan.md) and
   [Current Implementation Policy](CURRENT_IMPLEMENTATION_AND_DOCS_POLICY.md)
   summarize the current module design.
4. `docs/roadmap/` contains phase plans and submission-oriented execution
   goals.
5. `docs/dev/` and `docs/archive/` preserve audit history and provenance.

## Main Workflow Spine

```text
ProjectContext -> analysis plan -> QC -> preprocess -> analysis -> tumor -> unified run review
```

The core layer contract for preprocessing is:

```text
counts -> normalized -> raw -> HVG -> scaled -> PCA -> graph
```

Every mature workflow module should expose reviewer-facing summaries that make
recommendations, applied choices, confidence, review requirements, and
biological risks explicit.

## Vision To Roadmap

The stable user contract remains the current workflow spine above. The roadmap
connects existing modules through two bounded research tasks:

- Q1: composition and within-population changes during treatment or progression
- Q2: malignant-state and microenvironment relationships across biological samples

Both require explicit designs, source-linked figures, sensitivity checks and
claim-specific validation. The existing QC/preprocess release gates remain in
force while bounded task prototypes expose the most relevant implementation gaps.
The [initial usable preview](roadmap/index.md#initial-usable-preview) has a
smaller delivery scope than the full scientific release and manuscript program.

The documentation-only
[Scientific Reasoning Contracts](user/scientific_reasoning_contracts.md)
define the planned `ReasoningBrief -> WorkflowReview -> RunEvidence` handoff
and keep optional expert-perspective skills upstream of the scLucid product.
They do not change the current Python API. The existing QC/preprocess
`RunEvidence` is narrower than the proposed research-wide handoff.
