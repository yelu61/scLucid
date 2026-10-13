# scLucid Documentation

scLucid is designed for multi-sample tumor single-cell research in clinical and
mouse-model projects. Its direction is to connect questions about composition,
cell states and ecosystem relationships with explicit comparisons, analytical
decisions and reviewable evidence.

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
