# Phase 4: Tumor Research Tasks and Case Studies

**Updated**: 2026-09-09.
**Role**: Q1 prototype and real application in M0/M1/M3; scheduling lives in
[Roadmap](index.md). This is a work plan, not an implemented task API.
**Specification**: [Q1 and candidate claims](../CLAIM_EVIDENCE_MAP.md).

## Objective

Complete a defined tumor research comparison with linked estimates, figures,
sensitivities and claim limits. Start with Q1: composition change versus
within-population expression/program change during treatment or progression.
The first example determines which existing functions need repair or connection.
A fixed list of three cancers or a malignancy/TME/ecotype figure in every case
is not an acceptance requirement.

## M0: question and dataset audit

Record a primary question and the quantity to estimate before choosing methods.
For each candidate dataset, audit:

- assay, counts/normalization provenance and available pre-filtering data;
- specimen, patient/mouse and technical-replicate mapping;
- actual conditions, time points, treatment, response definition and pairing;
- site/region, batch, missing observations and population coverage;
- annotation/program source, available orthogonal evidence and its resolution;
- discovery/test/reference-model overlap and access/reuse constraints.

Separate discovery, validation and usability roles. Start with one appropriate
cancer/application; select an independent cohort for the intended claim.
Own projects are candidates, not assumed to contain the needed clinical fields.
Use human and mouse data as separate scope checks if both are claimed.

## M1: implement a project-side Q1 example

1. Map supported fields to `ProjectContext`; keep the complete question and
   task-specific metadata mapping in the project-side brief.
2. Run input/design checks and relevant QC/preprocess review. Block invalid
   inputs or non-identifiable contrasts; keep descriptive branches explicit.
3. Verify population identities and version program definitions. Keep uncertain
   identity assignments available for a prespecified sensitivity analysis.
4. Estimate composition with explicit denominators and within-population
   expression/program change with the appropriate representation and unit.
5. For repeated observations, use the actual patient/mouse pairing. Where the
   question is differential change by response, test that contrast directly.
6. Evaluate prespecified alternatives: composition-only effects, patient/site
   dominance, capture/quality differences, program definition and missingness.
7. Produce figures from the same source tables and inclusion rules as inference.
   Record analyst interventions and any project-specific code changes.

Reuse the current proportion, pseudobulk, annotation, scoring and plotting
interfaces. Add only missing behavior demonstrated by the example. The current
research `ReasoningBrief`/`WorkflowReview` handoff is a documentation draft;
public-model expansion follows the existing two-project compatibility gate.

## Output and verification list

| Output | Verification |
| --- | --- |
| Sample eligibility and design table | Specimen/unit/condition/pair mapping, replicate counts and exclusions are explicit |
| Population abundance estimates | Whole-capture and within-lineage denominators are distinguished; missing is not automatically zero |
| Within-population expression/program effects | Appropriate counts/normalized representation; no integrated latent values used as counts; known program definition |
| Effect and uncertainty tables | Contrast, independent unit, interval meaning and multiplicity scope are explicit |
| Patient/mouse plots and effect heatmap | Source rows, pairing, sample coverage and effect scale match inference |
| Sensitivity and evidence review | Relevant QC/identity/design alternatives, unsupported claims and missing validation remain visible |

Meaningful controlled cases include composition-only change, within-population
change, a null contrast, unequal cell depth, patient imbalance, missing pairs,
absent populations and rank-deficient designs. Use simulations for bias and
calibration under declared assumptions; use real independent evidence for
external validity. Original-paper replication is a reproducibility check, not
an automatic gold standard.

## M3: evaluate the task contribution

- Freeze task definitions, endpoints and comparison settings before final testing.
- Compare a documented competent standard/expert workflow with the task workflow;
  share computational backends when measuring the value of orchestration.
- Ablate the relevant design checks or upstream-sensitivity components.
- Measure error, effect bias/coverage/power as appropriate, accepted-result
  coverage, review burden, active analyst time and compute cost.
- Evaluate independent studies/units; report nonreplication and failed cases.
- Use external spatial, genetic, bulk or perturbation data only for claims they
  directly address. Absence of these modalities does not block unrelated outputs.

## Exit criteria and limits

M1 passes only when the chosen example runs reproducibly, relevant behavior
checks pass, source-linked outputs are inspectable and limitations are explicit.
That pass does not establish C1/C2 superiority or full QC/preprocess readiness.
M3 requires independent comparative evidence for the selected paper claims.

Longitudinal association is not automatically treatment causation; a state
observed after therapy is not proven to have been induced. Without a suitable
comparative design, an outcome association is not a treatment-benefit predictor.
No generalization to another species, assay or cancer is asserted without evidence.
