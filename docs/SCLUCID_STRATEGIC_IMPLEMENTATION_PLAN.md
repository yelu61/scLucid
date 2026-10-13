# scLucid Strategic Implementation Plan

**Updated**: 2026-10-05 (status synchronization; strategy unchanged).
**Status**: current design and development direction; implemented prototypes and scientific validation have distinct status in the claim map.
**Execution order**: [Roadmap](roadmap/index.md).
**Claims and scenarios**: [Claim–Evidence Map](CLAIM_EVIDENCE_MAP.md).

The [initial usable preview](roadmap/index.md#initial-usable-preview) is the next
bounded delivery target. It covers the stepwise foundation and one worked Q1
task, while retaining the full scientific release and manuscript requirements.

## 1. Positioning and intended use

> scLucid supports multi-sample clinical tumor and mouse-model single-cell
> research. It organizes analysis around malignant cell states, microenvironment
> composition, and their changes during disease progression or treatment,
> connecting explicit comparisons, analytical decisions, and reviewable evidence.

The intended benefit is to make recurring research tasks easier to complete,
reproduce, and evaluate across projects. QC, preprocessing, annotation and
statistical safeguards support those tasks. Their value must be connected to
what changes in the resulting biological estimates and conclusions.

Primary users are tumor researchers and analysts working with multiple patients
or animals. The initial scope is scRNA-seq with known assay and count provenance,
biological-unit metadata, and a defined comparison. Human and mouse projects
are separate intended-use strata: success in one does not establish the other.
Cross-species mapping is an additional task, not a default integration step.

The product vision is broader than the first paper. The first paper should
support two or three bounded claims using a coherent research application;
it does not need a superiority benchmark for every function or a mechanism
experiment for every state. No publication venue or outcome is guaranteed.

## 2. Research tasks define the product surface

The current development candidates are:

| Task | Question | Initial priority |
| --- | --- | --- |
| Q1 | Does treatment or progression change cellular composition, within-cell-type programs, or both? | First task prototype |
| Q2 | Which malignant and microenvironment states co-vary across biological samples, and which associations replicate? | Second prototype, reusing Q1 summaries |
| Q3 | Which features differ between tumor, adjacent tissue and healthy reference tissue? | Later task or Q1/Q2 reference design |
| Q4 | Which malignant programs recur across patients and independent studies? | Supporting analysis for Q1/Q2; independent task later |
| Q5 | How do genetic clones, receptor clonotypes or lineage labels relate to expression states? | External evidence when available |
| Q6 | Which program-level findings transfer between a mouse model and human disease? | Separate transport evaluation after within-species validation |

Q1 and Q2 are the provisional starting order, not a commitment to a cancer type
or treatment. Dataset selection follows metadata and evidence audit. If the
available data cannot identify the proposed comparison, record that result and
change the question or dataset explicitly; do not silently substitute pseudotime
for real time, cells for patients, or association for mechanism.

Each task has a versioned specification: question, target quantity, sampling
unit, independent unit, input requirements, contrasts, analytical prerequisites,
alternatives, sensitivity analyses, output tables, figure roles, claim boundary,
and acceptance evidence. The canonical specifications live in the
[claim map](CLAIM_EVIDENCE_MAP.md), not in a new parallel catalog.

## 3. Architecture adjustment: connect existing modules

This is a target design, not a new public API or a directory migration.

```text
Scientific question and study design
  -> task specification (Q1/Q2; scoped inputs, contrasts and evidence needs)
  -> existing ProjectContext / AnalysisPlan and relevant feasibility checks
  -> QC / preprocess / annotation / analysis / tumor components
  -> sample-level composition, state and program summaries
  -> contrasts, uncertainty, sensitivities and external evidence
  -> linked evidence tables, figures and review of the research conclusion
```

Mature external methods remain optional computational backends or evidence
providers. Reports and plots consume the same estimates and sample selections
as the analysis. Study metadata and outcomes stay separate from discovery
features to prevent outcome leakage.

### Responsibilities and reuse

| Responsibility | Existing surface to reuse | Bounded change to investigate |
| --- | --- | --- |
| Scientific intent | Project-side brief; scientific reasoning contract draft | Write Q1/Q2 examples before adding public models |
| Sample design | `ProjectContext`, `AnalysisPlan`, inference metadata propagation | Preserve specimen, patient/mouse, condition, pair and batch roles; add task-specific mappings only if examples require them |
| Reliable execution | QC/preprocess review and apply paths; analysis/annotation/tumor functions | Fix demonstrated task blockers and test changed behavior |
| Research summaries | Proportion, pseudobulk, scoring and tumor evidence | Join results by explicit sample, population, program and contrast identifiers |
| Ecosystem analysis | Existing composition and ecosystem helpers | Distinguish abundance, within-population activity and cross-sample association; test uncertainty and replication |
| Evidence presentation | Existing proportion/DE plots and run reviews | Linked task figures with consistent denominators, units, effects and missing-value semantics |
| External support | Selected CNV, bulk, spatial, receptor and functional results | Preserve source independence, assay scope and limits |

The conceptual research handoff is described in
[Scientific Reasoning Contracts](user/scientific_reasoning_contracts.md).
`decision.py` already has a QC/preprocess `RunEvidence`; the proposed research
handoff must adapt to it without assuming that its stage coverage already
includes analysis or tumor tasks. Avoid a competing class with the same name.

Do not build a general workflow language, ontology platform, new task engine,
or broad wrapper collection to start these prototypes. Use the existing APIs
in project-side examples, then extract only repeated, validated behavior.

### Measurement and figure contract

A task result must retain the biological unit, aggregation rule, population,
denominator, expression representation, program definition/version, contrast,
estimate, interval type, multiplicity scope and missingness reason where
applicable. These are conceptual requirements, not frozen field names.

- Cells, specimens and patients/mice are distinct counts.
- State abundance within a lineage and lineage abundance within captured cells
  answer different questions; capture fractions are not absolute tissue counts.
- A missing population or time point is not automatically a biological zero.
- Program activity and population abundance remain separate measurements.
- Integrated embeddings are not expression matrices for count-based inference.
- Technical and biological uncertainty are reported separately; a spread across
  chosen workflows is not automatically a statistical confidence interval.
- Figure panels share identifiers and inclusion rules with their source tables.
  Paired lines require real pairing; network edges retain their evidence meaning.
- Discovery, tuning and final validation are split by independent units/studies,
  including overlap checks for external reference models and atlas resources.

### Tumor ecosystem scope

Ecosystem analysis organizes composition, cell-intrinsic programs and relationships
between populations at sample or region level. Continuous axes and associations
are valid outputs; a fixed number of ecotypes is not required.

The first comparison is whether composition plus state information adds
reproducible information beyond composition alone. More complex network or
subtype models are justified only by an explicit question and validation.
Co-abundance does not establish a spatial niche; ligand/receptor expression
does not establish functional communication. Spatial or perturbation evidence
is attached only when it exists and addresses the same claim.

## 4. Scope and evidence rules

### Two development tracks with a shared dependency check

1. **Task prototypes**: specify Q1/Q2, audit datasets and execute bounded
   examples with explicit input feasibility and known limitations.
2. **Reliability and validation**: repair the QC, representation, annotation,
   statistics and reporting failures that affect those tasks, while maintaining
   the existing full QC/preprocess validation program.

Task specification and exploratory prototypes need not wait for every QC and
preprocess portfolio head to pass. An invalid input or non-identifiable contrast
still blocks the affected analysis. Verified external preprocessing may be used
with provenance; it does not validate scLucid's QC or preprocessing selectors.

The 2026-09-09 scheduling change replaces the blanket Analysis/Tumor feature
freeze with bounded Q1/Q2 work and necessary fixes. Broad expansion remains
deferred. It does not change the locked acceptance contract, thresholds,
dataset requirements, status semantics, or saved validation outcomes.
QC/preprocess remain `REVIEW` until their existing full gates pass.
A task pilot passing cannot promote the whole module to scientific `CORE`.

### Claims determine validation burden

- Comparative scientific claims require a specified endpoint, realistic baselines,
  held-out evaluation, uncertainty, ablations and failure-boundary analysis.
- Supporting statistics and annotations require correctness and calibration
  appropriate to their use; no novel-superiority claim is required.
- Utility functions require relevant engineering checks. A wrapper used as
  scientific evidence inherits the evidence requirements of that use.
- Simulations can establish calibration or bias under stated assumptions;
  they do not alone establish external tumor performance.
- Literature establishes motivation, published labels may provide a reference,
  and own-project incidents establish relevance. None independently proves
  scLucid's benefit or serves as a universal gold standard.

Existing machine-readable validation records remain authoritative for executed
results. New Q1/Q2 endpoints must be justified on development data, frozen before
independent testing and recorded separately. Any future rebaselining of an
existing gate requires an explicit versioned rationale and retention of the
original results; thresholds are not changed to convert failures to passes.

## 5. Development milestones and exit criteria

The following order supersedes the older sequential P0/P1/P2 schedule.
Phase numbers remain topic identifiers; detailed work lives in existing phase
files, with the schedule maintained only in [Roadmap](roadmap/index.md).

| Milestone | Deliverable | Observable exit criterion |
| --- | --- | --- |
| M0: define and audit | Q1/Q2 specifications, candidate claims, dataset/metadata/truth audit | A primary comparison, feasible data role and explicit stop rule exist for each pilot; unresolved dataset choices are recorded |
| M1: complete Q1 | One end-to-end example using existing modules and source-linked figures | Composition and within-population change are separated; design and relevant behavior checks pass; unsupported branches are identified |
| M2: complete Q2 | Sample-level ecosystem summaries and association/sensitivity example | Association meaning, denominator effects and patient dependence are inspectable; no forced ecotypes or unsupported spatial claims |
| M3: independent evaluation | Frozen endpoints, expert/standard workflow comparisons and ablations | Benefit or lack of benefit is measured on held-out studies; human/mouse scope and uncertainty are reported |
| M4: package supported work | Stable reusable task entrypoints if justified, docs, paper and reproducibility assets | Claimed scope matches passing evidence; known failures and nonpassing full gates remain visible |

Calendar estimates follow the data audit. Larger cell counts, more cancer types,
more figures, or a biological discovery are not substitute completion criteria.
One cancer with independent cohorts can be the first application; pan-cancer
and cross-species claims require their own transport evidence.

## 6. Paper strategy and deferred work

Candidate method contributions are task-level inference correctness, measured
sensitivity of biological conclusions to workflow choices, and reusable analysis
with reduced analyst effort. The claim map specifies the hypotheses and their
falsifiers; none is asserted as achieved.

Organize figures by evidence role: problem and comparison, method, controlled
and external evaluation, real application, replication and practical utility.
Figure numbering follows the validated story. A novel biological finding can
strengthen the work but does not compensate for weak method validation.

Defer new algorithm families, general spatial/multi-omics platforms, blanket
R-to-Python ports, automatic drug-sensitivity claims, broad knowledge-manager
infrastructure and agent interfaces unless a chosen task demonstrates a need.
Keep source-aware program and marker resources needed by Q1/Q2 small and versioned.
Existing compatible workflows remain available; this design is not an API
removal, package reorganization, deployment or publication action.
