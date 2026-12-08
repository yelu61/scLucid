# Tumor API

## Malignancy candidate evidence and review

`run_malignancy_interpretation` updates cell-level candidate evidence in AnnData
and returns a group-level **review DataFrame**. The tumor workflow retains the
AnnData and records the review separately. Both stay heuristic with
`scientific_validation=NOT_EVALUATED`; more evidence sources do not establish
validation. All candidate calls, including `non_malignant`, require review.

Expression selection is explicit: `layer=None, use_raw=False` selects X;
a requested `layer` or `raw` must exist and contain finite, nonnegative log1p
expression. CNV generation has a separate `cnv_layer` selector for counts.
Existing scores are consumed only when explicitly selected with `cnv_score_key`
or `precomputed_signature_key`. `malignancy_score_key` names a generated signature
output and no longer implicitly selects a pre-existing score. Disabling generation
does not authorize discovery of old `cnv_score`, `malignancy` or generated fields.

Annotation and tumor-marker evidence are required sources. Explicitly requested
CNV/signature sources join the fixed weighted combination. If a requested source
is missing for a cell, its combined score remains NaN and its call is unresolved;
weights are not redistributed across whatever evidence happens to be present.
Unmeasured marker resources and missing signature families remain unavailable.
Annotation alone cannot produce a malignant/suspect call. Scores and confidence
are uncalibrated heuristics, and the compatibility `tumor_purity_estimate` is only
a candidate-cell fraction, not measured tissue purity.

The result namespace retains `malignancy_interpretation_evidence` (per-cell
source scores and completeness), `malignancy_interpretation_sources` (source
availability and reasons), and the group review table/summary. Incomplete or
unresolved evidence sets `purity_assessment_status=insufficient_evidence`; a
zero candidate fraction then does not trigger a low-purity interpretation.

Both `TumorAnalysisConfig` and the deprecated standard-analysis route expose
`malignancy_expression_layer`, `malignancy_use_raw`, `malignancy_cnv_layer`,
`malignancy_precomputed_signature_key`, `malignancy_cnv_score_key`,
`malignancy_reference_labels` and `run_malignancy_score`.
These selectors are independent of annotation-step expression configuration.
Apply a complete explicit manual decision table through `apply_malignancy_review`
or the research `malignancy_review` adapter; generating evidence does not apply
that review.

## Full-workflow expression handoff

The complete `run_tumor_analysis` workflow deep-copies caller configuration before
resolving defaults. When a source was not explicitly selected, annotation,
marker discovery and malignancy expression use this preprocessing run's log1p
`raw`, retaining genes outside the HVG set. `TumorAnalysisConfig.cnv_layer`
selects the separate CNV step's counts; its unspecified default follows the
preprocessing layer contract. Explicit `None` and `False` remain explicit
choices, including after recommendations. Missing or invalid sources fail;
the workflow does not search other layers after failure.

Automatic interpretation reuse accepts only the successful CNV step's score
from the current run. Failed producers cannot supply stale obs scores, and an
explicit `malignancy_cnv_score_key=None` disables this automatic selection.
The execution trace records resolved expression sources and CNV producer
provenance. Legacy signature scoring receives an isolated metadata view of
the selected log-expression matrix, preserving scaled X. All resulting
malignancy calls still need review and remain `NOT_EVALUATED` scientifically.

TME compartment proportions persist as a scalar mapping in
`uns["tme_proportions"]` (or the selected output prefix), so the complete result
can be saved and reloaded as H5AD. The direct `TMEProfiler.proportions_` and
infiltration/content accessors retain their pandas Series API. Unknown/unmapped
labels and the annotation-derived composition claim are retained.

## Measured clone/state relations

`summarize_clone_states` consumes fixed measured clone assignments and reviewed
categorical states; `compare_clone_states` compares explicitly named samples from
one independent unit. Both are directly callable and have separate Q10 adapters
in the [research scheduler](research.md#measured-clonestate-summaries-and-comparisons-q10).
They use observation metadata only and leave input objects unchanged.

```python
from scLucid.tumor import summarize_clone_states, compare_clone_states

summary = summarize_clone_states(
    adata, samples, clone_inventory,
    sample_key="sample_id", unit_key="patient_id",
    clone_key="clone", clone_status_key="clone_status", clone_evidence_key="clone_evidence",
    state_key="state", state_status_key="state_status", state_evidence_key="state_evidence",
    states=["A", "B", "C"], min_clone_cells=5, min_joint_cells=10,
    clone_provenance={
        "definition": "Supplied barcode clone catalogue v1", "method": "barcode assignment",
        "version": "1", "source": "Study barcode manifest", "evidence_type": "lineage_barcode",
        "namespace": "unit_local", "cross_sample_identity": "Fixed barcode-to-clone mapping within patient",
    },
    state_provenance={
        "definition": "Reviewed state catalogue v1", "method": "manual review",
        "version": "1", "source": "Study state review", "origin": "external_fixed",
    },
)
comparison = compare_clone_states(
    summary["table"], summary["samples"], summary["audit"],
    contrasts=[{"contrast_id": "paired_specimens", "sample_from": "s1", "sample_to": "s2"}],
    contrast_provenance={
        "definition": "Prespecified within-patient comparison", "source": "Study design",
        "rationale": "Describe sampled clone/state differences",
    },
)
```

The example identifiers and source declarations must match the supplied study;
they do not establish that the labels are biologically correct. The eight metadata
selectors must be distinct. Both status columns explicitly use `accepted` or
`uncertain`, and both evidence columns require nonempty text. Accepted labels
must belong to the declared inventory/universe; uncertain labels are preserved
but do not enter the accepted-label counts. There is no implicit acceptance or
conversion of an unknown label into a biological clone/state.

`samples` has exactly `sample_id,unit_id,visit_id,status`; `status` is `observed`
or `missing`. Sample IDs are unique and every cell maps to its roster unit.
`clone_inventory` has exactly `unit_id,clone_id`, with at least one declared
clone per roster unit. Clone names are unit-local; `cross_sample_identity` records
how one unit's labels are matched across specimens. The permitted source types
are `dna_genotype`, `mitochondrial_variant`, `lineage_barcode` and `vdj_clonotype`.
RNA-CNV proxy labels are not accepted by this measured-clone interface.
State origin is `external_fixed`, `frozen_discovery` or `same_data_derived`.
Neither source declaration nor accepted label status is independent validation.

The summary returns six outputs:

| Output | Preserved information |
| --- | --- |
| `table` | Complete sample × unit-local clone × state counts, assigned-clone fractions, conditional state probabilities and separate abundance/state eligibility |
| `samples` | Full roster, total/accepted/joint/uncertain counts and coverage status; original design status is `sample_status` |
| `association` | One sample-local Cramer's V or explicit non-estimability per declared sample |
| `cells` | Original selected labels, statuses, evidence and inclusion decisions by cell ID |
| `clones` | Complete declared unit-local clone inventory |
| `audit` | Parameters, source definitions, selected metadata/roster/inventory identities, output content bindings and numerical implementation |

`assigned_clone_fraction` divides accepted cells of that clone by **all captured
cells**. `clone_fraction_among_assigned` separately divides by accepted clone calls.
`state_given_clone` divides clone×state joint calls by jointly accepted cells in
that clone, requiring explicit `min_clone_cells`; unknown states stay visible in
counts. Missing samples have NA counts. Empty observed samples have zero counts
and NA proportions. An unobserved clone in a sample with accepted clone calls has
assigned abundance zero and conditional state distribution NA. No accepted clone
calls gives NA abundance, rather than interpreting all-unknown labels as absence.

The association uses [SciPy's Cramer's V implementation](https://docs.scipy.org/doc/scipy-1.16.2/reference/generated/scipy.stats.contingency.association.html)
with `correction=False`. It requires `min_joint_cells` and at least two positive
clone rows and state columns. Zero margins are removed only for this calculation;
the full original table remains intact. Cramer's V is a descriptive, sample-local
association statistic, sensitive to sampling and label granularity. No cell-level
chi-square P value or independent-patient effect is returned.

Comparison requires matching content-bound summary tables and audit. Each
contrast explicitly supplies `contrast_id,sample_from,sample_to`; endpoints must
be distinct samples of the same unit. Visit labels never supply implicit ordering
or authorize pooling. The outputs `table,clones,contrasts,audit` preserve all
declared comparisons, original endpoint measurements and their coverage.
Conditional-state differences and [Jensen–Shannon distance](https://docs.scipy.org/doc/scipy-1.16.2/reference/generated/scipy.spatial.distance.jensenshannon.html)
use the complete fixed state universe, with base-2 logarithms. The distance is
the square root of divergence. Both endpoint distributions must be evaluable;
an unavailable distribution is never replaced by zeros, a uniform vector or a
renormalized intersection. Assigned-abundance differences have separate eligibility.
No pseudocount, cross-patient clone matching, significance test, selection flag,
ancestry or causal state transition is inferred.

## Clone-distance trees and longitudinal frequency coverage

`build_phylogenetic_tree` and `PhylogenyBuilder.build_phylogenetic_tree` build
descriptive NJ or UPGMA trees from supplied clone means. NJ active-matrix indexing
and UPGMA retained-cluster distances are corrected. The public wrapper exposes
`use_variants`, `variant_key` and `distance_metric`; requesting a missing variant
matrix fails instead of falling back to expression. Without variants, the
explicit source is X. Clone IDs must belong to one coherent namespace.
The tree audit records its source and a display root, not a measured ancestor.
Expression/variant similarity alone does not establish lineage or progression.

`detect_clonal_sweep` now requires `experimental_unit_col`. It returns a long
unit × that unit's observed clone × declared time table. Clone names are local
to each unit, so different patients' `clone_1` labels are not pooled.
`time_order` fixes the complete visit schedule; only finite numeric times may
default to the sorted observed union. Entirely unobserved planned visits must be
declared explicitly. Missing unit visits retain missing counts/frequency; a clone
absent from an observed visit has a real zero. Missing clone labels fail rather
than being silently removed from the denominator.

The descriptive sweep rule is evaluated only for complete schedules with at
least two visits: initial frequency below 0.2, and final frequency above both
the chosen threshold and the initial frequency. Otherwise `is_sweep` remains
missing. Zero baseline has no finite fold change and receives no pseudocount.
These are relative sampled-cell frequencies, not absolute expansion, selection
or causal treatment effects. The result attributes retain the denominator,
schedule, rule and `scientific_validation="NOT_EVALUATED"`; preserve them separately
when exporting plain tables. This changes the former pooled summary schema.

## Descriptive ligand–receptor expression support

`InteractionAnalyzer.analyze_interactions` and `find_dominant_interactions`
retain a stable empty table when no requested ligand/receptor pair is measured.
Attributes record requested/measured pairs and missing genes. An explicitly
empty resource stays empty. Invalid methods, incomplete labels, duplicate IDs
or nonfinite/negative X fail before replacing previous analyzer results.

These functions pool cells by sender/receiver labels. Their score can be positive
even when expression is supported in different patients. Results explicitly
record `aggregation="pooled_cell_groups"` and
`independent_unit_support="not_assessed"`; they provide no patient support test,
physical-contact evidence or signaling inference. This scoped repair does not
validate every legacy immune-interaction heuristic or implement Q13 scheduling.

## Malignant-cell transcriptional ITH

```python
from scLucid.tumor import calculate_malignant_ith_scores

ith = calculate_malignant_ith_scores(
    adata,
    sample_key="sample_id",
    malignant_key="malignancy_status",
    malignant_labels=["malignant"],
    use_rep="X_pca",
    n_pcs=30,
    min_cells=30,
)
```

This read-only function measures mean malignant-cell distance to each specimen's
centroid in an existing representation. For the Ma-style interpretation, supply
consistently constructed PC scores; an `obsm` key alone does not establish
normalization, feature selection, or cross-sample comparability. No PCA is fitted
or silently truncated. `sample_key` identifies specimens, not necessarily
independent patients.

**Method correction (method version 2):** the default `outlier_method="ma2019"`
excludes a cell only if **all first three PCs** exceed their respective two-sided
mean ± `outlier_sd` SD intervals; it requires `n_pcs >= 3`. The earlier radial
distance-SD rule remains available explicitly as `outlier_method="distance_sd"`
and must not be described as the Ma rule. `outlier_method="none"` provides an
untrimmed sensitivity analysis. Existing default-call results may change.

The implementation uses sample SD (`ddof=1`), one exclusion pass, and the centroid
of all finite malignant cells **before** trimming, without centroid refitting.
These are recorded implementation conventions; author-code parity is unverified.
The centroid definition and all-three-PC rule are from
[Ma et al., Cancer Cell 2019](https://doi.org/10.1016/j.ccell.2019.08.007).
[Wu et al., Nature Communications 2021](https://doi.org/10.1038/s41467-021-22801-0)
uses correlation-distribution IQR, not this algorithm. Ge 2023's supplementary
algorithm has not been verified and is not listed as an implementation reference.

The table includes trimmed and untrimmed scores, missing-label/non-finite/outlier
counts, and retained cell counts. `min_cells` is checked after non-finite and
outlier exclusion. Insufficient samples remain as `non_estimable: ...` rows with
NaN `ith_score`; `n_used` counts retained cells even if insufficient. Samples with
zero selected malignant cells also remain; cells without sample labels are counted
globally in `ith.attrs`. An input with no observed sample identifiers returns an
empty table with the same columns. Missing annotations are not normal-cell calls.

Parameters, excluded cell identifiers, method version, reference, and claim limits
are in `ith.attrs`; preserve these separately on CSV export. Cells are never
deleted from `adata`. Compare PC counts, trimming, sampling depth, and malignant
selection before drawing sample-level conclusions. This descriptive score has no
validated universal high/low cutoff and is not a genetic diversity, prognostic,
or treatment-response classifier. Synthetic tests establish numerical behavior,
not real-cohort biological validity.

## Single-specimen NMF/cNMF programs (experimental N1)

The explicit namespace is `scLucid.tumor.programs`; these helpers are not yet
promoted to the stable top-level tumor workflow. Install `scLucid[programs]` for
the pinned author backend `cnmf==1.7.1`. Ordinary NMF needs only the existing
scikit-learn dependency. Missing/wrong cNMF versions error; there is no fallback.

```python
from scLucid.tumor.programs import run_malignant_programs, load_program_run

result = run_malignant_programs(
    adata,
    sample_key="sample_id", sample_id="T01",
    patient_key="patient_id", malignant_key="malignancy_status",
    malignant_labels=["malignant"],
    species="human", assay="scRNA-seq",
    genes=discovery_genes,  # explicit ordered genes chosen without test/outcome leakage
    ranks=[2, 3, 4], selected_rank=3,
    selection_note="Reviewed malignant calls, review version 1",
    counts_provenance="Source manifest/checksum and counts preprocessing description",
    rank_selection_reason="Prespecified exploratory rank; assess saved diagnostics",
    layer="counts", method="cnmf", n_restarts=100,
    output_dir="program_runs/T01",
)
usage = result["usage"]
spectra = result["spectra"]
restored = load_program_run("program_runs/T01")
```

Only the declared specimen is fitted. It must map to one complete patient ID;
sample, patient and malignancy keys are separate. Non-boolean annotations need
explicit labels, while nullable booleans use `True`. Missing labels and zero
libraries are counted and excluded. Low retained-cell coverage preserves
`non_estimable` eligibility/diagnostic rows, NaN metrics and empty model tables.
Cells missing sample IDs are counted in the manifest. The input AnnData is not
modified. Counts validation establishes numeric semantics, not source authenticity.

Provide a full measured-gene count layer and an explicit discovery-gene list.
Zero-count genes are audited; by default constant discovery genes, missing genes
and cells without any discovery-gene counts fail explicitly. Both backends fit counts
divided by each discovery gene's sample SD (`ddof=1`), without centering or a
hidden library-size/log transformation. The caller owns gene selection; no
automatic HVG/rank selection or PCA/integration fallback occurs. The bundled
real-data acceptance uses author TPM/Fano HVGs from the selected specimen only.

For fixed-gene resampling, explicitly set `zero_variance_policy="keep_unexpressed"`
to retain **measured all-zero** discovery columns. Their observed
`feature_scaling.count_sd_ddof1` stays 0, `scaling_divisor` is 1, and status is
`unexpressed_retained`. All fitted weights for these columns must be exactly zero.
Variable genes use their observed sample SD as the divisor. Constant **positive**
columns still error, and ranks must be smaller than the number of variable genes.
No columns are deleted, no cells redrawn and no pseudocounts added. The default
`"error"` remains unchanged; the policy is part of run identity. A hashed
`variance_audit.json` records zero/constant genes even when fitting fails.
The author cNMF sparse normalized matrix is checked against the recorded divisors.
Zero TPM weights/association coefficients provide no positive gene evidence.

Frozen N1 projection uses the saved effective divisors; legacy positive-SD models
remain readable. N4 references still use relative count-space weights and unit
scaling. A retained zero column is not an unmeasured gene: default full coverage
still rejects a target missing that gene, even if its basis weights are zero.
If a target expresses it, no frozen weight is learned from that expression;
unexplained counts contribute to reconstruction residuals.

The returned `spectra` is an L1-normalized scaled-count basis and `usage` is its
paired exposure: their product reconstructs the scaled-count discovery matrix.
`usage_fraction` is a separate row-normalized, compositional quantity. The
cNMF adapter explicitly sets `refit_usage=False`, `build_ref=False` in the author
pipeline to retain that pairing. `spectra_tpm` and possibly signed `gene_scores`
are separate author refits/associations; do not multiply the former by raw usage
to claim a reconstruction in TPM units. Ordinary NMF returns empty tables for
these two unsupported outputs. It is a one-fit baseline, not restart consensus.

`diagnostics` covers every requested rank: completed restarts, filtered components,
post-filter component silhouette, squared reconstruction error and convergence
warnings. The manifest separately counts convergence warnings across the whole
cNMF factorization grid. `review` is not a biological pass. The selected rank's
tables are returned; all ranks' backend artifacts are saved. The silhouette is
computed after density filtering, unlike the author's unfiltered rank-selection
plot. No rank is selected automatically by optimizing this diagnostic.

`programs`, `cell_audit`, `gene_audit`, `feature_scaling` and the manifest retain
sample/patient IDs, inclusion reasons, measured genes, scaling, backend versions,
source/config/input hashes and units. Program IDs are scoped to a run/rank, not
matched across patients. `recurrence_status='not_assessed'` is deliberate.
These tables also feed the separate N2/N3 helpers below. The single-specimen
path and its local/private programs remain available independently.

Use a new output directory or explicitly call the same function with
`resume=True`. Changed inputs/settings/code/backend reject the old run. Complete
runs are loaded after artifact-hash checks; interrupted attempts are retained
and restarted in a fresh subdirectory. This is whole-attempt retry, not reuse of
unchecked partial restarts. Concurrent writers are rejected. A hard process
kill can leave a `.lock`: inspect the old writer before removing it. Runs are
single-worker and cap the restart×rank component count before the backend's
quadratic distance calculations; large-cohort memory scalability is unvalidated.

The reproducible engineering pilot is
`validation/tumor/validate_malignant_programs.py`. Acceptance and limitations are recorded
in the [N0/N1 work plan](../roadmap/PHASE_4_TUMOR_INTERPRETATION_CASE_STUDIES.md#n0n1-execution-record-2026-10-14).
Programs are overlapping expression activities, not exclusive types, clones,
validated malignancy calls, recurrent meta-programs or clinical predictors.

::: scLucid.tumor.programs
    options:
      members:
        - run_malignant_programs
        - load_program_run

## Joint discovery and frozen projection (experimental N2)

```python
from scLucid.tumor.programs_joint import (
    run_joint_malignant_programs, project_malignant_programs,
)

joint = run_joint_malignant_programs(
    adata,
    sample_key="sample_id", patient_key="patient_id",
    malignant_key="malignancy_status", malignant_labels=["malignant"],
    discovery_patients=["P01", "P02"], cells_per_patient=250,
    genes=discovery_genes,  # choose using discovery patients only
    species="human", assay="scRNA-seq", layer="counts",
    selection_note="Reviewed malignant calls, review version 1",
    counts_provenance="Source manifest/checksum and counts preprocessing description",
    ranks=[2, 3, 4], selected_rank=3,
    rank_selection_reason="Prespecified exploratory rank; inspect diagnostics",
    method="cnmf", n_restarts=100, random_state=42,
    output_dir="program_runs/joint",
)

projected = project_malignant_programs(
    new_adata, model_dir="program_runs/joint/fit",
    sample_key="sample_id", patient_key="patient_id",
    malignant_key="malignancy_status", malignant_labels=["malignant"],
    species="human", assay="scRNA-seq", layer="counts",
    output_dir="program_runs/new_patient_projection",
)
```

Both backends reuse the N1 engine. Balanced discovery samples without replacement
from each eligible patient, with budget `min(cells_per_patient, smallest eligible
patient count)`. Regions are pooled within a patient; patients are the balancing
unit. Sorted cell IDs and a recorded seed make sampling independent of row order.
`balanced=False` fits all eligible discovery cells as a declared comparator.
At least two eligible discovery patients are required; otherwise `fit=None` and
saved `non_estimable` eligibility rows explain why. Selected malignant cells must
have complete specimen/patient IDs; one specimen cannot map to multiple patients.

Held-out patients do not enter fitting, SD estimation or sampling-budget selection.
The caller must select the supplied genes without held-out/outcome leakage.
The result retains `sampling`, `eligibility`, embedded `fit`, `projection` and
`patient_dominance`. All selected cells, including held-out cells, are projected;
original patient/specimen identities remain in the audit. Patient mean usage,
within-patient SD and dominance are descriptive. A joint factor does not count
as independent evidence of cross-patient recurrence.

Projection reads a hash-verified N1 or joint model and freezes its gene SD and
spectra, estimating only nonnegative usages. Species/assay must agree. Default
gene and spectrum coverage are both 1. Explicitly relaxing these thresholds
uses the measured intersection, reports retained coverage and never fills
missing genes with zeros; partial-coverage exposures are not automatically
comparable with full-coverage exposures. Zero-library/zero-feature cells retain
NaN usages and reasons. Per-cell relative reconstruction residuals are saved;
optional `max_relative_error` flags out-of-scope cells while retaining fitted
values and excluding them from patient summaries. There is no universal residual
cutoff. Too few projected cells produce `non_estimable` summaries; convergence
warnings produce `review` summaries.

N2 orchestration and projection require new output directories. They save
`analysis.json`, source/settings/parent hashes and JSON tables. The embedded
`fit/` can be read with `load_program_run`; N2 does not resume partial stages.
`sampling_random_state` optionally separates cell sampling from the NMF/cNMF
`random_state`; omission preserves the historical coupling. The zero-variance
policy is forwarded to N1. Fit/projection exceptions now save a `failed` joint
record with sampling tables, error and the child manifest hash. Earlier failure
directories remain immutable; new runs use new paths.

::: scLucid.tumor.programs_joint
    options:
      members:
        - run_joint_malignant_programs
        - project_malignant_programs

## Cross-patient meta-program candidates (experimental N3)

```python
from scLucid.tumor.meta_programs import derive_meta_programs

meta = derive_meta_programs(
    ["program_runs/T01", "program_runs/T02", "program_runs/T01_region2"],
    output_dir="program_runs/meta",
    similarity_threshold=0.85, within_patient_similarity=0.95,
    min_patients=2, min_gene_coverage=0.8, min_spectrum_coverage=0.8,
    min_shared_genes=10, top_n=50,
)
```

Inputs are verified **local** models with harmonized global patient and gene IDs
and matching species/assay. Joint fits are rejected as independent local evidence.
Only the selected rank of each input run is used; supply separate local runs for
rank sensitivity. Duplicate copies of a run count once. Fits requiring convergence
review are rejected unless `allow_review=True` is explicitly supplied.

For both backends, matching converts spectra to relative count-scale weights by
undoing each model's gene SD and L1-normalizing. This is not the author's TPM
refit. Cosine matching uses only the common measured gene intersection after
gene-count and retained-weight coverage checks. Complete linkage first deduplicates
similar local programs within patient and chooses a medoid, then clusters patient
representatives. Exact duplicate vectors do not increase medoid weighting; ties
resolve by program ID. Consensus averages representatives within patient and
then weights patients equally. Support counts unique patients, never regions,
ranks or restarts. Top-gene Jaccard is a diagnostic, not a significance test.

Outputs preserve `membership`, `candidates`, `consensus_weights`, `gene_support`,
`similarity` and full `local_weights`. Status distinguishes `recurrent_candidate`,
`patient_private`, `insufficient_patient_support` and
`unassigned_insufficient_gene_coverage`. Private means private in these inputs;
no supported recurrent candidate is a valid result. The default maximum is
1,000 input programs for quadratic comparisons; large-cohort scalability remains
unvalidated. Thresholds are declared analysis choices, not universal cutoffs.
This is a scLucid adaptation, not exact Gavish algorithm reproduction.

The real-data pilot and sensitivities are reproducible with
`validation/tumor/validate_joint_meta_programs.py`. The
[N2/N3 execution record](../roadmap/PHASE_4_TUMOR_INTERPRETATION_CASE_STUDIES.md#n2n3-execution-record-2026-10-14)
separates engineering acceptance from biological recurrence/transfer claims.
N4 annotation and Q1/Q2 handoff are described below. N5 adds bounded distinct-project
reuse; independent biological evaluation remains open. These helpers are not stable
top-level API exports.

::: scLucid.tumor.meta_programs
    options:
      members:
        - derive_meta_programs

## Functional annotation and sample-feature handoff (experimental N4)

Freeze one complete dictionary before annotating or projecting across specimens.
The source may be a local N1 directory, the **joint N2 root** (not its `fit/`
subdirectory), or an N3 directory. The reference retains source patient/specimen
IDs, local-to-meta membership, private/unassigned statuses and full local weights.
Hash-checked reference copies can be projected without access to their original
training files. Creating a reference from N3 verifies its local parent files.

```python
from scLucid.tumor.program_annotation import (
    freeze_program_reference, load_program_reference, annotate_programs,
)
from scLucid.tumor.program_features import build_program_sample_features
from scLucid.tumor.programs_joint import project_malignant_programs

reference = freeze_program_reference(
    "program_runs/meta", output_dir="program_runs/reference",
    definition_note="Frozen discovery dictionary; no outcome selection",
)
annotation = annotate_programs(
    "program_runs/reference",
    gene_sets=curated_gene_sets,  # explicit dict: term -> unique gene IDs
    background=list(reference["spectra"].columns),
    resource_name="Reviewed functional modules", resource_version="v1",
    resource_species="human", top_n=50, min_set_size=3,
    term_categories={"G2M": "cell_cycle"},  # keys must exist in curated_gene_sets
    output_dir="program_runs/annotation",
)
projection = project_malignant_programs(
    adata, model_dir="program_runs/reference", output_dir="program_runs/projected",
    sample_key="sample_id", patient_key="patient_id",
    malignant_key="malignancy_status", malignant_labels=["malignant"],
    species="human", assay="scRNA-seq", layer="counts",
)
handoff = build_program_sample_features(
    "program_runs/projected", reference_dir="program_runs/reference",
    annotation_dir="program_runs/annotation", output_dir="program_runs/features",
    sample_metadata=specimen_metadata,  # sample_id, patient_id; genuine condition for Q1
    min_cells=20, min_valid_fraction=0.8,
    # Optional: prespecified usage cutoff, not an inferred cell type.
    active_threshold=0.2,
)
```

**Frozen representation.** Undo training gene SD, then L1-normalize each basis
row. N4 projection uses these count-space weights with unit gene scaling. Its
raw usages and row-normalized fractions differ from original N1 scaled-count
usage, author TPM refits and gene-set scores. The entire dictionary defines a
fraction: dropping or adding competing factors creates a new definition.
Private factors can be projected without changing their original `patient_private`
status; fitted activity in another patient does not establish recurrence.
Coverage-unassigned source programs remain in the catalogue and original weights
but cannot be projected. A dictionary with no projectable spectra cannot be
projected; annotation still preserves its non-estimable rows.

**Annotation.** The background must explicitly equal the complete reference gene
universe. Resource terms are intersected with it before size filtering. ORA uses
positive top-weight genes, with deterministic gene-ID tie handling, and the
[hypergeometric upper tail](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.hypergeom.html).
[BH adjustment](https://www.statsmodels.org/stable/generated/statsmodels.stats.multitest.multipletests.html)
covers all estimable program × term tests in the call, including zero-overlap
tests. Unmeasured/size-filtered terms retain NaN p/q and reasons. Resource genes,
version/content hash, measured coverage, query ranks, overlaps and all tests are
saved. These are conditional discovery-gene annotations; no differential-expression
p-values or fold changes are manufactured. Ranked GSEA is not implemented here.

`reference_terms` and `annotation_status` remain separate from optional
`analyst_labels` (program ID → text), which require `analyst_note`. No significant
reference match means `unannotated`; no testable resource means `non_estimable`.
Supported categories are `function`, `cell_cycle`, `stress`, `lineage`,
`cnv_associated` and `technical`. Categories tag supplied evidence; they do not
infer CNV causation or remove factors automatically. Built-in resources can be
loaded through the existing gene-set manager or GMT reader; supply their actual
version/species. Annotation does not silently invoke gene-set scoring. For
separate expression scores use the existing `run_module_scoring_workflow` and
retain that method's own expression, control-gene and missingness provenance.

**Sample features.** `features` is the complete specimen × catalogue table;
`sample_table` is a wide mean-usage table, with one row per specimen.
`feature_definitions`, `source_membership` and `cell_audit` preserve origins,
annotation, original statuses and projection exclusions. All observed specimens
remain, including those with no selected malignant cells. Optional
`sample_metadata` has unique `sample_id`, `patient_id` and additional metadata
columns; it may also declare specimens absent from the cell object. Metadata
must agree with the projection and is never used for factor or gene selection.

Means and optional fractions **strictly above** `active_threshold` use valid
projected malignant cells. The table records input/selected/valid/excluded cell
counts, missing-label counts, gene/basis/valid-cell coverage, within-specimen SD,
units and denominator. Within-specimen SD is cell heterogeneity, not a patient-level
confidence interval. Too few valid cells, inadequate valid fraction or unprojectable
programs produce `non_estimable`; convergence warnings/source-review fits produce
`review`. Both retain NaN features. There is no zero-imputation or automatic
patient pooling. Active-cell fraction is a thresholded activity estimand, not
malignant abundance or a program-defined cell type.

`definition_id` binds the frozen dictionary. `feature_definition` additionally
binds the projection/summary rules, coverage, threshold, units and source hashes.
Partial-gene and full-gene projections therefore cannot silently share a feature
definition. Annotation changes do not change expression features. JSON table
artifacts preserve missingness and string IDs; when reading CSVs, use
`keep_default_na=False, na_values=[""]` to avoid treating literal IDs such as `NA`
as missing. Retain definition/status columns and the source manifest on export.

The Q1/Q2 receiving APIs are reused directly:

```python
from scLucid.analysis.scoring import compare_sample_scores
from scLucid.tumor import analyze_ecosystem_covariation

settings = handoff["manifest"]["settings"]
table = handoff["sample_table"]  # supply genuine condition metadata for Q1
q1 = compare_sample_scores(
    table, score_keys=settings["feature_cols"], sample_col="sample_id",
    condition_col="condition", contrasts=[("control", "treated")],
    experimental_unit_col="patient_id",
)
q2 = analyze_ecosystem_covariation(
    table, unit_col="patient_id", feature_cols=settings["feature_cols"],
    feature_definition=settings["feature_definition"],
    feature_scale="program_usage_fraction",
)
```

Q1 still requires explicit patient units and actual pairing when applicable;
Q2 still requires one row per independent patient. Neither pools repeated
regions/time points automatically. Do not stack features from different frozen
dictionaries, or mix mean usage, gene-set scores and abundance under one scale.
Fraction correlations can reflect compositional closure; they are not functional
cooperation. Use the preserved status/NaN values and specify a defensible design
before inference. Clinical prediction and independent validation remain N5 work.

`validation/tumor/validate_program_handoff.py` runs the development pilot and supports
`--replay-of` for fresh-process comparison. See the
[N4 execution record](../roadmap/PHASE_4_TUMOR_INTERPRETATION_CASE_STUDIES.md#n4-execution-record-2026-10-14).

## Cross-project reuse and validation boundaries (experimental N5)

`validation/tumor/validate_program_project_reuse.py` exercises the existing single-specimen
and joint paths on Lee CRC, with ordinary NMF and author cNMF 1.7.1. It does not
introduce a second fitting implementation or promote experimental helpers into
the stable namespace. The
[N5 execution record](../roadmap/PHASE_4_TUMOR_INTERPRETATION_CASE_STUDIES.md#n5-execution-record-2026-10-14)
owns the dataset audit, bounded design, observed failures and acceptance evidence.

Before reusing these APIs across studies:

- Audit the raw-count source, gene identifiers, specimen-to-patient mapping and
  selection evidence. Lee's tumor epithelial CMS1–4 labels are **candidates**;
  the pilot's `engineering_selection` field does not certify malignancy. Original
  labels and `malignancy_review_status` remain in the cell-provenance table.
- Qualify original cell, specimen and patient IDs by study. Numeric row indices
  from separate objects can collide and incorrectly mark projected cells as
  training cells. IDs are part of the frozen source identity.
- Select features and fit gene scaling/bases using discovery patients only.
  A new project may run its own single/joint discovery analysis; projecting an
  existing dictionary instead preserves its genes, weights, scaling and source
  statuses. Never compare program columns from independent fits as if they share
  the same feature definition.
- Keep full gene coverage as the projection default. The PDAC-to-CRC check measures
  496/500 reference genes. An explicit `min_gene_coverage=0.99` and
  `min_spectrum_coverage=0.95` permit only the measured intersection; there is no
  missing-gene zero imputation, alias guessing or refitting. The partial-subspace
  feature definition differs from the original full-coverage definition.
- Carry private/not-assessed status through annotation and sample features.
  Successful projection onto another patient does not upgrade a private program
  to a recurrent program. Low-cell and unselected specimens remain non-estimable
  rows with NaN values; repeated normal/tumor specimens are still one patient for
  experimental-unit accounting.

The offline runner requires `GSE132465_cell_annotation.txt.gz`,
`official_matrix_first32_genes.tsv.gz` and `official_matrix_probe.json` under
`--audit-dir`. The probe contains the official header and first 32 gene rows;
its retrieval record includes the URL, scope, HTTP status and content length.
`input_audit.json` records hashes and verified coverage. With the `programs`
optional dependencies:

```bash
python validation/tumor/validate_program_project_reuse.py \
  --output validation_outputs/my_crc_reuse
python validation/tumor/validate_program_project_reuse.py \
  --output validation_outputs/my_crc_replay \
  --replay-of validation_outputs/my_crc_reuse
```

Replay recomputes the input audit/discovery selection, checks source/config/backend
identity through N1 resume, and repeats meta matching, annotation, fixed-basis
projection and handoff. It compares every saved table at 1e-10 tolerance, ignoring
dtype/axis-name serialization differences while preserving IDs, order and values.
Failed sensitivity fits remain explicit failure records. This is engineering
replay, not a claim of independent biological or clinical validation.

### Fixed-gene sampling and stability assessment

`validation/tumor/validate_program_stability.py` keeps the original N5 500-gene panel and
patient split, explicitly enables `keep_unexpressed`, and separates sampling
from optimizer seeds. It runs local fits, patient-balanced budgets of 100/250/350,
same-total pooled sampling (500 cells) and the all-discovery-cells comparator.
The pooled comparator preserves the original selection labels and records its
patient allocation; it does not redraw until balanced or until genes appear.
Each new dictionary is frozen before projection onto the same held-out patients.

`validation/tumor/summarize_program_stability.py` adds all unordered within-design pairs
and exact marginal gene-dropout probabilities conditional on the discovery
population. These complement similarity to the original baseline: disagreement
with a balanced baseline and lack of within-design repeatability are different
questions. The fixed panel was originally selected on balanced development data;
this comparison does not evaluate every possible feature-selection strategy.

Both scripts preserve complete gene sets and failed/planned comparisons. Outputs
include count-space cosine with one-to-one matching, positive top-50-gene Jaccard,
matching collisions/margins, held-out usage correlations and patient-mean shifts.
The prespecified cosine ≥0.85/Jaccard ≥0.5 flag is a **descriptive basis criterion**,
not a general stability certificate. High basis similarity can coexist with
unstable compositional usages. Seed pairs are dependent perturbations, not new
patients or independent confidence-interval observations.

```bash
python validation/tumor/validate_program_stability.py --output validation_outputs/stability_run
python validation/tumor/validate_program_stability.py --output validation_outputs/stability_replay \
  --replay-of validation_outputs/stability_run
python validation/tumor/summarize_program_stability.py --run validation_outputs/stability_run \
  --output validation_outputs/stability_pairs
```

The [N5 stability extension](../roadmap/PHASE_4_TUMOR_INTERPRETATION_CASE_STUDIES.md#n5-stability-extension-2026-10-14)
records the 94 configurations, sampling/optimizer comparisons, legacy projection
equivalence and remaining scientific limits. There is no automatic choice of a
new gene panel, patient budget, preferred backend or clinical program.

::: scLucid.tumor.program_annotation
    options:
      members:
        - freeze_program_reference
        - load_program_reference
        - annotate_programs

::: scLucid.tumor.program_features
    options:
      members:
        - build_program_sample_features

## Therapy-expression evidence: corrected legacy contracts

The legacy therapy/resistance/target names describe exploratory expression
evidence, not perturbation response, clinical treatment benefit or validated
patient stratification. The December 2026 contract repair preserves this scope:

- Resistance/signature means use measured genes in explicit `X`, retain requested,
  measured and missing gene coverage, and return NA when none are measured. A
  partial gene mean is not a calibrated score. Dense and CSR inputs follow the
  same arithmetic; finite nonnegative expression and unique IDs are required.
- Target discovery retains every declared target. Missing genes, absent comparison
  groups and zero nonmalignant reference means have explicit NA/status rows.
  They no longer create a zero reference or artificially large specificity.
  The legacy `fold_change` column is a ratio of input-scale means, and
  `priority_score` is an unvalidated expression-ranking heuristic, not an effect
  size, dependency or therapeutic index. `groupby` is explicitly unsupported
  rather than silently ignored; define and select groups before the call.
- `ResponsePredictor.stratify_patients` recomputes signature scores for the supplied
  cells. It returns a **cell-level** descriptive quantile category under this
  legacy name; missing/tied evidence retains NA. It does not construct patient
  groups or reuse predictions from another input object. Missing one side of a
  required signed therapy signature still raises an explicit error.
- ML `fit` output is labeled in-sample training diagnostics; it is not a held-out
  therapy prediction. Hybrid fitting is not implemented and raises
  `NotImplementedError`, avoiding overwriting signature outputs with an unrelated
  classifier. `find_drug_combinations` likewise raises `NotImplementedError`:
  the former single-drug target-overlap list did not implement the requested
  number of drugs, combination response or synergy.
- `compare_resistance_between_groups` now defaults to descriptive means,
  differences, cell/support counts and status. It returns no `statistic` or
  `pvalue` from pooled cells. Legacy `t-test`/`mann-whitney` arguments issue a
  deprecation warning and return this descriptive table. Independent-unit
  inference requires a separately specified sample/unit design.

These are deliberate compatibility corrections to misleading missingness,
ignored parameters and unsupported inference. Empty candidate/comparison outputs
retain a defined schema. Static drug–target and biomarker lookups remain resource
declarations, not evidence of drug activity. The record under
`validation_outputs/work/therapy_contract_20261202/` contains the reproducible
arithmetic/NA and H5AD roundtrip checks. No applicable Q16 perturbation model,
weights or independent response validation are supplied by these repairs.

## Generated API

The reference below is generated at build time with `mkdocstrings` from the
current Python objects and docstrings.

::: scLucid.tumor
    options:
      show_submodules: false
