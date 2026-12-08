# Tools API

The reference section is generated at build time with `mkdocstrings` from the
current Python objects and docstrings. Usage notes below describe the explicit
resource and output contracts of external-method wrappers.

## Maintained namespaces

Bulk and spatial helpers live in `scLucid.tools.bulk` and
`scLucid.tools.spatial`; `scLucid.analysis.bulk` is a compatibility re-export.
External-method adapters and experimental ports retain their method-specific
dependency and evaluation requirements. Their availability does not implement
an entire Q task or validate a cross-modality conclusion. The
[data contract](../user/data_contracts.md) governs shared storage semantics;
the [task cards](../CLAIM_EVIDENCE_MAP.md) define evidence requirements.

## Spatial organization: sections, features and independent units

`tools.spatial.summarize_spatial_organization` operates on prespecified numeric
obs features and one explicit two-dimensional coordinate array. Its Q12
[`spatial_organization` adapter](research.md) provides the same function through
immutable runs, public result readers and review revisions. Each sample/section
must represent one registered coordinate frame; separate local fields need
separate identifiers. Samples map to one independent patient/animal. Output unit
tables count support only, without pooled section P values or patient-level tests.

The graph is binary, symmetric and non-self. Select kNN or a physical radius;
the unused graph setting must be None. Missing values are either rejected or
removed using the induced subgraph, never by rebuilding a more favorable graph.
Isolates remain in the statistic and permutations, and their counts are reported.
Constant, undersized, empty-graph and excessive-missingness rows remain with
NaN statistics/P values and zero actual permutations. BH adjustment covers all
finite section-by-feature tests in that task. Neither the coordinate unit nor
feature provenance declaration proves measurement validity.

The single-section `compute_spatial_autocorr` and `compute_moran_i` APIs accept
a reproducible seed and explicit statistic-tail alternative. Two-sided tests
measure distance from the random-label expectation: `-1/(n-1)` for Moran and
`1` for Geary. `greater`/`less` refer to the statistic itself; positive
autocorrelation corresponds to greater Moran or smaller Geary. The null centers
follow the [PySAL Moran reference](https://pysal.org/esda/stable/user-guide/global_morans_i.html)
and [Geary reference](https://pysal.org/esda/stable/user-guide/geary.html).
Both methods execute the requested random permutations and use
`(extreme + 1)/(B + 1)`, including ties, following the conservative random-draw
correction discussed by [Phipson and Smyth](https://arxiv.org/abs/1603.05766).
This is Monte Carlo inference, not exhaustive permutation enumeration.
Requested and performed counts are reported separately; undefined statistics
cannot become significant P values. Existing weights are used as supplied.
Automatic graph creation uses only owned metadata and the configured spatial
key, leaving the input object unchanged.

`find_spatially_variable_genes` honors its selected spatial key. Only its Moran
method is implemented; `pearsonr` and `prost` now raise `NotImplementedError`
before writing outputs. These checks do not validate SVG biology or supply
multi-section or patient-level inference for the legacy SVG workflow.

## pySCENIC: explicit resources and execution

`run_scenic` runs GRN inference, cisTarget pruning and AUCell scoring. It requires
an available `pyscenic` executable, `loompy`, and compatible local resources. Its
command contract follows the [pySCENIC 0.12.1 CLI source](https://github.com/aertslab/pySCENIC/blob/0.12.1/src/pyscenic/cli/pyscenic.py).
Resource species, genome build, gene identifiers and database-version
compatibility remain the caller's responsibility.

The three resource roles are distinct:

| Argument | Required content | Used by |
| --- | --- | --- |
| `tf_names_file` | One transcription-factor gene identifier per line; at least one must occur in `adata.var_names` | `grn` TF list |
| `motif_annotations` | Tab-separated motif-to-TF annotation table with `#motif_id`, `gene_name`, `motif_similarity_qvalue`, `orthologous_identity` and `description` columns | `ctx --annotations_fname` |
| `ranking_databases` | Explicit nonempty list of cisTarget ranking-database paths | `ctx` positional ranking databases |

`ranking_databases` is a required keyword argument in actual use: omitting it
raises `ValueError`. The wrapper accepts `.feather` and legacy `.db` path suffixes;
the external backend must support the actual database format. A motif `.tbl` or
TF list cannot substitute for a ranking database. All resource files must be
distinct, present and nonempty. The wrapper does not infer ranking databases by
scanning a directory.

`species` accepts `"hgnc"` or `"mgi"`. When explicit overrides are omitted,
`scenic_db_dir` supplies these historical filenames:

- TF list: `allTFs_{species}.txt`
- Motif annotations: `motifs-v10nr_clust-nr.{species}-m0.001-o0.0.tbl`

For an in-memory `adata`, use actual resource paths and a new or empty output
directory:

```python
from pathlib import Path

from scLucid.tools import run_scenic

resources = Path("/path/to/pyscenic_resources")
result = run_scenic(
    adata,
    species="hgnc",
    out_dir="/path/to/new_scenic_run",
    scenic_db_dir=str(resources),
    ranking_databases=[str(resources / "hg38.genes_vs_motifs.rankings.feather")],
    tf_names_file=str(resources / "allTFs_hgnc.txt"),
    motif_annotations=str(resources / "motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl"),
    layer="counts",
    executable="pyscenic",
    n_cpu=8,
    random_state=0,
)
```

The ranking filename above is illustrative; substitute the matching database
you have provisioned. `layer="counts"` requires that layer to exist. Use
`layer=None` to select `adata.X` explicitly. Expression must be finite,
nonnegative and numeric; raw counts are not enforced. Cell and gene identifiers
must be unique and nonempty. The wrapper passes an argument list with
`shell=False`, records the seed for GRN/AUCell, and supplies the expression matrix
to the adjacency-based `ctx` step.

### Output and failure contract

On success, `run_scenic` updates the supplied AnnData and returns the same object:

| AnnData key | Content |
| --- | --- |
| `obsm["SCENIC_AUC"]` | Numeric cells-by-regulons activity matrix, aligned to the original cell order |
| `uns["SCENIC_regulon_names"]` | Column names corresponding to the activity matrix; signed names such as `TF(+)` and `TF(-)` remain distinct |
| `uns["SCENIC_regulons"]` | Parsed cisTarget motif evidence table, including `TF`, `MotifID` and flattened `Enrichment.*` columns; target/context expressions remain strings |
| `uns["sclucid"]["scenic"]` | Parameters, results, execution status, manifest path and `scientific_validation="NOT_EVALUATED"` |

Pass `adata.copy()` when the original object must remain unchanged after success.
The output directory contains:

- `expression.loom`, with `Gene` row attributes and `CellID` column attributes;
- `adj.tsv`, `regulons.csv` and `auc_matrix.csv` from the three CLI stages;
- `grn`, `ctx` and `aucell` stdout/stderr logs;
- `scenic_run.json`, recording exact commands, resource/input hashes, stage
  statuses and generated-output hashes.

The current expression and AUCell filenames replace the historical
`raw_counts.loom` and `auc_matrix.loom` names. Consumers should use the files above
or the attached results. Motif evidence strings are not evaluated as Python code.

A failed stage, missing/empty output, invalid result schema or changed input
resource raises an exception. No new SCENIC result fields are attached to AnnData
until all three stages and output checks complete. After execution state has
been created, failures retain partial files, logs and a `FAILED` manifest for
inspection. Preflight failures can occur before any output directory or manifest
is created. Nonempty output directories are refused to preserve prior evidence.

`run_scenic_batch` and `run_scenic_by_group` accept the same explicit resource,
expression-layer, executable and seed keywords. They return a mapping to result
AnnData objects, with `None` for failed samples/groups; groups below `min_cells`
are skipped. Check each mapping entry before downstream use. Sample IDs and group
labels must form safe, distinct output-directory names.

Current verification covers the CLI argument/resource contract with a mocked
subprocess boundary and real sparse Loom write/read, including stage failures
and invalid outputs. External `pyscenic` calculations have **not** been executed
for this wrapper verification. The returned network/activity candidates do not
establish causal regulation, and a completed execution does not establish
scientific validation or a complete Q-task result.

## Real R trajectory backends

`scLucid.tools.run_monocle3_trajectory` and `run_slingshot_trajectory` invoke the
installed R packages and return native model directories plus named tables and
audits. They require a new/empty `output_dir`, explicit sources and roots,
population/sample/unit declarations, complete method configuration and a seed.
`monocle3_parameters()` and `slingshot_parameters()` return detached starting
configurations for review; they are not accuracy-selected defaults. No package
installation or download is performed. The bundled R bridges are included in
the package distribution.

Monocle3 accepts selected genes and one explicit AnnData expression source
(`layer=None` means X), validates finite nonnegative input, and uses its declared
log-normalized PCA → UMAP → Leiden → principal graph route. Results retain all
cells, graph/embedded/projection edges, root-to-principal-point-to-anchor mappings
and sample/unit coverage. Unreachable graph distances stay NA. The native model
directory includes the R model and supporting indexes needed for restoration.

Slingshot accepts two tables with exact cell IDs: coordinates and metadata with
hard cluster/sample/unit labels. Rows are aligned by identity; numerical aliases
such as `1` and `1.0` cannot identify distinct cells or groups, and textual
representations must match across tables. A declared root region must lie inside
the explicit `start_cluster`; optional `end_clusters` is an explicit list.
Results preserve every cell×lineage pseudotime/weight, all paths and curve points,
MST edges and sample/unit/lineage coverage. Weights are native curve memberships,
not posterior probabilities. Convergence stays unknown because this backend does
not expose a convergence status.

`read_trajectory_run(output_dir)` verifies a completion receipt, all registered
file hashes and the complete file inventory before restoring results. Model
directories can move without changing relative provenance. Every run retains
staged inputs, parameters, R script, source/backend fingerprints, logs and
warnings. Failed runs remain diagnostic-only and cannot be read as complete
results. Staging that changes parameters, output symlinks and special files is
rejected. The [research scheduler](research.md) adds immutable task reuse and
review revisions, including preservation of safe failed workspaces.

Real synthetic execution and native saved-model restoration have been exercised
for both methods. These establish execution/serialization contracts, not elapsed
time, lineage, trajectory existence or patient-level inference. The
`examples/02_key_api/research_trajectory.py` comparison retains
method-specific roots, missingness and all lineages; its shared representation
and synthetic reference do not support a default-method ranking.

## Native trajectory prototype: explicit identities and roots

`scLucid.tools.pyMonocle3` is an independent kNN/MST prototype. It does not call
R Monocle3 and does not implement its principal-graph fitting. A separately
installed R package does not change this execution path.

`new_cell_data_set` uses gene-by-cell matrices. DataFrame axes define identities:
metadata is reordered by those IDs, and missing, extra or duplicate IDs fail.
Array/sparse inputs retain the supplied metadata order and IDs. Constructors,
copies and Scanpy conversions own their data; sparse conversions stay sparse.

`learn_graph` builds a minimum spanning forest inside declared partitions.
`k` counts non-self neighbors and is capped at partition size minus one, with
effective values recorded. Singletons, disconnected components and genuine
zero-distance edges are retained. `prune_graph` now defaults to `False`;
requesting pruning, loop closure or label-guided fitting raises
`NotImplementedError`. These operations were not implemented by the old flags.

`order_cells` now requires `root_cells`. It records the resolved root IDs and
graph reduction; it never chooses a biological starting point automatically.
Unreachable cells have `pseudotime=NaN` and `pseudotime_status="unreachable"`.
Reachable values are path lengths in the chosen embedding, including exact zero
lengths for coincident cells. Graphs record their cell order, so reordered cells
cannot consume an old graph. Root choice and embedding geometry do not establish
elapsed time, observed transitions or lineage.

`graph_test` executes `n_tests` Monte Carlo permutations for each estimable gene,
with explicit `random_state` and `alternative`. It uses binary undirected
connectivity rather than distance as an interaction weight. Every declared gene
remains in the output; constant/nonfinite/non-estimable genes retain missing
statistics or P values, and BH covers finite tests from the declared gene family.
Requested/performed permutation counts are separate. Sparse expression is read
one gene at a time. The `knn` branch requires an explicit `reduction_method`;
the principal-graph branch requires a learned graph. Only `cores=1` is supported.
The null permutes cells globally, including disconnected components and isolates;
it does not supply patient-level inference or validated exchangeability.

These changes alter the old automatic-root, finite-unreachable and nominal
permutation behavior. Regenerate affected exploratory outputs with explicit
choices. These prototype changes do not establish R Monocle3 equivalence or
scientific validation; the real R adapters above use separate implementations.

## Fixed-prior regulator activity

`tools.prepare_regulator_profiles` and `tools.run_regulator_activity` separate
expression preparation from actual decoupler ULM/MLM execution. This Q08 route
estimates **activity on the arithmetic mean log1p expression profile** for each
sample and declared population. It is different from averaging cell-level
activities and from scoring a differential-expression contrast. The prior is
an explicit local signed TF–target table; there is no implicit resource download,
new-edge discovery or causal regulator inference.

```python
profiles = scl.tools.prepare_regulator_profiles(
    adata, samples,
    sample_key="sample", unit_key="patient", groupby="reviewed_state",
    populations=["state_A", "state_B"], layer="log1p", min_cells=20,
    expression_provenance={
        "definition": "Frozen selected normalized expression",
        "normalization": "Recorded upstream library normalization",
        "scale": "log1p", "species": "human", "gene_namespace": "HGNC_symbol",
    },
    population_provenance={
        "definition": "Prespecified reviewed categorical states",
        "method": "manual_review", "version": "v1",
        "source": "Versioned local review table", "origin": "external_fixed",
    },
)
activity = scl.tools.run_regulator_activity(
    profiles["profiles"], profiles["observations"], profiles["genes"],
    profiles["audit"], resource,
    method="ulm", min_targets=5,
    resource_provenance={
        "resource_id": "project_TF_prior", "version": "frozen_snapshot_v1",
        "source": "Local curated signed network with recorded upstream source",
        "species": "human", "gene_namespace": "HGNC_symbol",
    },
)
```

`samples` has exactly `sample_id`, `unit_id`, `status` (`observed`/`missing`).
Repeated specimens keep the same independent unit. A declared missing sample
cannot contain cells; observed samples may be empty. Other or unknown populations
remain in captured-cell totals. Missing samples, empty samples, absent populations
and low-cell profiles retain rows and NA expression/activity. The function does
not normalize, select highly variable genes or fall back to `.raw`/`X`.

The preparation returns four bound ports: a wide `profiles` table, complete
`observations`, the `genes` identity/encoded-column map and `audit`. The audit
binds exact numerical content and source definitions. All measured genes remain
the regression background, including all-zero and non-network genes. Passing
edited or mixed preparation outputs is refused. Encode/decode tables through
the research store or scLucid's exact table writer; a lossy export is not a valid
replacement for a bound numerical input.

`resource` has exactly `source`, `target`, `weight`. Edges must be unique with
finite nonzero signed weights; expression and prior species/identifier
declarations must agree. The activity result has these ports:

| Port | Meaning |
|---|---|
| `table` | Full observation × regulator activity grid, eligibility/reasons and separately named native P fields |
| `sample_table` | One row per sample/population with stable hashed TF score columns for explicit downstream unit-aware comparison |
| `observations` | Complete sample/population roster and coverage |
| `regulators` | Original TF IDs, score-column mapping, prior/measured target coverage and eligibility |
| `resource` | Full supplied signed prior, including edges lacking measured genes |
| `audit` | Estimand, bound inputs, source/dependency identity, method/P definitions and limitations |

Real execution currently audits **decoupler 2.1.6**, available through the optional
`scLucid[regulators]` dependency group. Other installed versions are refused until
their native numerical and P-value contracts are audited. Both methods run with
`raw=False`, `empty=False`, preserving the fixed gene background. Constant
profiles are non-estimable and remain NA. ULM fits each eligible TF separately;
MLM fits all eligible TFs jointly with an intercept. Deficient joint rank or
degrees of freedom fail explicitly, without deleting TFs and retrying.

Numerical resolution is checked separately from biological coverage. A profile
with gene-wise range divided by its maximum absolute value ≤ 64 × float64 epsilon
is unavailable. A stable QR calculation checks native t statistics at
`rtol=1e-6`, `atol=1e-8`; it never replaces the reported native method. A finite
native result outside that tolerance rejects the candidate. Residual variance
unresolved at 64 × epsilon relative to the transformed response produces NA.
For ULM, if any modeled TF has unresolved residual variance, the entire profile
is excluded rather than deleting a TF and changing the BH family. Activity-level
`observations` records these additional model-specific exclusions; the original
preparation and its audit remain unchanged. These numeric rules are recorded in
the audit and are not biological effect-size filters.

In this installed release ULM's second returned matrix contains BH-adjusted
values across fitted TFs **within each profile**, while MLM's contains raw
gene-model P values. They populate `native_padj` and `native_pvalue` respectively;
the unavailable counterpart stays NA. Native precision/underflow limitations
are retained, including zero P values. Neither is a patient-level comparison.
The wide score table can instead feed `analysis.compare_sample_scores` or Q06
`score_comparison` with an explicit unit/contrast/pairing design. Repeated
specimens per unit are not silently averaged or relabeled as independent units.

The [decoupleR paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC9710656/),
[ULM documentation](https://decoupler.scverse.org/en/stable/api/generated/decoupler.mt.ulm.html)
and [MLM documentation](https://decoupler.scverse.org/en/stable/api/generated/decoupler.mt.mlm.html)
support including these methods. The [official pseudobulk example](https://decoupler.scverse.org/en/stable/notebooks/scell/rna_psbk.html)
uses a distinct counts → differential-expression statistics → activity route.
[CollecTRI](https://academic.oup.com/nar/article/51/20/10934/7318114) and the
[single-cell benchmark](https://link.springer.com/article/10.1186/s13059-020-1949-z)
illustrate the importance of priors, target coverage and perturbation truth.
Published adoption/benchmarks do not establish accuracy for a local tumor study.
Same-prior ULM/MLM competition preserves unavailable truth as NA and chooses no
default winner; independent perturbation validation remains required.

## LIANA: per-sample ligand-receptor candidates

`tools.run_liana_sample_interactions` runs one installed LIANA method separately
for each declared sample. `method="cellphonedb"` and `method="connectome"` select
LIANA's implementations; they do not invoke the standalone CellPhoneDB CLI or
R CellChat. The Q13 [`liana_interactions` adapter](research.md) exposes this same
owning function through the research scheduler. No package, database or resource
is downloaded, and no default ligand-receptor resource is selected.

### Explicit inputs and settings

The function accepts an AnnData and two DataFrames:

| Input | Contract |
| --- | --- |
| `adata` | Unique nonempty string cell/gene IDs and complete string `sample_key`, `unit_key` and `groupby` metadata |
| `resource` | Exactly `ligand,receptor`; unique nonempty string pairs |
| `samples` | Exactly `sample_id,unit_id,status`; unique sample IDs, with status `observed` or `missing` |

Every observed sample must match the roster and map to its declared unit.
A `missing` sample cannot contain cells; an `observed` sample with no cells is
retained as `empty_sample`. Multiple specimens or visits from one patient remain
separate samples. Their number never becomes the number of independent patients.
Every observed group must belong to the explicit, unique `populations` list.
`pairs` is a nonempty list of unique `{"source": ..., "target": ...}` declarations
from that universe; self-pairs appear in the requested result only if declared.

Underscores in a resource identifier delimit required complex subunits: `L1_L2`
requires both measured genes `L1` and `L2`. Empty or repeated subunits and the
reserved separator `&` are rejected. The wrapper performs no identifier mapping,
orthology conversion or resource direction correction. Resource provenance must
therefore identify the actual caller-supplied definition.

All keyword parameters are explicit. `layer=None` selects X; a named layer must
exist. There is no raw fallback or normalization. Selected expression must be
finite, nonnegative and real. `expression_provenance` requires exactly
`definition,normalization,scale,species,gene_namespace`, with `scale="log1p"`.
`resource_provenance` requires exactly `resource_id,version,source,species,
gene_namespace`; species and namespace must match the expression declaration.
Each value is a nonempty string. These declarations are recorded, not
independently verified preprocessing or resource quality.

`expr_prop` must be finite in [0, 1], `min_cells` an integer >= 2, and
`random_state` a nonnegative integer. CellPhoneDB requires positive
`n_permutations`; Connectome requires zero because it has no permutation P value.
For example, with matching synthetic genes, labels and sample IDs in `adata`:

```python
import pandas as pd

from scLucid.tools import run_liana_sample_interactions

resource = pd.DataFrame({"ligand": ["L1", "L1_L2"],
                         "receptor": ["R1", "R1_R2"]})
samples = pd.DataFrame({"sample_id": ["s1", "s2"],
                        "unit_id": ["p1", "p2"],
                        "status": ["observed", "missing"]})
result = run_liana_sample_interactions(
    adata, resource, samples,
    method="cellphonedb", sample_key="sample", unit_key="patient",
    groupby="reviewed_cell_type", layer="log1p",
    populations=["A", "B"], pairs=[{"source": "A", "target": "B"}],
    expr_prop=0.1, min_cells=5, n_permutations=1000, random_state=123,
    expression_provenance={
        "definition": "Declared synthetic expression fixture",
        "normalization": "Fixed synthetic log1p-scale values", "scale": "log1p",
        "species": "synthetic", "gene_namespace": "synthetic",
    },
    resource_provenance={
        "resource_id": "synthetic-lr", "version": "1",
        "source": "Prespecified synthetic ligand-receptor fixture",
        "species": "synthetic", "gene_namespace": "synthetic",
    },
)
```

### Six outputs and complete coverage

The function returns six named outputs and leaves all inputs unchanged. Direct
calls do not write result files or attach fields to AnnData; the research
scheduler persists these outputs with its run and task records.

| Output | Content |
| --- | --- |
| `table` | Every declared sample × requested source/target pair × resource row, including unavailable candidates |
| `native` | Every actual backend-returned row with sample/unit/method identifiers; original native statistics are preserved |
| `samples` | Complete roster, original `status`, `execution_status`, reason, cell/background counts, candidate counts and performed permutation count |
| `units` | For each unit and requested candidate, `n_samples_expected`, `n_samples_evaluable` and `n_samples_unavailable`; no pooled score or P value |
| `resource` | Every declared pair, required subunits, missing subunits and global measured-feature coverage |
| `audit` | Caller/native parameters, selected expression source, expression/ID/aligned metadata/resource/roster hashes, installed package versions and LIANA source-tree hash, warnings and claim boundaries |

`table` includes `observation_id,sample_id,unit_id,source,target,ligand,receptor,
method,score,eligible,status,reason`. Its observation ID hashes the exact
sample/source/target/ligand/receptor tuple, without the method, allowing identical
candidate domains to be aligned across methods. Coverage columns include
`n_source,n_target,n_cells_sample,n_eligible_groups,n_background_cells`,
`ligand_min_fraction,receptor_min_fraction` and missing/unexpressed-subunit lists
encoded as JSON strings. The fractions use all required subunits and the actual
backend-visible expression; unavailable fractions remain NA.

For `liana_cellphonedb`, `score=lr_means`, with `cellphone_pvals` retained
separately. For `liana_connectome`, `score=expr_prod`, with the signed
`scaled_weight` retained separately. These specificity fields have different
meanings and must not be mixed or treated as patient-level significance.

Only `status="measured"` has `eligible=True`. All other statuses retain NA
scores: `missing_sample`, `empty_sample`, `insufficient_groups`, `missing_group`,
`insufficient_cells`, `missing_subunit`, `unexpressed_subunit`, `low_expression`
and `backend_not_returned`. Sample-wide missing/empty/insufficient-group reasons
take precedence; pair-level group coverage is checked before resource/expression
coverage. Fewer than two groups meeting `min_cells` gives `insufficient_groups`
for that sample. A genuinely returned group-specific zero at `expr_prop=0` may
be a measured zero; a subunit unexpressed throughout the sample is unavailable.
Unexplained native omissions remain `backend_not_returned`, rather than zero.

### Native behavior and current verification

All groups meeting `min_cells` enter the sample-local native background, even
when only some pairs are requested. The wrapper fixes `groupby_pairs=None` and
joins native results to the requested ledger afterward; consequently `native`
can contain additional pairs, including self-pairs. Restricting the requested
pair list does not change the background. Full measured genes reach native
preprocessing. Only resource pairs with complete, sample-expressed subunits
reach the native resource argument; the complete resource and reasons remain in
the outputs, avoiding a mostly-missing-resource failure or silent row loss.

Native calls fix `use_raw=False`, `spatial_key=None`, `inplace=False`, `n_jobs=1`
and `return_all_lrs=False`. Existing spatial coordinates do not add implicit
weights. LIANA's `by_sample` helper is not used because its installed behavior
can mutate the caller even with `inplace=False`.

The current real-backend checks use LIANA 1.7.1. A synthetic complex oracle
exposed incorrect subunit reduction with its `return_all_lrs=True` branch; the
normal branch produces the expected minimum-subunit magnitude. The
[official usage documentation](https://liana.readthedocs.io/en/stable/tutorials/notebooks/basic_usage.html)
also explains that this option assigns excluded rows worst observed scores.
The scLucid ledger therefore reconstructs coverage without consuming that
branch or treating filled scores as measurements.

Private sparse storage is canonicalized before and after conversion to the
backend's float32 precision. Explicit stored zeros cannot count as expressing
cells. Positive values that would become zero, or values becoming nonfinite,
are rejected; ordinary float32 quantization is recorded and the original input
is preserved. Native permutation diagnostics in installed 1.7.1 use
`exceedances/n_permutations`, without a plus-one correction, and complex
permutations use the subunits selected by observed minimum means. The
[LIANA changelog](https://liana.readthedocs.io/en/stable/changelog.html) documents
later implementation changes; agreement claims for newer versions do not
validate the installed version.

Verification includes actual small computations of both methods, independent
mean/product and seeded label-permutation oracles, complex and sparse-zero
cases, missing rosters/groups/resources, strict identity checks, input
immutability and table/JSON readback. Unexpected backend errors, duplicate or
unknown identities, and invalid numeric returns raise exceptions rather than
publishing partial successful results. This establishes bounded implementation
behavior, not communication accuracy. Scientific status remains
`NOT_EVALUATED`: no patient-level test, multiple-testing correction, signaling,
physical contact or causal effect is inferred.

## CellPhoneDB: isolated legacy CLI runs

`run_cellphonedb` targets the
[CellPhoneDB v3.1.0 CLI protocol](https://github.com/ventolab/CellphoneDB/blob/v3.1.0/README.md),
not the v5 Python API. Required keywords are `database` (an existing local
database file) and `expression_provenance` (the source/normalization declaration).
The wrapper does not download a database or infer normalization. An executable
hash is recorded, while `backend_version` remains `unverified` unless separately
established. Database compatibility and human gene-identifier mapping remain
caller responsibilities.

The default expression source is X. Use `layer="..."` or `use_raw=True` explicitly;
they cannot be combined. The selected source must be finite, real and
nonnegative, with unique cell/gene IDs and complete cell-type labels. `raw` uses
its own gene domain. `identifier_type` selects `ensembl`, `gene_name` or
`hgnc_symbol` through the legacy `--counts-data` argument. None of these checks
establishes a biologically appropriate expression scale.

Every invocation creates a new `cpdb-run-*` child under `out_dir`, containing
minimal `counts.h5ad`, `meta.txt`, exact argv, stdout/stderr and `run.json`.
No previous run's tables are read. The required new `means.txt`, `pvalues.txt`,
`significant_means.txt` and `deconvoluted.txt` must pass metadata, interaction-ID,
cell-type-pair and numeric checks before results are attached. Their schemas are
checked against the
[legacy producer](https://github.com/ventolab/CellphoneDB/blob/v3.1.0/cellphonedb/src/core/methods/cpdb_statistical_analysis_complex_method.py).
Header-complete empty outputs are valid no-candidate results; missing files are
failures. Run records retain source/resource/input/output hashes. Input or
executable changes during execution reject success.

Success updates `uns["sclucid"]["cellphonedb"]` with `results`, `params` and `audit`.
`copy=True` returns a separate AnnData; otherwise the supplied object is updated.
Failures preserve existing AnnData results and old run directories. Execution
failures retain diagnostic files. Validation can fail before a run is created;
staging failures may leave a partial directory. `params.out_dir` is the actual
new run directory; `params.requested_out_dir` is its parent.

Batch sample IDs are checked for exact length, uniqueness and safe paths before
any run. Batch/group results are dictionary-compatible with a `.statuses`
mapping. Failed or undersized groups remain `None`; missing split labels use the
`None` key with an explicit reason. `summarize_cellphonedb` returns long pair-level
`candidates`, `top_interactions`, `counts` and `params`, preserving metadata and
raw P values. With `save_dir=None` it writes nothing; explicit exports use a new
summary directory. Positive backend-selected means are candidate rankings,
not independent-patient contrasts or validated signaling.

Current tests exercise real H5AD staging/readback, mocked output boundaries and
a local executable fixture. They do **not** execute the actual CellPhoneDB
backend. This legacy CLI route remains `NOT_EVALUATED` scientifically and has no
Q13 adapter. The separately implemented
[LIANA route](#liana-per-sample-ligand-receptor-candidates) above supplies the new
Q13 adapter; its execution does not validate this legacy wrapper's backend.

## Reference

::: scLucid.tools
    options:
      show_submodules: false
