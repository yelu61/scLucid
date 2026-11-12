# Marker Resources

scLucid routes marker-dependent workflows through
`scLucid.utils.Manager` and `get_marker_manager()`. Marker curation
lives in resource files rather than analysis code, so annotation, QC,
scoring, doublet heuristics, and tumor interpretation can share the same
evidence base.

## Resource Layout

Core marker registries:

- `marker_registry_human.toml`
- `marker_registry_mouse.toml`

These registries use explicit sections:

- `compartment`: broad compartments such as immune, stromal, epithelial,
  neural
- `lineage`: broad biological lineages
- `subtype`: reusable subtypes
- `state`: lineage-aware cell states
- `artifact`: QC, stress, ribosomal, mitochondrial, hemoglobin, ambient
  RNA signals
- `functional_program`: module-scoring programs, not direct global
  labels

Tissue and tumor resources:

- `marker_tissue_human.toml`: tissue-specific normal parenchymal and
  local subtype markers
- `marker_tumor_human.toml`: epithelial support, malignancy programs,
  tumor type hints, cancer states, and diploid reference anchors

Gene-set resources such as `genesets_cancer_signatures.json` and
`genesets_cancer_hallmarks.json` are intentionally kept separate. They
may overlap TOML resources at the gene level, but they are broad
scoring/enrichment resources rather than concise annotation marker
registries.

## Manager Views

Use views to keep biological evidence layers separate:

- `compartment_annotation`: broad compartments only
- `lineage_annotation`: compartments plus broad lineages
- `subtype_annotation`: subtype and tissue-context annotation
- `state_annotation`: cell states and cancer states
- `artifact_annotation` or `qc_artifact`: QC/artifact signatures
- `program_scoring`: functional programs and gene-set managers
- `tumor_interpretation`: tumor-context evidence and malignancy
  interpretation

Example:

``` python
from scLucid.utils import get_marker_manager

lineage_mgr = get_marker_manager("human", view="lineage_annotation")
subtype_mgr = get_marker_manager("human", tissue="Lung", view="subtype_annotation")
state_mgr = get_marker_manager("human", view="state_annotation")
program_mgr = get_marker_manager("human", view="program_scoring")
tumor_mgr = get_marker_manager(
    "human",
    cancer_type="Lung Cancer",
    view="tumor_interpretation",
)
```

## Curation Contract

Each marker entry should include or inherit metadata such as `kind`,
`granularity`, `compartment`, `lineage`, `scope`, `applies_to`,
`evidence_tier`, `source_type`, `review_status`, and routing flags such
as `use_for_global_annotation`, `use_for_state_annotation`, and
`use_for_malignancy_interpretation`.

For the detailed curation rules and the LLM extraction prompt used for
review articles and pan-cancer atlas papers, see
`docs/marker_resources/CURATION.md`.

## Xiong 2020 signatures

The cancer-signature resource preserves two published human gene lists in their
original order and spelling:

- `Xiong2020_TREM2hi_Macrophage_40`: a macrophage expression program from
  Supplementary Fig. 7a. Prefer comparisons within macrophages; a score is not
  a macrophage abundance estimate or a response probability.
- `Xiong2020_ImmuneCells_Sig_108`: the classifier feature set in Supplementary
  Data 9. An unsigned module score has no established response/resistance
  direction. The original cancerclass **z statistic is a classifier output**,
  not a gene-expression z-score. The resource does not include trained model
  parameters or a decision threshold.

The [original paper](https://doi.org/10.1038/s41467-020-18546-x),
[2021 critique](https://doi.org/10.1038/s41467-021-24303-5), and
[authors' reply](https://doi.org/10.1038/s41467-021-24304-4) are registered as
SRC0221–SRC0223. In the reply, the authors acknowledged using training AUCs in
the original comparison and supplied revised validation analyses. Generic
module scoring does not reproduce that classifier or its validation.

Default loaders preserve the published symbols. For an expression matrix using
modern symbols, explicitly enable the curated `SEPP1` → `SELENOP` mapping
([NCBI Gene 6414](https://www.ncbi.nlm.nih.gov/gene/6414)):

```python
from scLucid.utils import load_gene_set_manager
from scLucid.analysis import score_by_gene_sets

manager = load_gene_set_manager(
    species="human", name="cancer_signatures", resolve_aliases=True,
)
manager = manager.select_cells(["Xiong2020_TREM2hi_Macrophage_40"])
score_by_gene_sets(adata, manager, layer="normalized")
```

Resolution changes only the loaded copy and deduplicates mapped genes. It does
not rename expression features or fall back to historical symbols; leave the
option off if the matrix uses `SEPP1`. If both symbols are present in the matrix,
resolution selects `SELENOP` once. No other aliases are inferred automatically.
Check `per_set_stats` for coverage after scoring.

Pass the Manager directly to preserve source IDs, interpretation limits and
`symbol_resolution` in
`adata.uns['sclucid']['analysis']['scoring']['gene_set_scoring']['gene_set_metadata']`.
Converting it to a plain dictionary first discards this metadata.

Each resource entry records its supplement URL, extraction location, SHA-256
of the locally inspected source file and ordered gene list, and CC BY 4.0
attribution. The source-file hash identifies the inspected copy; remote byte
identity could not be rechecked on 2026-10-13 because publisher downloads failed.
The original 12-gene `TREM2_macrophage_signature` remains a separate resource.
