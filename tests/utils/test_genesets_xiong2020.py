"""Provenance and boundary checks for the Xiong 2020 ImmuneCells.Sig entries.

The two gene sets were added from Xiong, Wang & You 2020 (Nat Commun 11:5084,
SRC0221): the 108-gene ImmuneCells.Sig from Supplementary Data 9 and the
40-gene TREM2hi macrophage set from Supplementary Fig. 7a. The 2021 comment
reporting inconsistent cross-dataset prediction is registered as SRC0222.
"""

from scLucid.utils import (
    audit_geneset_resources,
    load_reference_index,
)
from scLucid.utils.manager import load_gene_set_manager
from scLucid.utils.resource_loader import load_json

RESOURCE = "genesets_cancer_signatures.json"
SIG_40 = "Xiong2020_TREM2hi_Macrophage_40"
SIG_108 = "Xiong2020_ImmuneCells_Sig_108"
LEGACY_TREM2 = "TREM2_macrophage_signature"

EXPECTED_40 = [
    "TREM2", "SPP1", "RNASE1", "MT1G", "SEPP1", "FOLR2", "NUPR1", "KLHDC8B",
    "CCL18", "MMP12", "APOC2", "C3", "C1QA", "C1QB", "C1QC", "C2", "MMP14",
    "CD276", "FN1", "MRC1", "CCL13", "LYVE1", "PDCD1LG2", "MMP9", "TGFB2",
    "ARG2", "CYTL1", "CLDN7", "TMEM171", "PRUNE2", "ITGA3", "STC1",
    "LY86-AS1", "TM4SF19", "ALDH1L2", "TRAF3IP2", "MAP2K5", "ZNF219",
    "TSHZ3", "STC2",
]


def _data() -> dict:
    return load_json(RESOURCE)


def _payload() -> dict:
    data = _data()
    return data.get("human", data)


def test_new_entries_have_exact_published_gene_lists():
    payload = _payload()

    genes_40 = payload[SIG_40]["genes"]
    assert len(genes_40) == 40
    assert genes_40 == EXPECTED_40
    assert len(set(genes_40)) == 40

    genes_108 = payload[SIG_108]["genes"]
    assert len(genes_108) == 108
    assert len(set(genes_108)) == 108
    # Characteristic genes named in the main text must be present.
    for gene in ("TREM2", "SPP1", "BIRC5", "RRM2", "SPC24", "UBE2C", "CDCA5"):
        assert gene in genes_108


def test_new_entries_carry_source_and_usage_boundaries():
    payload = _payload()

    meta_40 = payload[SIG_40]["metadata"]
    assert meta_40["source_ids"] == ["SRC0221"]
    assert meta_40["category"] == "Myeloid_Macrophage"
    assert "verification" in meta_40

    meta_108 = payload[SIG_108]["metadata"]
    assert meta_108["source_ids"] == ["SRC0221", "SRC0222"]
    assert meta_108["category"] == "Therapy_Response"
    assert "known_limitations" in meta_108

    for meta in (meta_40, meta_108):
        assert "program_scoring" in meta["use_for"]
        assert "standalone_response_prediction" in meta["not_for"]
        assert "clinical_decision" in meta["not_for"]
        assert "cell_identity_annotation" in meta["not_for"]


def test_new_source_ids_resolve_in_reference_index():
    index = load_reference_index()

    assert "SRC0221" in index
    assert index["SRC0221"]["doi"] == "10.1038/s41467-020-18546-x"
    assert "SRC0222" in index
    assert index["SRC0222"]["doi"] == "10.1038/s41467-021-24303-5"


def test_legacy_trem2_seed_entry_is_unchanged():
    payload = _payload()
    legacy = payload[LEGACY_TREM2]

    assert len(legacy["genes"]) == 12
    assert legacy["metadata"]["review_status"] == "needs_review"
    assert legacy["metadata"]["source_ids"] == ["SRC0001", "SRC0040", "SRC0152"]


def test_categories_and_metadata_counts_are_consistent():
    payload = _payload()

    categories = payload["_categories"]
    assert SIG_40 in categories["Myeloid_Macrophage"]
    assert SIG_108 in categories["Therapy_Response"]
    assert "Xiong2020_ImmuneCellsSig" in payload["_source_collections"]

    n_entries = len([k for k in payload if not k.startswith("_")])
    assert _data()["_metadata"]["total_signatures"] == n_entries


def test_new_entries_load_through_gene_set_manager():
    mgr = load_gene_set_manager(species="human", name="cancer_signatures", kind="geneset")

    assert len(mgr.CELLS[SIG_40].markers) == 40
    assert len(mgr.CELLS[SIG_108].markers) == 108
    assert mgr.CELLS[SIG_108].metadata["source_ids"] == ["SRC0221", "SRC0222"]


def test_geneset_audit_still_passes_without_issues():
    report = audit_geneset_resources(known_source_ids=set(load_reference_index()))

    assert report["issues"] == []
