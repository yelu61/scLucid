"""Provenance and boundary checks for the Xiong 2020 ImmuneCells.Sig entries.

The two gene sets were added from Xiong, Wang & You 2020 (Nat Commun 11:5084,
SRC0221): the 108-gene ImmuneCells.Sig from Supplementary Data 9 and the
40-gene TREM2hi macrophage set from Supplementary Fig. 7a. The 2021 comment
reporting inconsistent cross-dataset prediction is registered as SRC0222.
"""

import hashlib
from pathlib import Path

import pytest

from scLucid.utils import (
    audit_geneset_resources,
    load_reference_index,
)
from scLucid.utils.manager import load_gene_set_manager, load_gene_sets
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
    # Independently extracted from the source workbook, not from the resource.
    fixture = Path(__file__).parents[1] / "fixtures/genesets/xiong2020_immunecells_sig_108.txt"
    assert genes_108 == fixture.read_text().splitlines()


def test_new_entries_carry_source_and_usage_boundaries():
    payload = _payload()

    meta_40 = payload[SIG_40]["metadata"]
    assert meta_40["source_ids"] == ["SRC0221"]
    assert meta_40["category"] == "Myeloid_Macrophage"
    assert "verification" in meta_40

    meta_108 = payload[SIG_108]["metadata"]
    assert meta_108["source_ids"] == ["SRC0221", "SRC0222", "SRC0223"]
    assert meta_108["category"] == "Therapy_Response"
    assert "known_limitations" in meta_108

    assert "program_scoring" in meta_40["use_for"]
    assert meta_108["evidence_role"] == "classifier_feature_set"
    assert "program_scoring" not in meta_108["use_for"]
    assert "unidirectional_resistance_score" in meta_108["not_for"]
    assert meta_108["use_for_state_annotation"] is False
    for meta in (meta_40, meta_108):
        assert "standalone_response_prediction" in meta["not_for"]
        assert "clinical_decision" in meta["not_for"]
        assert "cell_identity_annotation" in meta["not_for"]


def test_new_source_ids_resolve_in_reference_index():
    index = load_reference_index()

    assert "SRC0221" in index
    assert index["SRC0221"]["doi"] == "10.1038/s41467-020-18546-x"
    assert "SRC0222" in index
    assert index["SRC0222"]["doi"] == "10.1038/s41467-021-24303-5"
    assert index["SRC0223"]["doi"] == "10.1038/s41467-021-24304-4"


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
    assert mgr.CELLS[SIG_108].metadata["source_ids"] == ["SRC0221", "SRC0222", "SRC0223"]


def test_geneset_audit_still_passes_without_issues():
    report = audit_geneset_resources(known_source_ids=set(load_reference_index()))

    assert report["issues"] == []


def test_source_provenance_and_published_list_hashes():
    for name in (SIG_40, SIG_108):
        entry = _payload()[name]
        meta = entry["metadata"]
        provenance = meta["provenance"]
        content = ("\n".join(entry["genes"]) + "\n").encode()
        assert hashlib.sha256(content).hexdigest() == provenance["published_genes_sha256"]
        assert len(provenance["source_file_sha256"]) == 64
        assert provenance["source_url"].endswith(provenance["source_file"])
        assert meta["license"]["identifier"] == "CC-BY-4.0"
        assert "10.1038/s41467-020-18546-x" in meta["license"]["attribution"]


def test_alias_resolution_is_explicit_and_keeps_published_lists():
    original = load_gene_set_manager(name="cancer_signatures")
    resolved = load_gene_set_manager(name="cancer_signatures", resolve_aliases=True)
    assert original.CELLS[SIG_40].markers == EXPECTED_40
    assert "symbol_resolution" not in original.CELLS[SIG_40].metadata
    cell = resolved.CELLS[SIG_40]
    assert cell.markers == ["SELENOP" if g == "SEPP1" else g for g in EXPECTED_40]
    assert cell.metadata["symbol_resolution"]["original_genes"] == EXPECTED_40
    assert cell.metadata["symbol_resolution"]["applied_aliases"] == {"SEPP1": "SELENOP"}
    assert cell.metadata["symbol_resolution"]["resolved_genes"] == cell.markers
    assert resolved.CELLS[SIG_108].markers == original.CELLS[SIG_108].markers
    assert load_gene_sets(name="cancer_signatures")[SIG_40] == EXPECTED_40


@pytest.mark.parametrize("case_sensitive", [True, False])
def test_alias_and_canonical_symbol_are_not_counted_twice(monkeypatch, case_sensitive):
    import scLucid.utils.manager as manager

    monkeypatch.setattr(manager, "_load_gene_set_payload", lambda **kwargs: (
        {"toy": ["SEPP1", "SELENOP", "TREM2"]},
        {"toy": {"symbol_aliases": {"SEPP1": "SELENOP"}}},
    ))
    mgr = manager.load_gene_set_manager(resolve_aliases=True, case_sensitive=case_sensitive)
    cell = mgr.CELLS["toy"]
    assert cell.markers == ["SELENOP", "TREM2"]
    assert cell.metadata["symbol_resolution"]["original_genes"] == ["SEPP1", "SELENOP", "TREM2"]
