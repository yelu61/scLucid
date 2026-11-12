from __future__ import annotations

import hashlib
import json
import shutil
from pathlib import Path

import numpy as np
import pytest
from anndata import AnnData, read_h5ad
from scipy import sparse

import scLucid as scl
from scLucid.utils.evidence_bundle import EvidenceBundleError


def _count_adata(*, n_cells: int = 60, n_genes: int = 120) -> AnnData:
    rng = np.random.default_rng(11)
    adata = AnnData(rng.poisson(1.2, size=(n_cells, n_genes)).astype(np.int32))
    adata.obs_names = [f"cell_{idx}" for idx in range(n_cells)]
    adata.var_names = [f"MT-G{idx}" if idx < 5 else f"G{idx}" for idx in range(n_genes)]
    adata.obs["sample"] = ["S1"] * (n_cells // 2) + ["S2"] * (n_cells - n_cells // 2)
    return adata


def _qc_result():
    adata = _count_adata()
    card = scl.recommend_qc_policy(
        adata,
        scl.ProjectContext(
            sample_key="sample",
            is_multi_sample=True,
            input_provenance="filtered_counts",
        ),
    )
    assert card.status != "BLOCKED"
    return card, scl.apply_qc_policy(adata, card.policy)


def _refresh_manifest(bundle_dir: Path) -> None:
    manifest_path = bundle_dir / "manifest.json"
    manifest = json.loads(manifest_path.read_text())
    for record in manifest["files"].values():
        record["sha256"] = hashlib.sha256(
            (bundle_dir / record["path"]).read_bytes()
        ).hexdigest()
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    complete_path = bundle_dir / "_COMPLETE.json"
    complete = json.loads(complete_path.read_text())
    complete["manifest_sha256"] = hashlib.sha256(manifest_path.read_bytes()).hexdigest()
    complete_path.write_text(json.dumps(complete, indent=2) + "\n")


def test_qc_bundle_and_h5ad_strict_roundtrip(tmp_path):
    card, evidence = _qc_result()
    h5ad_path = tmp_path / "result.h5ad"

    delivery = scl.save_run_evidence_h5ad(evidence, h5ad_path, card=card)

    assert delivery["status"] == "COMPLETE"
    assert hashlib.sha256(h5ad_path.read_bytes()).hexdigest() == delivery["h5ad_sha256"]
    assert Path(delivery["completion_record"]).is_file()
    verified = scl.verify_h5ad_run_evidence(h5ad_path)
    assert verified["status"] == "COMPLETE"

    loaded = scl.load_run_evidence_bundle(tmp_path / "qc_evidence")
    assert isinstance(loaded, scl.RunEvidence)
    assert isinstance(loaded.policy, scl.QCPolicy)
    assert isinstance(loaded.decision_card, scl.DecisionCard)
    assert loaded.adata is None
    assert loaded.policy.remove_obs_names == evidence.policy.remove_obs_names
    assert loaded.policy.review_obs_names == evidence.policy.review_obs_names
    assert loaded.policy.candidate_policies == evidence.policy.candidate_policies
    assert loaded.decision_card.comparison == card.comparison
    assert loaded.result == evidence.result

    roundtrip = read_h5ad(h5ad_path)
    link = roundtrip.uns["sclucid"]["qc"]["evidence_bundle"]
    assert not Path(link["path"]).is_absolute()
    assert link["manifest_sha256"] == delivery["bundle"]["manifest_sha256"]
    assert roundtrip.uns["sclucid"]["qc"]["policy_run_evidence"]["run_id"] == evidence.run_id


@pytest.mark.parametrize("sparse_counts", [False, True])
def test_counts_only_qc_output_survives_evidence_roundtrip(tmp_path, sparse_counts):
    adata = _count_adata()
    counts = adata.X.copy()
    adata.layers["counts"] = sparse.csr_matrix(counts) if sparse_counts else counts.copy()
    adata.X = None
    card = scl.recommend_qc_policy(
        adata,
        scl.ProjectContext(
            sample_key="sample",
            is_multi_sample=True,
            input_provenance="filtered_counts",
        ),
    )
    assert card.status != "BLOCKED"

    evidence = scl.apply_qc_policy(adata, card.policy)
    output_fingerprint = evidence.result["output_fingerprint"]
    assert output_fingerprint["matrices"]["X"] == {"present": False, "sha256": ""}
    assert output_fingerprint["matrix_source"] == "layers[counts]"
    h5ad_path = tmp_path / "counts_only.h5ad"
    delivery = scl.save_run_evidence_h5ad(evidence, h5ad_path, card=card)
    assert scl.verify_h5ad_run_evidence(h5ad_path)["status"] == "COMPLETE"
    loaded = scl.load_run_evidence_bundle(delivery["bundle"]["bundle_dir"])
    assert isinstance(loaded.policy, scl.QCPolicy)
    assert loaded.result["output_fingerprint"] == output_fingerprint

    roundtrip = read_h5ad(h5ad_path)
    assert adata.X is None and roundtrip.X is None
    kept = adata.obs_names.get_indexer(roundtrip.obs_names)
    actual_counts = roundtrip.layers["counts"]
    np.testing.assert_array_equal(
        actual_counts.toarray() if sparse.issparse(actual_counts) else actual_counts,
        counts[kept],
    )
    assert sparse.issparse(actual_counts) == sparse_counts
    assert roundtrip.raw is None


def test_bundle_rejects_unknown_fields_and_inconsistent_policy(tmp_path):
    card, evidence = _qc_result()
    bundle_dir = tmp_path / "qc_evidence"
    scl.export_run_evidence_bundle(evidence, bundle_dir, card=card)
    policy_path = bundle_dir / "policy.json"
    policy = json.loads(policy_path.read_text())
    policy["silently_ignored_field"] = "not allowed"
    policy_path.write_text(json.dumps(policy))
    _refresh_manifest(bundle_dir)

    with pytest.raises(EvidenceBundleError, match="unexpected|Unexpected"):
        scl.load_run_evidence_bundle(bundle_dir)

    policy = json.loads(policy_path.read_text())
    del policy["silently_ignored_field"]
    policy["policy_id"] = "inconsistent-policy"
    policy_path.write_text(json.dumps(policy))
    _refresh_manifest(bundle_dir)
    with pytest.raises(EvidenceBundleError, match="policy|Policy"):
        scl.load_run_evidence_bundle(bundle_dir)


def test_incomplete_and_tampered_bundles_fail_but_h5ad_matrix_remains_readable(tmp_path):
    card, evidence = _qc_result()
    h5ad_path = tmp_path / "result.h5ad"
    scl.save_run_evidence_h5ad(evidence, h5ad_path, card=card)
    policy_path = tmp_path / "qc_evidence" / "policy.json"
    policy_path.write_text(policy_path.read_text() + "\n")

    with pytest.raises(EvidenceBundleError, match="hash|Hash|SHA"):
        scl.verify_run_evidence_bundle(tmp_path / "qc_evidence")
    report = scl.verify_h5ad_run_evidence(h5ad_path)
    assert report["status"] == "INCOMPLETE"
    assert read_h5ad(h5ad_path).shape == evidence.adata.shape

    (tmp_path / "qc_evidence" / "_COMPLETE.json").unlink()
    with pytest.raises(EvidenceBundleError, match="complete|COMPLETE"):
        scl.verify_run_evidence_bundle(tmp_path / "qc_evidence")


def test_joint_move_preserves_links_but_h5ad_only_move_does_not(tmp_path):
    card, evidence = _qc_result()
    original = tmp_path / "original"
    h5ad_path = original / "result.h5ad"
    scl.save_run_evidence_h5ad(evidence, h5ad_path, card=card)

    moved = tmp_path / "moved"
    shutil.move(original, moved)
    assert scl.verify_h5ad_run_evidence(moved / "result.h5ad")["status"] == "COMPLETE"

    isolated = tmp_path / "isolated"
    isolated.mkdir()
    shutil.move(moved / "result.h5ad", isolated / "result.h5ad")
    report = scl.verify_h5ad_run_evidence(isolated / "result.h5ad")
    assert report["status"] == "INCOMPLETE"
    assert read_h5ad(isolated / "result.h5ad").shape == evidence.adata.shape


def test_final_preprocess_delivery_verifies_linked_qc_evidence_after_move(tmp_path):
    qc_card, qc_evidence = _qc_result()
    qc_h5ad = tmp_path / "qc.h5ad"
    qc_delivery = scl.save_run_evidence_h5ad(qc_evidence, qc_h5ad, card=qc_card)
    pp_card = scl.recommend_preprocess_policy(
        qc_evidence.adata,
        qc_card.policy.context,
        consumer="exploration",
    )
    assert pp_card.status != "BLOCKED"
    pp_evidence = scl.apply_preprocess_policy(qc_evidence.adata, pp_card.policy)
    final_h5ad = tmp_path / "final.h5ad"

    delivery = scl.save_run_evidence_h5ad(
        pp_evidence,
        final_h5ad,
        card=pp_card,
        upstream={"qc": qc_delivery["bundle"]},
    )

    report = scl.verify_h5ad_run_evidence(final_h5ad)
    assert report["status"] == "COMPLETE", report
    assert report["upstream"]["qc"]["status"] == "COMPLETE"
    manifest = json.loads((tmp_path / "preprocess_evidence" / "manifest.json").read_text())
    assert manifest["upstream"]["qc"]["stage"] == "qc"
    assert not Path(manifest["upstream"]["qc"]["bundle"]).is_absolute()
    assert delivery["bundle"]["manifest_sha256"]

    moved = tmp_path / "joint_move"
    shutil.move(tmp_path / "qc_evidence", moved / "qc_evidence")
    shutil.move(tmp_path / "preprocess_evidence", moved / "preprocess_evidence")
    shutil.move(final_h5ad, moved / "final.h5ad")
    shutil.move(Path(delivery["completion_record"]), moved / "final.h5ad.evidence.json")
    assert scl.verify_h5ad_run_evidence(moved / "final.h5ad")["status"] == "COMPLETE"

    pp_evidence.adata.uns["sclucid"]["qc"]["decision_card"] = qc_card.to_dict()
    pp_evidence.adata.uns["sclucid"]["qc"]["policy"] = qc_evidence.policy.to_dict()
    compact = scl.compact_sclucid_uns(
        pp_evidence.adata,
        modules=["qc"],
        h5ad_path=moved / "final.h5ad",
    )
    assert compact["verification"]["qc"]["status"] == "COMPLETE"
    assert compact["preserved_unverified"] == []


def test_unsupported_values_are_not_silently_stringified(tmp_path):
    card, evidence = _qc_result()
    evidence.result["unsupported"] = object()

    with pytest.raises(TypeError, match="Unsupported"):
        scl.export_run_evidence_bundle(evidence, tmp_path / "broken", card=card)
    assert not (tmp_path / "broken" / "_COMPLETE.json").exists()


def test_compact_removes_full_evidence_only_after_linked_export_verification(tmp_path):
    card, evidence = _qc_result()
    h5ad_path = tmp_path / "result.h5ad"
    scl.save_run_evidence_h5ad(evidence, h5ad_path, card=card)
    namespace = evidence.adata.uns["sclucid"]["qc"]
    namespace["decision_card"] = card.to_dict()
    namespace["policy"] = evidence.policy.to_dict()
    namespace["run_evidence"] = evidence.to_dict()
    namespace["large_cache"] = list(range(100))

    result = scl.compact_sclucid_uns(
        evidence.adata,
        modules=["qc"],
        h5ad_path=h5ad_path,
    )

    assert result["verification"]["qc"]["status"] == "COMPLETE"
    assert set(result["removed"]) == {
        "qc.decision_card", "qc.policy", "qc.run_evidence", "qc.large_cache"
    }
    assert result["preserved_unverified"] == []
    assert "policy_run_evidence" in namespace
    assert "evidence_bundle" in namespace


def test_compact_preserves_unexported_full_run_evidence(tmp_path):
    card, evidence = _qc_result()
    h5ad_path = tmp_path / "result.h5ad"
    scl.save_run_evidence_h5ad(evidence, h5ad_path, card=card)
    full_run = evidence.to_dict()
    full_run["limitations"].append("New reviewer limitation not yet exported.")
    evidence.adata.uns["sclucid"]["qc"]["run_evidence"] = full_run

    result = scl.compact_sclucid_uns(
        evidence.adata, modules=["qc"], h5ad_path=h5ad_path
    )

    assert "qc.run_evidence" not in result["removed"]
    assert "qc.run_evidence" in result["preserved_unverified"]
    assert "CURRENT_RUN_EVIDENCE_CONTENT_MISMATCH" in result["preservation_reasons"][
        "qc.run_evidence"
    ]
    assert evidence.adata.uns["sclucid"]["qc"]["run_evidence"] == full_run


@pytest.mark.parametrize("changed_limitation", [False, True])
def test_compact_after_h5ad_reload_checks_full_run_evidence(tmp_path, changed_limitation):
    card, evidence = _qc_result()
    h5ad_path = tmp_path / "result.h5ad"
    delivery = scl.save_run_evidence_h5ad(evidence, h5ad_path, card=card)
    reloaded = read_h5ad(h5ad_path)
    full_run = scl.load_run_evidence_bundle(delivery["bundle"]["bundle_dir"]).to_dict()
    if changed_limitation:
        full_run["limitations"].append("New limitation after reload, not exported.")
    full_run["limitations"] = np.asarray(full_run["limitations"])
    reloaded.uns["sclucid"]["qc"]["run_evidence"] = full_run

    result = scl.compact_sclucid_uns(reloaded, modules=["qc"], h5ad_path=h5ad_path)

    assert result["verification"]["qc"]["status"] == "COMPLETE"
    if changed_limitation:
        assert "qc.run_evidence" in result["preserved_unverified"]
        assert "qc.run_evidence" not in result["removed"]
        assert reloaded.uns["sclucid"]["qc"]["run_evidence"] is full_run
    else:
        assert "qc.run_evidence" in result["removed"]
        assert result["preserved_unverified"] == []
        assert "run_evidence" not in reloaded.uns["sclucid"]["qc"]


def test_compact_preserves_unsupported_current_evidence_values(tmp_path):
    card, evidence = _qc_result()
    h5ad_path = tmp_path / "result.h5ad"
    scl.save_run_evidence_h5ad(evidence, h5ad_path, card=card)
    reloaded = read_h5ad(h5ad_path)
    full_run = evidence.to_dict()
    full_run["limitations"].append(object())
    reloaded.uns["sclucid"]["qc"]["run_evidence"] = full_run

    result = scl.compact_sclucid_uns(reloaded, modules=["qc"], h5ad_path=h5ad_path)

    assert "qc.run_evidence" in result["preserved_unverified"]
    assert "qc.run_evidence" not in result["removed"]
    assert "Unsupported" in result["preservation_reasons"]["qc.run_evidence"]
    assert reloaded.uns["sclucid"]["qc"]["run_evidence"] is full_run


def test_save_rejects_an_apply_output_modified_after_execution(tmp_path):
    card, evidence = _qc_result()
    evidence.adata = evidence.adata[:5].copy()

    with pytest.raises(EvidenceBundleError, match="output fingerprint"):
        scl.save_run_evidence_h5ad(evidence, tmp_path / "cropped.h5ad", card=card)

    assert not (tmp_path / "cropped.h5ad").exists()
    assert not (tmp_path / "qc_evidence").exists()


def test_compact_cannot_use_run_a_export_to_delete_run_b_evidence(tmp_path):
    card_a, evidence_a = _qc_result()
    saved_a = tmp_path / "run_a.h5ad"
    scl.save_run_evidence_h5ad(evidence_a, saved_a, card=card_a)

    card_b, evidence_b = _qc_result()
    namespace_b = evidence_b.adata.uns["sclucid"]["qc"]
    namespace_b["decision_card"] = card_b.to_dict()
    namespace_b["policy"] = evidence_b.policy.to_dict()

    result = scl.compact_sclucid_uns(
        evidence_b.adata,
        modules=["qc"],
        h5ad_path=saved_a,
    )

    assert "qc.decision_card" in result["preserved_unverified"]
    assert "qc.policy" in result["preserved_unverified"]
    assert "qc.decision_card" not in result["removed"]
    assert "qc.policy" not in result["removed"]
    assert namespace_b["decision_card"]["policy"]["policy_id"] == card_b.policy.policy_id
    assert namespace_b["policy"]["policy_id"] == evidence_b.policy.policy_id


def test_preprocess_cannot_bind_a_different_qc_run(tmp_path):
    qc_card_a, qc_evidence_a = _qc_result()
    delivery_a = scl.save_run_evidence_h5ad(
        qc_evidence_a, tmp_path / "qc_a.h5ad", card=qc_card_a
    )
    qc_card_b, qc_evidence_b = _qc_result()
    pp_card = scl.recommend_preprocess_policy(
        qc_evidence_b.adata,
        qc_card_b.policy.context,
        consumer="exploration",
    )
    pp_evidence = scl.apply_preprocess_policy(qc_evidence_b.adata, pp_card.policy)

    with pytest.raises(EvidenceBundleError, match="lineage|upstream|Upstream"):
        scl.save_run_evidence_h5ad(
            pp_evidence,
            tmp_path / "wrong_lineage.h5ad",
            card=pp_card,
            upstream={"qc": delivery_a["bundle"]},
        )


def test_refreshed_file_hash_cannot_hide_h5ad_output_tampering(tmp_path):
    card, evidence = _qc_result()
    h5ad_path = tmp_path / "result.h5ad"
    scl.save_run_evidence_h5ad(evidence, h5ad_path, card=card)
    changed = read_h5ad(h5ad_path)
    changed.X[0, 0] = changed.X[0, 0] + 1
    changed.write_h5ad(h5ad_path)
    record_path = tmp_path / "result.h5ad.evidence.json"
    record = json.loads(record_path.read_text())
    record["h5ad_sha256"] = hashlib.sha256(h5ad_path.read_bytes()).hexdigest()
    record_path.write_text(json.dumps(record, indent=2) + "\n")

    report = scl.verify_h5ad_run_evidence(h5ad_path)

    assert report["status"] == "INCOMPLETE"
    assert any("output fingerprint" in issue for issue in report["issues"])


def test_preprocess_expression_output_tampering_cannot_be_saved(tmp_path):
    qc_card, qc_evidence = _qc_result()
    pp_card = scl.recommend_preprocess_policy(
        qc_evidence.adata, qc_card.policy.context, consumer="exploration"
    )
    pp_evidence = scl.apply_preprocess_policy(qc_evidence.adata, pp_card.policy)
    normalized = pp_evidence.adata.layers["normalized_full"]
    if isinstance(normalized, np.ndarray):
        normalized[0, 0] += 1
    else:
        normalized.data[0] += 1

    with pytest.raises(EvidenceBundleError, match="output fingerprint"):
        scl.save_run_evidence_h5ad(pp_evidence, tmp_path / "changed.h5ad", card=pp_card)


def test_default_verifier_detects_a_swapped_qc_bundle(tmp_path):
    qc_card_a, qc_evidence_a = _qc_result()
    delivery_a = scl.save_run_evidence_h5ad(
        qc_evidence_a,
        tmp_path / "qc_a.h5ad",
        card=qc_card_a,
        bundle_dir=tmp_path / "qc_a_evidence",
    )
    qc_card_b, qc_evidence_b = _qc_result()
    delivery_b = scl.save_run_evidence_h5ad(
        qc_evidence_b,
        tmp_path / "qc_b.h5ad",
        card=qc_card_b,
        bundle_dir=tmp_path / "qc_b_evidence",
    )
    pp_card = scl.recommend_preprocess_policy(
        qc_evidence_b.adata, qc_card_b.policy.context, consumer="exploration"
    )
    pp_evidence = scl.apply_preprocess_policy(qc_evidence_b.adata, pp_card.policy)
    final_h5ad = tmp_path / "final.h5ad"
    scl.save_run_evidence_h5ad(
        pp_evidence, final_h5ad, card=pp_card, upstream={"qc": delivery_b["bundle"]}
    )

    pp_bundle = tmp_path / "preprocess_evidence"
    manifest_path = pp_bundle / "manifest.json"
    manifest = json.loads(manifest_path.read_text())
    manifest["upstream"]["qc"] = {
        "stage": "qc",
        "bundle": "../qc_a_evidence",
        "manifest_sha256": delivery_a["bundle"]["manifest_sha256"],
        "run_id": delivery_a["run_id"],
        "policy_id": delivery_a["policy_id"],
    }
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    complete_path = pp_bundle / "_COMPLETE.json"
    complete = json.loads(complete_path.read_text())
    complete["manifest_sha256"] = hashlib.sha256(manifest_path.read_bytes()).hexdigest()
    complete_path.write_text(json.dumps(complete, indent=2) + "\n")

    report = scl.verify_h5ad_run_evidence(final_h5ad)

    assert report["status"] == "INCOMPLETE"
    assert any("lineage" in issue for issue in report["issues"])


def test_unknown_schema_and_stage_mismatch_are_rejected(tmp_path):
    card, evidence = _qc_result()
    bundle_dir = tmp_path / "qc_evidence"
    scl.export_run_evidence_bundle(evidence, bundle_dir, card=card)
    policy_path = bundle_dir / "policy.json"
    policy = json.loads(policy_path.read_text())
    policy["schema_version"] = "unknown-policy-schema"
    policy_path.write_text(json.dumps(policy))
    _refresh_manifest(bundle_dir)

    with pytest.raises(EvidenceBundleError, match="schema"):
        scl.load_run_evidence_bundle(bundle_dir)

    policy["schema_version"] = evidence.policy.schema_version
    policy_path.write_text(json.dumps(policy))
    run_path = bundle_dir / "run_evidence.json"
    run = json.loads(run_path.read_text())
    run["stage"] = "preprocess"
    run_path.write_text(json.dumps(run))
    _refresh_manifest(bundle_dir)
    with pytest.raises(EvidenceBundleError, match="stage"):
        scl.load_run_evidence_bundle(bundle_dir)
