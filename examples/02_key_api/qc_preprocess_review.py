"""Canonical four-action QC and preprocessing example."""

from __future__ import annotations

import hashlib
import json
import platform
from pathlib import Path

import numpy as np
import scanpy as sc
import scipy.sparse as sparse

import scLucid as scl

DATA_PATH = Path("data/pbmc3k.h5ad")
OUTPUT_DIR = Path("results/examples/qc_preprocess_review")


def show_card(card: scl.DecisionCard) -> None:
    """Print the compact first-screen contract."""
    print(f"\n{card.stage.upper()}: {card.status}")
    print(f"Reason: {card.reason}")
    print(f"Affected: {card.affected}")
    print(f"Next action: {card.next_action}")


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _source_binding(path: Path) -> dict[str, str]:
    resolved = path.resolve()
    repo_root = Path(__file__).resolve().parents[2]
    try:
        source_id = resolved.relative_to(repo_root).as_posix()
    except ValueError:
        source_id = str(resolved)
    return {
        "source_id": source_id,
        "sha256": _sha256(resolved),
    }


def _matrix_equal(left, right) -> bool:
    if left.shape != right.shape:
        return False
    if sparse.issparse(left) or sparse.issparse(right):
        return (sparse.csr_matrix(left) != sparse.csr_matrix(right)).nnz == 0
    return bool(np.array_equal(np.asarray(left), np.asarray(right)))


def _write_repeat_audit(
    data_path: Path,
    output_dir: Path,
    output: Path,
    context: scl.ProjectContext,
    qc_reloaded: scl.RunEvidence,
    pp_reloaded: scl.RunEvidence,
) -> None:
    """Optionally record an independent repeat of the canonical engineering run."""
    original = sc.read_h5ad(data_path)
    if "counts" not in original.layers:
        original.layers["counts"] = original.X.copy()
    review_input = original.copy()
    before_review = review_input.copy()
    qc_repeat = scl.recommend_qc_policy(review_input, context)
    review_unchanged = (
        _matrix_equal(before_review.X, review_input.X)
        and before_review.obs.equals(review_input.obs)
        and before_review.var.equals(review_input.var)
    )
    qc_repeat_result = scl.apply_qc_policy(review_input, qc_repeat.policy)
    pp_repeat = scl.recommend_preprocess_policy(
        qc_repeat_result.adata, context, consumer="exploration"
    )
    pp_repeat_result = scl.apply_preprocess_policy(qc_repeat_result.adata, pp_repeat.policy)
    final = sc.read_h5ad(output)
    retained_original = original[final.obs_names].to_memory()
    checks = {
        "policy_content_agreement": (
            qc_repeat.policy.model_dump(exclude={"policy_id"})
            == qc_reloaded.policy.model_dump(exclude={"policy_id"})
            and pp_repeat.policy.model_dump(exclude={"policy_id"})
            == pp_reloaded.policy.model_dump(exclude={"policy_id"})
        ),
        "counts_repeat": _matrix_equal(
            final.layers["counts"], pp_repeat_result.adata.layers["counts"]
        ),
        "normalized_full_repeat": _matrix_equal(
            final.layers["normalized_full"], pp_repeat_result.adata.layers["normalized_full"]
        ),
        "discovery_feature_repeat": bool(np.array_equal(
            final.var["discovery_feature"].to_numpy(),
            pp_repeat_result.adata.var["discovery_feature"].to_numpy(),
        )),
        "pca_repeat": _matrix_equal(final.obsm["X_pca"], pp_repeat_result.adata.obsm["X_pca"]),
        "output_fingerprint_repeat": (
            pp_reloaded.result["output_fingerprint"] == pp_repeat_result.result["output_fingerprint"]
        ),
    }
    counts_preserved = _matrix_equal(
        retained_original.layers["counts"], final.layers["counts"]
    )
    contract_path = Path("validation/qc_preprocess/acceptance_contract.json")
    audit = {
        "schema_version": "sclucid_pbmc_preprocess_engineering_audit_v1.1",
        "status": "PASS" if all(checks.values()) and review_unchanged and counts_preserved else "FAIL",
        "policy_key_agreement": {
            "qc": {
                key: qc_repeat.policy.model_dump()[key] == qc_reloaded.policy.model_dump()[key]
                for key in qc_repeat.policy.model_dump()
            },
            "preprocess": {
                key: pp_repeat.policy.model_dump()[key] == pp_reloaded.policy.model_dump()[key]
                for key in pp_repeat.policy.model_dump()
            },
        },
        "dataset_registry_id": "pbmc3k_engineering_fixture",
        "source_sha256": _sha256(data_path),
        "acceptance_contract": {"sha256": _sha256(contract_path)},
        "repeat_checks": checks,
        "repeat_policy_agreement": float(checks["policy_content_agreement"]),
        "repeat_run_agreement": float(all(checks.values())),
        "review_mutation_count": int(not review_unchanged),
        "counts_exact_preservation": float(counts_preserved),
        "representation_keys": sorted(final.uns["sclucid"]["preprocess"]["representation_contract"]),
        "run_status": final.uns["sclucid"]["preprocess"]["policy_run_evidence"]["status"],
        "reference_hardware": {
            "platform": platform.platform(),
            "machine": platform.machine(),
            "python_version": platform.python_version(),
        },
        "hardware_independent_wall_time_claim_allowed": False,
        "artifacts": {
            "h5ad": _source_binding(output),
            "delivery": _source_binding(output.with_suffix(output.suffix + ".evidence.json")),
            "qc_manifest": _source_binding(output_dir / "qc_evidence" / "manifest.json"),
            "preprocess_manifest": _source_binding(
                output_dir / "preprocess_evidence" / "manifest.json"
            ),
        },
    }
    audit["metrics"] = {
        key: audit[key]
        for key in (
            "repeat_policy_agreement", "repeat_run_agreement", "review_mutation_count",
            "counts_exact_preservation",
        )
    }
    (output_dir / "pbmc3k_policy_audit.json").write_text(json.dumps(audit, indent=2) + "\n")


def main(
    data_path: Path = DATA_PATH,
    output_dir: Path = OUTPUT_DIR,
    *,
    audit: bool = False,
) -> Path:
    """Run the canonical review/apply path and return the written artifact."""
    output_dir.mkdir(parents=True, exist_ok=True)
    adata = sc.read_h5ad(data_path)
    if "counts" not in adata.layers:
        adata.layers["counts"] = adata.X.copy()

    context = scl.ProjectContext(
        dataset_type="pbmc_or_blood",
        species="human",
        sample_key="sample",
        is_multi_sample=True,
        input_provenance="filtered_counts",
    )

    qc_review = scl.recommend_qc_policy(adata, context)
    show_card(qc_review)
    if qc_review.status == "BLOCKED":
        raise RuntimeError(qc_review.next_action)
    qc_result = scl.apply_qc_policy(adata, qc_review.policy)

    qc_delivery = scl.save_run_evidence_h5ad(
        qc_result,
        output_dir / "pbmc3k_qc_result.h5ad",
        card=qc_review,
    )

    pp_review = scl.recommend_preprocess_policy(
        qc_result.adata,
        context,
        consumer="exploration",
    )
    show_card(pp_review)
    if pp_review.status == "BLOCKED":
        raise RuntimeError(pp_review.next_action)
    pp_result = scl.apply_preprocess_policy(qc_result.adata, pp_review.policy)

    output = output_dir / "pbmc3k_qc_preprocess_result.h5ad"
    delivery = scl.save_run_evidence_h5ad(
        pp_result,
        output,
        card=pp_review,
        upstream={"qc": qc_delivery["bundle"]},
    )
    verification = scl.verify_h5ad_run_evidence(output)
    if verification["status"] != "COMPLETE":
        raise RuntimeError(f"Incomplete saved evidence: {verification['issues']}")
    qc_reloaded = scl.load_run_evidence_bundle(output_dir / "qc_evidence")
    pp_reloaded = scl.load_run_evidence_bundle(output_dir / "preprocess_evidence")
    assert isinstance(qc_reloaded.policy, scl.QCPolicy)
    assert isinstance(pp_reloaded.policy, scl.PreprocessPolicy)
    print(f"\nSaved and verified fingerprinted RunEvidence result to: {output}")
    print(f"Delivery record: {delivery['completion_record']}")
    if audit:
        _write_repeat_audit(data_path, output_dir, output, context, qc_reloaded, pp_reloaded)
    return output


if __name__ == "__main__":
    main()
