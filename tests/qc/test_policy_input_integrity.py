"""QC decisions must only apply to the input actually reviewed."""

import numpy as np
import pytest
from anndata import AnnData, read_h5ad
from scipy import sparse

from scLucid.qc.policy.reviewer import (
    apply_evidence_calibrated_qc,
    recommend_evidence_calibrated_qc,
)
from scLucid.utils.context import AnalysisContext


@pytest.fixture
def reviewed_input():
    adata = AnnData(np.random.default_rng(41).poisson(2, (24, 300)).astype(float))
    for key in ("sample", "batch", "condition", "unit", "pair", "cell_type"):
        adata.obs[key] = ["a"] * 12 + ["b"] * 12
    context = AnalysisContext(
        sample_key="sample", batch_key="batch", condition_key="condition",
        experimental_unit_key="unit", paired_key="pair", cell_type_key="cell_type",
    )
    card = recommend_evidence_calibrated_qc(adata, context)
    assert card.policy.status != "BLOCKED"
    return adata, card.policy


@pytest.mark.parametrize("key", ["sample", "batch", "condition", "unit", "pair", "cell_type"])
def test_qc_rejects_changed_study_metadata(reviewed_input, key):
    adata, policy = reviewed_input
    adata.obs.loc[adata.obs_names[0], key] = "changed"
    with pytest.raises(ValueError, match="fingerprint"):
        apply_evidence_calibrated_qc(adata, policy)


@pytest.mark.parametrize("change", ["rename", "reorder"])
def test_qc_rejects_changed_gene_identity(reviewed_input, change):
    adata, policy = reviewed_input
    if change == "rename":
        adata.var_names = [f"new_{name}" for name in adata.var_names]
    else:
        adata = adata[:, ::-1].copy()
    with pytest.raises(ValueError, match="fingerprint"):
        apply_evidence_calibrated_qc(adata, policy)


@pytest.mark.parametrize("key", ["pct_counts_mt", "predicted_doublet", "stress_high"])
def test_qc_rejects_added_decision_evidence(reviewed_input, key):
    adata, policy = reviewed_input
    adata.obs[key] = 0
    with pytest.raises(ValueError, match="fingerprint"):
        apply_evidence_calibrated_qc(adata, policy)


def test_qc_unchanged_roundtrip_and_unrelated_metadata_remain_usable(reviewed_input, tmp_path):
    adata, policy = reviewed_input
    expected = apply_evidence_calibrated_qc(adata, policy).adata
    path = tmp_path / "reviewed.h5ad"
    adata.write_h5ad(path)
    restored = read_h5ad(path)
    restored.obs["analyst_note"] = "does not alter the QC decision"
    observed = apply_evidence_calibrated_qc(restored, policy).adata
    assert observed.obs_names.tolist() == expected.obs_names.tolist()
    np.testing.assert_array_equal(observed.X, expected.X)


@pytest.mark.parametrize("missing", ["schema_version", "var_names_sha256", "obs_metadata"])
def test_qc_legacy_or_incomplete_binding_requires_rereview(reviewed_input, missing):
    adata, policy = reviewed_input
    fingerprint = dict(policy.input_fingerprint)
    fingerprint.pop(missing)
    old = policy.model_copy(update={"input_fingerprint": fingerprint})
    with pytest.raises(ValueError, match="rerun QC review"):
        apply_evidence_calibrated_qc(adata, old)


@pytest.mark.parametrize("as_sparse", [False, True])
def test_qc_rejects_fractional_counts_beyond_old_sampling_window(as_sparse):
    matrix = np.ones((101, 1000))
    matrix[-1, -1] = 0.25
    adata = AnnData(sparse.csr_matrix(matrix) if as_sparse else matrix)
    with pytest.raises(ValueError, match="integer counts"):
        recommend_evidence_calibrated_qc(adata, AnalysisContext())
