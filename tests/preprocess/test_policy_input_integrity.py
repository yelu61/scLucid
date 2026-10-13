"""Preprocessing policies bind gene identity, study metadata and full counts."""

import numpy as np
import pytest
from anndata import AnnData, read_h5ad
from scipy import sparse

from scLucid.preprocess.policy import apply_preprocess_policy, recommend_preprocess_policy
from scLucid.utils.context import AnalysisContext


@pytest.fixture
def reviewed_input():
    adata = AnnData(np.random.default_rng(43).poisson(2, (24, 80)).astype(float))
    adata.layers["counts"] = adata.X.copy()
    for key in ("sample", "condition", "unit", "pair", "cell_type"):
        adata.obs[key] = ["a"] * 12 + ["b"] * 12
    adata.obs["batch"] = ["one"] * adata.n_obs
    context = AnalysisContext(
        sample_key="sample", batch_key="batch", condition_key="condition",
        experimental_unit_key="unit", paired_key="pair", cell_type_key="cell_type",
    )
    card = recommend_preprocess_policy(adata, context)
    assert card.policy.status != "BLOCKED"
    return adata, card.policy


@pytest.mark.parametrize("key", ["sample", "batch", "condition", "unit", "pair", "cell_type"])
def test_preprocess_rejects_changed_study_metadata(reviewed_input, key):
    adata, policy = reviewed_input
    adata.obs.loc[adata.obs_names[0], key] = "changed"
    with pytest.raises(ValueError, match="fingerprint"):
        apply_preprocess_policy(adata, policy)


@pytest.mark.parametrize("change", ["rename", "reorder"])
def test_preprocess_rejects_changed_gene_identity(reviewed_input, change):
    adata, policy = reviewed_input
    if change == "rename":
        adata.var_names = [f"new_{name}" for name in adata.var_names]
    else:
        adata = adata[:, ::-1].copy()
    with pytest.raises(ValueError, match="fingerprint"):
        apply_preprocess_policy(adata, policy)


@pytest.mark.parametrize("missing", ["schema_version", "var_names_sha256", "obs_metadata"])
def test_preprocess_legacy_or_incomplete_binding_requires_rereview(reviewed_input, missing):
    adata, policy = reviewed_input
    fingerprint = dict(policy.input_fingerprint)
    fingerprint.pop(missing)
    old = policy.model_copy(update={"input_fingerprint": fingerprint})
    with pytest.raises(ValueError, match="rerun preprocessing review"):
        apply_preprocess_policy(adata, old)


@pytest.mark.parametrize("as_sparse", [False, True])
def test_preprocess_rejects_fractional_counts_beyond_old_sampling_window(as_sparse):
    matrix = np.ones((101, 1000))
    matrix[-1, -1] = 0.25
    adata = AnnData(sparse.csr_matrix(matrix) if as_sparse else matrix)
    card = recommend_preprocess_policy(adata, AnalysisContext())
    assert card.status == "BLOCKED"
    with pytest.raises(RuntimeError, match="Blocked preprocessing"):
        apply_preprocess_policy(adata, card.policy)


def test_preprocess_revalidates_counts_during_apply(reviewed_input):
    adata, policy = reviewed_input
    adata.layers["counts"][-1, -1] = 0.25
    with pytest.raises(ValueError, match="integer counts"):
        apply_preprocess_policy(adata, policy)


def test_preprocess_roundtrip_and_unrelated_metadata_remain_usable(reviewed_input, tmp_path):
    adata, policy = reviewed_input
    path = tmp_path / "reviewed.h5ad"
    adata.write_h5ad(path)
    restored = read_h5ad(path)
    restored.obs["analyst_note"] = "does not change preprocessing"
    result = apply_preprocess_policy(restored, policy).adata
    np.testing.assert_array_equal(result.layers["counts"], adata.layers["counts"])
    assert result.var_names.tolist() == adata.var_names.tolist()
    assert "normalized_full" in result.layers
    assert "X_pca" in result.obsm
