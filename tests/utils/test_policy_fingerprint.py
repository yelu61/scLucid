"""Input identity must survive serialization, not semantic changes."""

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData, read_h5ad
from scipy import sparse

from scLucid.utils.helpers import _matrix_fingerprint, _policy_input_fingerprint


@pytest.mark.parametrize("as_sparse", [False, True])
def test_fingerprint_survives_h5ad_and_category_storage(tmp_path, as_sparse):
    counts = np.array([[1, 0, 3], [0, 2, 1], [3, 0, 0]], dtype=np.int32)
    adata = AnnData(sparse.csr_matrix(counts) if as_sparse else counts)
    adata.layers["counts"] = adata.X.copy()
    adata.obs["sample"] = ["a", "a", "b"]
    adata.obs["condition"] = ["pre", "pre", "post"]
    context = {"sample_key": "sample", "condition_key": "condition"}
    expected = _policy_input_fingerprint(adata, context=context)
    target = tmp_path / "input.h5ad"
    adata.write_h5ad(target)
    restored = read_h5ad(target)
    assert _policy_input_fingerprint(restored, context=context) == expected
    restored.obs["sample"] = pd.Categorical(
        restored.obs["sample"], categories=["unused", "b", "a"]
    )
    restored.obs["analyst_note"] = "unrelated"
    assert _policy_input_fingerprint(restored, context=context) == expected


@pytest.mark.parametrize("axis", ["obs", "var"])
def test_duplicate_identifiers_are_rejected(axis):
    adata = AnnData(np.ones((2, 2)))
    setattr(adata, f"{axis}_names", ["duplicate", "duplicate"])
    with pytest.raises(ValueError, match="unique, nonmissing"):
        _policy_input_fingerprint(adata)


def test_declared_missing_metadata_and_role_mapping_are_bound():
    adata = AnnData(np.ones((2, 2)))
    before = _policy_input_fingerprint(adata, context={"sample_key": "sample"})
    adata.obs["sample"] = "a"
    assert _policy_input_fingerprint(adata, context={"sample_key": "sample"}) != before
    adata.obs["other_sample"] = adata.obs["sample"]
    assert _policy_input_fingerprint(adata, context={"sample_key": "sample"}) != (
        _policy_input_fingerprint(adata, context={"sample_key": "other_sample"})
    )


def test_matrix_fingerprint_canonicalizes_sparse_without_mutation():
    matrix = sparse.csr_matrix(([2, 1], [1, 0], [0, 2, 2]), shape=(2, 2))
    original_indices = matrix.indices.copy()
    original_values = matrix.data.copy()
    assert _matrix_fingerprint(matrix) == _matrix_fingerprint(matrix.tocsc())
    np.testing.assert_array_equal(matrix.indices, original_indices)
    np.testing.assert_array_equal(matrix.data, original_values)
    assert _matrix_fingerprint(np.arange(6).reshape(2, 3)) != (
        _matrix_fingerprint(np.arange(6).reshape(3, 2))
    )
