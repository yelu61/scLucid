"""Sparse HVG diagnostic regressions for bounded-memory preprocessing."""

import numpy as np
import pytest
from scipy import sparse

from scLucid.preprocess.hvg.core import _diagnose_input_for_hvg


@pytest.mark.parametrize(
    "constructor", [sparse.csr_matrix, sparse.csc_matrix, sparse.csr_array, sparse.csc_array]
)
def test_sparse_hvg_diagnostics_match_dense_without_densification(monkeypatch, constructor):
    dense = np.array([[0, 2, 0, 9], [4, 0, 1, 0], [0, 3, 0, 5]], dtype=np.int32)
    matrix = constructor(dense)
    before = matrix.copy()

    def reject_dense(*args, **kwargs):
        raise AssertionError("HVG diagnostics must retain sparse input")

    monkeypatch.setattr(constructor, "toarray", reject_dense)
    monkeypatch.setattr(constructor, "todense", reject_dense)
    actual = _diagnose_input_for_hvg(matrix, max_n=2)
    expected = dense[:2, :2]
    assert actual["mean"] == pytest.approx(expected.mean())
    assert actual["std"] == pytest.approx(expected.std())
    assert actual["min"] == expected.min()
    assert actual["max"] == expected.max()
    assert actual["zero_frac"] == pytest.approx(np.mean(expected == 0))
    assert (actual["n_cells"], actual["n_genes"]) == dense.shape
    assert (matrix != before).nnz == 0


def test_hvg_diagnostics_support_project_scale_sparse_shape(monkeypatch):
    matrix = sparse.csr_matrix(
        ([3, 4, 100], ([0, 1, 516372], [0, 1, 44180])), shape=(516373, 44181)
    )

    def reject_dense(*args, **kwargs):
        raise AssertionError("Project-sized sparse input was densified")

    monkeypatch.setattr(sparse.csr_matrix, "toarray", reject_dense)
    actual = _diagnose_input_for_hvg(matrix, max_n=3)
    assert actual["mean"] == pytest.approx(7 / 9)
    assert actual["max"] == 4
    assert actual["zero_frac"] == pytest.approx(7 / 9)
    assert actual["n_cells"] == 516373


def test_hvg_diagnostics_canonicalize_only_the_sparse_window():
    matrix = sparse.csr_matrix(
        (np.array([2, -2, 0, 5]), np.array([0, 0, 1, 1]), np.array([0, 3, 4])), shape=(2, 2)
    )
    original_data = matrix.data.copy()
    original_indices = matrix.indices.copy()
    original_indptr = matrix.indptr.copy()
    actual = _diagnose_input_for_hvg(matrix)
    assert actual["zero_frac"] == pytest.approx(0.75)
    assert actual["mean"] == pytest.approx(1.25)
    np.testing.assert_array_equal(matrix.data, original_data)
    np.testing.assert_array_equal(matrix.indices, original_indices)
    np.testing.assert_array_equal(matrix.indptr, original_indptr)


def test_dense_hvg_diagnostics_keep_existing_window_semantics():
    matrix = np.arange(20, dtype=float).reshape(4, 5)
    actual = _diagnose_input_for_hvg(matrix, max_n=2)
    expected = matrix[:2, :2]
    assert actual["mean"] == pytest.approx(expected.mean())
    assert actual["std"] == pytest.approx(expected.std())
