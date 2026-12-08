"""Signature reduction keeps one scalar per cell for dense and sparse counts."""

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData
from scipy import sparse

from scLucid.tumor.malignancy.scoring import score_malignancy


@pytest.mark.parametrize("matrix_type", [np.asarray, sparse.csr_matrix, sparse.csc_matrix])
def test_signature_score_preserves_cell_shape_and_input(matrix_type):
    values = np.array([[0.0, 0.0, 2.0], [1.0, 1.0, 1.0], [2.0, 2.0, 0.0]])
    data = AnnData(matrix_type(values), var=pd.DataFrame(index=["MKI67", "KRAS", "TP53"]))
    matrix = data.X
    result = score_malignancy(data, key_added="signature")
    assert result is data
    assert data.X is matrix
    np.testing.assert_allclose(data.obs.signature.to_numpy(), [0.0, 0.5, 1.0], atol=1e-9)
    np.testing.assert_array_equal(data.X.toarray() if sparse.issparse(data.X) else data.X, values)
