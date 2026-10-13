"""Exhaustive count validation used by explicit notebooks."""

import numpy as np
import pytest
from scipy import sparse

from scLucid.utils import assert_raw_counts


@pytest.mark.parametrize(
    "factory", [np.asarray, sparse.csr_matrix, sparse.csc_matrix, sparse.coo_matrix]
)
def test_strict_counts_accepts_zeros_without_depth_heuristics(factory):
    assert_raw_counts(factory(np.zeros((3, 4))))
    assert_raw_counts(factory(np.array([[0, 1], [2, 0]])), chunk_size=2)


@pytest.mark.parametrize("bad", [np.nan, np.inf, -1, 1.000001])
@pytest.mark.parametrize("as_sparse", [False, True])
def test_strict_counts_checks_beyond_sampling_window(bad, as_sparse):
    matrix = np.zeros((2002, 2))
    matrix[-1, -1] = bad
    if as_sparse:
        matrix = sparse.csr_matrix(matrix)
    with pytest.raises(ValueError, match="finite, nonnegative integer"):
        assert_raw_counts(matrix, chunk_size=3)


def test_noncontiguous_and_empty():
    assert_raw_counts(np.arange(24).reshape(4, 6).T, chunk_size=3)
    with pytest.raises(ValueError, match="nonempty"):
        assert_raw_counts(np.zeros((0, 3)))
    with pytest.raises(ValueError, match="positive"):
        assert_raw_counts(np.ones((2, 2)), chunk_size=0)


def test_sample_metadata_manifest_alignment_and_subsets():
    import pandas as pd
    from anndata import AnnData
    from scLucid.utils import validate_sample_metadata

    obj = AnnData(np.ones((2, 3)))
    obj.obs["sample"] = ["a", "a"]
    obj.obs["unit"] = ["p1", "p1"]
    manifest = pd.DataFrame({"sample": ["a", "b"], "unit": ["p1", "p2"]})
    observed = validate_sample_metadata(obj, manifest, sample_col="sample", metadata_cols=["unit"])
    assert observed["sample"].tolist() == ["a"]
    with pytest.raises(ValueError, match="Not all"):
        validate_sample_metadata(
            obj, manifest, sample_col="sample", metadata_cols=["unit"], require_all_samples=True
        )
    obj.obs.loc[obj.obs_names[0], "unit"] = "wrong"
    with pytest.raises(ValueError, match="differs"):
        validate_sample_metadata(obj, manifest, sample_col="sample", metadata_cols=["unit"])
    obj.obs.loc[obj.obs_names[0], "unit"] = None
    with pytest.raises(ValueError, match="missing"):
        validate_sample_metadata(obj, manifest, sample_col="sample", metadata_cols=["unit"])
