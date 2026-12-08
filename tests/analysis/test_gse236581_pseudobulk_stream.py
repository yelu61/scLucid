"""Full-stream checks also apply to cells outside the chosen research cohort."""

import gzip

import numpy as np
import pytest

from validation.analysis.prepare_gse236581_pseudobulk import stream_pseudobulk


def test_stream_aggregation_across_chunk_boundaries(tmp_path):
    path = tmp_path / "matrix.mtx.gz"
    with gzip.open(path, "wt") as f:
        f.write(
            "%%MatrixMarket matrix coordinate integer general\n% comment\n3 4 6\n"
            "1 1 2\n3 1 4\n2 2 9\n1 3 3\n2 3 0\n3 4 8\n"
        )
    counts, total, detected, checks = stream_pseudobulk(
        path,
        n_genes=3,
        sample_index=np.array([0, -1, 0, 1]),
        n_samples=2,
        expected_entries=6,
        chunksize=2,
    )
    np.testing.assert_array_equal(counts, [[5, 0, 4], [0, 0, 8]])
    np.testing.assert_array_equal(total, [6, 9, 3, 8])
    np.testing.assert_array_equal(detected, [2, 1, 1, 1])
    assert checks["explicit_zero_entries"] == 1 and checks["observed_entries"] == 6


@pytest.mark.parametrize(
    "entries",
    [
        "1 1 2\n1 1 3\n",
        "1 2 -1\n1 3 2\n",
        "1 2 1.5\n1 3 2\n",
        "4 2 1\n1 3 2\n",
        "1 1 2\n",
        "1 1 2\n1 2 3\n1 3 4\n",
    ],
)
def test_stream_rejects_invalid_or_missing_entries_even_in_excluded_cells(tmp_path, entries):
    path = tmp_path / "matrix.mtx.gz"
    with gzip.open(path, "wt") as f:
        f.write("%%MatrixMarket matrix coordinate integer general\n3 3 2\n" + entries)
    with pytest.raises(ValueError):
        stream_pseudobulk(
            path,
            n_genes=3,
            sample_index=np.array([0, -1, 0]),
            n_samples=1,
            expected_entries=2,
            chunksize=1,
        )


def test_truncated_gzip_fails(tmp_path):
    path = tmp_path / "matrix.mtx.gz"
    path.write_bytes(
        gzip.compress(b"%%MatrixMarket matrix coordinate integer general\n1 1 1\n1 1 2\n")[:-5]
    )
    with pytest.raises((EOFError, OSError)):
        stream_pseudobulk(
            path, n_genes=1, sample_index=np.array([0]), n_samples=1, expected_entries=1
        )
