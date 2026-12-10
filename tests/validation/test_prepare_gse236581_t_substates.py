"""Small, synthetic-only checks for the GSE236581 within-T preparation."""

import gzip
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from scLucid.utils._table_io import read_table
from validation.analysis import prepare_gse236581_t_substates as prep


def _source(tmp_path, body, nnz):
    path = tmp_path / "synthetic.mtx.gz"
    header = f"%%MatrixMarket matrix coordinate integer general\n% test\n3 5 {nnz}\n"
    data = gzip.compress((header + body).encode("ascii"))
    path.write_bytes(data)
    return {"path": str(path), "bytes": len(data), "sha256": hashlib.sha256(data).hexdigest()}


def test_single_pass_hash_zero_rows_and_exact_partition(tmp_path, monkeypatch):
    source = _source(tmp_path, "1 1 2\n2 1 0\n3 1 8\n1 2 4\n2 3 6\n3 4 1\n1 5 9\n", 7)
    path = Path(source["path"])
    opened = []
    original = Path.open

    def count_opens(self, *args, **kwargs):
        if self == path:
            opened.append(self)
        return original(self, *args, **kwargs)

    monkeypatch.setattr(Path, "open", count_opens)
    # State-major, two samples. Cell 3 is excluded, but still audited.
    fine, totals, detected, checks = prep.stream_substates(
        source, [0, 2, -1, 3, 4], n_states=3, n_samples=2, n_genes=3, nnz=7, chunksize=2
    )
    assert opened == [path]
    assert checks["sha256"] == source["sha256"]
    assert checks["explicit_zero_entries"] == 1
    np.testing.assert_array_equal(totals, [10, 4, 6, 1, 9])
    np.testing.assert_array_equal(detected, [2, 1, 1, 1, 1])
    np.testing.assert_array_equal(fine[0], [[2, 0, 8], [0, 0, 0]])
    coarse = prep.pool_states(fine, ["CD4", "CD4", "Treg"])
    np.testing.assert_array_equal(coarse["CD4"], [[6, 0, 8], [0, 0, 1]])
    expected = np.array([[15, 0, 8], [0, 0, 1]])
    assert prep.check_partition(coarse, expected)["max_abs_error"] == 0
    # Equal sample totals do not establish gene-wise conservation.
    with pytest.raises(ValueError, match="partition"):
        prep.check_partition(coarse, np.array([[14, 1, 8], [0, 0, 1]]))
    with pytest.raises(ValueError, match="partition"):
        prep.pool_states(fine, ["CD4", "Treg"])


@pytest.mark.parametrize(
    "body",
    [
        "1 1 2\n1 1 3\n",
        "2 1 1\n1 1 2\n",
        "1 1 1\n4 3 1\n",
        "1 1 1\n1 3 -1\n",
        "1 1 1\n1 3 1.5\n",
        "1 1 1\n",
    ],
)
def test_reject_malformed_even_outside_selection(tmp_path, body):
    source = _source(tmp_path, body, 2)
    with pytest.raises((ValueError, TypeError)):
        prep.stream_substates(
            source, [0, 1, -1, 1, 0], n_states=1, n_samples=2, n_genes=3, nnz=2, chunksize=1
        )


def test_hash_and_eof(tmp_path):
    source = _source(tmp_path, "1 1 1\n", 1)
    opts = dict(n_states=1, n_samples=2, n_genes=3, nnz=1)
    with pytest.raises(ValueError, match="SHA-256"):
        prep.stream_substates(dict(source, sha256="0" * 64), [0, 1, -1, 1, 0], **opts)
    path = Path(source["path"])
    path.write_bytes(path.read_bytes()[:-4])
    with pytest.raises((EOFError, OSError)):
        prep.stream_substates(dict(source, bytes=path.stat().st_size), [0, 1, -1, 1, 0], **opts)


def test_coverage_inclusive_both_stages_and_unclassified_retained():
    labels = ["c11_CD4_Treg_FOXP3", "c25_CD8_Temra_TYROBP", "unseen"]
    assert prep.map_labels(labels).tolist() == ["Treg", "CD8", "Unclassified"]
    meta = pd.DataFrame(
        {
            "Ident": list("abcdef"),
            "Patient": ["p1", "p2", "p3"] * 2,
            "condition": ["Pre"] * 3 + ["Post"] * 3,
        }
    ).set_index("Ident")
    matrix = pd.DataFrame({"a": [20, 50, 51, 20, 50, 0]}, index=meta.index)
    coverage, pairs = prep.coverage_tables(matrix, meta, "fine")
    assert coverage.loc[0, "pairs_ge20"] == 2
    assert coverage.loc[0, "pairs_ge50"] == 1
    assert coverage.loc[0, "zero_samples"] == 1
    assert pairs.loc[pairs.eligible_ge50, "Patient"].tolist() == ["p2"]


def test_export_exact_integer_handoff_with_empty_specimen(tmp_path):
    meta = pd.DataFrame(
        {"Ident": ["a", "b"], "Patient": ["p", "p"], "condition": ["Pre", "Post"]}
    ).set_index("Ident")
    genes = ["X", "Y", "Z"]
    counts = np.array([[0, 3, 4], [0, 0, 0]], dtype=np.int64)
    prep.export_population(tmp_path / "fine" / "test", counts, meta, genes, [2, 0], {})
    result = read_table(tmp_path / "fine/test/counts.json")
    metadata = read_table(tmp_path / "fine/test/metadata.json")
    assert result.index.tolist() == metadata.Ident.tolist() == ["a", "b"]
    assert result.columns.tolist() == genes
    np.testing.assert_array_equal(result, counts)
    assert metadata.n_cells.tolist() == [2, 0]
    assert metadata.library_size.tolist() == [7, 0]
    with pytest.raises(ValueError, match="Zero-cell"):
        prep.export_population(tmp_path / "fine" / "bad", counts, meta, genes, [0, 0], {})


def test_q03_keeps_zeros_and_uses_separate_families(tmp_path):
    labels = ["c01_CD4_Tn_CCR7", "c02_CD4_Tn_SELL", "c29_T_MKI67"]
    counts = [
        [3, 0, 1],
        [2, 1, 3],
        [1, 1, 4],
        [2, 0, 2],
        [1, 0, 2],
        [4, 2, 1],
        [2, 2, 0],
        [1, 4, 3],
    ]
    rows = []
    for i, values in enumerate(counts):
        for label, n in zip(labels, values, strict=True):
            rows.extend([(f"s{i}", f"p{i // 2}", ("Pre", "Post")[i % 2], label)] * n)
    obs = pd.DataFrame(rows, columns=["Ident", "Patient", "condition", "fine"])
    obs.index = [f"cell{i}" for i in range(len(obs))]
    obs["coarse"] = prep.map_labels(obs.fine)
    meta = obs[["Ident", "Patient", "condition"]].drop_duplicates().set_index("Ident")
    prep.write_audit(tmp_path, obs, meta)
    features = pd.read_csv(tmp_path / "q03_composition_features.csv")
    result = pd.read_csv(tmp_path / "q03_composition_results.csv")
    assert len(features) == 8 * (3 + 2)
    assert features.n_cells.eq(0).sum() == 5
    assert result.n_pairs.eq(4).all() and result.pairs_ge20.eq(0).all()
    assert result.groupby("level").bh_tests.first().to_dict() == {"fine": 3, "coarse": 2}
    logs = np.log(np.array(counts) + 0.5)
    clr = logs - logs.mean(axis=1, keepdims=True)
    np.testing.assert_allclose(
        result.loc[result.level.eq("fine")].sort_values("group").difference,
        (clr[1::2] - clr[::2]).mean(axis=0),
    )
