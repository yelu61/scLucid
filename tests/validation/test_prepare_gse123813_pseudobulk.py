"""M3b contract tests. All count streams and cell annotations are synthetic."""

from __future__ import annotations

import gzip
import hashlib
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from scLucid.utils._table_io import read_table
from validation.analysis import prepare_gse123813_pseudobulk as prep

COLUMNS = "cell.id\tpatient\ttreatment\tcluster\tUMAP1\tUMAP2\n"
CELLS = [
    "a\tp1\tpre\tCD8_mem\t1\t2",
    "d\tp2\tpre\tNaive\t3\t4",
    "c\tp1\tpost\tCD8_act\t5\t6",
    "b\tp1\tpre\tTh17\t7\t8",
    "f\tp2\tpost\tTfh\t0\t1",
    "e\tp2\tpost\tTregs\t4\t3",
]
BARCODES = "excluded\te\td\ta\tf\tc\tb"
ROWS = [
    "GZMA\t50\t2\t0\t1\t0\t4\t0",
    "PRF1\t90\t0\t1\t1\t1\t0\t2",
    "OTHER\t70\t3\t9\t8\t1\t6\t18",
    "ZERO\t0\t0\t0\t0\t0\t0\t0",
]


def mock_files(tmp_path, *, header="gene\t" + BARCODES, rows=ROWS, cells=CELLS):
    metadata = tmp_path / "mock_tcells.txt.gz"
    counts = tmp_path / "mock_matrix.txt.gz"
    metadata.write_bytes(gzip.compress((COLUMNS + "\n".join(cells) + "\n").encode()))
    counts.write_bytes(gzip.compress(("\r\n".join([header, *rows]) + "\r\n").encode()))
    return {
        "synthetic_metadata": metadata,
        "counts_path": counts,
        "output_dir": tmp_path / "prepared",
    }


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def test_card_pins_blind_cohort_development_score_and_enrichment():
    card = json.loads(prep.PROTOCOL.read_text())
    assert card["freeze"]["required_tag"] == "m3b-r04-freeze-v1"
    assert card["scientific_validation"] == "NOT_EVALUATED"
    assert not card["freeze"]["post_hoc_threshold_changes"]
    assert not card["freeze"]["automatic_winner_selection"]
    cohort = card["cohort"]
    assert cohort["blinding_status"] == "METADATA_ONLY_UNTOUCHED"
    assert cohort["counts"]["sha256_at_registration"] is None
    assert cohort["n_complete_pairs"] == len(cohort["patient_ids"]) == 11
    assert cohort["metadata_files"]["tcell_metadata"]["n_rows"] == 33106
    assert not card["Q03"]["whole_tme"]["included"]
    assert len(set(card["Q03"]["substates"])) == 9
    assert card["Q04"]["config"]["block_col"] == "patient"
    assert card["Q04"]["config"]["contrasts"] == [["pre", "post"]]
    assert card["Q04"]["backends"] == ["linear_model_logcpm", "deseq2", "edger_qlf", "limma_voom"]
    score = card["Q06"]
    assert (score["origin"], score["evaluation_role"]) == (
        "external_fixed",
        "independent_evaluation",
    )
    path = prep.REPO / score["source_spec"]["path"]
    assert digest(path) == score["source_spec"]["sha256"]
    original = json.loads(path.read_text())
    for key in (
        "genes",
        "score_key",
        "definition_version",
        "cell_score",
        "primary_min_cells",
        "sensitivity_min_cells",
        "method",
        "min_complete_pairs",
        "confidence_level",
    ):
        assert score[key] == original[key]
    ora = card["Q07"]
    assert (ora["q_threshold"], ora["min_abs_effect"]) == (0.05, 0.5)
    collection = ora["collection"]
    assert digest(prep.REPO / collection["path"]) == collection["sha256"]
    assert collection["collection_id"] == "local-human-hallmark-" + collection["sha256"][:16]


@pytest.mark.parametrize("prefix", ["\t", "gene\t", "", '""\t'])
def test_header_alignment_integer_sums_and_zero_genes(tmp_path, prefix):
    header = prefix + BARCODES
    rows = ROWS
    if prefix == '""\t':
        header = prefix + "\t".join(f'"{b}"' for b in BARCODES.split("\t"))
        rows = ['"' + row.replace("\t", '"\t', 1) for row in ROWS]
    paths = mock_files(tmp_path, header=header, rows=rows)
    report = prep.prepare(**paths)
    root = paths["output_dir"]
    frame = read_table(root / "tcell_all_counts.json")
    meta = read_table(root / "metadata.json")
    assert list(frame.index) == list(meta.specimen) == ["p1|pre", "p1|post", "p2|pre", "p2|post"]
    assert list(frame.columns) == ["GZMA", "PRF1", "OTHER", "ZERO"]
    assert all(pd.api.types.is_integer_dtype(dtype) for dtype in frame.dtypes)
    np.testing.assert_array_equal(frame, [[1, 3, 26, 0], [4, 0, 6, 0], [0, 1, 9, 0], [2, 1, 4, 0]])
    assert meta.n_cells.tolist() == [2, 1, 1, 2]
    assert meta.library_size.tolist() == [30, 10, 10, 7]
    assert report["stream"]["excluded_cells"] == 1
    assert report["stream"]["validated_entries"] == 28
    assert report["stream"]["total_t_cell_counts"] == 57
    assert report["n_complete_pairs"] == 2
    assert not (root / "q06_scores.json").exists()
    with pytest.raises(FileExistsError):
        prep.prepare(**paths)


def test_both_partitions_preserve_roster_zeros_and_reconstruct_every_gene(tmp_path):
    paths = mock_files(tmp_path)
    prep.prepare(**paths)
    root = paths["output_dir"]
    main = read_table(root / "tcell_all_counts.json")
    meta = read_table(root / "metadata.json")
    composition = read_table(root / "q03_composition.json")
    assert len(composition) == 4 * 9
    assert composition.groupby("specimen").cluster.nunique().eq(9).all()
    assert composition.groupby("specimen").n_cells.sum().to_dict() == dict(
        zip(meta.specimen, meta.n_cells)
    )
    for directory, expected in (("coarse", 3), ("substates", 9)):
        groups = list((root / directory).iterdir())
        assert len(groups) == expected
        summed = main * 0
        coverage = np.zeros(len(main), dtype=int)
        for group in groups:
            counts = read_table(group / "counts.json")
            subset = read_table(group / "metadata.json")
            assert list(counts.index) == list(main.index) == list(subset.specimen)
            np.testing.assert_array_equal(counts.sum(axis=1), subset.library_size)
            assert (counts.to_numpy()[subset.n_cells.eq(0)] == 0).all()
            summed += counts
            coverage += subset.n_cells.to_numpy()
        pd.testing.assert_frame_equal(summed, main)
        np.testing.assert_array_equal(coverage, meta.n_cells)
    assert not read_table(root / "substates/CD8_ex_act/counts.json").to_numpy().any()
    assert read_table(root / "substates/CD8_mem/metadata.json").n_cells.tolist() == [1, 0, 0, 0]
    assert read_table(root / "coarse/Th_Treg/metadata.json").n_cells.tolist() == [1, 0, 0, 2]
    assert read_table(root / "coarse/CD8/counts.json").loc["p1|pre", "OTHER"] == 8


def test_fixed_q06_full_cell_libraries_and_compressed_digest_in_one_pass(tmp_path, monkeypatch):
    paths = mock_files(tmp_path)
    counts = paths["counts_path"]
    original = Path.open
    reads = []

    def track(path, *args, **kwargs):
        if path == counts:
            reads.append(path)
        return original(path, *args, **kwargs)

    with monkeypatch.context() as patch:
        patch.setattr(Path, "open", track)
        report = prep.prepare(**paths, compute_q06=True)
    assert reads == [counts]
    assert report["mode"] == "synthetic"
    assert report["sources"]["counts"]["sha256"] == digest(counts)
    assert report["sources"]["counts"]["bytes"] == counts.stat().st_size
    assert report["sources"]["tcell_metadata"]["sha256"] == digest(paths["synthetic_metadata"])
    assert report["sources"]["protocol"]["sha256"] == digest(prep.PROTOCOL)
    root = paths["output_dir"]
    assert json.loads((root / "verification.json").read_text()) == report
    files = {str(p.relative_to(root)) for p in root.rglob("*.json")} - {"verification.json"}
    assert files == set(report["outputs"])
    for name, item in report["outputs"].items():
        assert item["sha256"] == digest(root / name)
        assert item["bytes"] == (root / name).stat().st_size
    # p1|pre has unequal libraries 10 and 20. A score on pooled counts would differ.
    scores = read_table(root / "q06_scores.json")
    expected = [
        3 * np.log1p(1000) / 4,
        np.log1p(4000) / 2,
        np.log1p(1000) / 2,
        (np.log1p(4000) + np.log1p(5000)) / 4,
    ]
    np.testing.assert_allclose(scores.cytolytic_2gene_log1p, expected, atol=1e-13, rtol=0)
    assert not scores.eligible.any()  # descriptive only below 20 cells


@pytest.mark.parametrize("missing_gene", [True, False])
def test_q06_missing_gene_or_zero_library_does_not_impute(tmp_path, missing_gene):
    if missing_gene:
        rows = ROWS[1:]
    else:
        rows = []
        for row in ROWS:
            fields = row.split("\t")
            fields[4] = "0"  # a is empty, b still has a positive library in the same specimen
            rows.append("\t".join(fields))
    paths = mock_files(tmp_path, rows=rows)
    report = prep.prepare(**paths, compute_q06=True)
    scores = read_table(paths["output_dir"] / "q06_scores.json")
    affected = scores.cytolytic_2gene_log1p.isna()
    assert affected.tolist() == [True, missing_gene, missing_gene, missing_gene]
    assert scores.measurement_status.eq("not_estimable").equals(affected)
    assert report["Q06"]["not_estimable"] == scores.specimen[affected].tolist()
    assert report["Q06"]["missing_genes"] == (["GZMA"] if missing_gene else [])


@pytest.mark.parametrize(
    "token", ["-1", "0.5", "1.0", "NaN", "Inf", "1e3", "+1", "", "3 ", "1X", "9" * 50]
)
@pytest.mark.parametrize("column", [1, 4], ids=["excluded", "selected"])
def test_invalid_counts_fail_for_every_column(tmp_path, token, column):
    fields = ROWS[0].split("\t")
    fields[column] = token
    paths = mock_files(tmp_path, rows=[*ROWS[1:], "\t".join(fields)])
    with pytest.raises(ValueError, match="integer"):
        prep.prepare(**paths)
    assert not paths["output_dir"].exists()


@pytest.mark.parametrize(
    ("overrides", "message"),
    [
        ({"header": "gene\t" + BARCODES[:-2]}, "Missing T-cell barcodes"),
        ({"header": BARCODES + "\ta"}, "Duplicate matrix barcode"),
        ({"header": BARCODES + "\texcluded"}, "Duplicate matrix barcode"),
        ({"header": BARCODES + "\t"}, "Empty or padded matrix barcode"),
        ({"cells": [*CELLS, CELLS[0]]}, "Duplicate cell.id"),
        ({"cells": [cell for cell in CELLS if not cell.startswith("c\t")]}, "complete pre/post"),
        ({"cells": [CELLS[0].replace("CD8_mem", "unknown"), *CELLS[1:]]}, "Unknown T-cell"),
        ({"rows": ROWS + [ROWS[0]]}, "Duplicate gene"),
        ({"rows": []}, "Missing matrix gene"),
        ({"rows": [ROWS[0][4:]]}, "Empty or padded gene"),
        ({"rows": [ROWS[0][:-2]]}, "row width"),
        ({"rows": [ROWS[0] + "\t1"]}, "row width"),
        ({"rows": [*ROWS, f"BIG\t0\t{2**53 - 1}\t0\t0\t0\t0\t0"]}, "exact integer range"),
    ],
)
def test_alignment_and_shape_errors_fail_closed(tmp_path, overrides, message):
    paths = mock_files(tmp_path, **overrides)
    with pytest.raises(ValueError, match=message):
        prep.prepare(**paths)
    assert not paths["output_dir"].exists()


@pytest.mark.parametrize("truncated", [True, False])
def test_gzip_corruption_leaves_no_bundle(tmp_path, truncated):
    paths = mock_files(tmp_path)
    path = paths["counts_path"]
    data = bytearray(path.read_bytes())
    data[-8] ^= 255
    path.write_bytes(data[:-5] if truncated else data)
    with pytest.raises((EOFError, OSError)):
        prep.prepare(**paths)
    assert not paths["output_dir"].exists()


@pytest.mark.parametrize("returncode", [1, 0])
def test_missing_or_mismatched_tag_stops_before_count_access(tmp_path, monkeypatch, returncode):
    monkeypatch.setattr(
        prep.subprocess,
        "run",
        lambda *a, **kw: SimpleNamespace(returncode=returncode, stdout=b"old"),
    )
    with pytest.raises(RuntimeError, match="m3b-r04-freeze-v1"):
        prep.prepare(counts_path=tmp_path / "unopened_mock.txt.gz", output_dir=tmp_path / "out")


def test_paired_coverage_checks_both_times_without_filtering_counts(tmp_path):
    cells = []
    for patient, (pre, post) in enumerate([(20, 50), (50, 50), (60, 55), (55, 19)]):
        for time, n in (("pre", pre), ("post", post)):
            for _ in range(n):
                cells.append(f"m{len(cells)}\tp{patient}\t{time}\tCD8_mem\t0\t0")
    paths = mock_files(
        tmp_path,
        cells=cells,
        header="\t".join(f"m{i}" for i in range(len(cells))),
        rows=["A" + "\t1" * len(cells)],
    )
    report = prep.prepare(**paths)
    coverage = report["paired_coverage"]
    assert coverage["all"] == coverage["coarse/CD8"] == coverage["substates/CD8_mem"]
    assert coverage["all"]["20"] == {
        "eligible_patient_ids": ["p0", "p1", "p2"],
        "excluded_patient_ids": ["p3"],
        "n_complete_pairs": 3,
        "coverage_status": "sufficient",
    }
    assert coverage["all"]["50"]["eligible_patient_ids"] == ["p1", "p2"]
    assert coverage["all"]["50"]["coverage_status"] == "not_estimable"
    assert coverage["substates/Tregs"]["20"]["n_complete_pairs"] == 0
    assert report["n_samples"] == 8
    assert read_table(paths["output_dir"] / "tcell_all_counts.json").A.sum() == len(cells)


def test_synthetic_audit_guards_hash_roster_coverage_and_width(tmp_path):
    paths = mock_files(tmp_path)
    path = paths["synthetic_metadata"]
    card = json.loads(prep.PROTOCOL.read_text())
    cohort = card["cohort"]
    cohort.update(patient_ids=["p1", "p2"], n_complete_pairs=2, n_specimens=4)
    pin = cohort["metadata_files"]["tcell_metadata"]
    pin.update(path=str(path), sha256=digest(path), n_rows=6)
    summary = {
        "tcell_meta_clusters": {row.split("\t")[3]: 1 for row in CELLS},
        "per_patient_t_cells": {"p1": {"pre": 2, "post": 1}, "p2": {"pre": 1, "post": 2}},
    }
    audit = {"selected_cohort": {"cohort_summary": summary}}
    cells, meta = prep._metadata(prep._pinned(pin)["path"], card, audit)
    with pytest.raises(ValueError, match="Paired coverage"):
        prep._paired_coverage(cells, meta, card, check_audit=True)
    coverage, _ = prep._paired_coverage(cells, meta, card, check_audit=False)
    with pytest.raises(ValueError, match="Unexpected matrix cell count"):
        prep.stream_pseudobulk(
            paths["counts_path"], cells, meta, coverage=coverage, expected_width=8
        )
    summary["per_patient_t_cells"]["p1"]["pre"] += 1
    with pytest.raises(ValueError, match="blinded metadata audit"):
        prep._metadata(path, card, audit)
    path.write_bytes(path.read_bytes() + b"changed")
    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        prep._pinned(pin)


def test_cli_full_width_paired_synthetic_roster(tmp_path, monkeypatch, capsys):
    labels = json.loads(prep.PROTOCOL.read_text())["Q03"]["substates"]
    cells = [
        f"mock{i}\tpatient{i % 11}\t{('pre', 'post')[i // 11 % 2]}\t{labels[i % 9]}\t0\t0"
        for i in range(33106)
    ]
    width = 53030
    paths = mock_files(
        tmp_path,
        cells=cells,
        header="\t" + "\t".join(f"mock{i}" for i in reversed(range(width))),
        rows=["GZMA" + "\t1" * width, "PRF1" + "\t0" * width, "OTHER" + "\t9" * width],
    )
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "prepare",
            "--counts-path",
            str(paths["counts_path"]),
            "--output-dir",
            str(paths["output_dir"]),
            "--synthetic-metadata",
            str(paths["synthetic_metadata"]),
            "--compute-q06",
        ],
    )
    prep.main()
    assert json.loads(capsys.readouterr().out) == {
        "mode": "synthetic",
        "status": "PASS",
        "n_samples": 22,
        "n_cells": 33106,
        "n_genes": 3,
    }
    root = paths["output_dir"]
    meta = read_table(root / "metadata.json")
    assert meta.groupby("patient").size().eq(2).all()
    assert meta.library_size.sum() == 331060
    assert len(read_table(root / "q03_composition.json")) == 22 * 9
    scores = read_table(root / "q06_scores.json")
    assert scores.eligible.all()
    np.testing.assert_allclose(scores.cytolytic_2gene_log1p, np.log1p(1000) / 2)
