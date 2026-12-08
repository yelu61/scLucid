"""Freeze a full-gene T-cell pseudobulk input from the original GSE236581 stream.

Reuses the already frozen 15-patient design. No new cohort selection, clustering
or significance filtering occurs here. Original cells are never copied to H5AD.
"""

from __future__ import annotations

import argparse
import gzip
import json
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from scLucid.research.store import file_record, write_json
from scLucid.utils._table_io import write_table
from validation.analysis.prepare_gse236581_expression import (
    EXPECTED_DIMENSIONS,
    validated_metadata,
)

REPO = Path(__file__).resolve().parents[2]
PREVIOUS = REPO / "validation_outputs/initial_preview_20261005/step3/expression_input"


def record(path):
    return {"path": str(Path(path).resolve()), **file_record(path)}


def verify(item):
    if record(item["path"]) != item:
        raise ValueError(f"Source changed: {item['path']}")
    return Path(item["path"])


def stream_pseudobulk(
    path, *, n_genes, sample_index, n_samples, expected_entries, chunksize=2_000_000, progress=None
):
    """Validate every coordinate; sum selected cells into exact integer sample rows.

    sample_index aligns to the complete original barcode order; -1 excludes a
    cell. Duplicate/unsorted coordinates, fractional values, truncated gzip,
    negative counts and overflow are errors, including outside the selected cohort.
    """
    sample_index = np.asarray(sample_index)
    if (
        sample_index.ndim != 1
        or not np.issubdtype(sample_index.dtype, np.integer)
        or (sample_index < -1).any()
        or (sample_index >= n_samples).any()
        or min(n_genes, n_samples, chunksize) < 1
    ):
        raise ValueError("Invalid dimensions or cell-to-sample mapping")
    max_int = np.iinfo(np.int64).max
    if n_genes * len(sample_index) > max_int:
        raise ValueError("Coordinate dimensions exceed integer range")
    aggregate = np.zeros((n_samples, n_genes), dtype=np.int64)
    totals = np.zeros(len(sample_index), dtype=np.int64)
    detected = np.zeros(len(sample_index), dtype=np.int64)
    observed = zeros = 0
    previous = -1
    started = time.monotonic()
    with gzip.open(path, "rt", encoding="ascii") as stream:
        if stream.readline().strip() != "%%MatrixMarket matrix coordinate integer general":
            raise ValueError("Expected integer general MatrixMarket")
        line = stream.readline()
        while line and (line.startswith("%") or not line.strip()):
            line = stream.readline()
        dimensions = tuple(int(v) for v in line.split())
        if dimensions != (n_genes, len(sample_index), expected_entries):
            raise ValueError("Unexpected matrix dimensions or declared nnz")
        reader = pd.read_csv(
            stream,
            sep=r"\s+",
            header=None,
            dtype=np.int64,
            chunksize=chunksize,
            on_bad_lines="error",
        )
        for chunk_number, chunk in enumerate(reader, 1):
            if chunk.shape[1] != 3:
                raise ValueError("Expected three integer fields per coordinate")
            genes, cells, values = chunk.to_numpy(copy=False).T
            if (
                (genes < 1).any()
                or (genes > n_genes).any()
                or (cells < 1).any()
                or (cells > len(sample_index)).any()
                or (values < 0).any()
            ):
                raise ValueError("Out-of-bounds coordinates or negative counts")
            keys = (cells - 1) * n_genes + genes - 1
            if len(keys) and (keys[0] <= previous or (keys[1:] <= keys[:-1]).any()):
                raise ValueError("Coordinates must be sorted unique (cell, gene)")
            previous = int(keys[-1])
            if int(values.max()) > max_int // len(values):
                raise ValueError("Unsafe integer accumulation")
            chunk_total = int(values.sum(dtype=np.int64))
            if chunk_total > max_int - max(int(aggregate.max()), int(totals.max())):
                raise ValueError("Unsafe cumulative integer range")
            starts = np.r_[0, np.flatnonzero(cells[1:] != cells[:-1]) + 1]
            indices = cells[starts] - 1
            totals[indices] += np.add.reduceat(values, starts, dtype=np.int64)
            detected[indices] += np.add.reduceat(values > 0, starts, dtype=np.int64)
            samples = sample_index[cells - 1]
            selected = samples >= 0
            np.add.at(aggregate, (samples[selected], genes[selected] - 1), values[selected])
            observed += len(chunk)
            zeros += int((values == 0).sum())
            if observed > expected_entries:
                raise ValueError("More entries than declared")
            if progress and (chunk_number == 1 or chunk_number % 20 == 0):
                progress(
                    {
                        "entries": observed,
                        "total": expected_entries,
                        "seconds": round(time.monotonic() - started, 1),
                    }
                )
        if stream.read():
            raise ValueError("Unexpected trailing data")
    if observed != expected_entries:
        raise ValueError("Observed nnz differs from declaration")
    return (
        aggregate,
        totals,
        detected,
        {
            "observed_entries": observed,
            "declared_entries": expected_entries,
            "explicit_zero_entries": zeros,
            "gzip_eof_crc": True,
            "integer_counts": True,
            "strict_unique_column_major": True,
            "elapsed_seconds": round(time.monotonic() - started, 2),
        },
    )


def prepare(output):
    output = Path(output).resolve()
    if output.exists():
        raise FileExistsError(f"Choose a new output directory: {output}")
    previous_path = PREVIOUS / "preparation.json"
    old = json.loads(previous_path.read_text())
    sources = dict(old["sources"])
    sources["previous_preparation"] = record(previous_path)
    sources["score_subset"] = old["outputs"]["score_subset"]
    sources["hallmark_gmt"] = record(REPO / "src/scLucid/resources/human_hallmark_v2025.gmt")
    stream_check_path = PREVIOUS / "stream_checks.json"
    previous_stream = json.loads(stream_check_path.read_text())
    sources["previous_stream_checks"] = record(stream_check_path)
    sources["previous_accumulators"] = previous_stream["accumulators"]
    for item in sources.values():
        verify(item)
    output.mkdir(parents=True, exist_ok=False)
    collection_id = "local-human-hallmark-" + sources["hallmark_gmt"]["sha256"][:16]
    protocol = {
        "status": "FROZEN_BEFORE_FULL_GENE_DE",
        "population": "author MajorCellType=T",
        "cohort": "Existing 15 paired CRC patients / 30 tumor specimens, PD-1 monotherapy",
        "config": {
            "sample_col": "Ident",
            "condition_key": "condition",
            "experimental_unit_col": "Patient",
            "block_col": "Patient",
            "contrasts": [["Pre", "Post"]],
            "method": "linear_model_logcpm",
            "robust_cov_type": "nonrobust",
            "layer": None,
            "use_raw": False,
            "fallback_to_cell_level": False,
            "min_cells_per_sample": 20,
            "min_samples_per_condition": 3,
            "min_counts": 10,
            "pseudocount": 0.5,
            "p_adjust_method": "fdr_bh",
        },
        "coverage_sensitivity": 50,
        "selection": {
            "group": "all",
            "condition1": "Pre",
            "condition2": "Post",
            "q_column": "pvals_adj",
            "q_threshold": 0.05,
            "min_abs_effect": 0.5,
        },
        "enrichment": {"collection_id": collection_id, "min_set_size": 5, "max_set_size": 500},
        "directions": ["up", "down"],
        "multiplicity": "Gene BH within the contrast; term BH separately within each directional ORA call",
        "normalization": "Raw T-cell sums; total-count >=10 gene filter; CPM denominator is retained-gene sum; log2(CPM+0.5)",
        "model": "Patient categorical fixed effects + Post indicator; ordinary OLS, equal to paired t for a complete balanced design",
        "resource_provenance": "Local hash-bound Hallmark snapshot with 50 source term URLs; v2025 filename is not proof of an official release identifier",
        "limits": [
            "Development case; independent scientific validation NOT_EVALUATED",
            "Author-defined broad T population; within-T subtype composition can explain bulk changes",
            "Paired observational association; no treatment causality or response-specific inference",
            "Approximate logCPM model, no precision weighting or external DE backend benchmark here",
            "Hallmark enrichment is functional annotation, not regulator activity or mechanism validation",
            "Previously examined two-gene score; this is a prospective extension of a known cohort, not an untouched confirmatory study",
        ],
        "sources": sources,
    }
    write_json(output / "protocol.json", protocol)
    cells, genes, _, cohort, inventory = validated_metadata(
        **{
            key: sources[key]["path"]
            for key in (
                "cell_metadata",
                "barcodes",
                "features",
                "geo_soft",
                "sample_candidates",
                "study_design",
            )
        }
    )
    if not genes[1].is_unique or genes[1].eq("").any():
        raise ValueError("This case requires unique nonempty source gene symbols")
    selected = cohort & cells.MajorCellType.eq("T").to_numpy()
    samples = sorted(cells.loc[cohort, "Ident"].unique())
    metadata = inventory.loc[samples, ["patient_id", "treatment_stage"]].rename(
        columns={"patient_id": "Patient", "treatment_stage": "condition"}
    )
    metadata.index.name = "Ident"
    metadata = metadata.reset_index()
    metadata["n_cells"] = (
        metadata.Ident.map(cells.loc[selected, "Ident"].value_counts()).fillna(0).astype(int)
    )
    if len(samples) != 30 or int(selected.sum()) != 65612:
        raise ValueError("Frozen T-cell cohort changed")
    mapping = np.full(len(cells), -1, dtype=np.int32)
    mapping[selected] = cells.loc[selected, "Ident"].map({s: i for i, s in enumerate(samples)})
    aggregate, totals, detected, checks = stream_pseudobulk(
        sources["counts"]["path"],
        n_genes=EXPECTED_DIMENSIONS[0],
        sample_index=mapping,
        n_samples=len(samples),
        expected_entries=EXPECTED_DIMENSIONS[2],
        progress=lambda event: print(json.dumps(event), flush=True),
    )
    previous = np.load(sources["previous_accumulators"]["path"])
    np.testing.assert_array_equal(totals, previous["library_umi"])
    np.testing.assert_array_equal(detected, previous["n_features"])
    frozen = ad.read_h5ad(sources["score_subset"]["path"], backed="r")
    obs = frozen.obs.copy()
    frozen.file.close()
    obs = obs.loc[cells.index[selected]]
    counts = pd.DataFrame(
        aggregate, index=pd.Index(samples, name="specimen"), columns=genes[1].tolist()
    )
    independent_total = (
        obs.groupby("Ident", observed=True).full_gene_library_UMI.sum().reindex(samples)
    )
    np.testing.assert_array_equal(counts.sum(axis=1), independent_total)
    for gene in ("GZMA", "PRF1"):
        independent = obs.groupby("Ident", observed=True)[f"{gene}_raw_UMI"].sum().reindex(samples)
        np.testing.assert_array_equal(counts[gene], independent)
    metadata["library_size"] = counts.sum(axis=1).to_numpy()
    gene_sets, descriptions = {}, {}
    for line in Path(sources["hallmark_gmt"]["path"]).read_text().splitlines():
        term, url, *members = line.split("\t")
        if term in gene_sets or not term or not members or any(not g.strip() for g in members):
            raise ValueError("Malformed or duplicate Hallmark term")
        gene_sets[term] = sorted(set(members))
        descriptions[term] = url
    if len(gene_sets) != 50:
        raise ValueError("Expected the local 50-term Hallmark snapshot")
    write_json(output / "collection.json", {"collection_id": collection_id, "gene_sets": gene_sets})
    write_json(output / "collection_sources.json", descriptions)
    write_table(output / "counts.json", counts)
    write_table(output / "metadata.json", metadata)
    counts.to_csv(output / "counts.tsv.gz", sep="\t")
    metadata.to_csv(output / "metadata.csv", index=False)
    genes.rename(columns={0: "source_id", 1: "symbol", 2: "feature_type"}).to_csv(
        output / "genes.tsv", sep="\t", index=False
    )
    sources["pseudobulk_preparation_script"] = record(Path(__file__))
    for item in sources.values():
        verify(item)
    write_json(
        output / "verification.json",
        {
            "status": "PASS",
            "sources": sources,
            "stream": checks,
            "independent_checks": [
                "All 975275 full-library counts and detected genes match prior complete stream",
                "All 30 T-cell library sums match the frozen input",
                "All 60 GZMA/PRF1 sample sums match prior independent preparation",
            ],
            "n_cells": int(selected.sum()),
            "n_genes": len(genes),
            "n_samples": len(samples),
            "min_cells": int(metadata.n_cells.min()),
            "outputs": {p.name: record(p) for p in sorted(output.iterdir()) if p.is_file()},
        },
    )
    print(
        json.dumps({"status": "PASS", "output": str(output), "shape": list(counts.shape)}),
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    prepare(parser.parse_args().output_dir)
