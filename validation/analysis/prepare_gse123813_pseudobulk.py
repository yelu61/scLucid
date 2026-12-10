"""Prepare paired GSE123813 T-cell inputs from one local gzip TSV stream.

Supply --counts-path and a new --output-dir. Before the freeze tag, use only
--synthetic-metadata with mock metadata and mock counts. --compute-q06 retains
the two fixed gene rows until the full per-cell libraries are known. No effect
estimation, coverage filtering, network access or cell-level matrix export.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from scLucid.research.store import file_record, write_json
from scLucid.utils._table_io import write_table

SCRIPT = Path(__file__).resolve()
REPO = SCRIPT.parents[2]
PROTOCOL = SCRIPT.with_name("gse123813_m3b_protocol.json")
MAX_EXACT = 2**53 - 1  # run_pseudobulk_de_from_counts numeric contract


def _record(path):
    return {"path": str(path.resolve()), **file_record(path)}


def _pinned(item):
    source = _record(REPO / item["path"])
    if source["sha256"] != item["sha256"]:
        raise ValueError(f"Frozen SHA-256 mismatch: {item['path']}")
    return source


def _require_freeze(tag):
    """Fail before opening independent counts if code or card is untagged."""
    for path in (PROTOCOL, SCRIPT):
        result = subprocess.run(
            ["git", "cat-file", "blob", f"refs/tags/{tag}:{path.relative_to(REPO)}"],
            cwd=REPO,
            capture_output=True,
            check=False,
        )
        if result.returncode or result.stdout != path.read_bytes():
            raise RuntimeError(f"Independent run requires {path.name} as frozen at {tag}")


def _metadata(path, card, audit=None):
    """Return one row per T cell and an ordered, complete patient × time roster."""
    cohort = card["cohort"]
    columns = cohort["metadata_files"]["tcell_metadata"]["columns"]
    with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t", strict=True)
        if next(reader, []) != columns:
            raise ValueError(f"Expected tcell_metadata columns {columns}")
        cells = pd.DataFrame(reader, columns=columns)
    if cells.empty or cells.isna().any().any():
        raise ValueError("Empty or incomplete tcell_metadata")
    for col in ("cell.id", "patient", "treatment", "cluster"):
        if (cells[col].str.strip() != cells[col]).any() or cells[col].eq("").any():
            raise ValueError(f"Empty or padded {col}")
    if not cells["cell.id"].is_unique:
        raise ValueError("Duplicate cell.id in tcell_metadata")
    substates = card["Q03"]["substates"]
    groups = card["Q04"]["coarse_groups"]
    members = [g for group in groups.values() for g in group]
    if len(set(substates)) != len(substates) or sorted(members) != sorted(substates):
        raise ValueError("Coarse groups must partition the substate universe")
    if not cells.cluster.isin(substates).all():
        raise ValueError("Unknown T-cell substate")
    patients = sorted(cells.patient.unique())
    times = card["Q04"]["config"]["contrasts"][0]
    roster = pd.MultiIndex.from_product([patients, times], names=["patient", "treatment"])
    observed = cells.groupby(["patient", "treatment"]).size()
    if not observed.index.sort_values().equals(roster.sort_values()):
        raise ValueError("Expected complete pre/post pairs only")
    if audit is not None:
        expected = audit["selected_cohort"]["cohort_summary"]
        if (
            patients != cohort["patient_ids"]
            or len(roster) != cohort["n_specimens"]
            or len(patients) != cohort["n_complete_pairs"]
            or len(cells) != cohort["metadata_files"]["tcell_metadata"]["n_rows"]
            or cells.cluster.value_counts().to_dict() != expected["tcell_meta_clusters"]
            or observed.unstack().to_dict("index") != expected["per_patient_t_cells"]
        ):
            raise ValueError("Cohort differs from the blinded metadata audit")
    metadata = roster.to_frame(index=False)
    metadata.insert(0, "specimen", metadata.patient + "|" + metadata.treatment)
    metadata["n_cells"] = observed.reindex(roster).to_numpy()
    cells["sample_index"] = roster.get_indexer(pd.MultiIndex.from_frame(cells[roster.names]))
    cells["substate_index"] = pd.Index(substates).get_indexer(cells.cluster)
    return cells.set_index("cell.id"), metadata


def _paired_coverage(cells, metadata, card, *, check_audit):
    """Determine eligibility independently of expression, keeping all Q03 rows."""
    plan = card["paired_coverage_audit"]
    substates = pd.crosstab(cells.sample_index, cells.cluster).reindex(
        index=metadata.index, columns=card["Q03"]["substates"], fill_value=0
    )
    populations = {"all": metadata.n_cells}
    for label, members in card["Q04"]["coarse_groups"].items():
        populations[f"coarse/{label}"] = substates[members].sum(axis=1)
    for label in substates:
        populations[f"substates/{label}"] = substates[label]
    minima = pd.DataFrame(populations).groupby(metadata.patient).min()
    report, sizes = {}, {}
    for population, minimum in minima.items():
        report[population], sizes[population] = {}, []
        for threshold in plan["min_cells_per_sample"]:
            eligible = minimum.ge(threshold)
            n = int(eligible.sum())
            sizes[population].append(n)
            report[population][str(threshold)] = {
                "eligible_patient_ids": minimum.index[eligible].tolist(),
                "excluded_patient_ids": minimum.index[~eligible].tolist(),
                "n_complete_pairs": n,
                "coverage_status": (
                    "sufficient"
                    if n >= card["Q04"]["config"]["min_samples_per_condition"]
                    else "not_estimable"
                ),
            }
    if check_audit and sizes != plan["expected_complete_pairs"]:
        raise ValueError("Paired coverage differs from the blinded protocol")
    return substates.to_numpy().T, report


class _HashedStream:
    """Hash compressed bytes as gzip consumes them, without a second file pass."""

    def __init__(self, raw):
        self.raw = raw
        self.digest = hashlib.sha256()
        self.size = 0

    def read(self, size):
        block = self.raw.read(size)
        self.digest.update(block)
        self.size += len(block)
        return block


def _columns(line, cell_ids, expected_width):
    header = next(csv.reader([line.decode("utf-8-sig")], delimiter="\t", strict=True))
    if not header:
        raise ValueError("Missing matrix header")
    if header[0].lower() in {"", "gene", "genes", "gene_id", "gene_symbol", "symbol"}:
        header = header[1:]
    if any(not name or name.strip() != name for name in header):
        raise ValueError("Empty or padded matrix barcode")
    barcodes = pd.Index(header)
    if not barcodes.is_unique:
        raise ValueError("Duplicate matrix barcode")
    positions = barcodes.get_indexer(cell_ids)
    if (positions < 0).any():
        raise ValueError(f"Missing T-cell barcodes: {int((positions < 0).sum())}")
    if expected_width is not None and len(header) != expected_width:
        raise ValueError("Unexpected matrix cell count for the audited cohort")
    return len(header), positions


def _gene_row(line, width, line_no):
    name, sep, fields = line.rstrip(b"\r\n").partition(b"\t")
    if not sep or fields.count(b"\t") != width - 1:
        raise ValueError(f"Wrong matrix row width at line {line_no}")
    gene = name.decode("utf-8")
    if '"' in gene:
        gene = next(csv.reader([gene], delimiter="\t", strict=True))[0]
    if not gene or gene.strip() != gene:
        raise ValueError(f"Empty or padded gene at line {line_no}")
    # fromstring alone accepts partial tokens, repeated separators and overflow.
    # Restrict the entire row (even excluded cells) before converting to int64.
    if (
        not fields
        or fields.startswith(b"\t")
        or fields.endswith(b"\t")
        or b"\t\t" in fields
        or fields.translate(None, b"0123456789\t")
    ):
        raise ValueError(f"Expected finite nonnegative integer counts at line {line_no}")
    values = np.fromstring(fields, dtype=np.int64, sep="\t")
    if values.size != width or values.min() < 0 or values.max() > MAX_EXACT:
        raise ValueError(f"Count outside exact integer range at line {line_no}")
    return gene, values


@dataclass
class Aggregates:
    genes: tuple[str, ...]
    counts: np.ndarray
    libraries: np.ndarray
    markers: dict[str, np.ndarray]
    checks: dict
    source: dict


def stream_pseudobulk(path, cells, metadata, *, coverage, score_genes=(), expected_width=None):
    """Keep one dense gene row, cell libraries, fixed markers and sample sums."""
    sample = cells.sample_index.to_numpy()
    substate = cells.substate_index.to_numpy()
    libraries = np.zeros(len(cells), dtype=np.int64)
    genes, rows, markers = set(), [], {}
    total = 0
    path = Path(path)
    with path.open("rb") as raw:
        source = _HashedStream(raw)
        with gzip.GzipFile(fileobj=source, mode="rb") as stream:
            width, positions = _columns(stream.readline(), cells.index, expected_width)
            for line_no, line in enumerate(stream, 2):
                gene, values = _gene_row(line, width, line_no)
                if gene in genes:
                    raise ValueError(f"Duplicate gene at line {line_no}: {gene}")
                genes.add(gene)
                selected = values[positions]
                # Sum unusually large rows as Python integers before any int64 additions.
                if int(selected.max()) > np.iinfo(np.int64).max // len(selected):
                    total += sum(map(int, selected))
                else:
                    total += int(selected.sum())
                if total > MAX_EXACT:
                    raise ValueError("T-cell library exceeds exact integer range")
                libraries += selected
                if gene in score_genes:
                    markers[gene] = selected
                sums = np.zeros((1 + len(coverage), len(metadata)), dtype=np.int64)
                np.add.at(sums[0], sample, selected)
                np.add.at(sums[1:], (substate, sample), selected)
                rows.append((gene, sums))
    if not rows:
        raise ValueError("Missing matrix gene rows")
    names, matrices = zip(*rows)
    counts = np.stack(matrices, axis=-1)
    observed = np.zeros_like(coverage)
    library_check = np.zeros_like(coverage)
    np.add.at(observed, (substate, sample), 1)
    np.add.at(library_check, (substate, sample), libraries)
    if not np.array_equal(observed, coverage) or not np.array_equal(
        observed.sum(axis=0), metadata.n_cells
    ):
        raise ValueError("Specimen n_cells mismatch")
    if not np.array_equal(counts[1:].sum(axis=0), counts[0]):
        raise ValueError("Substate counts differ from all-T counts")
    if not np.array_equal(counts[1:].sum(axis=2), library_check):
        raise ValueError("Substate library_size differs from summed cell libraries")
    checks = {
        "matrix_cells": width,
        "matched_t_cells": len(positions),
        "excluded_cells": width - len(positions),
        "validated_entries": width * len(names),
        "total_t_cell_counts": total,
        "zero_library_t_cells": int((libraries == 0).sum()),
        "gzip_eof_crc": True,
        "unique_genes_and_barcodes": True,
        "finite_nonnegative_integers": True,
        "substate_sums_equal_all_t": True,
        "cell_library_sums_and_coverage_verified": True,
    }
    record = {
        "path": str(path.resolve()),
        "sha256": source.digest.hexdigest(),
        "bytes": source.size,
    }
    return Aggregates(names, counts, libraries, markers, checks, record)


def _scores(spec, metadata, sample, libraries, markers):
    missing = sorted(set(spec["genes"]) - markers.keys())
    result = metadata.copy()
    result["population"] = "T"
    key = spec["score_key"]
    valid = libraries > 0
    features = {}
    for gene in spec["genes"]:
        values = np.full(len(libraries), np.nan)
        if gene in markers:
            values[valid] = np.log1p(
                float(spec["scale_factor"]) * markers[gene][valid] / libraries[valid]
            )
        features[gene + "_log1p"] = values
    features[key] = np.mean(list(features.values()), axis=0)
    for label, values in features.items():
        sums = np.zeros(len(metadata))
        np.add.at(sums, sample, values)  # Propagate missing cells through the specimen mean.
        result[label] = sums / metadata.n_cells
    result["eligible"] = result[key].notna() & result.n_cells.ge(spec["primary_min_cells"])
    result["measurement_status"] = np.where(result[key].isna(), "not_estimable", "measured")
    return result, missing


def _write_population(directory, metadata, names, counts, n_cells, filename="counts.json"):
    directory.mkdir(parents=True, exist_ok=True)
    frame = pd.DataFrame(counts, index=pd.Index(metadata.specimen), columns=names)
    meta = metadata.assign(n_cells=n_cells, library_size=counts.sum(axis=1))
    if (counts[meta.n_cells.eq(0).to_numpy()] != 0).any():
        raise ValueError("Nonzero count for a zero-cell specimen")
    write_table(directory / filename, frame)
    write_table(directory / "metadata.json", meta)
    return meta


def prepare(*, counts_path, output_dir, synthetic_metadata=None, compute_q06=False):
    """Write schema-bearing, specimen-indexed Q04 inputs and their verification."""
    card = json.loads(PROTOCOL.read_text())
    cohort = card["cohort"]
    counts_path, output = Path(counts_path), Path(output_dir).resolve()
    audit_root = (REPO / cohort["manifest"]["path"]).parent
    if output == audit_root or audit_root in output.parents:
        raise ValueError("The blinded audit directory is read-only")
    if output.exists():
        raise FileExistsError(f"Choose a new output directory: {output}")
    sources = {"protocol": _record(PROTOCOL), "preparation_script": _record(SCRIPT)}
    audit = None
    expected_width = None
    if synthetic_metadata is None:
        _require_freeze(card["freeze"]["required_tag"])
        sources["manifest"] = _pinned(cohort["manifest"])
        audit = json.loads(Path(sources["manifest"]["path"]).read_text())
        sources["tcell_metadata"] = _pinned(cohort["metadata_files"]["tcell_metadata"])
        expected_width = cohort["counts"]["expected_cell_columns"]
    else:
        if counts_path.name == cohort["counts"]["filename"]:
            raise ValueError("Use only mock counts with synthetic metadata")
        sources["tcell_metadata"] = _record(Path(synthetic_metadata))
    cells, metadata = _metadata(sources["tcell_metadata"]["path"], card, audit)
    coverage, paired = _paired_coverage(cells, metadata, card, check_audit=audit is not None)
    substates, score = card["Q03"]["substates"], card["Q06"]
    if compute_q06:
        sources["score_definition"] = _pinned(score["source_spec"])
    data = stream_pseudobulk(
        counts_path,
        cells,
        metadata,
        coverage=coverage,
        score_genes=score["genes"] if compute_q06 else (),
        expected_width=expected_width,
    )
    names, counts = data.genes, data.counts
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as temporary:
        root = Path(temporary)
        main = _write_population(
            root, metadata, names, counts[0], metadata.n_cells, "tcell_all_counts.json"
        )
        composition = []
        for i, label in enumerate(substates):
            meta = _write_population(
                root / "substates" / label, metadata, names, counts[i + 1], coverage[i]
            )
            composition.append(
                meta.drop(columns="library_size").assign(cluster=label, total_t_cells=main.n_cells)
            )
        write_table(root / "q03_composition.json", pd.concat(composition, ignore_index=True))
        for label, members in card["Q04"]["coarse_groups"].items():
            indices = [substates.index(member) for member in members]
            _write_population(
                root / "coarse" / label,
                metadata,
                names,
                counts[1:][indices].sum(axis=0),
                coverage[indices].sum(axis=0),
            )
        q06 = {"computed": compute_q06}
        if compute_q06:
            scores, missing = _scores(
                score, main, cells.sample_index.to_numpy(), data.libraries, data.markers
            )
            write_table(root / "q06_scores.json", scores)
            q06.update(
                missing_genes=missing,
                not_estimable=scores.loc[scores[score["score_key"]].isna(), "specimen"].tolist(),
            )
        for record in sources.values():
            if _record(Path(record["path"])) != record:
                raise ValueError(f"Source changed during preparation: {record['path']}")
        verification = {
            "status": "PASS",
            "scope": "Input preparation only",
            "mode": "synthetic" if audit is None else "independent_evaluation",
            "scientific_validation": card["scientific_validation"],
            "sources": {**sources, "counts": data.source},
            "n_cells": len(cells),
            "n_samples": len(main),
            "n_complete_pairs": main.patient.nunique(),
            "n_genes": len(names),
            "specimens": main.to_dict("records"),
            "paired_coverage": paired,
            "stream": data.checks,
            "Q06": q06,
            "outputs": {
                str(p.relative_to(root)): file_record(p) for p in sorted(root.rglob("*.json"))
            },
        }
        write_json(root / "verification.json", verification)
        root.rename(output)
    return verification


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--counts-path", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument(
        "--synthetic-metadata", type=Path, help="Mock TSV.gz for synthetic runs only"
    )
    parser.add_argument("--compute-q06", action="store_true")
    report = prepare(**vars(parser.parse_args()))
    print(json.dumps({k: report[k] for k in ("mode", "status", "n_samples", "n_cells", "n_genes")}))


if __name__ == "__main__":
    main()
