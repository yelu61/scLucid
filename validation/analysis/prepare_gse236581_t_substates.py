"""Prepare GSE236581 within-T Q03 and full-gene sums for the frozen 15 pairs.

Run with PYTHONPATH=src:. python -m validation.analysis.prepare_gse236581_t_substates.
The raw gzip is opened once. Only metadata are used for Q03. No DE is run.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from scLucid.analysis import build_composition_features, compare_composition_features
from scLucid.research.store import write_json
from scLucid.utils._table_io import read_table, write_table
from validation.analysis.prepare_gse236581_expression import EXPECTED_DIMENSIONS, validated_metadata
from validation.analysis.prepare_gse236581_pseudobulk import record, stream_pseudobulk, verify
from validation.analysis.run_q1_gse236581 import independent_verify

REPO = Path(__file__).resolve().parents[2]
WORK = REPO / "validation_outputs/work"
OUTPUT = WORK / "m3a_gse236581_t_substates_prep_20261210"
REFERENCE = WORK / "q04_q07_gse236581_20261203/input"
REFERENCE_SHA256 = "51847b34718c0f82c15460146c581c3d1bcbc6007ea0e2611bc9ed0ec8f90ca7"
RAW = REPO / "validation_outputs/initial_preview_20261005/GSE236581_counts.mtx.gz"
METADATA_KEYS = (
    "cell_metadata",
    "barcodes",
    "features",
    "geo_soft",
    "sample_candidates",
    "study_design",
)
DENOMINATOR = "All captured MajorCellType=T cells per frozen tumor Ident"

# Exact author labels only. Do not infer NK-like identity from a marker suffix.
COARSE = {
    "c01_CD4_Tn_CCR7": "CD4",
    "c02_CD4_Tn_SELL": "CD4",
    "c03_CD4_Tn_NR4A2": "CD4",
    "c04_CD4_Tcm_ANXA1": "CD4",
    "c05_CD4_Tcm_GPR183": "CD4",
    "c06_CD4_Trm_HSPA1A": "CD4",
    "c07_CD4_Th17_CTSH": "CD4",
    "c08_CD4_Tfh_CXCL13_IL6ST": "CD4",
    "c09_CD4_Th1_CXCL13_HAVCR2": "CD4",
    "c10_CD4_Temra_GZMB": "CD4",
    "c11_CD4_Treg_FOXP3": "Treg",
    "c12_CD4_Treg_KLRB1": "Treg",
    "c13_CD4_Treg_TNFRSF9": "Treg",
    "c14_CD4_MT": "CD4",
    "c15_CD8_Tn_CCR7": "CD8",
    "c16_CD8_Tn_SELL": "CD8",
    "c17_CD8_Tcm_GPR183": "CD8",
    "c18_CD8_Tcm_ANXA1": "CD8",
    "c19_CD8_Tem_CMC1": "CD8",
    "c20_CD8_Tem_GZMK": "CD8",
    "c21_CD8_Trm_XCL1": "CD8",
    "c22_CD8_Trm_HSPA1B": "CD8",
    "c23_CD8_Tex_LAYN": "CD8",
    "c24_CD8_Temra_CX3CR1": "CD8",
    "c25_CD8_Temra_TYROBP": "CD8",
    "c26_CD8_MAIT_KLRB1": "CD8",
    "c27_CD8_MAIT_SLC4A10": "CD8",
    "c28_CD8_IEL_CD160": "CD8",
    "c29_T_MKI67": "Proliferating",
    "c30_gdT_TRDV2": "Other_T",
    "c31_DNT": "Other_T",
    "c32_DPT": "Other_T",
}
RULES = {
    "CD4": "Author CD4 except Treg, including CD4_MT",
    "Treg": "Author CD4_Treg, disjoint from CD4",
    "CD8": "Author CD8 including Temra, MAIT and IEL",
    "Proliferating": "Author T_MKI67, no CD4/CD8 reassignment",
    "Other_T": "Author gdT, DNT and DPT, retained separately in fine analysis",
    "Unclassified": "Any unmatched T label, retained verbatim in fine analysis",
}


def map_labels(labels):
    return pd.Index([COARSE.get(label, "Unclassified") for label in labels], name="coarse")


class _HashReader:
    """Forward-only gzip input. Hash the bytes fed to the existing parser."""

    def __init__(self, raw):
        self.raw = raw
        self.digest = hashlib.sha256()
        self.size = 0

    def read(self, size=-1):
        block = self.raw.read(size)
        self.digest.update(block)
        self.size += len(block)
        return block


def stream_substates(
    source, mapping, *, n_states, n_samples, n_genes, nnz, chunksize=2_000_000, progress=None
):
    """Treat (fine state, specimen) as a single row key in the frozen stream."""
    path = Path(source["path"])
    before = path.stat()
    with path.open("rb") as raw:
        reader = _HashReader(raw)
        aggregate, totals, detected, checks = stream_pseudobulk(
            reader,
            sample_index=mapping,
            n_samples=n_states * n_samples,
            n_genes=n_genes,
            expected_entries=nnz,
            chunksize=chunksize,
            progress=progress,
        )
    after = path.stat()
    if (
        reader.size != source["bytes"]
        or reader.size != after.st_size
        or reader.digest.hexdigest() != source["sha256"]
        or (before.st_ino, before.st_mtime_ns) != (after.st_ino, after.st_mtime_ns)
    ):
        raise ValueError("Matrix SHA-256, byte count or source identity mismatch")
    checks.update(sha256=reader.digest.hexdigest(), bytes=reader.size, raw_passes=1)
    return aggregate.reshape(n_states, n_samples, n_genes), totals, detected, checks


def pool_states(fine, groups):
    """Pool each row of the state axis exactly once, including unmatched labels."""
    if len(fine) != len(groups) or not all(groups):
        raise ValueError("Incomplete coarse partition")
    coarse = {}
    for values, group in zip(fine, groups, strict=True):
        if group not in coarse:
            coarse[group] = np.zeros_like(values)
        coarse[group] += values
    return coarse


def check_partition(coarse, expected):
    """Compare every integer element, never just margins or a tolerance."""
    summed = np.zeros_like(expected, dtype=np.int64)
    for block in coarse.values():
        if block.shape != expected.shape or not np.issubdtype(block.dtype, np.integer):
            raise ValueError("Invalid partition dimensions or dtype")
        summed += block
    error = np.abs(summed - expected)
    if error.any():
        raise ValueError(f"Coarse partition mismatch at {np.count_nonzero(error)} positions")
    return {
        "positions": int(error.size),
        "mismatches": 0,
        "max_abs_error": 0,
        "total_umi": int(summed.sum()),
    }


def coverage_tables(matrix, meta, level):
    """Retain observed abundance zeros and evaluate expression coverage by paired minima."""
    summary, detail = [], []
    for group in matrix:
        counts = matrix[group]
        pairs = meta.assign(n=counts).pivot(index="Patient", columns="condition", values="n")
        if set(pairs.columns) != {"Pre", "Post"} or pairs.isna().any().any():
            raise ValueError("Each patient needs exactly one Pre and one Post specimen")
        row = {
            "level": level,
            "group": group,
            "total_cells": int(counts.sum()),
            "pre_cells": int(pairs.Pre.sum()),
            "post_cells": int(pairs.Post.sum()),
            "min_cells": int(counts.min()),
            "median_cells": float(counts.median()),
            "max_cells": int(counts.max()),
            "zero_samples": int(counts.eq(0).sum()),
            "pre_median": float(pairs.Pre.median()),
            "post_median": float(pairs.Post.median()),
            "total_pairs": len(pairs),
            "pairs_present": int(pairs.min(axis=1).gt(0).sum()),
        }
        minima = pairs.min(axis=1)
        for threshold in (20, 50):
            eligible = minima.ge(threshold)
            row[f"samples_ge{threshold}"] = int(counts.ge(threshold).sum())
            row[f"pairs_ge{threshold}"] = int(eligible.sum())
            row[f"patients_ge{threshold}"] = "|".join(pairs.index[eligible])
            pairs[f"eligible_ge{threshold}"] = eligible
        summary.append(row)
        detail.append(pairs.reset_index().assign(level=level, group=group))
    return pd.DataFrame(summary), pd.concat(detail, ignore_index=True)


def export_population(folder, values, meta, genes, n_cells, sources):
    """Write and read back the same table format as the existing all-T handoff."""
    if (
        not np.issubdtype(values.dtype, np.integer)
        or (values < 0).any()
        or values.sum() > 2**53 - 1
    ):
        raise ValueError("Expected nonnegative exact integer counts")
    counts = pd.DataFrame(values, index=meta.index.rename("specimen"), columns=genes)
    md = meta.assign(n_cells=np.asarray(n_cells), library_size=values.sum(axis=1)).reset_index()
    if md.loc[md.n_cells.eq(0), "library_size"].ne(0).any():
        raise ValueError("Zero-cell specimen has nonzero UMI")
    folder.mkdir(parents=True, exist_ok=False)
    write_table(folder / "counts.json", counts)
    write_table(folder / "metadata.json", md)
    pd.testing.assert_frame_equal(read_table(folder / "metadata.json"), md, check_exact=True)
    # Check the entire wide integer table without converting 36,027 columns one at a time.
    table = json.loads((folder / "counts.json").read_bytes())
    names = ["specimen", *genes]
    if (
        table["schema"]["primaryKey"] != ["specimen"]
        or [f["name"] for f in table["schema"]["fields"]] != names
        or [r["specimen"] for r in table["data"]] != list(meta.index)
        or any(list(r) != names for r in table["data"])
    ):
        raise ValueError("Serialized count axes changed")
    restored = np.asarray([list(r.values())[1:] for r in table["data"]])
    np.testing.assert_array_equal(restored, values, strict=True)
    write_json(
        folder / "verification.json",
        {
            "status": "PASS",
            "level": folder.parent.name,
            "group": folder.name,
            "n_samples": len(meta),
            "n_genes": len(genes),
            "n_cells": int(md.n_cells.sum()),
            "library_size": int(md.library_size.sum()),
            "zero_samples": int(md.n_cells.eq(0).sum()),
            "sources": sources,
            "outputs": {p.name: record(p) for p in sorted(folder.glob("*.json"))},
        },
    )
    return restored


def _compare(features, level, omitted=""):
    """One paired contrast and one BH family for this resolution and run."""
    result = compare_composition_features(
        features,
        sample_col="Ident",
        population_col="group",
        condition_col="condition",
        experimental_unit_col="Patient",
        pairing_col="Patient",
        method="paired_t",
        contrasts=[("Pre", "Post")],
        min_samples_per_condition=3,
    )
    if (
        set(result.group) != set(features.group)
        or not result.group.is_unique
        or not result.n_pairs.eq(features.Patient.nunique()).all()
    ):
        raise ValueError("Q03 lost a patient or population")
    # The pre-existing independent Q1 checker expects this column name.
    independent_verify(features.rename(columns={"group": "MajorCellType"}), result, "abundance_clr")
    result.insert(0, "level", level)
    result["omitted_patient"] = omitted
    result["bh_tests"] = int(result.p_value.notna().sum())
    result["bh_significant"] = result.q_value.lt(0.05).where(result.q_value.notna())
    return result


def composition_audit(obs, matrix, level):
    """Run metadata-only Q03. Coverage thresholds never prune the composition universe."""
    obj = ad.AnnData(
        obs=obs[["Ident", "Patient", "condition", level]].rename(columns={level: "group"})
    )
    sensitivity = []
    for pc in (0.5, 0.1, 1.0):
        features = build_composition_features(
            obj,
            sample_col="Ident",
            population_col="group",
            metadata_cols=["Patient", "condition"],
            pseudocount=pc,
            denominator=DENOMINATOR,
        )
        wide = features.pivot(index="Ident", columns="group", values="n_cells")
        pd.testing.assert_frame_equal(wide, matrix, check_names=False, check_exact=True)
        result = _compare(features, level)
        if pc == 0.5:
            primary_features = features.assign(level=level)
            primary = result
            for patient in sorted(obs.Patient.unique()):
                sensitivity.append(
                    _compare(features.loc[features.Patient.ne(patient)], level, patient)
                )
        else:
            sensitivity.append(result)
    return primary_features, primary, pd.concat(sensitivity, ignore_index=True)


def frozen_sources():
    """Pin the verified all-T manifest. The matrix digest is checked only inside the stream."""
    reference = record(REFERENCE / "verification.json")
    if reference["sha256"] != REFERENCE_SHA256:
        raise ValueError("All-T verification manifest changed")
    prior = json.loads(Path(reference["path"]).read_text())
    if prior["status"] != "PASS" or Path(prior["sources"]["counts"]["path"]) != RAW:
        raise ValueError("Expected verified GSE236581 full matrix")
    keys = (
        *METADATA_KEYS,
        "previous_accumulators",
        "preparation_script",
        "metadata_validation_script",
        "pseudobulk_preparation_script",
    )
    sources = {key: prior["sources"][key] for key in keys}
    sources.update(
        all_T_manifest=reference,
        all_T_counts=prior["outputs"]["counts.json"],
        all_T_metadata=prior["outputs"]["metadata.json"],
    )
    for item in sources.values():
        verify(item)
    sources["counts"] = prior["sources"]["counts"]
    sources["substate_preparation_script"] = record(__file__)
    for rel in (
        "validation/analysis/run_q1_gse236581.py",
        "src/scLucid/analysis/composition.py",
        "src/scLucid/analysis/proportion/stats.py",
        "src/scLucid/analysis/scoring.py",
        "src/scLucid/utils/_table_io.py",
        "src/scLucid/research/store.py",
    ):
        sources[rel] = record(REPO / rel)
    return sources


def frozen_cohort(sources):
    """Reuse the exact barcode, GEO and candidate checks. No new specimen selection."""
    cells, genes, _, cohort, inventory = validated_metadata(
        **{key: sources[key]["path"] for key in METADATA_KEYS}
    )
    if (len(genes), len(cells)) != EXPECTED_DIMENSIONS[:2] or int(cohort.sum()) != 144532:
        raise ValueError("Source dimensions or cohort changed")
    symbols = genes[1]
    if not symbols.is_unique or symbols.eq("").any() or not symbols.eq(symbols.str.strip()).all():
        raise ValueError("Expected unique, nonempty gene symbols")
    selected = cohort & cells.MajorCellType.eq("T").to_numpy()
    obs = cells.loc[selected, ["Ident", "Patient", "SubCellType"]].rename(
        columns={"SubCellType": "fine"}
    )
    obs["condition"] = obs.Ident.map(inventory.treatment_stage)
    obs["coarse"] = map_labels(obs.fine)
    meta = obs[["Ident", "Patient", "condition"]].drop_duplicates().set_index("Ident").sort_index()
    if len(obs) != 65612 or len(meta) != 30 or meta.Patient.nunique() != 15:
        raise ValueError("Expected 65,612 T cells from all 15 pairs")
    reference = read_table(sources["all_T_metadata"]["path"]).set_index("Ident")
    pd.testing.assert_frame_equal(meta, reference[["Patient", "condition"]], check_exact=True)
    np.testing.assert_array_equal(obs.Ident.value_counts().loc[meta.index], reference.n_cells)
    counts = read_table(sources["all_T_counts"]["path"])
    if not counts.index.equals(meta.index) or counts.columns.tolist() != symbols.tolist():
        raise ValueError("All-T sample or gene order disagrees with frozen inputs")
    expected = counts.to_numpy()
    if expected.dtype != np.int64 or (expected < 0).any() or expected.sum() > 2**53 - 1:
        raise ValueError("Invalid all-T reference counts")
    np.testing.assert_array_equal(expected.sum(axis=1), reference.library_size)
    return obs, meta, selected, symbols.tolist(), expected


def write_audit(output, obs, meta):
    """Persist all zero-filled matrices, complete-pair rosters, and Q03 runs."""
    matrices, coverage, pairs, features, results, sensitivity = {}, [], [], [], [], []
    for level in ("fine", "coarse"):
        matrix = pd.crosstab(obs.Ident, obs[level]).loc[meta.index].sort_index(axis=1)
        np.testing.assert_array_equal(matrix.sum(axis=1), obs.Ident.value_counts().loc[meta.index])
        matrices[level] = matrix
        meta.join(matrix).to_csv(output / f"{level}_cell_counts.csv")
        summary, roster = coverage_tables(matrix, meta, level)
        coverage.append(summary)
        pairs.append(roster)
        long, primary, checks = composition_audit(obs, matrix, level)
        features.append(long)
        results.append(primary)
        sensitivity.append(checks)
    labels = matrices["fine"].columns
    groups = map_labels(labels)
    pd.DataFrame({"SubCellType": labels, "coarse": groups, "rule": groups.map(RULES)}).to_csv(
        output / "substate_mapping.csv", index=False
    )
    pooled = matrices["fine"].T.groupby(groups).sum().T
    pd.testing.assert_frame_equal(pooled, matrices["coarse"], check_names=False, check_exact=True)
    summary = pd.concat(coverage, ignore_index=True)
    summary.to_csv(output / "substate_coverage.csv", index=False)
    pd.concat(pairs, ignore_index=True).to_csv(output / "pair_coverage.csv", index=False)
    pd.concat(features, ignore_index=True).to_csv(
        output / "q03_composition_features.csv", index=False
    )
    primary = pd.concat(results, ignore_index=True).merge(
        summary, on=["level", "group"], how="left", validate="one_to_one"
    )
    primary.to_csv(output / "q03_composition_results.csv", index=False)
    pd.concat(sensitivity, ignore_index=True).to_csv(output / "q03_sensitivity.csv", index=False)
    return matrices


def aggregate_once(output, sources, obs, selected, matrix, genes):
    """Route only selected cells, then check all barcodes against prior full-library totals."""
    n_states, n_samples = len(matrix.columns), len(matrix)
    states = matrix.columns.get_indexer(obs.fine)
    specimens = matrix.index.get_indexer(obs.Ident)
    if (states < 0).any() or (specimens < 0).any():
        raise ValueError("Unassigned T cell")
    mapping = np.full(len(selected), -1, dtype=np.int32)
    mapping[selected] = states * n_samples + specimens
    assigned = np.bincount(mapping[selected], minlength=n_states * n_samples)
    np.testing.assert_array_equal(assigned.reshape(n_states, n_samples), matrix.to_numpy().T)
    fine, totals, detected, checks = stream_substates(
        sources["counts"],
        mapping,
        n_states=n_states,
        n_samples=n_samples,
        n_genes=len(genes),
        nnz=EXPECTED_DIMENSIONS[2],
        progress=lambda event: print(json.dumps(event), flush=True),
    )
    with np.load(sources["previous_accumulators"]["path"]) as previous:
        np.testing.assert_array_equal(totals, previous["library_umi"])
        np.testing.assert_array_equal(detected, previous["n_features"])
    libraries = np.zeros(n_states * n_samples, dtype=np.int64)
    np.add.at(libraries, mapping[selected], totals[selected])
    np.testing.assert_array_equal(fine.sum(axis=2).ravel(), libraries)
    checks.update(
        barcodes_in_exact_order=len(totals),
        matching_library_totals=len(totals),
        matching_detected_features=len(detected),
        matching_state_libraries=len(libraries),
    )
    # A verified checkpoint allows downstream inspection/export without a second raw pass.
    checkpoint = output / "fine_counts.npz"
    np.savez_compressed(
        checkpoint,
        counts=fine,
        states=matrix.columns.to_numpy(dtype=str),
        samples=matrix.index.to_numpy(dtype=str),
        genes=np.asarray(genes, dtype=str),
    )
    write_json(
        output / "stream_checks.json",
        {
            "stream": checks,
            "sources": sources,
            "checkpoint": record(checkpoint),
        },
    )
    return fine, checks


def prepare(output=OUTPUT):
    """Audit composition and prepare every state, without a coverage or effect screen."""
    output = Path(output).resolve()
    if output.exists():
        raise FileExistsError(f"Refusing to replace existing output: {output}")
    sources = frozen_sources()
    obs, meta, selected, genes, expected = frozen_cohort(sources)
    output.mkdir(parents=True, exist_ok=False)
    protocol = {
        "cohort": "GSE236581 frozen CRC PD-1 monotherapy tumor Pre/Post pairs",
        "denominator": DENOMINATOR,
        "mapping": COARSE,
        "rules": RULES,
        "coverage": "Both specimens >=20 or both >=50. No Q03 filtering. Export every group.",
        "Q03": "Paired t on natural log count+0.5 CLR, Post minus Pre, equal patient weights",
        "multiplicity": "BH over finite tests per resolution and run, q < 0.05",
        "sensitivity": "Repeat with count+0.1 and count+1. Omit each patient once at count+0.5.",
        "limits": "Captured fractions only. Sampling, time and treatment are confounded. No DE.",
        "sources": sources,
    }
    write_json(output / "protocol.json", protocol)
    matrices = write_audit(output, obs, meta)
    print(json.dumps({"Q03": "complete", "T_cells": len(obs), "samples": len(meta)}), flush=True)
    fine, stream = aggregate_once(output, sources, obs, selected, matrices["fine"], genes)
    labels = matrices["fine"].columns
    coarse = pool_states(fine, map_labels(labels))
    check_partition(coarse, expected)
    handoff = {
        **sources,
        "protocol": record(output / "protocol.json"),
        "mapping": record(output / "substate_mapping.csv"),
        "stream_checks": record(output / "stream_checks.json"),
    }
    restored_coarse = {}
    for level, blocks in (("coarse", coarse), ("fine", dict(zip(labels, fine, strict=True)))):
        for group, values in blocks.items():
            restored = export_population(
                output / level / group, values, meta, genes, matrices[level][group], handoff
            )
            if level == "coarse":
                restored_coarse[group] = restored
        print(json.dumps({"exported": level, "groups": len(blocks)}), flush=True)
    partition = check_partition(restored_coarse, expected)
    for key, item in sources.items():
        if key != "counts":
            verify(item)
    report = {
        "status": "PASS",
        "sources": sources,
        "stream": stream,
        "partition": partition,
        "n_cells": len(obs),
        "n_samples": len(meta),
        "n_genes": len(genes),
        "n_patients": int(meta.Patient.nunique()),
        "groups": {level: list(m.columns) for level, m in matrices.items()},
        "Q03": {key: protocol[key] for key in ("Q03", "multiplicity", "sensitivity")},
        "independent_checks": [
            "Coverage and Q03 cell counts match the complete sample-by-label cross-tabulations",
            "Paired estimates, CIs, p-values, BH and pair counts match the independent Q1 checker",
            "Every exported integer count and metadata table read back exactly",
            "Sum of serialized coarse blocks equals all-T counts by specimen and gene",
        ],
        "outputs": {
            p.relative_to(output).as_posix(): record(p)
            for p in sorted(output.rglob("*"))
            if p.is_file()
        },
    }
    manifest = output / "verification.json"
    write_json(manifest, report)
    (output / "verification.sha256").write_text(
        f"{record(manifest)['sha256']}  verification.json\n"
    )
    print(json.dumps({"status": "PASS", "output": str(output), **partition}), flush=True)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=OUTPUT)
    prepare(parser.parse_args().output_dir)
