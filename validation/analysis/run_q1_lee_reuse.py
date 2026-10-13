"""Reuse the unchanged Q1 example on local Lee CRC tumor/normal patient pairs.

This is a project-transfer and arithmetic check, not therapy replication,
independent source authentication, or a biological performance benchmark.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import runpy
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, t, ttest_rel

import scLucid as scl


def record(path):
    path = Path(path).resolve()
    with path.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    return {"path": str(path), "bytes": path.stat().st_size, "sha256": digest}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=Path("data/lee2020.crc.h5ad"))
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    root = args.output_dir.resolve()
    root.mkdir(parents=True, exist_ok=False)
    source = args.input.resolve()
    obj = ad.read_h5ad(source)
    if not obj.obs_names.is_unique or not obj.var_names.is_unique:
        raise ValueError("Unique observation and gene identifiers are required")
    columns = ["sample", "patient", "condition", "cell_type", "cell_id"]
    obs = obj.obs.copy()
    for column in columns:
        if obs[column].isna().any() or obs[column].astype(str).str.strip().isin(["", "nan", "None"]).any():
            raise ValueError(f"Missing {column}")
        obs[column] = obs[column].astype(str)
    if not obs.cell_id.is_unique:
        raise ValueError("Original source cell_id must be unique")
    samples = obs[["sample", "patient", "condition"]].drop_duplicates()
    if samples["sample"].duplicated().any():
        raise ValueError("Sample identifiers must map to one patient and condition")
    n = pd.crosstab(samples.patient, samples.condition).reindex(columns=["normal", "tumor"], fill_value=0)
    eligible = n.eq(1).all(axis=1) & samples.groupby("patient").size().eq(2)
    patients = list(n.index[eligible])
    if len(patients) < 3:
        raise ValueError("At least three complete normal/tumor patient pairs are required")
    samples["included"] = samples.patient.isin(patients)
    samples["reason"] = np.where(samples.included, "exactly_one_normal_and_one_tumor", "incomplete_or_repeated_pair")
    samples.to_csv(root / "sample_selection.csv", index=False)
    score = "GZMA_PRF1_log1p_mean"
    definition = "Mean of log1p(raw gene counts / full-gene library UMI * 10000) for fixed GZMA and PRF1; then mean across author-labeled T cells per sample. Single-cell adaptation, not the original bulk CYT statistic."
    limits = (
        "Observational tumor versus author-labeled adjacent normal within patients; no therapy contrast or healthy control cohort. "
        "Captured-cell fractions are not absolute tissue abundance. Author T cells include NK and unknown subtypes; "
        "the score may reflect subtype composition, not intrinsic T-cell state or killing. Epithelial cells are not verified malignant cells. "
        "Local source metadata reports GSE132465/PMID32451460; identity against official matrices has not been independently verified."
    )
    frozen = {
        "input": record(source), "source_identity": "LOCAL_H5AD_ONLY_NOT_INDEPENDENTLY_AUTHENTICATED",
        "input_cells": obj.n_obs, "patients": patients, "selection": "Exactly one normal and one tumor specimen per patient; no score/effect selection",
        "score": definition, "genes": ["GZMA", "PRF1"], "population": "T cells",
        "reference": "normal", "target": "tumor", "min_cells": 20, "min_pairs": 3,
        "pseudocount": 0.5, "multiplicity": "One joint BH family of all finite population x abundance/state contrasts from the unchanged Q1 example",
        "limitations": limits, "biological_replication": False,
    }
    (root / "frozen_design.json").write_text(json.dumps(frozen, indent=2) + "\n")
    scl.utils.assert_raw_counts(obj.layers["counts"])
    totals = np.asarray(obj.layers["counts"].sum(axis=1)).ravel()
    if (totals <= 0).any():
        raise ValueError("Positive full-gene libraries are required")
    selected = obs.patient.isin(patients).to_numpy()
    obs = obs.loc[selected].copy()
    counts = obj[:, ["GZMA", "PRF1"]].layers["counts"][selected].copy()
    gene_counts = counts.toarray() if hasattr(counts, "toarray") else np.asarray(counts)
    obs["full_library_umi"] = totals[selected]
    obs[score] = np.log1p(gene_counts / totals[selected, None] * 10000).mean(axis=1)
    obs.loc[~obs.cell_type.eq("T cells"), score] = np.nan
    prepared = ad.AnnData(X=counts, obs=obs, var=obj.var.loc[["GZMA", "PRF1"]].copy())
    prepared.uns["representation_contract"] = "Two raw gene count columns only; full_library_umi is computed before subsetting. This is a Q1 score input, not a QC/preprocessing input. No standard counts layer."
    prepared_path = root / "reviewed_score_input.h5ad"
    prepared.write_h5ad(prepared_path, compression="gzip")
    spec = {
        "question": "How do captured-cell composition and a fixed cytolytic-expression proxy differ between paired CRC tumor and adjacent-normal samples?",
        "input_path": str(prepared_path),
        "provenance": {
            "source": "Local Lee 2020 CRC H5AD; source metadata reports GSE132465/PMID32451460",
            "assay": "Author-processed scRNA UMI counts in local H5AD",
            "annotation": "Unchanged author cell_type; includes NK and unknown subtypes in T cells",
            "evidence_role": "Distinct-project reuse of unchanged Q1 entrypoint and independent numeric checks",
            "design_limitations": limits, "score_definitions": {score: definition},
        },
        "design": {
            "sample_col": "sample", "population_col": "cell_type", "condition_col": "condition",
            "experimental_unit_col": "patient", "pairing_col": "patient", "method": "paired_t",
            "contrasts": [["normal", "tumor"]], "score_keys": [score], "min_samples_per_condition": 3,
        },
        "features": {"min_cells": 20, "pseudocount": 0.5, "denominator": "All six author major populations in the retained paired normal/tumor samples"},
    }
    spec_path = root / "q1_spec.json"
    spec_path.write_text(json.dumps(spec, indent=2) + "\n")
    output = root / "q1_results"
    env = {key: os.environ.get(key) for key in ["SCLUCID_Q1_SPEC", "SCLUCID_Q1_OUT"]}
    example = Path(__file__).resolve().parents[2] / "examples/02_key_api/q1_composition_state.py"
    try:
        os.environ["SCLUCID_Q1_SPEC"], os.environ["SCLUCID_Q1_OUT"] = str(spec_path), str(output)
        runpy.run_path(str(example), run_name="__main__")
    finally:
        for key, value in env.items():
            if value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = value
    # Independent formulas start from input observations, not package feature tables.
    features = pd.read_csv(output / "population_features.csv")
    abundance = pd.crosstab(obs["sample"], obs.cell_type)
    actual = features.pivot(index="sample", columns="cell_type", values="n_cells")
    pd.testing.assert_frame_equal(actual, abundance, check_dtype=False)
    clr = np.log(abundance + 0.5)
    clr = clr.sub(clr.mean(axis=1), axis=0)
    np.testing.assert_allclose(features.pivot(index="sample", columns="cell_type", values="abundance_clr"), clr, atol=1e-12)
    state = obs.groupby(["sample", "cell_type"])[score].mean().reindex(abundance.stack().index)
    state[abundance.stack() < 20] = np.nan
    actual_state = features.set_index(["sample", "cell_type"])[score]
    np.testing.assert_allclose(actual_state, state.reindex(actual_state.index), equal_nan=True, atol=1e-12)
    effects = pd.read_csv(output / "abundance_state_effects.csv")
    reference_p = []
    sample_info = samples.loc[samples.included].set_index("sample")
    for row in effects.itertuples():
        values = clr[row.group] if row.score == "abundance_clr" else state.xs(row.group, level="cell_type")
        frame = sample_info.join(values.rename("value"))
        pairs = frame.pivot(index="patient", columns="condition", values="value").dropna()
        if len(pairs) < 3:
            assert row.status == "insufficient_pairs" and pd.isna(row.p_value) and pd.isna(row.q_value)
            reference_p.append(np.nan)
            continue
        delta = pairs.tumor - pairs.normal
        mean = delta.mean()
        margin = t.ppf(0.975, len(delta) - 1) * delta.std(ddof=1) / np.sqrt(len(delta))
        p = ttest_rel(pairs.tumor, pairs.normal).pvalue
        np.testing.assert_allclose([row.difference, row.ci_low, row.ci_high, row.p_value], [mean, mean - margin, mean + margin, p], rtol=1e-10, atol=1e-12)
        assert row.status == "ok" and row.n_pairs == len(pairs)
        reference_p.append(p)
    reference_p = np.asarray(reference_p)
    finite = np.isfinite(reference_p)
    np.testing.assert_allclose(effects.loc[finite, "q_value"], false_discovery_control(reference_p[finite]), rtol=1e-10, atol=1e-12)
    verification = {
        "status": "PASS", "scope": "Distinct-project reuse and independent arithmetic; no biological validation claim",
        "cells": len(obs), "patients": len(patients), "samples": obs["sample"].nunique(),
        "populations": list(abundance.columns), "reported_effect_rows": len(effects), "finite_joint_BH_tests": int(finite.sum()),
        "checks": ["sample_pair_selection", "raw_counts_contract", "counts", "CLR", "sample_score_means", "all_primary_effect_CI_p_q", "non_estimable_rows_retained"],
        "limitations": limits, "sources": [record(__file__), record(example), record(source)],
        "outputs": [record(p) for p in sorted(root.rglob("*")) if p.is_file()],
    }
    (root / "verification.json").write_text(json.dumps(verification, indent=2) + "\n")
    print(json.dumps({k: v for k, v in verification.items() if k not in {"sources", "outputs"}}, indent=2))


if __name__ == "__main__":
    main()
