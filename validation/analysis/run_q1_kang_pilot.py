"""Replay Q1 on a local public Kang PBMC technical control, not a tumor benchmark.

Use only batch2 demuxlet singlets with known donor/condition/author cell type.
The prespecified state measurement is ISG15 log1p(count / full library * 1e4).
Capture and condition coincide, so this run cannot separate a treatment effect
from capture effects. It verifies execution and numeric agreement only.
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
from scipy.stats import t, ttest_rel

import scLucid as scl


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=Path("data/kang2018.pbmc.h5ad"))
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    root = args.output_dir.resolve()
    root.mkdir(parents=True, exist_ok=False)
    source = args.input.resolve()
    obj = ad.read_h5ad(source)
    original_cells = obj.n_obs
    mask = (
        obj.obs["batch_group"].eq("batch2")
        & obj.obs["demuxlet_multiplets"].eq("singlet")
        & obj.obs["condition"].isin(["ctrl", "stim"])
    )
    for key in ["donor", "cell_type"]:
        text = obj.obs[key].astype(str).str.strip()
        mask &= obj.obs[key].notna() & ~text.isin(["", "nan", "None", "NA", "<NA>"])
    obj = obj[mask].copy()
    for key in ["donor", "condition", "cell_type"]:
        obj.obs[key] = obj.obs[key].astype(str)
    obj.obs["donor_condition"] = obj.obs["donor"] + "::" + obj.obs["condition"]
    # This single gene was chosen before looking at its effects, not ranked from DE.
    scl.utils.assert_raw_counts(obj.layers["counts"])
    totals = np.asarray(obj.layers["counts"].sum(axis=1)).ravel()
    if (totals <= 0).any() or "ISG15" not in obj.var_names:
        raise ValueError("Positive full-library counts and the prespecified ISG15 feature are required")
    gene_counts = obj[:, ["ISG15"]].layers["counts"]
    if hasattr(gene_counts, "toarray"):
        gene_counts = gene_counts.toarray()
    obj.obs["ISG15_log1p"] = np.log1p(np.asarray(gene_counts).ravel() / totals * 1e4)
    source_digest = hashlib.sha256()
    with source.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            source_digest.update(chunk)
    selection = {
        "input_path": str(source), "input_sha256": source_digest.hexdigest(),
        "input_cells": original_cells, "retained_cells": obj.n_obs,
        "rule": "batch_group=batch2; demuxlet_multiplets=singlet; condition in ctrl/stim; known donor/cell_type",
        "source": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583",
        "paper": "https://pubmed.ncbi.nlm.nih.gov/29227470/",
        "legacy_metadata_discrepancy": "Local ingest metadata previously recorded PMID 29490908; verified source is 29227470. Original file was not rewritten.",
        "score": "ISG15: log1p(raw counts / full-gene library sum * 10000); no gene selection by observed effect",
        "capture_condition_counts": pd.crosstab(obj.obs["sample"], obj.obs["condition"]).to_dict(),
    }
    (root / "preparation.json").write_text(json.dumps(selection, indent=2) + "\n")
    prepared = root / "reviewed_input.h5ad"
    scl.utils.write_h5ad_safe(obj, prepared)
    spec = {
        "question": "How do captured PBMC composition and within-population ISG15 differ between ctrl and stim captures in paired donors?",
        "input_path": str(prepared),
        "provenance": {
            "source": selection["source"], "assay": "10x scRNA UMI, author-supplied batch2 annotations",
            "annotation": "cell_type in the local GSE96583 ingest; author annotation is a reference, not independent truth",
            "evidence_role": "non-tumor real-data execution control; no scientific performance or superiority claim",
            "design_limitations": "Capture 2.1=ctrl and 2.2=stim. These estimates describe the combined condition/capture contrast; they do not isolate treatment causality. Captured-cell fractions are not absolute tissue abundance. No independent test cohort is used.",
            "score_definitions": {"ISG15_log1p": selection["score"]},
        },
        "design": {
            "sample_col": "donor_condition", "population_col": "cell_type",
            "condition_col": "condition", "experimental_unit_col": "donor",
            "pairing_col": "donor", "method": "paired_t", "contrasts": [["ctrl", "stim"]],
            "score_keys": ["ISG15_log1p"], "min_samples_per_condition": 3,
        },
        "features": {
            "min_cells": 20, "pseudocount": 0.5,
            "denominator": "all batch2 singlets with known donor and author cell_type in this reviewed input",
        },
    }
    spec_path = root / "q1_spec.json"
    spec_path.write_text(json.dumps(spec, indent=2) + "\n")
    output = root / "q1_results"
    environment = {key: os.environ.get(key) for key in ["SCLUCID_Q1_SPEC", "SCLUCID_Q1_OUT"]}
    try:
        os.environ["SCLUCID_Q1_SPEC"], os.environ["SCLUCID_Q1_OUT"] = str(spec_path), str(output)
        example = Path(__file__).resolve().parents[2] / "examples/02_key_api/q1_composition_state.py"
        runpy.run_path(str(example), run_name="__main__")
    finally:
        for key, value in environment.items():
            if value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = value
    # Independent arithmetic checks on the saved tables, not a biological gold standard.
    table = pd.read_csv(output / "population_features.csv")
    counts = pd.crosstab(obj.obs["donor_condition"].astype(str), obj.obs["cell_type"].astype(str))
    observed = table.pivot(index="donor_condition", columns="cell_type", values="n_cells")
    pd.testing.assert_frame_equal(observed, counts, check_dtype=False)
    expected_clr = np.log(counts + 0.5)
    expected_clr = expected_clr.sub(expected_clr.mean(axis=1), axis=0)
    np.testing.assert_allclose(
        table.pivot(index="donor_condition", columns="cell_type", values="abundance_clr"),
        expected_clr, atol=1e-12,
    )
    expected_scores = obj.obs.groupby(["donor_condition", "cell_type"])["ISG15_log1p"].mean()
    expected_scores[counts.stack() < 20] = np.nan
    actual_scores = table.set_index(["donor_condition", "cell_type"])["ISG15_log1p"]
    np.testing.assert_allclose(actual_scores.sort_index(), expected_scores.reindex(actual_scores.index).sort_index(), equal_nan=True)
    # A fixed population, not the most significant row, checks the final paired estimand.
    paired = table.loc[table.cell_type.eq("B cells")].pivot(
        index="donor", columns="condition", values="ISG15_log1p"
    ).dropna()
    if len(paired) < 3:
        raise ValueError("The prespecified B-cell numeric check lacks three complete pairs")
    delta = paired["stim"] - paired["ctrl"]
    mean = delta.mean()
    margin = t.ppf(0.975, len(delta) - 1) * delta.std(ddof=1) / np.sqrt(len(delta))
    expected_p = ttest_rel(paired["stim"], paired["ctrl"]).pvalue
    effects = pd.read_csv(output / "abundance_state_effects.csv")
    effect = effects.loc[effects.group.eq("B cells") & effects.score.eq("ISG15_log1p")].iloc[0]
    np.testing.assert_allclose(
        effect[["difference", "ci_low", "ci_high", "p_value"]].to_numpy(float),
        [mean, mean - margin, mean + margin, expected_p], rtol=1e-10, atol=1e-12,
    )
    verification = {
        "status": "PASS", "scope": "real-data execution and numeric agreement only",
        "cells": obj.n_obs, "donors": obj.obs.donor.nunique(),
        "checks": ["independent_cell_counts", "independent_CLR", "independent_score_means", "independent_B_cell_paired_effect_CI_p"],
        "treatment_causality": "NOT_IDENTIFIABLE_SEPARATELY_FROM_CAPTURE",
        "tumor_performance": "NOT_EVALUATED",
    }
    (root / "verification.json").write_text(json.dumps(verification, indent=2) + "\n")
    print(json.dumps(verification, indent=2))


if __name__ == "__main__":
    main()
