"""Pairwise within-design sensitivity and exact marginal gene-dropout probabilities.

Complements change-from-baseline metrics; pairwise edges/seeds are dependent,
not independent biological replication. Never selects a replacement gene set.
"""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

from scLucid.tumor.program_annotation import _read_analysis, load_program_reference
from scLucid.tumor.programs import _file_hash

try:
    from validation.tumor.validate_program_stability import match_programs
except ModuleNotFoundError:
    from validate_program_stability import match_programs


def comparison_pairs(runs):
    """All unordered within-design pairs; sampling and optimizer effects separated."""
    pairs = []
    sampling = runs.loc[
        runs.fit_seed.eq(42)
        & runs["mode"].isin(["balanced", "pooled_equal_total", "local_subsample"])
    ]
    for _, group in sampling.groupby(["method", "mode", "budget", "patient"], dropna=False):
        pairs.extend(
            ("sampling", a, b) for a, b in itertools.combinations(sorted(group.case_id), 2)
        )
    optimizer = runs.loc[
        runs.sample_seed.eq(42)
        & (runs["mode"].eq("all_cells") | (runs["mode"].eq("balanced") & runs.budget.eq(250)))
    ]
    for _, group in optimizer.groupby(["method", "mode", "budget"], dropna=False):
        pairs.extend(
            ("optimizer", a, b) for a, b in itertools.combinations(sorted(group.case_id), 2)
        )
    return pairs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    out = args.output
    out.mkdir(parents=True, exist_ok=False)
    runs = pd.read_csv(args.run / "runs.csv")
    genes = pd.read_csv(args.run / "gene_support.csv")
    metadata = runs.set_index("case_id")
    references, projections = {}, {}
    for row in runs.itertuples():
        if row.status == "ok":
            path = args.run / "cases" / row.case_id
            # Replay directories contain projections; references remain in the fit run.
            if not (path / "reference").exists():
                parent = _read_analysis(path / "projection")["manifest"]["parents"]["model_dir"]
                ref_path = Path(parent)
            else:
                ref_path = path / "reference"
            references[row.case_id] = load_program_reference(ref_path)["spectra"]
            projections[row.case_id] = _read_analysis(path / "projection")
    records = []
    for effect, left, right in comparison_pairs(runs):
        info = metadata.loc[left]
        shared = dict(
            effect=effect,
            left_case=left,
            right_case=right,
            method=info.method,
            mode=info["mode"],
            budget=int(info.budget),
            patient=info.patient,
        )
        if left not in references or right not in references:
            records.append(
                {
                    **shared,
                    "status": "non_estimable",
                    "reason": "one_or_both_fits_not_ok",
                    "cosine": np.nan,
                    "top_gene_jaccard": np.nan,
                    "collision": False,
                    "heldout_usage_spearman": np.nan,
                    "max_patient_mean_shift": np.nan,
                }
            )
            continue
        match = match_programs(references[left], references[right])
        patients = projections[left]["cell_audit"].patient_id
        for row in match.to_dict("records"):
            x = projections[left]["usage_fraction"][row["program_id"]]
            y = projections[right]["usage_fraction"][row["matched_program_id"]]
            assert x.index.equals(y.index)
            row.update(
                heldout_usage_spearman=x.corr(y, method="spearman"),
                max_patient_mean_shift=float((x - y).groupby(patients).mean().abs().max()),
            )
            records.append({**shared, **row, "status": "ok"})
    pairwise = pd.DataFrame(records)
    pairwise["pair"] = pairwise.left_case + " / " + pairwise.right_case
    pairwise["passes_descriptive_thresholds"] = (
        pairwise.cosine.ge(0.85) & pairwise.top_gene_jaccard.ge(0.5) & pairwise.status.eq("ok")
    )
    pairwise.to_csv(out / "pairwise.csv", index=False)
    pairwise.groupby(["effect", "method", "mode", "budget", "patient"], dropna=False).agg(
        n_planned_pairs=("pair", "nunique"),
        n_ok_program_matches=("status", lambda x: x.eq("ok").sum()),
        n_pass=("passes_descriptive_thresholds", "sum"),
        median_cosine=("cosine", "median"),
        min_cosine=("cosine", "min"),
        median_jaccard=("top_gene_jaccard", "median"),
        min_usage_spearman=("heldout_usage_spearman", "min"),
        max_patient_mean_shift=("max_patient_mean_shift", "max"),
        n_collisions=("collision", "sum"),
    ).reset_index().to_csv(out / "pairwise_summary.csv", index=False)
    # Exact marginal P(no detected cell) for finite-population uniform sampling.
    full = runs.loc[runs.method.eq("nmf") & runs["mode"].eq("local_full")]
    support = genes.merge(full[["case_id", "patient", "n_fit"]], on="case_id")
    probabilities = []
    for gene, rows in support.groupby("gene_id"):
        sizes, detected = rows.n_fit.to_numpy(), rows.n_detected.to_numpy()
        for budget in [100, 250, 350]:
            probabilities.append(
                dict(
                    gene_id=gene,
                    mode="balanced",
                    budget=budget,
                    probability_unexpressed=float(
                        np.prod(hypergeom.pmf(0, sizes, detected, budget))
                    ),
                )
            )
        probabilities.append(
            dict(
                gene_id=gene,
                mode="pooled_equal_total",
                budget=250,
                probability_unexpressed=float(hypergeom.pmf(0, sizes.sum(), detected.sum(), 500)),
            )
        )
    support.to_csv(out / "discovery_gene_support.csv", index=False)
    pd.DataFrame(probabilities).to_csv(out / "marginal_dropout_probabilities.csv", index=False)
    (out / "analysis.json").write_text(
        json.dumps(
            dict(
                source_sha256={
                    str(Path(__file__).resolve()): _file_hash(__file__),
                    "match_programs_source": _file_hash(
                        Path(__file__).with_name("validate_program_stability.py")
                    ),
                },
                input_sha256={
                    name: _file_hash(args.run / name)
                    for name in ["design.json", "runs.csv", "matches.csv", "gene_support.csv"]
                },
                n_pairs=pairwise.pair.nunique(),
                all_pairs_preserved=True,
                limitations=[
                    "pairwise edges and sampling seeds are dependent, not new patients",
                    "marginal dropout probabilities are exact conditional on discovery data and sampling design; gene events are correlated",
                    "probabilities do not validate malignancy, program stability or independent biology",
                ],
                tables={p.name: _file_hash(p) for p in out.glob("*.csv")},
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
