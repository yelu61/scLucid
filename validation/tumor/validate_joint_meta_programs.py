"""Bounded N2/N3 Moncada engineering acceptance with frozen design and sensitivities."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.optimize import linear_sum_assignment
from sklearn.utils.sparsefuncs import mean_variance_axis
from threadpoolctl import threadpool_limits

from scLucid.tumor.meta_programs import derive_meta_programs
from scLucid.tumor.programs import _file_hash, load_program_run, run_malignant_programs
from scLucid.tumor.programs_joint import project_malignant_programs, run_joint_malignant_programs


def select_genes(counts, names):
    from cnmf.cnmf import compute_tpm, get_highvar_genes_sparse

    _, variance = mean_variance_axis(counts, axis=0)
    keep = variance > 0
    a = ad.AnnData(counts[:, keep], var=pd.DataFrame(index=names[keep]))
    stats, _ = get_highvar_genes_sparse(compute_tpm(a).X, numgenes=500)
    return list(a.var_names[stats.high_var.to_numpy()])


def compare_bases(left, right):
    genes = left["spectra"].columns.intersection(right["spectra"].columns)

    def vectors(run):
        values = (
            run["spectra"]
            .loc[:, genes]
            .mul(run["feature_scaling"].loc[genes, "count_sd_ddof1"], axis=1)
            .to_numpy()
        )
        return values / np.linalg.norm(values, axis=1)[:, None]

    similarities = vectors(left) @ vectors(right).T
    i, j = linear_sum_assignment(-similarities)
    return {"common_genes": len(genes), "matched_cosines": similarities[i, j].tolist()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=Path("data/moncada2020.pdac.h5ad"))
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    root = args.output.resolve()
    root.mkdir(parents=True, exist_ok=False)
    a = ad.read_h5ad(args.input)
    labels = ["Cancer clone A", "Cancer clone B"]
    malignant = a.obs.cell_type.isin(labels)
    patients = ["PDAC-A", "PDAC-B"]
    counts = sparse.csr_matrix(a.layers["counts"], dtype=float)
    rng = np.random.default_rng(42)
    training = []
    variable_in_all = np.ones(a.n_vars, dtype=bool)
    loo_genes = {}
    for patient in patients:
        subset = malignant & a.obs.patient.eq(patient)
        ids = sorted(a.obs_names[subset])
        training.extend(sorted(rng.choice(ids, 250, replace=False)))
        _, variance = mean_variance_axis(counts[subset.to_numpy()], axis=0)
        variable_in_all &= variance > 0
        # The LOO feature selection sees only the patient retained for training.
        loo_genes[patient] = select_genes(counts[subset.to_numpy()], a.var_names)
    joint_genes = select_genes(
        counts[a.obs_names.get_indexer(training)][:, variable_in_all], a.var_names[variable_in_all]
    )
    design = {
        "input": str(args.input.resolve()),
        "input_sha256": _file_hash(args.input),
        "patients": patients,
        "selection": labels,
        "selected_cells": int(malignant.sum()),
        "cells_per_patient": 250,
        "joint_genes": joint_genes,
        "loo_genes": loo_genes,
        "ranks": [2, 3, 4],
        "selected_rank": 3,
        "cnmf_restarts": 100,
        "discovery_seed": 42,
        "resampling_seed": 43,
        "meta_similarity_thresholds": [0.75, 0.85, 0.95],
        "within_patient_similarity": 0.95,
        "min_patient_support": 2,
        "meta_gene_coverage": 0.8,
        "top_n": 50,
        "projection": "frozen gene SD and count-space basis; full measured gene coverage",
        "scope": "both patients are development data; LOO genes refitted within retained patient; no external validation",
        "selection_limit": "author labels; independent malignancy accuracy/source authenticity unverified",
        "rank_reason": "fixed engineering pilot, not biological optimum",
    }
    (root / "design.json").write_text(json.dumps(design, indent=2))
    common = dict(
        sample_key="sample",
        patient_key="patient",
        malignant_key="cell_type",
        malignant_labels=labels,
        species="human",
        assay="scRNA-seq",
    )
    fit_options = dict(
        genes=joint_genes,
        selection_note=design["selection_limit"],
        counts_provenance=f"local counts sha256={design['input_sha256']}",
        ranks=design["ranks"],
        selected_rank=3,
        rank_selection_reason=design["rank_reason"],
        min_cells=30,
    )
    record = {"scope": design["scope"], "joint": {}, "meta": {}, "loo": {}}
    with threadpool_limits(limits=1):
        for method in ["nmf", "cnmf"]:
            joint = run_joint_malignant_programs(
                a,
                **common,
                **fit_options,
                method=method,
                discovery_patients=patients,
                cells_per_patient=250,
                output_dir=root / f"joint_{method}",
            )
            assert joint["eligibility"].n_fit.to_dict() == {"PDAC-A": 250, "PDAC-B": 250}
            assert len(joint["projection"]["usage"]) == 635
            assert set(joint["fit"]["usage"].index) == set(training)
            joint["projection"]["patient_summary"].to_csv(
                root / f"{method}_patient_summary.csv", index=False
            )
            record["joint"][method] = {
                "n_fit": 500,
                "n_projected": 635,
                "diagnostics": json.loads(joint["fit"]["diagnostics"].to_json(orient="records")),
            }
            local_dirs = []
            for patient in patients:
                directory = root / f"local_{method}_{patient}"
                run_malignant_programs(
                    a,
                    **common,
                    **fit_options,
                    method=method,
                    sample_id=patient,
                    output_dir=directory,
                )
                local_dirs.append(directory)
            record["meta"][method] = {}
            for threshold in design["meta_similarity_thresholds"]:
                result = derive_meta_programs(
                    local_dirs,
                    output_dir=root / f"meta_{method}_{threshold}",
                    similarity_threshold=threshold,
                )
                assert len(result["membership"]) == 6
                assert result["candidates"].n_patients.max() <= 2
                record["meta"][method][str(threshold)] = (
                    result["candidates"].status.value_counts().to_dict()
                )
            if method == "cnmf":
                for name, extra in [
                    ("unbalanced", {"balanced": False}),
                    ("resampled", {"random_state": 43}),
                ]:
                    other = run_joint_malignant_programs(
                        a,
                        **common,
                        **fit_options,
                        method=method,
                        discovery_patients=patients,
                        cells_per_patient=250,
                        output_dir=root / name,
                        **extra,
                    )
                    record[name] = {
                        "n_fit_by_patient": other["eligibility"].n_fit.to_dict(),
                        "basis_comparison": compare_bases(joint["fit"], other["fit"]),
                    }
                for train_patient in patients:
                    heldout = [p for p in patients if p != train_patient][0]
                    directory = root / f"loo_train_{train_patient}"
                    options = dict(fit_options, genes=loo_genes[train_patient])
                    local = run_malignant_programs(
                        a,
                        **common,
                        **options,
                        method=method,
                        sample_id=train_patient,
                        output_dir=directory,
                    )
                    projection = project_malignant_programs(
                        a[a.obs.patient.eq(heldout)].copy(),
                        **common,
                        model_dir=directory,
                        output_dir=root / f"loo_project_{heldout}",
                        min_cells=30,
                    )
                    assert not projection["cell_audit"].is_training_cell.any()
                    record["loo"][heldout] = {
                        "training_patient": train_patient,
                        "n_projected": len(projection["usage"]),
                        "median_relative_residual": float(
                            projection["cell_audit"].relative_reconstruction_error.median()
                        ),
                        "basis_comparison": compare_bases(joint["fit"], local),
                    }
        # Load and verify every real fit artifact; fresh-process replay is separate.
        model_dirs = sorted({p.parent for p in root.rglob("manifest.json")})
        for directory in model_dirs:
            load_program_run(directory)
    record["status"] = "PASS_N2_N3_ENGINEERING_ONLY"
    record["source_sha256"] = {
        str(p): _file_hash(p)
        for p in [
            Path(__file__),
            Path("src/scLucid/tumor/programs.py"),
            Path("src/scLucid/tumor/programs_joint.py"),
            Path("src/scLucid/tumor/meta_programs.py"),
        ]
    }
    record["limitations"] = [
        "two development patients; no independently validated recurrent program",
        "local gene sets for meta comparison are shared discovery features",
        "LOO has one training patient; distinct from two-patient joint training",
        "patient/site/batch biology cannot be disentangled from two patients",
        "N4/N5 annotation and independent validation not run",
    ]
    (root / "execution.json").write_text(json.dumps(record, indent=2, allow_nan=False))
    print(
        json.dumps(
            {"status": record["status"], "meta": record["meta"], "loo": record["loo"]}, indent=2
        )
    )


if __name__ == "__main__":
    main()
