"""Replay the bounded Moncada N1 engineering acceptance, not biological validation.

Example (with scLucid[programs] installed):
    python validation/tumor/validate_malignant_programs.py --output validation_outputs/nmf_n1_run
    python validation/tumor/validate_malignant_programs.py --output validation_outputs/nmf_n1_run --resume
"""

from __future__ import annotations

import argparse
import json
import resource
import sys
from pathlib import Path

import anndata as ad
import matplotlib
import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.utils.sparsefuncs import mean_variance_axis
from threadpoolctl import threadpool_limits

from scLucid.tumor.programs import _file_hash, run_malignant_programs

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=Path("data/moncada2020.pdac.h5ad"))
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    from cnmf.cnmf import compute_tpm, get_highvar_genes_sparse

    root = args.output.resolve()
    root.mkdir(parents=True, exist_ok=True)
    a = ad.read_h5ad(args.input)
    selected = a.obs["sample"].eq("PDAC-A") & a.obs["cell_type"].isin(
        ["Cancer clone A", "Cancer clone B"]
    )
    counts = sparse.csr_matrix(a.layers["counts"][selected.to_numpy()], dtype=float)
    expressed = np.asarray(counts.sum(axis=0)).ravel() > 0
    _, count_var = mean_variance_axis(counts, axis=0)
    eligible_genes = expressed & (count_var > 0)
    discovery = ad.AnnData(
        counts[:, eligible_genes], var=pd.DataFrame(index=a.var_names[eligible_genes])
    )
    # Feature selection sees PDAC-A only, never PDAC-B or clinical outcomes.
    tpm = compute_tpm(discovery)
    highvar, _ = get_highvar_genes_sparse(tpm.X, numgenes=500)
    genes = list(discovery.var_names[highvar.high_var.to_numpy()])
    source_hash = _file_hash(args.input)
    design = {
        "schema_version": 1,
        "input": str(args.input.resolve()),
        "input_sha256": source_hash,
        "sample_id": "PDAC-A",
        "patient_id": "PDAC-A",
        "selection": ["Cancer clone A", "Cancer clone B"],
        "selection_status": "author annotations; classifier accuracy not verified",
        "source_identity": "local H5AD hash verified; official matrix identity unverified",
        "n_selected": int(selected.sum()),
        "genes": genes,
        "feature_selection": "author cNMF 1.7.1 TPM/Fano HVG; 500; positive count variance; PDAC-A only",
        "ranks": [2, 3, 4],
        "selected_rank": 3,
        "rank_reason": "fixed engineering pilot; not a biological optimum",
        "cnmf_version": "1.7.1",
        "cnmf_restarts": 100,
        "max_iter": 1000,
        "density_threshold": 0.5,
        "seed": 42,
        "threads": 1,
        "dataset_roles": {
            "Moncada": "two-patient development cohort; PDAC-A N1 run; PDAC-B untouched",
            "Lee CRC": "distinct-project reuse candidate; explicit malignant review still required",
            "independent_validation": "unassigned; no transport/recurrence claim",
        },
        "overlap_audit": "Moncada A/B are distinct local patient IDs in one study; no independent study overlap audit completed",
        "resource_budget": "one specimen, 500 discovery genes, ranks 2/3/4, 100 restarts per rank, one BLAS thread",
        "acceptance": {
            "finite_nonnegative_factors": True,
            "usage_row_sum_tolerance": 1e-8,
            "retained_cell_ids": "exact selected labels minus zero libraries",
            "replay_rtol": 1e-6,
            "replay_atol": 1e-8,
            "scientific_validity": "not assessed",
        },
    }
    design_path = root / "design.json"
    if design_path.exists():
        if json.loads(design_path.read_text()) != design:
            raise ValueError("Pilot design changed: use a new output directory")
    else:
        design_path.write_text(json.dumps(design, indent=2))
    summaries = {}
    with threadpool_limits(limits=1):
        for method in ("nmf", "cnmf"):
            out = run_malignant_programs(
                a,
                sample_key="sample",
                sample_id="PDAC-A",
                patient_key="patient",
                malignant_key="cell_type",
                species="human",
                assay="scRNA-seq",
                malignant_labels=design["selection"],
                genes=genes,
                ranks=design["ranks"],
                selected_rank=3,
                selection_note=design["selection_status"],
                counts_provenance=f"{args.input.resolve()} sha256={source_hash}; author-filtered counts",
                rank_selection_reason=design["rank_reason"],
                output_dir=root / method,
                method=method,
                min_cells=30,
                resume=args.resume,
            )
            for key in ("usage", "spectra"):
                assert np.isfinite(out[key]).all().all() and (out[key] >= 0).all().all()
            np.testing.assert_allclose(out["usage_fraction"].sum(axis=1), 1, atol=1e-8)
            assert set(out["usage"].index) == set(a.obs_names[selected])
            assert out["diagnostics"].restarts_completed.eq(100 if method == "cnmf" else 1).all()
            assert out["programs"].recurrence_status.eq("not_assessed").all()
            out["diagnostics"].to_csv(root / f"{method}_diagnostics.csv", index=False)
            fig, axes = plt.subplots(1, 2, figsize=(8, 3))
            axes[0].plot(
                out["diagnostics"]["rank"], out["diagnostics"].squared_error_scaled_counts, "o-"
            )
            axes[0].set(xlabel="Rank", ylabel="Squared reconstruction error")
            axes[1].plot(
                out["diagnostics"]["rank"], out["diagnostics"].filtered_component_silhouette, "o-"
            )
            axes[1].set(xlabel="Rank", ylabel="Filtered component silhouette", ylim=(-1, 1))
            if method == "nmf":
                axes[1].text(
                    0.5, 0.5, "No restart consensus", transform=axes[1].transAxes, ha="center"
                )
            fig.tight_layout()
            fig.savefig(root / f"{method}_rank_diagnostics.png", dpi=140)
            plt.close(fig)
            summaries[method] = {
                "run_hash": out["manifest"]["run_hash"],
                "manifest": str(root / method / "manifest.json"),
                "n_cells": len(out["usage"]),
                "n_discovery_genes": len(out["spectra"].columns),
                "n_programs": len(out["spectra"]),
                "diagnostic_status": out["diagnostics"].status.tolist(),
                "grid_factorization_convergence_warnings": out["manifest"].get(
                    "grid_factorization_convergence_warnings", 0
                ),
                "seconds": out["manifest"]["seconds"],
            }
    record = {
        "status": "PASS_SAVED_ARTIFACT_RELOAD" if args.resume else "PASS_EXECUTION_ONLY",
        "resumed": args.resume,
        "design_sha256": _file_hash(design_path),
        "runs": summaries,
        "process_peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        * (1 if sys.platform == "darwin" else 1024),
        "limitations": [
            "author labels are not validated malignancy truth",
            "one local specimen; not independent biological validation",
            "rank fixed for engineering acceptance",
            "N2-N5 not executed; no meta-program/clinical claims",
        ],
    }
    (root / ("replay.json" if args.resume else "execution.json")).write_text(
        json.dumps(record, indent=2)
    )
    print(json.dumps(record, indent=2))


if __name__ == "__main__":
    main()
