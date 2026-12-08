"""Experimental patient-balanced discovery and frozen-basis projection (N2).

Joint factors remain cohort programs, not independently recurrent meta-programs.
The N1 engine is reused on a private pooled training object. Original biological
identities and sampling decisions are retained outside that engine object.
"""

from __future__ import annotations

import importlib.metadata
import warnings
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.decomposition import non_negative_factorization
from sklearn.exceptions import ConvergenceWarning

from ..utils import _table_io
from ..utils.helpers import _matrix_fingerprint, assert_raw_counts
from .programs import (
    _feature_divisors,
    _file_hash,
    _integer,
    _write_json,
    load_program_run,
    run_malignant_programs,
)

__all__ = ["run_joint_malignant_programs", "project_malignant_programs"]


def _population(adata, sample_key, patient_key, malignant_key, malignant_labels, layer):
    keys = [sample_key, patient_key, malignant_key]
    if len(set(keys)) != 3 or not set(keys).issubset(adata.obs):
        raise ValueError("Require distinct existing sample, patient and malignant keys")
    if (
        adata.isbacked
        or adata.n_obs == 0
        or adata.n_vars == 0
        or not adata.obs_names.is_unique
        or not adata.var_names.is_unique
    ):
        raise ValueError("Require nonempty in-memory data with unique cell/gene IDs")
    if layer not in adata.layers:
        raise ValueError("Missing explicit counts layer")
    labels = adata.obs[malignant_key]
    if pd.api.types.is_bool_dtype(labels.dtype):
        if malignant_labels is not None:
            raise ValueError("Boolean annotation does not accept malignant_labels")
        selected = labels.fillna(False).to_numpy(dtype=bool)
    else:
        if (
            not isinstance(malignant_labels, list)
            or not malignant_labels
            or any(not isinstance(v, str) or not v.strip() for v in malignant_labels)
            or len(set(malignant_labels)) != len(malignant_labels)
        ):
            raise ValueError("Non-boolean annotation requires explicit unique malignant_labels")
        selected = labels.isin(malignant_labels).to_numpy()
    for key in [sample_key, patient_key]:
        if not all(isinstance(v, str) and bool(v.strip()) for v in adata.obs.loc[selected, key]):
            raise ValueError("Selected malignant cells require complete string sample/patient IDs")
    mapping = adata.obs.loc[selected, [sample_key, patient_key]].drop_duplicates()
    if mapping[sample_key].duplicated().any():
        raise ValueError("Each specimen must belong to exactly one patient")
    counts = sparse.csr_matrix(adata.layers[layer], dtype=np.float64)
    assert_raw_counts(counts, layer)
    library = np.asarray(counts.sum(axis=1)).ravel()
    audit = adata.obs[[sample_key, patient_key]].copy()
    audit.columns = ["sample_id", "patient_id"]
    audit.index.name = "cell_id"
    audit["status"] = np.where(
        labels.isna(),
        "missing_label",
        np.where(~selected, "not_selected", np.where(library > 0, "eligible", "zero_library")),
    )
    return counts, selected, selected & (library > 0), audit


def _save_tables(root, tables, settings, parents):
    """Write a small analysis record; callers own computation and directory lifecycle."""
    names = {}
    for key, table in tables.items():
        name = f"{key}.json"
        _table_io.write_table(root / name, table)
        names[key] = name
    record = {
        "settings": settings,
        "parents": parents,
        "tables": names,
        "artifacts": {name: _file_hash(root / name) for name in names.values()},
        "source_sha256": _file_hash(__file__),
        "table_io_source_sha256": _file_hash(_table_io.__file__),
    }
    _write_json(root / "analysis.json", record)
    return record


def project_malignant_programs(
    adata: ad.AnnData,
    *,
    model_dir: str | Path,
    sample_key: str,
    patient_key: str,
    malignant_key: str,
    species: str,
    assay: str,
    output_dir: str | Path,
    allow_assay_mismatch: bool = False,
    assay_transfer_reason: str | None = None,
    malignant_labels: list[str] | None = None,
    layer: str = "counts",
    min_gene_coverage: float = 1.0,
    min_spectrum_coverage: float = 1.0,
    max_relative_error: float | None = None,
    min_cells: int = 20,
    max_iter: int = 2000,
    tol: float = 1e-6,
) -> dict:
    """Project selected cells without refitting the training basis or gene SD.

    Read a verified N1/joint engine model or an N4 frozen reference from disk.
    N4 references use relative count-space spectra and unit gene scaling; their
    exposures are distinct from N1 scaled-count exposures. Missing genes are never
    imputed as zero: default full coverage errors; explicitly relaxed coverage
    uses only the measured intersection, with retained basis mass reported.
    Such projections are on a different measured subspace, not automatically
    comparable to full-coverage exposures. Zero-library/zero-feature cells keep
    NaN usages. Optional residual rejection preserves fitted values and flags
    out-of-scope cells; summaries exclude those flagged cells. No universal
    residual cutoff or probability of program presence is inferred.

    Cross-assay projection is rejected by default. Exploratory transfer (for
    example scRNA to snRNA) requires allow_assay_mismatch=True and a nonempty
    assay_transfer_reason. This does not relax species or coverage checks and
    does not calibrate assay-specific depth, detection bias or transfer accuracy.
    Both assay identities and the declared rationale are recorded in settings.
    """
    model_root = Path(model_dir)
    model_manifest = model_root / "manifest.json"
    reference_id = None
    representation = "N1 scaled-count basis and frozen gene SD"
    if model_manifest.exists():
        fit = load_program_run(model_dir)
    else:
        from .program_annotation import load_program_reference

        reference = load_program_reference(model_dir)
        config = reference["manifest"]["settings"]
        reference_id = config["definition_id"]
        representation = config["representation"]
        model_manifest = model_root / "analysis.json"
        # Adapt the verified dictionary to the existing fixed-H solver contract.
        fit = {
            "spectra": reference["spectra"],
            "feature_scaling": pd.DataFrame(
                {"count_sd_ddof1": 1.0}, index=reference["spectra"].columns
            ),
            "manifest": {
                "status": "complete",
                "config": config,
                "cell_ids": config["cell_ids"],
                "run_hash": reference_id,
            },
        }
    if fit["manifest"]["status"] != "complete" or fit["spectra"].empty:
        raise ValueError("Projection requires an estimable fitted model")
    config = fit["manifest"]["config"]
    if not isinstance(allow_assay_mismatch, bool):
        raise ValueError("allow_assay_mismatch must be a boolean")
    if not isinstance(assay, str) or not assay.strip():
        raise ValueError("Query assay must be a nonempty string")
    if species != config["species"]:
        raise ValueError(
            "Species/assay differs from the frozen model: species cannot be overridden"
        )
    cross_assay = assay != config["assay"]
    if cross_assay and not allow_assay_mismatch:
        raise ValueError(
            "Species/assay differs from the frozen model; cross-assay transfer requires explicit opt-in"
        )
    if allow_assay_mismatch and (
        not isinstance(assay_transfer_reason, str) or not assay_transfer_reason.strip()
    ):
        raise ValueError("Explicit assay transfer requires a nonempty assay_transfer_reason")
    if not 0 < min_gene_coverage <= 1 or not 0 < min_spectrum_coverage <= 1:
        raise ValueError("Coverage thresholds must be in (0, 1]")
    if max_relative_error is not None and (
        not np.isfinite(max_relative_error) or max_relative_error < 0
    ):
        raise ValueError("max_relative_error must be finite and nonnegative")
    min_cells = _integer(min_cells, "min_cells")
    max_iter = _integer(max_iter, "max_iter")
    if not np.isfinite(tol) or tol <= 0:
        raise ValueError("tol must be positive and finite")
    counts, selected, eligible, audit = _population(
        adata, sample_key, patient_key, malignant_key, malignant_labels, layer
    )
    genes = fit["spectra"].columns
    common = genes[genes.isin(adata.var_names)]
    coverage = len(common) / len(genes)
    basis = fit["spectra"].loc[:, common]
    mass = basis.sum(axis=1) / fit["spectra"].sum(axis=1)
    if coverage + 1e-12 < min_gene_coverage or (mass + 1e-12 < min_spectrum_coverage).any():
        raise ValueError("Insufficient measured gene/basis coverage; missing genes are not zeros")
    if common.empty:
        raise ValueError("No measured model genes")
    sd = _feature_divisors(fit).loc[common].to_numpy()
    x = counts[:, adata.var_names.get_indexer(common)].multiply(1 / sd).tocsr()
    nonzero = np.asarray(x.sum(axis=1)).ravel() > 0
    usable = eligible & nonzero
    audit.loc[eligible & ~nonzero, "status"] = "zero_discovery_counts"
    usage = pd.DataFrame(
        np.nan, index=adata.obs_names[selected].rename("cell_id"), columns=basis.index
    )
    residuals = pd.Series(np.nan, index=usage.index, name="relative_reconstruction_error")
    convergence = 0
    if usable.any():
        with warnings.catch_warnings(record=True) as captured:
            warnings.simplefilter("always", ConvergenceWarning)
            w, _, iterations = non_negative_factorization(
                x[usable],
                H=basis.to_numpy().copy(),
                n_components=len(basis),
                update_H=False,
                init="random",
                solver="cd",
                beta_loss="frobenius",
                tol=tol,
                max_iter=max_iter,
                random_state=0,
            )
        convergence = sum(issubclass(v.category, ConvergenceWarning) for v in captured)
        h = basis.to_numpy()
        norm = np.asarray(x[usable].multiply(x[usable]).sum(axis=1)).ravel()
        error = (
            norm - 2 * np.sum(w * (x[usable] @ h.T), axis=1) + np.sum((w @ (h @ h.T)) * w, axis=1)
        )
        relative = np.sqrt(np.maximum(error, 0) / norm)
        usage.loc[adata.obs_names[usable]] = w
        residuals.loc[adata.obs_names[usable]] = relative
        audit.loc[usable, "status"] = "projected"
        zero_usage = adata.obs_names[usable][w.sum(axis=1) <= 0]
        audit.loc[zero_usage, "status"] = "zero_fitted_usage"
        if max_relative_error is not None:
            audit.loc[residuals.index[residuals > max_relative_error], "status"] = "out_of_scope"
    else:
        iterations = 0
    fractions = usage.div(usage.sum(axis=1).replace(0, np.nan), axis=0)
    audit["is_training_cell"] = audit.index.isin(fit["manifest"]["cell_ids"])
    audit["relative_reconstruction_error"] = residuals.reindex(audit.index)
    summaries = []
    # One row per patient/program; repeated specimens remain visible in cell_audit.
    for patient in sorted(audit.loc[selected, "patient_id"].unique()):
        rows = audit.index[(audit.patient_id == patient) & audit.status.eq("projected")]
        for program in basis.index:
            values = fractions.loc[rows, program]
            summaries.append(
                {
                    "patient_id": patient,
                    "program_id": program,
                    "n_projected": len(rows),
                    "mean_usage_fraction": values.mean() if len(rows) >= min_cells else np.nan,
                    "within_patient_sd": (
                        values.std(ddof=1) if len(rows) >= max(2, min_cells) else np.nan
                    ),
                    "status": (
                        ("review" if convergence else "ok")
                        if len(rows) >= min_cells
                        else "non_estimable"
                    ),
                }
            )
    tables = {
        "usage": usage,
        "usage_fraction": fractions,
        "cell_audit": audit,
        "patient_summary": pd.DataFrame(summaries),
        "coverage": pd.DataFrame(
            {"gene_coverage": coverage, "spectrum_coverage": mass}, index=basis.index
        ),
    }
    root = Path(output_dir).resolve()
    root.mkdir(parents=True, exist_ok=False)
    settings = dict(
        species=species,
        assay=assay,
        reference_assay=config["assay"],
        query_assay=assay,
        cross_assay_projection=cross_assay,
        allow_assay_mismatch=allow_assay_mismatch,
        assay_transfer_reason=assay_transfer_reason,
        layer=layer,
        sample_key=sample_key,
        patient_key=patient_key,
        malignant_key=malignant_key,
        malignant_labels=malignant_labels,
        min_gene_coverage=min_gene_coverage,
        min_spectrum_coverage=min_spectrum_coverage,
        measured_model_genes=list(common),
        input_gene_ids=list(adata.var_names),
        versions={p: importlib.metadata.version(p) for p in ("numpy", "scipy", "scikit-learn")},
        max_relative_error=max_relative_error,
        min_cells=min_cells,
        max_iter=max_iter,
        tol=tol,
        n_iter=int(iterations),
        convergence_warnings=convergence,
        counts_sha256=_matrix_fingerprint(counts),
        scope=(
            "frozen_basis_projection; cross_assay_exploratory; no recurrence or clinical validation"
            if cross_assay
            else "frozen_basis_projection; no recurrence or clinical validation"
        ),
        reference_definition_id=reference_id,
        representation=representation,
    )
    record = _save_tables(
        root,
        tables,
        settings,
        {
            "model_dir": str(Path(model_dir).resolve()),
            "run_hash": fit["manifest"]["run_hash"],
            "manifest_sha256": _file_hash(model_manifest),
        },
    )
    return {**tables, "manifest": record}


def run_joint_malignant_programs(
    adata: ad.AnnData,
    *,
    sample_key: str,
    patient_key: str,
    malignant_key: str,
    discovery_patients: list[str],
    cells_per_patient: int,
    genes: list[str],
    species: str,
    assay: str,
    selection_note: str,
    counts_provenance: str,
    ranks: list[int],
    selected_rank: int,
    rank_selection_reason: str,
    output_dir: str | Path,
    malignant_labels: list[str] | None = None,
    layer: str = "counts",
    method: str = "cnmf",
    min_cells: int = 20,
    balanced: bool = True,
    random_state: int = 42,
    sampling_random_state: int | None = None,
    zero_variance_policy: str = "error",
    n_restarts: int | None = None,
    max_iter: int = 1000,
    density_threshold: float = 0.5,
    max_relative_error: float | None = None,
) -> dict:
    """Fit a patient-balanced discovery subset and project all selected cells.

    The budget is min(cells_per_patient, smallest eligible discovery patient).
    Sampling is without replacement, stable to input row ordering, and pooled
    within each patient across specimens. ``balanced=False`` is the declared
    all-cells comparator (the sampling cap does not apply). Discovery genes must
    already be selected using discovery patients only. Held-out patients never
    enter fitting, gene scaling or budget selection. Patient summaries are
    descriptive compositional usages, not recurrence evidence.

    ``sampling_random_state`` separates cell sampling from factorization seeds;
    None preserves the historical coupling to ``random_state``. The explicit
    zero-variance policy is forwarded unchanged to N1. Failed fitting/projection
    keeps sampling tables and a failed parent record; new attempts use new paths.

    At least two eligible discovery patients are required; otherwise a saved
    non-estimable eligibility result is returned without a fit. Each run uses a
    new output directory. The embedded N1 engine retains its replayable outputs;
    rerun this orchestration in a new directory rather than reusing partial stages.
    """
    cells_per_patient = _integer(cells_per_patient, "cells_per_patient", 2)
    min_cells = _integer(min_cells, "min_cells", 2)
    random_state = _integer(random_state, "random_state", 0)
    sampling_seed = (
        random_state
        if sampling_random_state is None
        else _integer(sampling_random_state, "sampling_random_state", 0)
    )
    if not isinstance(balanced, bool):
        raise ValueError("balanced must be boolean")
    if (
        not isinstance(discovery_patients, list)
        or not discovery_patients
        or len(set(discovery_patients)) != len(discovery_patients)
        or any(not isinstance(p, str) or not p.strip() for p in discovery_patients)
    ):
        raise ValueError("Provide unique explicit discovery patient IDs")
    counts, selected, eligible, audit = _population(
        adata, sample_key, patient_key, malignant_key, malignant_labels, layer
    )
    if not set(discovery_patients).issubset(set(adata.obs[patient_key].dropna())):
        raise ValueError("Unknown discovery patient")
    patient_rows = []
    for patient in sorted(set(audit.loc[selected, "patient_id"]) | set(discovery_patients)):
        n = int((eligible & audit.patient_id.eq(patient)).sum())
        discovery = patient in discovery_patients
        patient_rows.append(
            dict(
                patient_id=patient,
                n_eligible=n,
                discovery=discovery,
                status="eligible" if n >= min_cells else "non_estimable",
                reason="" if n >= min_cells else "insufficient_malignant_cells",
            )
        )
    eligibility = pd.DataFrame(patient_rows).set_index("patient_id")
    patients = sorted(eligibility.index[eligibility.discovery & eligibility.status.eq("eligible")])
    audit["selected_for_fit"] = False
    root = Path(output_dir).resolve()
    root.mkdir(parents=True, exist_ok=False)
    settings = dict(
        discovery_patients=discovery_patients,
        cells_per_patient=cells_per_patient,
        balanced=balanced,
        random_state=random_state,
        sampling_random_state=sampling_seed,
        zero_variance_policy=zero_variance_policy,
        min_cells=min_cells,
        species=species,
        assay=assay,
        selection_note=selection_note,
        counts_provenance=counts_provenance,
        scope="joint_cohort_programs; recurrence_not_assessed",
    )
    if len(patients) < 2:
        eligibility["n_fit"] = 0
        record = _save_tables(
            root,
            {"eligibility": eligibility, "sampling": audit},
            {
                **settings,
                "status": "non_estimable",
                "reason": "fewer_than_two_eligible_discovery_patients",
            },
            {},
        )
        return {
            "eligibility": eligibility,
            "sampling": audit,
            "fit": None,
            "projection": None,
            "manifest": record,
        }
    budget = min(cells_per_patient, int(eligibility.loc[patients, "n_eligible"].min()))
    if budget < min_cells and balanced:
        raise ValueError("Balanced sampling budget must be >= min_cells")
    rng = np.random.default_rng(sampling_seed)
    training = []
    for patient in patients:
        ids = sorted(audit.index[eligible & audit.patient_id.eq(patient)])
        training.extend(sorted(rng.choice(ids, budget, replace=False)) if balanced else ids)
    audit.loc[training, "selected_for_fit"] = True
    eligibility["n_fit"] = [
        int(audit.loc[audit.patient_id.eq(p), "selected_for_fit"].sum()) for p in eligibility.index
    ]
    position = adata.obs_names.get_indexer(training)
    pooled = ad.AnnData(
        counts[position],
        obs=pd.DataFrame(
            {"sample": "__pooled__", "patient": "__pooled__", "malignant": True}, index=training
        ),
        var=pd.DataFrame(index=adata.var_names),
    )
    pooled.layers["counts"] = pooled.X.copy()
    _save_tables(
        root, {"eligibility": eligibility, "sampling": audit}, {**settings, "status": "running"}, {}
    )
    try:
        fit = run_malignant_programs(
            pooled,
            sample_key="sample",
            sample_id="__pooled__",
            patient_key="patient",
            malignant_key="malignant",
            genes=genes,
            ranks=ranks,
            selected_rank=selected_rank,
            species=species,
            assay=assay,
            selection_note=selection_note,
            counts_provenance=counts_provenance,
            rank_selection_reason=rank_selection_reason,
            output_dir=root / "fit",
            method=method,
            min_cells=min_cells,
            random_state=random_state,
            n_restarts=n_restarts,
            max_iter=max_iter,
            density_threshold=density_threshold,
            zero_variance_policy=zero_variance_policy,
            _scope="joint_discovery",
        )
        projection = project_malignant_programs(
            adata,
            model_dir=root / "fit",
            sample_key=sample_key,
            patient_key=patient_key,
            malignant_key=malignant_key,
            malignant_labels=malignant_labels,
            species=species,
            assay=assay,
            output_dir=root / "projection",
            layer=layer,
            min_cells=min_cells,
            max_relative_error=max_relative_error,
        )
    except Exception as exc:
        fit_manifest = root / "fit" / "manifest.json"
        _save_tables(
            root,
            {"eligibility": eligibility, "sampling": audit},
            {
                **settings,
                "effective_budget": budget if balanced else None,
                "status": "failed",
                "error": f"{type(exc).__name__}: {exc}",
            },
            {"fit_manifest_sha256": _file_hash(fit_manifest)} if fit_manifest.exists() else {},
        )
        raise
    # Concentration is descriptive, calculated from patient means rather than cell sums.
    summaries = projection["patient_summary"]
    dominance = []
    for program, group in summaries.groupby("program_id", sort=True):
        valid = group.loc[group.status.eq("ok")].set_index("patient_id").mean_usage_fraction
        total = valid.sum()
        dominance.append(
            {
                "program_id": program,
                "n_patients": len(valid),
                "highest_mean_patient": valid.idxmax() if total > 0 else None,
                "largest_patient_mean_share": valid.max() / total if total > 0 else np.nan,
                "recurrence_status": "not_assessed",
            }
        )
    dominance = pd.DataFrame(dominance)
    record = _save_tables(
        root,
        {"eligibility": eligibility, "sampling": audit, "patient_dominance": dominance},
        {**settings, "effective_budget": budget if balanced else None, "status": "complete"},
        {
            "fit_manifest_sha256": _file_hash(root / "fit" / "manifest.json"),
            "projection_manifest_sha256": _file_hash(root / "projection" / "analysis.json"),
        },
    )
    return {
        "fit": fit,
        "projection": projection,
        "eligibility": eligibility,
        "sampling": audit,
        "patient_dominance": dominance,
        "manifest": record,
    }
