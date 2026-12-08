"""Experimental single-specimen expression programs (N1; no recurrence claims).

The optional author cNMF backend is pinned to 1.7.1. Inputs and results are
explicit gene-space matrices; this module never discovers malignant labels,
integrates patients, or infers meta-program membership. Ordinary result tables
retain specimen/patient identity for those later analyses.
"""

from __future__ import annotations

import hashlib
import importlib.metadata
import json
import os
import time
import uuid
import warnings
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.cluster import KMeans
from sklearn.decomposition import NMF
from sklearn.exceptions import ConvergenceWarning
from sklearn.metrics import silhouette_score
from sklearn.utils.sparsefuncs import mean_variance_axis

from ..utils import _table_io
from ..utils.helpers import _matrix_fingerprint, assert_raw_counts

__all__ = ["run_malignant_programs", "load_program_run"]

CNMF_VERSION = "1.7.1"
SCHEMA_VERSION = 1
_TABLES = (
    "usage",
    "usage_fraction",
    "spectra",
    "spectra_tpm",
    "gene_scores",
    "feature_scaling",
    "programs",
    "diagnostics",
    "eligibility",
    "cell_audit",
    "gene_audit",
)


def _file_hash(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _write_json(path, value):
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False), encoding="utf-8")
    temporary.replace(path)


def _integer(value, name, minimum=1):
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)):
        raise ValueError(f"{name} must be an integer >= {minimum}")
    if value < minimum:
        raise ValueError(f"{name} must be an integer >= {minimum}")
    return int(value)


def _feature_divisors(fit):
    """Read actual divisors; legacy positive-SD models remain valid unchanged."""
    table = fit["feature_scaling"]
    return table["scaling_divisor"] if "scaling_divisor" in table else table["count_sd_ddof1"]


def _cnmf_backend():
    try:
        version = importlib.metadata.version("cnmf")
    except importlib.metadata.PackageNotFoundError as exc:
        raise ImportError(
            "cNMF requires the optional scLucid[programs] extra (cnmf==1.7.1)"
        ) from exc
    if version != CNMF_VERSION:
        raise ImportError(f"cNMF adapter requires cnmf=={CNMF_VERSION}; found {version}")
    from cnmf import cnmf

    return cnmf


def _squared_error(x, usage, spectra):
    """Frobenius error without materializing the cells × genes reconstruction."""
    return float(
        max(
            0,
            x.multiply(x).sum()
            - 2 * np.sum(usage * (x @ spectra.T))
            + np.sum((usage.T @ usage) * (spectra @ spectra.T)),
        )
    )


def _validate_factors(usage, spectra):
    for name, values in (("usage", usage), ("spectra", spectra)):
        if not np.isfinite(values).all() or (values < 0).any():
            raise RuntimeError(f"Invalid {name}: factors must be finite and nonnegative")
    if (usage.sum(axis=1) <= 0).any() or (spectra.sum(axis=1) <= 0).any():
        raise RuntimeError("Degenerate factorization: zero usage or spectrum")


def load_program_run(output_dir):
    """Load a completed N1 run only after checking every recorded artifact hash.

    This checks saved bytes, not biological validity. To check against current
    input/config/backend use ``run_malignant_programs(..., resume=True)``.
    """
    root = Path(output_dir).resolve()
    manifest = json.loads((root / "manifest.json").read_text())
    if manifest.get("schema_version") != SCHEMA_VERSION:
        raise ValueError("Unsupported program run schema")
    if manifest.get("status") not in {"complete", "non_estimable"}:
        raise ValueError("Incomplete program run; resume with the original input/settings")
    artifacts = manifest.get("artifacts", {})
    tables = manifest.get("tables", {})
    if set(tables) != set(_TABLES) or not set(tables.values()).issubset(artifacts):
        raise ValueError("Incomplete program artifact manifest")
    for name, expected in artifacts.items():
        path = (root / name).resolve()
        if not path.is_relative_to(root) or not path.is_file() or _file_hash(path) != expected:
            raise ValueError(f"Missing or changed program artifact: {name}")
    result = {key: _table_io.read_table(root / name) for key, name in tables.items()}
    result["manifest"] = manifest
    return result


def run_malignant_programs(
    adata: ad.AnnData,
    *,
    sample_key: str,
    sample_id: str,
    patient_key: str,
    malignant_key: str,
    species: str,
    assay: str,
    genes: list[str],
    ranks: list[int],
    selected_rank: int,
    selection_note: str,
    counts_provenance: str,
    rank_selection_reason: str,
    output_dir: str | Path,
    malignant_labels: list[str] | None = None,
    layer: str = "counts",
    method: str = "cnmf",
    min_cells: int = 20,
    n_restarts: int | None = None,
    random_state: int = 42,
    max_iter: int = 1000,
    density_threshold: float = 0.5,
    local_neighborhood_size: float = 0.3,
    max_consensus_components: int = 5000,
    zero_variance_policy: str = "error",
    resume: bool = False,
    _scope: str = "single_specimen_exploratory",
) -> dict:
    """Fit one explicitly selected specimen; persist auditable ordinary tables.

    Counts must be finite nonnegative integers. Non-boolean malignant annotations
    require explicit string labels. Missing labels and zero-library cells are
    counted/excluded; all-zero genes are reported. Too few retained malignant
    cells yields a saved ``non_estimable`` row. Patient mapping within the chosen
    specimen must be complete and unique. The input object is not modified.

    ``genes`` is an explicit ordered discovery set, selected upstream without
    validation/outcome leakage. Both backends fit counts divided by gene sample
    SD (ddof=1), without centering. Constant discovery genes or cells with no
    discovery-gene counts error rather than silently change the feature set.
    ``zero_variance_policy='keep_unexpressed'`` explicitly retains measured
    all-zero discovery columns with divisor 1 and zero fitted weights, recording
    observed SD=0 separately. Constant positive columns still error. The default
    is ``'error'``. This does not impute unmeasured genes or change projection
    coverage rules. No automatic feature/rank selection is performed. ``selected_rank`` and its
    rationale are explicit; all candidate ranks have diagnostics and saved fits.

    ``method='nmf'`` performs one scikit-learn random-init/CD/Frobenius fit per
    rank. ``method='cnmf'`` uses author cNMF 1.7.1, default 100 restarts, with
    ``refit_usage=False`` so returned usage and spectra reconstruct the SAME
    scaled-count matrix. TPM spectra and association scores are separate author
    outputs, not paired with that usage for reconstruction. Neither backend's
    factors are genetic clones or automatically recurrent meta-programs.

    Output keys include usage, row-normalized usage_fraction, spectra,
    spectra_tpm, gene_scores, feature_scaling, programs, diagnostics, eligibility,
    cell_audit, gene_audit and manifest. Only the selected rank's tables are
    returned; all ranks' backend artifacts remain in the manifest. Empty TPM/
    association tables for ordinary NMF indicate unsupported outputs, not zeros.

    An existing directory requires ``resume=True`` and an identical input/config/
    implementation/backend fingerprint. Completed results are hash-verified and
    loaded. An interrupted attempt is retained and retried in a new subdirectory;
    partial restart files are never accepted as consensus. Concurrent writers
    are rejected. After a hard process kill, inspect/remove the stale .lock file
    before resuming. The backend is single-worker; this is an experimental N1 API.
    """
    if method not in {"nmf", "cnmf"}:
        raise ValueError("method must be 'nmf' or 'cnmf'")
    if zero_variance_policy not in {"error", "keep_unexpressed"}:
        raise ValueError("zero_variance_policy must be 'error' or 'keep_unexpressed'")
    if _scope not in {"single_specimen_exploratory", "joint_discovery"}:
        raise ValueError("Unsupported internal fitting scope")
    min_cells = _integer(min_cells, "min_cells", 2)
    max_iter = _integer(max_iter, "max_iter")
    random_state = _integer(random_state, "random_state", 0)
    if random_state >= 2**32:
        raise ValueError("random_state must be < 2**32")
    selected_rank = _integer(selected_rank, "selected_rank")
    if not ranks:
        raise ValueError("ranks must be nonempty")
    ranks = [_integer(k, "rank", 2 if method == "cnmf" else 1) for k in ranks]
    if len(set(ranks)) != len(ranks) or selected_rank not in ranks:
        raise ValueError("ranks must be unique and include selected_rank")
    ranks = sorted(ranks)
    n_restarts = _integer(
        n_restarts if n_restarts is not None else (100 if method == "cnmf" else 1),
        "n_restarts",
        4 if method == "cnmf" else 1,
    )
    if method == "nmf" and n_restarts != 1:
        raise ValueError("Plain NMF uses one fit per rank; use cnmf for restart consensus")
    max_consensus_components = _integer(max_consensus_components, "max_consensus_components")
    if not 0 < density_threshold <= 2 or not 0 < local_neighborhood_size < 1:
        raise ValueError("Require 0 < density_threshold <= 2 and 0 < local_neighborhood_size < 1")
    density_threshold = float(density_threshold)
    local_neighborhood_size = float(local_neighborhood_size)
    if method == "cnmf" and (
        int(n_restarts * local_neighborhood_size) < 1
        or max(ranks) * n_restarts > max_consensus_components
    ):
        raise ValueError("Invalid neighborhood or consensus component budget exceeded")
    for name, value in (
        ("selection_note", selection_note),
        ("counts_provenance", counts_provenance),
        ("rank_selection_reason", rank_selection_reason),
        ("sample_id", sample_id),
        ("species", species),
        ("assay", assay),
    ):
        if not isinstance(value, str) or not value.strip():
            raise ValueError(f"{name} must be a nonempty string")
    if not isinstance(resume, bool):
        raise ValueError("resume must be boolean")
    if len({sample_key, patient_key, malignant_key}) != 3:
        raise ValueError("Sample, patient and malignant keys must be distinct")
    if not adata.obs_names.is_unique or not adata.var_names.is_unique:
        raise ValueError("Cell and gene IDs must be unique")
    if adata.n_obs == 0 or adata.n_vars == 0 or adata.isbacked:
        raise ValueError("Provide a nonempty in-memory AnnData")
    if layer not in adata.layers:
        raise ValueError(f"Missing explicit counts layer: {layer}")
    for key in (sample_key, patient_key, malignant_key):
        if key not in adata.obs:
            raise ValueError(f"Missing obs key: {key}")
    for key in (sample_key, patient_key):
        values = adata.obs[key].dropna()
        if not all(isinstance(v, str) and bool(v.strip()) for v in values):
            raise ValueError(f"{key} IDs must be nonempty strings")
    chosen = adata.obs[sample_key].eq(sample_id).fillna(False).to_numpy(dtype=bool)
    if not chosen.any():
        raise ValueError("sample_id not found")
    patients = adata.obs.loc[chosen, patient_key]
    if patients.isna().any() or patients.nunique() != 1:
        raise ValueError("Chosen specimen requires exactly one complete patient identity")
    patient_id = str(patients.iloc[0])
    labels = adata.obs[malignant_key]
    if pd.api.types.is_bool_dtype(labels.dtype):
        if malignant_labels is not None:
            raise ValueError("Boolean annotations do not accept malignant_labels")
        malignant = labels.fillna(False).to_numpy(dtype=bool)
    else:
        if (
            not isinstance(malignant_labels, list)
            or not malignant_labels
            or any(not isinstance(v, str) or not v.strip() for v in malignant_labels)
            or len(set(malignant_labels)) != len(malignant_labels)
        ):
            raise ValueError("Non-boolean annotations require explicit unique malignant_labels")
        malignant = labels.isin(malignant_labels).to_numpy()
    if (
        not isinstance(genes, list)
        or not genes
        or any(not isinstance(g, str) or not g.strip() or "\n" in g or "\r" in g for g in genes)
        or len(set(genes)) != len(genes)
        or not set(genes).issubset(adata.var_names)
    ):
        raise ValueError("genes must be a nonempty unique list of measured gene IDs")

    counts = sparse.csr_matrix(adata.layers[layer][chosen], dtype=np.float64)
    counts.sum_duplicates()
    counts.sort_indices()
    assert_raw_counts(counts, label=layer)
    local_malignant = malignant[chosen]
    library = np.asarray(counts.sum(axis=1)).ravel()
    retain = local_malignant & (library > 0)
    eligible = counts[retain]
    obs = adata.obs.loc[chosen]
    cell_audit = pd.DataFrame(
        {
            "sample_id": sample_id,
            "patient_id": patient_id,
            "status": np.where(
                labels.loc[chosen].isna(),
                "missing_label",
                np.where(
                    ~local_malignant,
                    "not_selected",
                    np.where(library == 0, "zero_library", "retained"),
                ),
            ),
        },
        index=obs.index.rename("cell_id"),
    )
    measured = np.asarray(eligible.sum(axis=0)).ravel() > 0
    gene_audit = pd.DataFrame(
        {"measured_in_selected_cells": measured, "discovery_gene": adata.var_names.isin(genes)},
        index=adata.var_names.rename("gene_id"),
    )
    eligibility = pd.DataFrame(
        [
            {
                "sample_id": sample_id,
                "patient_id": patient_id,
                "n_input": int(chosen.sum()),
                "n_malignant": int(local_malignant.sum()),
                "n_retained": int(retain.sum()),
                "n_missing_label": int(labels.loc[chosen].isna().sum()),
                "n_zero_library": int((local_malignant & (library == 0)).sum()),
                "status": "ok" if retain.sum() >= min_cells else "non_estimable",
                "reason": "" if retain.sum() >= min_cells else "insufficient_malignant_cells",
            }
        ]
    )
    cnmf = _cnmf_backend() if method == "cnmf" else None
    versions = {
        p: importlib.metadata.version(p)
        for p in ("numpy", "scipy", "pandas", "anndata", "scanpy", "scikit-learn")
    }
    if cnmf:
        versions["cnmf"] = CNMF_VERSION
        versions["cnmf_source_sha256"] = _file_hash(cnmf.__file__)
    config = dict(
        sample_key=sample_key,
        sample_id=sample_id,
        patient_key=patient_key,
        patient_id=patient_id,
        malignant_key=malignant_key,
        species=species,
        assay=assay,
        malignant_labels=malignant_labels,
        genes=genes,
        ranks=ranks,
        selected_rank=selected_rank,
        method=method,
        layer=layer,
        min_cells=min_cells,
        n_restarts=n_restarts,
        random_state=random_state,
        max_iter=max_iter,
        density_threshold=float(density_threshold),
        local_neighborhood_size=float(local_neighborhood_size),
        max_consensus_components=max_consensus_components,
        selection_note=selection_note,
        counts_provenance=counts_provenance,
        rank_selection_reason=rank_selection_reason,
        normalization=(
            "counts/gene_sd(ddof=1); no centering"
            if zero_variance_policy == "error"
            else "counts/divisor; variable gene SD(ddof=1), unexpressed divisor=1; no centering"
        ),
        zero_variance_policy=zero_variance_policy,
        init="random",
        solver="cd",
        beta_loss="frobenius",
        tol=1e-4,
        cnmf_refit_usage=False,
        cnmf_build_ref=False,
        analysis_scope=_scope,
    )
    identity = dict(
        config=config,
        versions=versions,
        source_sha256=_file_hash(__file__),
        table_io_source_sha256=_file_hash(_table_io.__file__),
        counts_sha256=_matrix_fingerprint(counts),
        cell_ids=list(obs.index),
        gene_ids=list(adata.var_names),
        selection_status=list(cell_audit.status),
        missing_sample_cells=int(adata.obs[sample_key].isna().sum()),
    )
    run_hash = hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()
    root = Path(output_dir).resolve()
    if root.exists():
        if not resume or not (root / "manifest.json").is_file():
            raise FileExistsError("Use a new output_dir or resume an owned run explicitly")
        previous = json.loads((root / "manifest.json").read_text())
        if previous.get("run_hash") != run_hash:
            raise ValueError("Stale run: input, configuration, implementation or backend changed")
    else:
        root.mkdir(parents=True)
        previous = None
    lock = root / ".lock"
    try:
        descriptor = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    except FileExistsError as exc:
        raise RuntimeError("Run locked; inspect the writer/stale .lock before retrying") from exc
    os.close(descriptor)
    started = time.monotonic()
    manifest = {
        "schema_version": SCHEMA_VERSION,
        "run_hash": run_hash,
        **identity,
        "status": "running",
        "scope": _scope,
        "claim_boundary": "No malignancy, recurrence, clone or clinical validation",
    }
    try:
        if previous and previous.get("status") in {"complete", "non_estimable"}:
            return load_program_run(root)
        attempt = root / ("attempt-" + uuid.uuid4().hex[:12])
        attempt.mkdir()
        manifest["attempt"] = attempt.name
        _write_json(root / "manifest.json", manifest)
        result = {key: pd.DataFrame() for key in _TABLES}
        result.update(eligibility=eligibility, cell_audit=cell_audit, gene_audit=gene_audit)
        if retain.sum() >= min_cells:
            gene_positions = adata.var_names.get_indexer(genes)
            x = eligible[:, gene_positions]
            _, variance = mean_variance_axis(x, axis=0)
            sd = np.sqrt(variance * x.shape[0] / (x.shape[0] - 1))
            unexpressed = np.asarray(x.sum(axis=0)).ravel() == 0
            constant_positive = (sd == 0) & ~unexpressed
            variance_audit = dict(
                policy=zero_variance_policy,
                genes=genes,
                count_sd_ddof1=sd.tolist(),
                unexpressed_genes=list(np.asarray(genes)[unexpressed]),
                constant_positive_genes=list(np.asarray(genes)[constant_positive]),
            )
            _write_json(attempt / "variance_audit.json", variance_audit)
            manifest["variance_audit"] = dict(
                path=f"{attempt.name}/variance_audit.json",
                sha256=_file_hash(attempt / "variance_audit.json"),
            )
            if (
                not np.isfinite(sd).all()
                or constant_positive.any()
                or ((sd <= 0).any() and zero_variance_policy == "error")
            ):
                raise ValueError("Discovery genes must have positive count variance")
            divisor = np.where(unexpressed, 1.0, sd)
            if (np.asarray(x.sum(axis=1)).ravel() == 0).any():
                raise ValueError(
                    "Selected cells have zero discovery-gene counts; revise explicit genes"
                )
            if max(ranks) >= min(x.shape[0], int((sd > 0).sum())):
                raise ValueError(
                    "Every rank must be smaller than both retained cells and variable discovery genes"
                )
            scaled = x.multiply(1 / divisor).tocsr()
            result["feature_scaling"] = pd.DataFrame(
                {
                    "count_sd_ddof1": sd,
                    "scaling_divisor": divisor,
                    "status": np.where(unexpressed, "unexpressed_retained", "variable"),
                },
                index=pd.Index(genes, name="gene_id"),
            )
            # Include measured all-zero discovery columns in the author backend too.
            backend_genes = measured | adata.var_names.isin(genes)
            counts_input = ad.AnnData(
                eligible[:, backend_genes],
                obs=pd.DataFrame(index=obs.index[retain]),
                var=pd.DataFrame(index=adata.var_names[backend_genes]),
            )
            counts_input.write_h5ad(attempt / "counts.h5ad")
            (attempt / "genes.txt").write_text("\n".join(genes) + "\n")
            if cnmf:
                backend = cnmf.cNMF(output_dir=str(attempt), name="backend")
                # Author prepare resets NumPy's global RNG; do not leak that side effect.
                rng_state = np.random.get_state()
                try:
                    backend.prepare(
                        str(attempt / "counts.h5ad"),
                        components=ranks,
                        n_iter=n_restarts,
                        seed=random_state,
                        genes_file=str(attempt / "genes.txt"),
                        max_NMF_iter=max_iter,
                    )
                finally:
                    np.random.set_state(rng_state)
                # Verify author sparse scaling retains the exact requested gene space.
                normalized = ad.read_h5ad(backend.paths["normalized_counts"])
                if list(normalized.var_names) != genes:
                    raise RuntimeError("Author backend changed discovery gene order/content")
                delta = sparse.csr_matrix(normalized.X) - scaled
                if delta.nnz and np.max(np.abs(delta.data)) > 1e-8:
                    raise RuntimeError("Author backend scaling differs from recorded divisors")
                with warnings.catch_warnings(record=True) as factor_warnings:
                    warnings.simplefilter("always", ConvergenceWarning)
                    backend.factorize()
                    backend.combine(skip_missing_files=False)
                manifest["grid_factorization_convergence_warnings"] = sum(
                    issubclass(v.category, ConvergenceWarning) for v in factor_warnings
                )
            diagnostics = []
            for rank in ranks:
                tick = time.monotonic()
                with warnings.catch_warnings(record=True) as captured:
                    warnings.simplefilter("always", ConvergenceWarning)
                    if cnmf:
                        merged = cnmf.load_df_from_npz(backend.paths["merged_spectra"] % rank)
                        if merged.shape != (rank * n_restarts, len(genes)):
                            raise RuntimeError("Incomplete cNMF restart grid")
                        _validate_factors(np.ones((1, len(merged))), merged.to_numpy())
                        backend.consensus(
                            rank,
                            density_threshold=density_threshold,
                            local_neighborhood_size=local_neighborhood_size,
                            show_clustering=False,
                            build_ref=False,
                            refit_usage=False,
                        )
                        suffix = str(float(density_threshold)).replace(".", "_")
                        # Pass floats consistently: author filenames encode their string form.
                        h = cnmf.load_df_from_npz(
                            backend.paths["consensus_spectra"] % (rank, suffix)
                        ).to_numpy()
                        w = cnmf.load_df_from_npz(
                            backend.paths["consensus_usages"] % (rank, suffix)
                        ).to_numpy()
                        tpm = cnmf.load_df_from_npz(
                            backend.paths["gene_spectra_tpm"] % (rank, suffix)
                        )
                        scores = cnmf.load_df_from_npz(
                            backend.paths["gene_spectra_score"] % (rank, suffix)
                        )
                        density = cnmf.load_df_from_npz(
                            backend.paths["local_density_cache"] % rank
                        ).iloc[:, 0]
                        kept = merged.to_numpy()[density.to_numpy() < density_threshold]
                        kept /= np.linalg.norm(kept, axis=1)[:, None]
                        clusters = KMeans(n_clusters=rank, n_init=10, random_state=1).fit_predict(
                            kept
                        )
                        stability = (
                            silhouette_score(kept, clusters)
                            if len(set(clusters)) == rank and len(kept) > rank
                            else np.nan
                        )
                        filtered = int(len(merged) - len(kept))
                    else:
                        model = NMF(
                            n_components=rank,
                            init="random",
                            solver="cd",
                            beta_loss="frobenius",
                            tol=1e-4,
                            max_iter=max_iter,
                            random_state=random_state,
                        )
                        w = model.fit_transform(scaled)
                        h = model.components_
                        mass = h.sum(axis=1)
                        if (mass <= 0).any():
                            raise RuntimeError("Degenerate NMF spectrum")
                        w, h = w * mass, h / mass[:, None]
                        np.savez_compressed(attempt / f"nmf-k{rank}.npz", usage=w, spectra=h)
                        stability, filtered = np.nan, 0
                        tpm, scores = pd.DataFrame(), pd.DataFrame()
                _validate_factors(w, h)
                if unexpressed.any() and np.any(h[:, unexpressed] != 0):
                    raise RuntimeError("Unexpressed discovery genes have nonzero fitted weights")
                for table in (tpm, scores):
                    if not np.isfinite(table.to_numpy()).all():
                        raise RuntimeError("Nonfinite cNMF gene output")
                convergence = sum(issubclass(v.category, ConvergenceWarning) for v in captured)
                diagnostics.append(
                    dict(
                        rank=rank,
                        restarts_completed=n_restarts,
                        filtered_components=filtered,
                        filtered_component_silhouette=stability,
                        squared_error_scaled_counts=_squared_error(scaled, w, h),
                        convergence_warnings=convergence,
                        status=(
                            "review"
                            if convergence
                            or manifest.get("grid_factorization_convergence_warnings", 0)
                            or (cnmf and not np.isfinite(stability))
                            else "ok"
                        ),
                        selected=rank == selected_rank,
                        seconds=time.monotonic() - tick,
                    )
                )
                if rank == selected_rank:
                    ids = [f"{run_hash[:12]}:k{rank}:P{i+1}" for i in range(rank)]
                    result["spectra"] = pd.DataFrame(
                        h, index=pd.Index(ids, name="program_id"), columns=genes
                    )
                    result["usage"] = pd.DataFrame(
                        w, index=obs.index[retain].rename("cell_id"), columns=ids
                    )
                    result["usage_fraction"] = result["usage"].div(w.sum(axis=1), axis=0)
                    for key, table in (("spectra_tpm", tpm), ("gene_scores", scores)):
                        if not table.empty:
                            table.index = pd.Index(ids, name="program_id")
                        result[key] = table
                    result["programs"] = pd.DataFrame(
                        {
                            "sample_id": sample_id,
                            "patient_id": patient_id,
                            "rank": rank,
                            "method": method,
                            "recurrence_status": "not_assessed",
                        },
                        index=pd.Index(ids, name="program_id"),
                    )
            result["diagnostics"] = pd.DataFrame(diagnostics)
        else:
            result["diagnostics"] = pd.DataFrame(
                [
                    {
                        "rank": rank,
                        "restarts_completed": 0,
                        "selected": rank == selected_rank,
                        "squared_error_scaled_counts": np.nan,
                        "filtered_component_silhouette": np.nan,
                        "status": "non_estimable",
                        "reason": "insufficient_malignant_cells",
                    }
                    for rank in ranks
                ]
            )
        manifest["status"] = "complete" if retain.sum() >= min_cells else "non_estimable"
        manifest["seconds"] = time.monotonic() - started
        manifest["units"] = {
            "spectra": "L1-normalized scaled-count basis",
            "usage": "scaled-count exposure",
            "usage_fraction": "row-normalized exposure; compositional",
            "spectra_tpm": "author TPM refit (cNMF only)",
            "gene_scores": "author OLS association (may be signed; cNMF only)",
        }
        manifest["tables"] = {key: f"{attempt.name}/{key}.json" for key in _TABLES}
        for key, name in manifest["tables"].items():
            _table_io.write_table(root / name, result[key])
        manifest["artifacts"] = {
            str(p.relative_to(root)): _file_hash(p) for p in attempt.rglob("*") if p.is_file()
        }
        _write_json(root / "manifest.json", manifest)
        result["manifest"] = manifest
        return result
    except Exception as exc:
        # A corrupt completed run must not be relabelled as retriable or overwritten.
        if not previous or previous.get("status") not in {"complete", "non_estimable"}:
            manifest.update(status="failed", error=f"{type(exc).__name__}: {exc}")
            _write_json(root / "manifest.json", manifest)
        raise
    finally:
        lock.unlink()
