"""Experimental patient-resolved matching of local expression programs (N3)."""

from __future__ import annotations

import hashlib
import importlib.metadata
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform

from .programs import _feature_divisors, _file_hash, _integer, _write_json, load_program_run
from .programs_joint import _save_tables

__all__ = ["derive_meta_programs"]


def _groups(values, threshold):
    if len(values) < 2:
        return np.ones(len(values), dtype=int)
    normalized = values / np.linalg.norm(values, axis=1)[:, None]
    distance = np.clip(1 - normalized @ normalized.T, 0, 2)
    distance = (distance + distance.T) / 2
    distance[np.isclose(distance, 0, rtol=0, atol=1e-12)] = 0
    np.fill_diagonal(distance, 0)
    tree = linkage(squareform(distance, checks=True), method="complete")
    return fcluster(tree, t=1 - threshold, criterion="distance")


def derive_meta_programs(
    model_dirs: list[str | Path],
    *,
    output_dir: str | Path,
    similarity_threshold: float = 0.85,
    within_patient_similarity: float = 0.95,
    min_patients: int = 2,
    min_gene_coverage: float = 0.8,
    min_spectrum_coverage: float = 0.8,
    min_shared_genes: int = 10,
    top_n: int = 50,
    allow_review: bool = False,
    max_programs: int = 1000,
) -> dict:
    """Match local programs while preserving private and unassigned programs.

    Inputs are hash-verified N1 model directories with harmonized global patient
    IDs and the same declared species/assay. Joint-fit factors are rejected as
    independent local evidence. Only each input run's selected rank is used;
    supply separate local runs to assess rank sensitivity. Same-run copies are
    collapsed. Convergence-review fits require an explicit override.

    Matching uses the N1 scaled-count spectra multiplied by their frozen gene
    SD, then L1-normalized: comparable relative count-scale gene weights for
    BOTH NMF and cNMF. This is not the author's TPM refit. Only the measured gene
    intersection enters similarity; coverage and retained weight mass must pass
    declared thresholds. All original gene weights are retained in local_weights.

    Complete linkage prevents transitive A–B–C merging without A–C similarity.
    Within each patient, highly similar programs are represented by a medoid
    after removing exact duplicate vectors from medoid weighting; ties resolve
    by sorted program IDs. Across-patient clusters then average
    representatives within each patient and give each patient equal weight.
    Support counts unique patients, never specimens, ranks or restarts. Jaccard
    top-gene similarity is reported as a sensitivity diagnostic, not a p-value.
    A singleton-patient cluster is 'patient_private' in these inputs only;
    insufficient-support and coverage failures remain explicit. Candidate MPs
    are not independent validation or biological mechanism claims.
    """
    if not model_dirs:
        raise ValueError("Provide local model directories")
    for value in [
        similarity_threshold,
        within_patient_similarity,
        min_gene_coverage,
        min_spectrum_coverage,
    ]:
        if not 0 < value <= 1:
            raise ValueError("Similarity/coverage thresholds must be in (0, 1]")
    if within_patient_similarity < similarity_threshold:
        raise ValueError("Within-patient deduplication must be at least as strict as MP matching")
    min_patients = _integer(min_patients, "min_patients", 2)
    min_shared_genes = _integer(min_shared_genes, "min_shared_genes")
    top_n = _integer(top_n, "top_n")
    max_programs = _integer(max_programs, "max_programs")
    if not isinstance(allow_review, bool):
        raise ValueError("allow_review must be boolean")
    runs = {}
    sources = []
    context = None
    for directory in model_dirs:
        directory = Path(directory).resolve()
        run = load_program_run(directory)
        manifest = run["manifest"]
        config = manifest["config"]
        if manifest["scope"] != "single_specimen_exploratory":
            raise ValueError("Joint factors cannot count as independent local recurrence evidence")
        if manifest["status"] != "complete":
            raise ValueError("Only estimable local fits can be matched")
        signature = (config["species"], config["assay"])
        if context is not None and context != signature:
            raise ValueError("Local models require matching species/assay")
        context = signature
        if (
            not allow_review
            and not run["diagnostics"].loc[run["diagnostics"].selected, "status"].eq("ok").all()
        ):
            raise ValueError(
                "Local fit requires convergence review; explicitly set allow_review after review"
            )
        sources.append(
            {
                "path": str(directory),
                "run_hash": manifest["run_hash"],
                "manifest_sha256": _file_hash(directory / "manifest.json"),
            }
        )
        runs[manifest["run_hash"]] = run
        if sum(len(v["spectra"]) for v in runs.values()) > max_programs:
            raise ValueError("Program count exceeds the explicit quadratic-comparison budget")
    # Sorting makes tie handling independent of input model order.
    rows = []
    weights = {}
    local_rows = []
    for run_hash in sorted(runs):
        run = runs[run_hash]
        config = run["manifest"]["config"]
        spectra = run["spectra"]
        converted = spectra.mul(_feature_divisors(run).loc[spectra.columns], axis=1)
        converted = converted.div(converted.sum(axis=1), axis=0)
        for program, vector in converted.iterrows():
            weights[program] = vector
            rows.append(
                {
                    "program_id": program,
                    "run_hash": run_hash,
                    "patient_id": config["patient_id"],
                    "sample_id": config["sample_id"],
                    "selected_rank": config["selected_rank"],
                    "method": config["method"],
                }
            )
            local_rows.extend(
                {"program_id": program, "gene_id": g, "weight": float(v)} for g, v in vector.items()
            )
    membership = pd.DataFrame(rows).set_index("program_id").sort_index()
    common = sorted(set.intersection(*(set(v.index) for v in weights.values())))
    membership["gene_coverage"] = [len(common) / len(weights[p]) for p in membership.index]
    membership["spectrum_coverage"] = [
        float(weights[p].reindex(common).sum()) for p in membership.index
    ]
    valid = (
        (membership.gene_coverage + 1e-12 >= min_gene_coverage)
        & (membership.spectrum_coverage + 1e-12 >= min_spectrum_coverage)
        & (membership.spectrum_coverage > 0)
        & (len(common) >= min_shared_genes)
    )
    membership["status"] = "unassigned_insufficient_gene_coverage"
    membership["representative_id"] = None
    membership["meta_program_id"] = None
    membership["cosine_to_consensus"] = np.nan
    matrix = pd.DataFrame({p: weights[p].reindex(common) for p in membership.index[valid]}).T
    if not matrix.empty:
        matrix = matrix.div(matrix.sum(axis=1), axis=0)
    representatives = []
    for _, group in membership.loc[valid].groupby("patient_id", sort=True):
        ids = list(group.index)
        labels = _groups(matrix.loc[ids].to_numpy(), within_patient_similarity)
        for label in sorted(set(labels)):
            members = [p for p, c in zip(ids, labels) if c == label]
            vectors = matrix.loc[members].to_numpy()
            vectors /= np.linalg.norm(vectors, axis=1)[:, None]
            # Repeated identical regions must not change the medoid's weighting.
            unique = np.sort(np.unique(vectors, axis=0, return_index=True)[1])
            distinct = vectors[unique]
            medoid = members[unique[int(np.argmax((distinct @ distinct.T).mean(axis=1)))]]
            representatives.append(medoid)
            membership.loc[members, "representative_id"] = medoid
    representatives.sort()
    candidate_rows, gene_rows, consensus_rows, similarity_rows = [], [], {}, []
    if representatives:
        matrix_rep = matrix.loc[representatives]
        labels = _groups(matrix_rep.to_numpy(), similarity_threshold)
        normed = matrix_rep.to_numpy() / np.linalg.norm(matrix_rep.to_numpy(), axis=1)[:, None]
        cosine = normed @ normed.T
        top_sets = {
            p: set(
                matrix.loc[p][matrix.loc[p] > 0]
                .sort_values(ascending=False, kind="stable")
                .head(top_n)
                .index
            )
            for p in representatives
        }
        for i, first in enumerate(representatives):
            for j in range(i + 1, len(representatives)):
                second = representatives[j]
                union = top_sets[first] | top_sets[second]
                similarity_rows.append(
                    {
                        "program1": first,
                        "program2": second,
                        "cosine": float(cosine[i, j]),
                        "top_gene_jaccard": (
                            len(top_sets[first] & top_sets[second]) / len(union)
                            if union
                            else np.nan
                        ),
                    }
                )
        for label in sorted(set(labels)):
            members = [p for p, c in zip(representatives, labels) if c == label]
            patient_vectors = (
                matrix.loc[members].groupby(membership.loc[members, "patient_id"]).mean()
            )
            consensus = patient_vectors.mean(axis=0)
            consensus /= consensus.sum()
            n_patients = len(patient_vectors)
            status = (
                "recurrent_candidate"
                if n_patients >= min_patients
                else ("patient_private" if n_patients == 1 else "insufficient_patient_support")
            )
            definition = json.dumps(
                [
                    sorted(members),
                    common,
                    similarity_threshold,
                    within_patient_similarity,
                    min_patients,
                    top_n,
                ]
            )
            candidate_id = "MP_" + hashlib.sha256(definition.encode()).hexdigest()[:12]
            original = membership.index[membership.representative_id.isin(members)]
            membership.loc[original, "meta_program_id"] = candidate_id
            membership.loc[original, "status"] = status
            consensus_rows[candidate_id] = consensus
            for p in original:
                membership.loc[p, "cosine_to_consensus"] = float(
                    np.dot(matrix.loc[p], consensus)
                    / (np.linalg.norm(matrix.loc[p]) * np.linalg.norm(consensus))
                )
            candidate_rows.append(
                {
                    "meta_program_id": candidate_id,
                    "n_patients": n_patients,
                    "n_representatives": len(members),
                    "n_source_programs": len(original),
                    "status": status,
                }
            )
            top_by_patient = [
                set(row[row > 0].sort_values(ascending=False, kind="stable").head(top_n).index)
                for _, row in patient_vectors.iterrows()
            ]
            for gene, weight in consensus.items():
                support = sum(gene in top for top in top_by_patient)
                gene_rows.append(
                    {
                        "meta_program_id": candidate_id,
                        "gene_id": gene,
                        "weight": float(weight),
                        "n_patients_top_gene": support,
                        "patient_top_gene_fraction": support / n_patients,
                    }
                )
    tables = {
        "membership": membership,
        "candidates": pd.DataFrame(
            candidate_rows,
            columns=[
                "meta_program_id",
                "n_patients",
                "n_representatives",
                "n_source_programs",
                "status",
            ],
        ),
        "consensus_weights": pd.DataFrame(consensus_rows).T.rename_axis("meta_program_id"),
        "gene_support": pd.DataFrame(
            gene_rows,
            columns=[
                "meta_program_id",
                "gene_id",
                "weight",
                "n_patients_top_gene",
                "patient_top_gene_fraction",
            ],
        ),
        "similarity": pd.DataFrame(
            similarity_rows, columns=["program1", "program2", "cosine", "top_gene_jaccard"]
        ),
        "local_weights": pd.DataFrame(local_rows),
    }
    root = Path(output_dir).resolve()
    root.mkdir(parents=True, exist_ok=False)
    settings = dict(
        similarity_threshold=similarity_threshold,
        within_patient_similarity=within_patient_similarity,
        min_patients=min_patients,
        min_gene_coverage=min_gene_coverage,
        min_spectrum_coverage=min_spectrum_coverage,
        min_shared_genes=min_shared_genes,
        top_n=top_n,
        allow_review=allow_review,
        species=context[0],
        assay=context[1],
        common_genes=common,
        input_runs=len(model_dirs),
        unique_runs=len(runs),
        max_programs=max_programs,
        versions={p: importlib.metadata.version(p) for p in ("numpy", "scipy", "pandas")},
        representation="L1 relative count-scale spectra; gene SD undone",
        scope="discovery candidates; not independent biological validation",
    )
    record = _save_tables(root, tables, settings, {"local_runs": sources})
    record["source_sha256"] = _file_hash(__file__)
    _write_json(root / "analysis.json", record)
    return {**tables, "manifest": record}
