"""N5 bounded Lee CRC engineering reuse; no independent malignancy/biology claim.

Requires the official GSE132465 annotation and a matrix header/first-32-row probe
in --audit-dir. Network retrieval is deliberately separate from this offline run.
Fresh-process --replay-of verifies source/data/backend identity, reloads saved
fits, and repeats frozen projection, annotation and specimen handoff.
"""

from __future__ import annotations

import argparse
import importlib.metadata
import json
import platform
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from gseapy.parser import read_gmt
from scipy import sparse
from sklearn.utils.sparsefuncs import mean_variance_axis
from threadpoolctl import threadpool_limits

from scLucid.tumor.meta_programs import derive_meta_programs
from scLucid.tumor.program_annotation import (
    _read_analysis,
    annotate_programs,
    freeze_program_reference,
    load_program_reference,
)
from scLucid.tumor.program_features import build_program_sample_features
from scLucid.tumor.programs import _file_hash, load_program_run, run_malignant_programs
from scLucid.tumor.programs_joint import project_malignant_programs, run_joint_malignant_programs
from scLucid.utils.helpers import assert_raw_counts

STUDY = "GSE132465"
CMS = ["CMS1", "CMS2", "CMS3", "CMS4"]
SELECTION = "candidate_tumor_epithelial"
COMMON = dict(
    sample_key="sample",
    patient_key="patient",
    malignant_key="engineering_selection",
    malignant_labels=[SELECTION],
    species="human",
    assay="scRNA-seq",
)


def save(path, record):
    path.write_text(json.dumps(record, indent=2, allow_nan=False))


def qualify_obs(obs, study=STUDY):
    """Keep author IDs/labels; never infer malignancy from CMS or lineage alone."""
    out = obs.copy()
    for key in ["cell_id", "patient", "sample", "condition", "cell_type", "cell_subtype"]:
        if key not in out or out[key].isna().any():
            raise ValueError(f"Missing required source annotation: {key}")
        if not all(isinstance(v, str) and v.strip() for v in out[key]):
            raise ValueError(f"Invalid source annotation: {key}")
    if out.cell_id.duplicated().any():
        raise ValueError("Duplicate original cell IDs")
    mapping = out[["sample", "patient"]].drop_duplicates()
    if mapping["sample"].duplicated().any():
        raise ValueError("A specimen maps to multiple patients")
    for key in ["cell_id", "patient", "sample"]:
        out[f"source_{key}"] = out[key].astype(str)
        out[key] = study + "::" + out[key].astype(str)
    out.index = pd.Index(out.cell_id, name=None)
    candidate = (
        out.condition.eq("tumor")
        & out.cell_type.eq("Epithelial cells")
        & out.cell_subtype.isin(CMS)
    )
    out["engineering_selection"] = np.where(candidate, SELECTION, "not_selected")
    out["malignancy_review_status"] = np.where(
        candidate, "uncertain_no_orthogonal_validation", "not_assessed"
    )
    return out


def verify_annotation(obs, official):
    mapping = dict(
        Index="cell_id",
        Patient="patient",
        Class="condition",
        Sample="sample",
        Cell_type="cell_type",
        Cell_subtype="cell_subtype",
    )
    if official.Index.duplicated().any() or set(official.Index) != set(obs.cell_id):
        raise ValueError("Official/local cell IDs differ")
    aligned = official.set_index("Index", drop=False).loc[obs.cell_id]
    for source, local in mapping.items():
        values = aligned[source].str.lower() if source == "Class" else aligned[source]
        if values.tolist() != obs[local].astype(str).tolist():
            raise ValueError(f"Official/local annotation mismatch: {source}")
    return list(mapping)


def discovery_design(a, patients, budget=250):
    """HVGs and variance eligibility see discovery cells only, never held-out cells."""
    from cnmf.cnmf import compute_tpm, get_highvar_genes_sparse

    counts = sparse.csr_matrix(a.layers["counts"], dtype=float)
    rng = np.random.default_rng(42)
    training = []
    variable = np.ones(a.n_vars, dtype=bool)
    for patient in sorted(patients):
        chosen = a.obs.patient.eq(patient) & a.obs.engineering_selection.eq(SELECTION)
        ids = sorted(a.obs_names[chosen])
        if len(ids) < budget:
            raise ValueError("Insufficient discovery patient budget")
        training.extend(sorted(rng.choice(ids, budget, replace=False)))
        _, variance = mean_variance_axis(counts[chosen.to_numpy()], axis=0)
        variable &= variance > 0
    x = counts[a.obs_names.get_indexer(training)][:, variable]
    _, variance = mean_variance_axis(x, axis=0)
    names = a.var_names[variable][variance > 0]
    discovery = ad.AnnData(x[:, variance > 0], var=pd.DataFrame(index=names))
    stats, _ = get_highvar_genes_sparse(compute_tpm(discovery).X, numgenes=500)
    return list(names[stats.high_var.to_numpy()]), training


def source_hashes():
    paths = [
        Path(__file__),
        *[
            Path("src/scLucid/tumor") / f"{s}.py"
            for s in [
                "programs",
                "programs_joint",
                "meta_programs",
                "program_annotation",
                "program_features",
            ]
        ],
    ]
    return {str(p.resolve()): _file_hash(p) for p in paths}


def audit_input(path, audit_dir, root):
    a = ad.read_h5ad(path)
    if not a.obs_names.is_unique or not a.var_names.is_unique:
        raise ValueError("Duplicate local cell/gene IDs")
    counts = sparse.csr_matrix(a.layers["counts"])
    assert_raw_counts(counts, "counts")
    if not np.array_equal(a.var_names, a.var.gene_symbol):
        raise ValueError("Gene symbols differ from matrix IDs; explicit mapping required")
    official_path = audit_dir / "GSE132465_cell_annotation.txt.gz"
    probe_path = audit_dir / "official_matrix_first32_genes.tsv.gz"
    fields = verify_annotation(a.obs, pd.read_csv(official_path, sep="\t"))
    probe = pd.read_csv(probe_path, sep="\t", index_col=0)
    if (
        probe.shape != (32, a.n_obs)
        or list(probe.columns) != a.obs.cell_id.tolist()
        or not probe.index.isin(a.var_names).all()
    ):
        raise ValueError("Official count probe/header differs")
    if not np.array_equal(counts[:, a.var_names.get_indexer(probe.index)].toarray().T, probe):
        raise ValueError("Official/local count probe mismatch")
    obs = qualify_obs(a.obs)
    a.obs = obs
    selected = obs.engineering_selection.eq(SELECTION)
    counts_by_sample = (
        obs.assign(candidate=selected, zero_library=np.asarray(counts.sum(axis=1)).ravel() == 0)
        .groupby(["patient", "sample", "condition"], observed=True)
        .agg(
            n_input=("candidate", "size"),
            n_candidate=("candidate", "sum"),
            n_zero_library=("zero_library", "sum"),
        )
        .reset_index()
    )
    counts_by_sample["status"] = np.where(
        counts_by_sample.n_candidate >= 30, "eligible", "non_estimable"
    )
    counts_by_sample.to_csv(root / "all_sample_eligibility.csv", index=False)
    eligible = sorted(counts_by_sample.loc[counts_by_sample.n_candidate >= 250, "patient"])
    if len(set(eligible)) < 4:
        raise ValueError("Need four pilot patients with >=250 candidate cells")
    pilot = eligible[:4]
    low = sorted(
        counts_by_sample.loc[
            (counts_by_sample.n_candidate > 0) & (counts_by_sample.n_candidate < 30), "patient"
        ]
    )
    pilot += low[:1]  # Prespecified low-cell challenge, never a training patient.
    record = dict(
        input_path=str(path.resolve()),
        input_sha256=_file_hash(path),
        n_cells=a.n_obs,
        n_genes=a.n_vars,
        n_patients=obs.patient.nunique(),
        n_samples=obs["sample"].nunique(),
        n_candidate=int(selected.sum()),
        annotation_fields_verified=fields,
        n_annotation_cells=a.n_obs,
        official_annotation_sha256=_file_hash(official_path),
        official_probe_sha256=_file_hash(probe_path),
        verified_count_entries=int(probe.size),
        verified_gene_rows=32,
        full_official_matrix_authentication=False,
        raw_counts="finite nonnegative integers; original layer unchanged",
        malignancy_review="CMS1-4 tumor epithelial candidates; no independent CNV/malignancy field",
        prior_role="Lee CRC used for Q1 T-cell engineering reuse on 2026-10-05; not an untouched study",
        paper="https://pubmed.ncbi.nlm.nih.gov/32451460/",
        annotation_url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132465/suppl/GSE132465_GEO_processed_CRC_10X_cell_annotation.txt.gz",
        probe_source=json.loads((audit_dir / "official_matrix_probe.json").read_text()),
        subset_note="Local 63689-cell Korean arm; publication also includes Belgian patients",
        pilot_patients=pilot,
        discovery_patients=eligible[:2],
        heldout_patients=eligible[2:4],
        low_cell_challenge=low[:1],
    )
    save(root / "input_audit.json", record)
    pilot_data = a[a.obs.patient.isin(pilot)].copy()
    return pilot_data, record


def table_equal(left, right):
    for key in left["manifest"]["tables"]:
        # pandas table JSON drops column-axis names; all IDs, values and order still match.
        pd.testing.assert_frame_equal(
            left[key], right[key], check_dtype=False, check_names=False, atol=1e-10, rtol=1e-10
        )


def compare_bases(left, right):
    from scipy.optimize import linear_sum_assignment

    def normalized(fit):
        x = fit["spectra"].mul(fit["feature_scaling"].count_sd_ddof1, axis=1).to_numpy()
        return x / np.linalg.norm(x, axis=1)[:, None]

    similarity = normalized(left) @ normalized(right).T
    i, j = linear_sum_assignment(-similarity)
    return similarity[i, j].tolist()


def replay_joint_fit(a, directory, options, method):
    """Reconstruct pooled inputs for N1's input/config/backend identity guard."""
    saved = _read_analysis(directory)
    settings = saved["manifest"]["settings"]
    rng = np.random.default_rng(settings["random_state"])
    training = []
    for patient in sorted(settings["discovery_patients"]):
        ids = sorted(
            a.obs_names[a.obs.patient.eq(patient) & a.obs.engineering_selection.eq(SELECTION)]
        )
        training.extend(
            sorted(rng.choice(ids, settings["effective_budget"], replace=False))
            if settings["balanced"]
            else ids
        )
    assert set(training) == set(saved["sampling"].index[saved["sampling"].selected_for_fit])
    pooled = ad.AnnData(
        sparse.csr_matrix(a.layers["counts"], dtype=float)[a.obs_names.get_indexer(training)],
        obs=pd.DataFrame(
            {"sample": "__pooled__", "patient": "__pooled__", "malignant": True}, index=training
        ),
        var=pd.DataFrame(index=a.var_names),
    )
    pooled.layers["counts"] = pooled.X.copy()
    return run_malignant_programs(
        pooled,
        **options,
        sample_key="sample",
        patient_key="patient",
        malignant_key="malignant",
        sample_id="__pooled__",
        species="human",
        assay="scRNA-seq",
        method=method,
        random_state=settings["random_state"],
        output_dir=directory / "fit",
        resume=True,
        _scope="joint_discovery",
    )


def run_projection(a, ref_dir, directory, *, partial=False, replay=None):
    reference = load_program_reference(ref_dir)
    before = _file_hash(ref_dir / "analysis.json")
    directory.mkdir(parents=True)
    missing = reference["spectra"].columns.difference(a.var_names).tolist()
    if partial:
        try:
            project_malignant_programs(
                a, model_dir=ref_dir, output_dir=directory / "strict", **COMMON
            )
        except ValueError as exc:
            if "coverage" not in str(exc):
                raise
            strict = str(exc)
        else:
            raise AssertionError("Expected strict missing-gene rejection")
    else:
        strict = "full_coverage"
    projection = project_malignant_programs(
        a,
        model_dir=ref_dir,
        output_dir=directory / "projection",
        **COMMON,
        min_gene_coverage=0.99 if partial else 1,
        min_spectrum_coverage=0.95 if partial else 1,
        min_cells=30,
        max_iter=10000,
    )
    assert _file_hash(ref_dir / "analysis.json") == before
    load_program_reference(ref_dir)  # Recheck all reference table hashes after projection.
    resource = Path("src/scLucid/resources/human_hallmark_v2025.gmt")
    sets = {k: sorted(set(v)) for k, v in read_gmt(str(resource)).items()}
    annotation = annotate_programs(
        ref_dir,
        gene_sets=sets,
        background=list(reference["spectra"].columns),
        resource_name="bundled human Hallmark",
        resource_version=f"v2025; sha256={_file_hash(resource)}",
        resource_species="human",
        output_dir=directory / "annotation",
        top_n=50,
        min_set_size=3,
        max_set_size=500,
        term_categories={
            "HALLMARK_E2F_TARGETS": "cell_cycle",
            "HALLMARK_G2M_CHECKPOINT": "cell_cycle",
            "HALLMARK_HYPOXIA": "stress",
            "HALLMARK_UNFOLDED_PROTEIN_RESPONSE": "stress",
        },
    )
    features = build_program_sample_features(
        directory / "projection",
        reference_dir=ref_dir,
        annotation_dir=directory / "annotation",
        output_dir=directory / "features",
        min_cells=30,
        min_valid_fraction=0.8,
        active_threshold=0.2,
    )
    assert set(features["features"].source_status) == set(reference["catalogue"].source_status)
    assert len(features["features"]) == a.obs["sample"].nunique() * len(reference["catalogue"])
    assert projection["manifest"]["settings"]["convergence_warnings"] == 0
    selected_by_sample = a.obs.engineering_selection.eq(SELECTION).groupby(a.obs["sample"]).sum()
    expected_ok = features["features"].sample_id.map(selected_by_sample).ge(30)
    assert features["features"].loc[expected_ok, "status"].eq("ok").all()
    assert features["features"].loc[~expected_ok, "status"].eq("non_estimable").all()
    assert features["features"].loc[~expected_ok, "mean_usage_fraction"].isna().all()
    if partial:
        assert not projection["cell_audit"].is_training_cell.any()
    for stage, result in [
        ("projection", projection),
        ("annotation", annotation),
        ("features", features),
    ]:
        if replay:
            table_equal(result, _read_analysis(replay / stage))
    audit = projection["cell_audit"]
    summaries = audit.groupby("patient_id").agg(
        n_input=("status", "size"),
        n_training=("is_training_cell", "sum"),
        median_relative_residual=("relative_reconstruction_error", "median"),
    )
    summaries.to_csv(directory / "residual_summary.csv")
    features["features"].to_csv(directory / "sample_features.csv", index=False)
    return dict(
        reference_manifest_sha256=before,
        n_programs=len(reference["catalogue"]),
        source_status=reference["catalogue"].source_status.value_counts().to_dict(),
        missing_genes=missing,
        strict_projection=strict,
        min_retained_basis_mass=float(projection["coverage"].spectrum_coverage.min()),
        gene_coverage=float(projection["coverage"].gene_coverage.min()),
        cell_status=audit.status.value_counts().to_dict(),
        feature_status=features["features"].status.value_counts().to_dict(),
        feature_definition=features["manifest"]["settings"]["feature_definition"],
        median_relative_residual=float(audit.relative_reconstruction_error.median()),
        replay_tables_equal=bool(replay),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=Path("data/lee2020.crc.h5ad"))
    parser.add_argument(
        "--audit-dir", type=Path, default=Path("validation_outputs/nmf_n5_20261014")
    )
    parser.add_argument(
        "--pdac-references", type=Path, default=Path("validation_outputs/nmf_n4_20261014/accepted")
    )
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--replay-of", type=Path)
    args = parser.parse_args()
    started = time.monotonic()
    root = args.output.resolve()
    root.mkdir(parents=True, exist_ok=False)
    a, audit = audit_input(args.input, args.audit_dir, root)
    genes, training = discovery_design(a, audit["discovery_patients"])
    resource = Path("src/scLucid/resources/human_hallmark_v2025.gmt")
    design = dict(
        audit=audit,
        source_sha256=source_hashes(),
        resource_sha256=_file_hash(resource),
        versions={
            p: importlib.metadata.version(p)
            for p in ["numpy", "scipy", "anndata", "scikit-learn", "cnmf"]
        },
        genes=genes,
        training_cell_ids=training,
        gene_selection="author TPM/Fano, discovery-only; 500 variable genes",
        cells_per_patient=250,
        ranks=[2, 3, 4],
        selected_rank=3,
        cnmf_restarts=100,
        seed=42,
        sensitivity_seed=43,
        max_iter=2000,
        projection_max_iter=10000,
        meta_thresholds=[0.75, 0.85, 0.95],
        min_cells=30,
        partial_projection=dict(min_gene_coverage=0.99, min_spectrum_coverage=0.95),
        rank_reason="fixed engineering pilot, not biological optimum",
        selection_note="author CMS1-4 tumor epithelial candidates; malignancy unverified",
        unit_rule="specimen features retained; normal and tumor share patients; no cell-level clinical inference",
        scope="cross-organ engineering compatibility, not independent biological validation",
    )
    save(root / "design.json", design)  # Frozen before any factorization/projection outcome.
    if args.replay_of:
        previous = json.loads((args.replay_of / "design.json").read_text())
        if design != previous:
            raise ValueError("Replay source/input/config/backend differs")
    a.obs.to_csv(root / "pilot_cell_provenance.csv")
    fit_options = dict(
        genes=genes,
        ranks=design["ranks"],
        selected_rank=3,
        selection_note=design["selection_note"],
        counts_provenance=f"local input sha256={audit['input_sha256']}; official 32-gene count probe verified",
        rank_selection_reason=design["rank_reason"],
        min_cells=30,
        max_iter=2000,
    )
    records = {"references": {}, "meta": {}, "sensitivity": {}, "fit_diagnostics": {}}
    fit_root = args.replay_of.resolve() if args.replay_of else root
    with threadpool_limits(limits=1):
        sources = {}
        for method in ["nmf", "cnmf"]:
            joint_dir = fit_root / f"joint_{method}"
            if not args.replay_of:
                joint = run_joint_malignant_programs(
                    a,
                    **COMMON,
                    **fit_options,
                    method=method,
                    discovery_patients=audit["discovery_patients"],
                    cells_per_patient=250,
                    output_dir=joint_dir,
                )
                assert set(joint["fit"]["usage"].index) == set(training)
                assert joint["eligibility"].loc[audit["discovery_patients"], "n_fit"].eq(250).all()
                assert joint["eligibility"].loc[audit["heldout_patients"], "n_fit"].eq(0).all()
            sources[f"crc_joint_{method}"] = joint_dir
            joint_fit = load_program_run(joint_dir / "fit")
            if args.replay_of:
                joint_fit = replay_joint_fit(a, joint_dir, fit_options, method)
            assert joint_fit["diagnostics"].status.eq("ok").all()
            records["fit_diagnostics"][f"joint_{method}"] = json.loads(
                joint_fit["diagnostics"].to_json(orient="records")
            )
            local_dirs = []
            for patient in audit["discovery_patients"]:
                name = f"local_{method}_{patient.split('::')[1]}"
                directory = fit_root / name
                sample_ids = a.obs.loc[
                    a.obs.patient.eq(patient) & a.obs.engineering_selection.eq(SELECTION), "sample"
                ].unique()
                assert len(sample_ids) == 1
                fit = run_malignant_programs(
                    a,
                    **COMMON,
                    **fit_options,
                    method=method,
                    sample_id=sample_ids[0],
                    output_dir=directory,
                    resume=bool(args.replay_of),
                )
                records["fit_diagnostics"][name] = json.loads(
                    fit["diagnostics"].to_json(orient="records")
                )
                assert fit["diagnostics"].status.eq("ok").all()
                local_dirs.append(directory)
                sources[f"crc_{name}"] = directory
            for threshold in design["meta_thresholds"]:
                directory = root / f"meta_{method}_{threshold}"
                meta = derive_meta_programs(
                    local_dirs, output_dir=directory, similarity_threshold=threshold
                )
                assert len(meta["membership"]) == 6
                assert meta["candidates"].n_patients.max() <= 2
                if args.replay_of:
                    table_equal(meta, _read_analysis(args.replay_of / directory.name))
                records["meta"][f"{method}_{threshold}"] = (
                    meta["candidates"].status.value_counts().to_dict()
                )
                if threshold == 0.85:
                    sources[f"crc_meta_{method}"] = directory
            if method == "cnmf":
                for name, extra in [
                    ("unbalanced", {"balanced": False}),
                    ("resampled", {"random_state": 43}),
                ]:
                    previous_sensitivity = (
                        json.loads((args.replay_of / "execution.json").read_text())["sensitivity"][
                            name
                        ]
                        if args.replay_of
                        else {}
                    )
                    repeat_failure = previous_sensitivity.get("status") == "non_estimable"
                    directory = (root if repeat_failure else fit_root) / name
                    if not args.replay_of or repeat_failure:
                        try:
                            run_joint_malignant_programs(
                                a,
                                **COMMON,
                                **fit_options,
                                method=method,
                                discovery_patients=audit["discovery_patients"],
                                cells_per_patient=250,
                                output_dir=directory,
                                **extra,
                            )
                        except ValueError as exc:
                            if str(exc) != "Discovery genes must have positive count variance":
                                raise
                            failed = _read_analysis(directory)
                            ids = failed["sampling"].index[failed["sampling"].selected_for_fit]
                            matrix = sparse.csr_matrix(a.layers["counts"], dtype=float)[
                                a.obs_names.get_indexer(ids)
                            ][:, a.var_names.get_indexer(genes)]
                            _, variance = mean_variance_axis(matrix, axis=0)
                            failure = dict(
                                status="non_estimable",
                                reason=str(exc),
                                constant_genes=list(np.asarray(genes)[variance == 0]),
                                n_fit_by_patient=failed["eligibility"].n_fit.to_dict(),
                            )
                            assert failure["constant_genes"]
                            if args.replay_of:
                                assert failure == previous_sensitivity
                            records["sensitivity"][name] = failure
                            save(root / f"{name}_failure.json", failure)
                            continue
                        if repeat_failure:
                            raise AssertionError(
                                "Previously failed sensitivity unexpectedly succeeded"
                            )
                    fit = load_program_run(directory / "fit")
                    if args.replay_of:
                        fit = replay_joint_fit(a, directory, fit_options, method)
                    assert fit["diagnostics"].status.eq("ok").all()
                    records["sensitivity"][name] = dict(
                        status="ok",
                        matched_cosines=compare_bases(joint_fit, fit),
                        n_fit_by_patient=_read_analysis(directory)["eligibility"].n_fit.to_dict(),
                    )
        records["sensitivity"]["nmf_vs_cnmf"] = compare_bases(
            load_program_run(fit_root / "joint_nmf/fit"),
            load_program_run(fit_root / "joint_cnmf/fit"),
        )
        for name, source in sources.items():
            reference_dir = fit_root / "references" / name
            if not args.replay_of:
                freeze_program_reference(
                    source,
                    output_dir=reference_dir,
                    definition_note="N5 CRC discovery-only engineering dictionary",
                )
            records["references"][name] = run_projection(
                a,
                reference_dir,
                root / "handoff" / name,
                replay=args.replay_of / "handoff" / name if args.replay_of else None,
            )
            heldout = _read_analysis(root / "handoff" / name / "projection")["cell_audit"]
            assert not heldout.loc[
                heldout.patient_id.isin(audit["heldout_patients"]), "is_training_cell"
            ].any()
        for name in ["local_cnmf_A", "joint_nmf", "joint_cnmf", "meta_cnmf"]:
            key = f"pdac_{name}"
            records["references"][key] = run_projection(
                a,
                args.pdac_references / name / "reference",
                root / "handoff" / key,
                partial=True,
                replay=args.replay_of / "handoff" / key if args.replay_of else None,
            )
        # Normal epithelial controls use a separate explicit selection; never enter training.
        control = a.copy()
        control.obs["engineering_selection"] = np.where(
            control.obs.cell_type.eq("Epithelial cells"), SELECTION, "not_selected"
        )
        control_run = project_malignant_programs(
            control,
            model_dir=fit_root / "references/crc_joint_cnmf",
            output_dir=root / "normal_control",
            **COMMON,
            min_cells=30,
            max_iter=10000,
        )
        if args.replay_of:
            table_equal(control_run, _read_analysis(args.replay_of / "normal_control"))
        control_audit = control_run["cell_audit"].join(
            control.obs[["condition", "cell_type", "cell_subtype"]]
        )
        control_audit.to_csv(root / "normal_control_cell_audit.csv")
        control_audit.groupby(
            ["patient_id", "condition"], observed=True
        ).relative_reconstruction_error.agg(["count", "median"]).to_csv(
            root / "normal_control_residuals.csv"
        )
        # Patient-stratified technical alternatives; no cell-level inferential p values.
        counts = sparse.csr_matrix(a.layers["counts"])
        library = np.asarray(counts.sum(axis=1)).ravel()
        covariates = pd.DataFrame(
            {
                "total_counts": library,
                "detected_genes": counts.getnnz(axis=1),
                "mitochondrial_fraction": np.divide(
                    np.asarray(counts[:, a.var_names.str.startswith("MT-")].sum(axis=1)).ravel(),
                    library,
                    out=np.full(a.n_obs, np.nan),
                    where=library > 0,
                ),
            },
            index=a.obs_names,
        )
        rows = []
        usages = control_run["usage_fraction"]
        for (patient, condition), block in control_audit.groupby(
            ["patient_id", "condition"], observed=True
        ):
            ids = block.index[block.status.eq("projected")]
            for program in usages.columns:
                for metric in covariates:
                    rho = (
                        usages.loc[ids, program].corr(
                            covariates.loc[ids, metric], method="spearman"
                        )
                        if len(ids) >= 30
                        else np.nan
                    )
                    rows.append(
                        dict(
                            patient_id=patient,
                            condition=condition,
                            program_id=program,
                            metric=metric,
                            n_cells=len(ids),
                            spearman_rho=rho,
                            status="descriptive" if np.isfinite(rho) else "non_estimable",
                        )
                    )
        pd.DataFrame(rows).to_csv(root / "technical_sensitivity.csv", index=False)
    records.update(
        engineering_status="PASS_BOUNDED_TWO_PROJECT_REUSE",
        biological_validation="NOT_ESTABLISHED",
        limitations=[
            "Candidate selection lacks independent malignancy/CNV evidence; all CMS assignments retained as source labels",
            "Five-patient pilot, two discovery/two held-out plus one low-cell challenge; not full CRC cohort factorization",
            "Held-out CRC patients share study/platform; study already used in Q1 development",
            "PDAC to CRC partial projection is a measured-subspace stress test, not a conserved-program claim",
            "Normal epithelial controls test descriptive specificity only; no validated residual cutoff",
            "No independent technical/batch/CNV adjudication or clinical outcome evaluation",
        ],
        elapsed_seconds=round(time.monotonic() - started, 2),
        platform=platform.platform(),
        source_sha256=source_hashes(),
        replay_of=str(args.replay_of) if args.replay_of else None,
    )
    save(root / "execution.json", records)
    print(
        json.dumps(
            {
                k: records[k]
                for k in [
                    "engineering_status",
                    "biological_validation",
                    "elapsed_seconds",
                    "meta",
                    "sensitivity",
                ]
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
