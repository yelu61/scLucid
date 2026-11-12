"""N5 fixed-500-gene sampling/weight/optimizer sensitivity, without outcome tuning.

No silent feature filtering, redraw-until-success, residual cutoff, or clinical
claim. Sampling replicates are dependent Monte Carlo perturbations, not patients.
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.optimize import linear_sum_assignment
from sklearn.utils.sparsefuncs import mean_variance_axis
from threadpoolctl import threadpool_limits

from scLucid.tumor.program_annotation import (
    _read_analysis,
    freeze_program_reference,
    load_program_reference,
)
from scLucid.tumor.programs import _file_hash, load_program_run, run_malignant_programs
from scLucid.tumor.programs_joint import project_malignant_programs, run_joint_malignant_programs

try:
    from validation.tumor.validate_program_project_reuse import (
        COMMON,
        SELECTION,
        qualify_obs,
        save,
        table_equal,
    )
except ModuleNotFoundError:  # Direct script execution, with src on PYTHONPATH.
    from validate_program_project_reuse import COMMON, SELECTION, qualify_obs, save, table_equal


def match_programs(reference, candidate, top_n=50):
    """One-to-one count-space cosine match on the complete identical gene set."""
    if (
        not reference.columns.is_unique
        or not candidate.columns.is_unique
        or set(reference.columns) != set(candidate.columns)
        or len(reference) != len(candidate)
    ):
        raise ValueError("Require equal ranks and identical unique gene sets")
    candidate = candidate.loc[:, reference.columns]
    x, y = reference.to_numpy(float, copy=True), candidate.to_numpy(float, copy=True)
    if any(not np.isfinite(v).all() or (v < 0).any() or (v.sum(axis=1) <= 0).any() for v in [x, y]):
        raise ValueError("Require finite nonnegative nondegenerate spectra")
    x /= np.linalg.norm(x, axis=1)[:, None]
    y /= np.linalg.norm(y, axis=1)[:, None]
    similarity = x @ y.T
    rows, cols = linear_sum_assignment(-similarity)
    best_targets = similarity.argmax(axis=1)
    matches = []
    for i, j in zip(rows, cols):
        left, right = reference.iloc[i], candidate.iloc[j]
        left_set = set(left[left > 0].nlargest(top_n).index)
        right_set = set(right[right > 0].nlargest(top_n).index)
        ordered = np.sort(similarity[i])
        matches.append(
            dict(
                program_id=reference.index[i],
                matched_program_id=candidate.index[j],
                cosine=float(similarity[i, j]),
                top_gene_jaccard=len(left_set & right_set) / len(left_set | right_set),
                best_match_margin=float(ordered[-1] - ordered[-2]) if len(ordered) > 1 else np.nan,
                collision=bool(np.sum(best_targets == best_targets[i]) > 1),
            )
        )
    return pd.DataFrame(matches)


def case_grid():
    cases = []
    for method in ["nmf", "cnmf"]:
        for mode, budgets, seeds in [
            ("balanced", [250], range(42, 52)),
            ("pooled_equal_total", [250], range(42, 52)),
            ("balanced", [100, 350], range(42, 47)),
            ("all_cells", [0], [42]),
        ]:
            for budget in budgets:
                for seed in seeds:
                    cases.append(
                        dict(
                            method=method,
                            mode=mode,
                            budget=budget,
                            sample_seed=seed,
                            fit_seed=42,
                            patient=None,
                        )
                    )
        for seed in [43, 44]:
            for mode, budget in [("balanced", 250), ("all_cells", 0)]:
                cases.append(
                    dict(
                        method=method,
                        mode=mode,
                        budget=budget,
                        sample_seed=42,
                        fit_seed=seed,
                        patient=None,
                    )
                )
        for patient in ["GSE132465::SMC01", "GSE132465::SMC02"]:
            cases.append(
                dict(
                    method=method,
                    mode="local_full",
                    budget=0,
                    sample_seed=42,
                    fit_seed=42,
                    patient=patient,
                )
            )
            for seed in range(42, 47):
                cases.append(
                    dict(
                        method=method,
                        mode="local_subsample",
                        budget=250,
                        sample_seed=seed,
                        fit_seed=42,
                        patient=patient,
                    )
                )
    for case in cases:
        case["case_id"] = "_".join(
            str(case[k]).replace("::", "-")
            for k in ["method", "mode", "budget", "sample_seed", "fit_seed", "patient"]
        )
    return cases


def sampled_input(discovery, case):
    """Explicit same-total pooled sampling; original author selection labels survive."""
    if case["mode"] in {"balanced", "all_cells"}:
        return discovery
    ids = sorted(
        discovery.obs_names
        if case["patient"] is None
        else discovery.obs_names[discovery.obs.patient.eq(case["patient"])]
    )
    if case["mode"] != "local_full":
        budget = case["budget"] * (2 if case["mode"] == "pooled_equal_total" else 1)
        ids = sorted(np.random.default_rng(case["sample_seed"]).choice(ids, budget, replace=False))
    return discovery[ids].copy()


def training_ids(data, case):
    if case["mode"] != "balanced":
        return list(data.obs_names)
    rng = np.random.default_rng(case["sample_seed"])
    result = []
    for patient in sorted(data.obs.patient.unique()):
        ids = sorted(data.obs_names[data.obs.patient.eq(patient)])
        result.extend(sorted(rng.choice(ids, case["budget"], replace=False)))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--previous", type=Path, default=Path("validation_outputs/nmf_n5_20261014/accepted_final")
    )
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--replay-of", type=Path)
    args = parser.parse_args()
    root = args.output.resolve()
    root.mkdir(parents=True, exist_ok=False)
    started = time.monotonic()
    previous = json.loads((args.previous / "design.json").read_text())
    source = Path(previous["audit"]["input_path"])
    assert _file_hash(source) == previous["audit"]["input_sha256"]
    a = ad.read_h5ad(source)
    a.obs = qualify_obs(a.obs)
    a = a[a.obs.patient.isin(previous["audit"]["pilot_patients"])].copy()
    selected = a.obs.engineering_selection.eq(SELECTION)
    discovery = a[selected & a.obs.patient.isin(previous["audit"]["discovery_patients"])].copy()
    evaluation = a[selected & a.obs.patient.isin(previous["audit"]["heldout_patients"])].copy()
    genes = previous["genes"]
    assert len(genes) == 500
    files = [
        Path(__file__),
        Path("validation/tumor/validate_program_project_reuse.py"),
        *[
            Path("src/scLucid/tumor") / f"{n}.py"
            for n in ["programs", "programs_joint", "program_annotation", "meta_programs"]
        ],
    ]
    design = dict(
        source_sha256={str(p.resolve()): _file_hash(p) for p in files},
        input_sha256=_file_hash(source),
        previous_design_sha256=_file_hash(args.previous / "design.json"),
        genes=genes,
        cases=case_grid(),
        rank=3,
        cnmf_restarts=100,
        max_iter=2000,
        projection_max_iter=10000,
        zero_variance_policy="keep_unexpressed",
        full_gene_coverage=True,
        comparison_thresholds=dict(cosine=0.85, top_gene_jaccard=0.5),
        thresholds_role="descriptive engineering thresholds, not biological validation",
        discovery_patients=previous["audit"]["discovery_patients"],
        evaluation_patients=previous["audit"]["heldout_patients"],
        boundary="two discovery donors; sampling replicates are not independent patients; fixed old gene set, no held-out tuning",
        old_failure_manifest_sha256=_file_hash(args.previous / "resampled/fit/manifest.json"),
    )
    save(root / "design.json", design)
    if args.replay_of:
        assert design == json.loads((args.replay_of / "design.json").read_text())
    opts = dict(
        genes=genes,
        ranks=[3],
        selected_rank=3,
        min_cells=30,
        max_iter=2000,
        selection_note=previous["selection_note"],
        counts_provenance=f"N5 raw counts sha256={design['input_sha256']}",
        rank_selection_reason="fixed original N5 engineering K=3; no outcome tuning",
        zero_variance_policy="keep_unexpressed",
    )
    fit_root = args.replay_of.resolve() if args.replay_of else root
    outcomes, matches, gene_rows = [], [], []
    with threadpool_limits(limits=1):
        # Replay the original strict failure in new paths; never rewrite historical failures.
        for method in ["nmf", "cnmf"]:
            try:
                run_joint_malignant_programs(
                    discovery,
                    **COMMON,
                    **dict(opts, zero_variance_policy="error"),
                    method=method,
                    discovery_patients=design["discovery_patients"],
                    cells_per_patient=250,
                    sampling_random_state=43,
                    random_state=42,
                    output_dir=root / f"strict_{method}",
                )
            except ValueError as exc:
                assert str(exc) == "Discovery genes must have positive count variance"
                assert (
                    _read_analysis(root / f"strict_{method}")["manifest"]["settings"]["status"]
                    == "failed"
                )
            else:
                raise AssertionError("Strict variance failure was not reproduced")
        references, projections = {}, {}
        for case in design["cases"]:
            name = case["case_id"]
            target = root / "cases" / name
            target.mkdir(parents=True)
            data = sampled_input(discovery, case)
            ids = training_ids(data, case)
            counts = sparse.csr_matrix(data.layers["counts"], dtype=float)[
                data.obs_names.get_indexer(ids)
            ][:, data.var_names.get_indexer(genes)]
            _, variance = mean_variance_axis(counts, axis=0)
            for gene, n, sd in zip(
                genes, counts.getnnz(axis=0), np.sqrt(variance * len(ids) / (len(ids) - 1))
            ):
                gene_rows.append(
                    dict(case_id=name, gene_id=gene, n_detected=int(n), observed_sd=float(sd))
                )
            unit_counts = data.obs.loc[ids].patient.value_counts().sort_index().to_dict()
            item = {
                **case,
                "n_fit": len(ids),
                "patient_counts": json.dumps(unit_counts, sort_keys=True),
                "n_unexpressed": int((np.asarray(counts.sum(axis=0)).ravel() == 0).sum()),
                "strict_would_reject": bool((variance == 0).any()),
            }
            directory = fit_root / "cases" / name
            try:
                if args.replay_of:
                    fit = load_program_run(
                        directory / ("model" if case["patient"] else "model/fit")
                    )
                    assert set(fit["manifest"]["cell_ids"]) == set(ids)
                elif case["patient"]:
                    fit = run_malignant_programs(
                        data,
                        **COMMON,
                        **opts,
                        method=case["method"],
                        sample_id=data.obs["sample"].iloc[0],
                        random_state=case["fit_seed"],
                        output_dir=directory / "model",
                    )
                else:
                    joint = run_joint_malignant_programs(
                        data,
                        **COMMON,
                        **opts,
                        method=case["method"],
                        discovery_patients=design["discovery_patients"],
                        cells_per_patient=max(30, case["budget"]),
                        random_state=case["fit_seed"],
                        sampling_random_state=case["sample_seed"],
                        balanced=case["mode"] == "balanced",
                        output_dir=directory / "model",
                    )
                    fit = joint["fit"]
                assert list(fit["spectra"].columns) == genes
                assert set(fit["usage"].index) == set(ids)
                if args.replay_of:
                    ref = load_program_reference(directory / "reference")
                else:
                    ref = freeze_program_reference(
                        directory / "model",
                        output_dir=directory / "reference",
                        definition_note="N5 fixed-gene sampling sensitivity; source-local/private status unchanged",
                    )
                ref_hash = _file_hash(directory / "reference/analysis.json")
                project = project_malignant_programs(
                    evaluation,
                    **COMMON,
                    model_dir=directory / "reference",
                    output_dir=target / "projection",
                    min_cells=30,
                    max_iter=10000,
                )
                assert not project["cell_audit"].is_training_cell.any()
                assert project["coverage"].gene_coverage.eq(1).all()
                assert _file_hash(directory / "reference/analysis.json") == ref_hash
                if args.replay_of:
                    table_equal(project, _read_analysis(directory / "projection"))
                item.update(
                    status=(
                        "review"
                        if fit["diagnostics"].status.ne("ok").any()
                        or project["manifest"]["settings"]["convergence_warnings"]
                        else "ok"
                    ),
                    median_heldout_residual=float(
                        project["cell_audit"].relative_reconstruction_error.median()
                    ),
                    within_restart_silhouette=fit["diagnostics"].filtered_component_silhouette.iloc[
                        0
                    ],
                    zero_weight_verified=bool(
                        fit["spectra"]
                        .loc[:, fit["feature_scaling"].status.eq("unexpressed_retained")]
                        .eq(0)
                        .all()
                        .all()
                    ),
                )
                references[name], projections[name] = ref, project
            except Exception as exc:
                if args.replay_of:
                    raise
                item.update(status="failed", error=f"{type(exc).__name__}: {exc}")
            outcomes.append(item)
            save(
                target / "case.json",
                {k: v for k, v in item.items() if not isinstance(v, float) or np.isfinite(v)},
            )
            print(f"{name}: {item['status']} (zero genes={item['n_unexpressed']})", flush=True)
        for case, item in zip(design["cases"], outcomes):
            baseline = next(
                c
                for c in design["cases"]
                if c["method"] == case["method"]
                and c["patient"] == case["patient"]
                and c["fit_seed"] == 42
                and c["sample_seed"] == 42
                and c["mode"] == ("local_full" if case["patient"] else "balanced")
                and c["budget"] == (0 if case["patient"] else 250)
            )
            base_name, name = baseline["case_id"], case["case_id"]
            if base_name not in references:
                raise RuntimeError("Baseline fit failed; comparisons undefined")
            base = references[base_name]["spectra"]
            if name not in references:
                matched = pd.DataFrame(
                    {"program_id": base.index, "cosine": np.nan, "top_gene_jaccard": np.nan}
                )
            else:
                matched = match_programs(base, references[name]["spectra"])
                for row in matched.itertuples():
                    left = projections[base_name]["usage_fraction"][row.program_id]
                    right = projections[name]["usage_fraction"][row.matched_program_id]
                    position = matched.program_id.eq(row.program_id)
                    matched.loc[position, "heldout_usage_spearman"] = left.corr(
                        right, method="spearman"
                    )
                    means = (left - right).groupby(evaluation.obs.patient).mean().abs()
                    matched.loc[position, "max_heldout_patient_mean_shift"] = means.max()
            matched["passes_descriptive_thresholds"] = (
                matched.cosine.ge(0.85)
                & matched.top_gene_jaccard.ge(0.5)
                & (item["status"] == "ok")
            )
            for key in [
                "case_id",
                "method",
                "mode",
                "budget",
                "sample_seed",
                "fit_seed",
                "patient",
            ]:
                matched[key] = case[key]
            matched["is_baseline"] = name == base_name
            matched["fit_status"] = item["status"]
            matches.append(matched)
        # Existing references retain full/partial coverage and numerical projection behavior.
        for key in ["crc_joint_cnmf", "pdac_joint_cnmf"]:
            old_dir = (
                args.previous / "references" / key
                if key.startswith("crc")
                else Path("validation_outputs/nmf_n4_20261014/accepted/joint_cnmf/reference")
            )
            old_hash = _file_hash(old_dir / "analysis.json")
            result = project_malignant_programs(
                a,
                **COMMON,
                model_dir=old_dir,
                output_dir=root / f"legacy_{key}",
                min_cells=30,
                max_iter=10000,
                min_gene_coverage=1 if key.startswith("crc") else 0.99,
                min_spectrum_coverage=1 if key.startswith("crc") else 0.95,
            )
            table_equal(result, _read_analysis(args.previous / "handoff" / key / "projection"))
            assert _file_hash(old_dir / "analysis.json") == old_hash
    pd.DataFrame(outcomes).to_csv(root / "runs.csv", index=False)
    pd.DataFrame(gene_rows).to_csv(root / "gene_support.csv", index=False)
    match = pd.concat(matches, ignore_index=True)
    match.to_csv(root / "matches.csv", index=False)
    # Failures remain in denominators; self-comparison baselines do not count as replicates.
    match.loc[~match.is_baseline].groupby(
        ["method", "mode", "budget", "fit_seed", "patient", "program_id"], dropna=False
    ).agg(
        n_planned=("case_id", "size"),
        n_ok=("fit_status", lambda s: s.eq("ok").sum()),
        n_pass=("passes_descriptive_thresholds", "sum"),
        median_cosine=("cosine", "median"),
        min_cosine=("cosine", "min"),
        median_jaccard=("top_gene_jaccard", "median"),
        min_heldout_usage_spearman=("heldout_usage_spearman", "min"),
        max_patient_mean_shift=("max_heldout_patient_mean_shift", "max"),
    ).reset_index().to_csv(
        root / "stability_summary.csv", index=False
    )
    if args.replay_of:
        for name in ["runs.csv", "gene_support.csv", "matches.csv", "stability_summary.csv"]:
            pd.testing.assert_frame_equal(
                pd.read_csv(root / name),
                pd.read_csv(args.replay_of / name),
                check_dtype=False,
                atol=1e-10,
                rtol=1e-10,
            )
    assert (
        _file_hash(args.previous / "resampled/fit/manifest.json")
        == design["old_failure_manifest_sha256"]
    )
    save(
        root / "execution.json",
        dict(
            status="COMPLETE_ENGINEERING_EVALUATION",
            biological_validation="NOT_ESTABLISHED",
            n_planned=len(outcomes),
            fit_status=pd.DataFrame(outcomes).status.value_counts().to_dict(),
            seconds=round(time.monotonic() - started, 2),
            replay=bool(args.replay_of),
            source_sha256=design["source_sha256"],
            old_failures_preserved=True,
            legacy_projection_tables_equal=True,
            all_genes_retained=True,
            limitation=design["boundary"],
        ),
    )


if __name__ == "__main__":
    main()
