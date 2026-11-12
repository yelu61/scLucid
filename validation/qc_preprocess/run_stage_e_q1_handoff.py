#!/usr/bin/env python3
"""Run the controlled QC/PP -> saved H5AD -> paired-Q1 engineering handoff.

This is a synthetic engineering regression, not biological validation. Every
preregistered policy variant is retained; none is selected by a Q1 result.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import runpy
import sys
import traceback
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import t as student_t
from scipy.stats import ttest_rel

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import scLucid as scl

Q1_EXAMPLE = REPO_ROOT / "examples/02_key_api/q1_composition_state.py"
STATE_GENES = [f"STATE_{index}" for index in range(4)]
POPULATIONS = ["A", "B"]


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _file_record(path: Path) -> dict[str, object]:
    path = path.resolve()
    return {"path": str(path), "bytes": path.stat().st_size, "sha256": _sha256(path)}


def _write_json(path: Path, payload: object) -> None:
    with path.open("x", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, allow_nan=False)
        handle.write("\n")


def _matrix_equal(left, right) -> bool:
    if left.shape != right.shape:
        return False
    if sparse.issparse(left) or sparse.issparse(right):
        return (sparse.csr_matrix(left) != sparse.csr_matrix(right)).nnz == 0
    return bool(np.array_equal(np.asarray(left), np.asarray(right)))


def _state_score(adata: ad.AnnData) -> np.ndarray:
    positions = adata.var_names.get_indexer(STATE_GENES)
    if (positions < 0).any() or "normalized_full" not in adata.layers:
        raise ValueError("The verified PP output lacks the preregistered score source")
    matrix = adata.layers["normalized_full"][:, positions]
    if sparse.issparse(matrix):
        return np.asarray(matrix.mean(axis=1, dtype=np.float64)).ravel()
    return np.asarray(matrix, dtype=np.float64).mean(axis=1)


def make_fixture(
    path: Path,
    *,
    n_donors: int = 6,
    cells_per_stratum: int = 6,
    seed: int = 20261111,
) -> ad.AnnData:
    """Generate paired samples with planted population and state structure."""
    if n_donors < 3 or cells_per_stratum < 2:
        raise ValueError("The paired engineering fixture needs >=3 donors and >=2 cells/stratum")
    rng = np.random.default_rng(seed)
    rows: list[dict[str, str]] = []
    matrices: list[np.ndarray] = []
    var_names = ["MT-ND1", "MT-ND2", *STATE_GENES]
    var_names += [f"POPA_{index}" for index in range(6)]
    var_names += [f"POPB_{index}" for index in range(6)]
    var_names += [f"GENE_{index}" for index in range(120)]
    for donor in range(n_donors):
        for visit, condition in enumerate(("before", "after")):
            for population in POPULATIONS:
                # One additional A cell after baseline plants a composition contrast.
                n_cells = cells_per_stratum + int(visit and population == "A")
                for replicate in range(n_cells):
                    rate = np.full(len(var_names), 0.7)
                    rate[:2] = 0.12
                    rate[2:6] = 1.0 + visit * (donor + 1) * 0.35
                    rate[6:12 if population == "A" else 18] = 3.0
                    matrices.append(rng.poisson(rate).astype(np.int32))
                    rows.append(
                        {
                            "sample": f"d{donor}_{condition}",
                            "donor": f"d{donor}",
                            "condition": condition,
                            "population": population,
                            "cell_id": f"d{donor}_{condition}_{population}_{replicate}",
                        }
                    )
    matrix = np.vstack(matrices)
    adata = ad.AnnData(
        X=sparse.csr_matrix(matrix),
        obs=pd.DataFrame(rows).set_index("cell_id"),
        var=pd.DataFrame(index=var_names),
    )
    adata.layers["counts"] = adata.X.copy()
    adata.write_h5ad(path)
    return adata


def _context() -> scl.ProjectContext:
    return scl.ProjectContext(
        dataset_type="normal_tissue",
        tissue_type="normal_tissue",
        species="human",
        assay="synthetic_umi_counts",
        sample_key="sample",
        condition_key="condition",
        experimental_unit_key="donor",
        paired_key="donor",
        cell_type_key="population",
        is_multi_sample=True,
        input_provenance="filtered_counts",
    )


def _preregistration(
    source: Path,
    qc_variants: tuple[str, ...],
    pp_variants: tuple[str, ...],
) -> dict[str, object]:
    qc_definitions = {
        "recommended": {"execution": {}},
        "retain_removals": {"execution": {"filter_remove": False}},
    }
    pp_definitions = {
        "baseline": {},
        "deviance": {"feature_selection_method": "deviance"},
        "pearson_residuals": {"normalization_method": "pearson_residuals"},
        "pearson_residuals_deviance": {
            "normalization_method": "pearson_residuals",
            "feature_selection_method": "deviance",
        },
    }
    for name in qc_variants:
        if name not in qc_definitions:
            raise ValueError(f"Unknown preregistered QC variant: {name}")
    for name in pp_variants:
        if name not in pp_definitions:
            raise ValueError(f"Unknown preregistered Preprocess variant: {name}")
    return {
        "schema_version": "sclucid_stage_e_q1_handoff_preregistration_v1",
        "evidence_role": "engineering_synthetic_regression",
        "scientific_performance": "NOT_EVALUATED",
        "source": _file_record(source),
        "population_universe": POPULATIONS,
        "qc_variants": {name: qc_definitions[name] for name in qc_variants},
        "preprocess_variants": {name: pp_definitions[name] for name in pp_variants},
        "score_definitions": {
            "state": (
                "Arithmetic cell-level mean of STATE_0..STATE_3 in layers[normalized_full], "
                "recomputed after verified PP H5AD readback; stage_e_score_v1"
            )
        },
        "design": {
            "sample_col": "sample",
            "population_col": "population",
            "condition_col": "condition",
            "experimental_unit_col": "donor",
            "pairing_col": "donor",
            "method": "paired_t",
            "contrasts": [["before", "after"]],
            "score_keys": ["state"],
            "min_samples_per_condition": 3,
        },
        "design_branch": {"id": "paired_two_condition", "version": 1},
        "features": {
            "min_cells": 3,
            "pseudocount": 0.5,
            "denominator": "all cells in the verified QC/PP output; fixed universe A and B",
        },
        "selection_rule": "REPORT_ALL; no selection by p-value, effect direction or magnitude",
        "interpretation_limit": (
            "PP discovery-only variants need not change normalized_full or Q1 scores; "
            "invariance is an engineering observation, not evidence of biological robustness."
        ),
        "q1_source": _file_record(Q1_EXAMPLE),
        "runner_source": _file_record(Path(__file__).resolve()),
    }


def _variant_card(card: scl.DecisionCard, policy, label: str) -> scl.DecisionCard:
    result = card.model_copy(deep=True)
    result.policy = policy
    result.recommended = f"Preregistered Stage E sensitivity variant: {label}"
    result.reason = "Execute the frozen engineering sensitivity variant without Q1-based selection."
    return result


def _q1_spec(preregistration: dict[str, object]) -> dict[str, object]:
    return {
        "input_path": "q1_input.h5ad",
        "question": "Controlled paired composition/state handoff after saved QC and preprocessing",
        "provenance": {
            "source": "Locally generated paired count fixture; no patient-derived observations",
            "assay": "Synthetic UMI-like integer counts for engineering only",
            "annotation": "Planted A/B population labels fixed before QC/PP execution",
            "design_limitations": (
                "No biological truth, external validity, clinical interpretation or method ranking"
            ),
            "evidence_role": "engineering synthetic QC/PP-to-Q1 regression",
            "score_definitions": preregistration["score_definitions"],
        },
        "design": preregistration["design"],
        "design_branch": preregistration["design_branch"],
        "features": preregistration["features"],
    }


def _run_q1(spec_path: Path, output_dir: Path) -> None:
    previous = {key: os.environ.get(key) for key in ("SCLUCID_Q1_SPEC", "SCLUCID_Q1_OUT")}
    os.environ["SCLUCID_Q1_SPEC"] = str(spec_path)
    os.environ["SCLUCID_Q1_OUT"] = str(output_dir)
    os.environ.setdefault("MPLBACKEND", "Agg")
    try:
        runpy.run_path(str(Q1_EXAMPLE), run_name="__main__")
    finally:
        for key, value in previous.items():
            if value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = value


def _assert_close(actual, expected, label: str) -> None:
    if not np.allclose(
        np.asarray(actual, dtype=float),
        np.asarray(expected, dtype=float),
        rtol=1e-10,
        atol=1e-10,
        equal_nan=True,
    ):
        raise ValueError(f"Independent Q1 audit mismatch: {label}")


def _audit_features(features: pd.DataFrame, obs: pd.DataFrame, spec: dict) -> None:
    design = spec["design"]
    sample, population = design["sample_col"], design["population_col"]
    expected_counts = pd.crosstab(obs[sample].astype(str), obs[population].astype(str))
    expected_counts = expected_counts.reindex(columns=POPULATIONS, fill_value=0)
    samples = expected_counts.index
    if len(features) != len(samples) * len(POPULATIONS):
        raise ValueError("Q1 omitted a sample x population row")
    if features.duplicated([sample, population]).any():
        raise ValueError("Q1 has duplicate sample x population rows")
    actual_counts = features.pivot(index=sample, columns=population, values="n_cells")
    actual_counts = actual_counts.reindex(index=samples, columns=POPULATIONS)
    _assert_close(actual_counts.to_numpy(), expected_counts.to_numpy(), "cell counts")
    totals = features[sample].map(expected_counts.sum(axis=1)).to_numpy(dtype=float)
    _assert_close(features["total_cells"], totals, "sample denominators")
    _assert_close(features["proportion"], features["n_cells"] / totals, "proportions")
    logs = np.log(expected_counts.to_numpy(dtype=float) + spec["features"]["pseudocount"])
    expected_clr = logs - logs.mean(axis=1, keepdims=True)
    actual_clr = features.pivot(index=sample, columns=population, values="abundance_clr")
    _assert_close(actual_clr.reindex(index=samples, columns=POPULATIONS), expected_clr, "CLR")
    means = obs.groupby([sample, population], observed=True)["state"].mean()
    for row in features.itertuples():
        n_cells = int(row.n_cells)
        expected = float(means.loc[(str(getattr(row, sample)), str(row.population))])
        if n_cells < spec["features"]["min_cells"]:
            expected = np.nan
        _assert_close([row.state], [expected], f"state mean {row.population}")
        if bool(row.state_eligible) != (n_cells >= spec["features"]["min_cells"]):
            raise ValueError("Q1 state eligibility does not match the frozen threshold")
        if row.denominator != spec["features"]["denominator"]:
            raise ValueError("Q1 denominator changed")
        if json.loads(row.population_universe) != POPULATIONS:
            raise ValueError("Q1 population universe changed")


def _audit_effects(effects: pd.DataFrame, features: pd.DataFrame, spec: dict) -> None:
    expected_keys = {
        (population, score)
        for population in POPULATIONS
        for score in ("abundance_clr", "state")
    }
    if set(zip(effects["group"], effects["score"])) != expected_keys or len(effects) != 4:
        raise ValueError("Q1 effect rows do not cover every population and score")
    for row in effects.itertuples():
        block = features.loc[features["population"].astype(str).eq(str(row.group))]
        pair = block.pivot(index="donor", columns="condition", values=str(row.score))
        complete = pair[["before", "after"]].dropna()
        before = complete["before"].to_numpy(dtype=float)
        after = complete["after"].to_numpy(dtype=float)
        delta = after - before
        if int(row.n_pairs) != len(complete):
            raise ValueError("Q1 complete-pair count mismatch")
        _assert_close([row.mean_condition1, row.mean_condition2], [before.mean(), after.mean()], "means")
        _assert_close([row.difference], [delta.mean()], "paired effect")
        if row.status == "ok":
            se = float(np.std(delta, ddof=1) / np.sqrt(len(delta)))
            test = ttest_rel(after, before)
            margin = float(student_t.ppf(0.975, len(delta) - 1) * se)
            _assert_close(
                [row.standard_error, row.statistic, row.p_value, row.ci_low, row.ci_high],
                [se, test.statistic, test.pvalue, delta.mean() - margin, delta.mean() + margin],
                "paired inference",
            )
        elif not str(row.reason).strip():
            raise ValueError("Non-estimable Q1 effect lacks an explicit reason")


def audit_q1_outputs(variant_dir: Path) -> dict[str, object]:
    """Independently recompute the handoff and verify all declared file hashes."""
    variant_dir = variant_dir.resolve()
    final_path = variant_dir / "preprocess_result.h5ad"
    verification = scl.verify_h5ad_run_evidence(final_path)
    if verification["status"] != "COMPLETE":
        raise ValueError(f"Final QC/PP evidence is incomplete: {verification['issues']}")
    final = ad.read_h5ad(final_path)
    q1_input_path = variant_dir / "q1_input.h5ad"
    q1_input = ad.read_h5ad(q1_input_path)
    if not final.obs_names.equals(q1_input.obs_names):
        raise ValueError("Cell identity/order changed between verified PP output and Q1 input")
    for column in ("sample", "donor", "condition", "population"):
        if not final.obs[column].astype(str).equals(q1_input.obs[column].astype(str)):
            raise ValueError(f"Q1 input metadata changed: {column}")
    _assert_close(q1_input.obs["state"], _state_score(final), "score source after H5AD readback")

    source = ad.read_h5ad(variant_dir.parent / "fixture.h5ad")
    retained = source[final.obs_names].to_memory()
    if not _matrix_equal(retained.layers["counts"], final.layers["counts"]):
        raise ValueError("Raw counts were not preserved through the saved QC/PP chain")

    q1_dir = variant_dir / "q1"
    run_record = json.loads((q1_dir / "run.json").read_text())
    spec = json.loads((variant_dir / "q1_spec.json").read_text())
    if json.loads((q1_dir / "specification.json").read_text()) != spec:
        raise ValueError("Q1 exported specification differs from the preregistered variant")
    if run_record["input"] != _file_record(q1_input_path):
        raise ValueError("Q1 input file hash/readback mismatch")
    if run_record["specification_source"] != _file_record(variant_dir / "q1_spec.json"):
        raise ValueError("Q1 specification hash/readback mismatch")
    preregistration = json.loads((variant_dir.parent / "preregistered_policies.json").read_text())
    if (
        run_record["source"] != _file_record(Q1_EXAMPLE)
        or run_record["source"] != preregistration["q1_source"]
    ):
        raise ValueError("Q1 executed-source hash does not match the preregistration")
    for implementation in run_record["implementation"]:
        if _file_record(Path(implementation["path"])) != implementation:
            raise ValueError("Q1 implementation source hash/readback mismatch")
    for record in run_record["outputs"]:
        if _file_record(Path(record["path"])) != record:
            raise ValueError(f"Q1 output hash/readback mismatch: {record['path']}")
    features = pd.read_csv(q1_dir / "population_features.csv")
    effects = pd.read_csv(q1_dir / "abundance_state_effects.csv")
    _audit_features(features, q1_input.obs, spec)
    _audit_effects(effects, features, spec)
    sample_design = pd.read_csv(q1_dir / "sample_design.csv")
    expected_design = q1_input.obs[["sample", "donor", "condition"]].drop_duplicates()
    if len(sample_design) != len(expected_design) or len(sample_design) != final.obs["sample"].nunique():
        raise ValueError("Q1 sample design is incomplete")
    actual_map = sample_design.astype(str).sort_values("sample").reset_index(drop=True)
    expected_map = expected_design.astype(str).sort_values("sample").reset_index(drop=True)
    if not actual_map.equals(expected_map):
        raise ValueError("Q1 sample/donor/condition mapping differs from the reloaded cells")
    return {
        "status": "PASS",
        "checks": [
            "complete_qc_pp_evidence", "cell_and_sample_identity", "counts_preservation",
            "score_recomputed_from_saved_normalized_full", "sample_population_counts",
            "fixed_denominator_and_clr", "paired_effects", "q1_file_hashes",
        ],
        "verification": verification,
        "q1_run": _file_record(q1_dir / "run.json"),
    }


def _execute_variant(
    variant_dir: Path,
    source: Path,
    preregistration: dict[str, object],
    qc_name: str,
    pp_name: str,
) -> dict[str, object]:
    variant_dir.mkdir()
    raw = ad.read_h5ad(source)
    qc_review = scl.recommend_qc_policy(raw, _context())
    if qc_review.status == "BLOCKED":
        raise RuntimeError(f"Synthetic fixture QC was blocked: {qc_review.policy.blockers}")
    qc_overrides = preregistration["qc_variants"][qc_name]
    qc_policy = qc_review.policy.model_copy(
        deep=True,
        update={
            "policy_id": f"STAGE-E-QC-{qc_name}",
            "execution": {**qc_review.policy.execution, **qc_overrides["execution"]},
        },
    )
    qc_result = scl.apply_qc_policy(raw, qc_policy)
    qc_delivery = scl.save_run_evidence_h5ad(
        qc_result,
        variant_dir / "qc_result.h5ad",
        card=_variant_card(qc_review, qc_policy, qc_name),
        bundle_dir=variant_dir / "qc_evidence",
    )
    qc_verification = scl.verify_h5ad_run_evidence(variant_dir / "qc_result.h5ad")
    if qc_verification["status"] != "COMPLETE":
        raise ValueError(f"QC H5AD verification failed: {qc_verification['issues']}")
    qc_reloaded = ad.read_h5ad(variant_dir / "qc_result.h5ad")

    pp_review = scl.recommend_preprocess_policy(qc_reloaded, _context(), consumer="exploration")
    if pp_review.status == "BLOCKED":
        raise RuntimeError(f"Synthetic fixture PP was blocked: {pp_review.policy.blockers}")
    pp_policy = pp_review.policy.model_copy(
        deep=True,
        update={
            "policy_id": f"STAGE-E-PP-{qc_name}-{pp_name}",
            **preregistration["preprocess_variants"][pp_name],
        },
    )
    pp_result = scl.apply_preprocess_policy(qc_reloaded, pp_policy)
    scl.save_run_evidence_h5ad(
        pp_result,
        variant_dir / "preprocess_result.h5ad",
        card=_variant_card(pp_review, pp_policy, pp_name),
        bundle_dir=variant_dir / "preprocess_evidence",
        upstream={"qc": qc_delivery["bundle"]},
    )
    verification = scl.verify_h5ad_run_evidence(variant_dir / "preprocess_result.h5ad")
    if verification["status"] != "COMPLETE":
        raise ValueError(f"PP H5AD verification failed: {verification['issues']}")
    final = ad.read_h5ad(variant_dir / "preprocess_result.h5ad")
    q1_obs = final.obs[["sample", "donor", "condition", "population"]].copy()
    q1_obs["state"] = _state_score(final)
    q1_input = ad.AnnData(np.ones((final.n_obs, 1)), obs=q1_obs)
    q1_input.write_h5ad(variant_dir / "q1_input.h5ad")
    spec_path = variant_dir / "q1_spec.json"
    _write_json(spec_path, _q1_spec(preregistration))
    _run_q1(spec_path, variant_dir / "q1")
    audit = audit_q1_outputs(variant_dir)
    q1_run = json.loads((variant_dir / "q1" / "run.json").read_text())
    return {
        "status": "COMPLETED",
        "variant_dir": str(variant_dir.resolve()),
        "qc_policy_id": qc_policy.policy_id,
        "preprocess_policy_id": pp_policy.policy_id,
        "qc_remove_names": len(qc_policy.remove_obs_names),
        "qc_removed": qc_result.result["n_removed"],
        "final_cells": final.n_obs,
        "h5ad_verification": verification,
        "q1_output_dir": str((variant_dir / "q1").resolve()),
        "q1": {
            key: q1_run[key]
            for key in (
                "execution_status", "scientific_performance", "cells", "samples",
                "biological_units", "population_universe", "effect_status_counts",
            )
        },
        "independent_audit": audit,
    }


def run(
    output_dir: Path,
    *,
    n_donors: int = 6,
    cells_per_stratum: int = 6,
    qc_variants: tuple[str, ...] = ("recommended", "retain_removals"),
    pp_variants: tuple[str, ...] = ("baseline", "deviance", "pearson_residuals_deviance"),
) -> dict[str, object]:
    """Execute every frozen variant and return the engineering-only summary."""
    output_dir = output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    if any(output_dir.iterdir()):
        raise FileExistsError("Use a new or empty Stage E output directory")
    source = output_dir / "fixture.h5ad"
    make_fixture(source, n_donors=n_donors, cells_per_stratum=cells_per_stratum)
    preregistration = _preregistration(source, qc_variants, pp_variants)
    preregistration_path = output_dir / "preregistered_policies.json"
    _write_json(preregistration_path, preregistration)
    frozen_hash = _sha256(preregistration_path)
    variants: list[dict[str, object]] = []
    for qc_name in qc_variants:
        for pp_name in pp_variants:
            variant_id = f"{qc_name}__{pp_name}"
            variant_dir = output_dir / variant_id
            try:
                record = _execute_variant(
                    variant_dir, source, preregistration, qc_name, pp_name
                )
            except Exception as error:  # Preserve one failed variant without hiding the others.
                variant_dir.mkdir(exist_ok=True)
                (variant_dir / "failure.txt").write_text(traceback.format_exc())
                record = {
                    "status": "EXECUTION_FAILED",
                    "variant_dir": str(variant_dir),
                    "error_type": type(error).__name__,
                    "error": str(error),
                }
            record = {"variant_id": variant_id, "qc_variant": qc_name, "pp_variant": pp_name, **record}
            _write_json(variant_dir / "variant_result.json", record)
            variants.append(record)
    if _sha256(preregistration_path) != frozen_hash:
        raise RuntimeError("Preregistration changed during execution")
    sensitivity_rows = []
    for record in variants:
        if record["status"] != "COMPLETED":
            continue
        effects = pd.read_csv(Path(record["q1_output_dir"]) / "abundance_state_effects.csv")
        effects.insert(0, "pp_variant", record["pp_variant"])
        effects.insert(0, "qc_variant", record["qc_variant"])
        effects.insert(0, "variant_id", record["variant_id"])
        effects.insert(3, "final_cells", record["final_cells"])
        sensitivity_rows.append(effects)
    sensitivity = (
        pd.concat(sensitivity_rows, ignore_index=True)
        if sensitivity_rows
        else pd.DataFrame(columns=["variant_id", "qc_variant", "pp_variant", "status"])
    )
    sensitivity.to_csv(output_dir / "policy_sensitivity.csv", index=False)
    status = (
        "PASS_ENGINEERING_HANDOFF"
        if variants and all(record["status"] == "COMPLETED" for record in variants)
        else "FAIL_ENGINEERING_HANDOFF"
    )
    summary = {
        "schema_version": "sclucid_stage_e_q1_handoff_v1",
        "status": status,
        "scientific_performance": "NOT_EVALUATED",
        "evidence_role": "engineering_synthetic_regression",
        "selected_policy_variant": None,
        "selection_rule": preregistration["selection_rule"],
        "preregistration": _file_record(preregistration_path),
        "source": _file_record(source),
        "variant_count": len(variants),
        "execution_failure_count": sum(
            record["status"] == "EXECUTION_FAILED" for record in variants
        ),
        "q1_effect_rows": len(sensitivity),
        "policy_sensitivity": _file_record(output_dir / "policy_sensitivity.csv"),
        "variants": variants,
        "interpretation_limit": preregistration["interpretation_limit"],
    }
    _write_json(output_dir / "summary.json", summary)
    files = [
        {"path": str(path.relative_to(output_dir)), "bytes": path.stat().st_size, "sha256": _sha256(path)}
        for path in sorted(output_dir.rglob("*"))
        if path.is_file() and path.name not in {"artifact_manifest.json", "RUN_COMPLETE.json"}
    ]
    _write_json(
        output_dir / "artifact_manifest.json",
        {"schema_version": "sclucid_stage_e_artifact_manifest_v1", "files": files},
    )
    _write_json(
        output_dir / "RUN_COMPLETE.json",
        {
            "schema_version": "sclucid_stage_e_execution_complete_v1",
            "execution_status": "COMPLETED",
            "engineering_status": status,
            "scientific_performance": "NOT_EVALUATED",
            "summary_sha256": _sha256(output_dir / "summary.json"),
            "artifact_manifest_sha256": _sha256(output_dir / "artifact_manifest.json"),
        },
    )
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--donors", type=int, default=6)
    parser.add_argument("--cells-per-stratum", type=int, default=6)
    args = parser.parse_args()
    report = run(args.output_dir, n_donors=args.donors, cells_per_stratum=args.cells_per_stratum)
    print(json.dumps({"status": report["status"], "variants": len(report["variants"])}, indent=2))
    return 0 if report["status"] == "PASS_ENGINEERING_HANDOFF" else 2


if __name__ == "__main__":
    raise SystemExit(main())
