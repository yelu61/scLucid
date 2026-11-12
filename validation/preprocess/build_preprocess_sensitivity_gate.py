#!/usr/bin/env python3
"""Aggregate preregistered preprocess sensitivity runs into one locked gate."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from typing import Any

RUNNER_SCHEMA = "sclucid_mixology_preprocess_benchmark_v1.2"
NATIVE_MANIFEST_SCHEMA = "sclucid_native_evidence_manifest_v1"


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _native_manifest_issues(
    report_paths: list[Path], manifest_path: Path | None
) -> list[str]:
    if manifest_path is None:
        return ["NATIVE_MANIFEST_MISSING"]
    try:
        payload = json.loads(manifest_path.read_text())
    except (OSError, UnicodeError, json.JSONDecodeError):
        return ["NATIVE_MANIFEST_INVALID"]
    if not isinstance(payload, dict) or payload.get("schema_version") != NATIVE_MANIFEST_SCHEMA:
        return ["NATIVE_MANIFEST_SCHEMA_MISMATCH"]
    records = payload.get("reports")
    if not isinstance(records, list):
        return ["NATIVE_MANIFEST_REPORTS_MISSING"]
    root = manifest_path.resolve().parent
    bound: dict[Path, str] = {}
    issues: list[str] = []
    for record in records:
        if not isinstance(record, dict) or not isinstance(record.get("path"), str):
            issues.append("NATIVE_MANIFEST_RECORD_INVALID")
            continue
        relative = Path(record["path"])
        if relative.is_absolute() or ".." in relative.parts:
            issues.append("NATIVE_MANIFEST_UNSAFE_PATH")
            continue
        path = (root / relative).resolve()
        try:
            path.relative_to(root)
        except ValueError:
            issues.append("NATIVE_MANIFEST_PATH_ESCAPE")
            continue
        if path in bound:
            issues.append("NATIVE_MANIFEST_DUPLICATE_REPORT")
            continue
        bound[path] = str(record.get("sha256", ""))
    expected = {path.resolve() for path in report_paths}
    if set(bound) != expected:
        issues.append("NATIVE_MANIFEST_REPORT_SET_MISMATCH")
    for path in expected & set(bound):
        if not path.is_file() or _sha256(path) != bound[path]:
            issues.append(f"NATIVE_REPORT_HASH_MISMATCH:{path.name}")
    return issues


def build_gate(
    report_paths: list[Path],
    *,
    min_variants: int = 3,
    max_regret: float = 0.05,
    contract_path: Path | None = None,
    native_manifest_path: Path | None = None,
) -> dict[str, Any]:
    contract_path = contract_path or (
        Path(__file__).resolve().parents[2]
        / "validation/qc_preprocess/acceptance_contract.json"
    )
    contract = json.loads(contract_path.read_text())
    contract_hash = _sha256(contract_path)
    sensitivity_contract = contract["preprocess_validation_design"]["sensitivity_gate"]
    registered_variants = sensitivity_contract["registered_variants"]
    expected_variants = {
        (variant["n_top_genes"], variant["n_pcs"]) for variant in registered_variants
    }
    rows: list[dict[str, Any]] = []
    observed_variants: list[tuple[int, int] | None] = []
    source_signatures: list[str] = []
    for path in report_paths:
        try:
            payload = json.loads(path.read_text())
        except (OSError, UnicodeError, json.JSONDecodeError):
            payload = {}
        if not isinstance(payload, dict):
            payload = {}
        variant = payload.get("variant")
        normalized_variant = None
        seed = None
        if isinstance(variant, dict):
            if type(variant.get("n_top_genes")) is int and type(variant.get("n_pcs")) is int:
                normalized_variant = (variant["n_top_genes"], variant["n_pcs"])
            if type(variant.get("seed")) is int:
                seed = variant["seed"]
        observed_variants.append(normalized_variant)
        candidate = payload.get("candidate_acceptance", {})
        if not isinstance(candidate, dict):
            candidate = {}
        dataset_rows = candidate.get("datasets", [])
        if not isinstance(dataset_rows, list):
            dataset_rows = []
        product_policy = payload.get("product_policy") or {}
        selected = product_policy.get("selected_candidate")
        if selected is None and len(dataset_rows) == 1:
            selected = dataset_rows[0].get("selected")
        regret = dataset_rows[0].get("regret") if len(dataset_rows) == 1 else None
        acceptance_contract = payload.get("acceptance_contract")
        contract_sha256 = (
            acceptance_contract.get("sha256") if isinstance(acceptance_contract, dict) else None
        )
        source = {
            "runner_schema": payload.get("schema_version"),
            "dataset_registry_id": payload.get("dataset_registry_id"),
            "input_sha256": payload.get("source_sha256"),
            "contract_sha256": contract_sha256,
            "seed": seed,
        }
        source_issues = []
        if source["runner_schema"] != RUNNER_SCHEMA:
            source_issues.append("RUNNER_SCHEMA_MISMATCH")
        if not source["dataset_registry_id"]:
            source_issues.append("DATASET_REGISTRY_ID_MISSING")
        if not isinstance(source["input_sha256"], str) or len(source["input_sha256"]) != 64:
            source_issues.append("INPUT_SHA256_MISSING")
        if contract_sha256 != contract_hash:
            source_issues.append("CONTRACT_HASH_MISMATCH")
        if seed is None:
            source_issues.append("FIXED_SEED_MISSING")
        source_signatures.append(json.dumps(source, sort_keys=True))
        rows.append(
            {
                "source": str(path),
                "report_sha256": _sha256(path) if path.is_file() else None,
                "variant": variant,
                "status": candidate.get("status", "NOT_RUN"),
                "selected_candidate": selected,
                "regret": regret,
                "source_binding": source,
                "source_issues": source_issues,
                "integration_review": payload.get("integration_review", {}).get(
                    "status", "NOT_RUN"
                ),
            }
        )
    selected = {row["selected_candidate"] for row in rows if row["selected_candidate"]}
    enough_variants = len(rows) >= max(min_variants, len(expected_variants))
    unique_registered_variants = (
        None not in observed_variants
        and len(observed_variants) == len(set(observed_variants))
        and set(observed_variants).issubset(expected_variants)
    )
    exact_registered_variants = (
        len(observed_variants) == len(expected_variants)
        and set(observed_variants) == expected_variants
        and unique_registered_variants
    )
    all_candidate_pass = bool(rows) and all(row["status"] == "PASS" for row in rows)
    stable_selection = len(selected) == 1 and all(row["selected_candidate"] for row in rows)
    all_regret_pass = bool(rows) and all(
        row["regret"] is not None and float(row["regret"]) <= max_regret for row in rows
    )
    same_source = bool(rows) and len(set(source_signatures)) == 1 and all(
        not row["source_issues"] for row in rows
    )
    native_issues = _native_manifest_issues(report_paths, native_manifest_path)
    native_manifest_pass = not native_issues
    passed = bool(
        enough_variants
        and unique_registered_variants
        and exact_registered_variants
        and all_candidate_pass
        and stable_selection
        and all_regret_pass
        and same_source
        and native_manifest_pass
    )
    return {
        "schema_version": "sclucid_preprocess_sensitivity_gate_v1.2",
        "status": "PASS" if passed else "BLOCKED",
        "source_acceptance_contract": str(contract_path.resolve()),
        "source_acceptance_contract_sha256": contract_hash,
        "native_manifest": str(native_manifest_path) if native_manifest_path else None,
        "native_manifest_issues": native_issues,
        "registered_variants": registered_variants,
        "n_variants": len(rows),
        "selected_candidates": sorted(selected),
        "checks": {
            "minimum_variants": "PASS" if enough_variants else "BLOCKED",
            "unique_registered_variants": (
                "PASS" if unique_registered_variants else "BLOCKED"
            ),
            "exact_registered_variants": (
                "PASS" if exact_registered_variants else "BLOCKED"
            ),
            "candidate_acceptance": "PASS" if all_candidate_pass else "BLOCKED",
            "selection_stability": "PASS" if stable_selection else "BLOCKED",
            "regret_guardrail": "PASS" if all_regret_pass else "BLOCKED",
            "same_source": "PASS" if same_source else "BLOCKED",
            "native_manifest": "PASS" if native_manifest_pass else "BLOCKED",
            "integration_guardrail": "SEPARATE_ENDPOINT",
        },
        "thresholds": {
            "min_variants": min_variants,
            "max_regret": max_regret,
            "selected_candidate_consistency_required": 1.0,
        },
        "runs": rows,
        "claim_boundary": (
            "Sensitivity PASS supports stability only across the registered mixology parameter grid."
        ),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--report", type=Path, action="append", required=True)
    parser.add_argument("--native-manifest", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--min-variants", type=int, default=3)
    parser.add_argument("--max-regret", type=float, default=0.05)
    parser.add_argument(
        "--contract",
        type=Path,
        default=Path("validation/qc_preprocess/acceptance_contract.json"),
    )
    args = parser.parse_args()
    gate = build_gate(
        args.report,
        min_variants=args.min_variants,
        max_regret=args.max_regret,
        contract_path=args.contract,
        native_manifest_path=args.native_manifest,
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(gate, indent=2) + "\n")
    print(json.dumps({"status": gate["status"], "output": str(args.output)}, indent=2))
    return 0 if gate["status"] == "PASS" else 2


if __name__ == "__main__":
    raise SystemExit(main())
