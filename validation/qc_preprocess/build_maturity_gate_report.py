#!/usr/bin/env python3
"""Combine source-bound QC, Preprocess, and shared real-project UX gates."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from typing import Any


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _load_report(path: Path | None) -> tuple[dict[str, Any], list[str]]:
    if path is None:
        return {}, ["MISSING_REPORT"]
    if not path.is_file():
        return {}, ["MISSING_REPORT"]
    try:
        payload = json.loads(path.read_text())
    except (OSError, UnicodeError, json.JSONDecodeError):
        return {}, ["INVALID_JSON"]
    if not isinstance(payload, dict):
        return {}, ["INVALID_REPORT_SHAPE"]
    return payload, []


def _full_head_issues(
    report: dict[str, Any],
    load_issues: list[str],
    *,
    module: str,
    schema_version: str,
    contract: dict[str, Any],
    contract_hash: str | None,
    portfolio_hash: str | None,
) -> list[str]:
    issues = list(load_issues)
    if load_issues:
        return issues
    if report.get("schema_version") != schema_version:
        issues.append("SCHEMA_MISMATCH")
    if not contract_hash or report.get("source_acceptance_contract_sha256") != contract_hash:
        issues.append("CONTRACT_HASH_MISMATCH")
    if not portfolio_hash or report.get("source_readiness_sha256") != portfolio_hash:
        issues.append("READINESS_HASH_MISMATCH")

    portfolio = contract.get("required_endpoint_portfolio")
    expected = portfolio.get(module) if isinstance(portfolio, dict) else None
    if not isinstance(expected, dict) or not expected or any(
        not isinstance(endpoint, str)
        or not endpoint
        or not isinstance(datasets, list)
        or not datasets
        or any(not isinstance(dataset, str) or not dataset for dataset in datasets)
        or len(datasets) != len(set(datasets))
        for endpoint, datasets in expected.items()
    ):
        issues.append("INVALID_CONTRACT_BINDING")
        expected = {}
    for field in ("blocked_heads", "upstream_issues", "contract_issues"):
        value = report.get(field)
        if not isinstance(value, list):
            issues.append(f"INVALID_{field.upper()}")
        elif value:
            issues.append(f"UNRESOLVED_{field.upper()}")

    actual: dict[str, list[str]] = {}
    heads = report.get("evidence_heads")
    if not isinstance(heads, list):
        issues.append("INVALID_HEAD_COLLECTION")
        heads = []
    for head in heads:
        if (
            not isinstance(head, dict)
            or not isinstance(head.get("endpoint_id"), str)
            or not head["endpoint_id"]
        ):
            issues.append("INVALID_HEAD_RECORD")
            continue
        endpoint_id = head["endpoint_id"]
        if endpoint_id in actual:
            issues.append(f"DUPLICATE_HEAD:{endpoint_id}")
        if head.get("status") != "PASS":
            issues.append(f"HEAD_NOT_PASSED:{endpoint_id}")
        if head.get("blockers") != []:
            issues.append(f"HEAD_BLOCKERS_NOT_CLEARED:{endpoint_id}")
        datasets = head.get("required_datasets")
        actual[endpoint_id] = datasets if isinstance(datasets, list) else []
        if (
            not isinstance(datasets, list)
            or not datasets
            or any(not isinstance(dataset, str) or not dataset for dataset in datasets)
            or len(datasets) != len(set(datasets))
        ):
            issues.append("INVALID_HEAD_BINDING")
            continue
        statuses = head.get("dataset_statuses")
        if not isinstance(statuses, dict):
            issues.append(f"INVALID_DATASET_STATUS_COLLECTION:{endpoint_id}")
            continue
        if set(statuses) != set(datasets):
            issues.append(f"DATASET_STATUS_SET_MISMATCH:{endpoint_id}")
        for dataset in datasets:
            if statuses.get(dataset) not in ("PASS", "PASS_BASELINE"):
                issues.append(f"DATASET_NOT_PASSED:{endpoint_id}:{dataset}")
    if actual != expected:
        issues.append("BINDING_SET_MISMATCH")
    expected_binding_count = sum(len(datasets) for datasets in expected.values())
    if (
        type(report.get("required_binding_count")) is not int
        or report["required_binding_count"] != expected_binding_count
    ):
        issues.append("BINDING_COUNT_MISMATCH")
    if (
        type(report.get("head_count")) is not int
        or report["head_count"] != len(expected)
        or len(heads) != len(expected)
    ):
        issues.append("HEAD_COUNT_MISMATCH")
    return issues


def build_report(
    qc_path: Path,
    preprocess_path: Path,
    ux_path: Path,
    portfolio_path: Path | None = None,
    full_qc_path: Path | None = None,
    full_preprocess_path: Path | None = None,
    *,
    contract_path: Path | None = None,
) -> dict:
    """Build a fail-closed release report without recomputing endpoint statistics."""
    qc, qc_issues = _load_report(qc_path)
    preprocess, preprocess_issues = _load_report(preprocess_path)
    ux, ux_issues = _load_report(ux_path)
    portfolio, portfolio_issues = _load_report(portfolio_path)
    full_qc, full_qc_load_issues = _load_report(full_qc_path)
    full_preprocess, full_preprocess_load_issues = _load_report(full_preprocess_path)
    contract, contract_issues = _load_report(contract_path)
    contract_hash = _sha256(contract_path) if contract_path and contract_path.is_file() else None
    portfolio_hash = (
        _sha256(portfolio_path) if portfolio_path and portfolio_path.is_file() else None
    )

    if not contract_issues:
        if contract.get("schema_version") != "sclucid_qc_preprocess_acceptance_v1.2":
            contract_issues.append("CONTRACT_SCHEMA_MISMATCH")
        if not isinstance(contract.get("required_endpoint_portfolio"), dict):
            contract_issues.append("CONTRACT_BINDING_MISSING")
    if contract_issues and "CONTRACT_NOT_VERIFIED" not in contract_issues:
        contract_issues.append("CONTRACT_NOT_VERIFIED")

    if not ux_issues:
        if ux.get("schema_version") != "sclucid_real_project_ux_acceptance_v1":
            ux_issues.append("SCHEMA_MISMATCH")
        expected_projects = [str(project) for project in contract.get("external_projects", [])]
        project_rows = ux.get("projects", [])
        if not isinstance(project_rows, list):
            project_rows = []
            ux_issues.append("INVALID_PROJECT_COLLECTION")
        observed_projects = [
            str(row.get("project"))
            for row in project_rows
            if isinstance(row, dict) and row.get("project") is not None
        ]
        if (
            len(observed_projects) != len(set(observed_projects))
            or sorted(observed_projects) != sorted(expected_projects)
        ):
            ux_issues.append("PROJECT_COVERAGE_MISMATCH")
        if any(
            not isinstance(row, dict) or row.get("status") != "PASS"
            for row in project_rows
        ):
            ux_issues.append("INDIVIDUAL_PROJECT_NOT_PASSED")

    full_qc_issues = _full_head_issues(
        full_qc,
        full_qc_load_issues,
        module="qc",
        schema_version="sclucid_full_qc_validation_readiness_v1.1",
        contract=contract,
        contract_hash=contract_hash,
        portfolio_hash=portfolio_hash,
    )
    full_preprocess_issues = _full_head_issues(
        full_preprocess,
        full_preprocess_load_issues,
        module="preprocess",
        schema_version="sclucid_full_preprocess_validation_readiness_v1.1",
        contract=contract,
        contract_hash=contract_hash,
        portfolio_hash=portfolio_hash,
    )
    if full_qc.get("status") != "PASS":
        full_qc_issues.append("HEAD_GATE_NOT_PASSED")
    if full_preprocess.get("status") != "PASS":
        full_preprocess_issues.append("HEAD_GATE_NOT_PASSED")

    if portfolio.get("schema_version") != "sclucid_dataset_evidence_readiness_v1.2":
        portfolio_issues.append("SCHEMA_MISMATCH")
    if portfolio.get("registry_schema_status") != "PASS":
        portfolio_issues.append("REGISTRY_SCHEMA_NOT_PASSED")
    if not contract_hash or portfolio.get("source_acceptance_contract_sha256") != contract_hash:
        portfolio_issues.append("CONTRACT_HASH_MISMATCH")
    expected_portfolio = contract.get("required_endpoint_portfolio", {})
    if portfolio.get("required_endpoint_portfolio") != expected_portfolio:
        portfolio_issues.append("BINDING_SET_MISMATCH")
    expected_binding_count = sum(
        len(datasets)
        for endpoints in expected_portfolio.values()
        if isinstance(endpoints, dict)
        for datasets in endpoints.values()
        if isinstance(datasets, list)
    )
    if portfolio.get("required_binding_count") != expected_binding_count:
        portfolio_issues.append("BINDING_COUNT_MISMATCH")

    portfolio_gates = portfolio.get("module_gates", {})
    if not isinstance(portfolio_gates, dict):
        portfolio_gates = {}
    module_gate_statuses = {
        module: gate.get("status", "NOT_RUN") if isinstance(gate, dict) else "NOT_RUN"
        for module in ("qc", "preprocess", "analysis")
        for gate in [portfolio_gates.get(module)]
    }
    module_integrity = portfolio.get("artifact_integrity_by_module")
    module_integrity_issues: dict[str, list[str]] = {}
    for module in ("qc", "preprocess"):
        integrity = module_integrity.get(module) if isinstance(module_integrity, dict) else None
        module_integrity_issues[module] = (
            []
            if isinstance(integrity, dict) and integrity.get("status") == "PASS"
            else ["ARTIFACT_INTEGRITY_NOT_PASSED"]
        )
    qc_portfolio_ready = (
        module_gate_statuses["qc"] == "PASS" and not module_integrity_issues["qc"]
    )
    preprocess_portfolio_ready = (
        module_gate_statuses["preprocess"] == "PASS"
        and not module_integrity_issues["preprocess"]
    )
    qc_locked_ready = (
        qc.get("status") == "PASS"
        and qc.get("dataset_coverage", {}).get("status") == "PASS"
        and qc.get("label_gate", {}).get("status") == "PASS"
        and not qc_issues
    )
    full_qc_ready = not full_qc_issues
    full_preprocess_ready = not full_preprocess_issues
    preprocess_controlled_ready = (
        preprocess.get("candidate_acceptance", {}).get("status") == "PASS"
        and preprocess.get("integration_review", {}).get("status")
        in {"PASS_BASELINE", "PASS"}
        and not preprocess_issues
    )
    preprocess_scientific_ready = (
        preprocess_controlled_ready
        and preprocess.get("release_gate", {}).get("status") == "PASS"
        and preprocess_portfolio_ready
        and full_preprocess_ready
        and not portfolio_issues
        and not contract_issues
    )
    qc_scientific_ready = (
        qc_locked_ready
        and qc_portfolio_ready
        and full_qc_ready
        and not portfolio_issues
        and not contract_issues
    )
    ux_ready = ux.get("status") == "PASS" and not ux_issues and bool(
        contract.get("external_projects")
    )
    qc_release_ready = qc_scientific_ready and ux_ready
    preprocess_release_ready = preprocess_scientific_ready and ux_ready
    overall = "READY" if qc_release_ready and preprocess_release_ready else "BLOCKED"

    return {
        "schema_version": "sclucid_qc_preprocess_maturity_gate_v1.1",
        "status": overall,
        "combined_status": overall,
        "module_status": {
            "qc": "CORE" if qc_release_ready else "REVIEW",
            "preprocess": "CORE" if preprocess_release_ready else "REVIEW",
            # This QC/Preprocess acceptance report never promotes Analysis.
            "analysis": "REVIEW",
        },
        "module_scientific_status": {
            "qc": "PASS" if qc_scientific_ready else "BLOCKED",
            "preprocess": "PASS" if preprocess_scientific_ready else "BLOCKED",
        },
        "source_acceptance_contract": str(contract_path) if contract_path else None,
        "source_acceptance_contract_sha256": contract_hash,
        "report_chain_issues": {
            "acceptance_contract": contract_issues,
            "qc_locked": qc_issues,
            "preprocess_controlled": preprocess_issues,
            "dataset_portfolio": portfolio_issues,
            "qc_artifact_integrity": module_integrity_issues["qc"],
            "preprocess_artifact_integrity": module_integrity_issues["preprocess"],
            "qc_full_head": full_qc_issues,
            "preprocess_full_head": full_preprocess_issues,
            "real_project_ux": ux_issues,
        },
        "downstream_feature_development": "UNFROZEN" if overall == "READY" else "FROZEN",
        "development_scope": {
            "bounded_task_prototypes": ["Q1", "Q2"],
            "prototype_requirements": "Task-specific input, design and dependency checks must pass before execution.",
            "necessary_reliability_fixes": "ALLOWED",
            "broad_feature_expansion": "UNFROZEN" if overall == "READY" else "FROZEN",
            "scientific_release_promoted_by_prototype": False,
        },
        "gates": {
            "qc_locked_scientific_acceptance": {
                "status": "PASS" if qc_locked_ready else "BLOCKED",
                "locked_endpoint_status": qc.get("status", "NOT_RUN"),
                "dataset_coverage": qc.get("dataset_coverage", {}).get("status", "NOT_RUN"),
                "label_gate": qc.get("label_gate", {}).get("status", "NOT_RUN"),
                "source": str(qc_path),
                "issues": qc_issues,
            },
            "qc_full_head_acceptance": {
                "status": "PASS" if full_qc_ready else "BLOCKED",
                "blocked_heads": full_qc.get("blocked_heads", []),
                "source": str(full_qc_path) if full_qc_path else None,
                "compatibility_mode": False,
                "issues": full_qc_issues,
            },
            "preprocess_controlled_acceptance": {
                "status": "PASS" if preprocess_controlled_ready else "BLOCKED",
                "candidate_acceptance": preprocess.get("candidate_acceptance", {}).get(
                    "status", "NOT_RUN"
                ),
                "integration_review": preprocess.get("integration_review", {}).get(
                    "status", "NOT_RUN"
                ),
                "source": str(preprocess_path),
                "issues": preprocess_issues,
            },
            "preprocess_full_head_acceptance": {
                "status": "PASS" if full_preprocess_ready else "BLOCKED",
                "blocked_heads": full_preprocess.get("blocked_heads", []),
                "source": str(full_preprocess_path) if full_preprocess_path else None,
                "compatibility_mode": False,
                "issues": full_preprocess_issues,
            },
            "preprocess_external_release": {
                "status": "PASS" if preprocess_scientific_ready else "BLOCKED",
                "source": str(preprocess_path),
                "issues": (
                    portfolio_issues + contract_issues + module_integrity_issues["preprocess"]
                ),
            },
            "real_project_ux": {
                "status": "PASS" if ux_ready else "BLOCKED",
                "source": str(ux_path),
                "issues": ux_issues,
                "projects": ux.get("projects", []),
                "applies_to": ["qc", "preprocess"],
            },
            "analysis_scientific_acceptance": {
                "status": "BLOCKED",
                "source": str(portfolio_path) if portfolio_path else None,
                "issues": ["OUT_OF_SCOPE_FOR_QC_PREPROCESS_ACCEPTANCE"],
            },
            "dataset_portfolio": {
                "status": (
                    "PASS"
                    if qc_portfolio_ready and preprocess_portfolio_ready and not portfolio_issues
                    else "BLOCKED"
                ),
                "qc": module_gate_statuses["qc"],
                "preprocess": module_gate_statuses["preprocess"],
                "analysis": module_gate_statuses["analysis"],
                "artifact_integrity_by_module": {
                    module: {
                        "status": "BLOCKED" if issues else "PASS",
                        "issues": issues,
                    }
                    for module, issues in module_integrity_issues.items()
                },
                "source": str(portfolio_path) if portfolio_path else None,
                "issues": portfolio_issues,
            },
        },
        "claim_boundary": {
            "supported": [
                "Only source-bound reports in this run determine QC and Preprocess module status."
            ],
            "unsupported": [
                "Analysis promotion, universal superiority, and claims outside the locked endpoint-dataset bindings."
            ],
        },
        "prioritized_actions": [
            "Complete and freeze blinded QC expert labels.",
            "Execute the maintained four-action path in all three real projects and record UX evidence.",
            "Repeat preprocessing regret and Pareto review on external tumor projects.",
            "Run every required P0 portfolio endpoint; registration or downloadability is not a pass.",
            "Proceed with bounded Q1/Q2 prototypes and necessary fixes under task-specific checks; "
            "defer broad Analysis/Tumor expansion until every scientific gate passes.",
        ],
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--qc", type=Path, required=True)
    parser.add_argument("--preprocess", type=Path, required=True)
    parser.add_argument("--ux", type=Path, required=True)
    parser.add_argument("--portfolio", type=Path, required=True)
    parser.add_argument(
        "--full-qc",
        type=Path,
        default=Path("validation_outputs/current/qc_full_gate/full_qc_validation_readiness.json"),
    )
    parser.add_argument(
        "--full-preprocess",
        type=Path,
        default=Path(
            "validation_outputs/current/preprocess_full_gate/"
            "full_preprocess_validation_readiness.json"
        ),
    )
    parser.add_argument(
        "--contract",
        type=Path,
        default=Path("validation/qc_preprocess/acceptance_contract.json"),
    )
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    report = build_report(
        args.qc,
        args.preprocess,
        args.ux,
        args.portfolio,
        args.full_qc,
        args.full_preprocess,
        contract_path=args.contract,
    )
    args.output_dir.mkdir(parents=True, exist_ok=True)
    (args.output_dir / "maturity_gate.json").write_text(json.dumps(report, indent=2) + "\n")
    lines = [
        "# scLucid QC/Preprocess maturity gate",
        "",
        f"Combined status: **{report['combined_status']}**",
        "",
        "No aggregate quality score is used. Analysis is not promoted by this report.",
        "",
        "## Module status",
        "",
    ]
    lines.extend(f"- {name}: {status}" for name, status in report["module_status"].items())
    lines.extend(["", "## Gates", ""])
    lines.extend(f"- {name}: {payload['status']}" for name, payload in report["gates"].items())
    lines.extend(["", "## Prioritized actions", ""])
    lines.extend(
        f"{index}. {action}" for index, action in enumerate(report["prioritized_actions"], 1)
    )
    lines.append("")
    (args.output_dir / "maturity_gate.md").write_text("\n".join(lines))
    print(json.dumps({"status": report["status"], "output_dir": str(args.output_dir)}, indent=2))
    return 0 if report["status"] == "READY" else 2


if __name__ == "__main__":
    raise SystemExit(main())
