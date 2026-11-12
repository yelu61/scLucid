#!/usr/bin/env python3
"""Validate the dataset registry and report acquisition/evidence readiness.

The report deliberately separates a declared benchmark, an accessible dataset,
and a passed scientific endpoint. A dataset is never promoted because a URL or
local file merely exists.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from collections import defaultdict
from pathlib import Path
from typing import Any

MODULES = {"qc", "preprocess", "analysis"}
PRIORITIES = {"P0", "P1", "P2", "ENG"}
PASSING_EVIDENCE = {"PASS", "PASS_BASELINE"}
ENDPOINT_ARTIFACT_SCHEMA_NAME = "scLucidEndpointEvidence"
ENDPOINT_ARTIFACT_SCHEMA_VERSION = "1.0.0"

# These aliases connect canonical registry metrics to their locked contract
# predicates. A metric without an explicit predicate is allowed only when it is
# purely descriptive; otherwise a declared PASS fails closed.
_METRIC_RULE_ALIASES = {
    ("qc_selector_superiority", "low_quality_recall_gain"): (
        "absolute_recall_gain_vs_each_baseline_min",
        "min",
    ),
    ("qc_selector_superiority", "grouped_bootstrap_ci"): (
        "grouped_bootstrap_95ci_lower_gt",
        "lower_gt",
    ),
    ("qc_doublet_calibration", "auprc_regret"): (
        "auprc_regret_vs_best_registered_method_max",
        "max",
    ),
    ("qc_doublet_calibration", "expected_calibration_error"): (
        "expected_calibration_error_max_if_probability_available",
        "max_if_probability_available",
    ),
    ("qc_damage_classification", "recall_gain_vs_each_baseline"): (
        "absolute_recall_gain_vs_each_baseline_min",
        "min",
    ),
}
_REPORT_ONLY_METRICS = {
    ("qc_damage_classification", "damaged_cell_recall"),
    ("qc_damage_classification", "calibration_error"),
    ("qc_doublet_calibration", "auprc"),
    ("qc_scalability", "runtime_seconds"),
    ("qc_scalability", "peak_memory_bytes"),
    ("pp_normalization_selection", "technical_dependence_change"),
    ("pp_scalability", "runtime_seconds"),
    ("pp_scalability", "peak_memory_bytes"),
}
_PROBABILITY_OPTIONAL_METRICS = {
    ("qc_damage_classification", "calibration_error"),
    ("qc_doublet_calibration", "expected_calibration_error"),
}
_MINIMUM_DESIGN_RULES = {
    "minimum_preregistered_feature_counts",
    "minimum_preregistered_parameter_variants",
}


def _load_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text())


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _is_sha256(value: Any) -> bool:
    return (
        isinstance(value, str)
        and len(value) == 64
        and all(character in "0123456789abcdefABCDEF" for character in value)
    )


def _valid_source_binding(value: Any) -> bool:
    return (
        isinstance(value, dict)
        and bool(value.get("source_id"))
        and _is_sha256(value.get("sha256"))
    )


def _source_binding_issues(
    value: Any,
    *,
    label: str,
    repo_root: Path,
) -> list[str]:
    if not _valid_source_binding(value):
        return [f"{label}_BINDING_INVALID"]
    source_id = str(value["source_id"])
    path = Path(source_id)
    if path.is_absolute() or ".." in path.parts:
        return [f"UNSAFE_{label}_PATH"]
    source_path = repo_root / path
    try:
        source_path.resolve().relative_to(repo_root.resolve())
    except ValueError:
        return [f"UNSAFE_{label}_PATH"]
    if not source_path.is_file():
        return [f"{label}_SOURCE_MISSING"]
    if _sha256(source_path) != str(value["sha256"]).lower():
        return [f"{label}_HASH_MISMATCH"]
    return []


def _metrics_are_json_values(metrics: Any) -> bool:
    if not isinstance(metrics, dict):
        return False

    def valid(value: Any) -> bool:
        if value is None:
            return True
        if isinstance(value, float):
            return math.isfinite(value)
        if isinstance(value, (str, int, bool)):
            return True
        if isinstance(value, list):
            return all(valid(item) for item in value)
        if isinstance(value, dict):
            return all(isinstance(key, str) and valid(item) for key, item in value.items())
        return False

    return all(isinstance(key, str) and valid(value) for key, value in metrics.items())


def _numeric_values(value: Any) -> list[float]:
    """Flatten scalar/list/mapping metrics without treating booleans as numbers."""
    if isinstance(value, bool) or value is None:
        return []
    if isinstance(value, (int, float)):
        return [float(value)] if math.isfinite(float(value)) else []
    if isinstance(value, list):
        return [number for item in value for number in _numeric_values(item)]
    if isinstance(value, dict):
        return [number for item in value.values() for number in _numeric_values(item)]
    return []


def _metric_rules(endpoint_id: str, metric: str) -> list[tuple[str, str]]:
    alias = _METRIC_RULE_ALIASES.get((endpoint_id, metric))
    if alias is not None:
        return [alias]
    return [
        (f"{metric}_min", "min"),
        (f"{metric}_max", "max"),
        (metric, "equal"),
    ]


def _evaluate_endpoint_acceptance(
    artifact: dict[str, Any],
    endpoint: dict[str, Any],
) -> dict[str, Any]:
    """Evaluate registry-owned metric and design predicates without trusting status."""
    endpoint_id = str(endpoint.get("id") or artifact.get("endpoint_id") or "")
    metrics = artifact.get("metrics") if isinstance(artifact.get("metrics"), dict) else {}
    acceptance = endpoint.get("acceptance", {})
    acceptance = acceptance if isinstance(acceptance, dict) else {}
    design = artifact.get("design_compliance", {})
    design = design if isinstance(design, dict) else {}
    context = artifact.get("evaluation_context", {})
    context = context if isinstance(context, dict) else {}
    issues: list[str] = []
    consumed_rules: set[str] = set()

    for metric in endpoint.get("metrics", []):
        rules = [
            (key, operator)
            for key, operator in _metric_rules(endpoint_id, str(metric))
            if key in acceptance
        ]
        if not rules:
            if (endpoint_id, metric) not in _REPORT_ONLY_METRICS:
                issues.append(f"ACCEPTANCE_RULE_UNBOUND:{metric}")
            continue
        value = metrics.get(metric)
        for key, operator in rules:
            consumed_rules.add(key)
            threshold = acceptance[key]
            if (
                value is None
                and operator == "max_if_probability_available"
                and context.get("probability_available") is False
            ):
                continue
            if operator == "equal":
                if value != threshold:
                    issues.append(f"ACCEPTANCE_RULE_FAIL:{key}")
                continue
            if operator == "lower_gt":
                lower = (
                    value.get("lower")
                    if isinstance(value, dict)
                    else value[0]
                    if isinstance(value, list) and value
                    else None
                )
                numbers = _numeric_values(lower)
                if not numbers or not numbers[0] > float(threshold):
                    issues.append(f"ACCEPTANCE_RULE_FAIL:{key}")
                continue
            numbers = _numeric_values(value)
            if not numbers:
                issues.append(f"ACCEPTANCE_RULE_FAIL:{key}")
                continue
            observed = min(numbers) if operator == "min" else max(numbers)
            passed = observed >= float(threshold) if operator == "min" else observed <= float(threshold)
            if not passed:
                issues.append(f"ACCEPTANCE_RULE_FAIL:{key}")

    # Remaining acceptance entries are explicit design requirements. They must
    # be answered in the source-bound envelope rather than silently ignored.
    for key, expected in acceptance.items():
        if key in consumed_rules:
            continue
        if key not in design:
            issues.append(f"DESIGN_RULE_NOT_EVALUATED:{key}")
            continue
        observed = design[key]
        if key in _MINIMUM_DESIGN_RULES:
            passed = (
                isinstance(observed, int)
                and not isinstance(observed, bool)
                and observed >= int(expected)
            )
        elif isinstance(expected, (bool, str)):
            passed = observed == expected
        else:
            # Numeric design thresholds (for example confounding-block rules)
            # require an explicit assertion that the registered rule was applied;
            # comparing the observed statistic itself would invert some rules.
            passed = observed is True
        if not passed:
            issues.append(f"DESIGN_RULE_FAIL:{key}")

    if (endpoint_id, "calibration_error") in _PROBABILITY_OPTIONAL_METRICS:
        if context.get("probability_available") is True and metrics.get("calibration_error") is None:
            issues.append("ACCEPTANCE_RULE_FAIL:probability_calibration_must_be_reported_if_available")
    return {
        "status": "FAIL" if issues else "PASS",
        "issues": issues,
    }


def _native_source_issues(
    artifact: dict[str, Any],
    *,
    repo_root: Path,
) -> list[str]:
    sources = artifact.get("native_sources")
    if not isinstance(sources, list) or not sources:
        return ["NATIVE_SOURCES_MISSING"]
    issues: list[str] = []
    seen: set[str] = set()
    for source in sources:
        if isinstance(source, dict) and isinstance(source.get("source_id"), str):
            source_id = source["source_id"]
            if source_id in seen:
                issues.append(f"NATIVE_SOURCE_DUPLICATE:{source_id}")
            seen.add(source_id)
        source_issues = _source_binding_issues(source, label="NATIVE", repo_root=repo_root)
        issues.extend(source_issues)
        if source_issues:
            continue
        if not isinstance(source, dict) or not isinstance(source.get("source_id"), str):
            continue
        source_path = repo_root / source["source_id"]
        if source_path.suffix.lower() != ".json" or not source_path.is_file():
            continue
        try:
            native = json.loads(source_path.read_text())
        except (OSError, UnicodeError, json.JSONDecodeError):
            issues.append(f"NATIVE_INVALID_JSON:{source['source_id']}")
            continue
        if not isinstance(native, dict):
            issues.append(f"NATIVE_INVALID_SHAPE:{source['source_id']}")
            continue
        if native.get("dataset_registry_id", artifact.get("dataset_id")) != artifact.get("dataset_id"):
            issues.append(f"NATIVE_DATASET_MISMATCH:{source['source_id']}")
        if (
            "source_sha256" in native
            and native["source_sha256"] != artifact.get("input_binding", {}).get("sha256")
        ):
            issues.append(f"NATIVE_INPUT_MISMATCH:{source['source_id']}")
        native_contract = native.get("acceptance_contract")
        if isinstance(native_contract, dict) and native_contract.get("sha256") != artifact.get(
            "acceptance_contract", {}
        ).get("sha256"):
            issues.append(f"NATIVE_CONTRACT_MISMATCH:{source['source_id']}")
        native_metrics = native.get("metrics")
        if isinstance(native_metrics, dict):
            for metric, value in artifact.get("metrics", {}).items():
                if metric in native_metrics and native_metrics[metric] != value:
                    issues.append(f"NATIVE_METRIC_MISMATCH:{metric}")
        nested = native.get("artifacts", {})
        if not isinstance(nested, dict):
            issues.append(f"NATIVE_ARTIFACTS_INVALID:{source['source_id']}")
            continue
        for name, binding in nested.items():
            issues.extend(
                _source_binding_issues(binding, label="NATIVE_ARTIFACT", repo_root=repo_root)
            )
    return issues


def _validate_evidence_artifact(
    run: dict[str, Any],
    endpoint: dict[str, Any],
    *,
    repo_root: Path,
    contract: dict[str, Any] | None,
    contract_hash: str | None,
) -> dict[str, Any]:
    """Verify one immutable endpoint artifact and its declared source bindings."""
    issues: list[str] = []
    artifact_name = run.get("artifact")
    artifact_path: Path | None = None
    actual_hash: str | None = None
    if not artifact_name:
        issues.append("MISSING_ARTIFACT")
    else:
        candidate = Path(str(artifact_name))
        if candidate.is_absolute() or ".." in candidate.parts:
            issues.append("UNSAFE_ARTIFACT_PATH")
        else:
            artifact_path = repo_root / candidate
            try:
                artifact_path.resolve().relative_to(repo_root.resolve())
            except ValueError:
                issues.append("UNSAFE_ARTIFACT_PATH")
            if not artifact_path.is_file():
                issues.append("MISSING_ARTIFACT")
            else:
                actual_hash = _sha256(artifact_path)

    if not run.get("run_id"):
        issues.append("RUN_ID_MISSING")
    declared_hash = run.get("artifact_sha256")
    if not _is_sha256(declared_hash):
        issues.append("ARTIFACT_HASH_MISSING")
    elif actual_hash is not None and declared_hash.lower() != actual_hash:
        issues.append("ARTIFACT_HASH_MISMATCH")
    issues.extend(
        _source_binding_issues(run.get("input_binding"), label="INPUT", repo_root=repo_root)
    )
    issues.extend(
        _source_binding_issues(run.get("code_binding"), label="CODE", repo_root=repo_root)
    )
    if not isinstance(run.get("comparators"), list):
        issues.append("COMPARATORS_MISSING")

    data_role = run.get("data_role")
    if data_role not in {
        "development",
        "regression",
        "independent_test",
        "engineering",
        "real_project_review",
    }:
        issues.append("DATA_ROLE_MISSING")
    used_for_method_changes = run.get("used_for_method_changes")
    if not isinstance(used_for_method_changes, bool):
        issues.append("METHOD_CHANGE_ROLE_MISSING")
    elif data_role == "independent_test" and used_for_method_changes:
        issues.append("DATA_ROLE_INVALID")

    contract_version = run.get("acceptance_contract_version")
    declared_contract_hash = run.get("acceptance_contract_sha256")
    if not contract_version or not _is_sha256(declared_contract_hash):
        issues.append("CONTRACT_BINDING_MISSING")
    if contract is not None:
        if contract_version != contract.get("schema_version"):
            issues.append("CONTRACT_VERSION_MISMATCH")
        if declared_contract_hash != contract_hash:
            issues.append("CONTRACT_HASH_MISMATCH")

    artifact: dict[str, Any] | None = None
    if artifact_path is not None and artifact_path.is_file():
        try:
            payload = json.loads(artifact_path.read_text())
        except (OSError, UnicodeError, json.JSONDecodeError):
            issues.append("ARTIFACT_INVALID_JSON")
        else:
            if not isinstance(payload, dict) or not payload:
                issues.append("ARTIFACT_INVALID_SHAPE")
            if isinstance(payload, dict):
                artifact = payload

    acceptance_evaluation: dict[str, Any] = {"status": "NOT_EVALUABLE", "issues": []}
    if artifact is not None:
        expected_schema = {
            "schema_name": ENDPOINT_ARTIFACT_SCHEMA_NAME,
            "schema_version": ENDPOINT_ARTIFACT_SCHEMA_VERSION,
        }
        for field, expected in expected_schema.items():
            if artifact.get(field) != expected:
                issues.append(f"ARTIFACT_SCHEMA_MISMATCH:{field}")
        for field in ("dataset_id", "endpoint_id", "status"):
            if artifact.get(field) != run.get(field):
                issues.append(f"ARTIFACT_IDENTITY_MISMATCH:{field}")
        for field in (
            "input_binding",
            "code_binding",
            "data_role",
            "used_for_method_changes",
            "comparators",
        ):
            if artifact.get(field) != run.get(field):
                issues.append(f"ARTIFACT_SOURCE_MISMATCH:{field}")
        artifact_contract = artifact.get("acceptance_contract")
        if not isinstance(artifact_contract, dict):
            issues.append("ARTIFACT_CONTRACT_MISSING")
        else:
            if artifact_contract.get("schema_version") != contract_version:
                issues.append("ARTIFACT_CONTRACT_VERSION_MISMATCH")
            if artifact_contract.get("sha256") != declared_contract_hash:
                issues.append("ARTIFACT_CONTRACT_HASH_MISMATCH")
        metrics = artifact.get("metrics")
        if not _metrics_are_json_values(metrics):
            issues.append("ARTIFACT_METRICS_INVALID")
            metrics = {}
        for metric in endpoint.get("metrics", []):
            if metric not in metrics and run.get("status") not in {"BLOCKED", "NOT_EVALUABLE"}:
                issues.append(f"METRIC_MISSING:{metric}")
            evaluation_context = artifact.get("evaluation_context", {})
            probability_optional = (
                (str(run.get("endpoint_id")), metric) in _PROBABILITY_OPTIONAL_METRICS
                and isinstance(evaluation_context, dict)
                and evaluation_context.get("probability_available") is False
            )
            if (
                run.get("status") in PASSING_EVIDENCE
                and metrics.get(metric) is None
                and not probability_optional
            ):
                issues.append(f"METRIC_NOT_EVALUABLE:{metric}")
        if run.get("status") in {"BLOCKED", "NOT_EVALUABLE"} and not (
            artifact.get("blockers")
            or artifact.get("reason")
            or artifact.get("missing_requirements")
        ):
            issues.append("ARTIFACT_BLOCKER_MISSING")
        snapshot = run.get("metric_snapshot", {})
        if not isinstance(snapshot, dict):
            issues.append("METRIC_SNAPSHOT_INVALID")
        else:
            for metric, value in snapshot.items():
                if metric not in metrics or metrics[metric] != value:
                    issues.append(f"METRIC_SNAPSHOT_MISMATCH:{metric}")
        acceptance_text = json.dumps(endpoint.get("acceptance", {}), sort_keys=True)
        requires_comparator = any(
            token in acceptance_text for token in ("baseline", "regret", "gain")
        )
        if requires_comparator and not run.get("comparators"):
            issues.append("COMPARATORS_MISSING")
        issues.extend(_native_source_issues(artifact, repo_root=repo_root))
        acceptance_evaluation = _evaluate_endpoint_acceptance(artifact, endpoint)
        if run.get("status") in PASSING_EVIDENCE:
            issues.extend(acceptance_evaluation["issues"])

    if "MISSING_ARTIFACT" in issues:
        current_status = "MISSING_ARTIFACT"
        validation_status = "MISSING_ARTIFACT"
    elif issues:
        current_status = "INVALID_ARTIFACT"
        validation_status = "INVALID_ARTIFACT"
    else:
        current_status = str(run.get("status", "NOT_RUN"))
        validation_status = "VALID"
    return {
        "validation_status": validation_status,
        "current_status": current_status,
        "issues": issues,
        "artifact_exists": actual_hash is not None,
        "artifact_sha256_declared": declared_hash,
        "artifact_sha256_actual": actual_hash,
        "acceptance_evaluation": acceptance_evaluation,
    }


def _audit_evaluation_semantics(
    registry: dict[str, Any],
    contract: dict[str, Any] | None,
    *,
    repo_root: Path,
) -> dict[str, Any]:
    declared_path = registry.get("evaluation_semantics")
    if declared_path is None:
        return {
            "status": "NOT_APPLICABLE",
            "path": None,
            "sha256": None,
            "issues": [],
        }
    issues: list[str] = []
    path = Path(str(declared_path))
    if path.is_absolute() or ".." in path.parts:
        return {
            "status": "BLOCKED",
            "path": str(declared_path),
            "sha256": None,
            "issues": ["UNSAFE_EVALUATION_SEMANTICS_PATH"],
        }
    path = repo_root / path
    try:
        semantics = _load_json(path)
        semantics_hash = _sha256(path)
        if not isinstance(semantics, dict):
            return {
                "status": "BLOCKED",
                "path": str(declared_path),
                "sha256": semantics_hash,
                "issues": ["INVALID_EVALUATION_SEMANTICS"],
            }
    except (OSError, UnicodeError, json.JSONDecodeError):
        return {
            "status": "BLOCKED",
            "path": str(declared_path),
            "sha256": None,
            "issues": ["INVALID_EVALUATION_SEMANTICS"],
        }
    if semantics.get("schema_version") != "sclucid_evaluation_semantics_v1":
        issues.append("EVALUATION_SEMANTICS_SCHEMA_MISMATCH")

    aliases = semantics.get("dataset_aliases")
    dataset_ids = {row.get("dataset_id") for row in registry.get("datasets", [])}
    if not isinstance(aliases, dict):
        issues.append("DATASET_ALIASES_INVALID")
        aliases = {}
    if contract is not None:
        expected_aliases = set(contract.get("development_datasets", []))
        if set(aliases) != expected_aliases:
            issues.append("DATASET_ALIAS_COVERAGE_MISMATCH")
    if any(target not in dataset_ids for target in aliases.values()):
        issues.append("DATASET_ALIAS_TARGET_UNKNOWN")

    registered_metrics = {
        metric
        for endpoint in registry.get("endpoint_definitions", {}).values()
        for metric in endpoint.get("metrics", [])
    }
    mappings = semantics.get("metric_mappings")
    if not isinstance(mappings, dict):
        issues.append("METRIC_MAPPINGS_INVALID")
        mappings = {}
    for metric, mapping in mappings.items():
        if metric not in registered_metrics:
            issues.append(f"METRIC_MAPPING_UNKNOWN:{metric}")
        if not isinstance(mapping, dict) or any(
            not isinstance(mapping.get(field), str) or not mapping.get(field)
            for field in ("mapping_version", "evaluator_metric", "source_path", "aggregation", "estimand")
        ):
            issues.append(f"METRIC_MAPPING_INVALID:{metric}")
    return {
        "status": "PASS" if not issues else "BLOCKED",
        "path": str(declared_path),
        "sha256": semantics_hash,
        "issues": issues,
        "dataset_aliases": aliases,
        "metric_mappings": mappings,
    }


def validate_registry(registry: dict[str, Any]) -> list[str]:
    issues: list[str] = []
    if registry.get("schema_name") != "scLucidDatasetEvidenceRegistry":
        issues.append("Unexpected registry schema_name.")
    endpoints = registry.get("endpoint_definitions", {})
    datasets = registry.get("datasets", [])
    if not endpoints:
        issues.append("No endpoint definitions are registered.")
    if not datasets:
        issues.append("No datasets are registered.")

    seen: set[str] = set()
    for row in datasets:
        dataset_id = str(row.get("dataset_id", ""))
        if not dataset_id:
            issues.append("A dataset row is missing dataset_id.")
            continue
        if dataset_id in seen:
            issues.append(f"Duplicate dataset_id: {dataset_id}")
        seen.add(dataset_id)
        if row.get("priority") not in PRIORITIES:
            issues.append(f"{dataset_id}: invalid priority.")
        modules = set(row.get("modules", []))
        if not modules or not modules <= MODULES:
            issues.append(f"{dataset_id}: invalid or empty modules.")
        if not row.get("accessions"):
            issues.append(f"{dataset_id}: accession/download entry is missing.")
        download = row.get("download", {})
        for key in ("raw_reads", "raw_counts", "processed"):
            if not download.get(key):
                issues.append(f"{dataset_id}: download.{key} is missing.")
        license_record = row.get("license", {})
        for key in ("status", "identifier", "url", "redistribution"):
            if license_record.get(key) in (None, ""):
                issues.append(f"{dataset_id}: license.{key} is missing.")
        if not row.get("required_metadata"):
            issues.append(f"{dataset_id}: required_metadata is empty.")
        for endpoint_id in row.get("endpoint_ids", []):
            if endpoint_id not in endpoints:
                issues.append(f"{dataset_id}: unknown endpoint {endpoint_id}.")

    for endpoint_id, endpoint in endpoints.items():
        if endpoint.get("module") not in MODULES:
            issues.append(f"{endpoint_id}: invalid module.")
        for field in ("estimand", "experimental_unit", "metrics", "acceptance"):
            if not endpoint.get(field):
                issues.append(f"{endpoint_id}: {field} is missing.")
    return issues


def validate_required_endpoint_portfolio(
    registry: dict[str, Any],
    required_endpoint_portfolio: dict[str, dict[str, list[str]]],
) -> list[str]:
    """Validate exact dataset/endpoint bindings used by release gates."""
    issues: list[str] = []
    if not isinstance(required_endpoint_portfolio, dict):
        return ["Required endpoint portfolio must be a mapping."]
    endpoints = registry.get("endpoint_definitions", {})
    datasets = {
        str(row.get("dataset_id")): row for row in registry.get("datasets", [])
    }
    for module, endpoint_map in required_endpoint_portfolio.items():
        if module not in MODULES:
            issues.append(f"Required endpoint portfolio has unknown module: {module}")
            continue
        if not isinstance(endpoint_map, dict):
            issues.append(f"Required endpoint portfolio for {module} must be a mapping.")
            continue
        if not endpoint_map:
            issues.append(f"Required endpoint portfolio for {module} is empty.")
        for endpoint_id, dataset_ids in endpoint_map.items():
            endpoint = endpoints.get(endpoint_id)
            if endpoint is None:
                issues.append(f"Required endpoint portfolio references unknown endpoint: {endpoint_id}")
                continue
            if endpoint.get("module") != module:
                issues.append(
                    f"{endpoint_id}: required under {module}, but registered under "
                    f"{endpoint.get('module')}."
                )
            if not isinstance(dataset_ids, list):
                issues.append(f"{endpoint_id}: required datasets must be a list.")
                continue
            if not dataset_ids:
                issues.append(f"{endpoint_id}: required dataset list is empty.")
            string_dataset_ids = [
                dataset_id for dataset_id in dataset_ids if isinstance(dataset_id, str)
            ]
            if len(string_dataset_ids) != len(set(string_dataset_ids)):
                issues.append(f"{endpoint_id}: required dataset list contains duplicates.")
            for dataset_id in dataset_ids:
                if not isinstance(dataset_id, str) or not dataset_id:
                    issues.append(f"{endpoint_id}: required dataset_id must be a non-empty string.")
                    continue
                dataset = datasets.get(dataset_id)
                if dataset is None:
                    issues.append(
                        f"{endpoint_id}: required dataset is not registered: {dataset_id}"
                    )
                elif endpoint_id not in dataset.get("endpoint_ids", []):
                    issues.append(
                        f"{dataset_id}: does not declare required endpoint {endpoint_id}."
                    )
    return issues


def _downloadable(row: dict[str, Any]) -> bool:
    values = " ".join(str(value) for value in row["download"].values())
    return "AVAILABLE" in values or "GENERATED_LOCAL" in values


def _evidence_lookup(index: dict[str, Any]) -> dict[tuple[str, str], dict[str, Any]]:
    lookup: dict[tuple[str, str], dict[str, Any]] = {}
    for run in index.get("runs", []):
        key = (str(run["dataset_id"]), str(run["endpoint_id"]))
        if key in lookup:
            raise ValueError(f"Duplicate evidence binding: {key[0]} / {key[1]}")
        lookup[key] = run
    return lookup


def _contract_comparators(
    module: str,
    endpoint_id: str,
    contract: dict[str, Any] | None,
) -> list[str]:
    if not contract:
        return []
    if module == "qc" and endpoint_id == "qc_selector_superiority":
        return list(contract.get("qc_primary_endpoint", {}).get("baselines", []))
    if module == "preprocess":
        if endpoint_id == "pp_normalization_selection":
            return ["shifted_log"]
        if endpoint_id in {
            "pp_selector_regret",
            "pp_integration_need_confounding",
            "pp_integration_pareto",
        }:
            return ["standard_unintegrated"]
        if endpoint_id in {"pp_feature_selection", "pp_graph_stability"}:
            return list(
                contract.get("preprocess_validation_design", {}).get("candidate_families", [])
            )
    return []


def _next_binding_action(current_status: str, historical_status: str) -> str:
    if current_status == "NOT_RUN":
        return "Execute the registered endpoint runner and export a source-bound artifact."
    if current_status == "MISSING_ARTIFACT":
        return "Restore or rerun the declared artifact in a new run directory; retain the historical result."
    if current_status == "INVALID_ARTIFACT":
        return "Rebuild the artifact with valid content, metrics, contract, input, and code bindings."
    if current_status == "FAIL":
        return "Diagnose the failed mechanism; after any observed-result fix, use this dataset only for development/regression."
    if current_status == "BLOCKED":
        return "Resolve the declared missing input, metadata, labels, or dependency before rerunning."
    if current_status in PASSING_EVIDENCE:
        return "Preserve the frozen source binding and proceed to full-head verification."
    return f"Complete the endpoint-specific acceptance requirements; current status is {historical_status}."


def build_report(
    registry_path: Path,
    evidence_index_path: Path,
    *,
    repo_root: Path,
    required_portfolio: dict[str, list[str]] | None = None,
    required_endpoint_portfolio: dict[str, dict[str, list[str]]] | None = None,
    contract_path: Path | None = None,
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    registry = _load_json(registry_path)
    evidence_index = _load_json(evidence_index_path)
    contract = _load_json(contract_path) if contract_path else None
    contract_hash = _sha256(contract_path) if contract_path else None
    endpoint_definitions = registry.get("endpoint_definitions", {})
    issues = validate_registry(registry)
    evaluation_semantics = _audit_evaluation_semantics(
        registry,
        contract,
        repo_root=repo_root,
    )
    issues.extend(
        f"Evaluation semantics: {issue}" for issue in evaluation_semantics["issues"]
    )
    required_endpoint_portfolio = required_endpoint_portfolio or {}
    issues.extend(
        validate_required_endpoint_portfolio(registry, required_endpoint_portfolio)
    )
    evidence = _evidence_lookup(evidence_index)
    declared_by_dataset = {
        str(row["dataset_id"]): set(row.get("endpoint_ids", []))
        for row in registry.get("datasets", [])
    }
    for dataset_id, endpoint_id in evidence:
        if dataset_id not in declared_by_dataset:
            issues.append(f"Evidence index references unknown dataset: {dataset_id}")
        elif endpoint_id not in declared_by_dataset[dataset_id]:
            issues.append(
                f"Evidence index binds undeclared endpoint {endpoint_id} to {dataset_id}."
            )
    artifact_audits: dict[tuple[str, str], dict[str, Any]] = {}
    for (dataset_id, endpoint_id), run in evidence.items():
        artifact_audits[(dataset_id, endpoint_id)] = _validate_evidence_artifact(
            run,
            endpoint_definitions.get(endpoint_id, {}),
            repo_root=repo_root,
            contract=contract,
            contract_hash=contract_hash,
        )
    rows: list[dict[str, Any]] = []
    binding_status: dict[tuple[str, str], str] = {}

    for dataset in registry.get("datasets", []):
        dataset_id = dataset["dataset_id"]
        local_path = dataset.get("local_path")
        local_exists = bool(local_path and (repo_root / local_path).exists())
        endpoint_statuses: list[str] = []
        endpoint_status_by_id: dict[str, str] = {}
        missing_artifacts: list[str] = []
        artifact_validation_issues: list[str] = []
        for endpoint_id in dataset.get("endpoint_ids", []):
            run = evidence.get((dataset_id, endpoint_id))
            if run is None:
                endpoint_statuses.append("NOT_RUN")
                endpoint_status_by_id[endpoint_id] = "NOT_RUN"
                binding_status[(dataset_id, endpoint_id)] = "NOT_RUN"
                continue
            artifact_audit = artifact_audits[(dataset_id, endpoint_id)]
            status = artifact_audit["current_status"]
            artifact = run.get("artifact")
            if status == "MISSING_ARTIFACT":
                missing_artifacts.append(str(artifact or "<not declared>"))
            artifact_validation_issues.extend(
                f"{endpoint_id}:{issue}" for issue in artifact_audit["issues"]
            )
            endpoint_statuses.append(status)
            endpoint_status_by_id[endpoint_id] = status
            binding_status[(dataset_id, endpoint_id)] = status

        module_statuses: dict[str, str] = {}
        for module in MODULES:
            statuses = [
                endpoint_status_by_id[endpoint_id]
                for endpoint_id in dataset.get("endpoint_ids", [])
                if endpoint_definitions.get(endpoint_id, {}).get("module") == module
            ]
            if not statuses:
                module_statuses[module] = "NOT_APPLICABLE"
            elif all(status in PASSING_EVIDENCE for status in statuses):
                module_statuses[module] = "PASS"
            elif any(status == "FAIL" for status in statuses):
                module_statuses[module] = "FAIL"
            elif any(status in {"BLOCKED", "MISSING_ARTIFACT", "INVALID_ARTIFACT"} for status in statuses):
                module_statuses[module] = "BLOCKED"
            elif any(status == "REVIEW" for status in statuses):
                module_statuses[module] = "REVIEW"
            else:
                module_statuses[module] = "NOT_RUN"

        if not dataset.get("endpoint_ids"):
            scientific_status = "ENGINEERING_ONLY"
        elif endpoint_statuses and all(status in PASSING_EVIDENCE for status in endpoint_statuses):
            scientific_status = "PASS"
        elif any(status == "FAIL" for status in endpoint_statuses):
            scientific_status = "FAIL"
        elif any(status in {"BLOCKED", "MISSING_ARTIFACT", "INVALID_ARTIFACT"} for status in endpoint_statuses):
            scientific_status = "BLOCKED"
        elif any(status == "REVIEW" for status in endpoint_statuses):
            scientific_status = "REVIEW"
        else:
            scientific_status = "NOT_RUN"

        rows.append(
            {
                "dataset_id": dataset_id,
                "priority": dataset["priority"],
                "release_scope": dataset["release_scope"],
                "modules": ";".join(dataset["modules"]),
                "truth_types": ";".join(dataset["truth_types"]),
                "accession": ";".join(item["id"] for item in dataset["accessions"]),
                "raw_reads": dataset["download"]["raw_reads"],
                "raw_counts": dataset["download"]["raw_counts"],
                "processed": dataset["download"]["processed"],
                "license_status": dataset["license"]["status"],
                "redistribution": dataset["license"]["redistribution"],
                "local_path": local_path or "",
                "local_exists": local_exists,
                "acquisition_status": (
                    "LOCAL_READY"
                    if local_exists
                    else "DOWNLOADABLE"
                    if _downloadable(dataset)
                    else "CONTROLLED_OR_REVIEW"
                ),
                "required_metadata": ";".join(dataset["required_metadata"]),
                "endpoint_ids": ";".join(dataset.get("endpoint_ids", [])),
                "endpoint_statuses": ";".join(endpoint_statuses),
                "scientific_status": scientific_status,
                "qc_status": module_statuses["qc"],
                "preprocess_status": module_statuses["preprocess"],
                "analysis_status": module_statuses["analysis"],
                "missing_artifacts": ";".join(missing_artifacts),
                "artifact_validation_issues": ";".join(artifact_validation_issues),
            }
        )

    required_portfolio = required_portfolio or {}
    by_id = {row["dataset_id"]: row for row in rows}
    endpoint_gates: dict[str, dict[str, Any]] = {}
    for module, endpoint_map in sorted(required_endpoint_portfolio.items()):
        endpoint_gates[module] = {}
        for endpoint_id, dataset_ids in endpoint_map.items():
            statuses = {
                dataset_id: binding_status.get((dataset_id, endpoint_id), "NOT_RUN")
                for dataset_id in dataset_ids
            }
            not_passed = [
                dataset_id
                for dataset_id, status in statuses.items()
                if status not in PASSING_EVIDENCE
            ]
            endpoint_gates[module][endpoint_id] = {
                "status": "PASS" if dataset_ids and not not_passed else "BLOCKED",
                "required_datasets": list(dataset_ids),
                "dataset_statuses": statuses,
                "datasets_without_passing_evidence": not_passed,
            }

    datasets_by_id = {
        str(dataset["dataset_id"]): dataset for dataset in registry.get("datasets", [])
    }
    registry_hash = _sha256(registry_path)
    evidence_index_hash = _sha256(evidence_index_path)
    required_binding_audit: list[dict[str, Any]] = []
    for module, endpoint_map in sorted(required_endpoint_portfolio.items()):
        for endpoint_id, dataset_ids in endpoint_map.items():
            endpoint = endpoint_definitions.get(endpoint_id, {})
            for dataset_id in dataset_ids:
                dataset = datasets_by_id.get(dataset_id, {})
                run = evidence.get((dataset_id, endpoint_id))
                historical_status = str(run.get("status", "NOT_RUN")) if run else "NOT_RUN"
                current_status = binding_status.get((dataset_id, endpoint_id), "NOT_RUN")
                artifact_audit = (
                    artifact_audits.get((dataset_id, endpoint_id), {})
                    if run
                    else {
                        "validation_status": "NOT_RUN",
                        "issues": [],
                        "artifact_exists": False,
                        "artifact_sha256_declared": None,
                        "artifact_sha256_actual": None,
                        "acceptance_evaluation": {
                            "status": "NOT_EVALUABLE",
                            "issues": [],
                        },
                    }
                )
                snapshot = run.get("metric_snapshot", {}) if run else {}
                if not isinstance(snapshot, dict):
                    snapshot = {}
                external_dependencies = sorted(
                    key
                    for key, value in snapshot.items()
                    if (key.startswith("missing_") and value)
                    or ("available" in key and value is False)
                )
                local_path = dataset.get("local_path")
                if (
                    dataset.get("truth_types")
                    and not set(dataset["truth_types"]).intersection({"ENG", "SIM"})
                    and not (local_path and (repo_root / local_path).exists())
                ):
                    external_dependencies.append("local_source_acquisition_or_verification")
                data_role = run.get("data_role") if run else None
                used_for_method_changes = run.get("used_for_method_changes") if run else None
                required_binding_audit.append(
                    {
                        "module": module,
                        "dataset_id": dataset_id,
                        "endpoint_id": endpoint_id,
                        "purpose": endpoint.get("estimand"),
                        "inputs": {
                            "accessions": dataset.get("accessions", []),
                            "local_path": local_path,
                            "required_metadata": dataset.get("required_metadata", []),
                        },
                        "truth_reference": {
                            "types": dataset.get("truth_types", []),
                            "detail": dataset.get("truth_detail"),
                            "limitations": dataset.get("limitations", []),
                        },
                        "comparators": (
                            run.get("comparators")
                            if run and isinstance(run.get("comparators"), list)
                            else _contract_comparators(module, endpoint_id, contract)
                        ),
                        "experimental_unit": endpoint.get("experimental_unit"),
                        "required_metrics": endpoint.get("metrics", []),
                        "acceptance": endpoint.get("acceptance", {}),
                        "applicable_contract": {
                            "schema_version": (
                                contract.get("schema_version")
                                if contract
                                else run.get("acceptance_contract_version") if run else None
                            ),
                            "sha256": (
                                contract_hash
                                or (run.get("acceptance_contract_sha256") if run else None)
                            ),
                            "endpoint_id": endpoint_id,
                            "dataset_id": dataset_id,
                        },
                        "data_role": data_role or "UNDECLARED",
                        "used_for_method_changes": used_for_method_changes,
                        "independent_performance_supported": (
                            data_role == "independent_test"
                            and used_for_method_changes is False
                            and current_status in PASSING_EVIDENCE
                        ),
                        "historical_status": historical_status,
                        "historical_metric_snapshot": snapshot,
                        "historical_claim_boundary": run.get("claim_boundary") if run else None,
                        "historical_result_preserved": run is not None,
                        "declared_artifact": run.get("artifact") if run else None,
                        "artifact_exists": artifact_audit["artifact_exists"],
                        "artifact_validation_status": artifact_audit["validation_status"],
                        "artifact_issues": artifact_audit["issues"],
                        "acceptance_evaluation": artifact_audit["acceptance_evaluation"],
                        "current_status": current_status,
                        "minimal_next_action": _next_binding_action(
                            current_status, historical_status
                        ),
                        "external_dependencies": external_dependencies,
                        "evaluation_route": "endpoint_artifact -> full_head_gate -> maturity_gate",
                        "source_hashes": {
                            "registry": registry_hash,
                            "evidence_index": evidence_index_hash,
                            "acceptance_contract": contract_hash,
                            "artifact_declared": artifact_audit["artifact_sha256_declared"],
                            "artifact_actual": artifact_audit["artifact_sha256_actual"],
                            "input": (
                                run.get("input_binding", {}).get("sha256") if run else None
                            ),
                            "code": run.get("code_binding", {}).get("sha256") if run else None,
                        },
                    }
                )

    module_gates: dict[str, dict[str, Any]] = {}
    for module in sorted(MODULES):
        legacy_required = list(required_portfolio.get(module, []))
        legacy_missing = [
            dataset_id for dataset_id in legacy_required if dataset_id not in by_id
        ]
        legacy_not_passed = [
            dataset_id
            for dataset_id in legacy_required
            if dataset_id in by_id and by_id[dataset_id][f"{module}_status"] != "PASS"
        ]
        module_endpoint_gates = endpoint_gates.get(module, {})
        blocked_endpoints = [
            endpoint_id
            for endpoint_id, gate in module_endpoint_gates.items()
            if gate["status"] != "PASS"
        ]
        if module_endpoint_gates:
            required = list(
                dict.fromkeys(
                    dataset_id
                    for gate in module_endpoint_gates.values()
                    for dataset_id in gate["required_datasets"]
                )
            )
            missing = [dataset_id for dataset_id in required if dataset_id not in by_id]
            not_passed = list(
                dict.fromkeys(
                    dataset_id
                    for gate in module_endpoint_gates.values()
                    for dataset_id in gate["datasets_without_passing_evidence"]
                )
            )
            gate_status = "PASS" if not blocked_endpoints else "BLOCKED"
            gate_basis = "required_endpoint_portfolio"
        else:
            required = legacy_required
            missing = legacy_missing
            not_passed = legacy_not_passed
            gate_status = "PASS" if required and not missing and not_passed == [] else "BLOCKED"
            gate_basis = "required_dataset_portfolio"
        module_gates[module] = {
            "status": gate_status,
            "gate_basis": gate_basis,
            "required_datasets": required,
            "missing_registry_rows": missing,
            "datasets_without_passed_endpoints": not_passed,
            "required_endpoints": list(module_endpoint_gates),
            "endpoints_without_passed_evidence": blocked_endpoints,
        }

    license_counts: dict[str, int] = defaultdict(int)
    scientific_counts: dict[str, int] = defaultdict(int)
    for row in rows:
        license_counts[row["license_status"]] += 1
        scientific_counts[row["scientific_status"]] += 1
    if required_binding_audit:
        artifact_integrity_status = (
            "PASS"
            if all(
                row["artifact_validation_status"] == "VALID"
                for row in required_binding_audit
            )
            else "BLOCKED"
        )
    else:
        artifact_integrity_status = (
            "PASS"
            if all(audit["validation_status"] == "VALID" for audit in artifact_audits.values())
            else "BLOCKED"
        )
    artifact_integrity_by_module = {
        module: {
            "status": (
                "PASS"
                if all(
                    row["artifact_validation_status"] == "VALID"
                    for row in required_binding_audit
                    if row["module"] == module
                )
                else "BLOCKED"
            )
        }
        for module in sorted(required_endpoint_portfolio)
    }
    report = {
        "schema_version": "sclucid_dataset_evidence_readiness_v1.2",
        "status": (
            "PASS" if not issues and artifact_integrity_status == "PASS" else "BLOCKED"
        ),
        "registry_schema_status": "PASS" if not issues else "BLOCKED",
        "artifact_integrity_status": artifact_integrity_status,
        "artifact_integrity_by_module": artifact_integrity_by_module,
        "issues": issues,
        "source_registry": str(registry_path),
        "source_registry_sha256": registry_hash,
        "source_evidence_index": str(evidence_index_path),
        "source_evidence_index_sha256": evidence_index_hash,
        "source_acceptance_contract": str(contract_path) if contract_path else None,
        "source_acceptance_contract_sha256": contract_hash,
        "evaluation_semantics": evaluation_semantics,
        "required_endpoint_portfolio": required_endpoint_portfolio,
        "required_binding_count": len(required_binding_audit),
        "required_binding_audit": required_binding_audit,
        "n_datasets": len(rows),
        "n_endpoints": len(registry.get("endpoint_definitions", {})),
        "license_status_counts": dict(sorted(license_counts.items())),
        "scientific_status_counts": dict(sorted(scientific_counts.items())),
        "endpoint_gates": endpoint_gates,
        "module_gates": module_gates,
        "claim_boundary": (
            "Registry PASS means the portfolio is specified, not that scientific endpoints passed."
        ),
    }
    return report, rows


def write_report(report: dict[str, Any], rows: list[dict[str, Any]], output_dir: Path) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "dataset_evidence_readiness.json").write_text(json.dumps(report, indent=2) + "\n")
    with (output_dir / "dataset_evidence_readiness.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]) if rows else [])
        if rows:
            writer.writeheader()
            writer.writerows(rows)
    lines = [
        "# scLucid dataset evidence readiness",
        "",
        f"Registry schema: **{report['registry_schema_status']}**",
        "",
        f"Required-binding artifact integrity: **{report['artifact_integrity_status']}**",
        "",
        f"Required endpoint-dataset bindings: **{report['required_binding_count']}**",
        "",
        "A registered or downloadable dataset is not a passed scientific endpoint.",
        "",
        "## Module gates",
        "",
    ]
    for module, gate in report["module_gates"].items():
        lines.append(f"- {module}: {gate['status']}")
        if gate["endpoints_without_passed_evidence"]:
            lines.append(
                "  - blocked evidence heads: "
                + ", ".join(gate["endpoints_without_passed_evidence"])
            )
        if gate["datasets_without_passed_endpoints"]:
            lines.append(
                "  - awaiting passed evidence: "
                + ", ".join(gate["datasets_without_passed_endpoints"])
            )
    lines.extend(["", "## Dataset rows", ""])
    for row in rows:
        lines.append(
            f"- {row['dataset_id']}: acquisition={row['acquisition_status']}; "
            f"scientific={row['scientific_status']}; "
            f"qc={row['qc_status']}; preprocess={row['preprocess_status']}; "
            f"analysis={row['analysis_status']}; license={row['license_status']}"
        )
    lines.append("")
    (output_dir / "dataset_evidence_readiness.md").write_text("\n".join(lines))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--registry",
        type=Path,
        default=Path("validation/dataset_evidence_registry.json"),
    )
    parser.add_argument(
        "--evidence-index",
        type=Path,
        default=Path("validation/evidence_run_index.json"),
    )
    parser.add_argument(
        "--contract",
        type=Path,
        default=Path("validation/qc_preprocess/acceptance_contract.json"),
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("validation_outputs/current/dataset_registry"),
    )
    args = parser.parse_args()
    contract = _load_json(args.contract)
    report, rows = build_report(
        args.registry,
        args.evidence_index,
        repo_root=Path.cwd(),
        required_portfolio=contract.get("required_dataset_portfolio", {}),
        required_endpoint_portfolio=contract.get("required_endpoint_portfolio", {}),
        contract_path=args.contract,
    )
    write_report(report, rows, args.output_dir)
    print(json.dumps({"status": report["status"], "output_dir": str(args.output_dir)}, indent=2))
    return 0 if report["status"] == "PASS" else 2


if __name__ == "__main__":
    raise SystemExit(main())
