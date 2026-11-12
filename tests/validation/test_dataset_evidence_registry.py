from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pytest

from validation.build_dataset_evidence_registry_report import (
    build_report,
    validate_registry,
    validate_required_endpoint_portfolio,
)

REPO_ROOT = Path(__file__).resolve().parents[2]
REGISTRY_PATH = REPO_ROOT / "validation" / "dataset_evidence_registry.json"
CONTRACT_PATH = REPO_ROOT / "validation" / "qc_preprocess" / "acceptance_contract.json"
STAGE_A_INDEX_PATH = (
    REPO_ROOT / "tests/fixtures/validation/evidence_run_index_stage_a_20261111.json"
)
CONTRACT_VERSION = "sclucid_qc_preprocess_acceptance_v1.2"
CONTRACT_HASH = "c" * 64


def _valid_run(
    tmp_path,
    *,
    dataset_id,
    endpoint_id,
    metrics,
    status="PASS",
    data_role="independent_test",
    used_for_method_changes=False,
):
    input_path = tmp_path / f"input-{dataset_id}.txt"
    input_path.write_text(f"input for {dataset_id}\n")
    code_path = tmp_path / "runner.py"
    code_path.write_text("# controlled runner\n")
    input_binding = {
        "source_id": input_path.name,
        "sha256": hashlib.sha256(input_path.read_bytes()).hexdigest(),
    }
    code_binding = {
        "source_id": code_path.name,
        "sha256": hashlib.sha256(code_path.read_bytes()).hexdigest(),
    }
    run = {
        "run_id": f"run-{dataset_id}-{endpoint_id}",
        "dataset_id": dataset_id,
        "endpoint_id": endpoint_id,
        "status": status,
        "artifact": f"artifact-{endpoint_id}.json",
        "acceptance_contract_version": CONTRACT_VERSION,
        "acceptance_contract_sha256": CONTRACT_HASH,
        "input_binding": input_binding,
        "code_binding": code_binding,
        "data_role": data_role,
        "used_for_method_changes": used_for_method_changes,
        "comparators": ["registered_baseline"],
        "metric_snapshot": metrics,
    }
    native_path = tmp_path / f"native-{dataset_id}-{endpoint_id}.json"
    native_path.write_text(json.dumps({"status": status, "metrics": metrics}))
    artifact = {
        "schema_name": "scLucidEndpointEvidence",
        "schema_version": "1.0.0",
        "dataset_id": dataset_id,
        "endpoint_id": endpoint_id,
        "status": status,
        "acceptance_contract": {
            "schema_version": CONTRACT_VERSION,
            "sha256": CONTRACT_HASH,
        },
        "input_binding": run["input_binding"],
        "code_binding": run["code_binding"],
        "data_role": data_role,
        "used_for_method_changes": used_for_method_changes,
        "comparators": run["comparators"],
        "metrics": metrics,
        "native_sources": [
            {
                "source_id": native_path.name,
                "sha256": hashlib.sha256(native_path.read_bytes()).hexdigest(),
            }
        ],
    }
    if status in {"BLOCKED", "NOT_EVALUABLE"}:
        artifact["blockers"] = ["Independent labels are unavailable."]
    if endpoint_id == "pp_selector_regret":
        artifact["design_compliance"] = {"minimum_preregistered_parameter_variants": 3}
    path = tmp_path / run["artifact"]
    path.write_text(json.dumps(artifact))
    run["artifact_sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
    return run


def test_dataset_registry_has_complete_machine_readable_contract():
    registry = json.loads(REGISTRY_PATH.read_text())
    contract = json.loads(CONTRACT_PATH.read_text())

    assert validate_registry(registry) == []
    assert validate_required_endpoint_portfolio(
        registry, contract["required_endpoint_portfolio"]
    ) == []
    dataset_ids = {row["dataset_id"] for row in registry["datasets"]}
    for required in contract["required_dataset_portfolio"].values():
        assert set(required) <= dataset_ids

    future = {
        row["dataset_id"]
        for row in registry["datasets"]
        if row["release_scope"].startswith("future_")
    }
    assert future
    assert not future.intersection(contract["required_dataset_portfolio"]["analysis"])


def test_evaluation_semantics_bind_contract_aliases_and_metric_names():
    report, _ = build_report(
        REGISTRY_PATH,
        REPO_ROOT / "validation/evidence_run_index.json",
        repo_root=REPO_ROOT,
        contract_path=CONTRACT_PATH,
        required_portfolio=json.loads(CONTRACT_PATH.read_text())["required_dataset_portfolio"],
        required_endpoint_portfolio=json.loads(CONTRACT_PATH.read_text())[
            "required_endpoint_portfolio"
        ],
    )

    assert report["evaluation_semantics"]["status"] == "PASS"
    semantics = json.loads((REPO_ROOT / "validation/evaluation_semantics.json").read_text())
    contract = json.loads(CONTRACT_PATH.read_text())
    assert set(semantics["dataset_aliases"]) == set(contract["development_datasets"])
    assert semantics["metric_mappings"]["calibration_error"]["evaluator_metric"] == (
        "expected_calibration_error"
    )


def test_readiness_report_does_not_confuse_downloadable_with_scientific_pass(tmp_path):
    registry = {
        "schema_name": "scLucidDatasetEvidenceRegistry",
        "schema_version": "1.0.0",
        "endpoint_definitions": {
            "e1": {
                "module": "qc",
                "estimand": "truth",
                "experimental_unit": "library",
                "metrics": ["recall"],
                "acceptance": {"recall_min": 1.0},
            }
        },
        "datasets": [
            {
                "dataset_id": "downloadable",
                "priority": "P0",
                "release_scope": "current_core",
                "modules": ["qc"],
                "truth_types": ["GT-A"],
                "accessions": [{"id": "A1", "url": "https://example.org"}],
                "download": {
                    "raw_reads": "AVAILABLE",
                    "raw_counts": "AVAILABLE",
                    "processed": "AVAILABLE",
                },
                "license": {
                    "status": "REVIEW",
                    "identifier": "review",
                    "url": "https://example.org",
                    "redistribution": "BLOCKED",
                },
                "local_path": None,
                "required_metadata": ["library"],
                "endpoint_ids": ["e1"],
            }
        ],
    }
    registry_path = tmp_path / "registry.json"
    registry_path.write_text(json.dumps(registry))
    evidence_path = tmp_path / "evidence.json"
    evidence_path.write_text(json.dumps({"runs": []}))

    report, rows = build_report(
        registry_path,
        evidence_path,
        repo_root=tmp_path,
        required_portfolio={"qc": ["downloadable"]},
    )

    assert report["registry_schema_status"] == "PASS"
    assert rows[0]["acquisition_status"] == "DOWNLOADABLE"
    assert rows[0]["scientific_status"] == "NOT_RUN"
    assert report["module_gates"]["qc"]["status"] == "BLOCKED"


def test_module_gate_ignores_unrun_endpoints_from_other_modules(tmp_path):
    registry = {
        "schema_name": "scLucidDatasetEvidenceRegistry",
        "endpoint_definitions": {
            "pp": {
                "module": "preprocess",
                "estimand": "truth",
                "experimental_unit": "sample",
                "metrics": ["utility"],
                "acceptance": {"utility_min": 0.5},
            },
            "an": {
                "module": "analysis",
                "estimand": "truth",
                "experimental_unit": "sample",
                "metrics": ["accuracy"],
                "acceptance": {"accuracy_min": 0.5},
            },
        },
        "datasets": [
            {
                "dataset_id": "multi",
                "priority": "P0",
                "release_scope": "test",
                "modules": ["preprocess", "analysis"],
                "truth_types": ["GT-B"],
                "accessions": [{"id": "X"}],
                "download": {
                    "raw_reads": "AVAILABLE",
                    "raw_counts": "AVAILABLE",
                    "processed": "AVAILABLE",
                },
                "license": {
                    "status": "REVIEW",
                    "identifier": "test",
                    "url": "https://example.org",
                    "redistribution": "NO",
                },
                "required_metadata": ["sample"],
                "endpoint_ids": ["pp", "an"],
            }
        ],
    }
    (tmp_path / "registry.json").write_text(json.dumps(registry))
    (tmp_path / "index.json").write_text(
        json.dumps(
            {
                "runs": [
                    _valid_run(
                        tmp_path,
                        dataset_id="multi",
                        endpoint_id="pp",
                        metrics={"utility": 1.0},
                    ),
                    _valid_run(
                        tmp_path,
                        dataset_id="multi",
                        endpoint_id="an",
                        metrics={"accuracy": 1.0},
                        status="REVIEW",
                    ),
                ]
            }
        )
    )

    report, rows = build_report(
        tmp_path / "registry.json",
        tmp_path / "index.json",
        repo_root=tmp_path,
        required_portfolio={"preprocess": ["multi"]},
    )

    assert rows[0]["preprocess_status"] == "PASS"
    assert rows[0]["analysis_status"] == "REVIEW"
    assert report["module_gates"]["preprocess"]["status"] == "PASS"


def test_exact_endpoint_gate_does_not_require_every_declared_dataset_endpoint(tmp_path):
    registry = {
        "schema_name": "scLucidDatasetEvidenceRegistry",
        "endpoint_definitions": {
            endpoint: {
                "module": "qc",
                "estimand": endpoint,
                "experimental_unit": "library",
                "metrics": ["metric"],
                "acceptance": {"metric_min": 1.0},
            }
            for endpoint in ("input", "scientific")
        },
        "datasets": [
            {
                "dataset_id": "fixture",
                "priority": "P0",
                "release_scope": "test",
                "modules": ["qc"],
                "truth_types": ["ENG"],
                "accessions": [{"id": "generated"}],
                "download": {
                    "raw_reads": "NOT_APPLICABLE",
                    "raw_counts": "GENERATED_LOCAL",
                    "processed": "GENERATED_LOCAL",
                },
                "license": {
                    "status": "GENERATED_LOCAL",
                    "identifier": "test",
                    "url": "LOCAL",
                    "redistribution": "YES",
                },
                "required_metadata": ["library"],
                "endpoint_ids": ["input", "scientific"],
            }
        ],
    }
    (tmp_path / "registry.json").write_text(json.dumps(registry))
    (tmp_path / "index.json").write_text(
        json.dumps(
            {
                "runs": [
                    _valid_run(
                        tmp_path,
                        dataset_id="fixture",
                        endpoint_id="input",
                        metrics={"metric": 1.0},
                    )
                ]
            }
        )
    )

    report, rows = build_report(
        tmp_path / "registry.json",
        tmp_path / "index.json",
        repo_root=tmp_path,
        required_portfolio={"qc": ["fixture"]},
        required_endpoint_portfolio={"qc": {"input": ["fixture"]}},
    )

    assert rows[0]["qc_status"] == "NOT_RUN"
    assert report["endpoint_gates"]["qc"]["input"]["status"] == "PASS"
    assert report["module_gates"]["qc"]["status"] == "PASS"
    assert report["module_gates"]["qc"]["gate_basis"] == "required_endpoint_portfolio"
    assert report["module_gates"]["qc"]["datasets_without_passed_endpoints"] == []


@pytest.mark.parametrize(
    "non_passing_status",
    [
        "NOT_EVALUABLE",
        "CONTRACT_PASS_NOT_PERFORMANCE",
        "SIMULATION_PASS_NOT_EXTERNAL",
    ],
)
def test_non_performance_status_does_not_pass_a_required_endpoint(
    tmp_path, non_passing_status
):
    registry = {
        "schema_name": "scLucidDatasetEvidenceRegistry",
        "endpoint_definitions": {
            "ambient": {
                "module": "qc",
                "estimand": "ambient",
                "experimental_unit": "library",
                "metrics": ["metric"],
                "acceptance": {"metric_min": 1.0},
            }
        },
        "datasets": [
            {
                "dataset_id": "filtered_only",
                "priority": "P0",
                "release_scope": "test",
                "modules": ["qc"],
                "truth_types": ["RV"],
                "accessions": [{"id": "local"}],
                "download": {
                    "raw_reads": "NOT_AVAILABLE",
                    "raw_counts": "NOT_AVAILABLE",
                    "processed": "AVAILABLE",
                },
                "license": {
                    "status": "REVIEW",
                    "identifier": "test",
                    "url": "LOCAL",
                    "redistribution": "NO",
                },
                "required_metadata": ["library"],
                "endpoint_ids": ["ambient"],
            }
        ],
    }
    (tmp_path / "registry.json").write_text(json.dumps(registry))
    (tmp_path / "index.json").write_text(
        json.dumps(
            {
                "runs": [
                    _valid_run(
                        tmp_path,
                        dataset_id="filtered_only",
                        endpoint_id="ambient",
                        metrics={"metric": 1.0},
                        status=non_passing_status,
                    )
                ]
            }
        )
    )

    report, _ = build_report(
        tmp_path / "registry.json",
        tmp_path / "index.json",
        repo_root=tmp_path,
        required_endpoint_portfolio={"qc": {"ambient": ["filtered_only"]}},
    )

    assert report["endpoint_gates"]["qc"]["ambient"]["status"] == "BLOCKED"
    assert report["module_gates"]["qc"]["status"] == "BLOCKED"


def test_passing_status_without_artifact_fails_closed(tmp_path):
    registry = {
        "schema_name": "scLucidDatasetEvidenceRegistry",
        "endpoint_definitions": {
            "input": {
                "module": "qc",
                "estimand": "input integrity",
                "experimental_unit": "library",
                "metrics": ["integrity"],
                "acceptance": {"integrity_min": 1.0},
            }
        },
        "datasets": [
            {
                "dataset_id": "fixture",
                "priority": "ENG",
                "release_scope": "test",
                "modules": ["qc"],
                "truth_types": ["ENG"],
                "accessions": [{"id": "generated"}],
                "download": {
                    "raw_reads": "NOT_APPLICABLE",
                    "raw_counts": "GENERATED_LOCAL",
                    "processed": "GENERATED_LOCAL",
                },
                "license": {
                    "status": "GENERATED_LOCAL",
                    "identifier": "test",
                    "url": "LOCAL",
                    "redistribution": "YES",
                },
                "required_metadata": ["library"],
                "endpoint_ids": ["input"],
            }
        ],
    }
    (tmp_path / "registry.json").write_text(json.dumps(registry))
    (tmp_path / "index.json").write_text(
        json.dumps(
            {
                "runs": [
                    {
                        "dataset_id": "fixture",
                        "endpoint_id": "input",
                        "status": "PASS",
                    }
                ]
            }
        )
    )

    report, rows = build_report(
        tmp_path / "registry.json",
        tmp_path / "index.json",
        repo_root=tmp_path,
        required_endpoint_portfolio={"qc": {"input": ["fixture"]}},
    )

    assert rows[0]["endpoint_statuses"] == "MISSING_ARTIFACT"
    assert report["endpoint_gates"]["qc"]["input"]["status"] == "BLOCKED"


def test_required_endpoint_portfolio_validation_rejects_invalid_bindings():
    registry = json.loads(REGISTRY_PATH.read_text())
    issues = validate_required_endpoint_portfolio(
        registry,
        {
            "qc": {
                "pp_selector_regret": ["scmixology_gse118767"],
                "qc_input_contract": ["missing_dataset"],
                "qc_cell_calling": ["lin2020_pdac", "lin2020_pdac"],
            }
        },
    )

    assert any("registered under preprocess" in issue for issue in issues)
    assert any("required dataset is not registered" in issue for issue in issues)
    assert any("contains duplicates" in issue for issue in issues)
    assert any("does not declare required endpoint qc_cell_calling" in issue for issue in issues)


def test_required_endpoint_portfolio_validation_fails_closed_on_malformed_shapes():
    registry = json.loads(REGISTRY_PATH.read_text())

    assert validate_required_endpoint_portfolio(registry, []) == [
        "Required endpoint portfolio must be a mapping."
    ]
    assert validate_required_endpoint_portfolio(registry, {"qc": []}) == [
        "Required endpoint portfolio for qc must be a mapping."
    ]
    issues = validate_required_endpoint_portfolio(
        registry, {"qc": {"qc_input_contract": [{"not": "a dataset id"}]}}
    )
    assert any("must be a non-empty string" in issue for issue in issues)


def test_evidence_index_cannot_bind_an_undeclared_dataset_endpoint(tmp_path):
    evidence_path = tmp_path / "index.json"
    evidence_path.write_text(
        json.dumps(
            {
                "runs": [
                    _valid_run(
                        tmp_path,
                        dataset_id="pbmc3k_engineering_fixture",
                        endpoint_id="qc_input_contract",
                        metrics={
                            "counts_integrity_rate": 1.0,
                            "sample_key_fail_closed_rate": 1.0,
                            "review_mutation_count": 0,
                        },
                    )
                ]
            }
        )
    )

    report, _ = build_report(
        REGISTRY_PATH,
        evidence_path,
        repo_root=tmp_path,
    )

    assert report["registry_schema_status"] == "BLOCKED"
    assert any(
        "binds undeclared endpoint qc_input_contract" in issue
        for issue in report["issues"]
    )


def _controlled_input_run(tmp_path):
    return _valid_run(
        tmp_path,
        dataset_id="controlled_qc_truth_suite",
        endpoint_id="qc_input_contract",
        metrics={
            "counts_integrity_rate": 1.0,
            "sample_key_fail_closed_rate": 1.0,
            "review_mutation_count": 0,
        },
        data_role="engineering",
    )


def _controlled_input_report(tmp_path, run, *, required_endpoint_portfolio=None):
    evidence_path = tmp_path / "evidence.json"
    evidence_path.write_text(json.dumps({"runs": [run]}))
    return build_report(
        REGISTRY_PATH,
        evidence_path,
        repo_root=tmp_path,
        required_endpoint_portfolio=required_endpoint_portfolio
        or {"qc": {"qc_input_contract": ["controlled_qc_truth_suite"]}},
    )


def test_existing_artifact_with_wrong_hash_fails_closed(tmp_path):
    run = _controlled_input_run(tmp_path)
    run["artifact_sha256"] = "0" * 64

    report, rows = _controlled_input_report(tmp_path, run)

    row = next(row for row in rows if row["dataset_id"] == "controlled_qc_truth_suite")
    assert row["qc_status"] == "BLOCKED"
    audit = report["required_binding_audit"][0]
    assert audit["historical_status"] == "PASS"
    assert audit["current_status"] == "INVALID_ARTIFACT"
    assert "ARTIFACT_HASH_MISMATCH" in audit["artifact_issues"]
    assert report["endpoint_gates"]["qc"]["qc_input_contract"]["status"] == "BLOCKED"


def test_existing_artifact_must_contain_every_registered_metric(tmp_path):
    run = _controlled_input_run(tmp_path)
    artifact_path = tmp_path / run["artifact"]
    artifact = json.loads(artifact_path.read_text())
    del artifact["metrics"]["counts_integrity_rate"]
    artifact_path.write_text(json.dumps(artifact))
    run["artifact_sha256"] = hashlib.sha256(artifact_path.read_bytes()).hexdigest()

    report, _ = _controlled_input_report(tmp_path, run)

    audit = report["required_binding_audit"][0]
    assert audit["current_status"] == "INVALID_ARTIFACT"
    assert "METRIC_MISSING:counts_integrity_rate" in audit["artifact_issues"]


@pytest.mark.parametrize("payload", [{}, None, [], "not-an-object"])
def test_empty_or_non_object_artifact_cannot_be_validated(tmp_path, payload):
    run = _controlled_input_run(tmp_path)
    artifact_path = tmp_path / run["artifact"]
    artifact_path.write_text(json.dumps(payload))
    run["artifact_sha256"] = hashlib.sha256(artifact_path.read_bytes()).hexdigest()

    report, _ = _controlled_input_report(tmp_path, run)

    audit = report["required_binding_audit"][0]
    assert audit["artifact_validation_status"] == "INVALID_ARTIFACT"
    assert audit["current_status"] == "INVALID_ARTIFACT"
    assert "ARTIFACT_INVALID_SHAPE" in audit["artifact_issues"]


@pytest.mark.parametrize("field", ["schema_name", "schema_version"])
def test_endpoint_artifact_schema_is_exactly_enforced(tmp_path, field):
    run = _controlled_input_run(tmp_path)
    artifact_path = tmp_path / run["artifact"]
    artifact = json.loads(artifact_path.read_text())
    artifact[field] = "unsupported"
    artifact_path.write_text(json.dumps(artifact))
    run["artifact_sha256"] = hashlib.sha256(artifact_path.read_bytes()).hexdigest()

    report, _ = _controlled_input_report(tmp_path, run)

    audit = report["required_binding_audit"][0]
    assert audit["current_status"] == "INVALID_ARTIFACT"
    assert f"ARTIFACT_SCHEMA_MISMATCH:{field}" in audit["artifact_issues"]


@pytest.mark.parametrize("metric", ["relative_regret", "biology_loss"])
def test_declared_pass_must_satisfy_endpoint_acceptance_thresholds(tmp_path, metric):
    metrics = {
        "relative_regret": 0.01,
        "biology_loss": 0.0,
        "selected_candidate_consistency": 1.0,
        "eligible_candidate_coverage": 1.0,
    }
    run = _valid_run(
        tmp_path,
        dataset_id="scmixology_gse118767",
        endpoint_id="pp_selector_regret",
        metrics=metrics,
        data_role="development",
        used_for_method_changes=True,
    )
    metrics[metric] = 9
    artifact_path = tmp_path / run["artifact"]
    artifact = json.loads(artifact_path.read_text())
    artifact["metrics"] = metrics
    artifact_path.write_text(json.dumps(artifact))
    run["metric_snapshot"] = metrics
    run["artifact_sha256"] = hashlib.sha256(artifact_path.read_bytes()).hexdigest()

    report, _ = _controlled_input_report(
        tmp_path,
        run,
        required_endpoint_portfolio={
            "preprocess": {"pp_selector_regret": ["scmixology_gse118767"]}
        },
    )

    audit = report["required_binding_audit"][0]
    assert audit["current_status"] == "INVALID_ARTIFACT"
    assert any(
        issue.startswith("ACCEPTANCE_RULE_FAIL:") and metric in issue
        for issue in audit["artifact_issues"]
    )


def test_scientifically_failing_artifact_remains_valid_fail(tmp_path):
    metrics = {
        "relative_regret": 9,
        "biology_loss": 0.0,
        "selected_candidate_consistency": 1.0,
        "eligible_candidate_coverage": 1.0,
    }
    run = _valid_run(
        tmp_path,
        dataset_id="scmixology_gse118767",
        endpoint_id="pp_selector_regret",
        metrics=metrics,
        status="FAIL",
        data_role="development",
        used_for_method_changes=True,
    )

    report, _ = _controlled_input_report(
        tmp_path,
        run,
        required_endpoint_portfolio={
            "preprocess": {"pp_selector_regret": ["scmixology_gse118767"]}
        },
    )

    audit = report["required_binding_audit"][0]
    assert audit["artifact_validation_status"] == "VALID"
    assert audit["current_status"] == "FAIL"


@pytest.mark.parametrize("mode", ["missing", "tampered", "empty", "absent"])
def test_native_scientific_sources_are_required_and_hash_bound(tmp_path, mode):
    run = _controlled_input_run(tmp_path)
    artifact_path = tmp_path / run["artifact"]
    artifact = json.loads(artifact_path.read_text())
    native = artifact["native_sources"][0]
    if mode == "missing":
        (tmp_path / native["source_id"]).unlink()
    elif mode == "tampered":
        (tmp_path / native["source_id"]).write_text('{"status": "PASS", "tampered": true}')
    elif mode == "empty":
        artifact["native_sources"] = []
    else:
        del artifact["native_sources"]
    artifact_path.write_text(json.dumps(artifact))
    run["artifact_sha256"] = hashlib.sha256(artifact_path.read_bytes()).hexdigest()

    report, _ = _controlled_input_report(tmp_path, run)

    audit = report["required_binding_audit"][0]
    assert audit["current_status"] == "INVALID_ARTIFACT"
    assert any(issue.startswith("NATIVE_") for issue in audit["artifact_issues"])


def test_native_report_nested_artifacts_are_hash_bound(tmp_path):
    run = _controlled_input_run(tmp_path)
    artifact_path = tmp_path / run["artifact"]
    artifact = json.loads(artifact_path.read_text())
    native_path = tmp_path / artifact["native_sources"][0]["source_id"]
    native = json.loads(native_path.read_text())
    nested_path = tmp_path / "native_metrics.tsv"
    nested_path.write_text("metric\tvalue\nutility\t1.0\n")
    native["artifacts"] = {
        "metrics": {
            "source_id": nested_path.name,
            "sha256": hashlib.sha256(nested_path.read_bytes()).hexdigest(),
        }
    }
    native_path.write_text(json.dumps(native))
    artifact["native_sources"][0]["sha256"] = hashlib.sha256(native_path.read_bytes()).hexdigest()
    artifact_path.write_text(json.dumps(artifact))
    run["artifact_sha256"] = hashlib.sha256(artifact_path.read_bytes()).hexdigest()
    initial, _ = _controlled_input_report(tmp_path, run)
    assert initial["required_binding_audit"][0]["artifact_validation_status"] == "VALID"

    nested_path.unlink()
    report, _ = _controlled_input_report(tmp_path, run)

    audit = report["required_binding_audit"][0]
    assert audit["current_status"] == "INVALID_ARTIFACT"
    assert "NATIVE_ARTIFACT_SOURCE_MISSING" in audit["artifact_issues"]


def test_input_source_tampering_invalidates_otherwise_consistent_artifact(tmp_path):
    run = _controlled_input_run(tmp_path)
    initial, _ = _controlled_input_report(tmp_path, run)
    assert initial["required_binding_audit"][0]["artifact_validation_status"] == "VALID"

    (tmp_path / run["input_binding"]["source_id"]).write_text("tampered input\n")
    report, _ = _controlled_input_report(tmp_path, run)

    audit = report["required_binding_audit"][0]
    assert audit["current_status"] == "INVALID_ARTIFACT"
    assert "INPUT_HASH_MISMATCH" in audit["artifact_issues"]


def test_method_changed_data_cannot_be_registered_as_independent_test(tmp_path):
    run = _controlled_input_run(tmp_path)
    run["used_for_method_changes"] = True
    run["data_role"] = "independent_test"
    artifact_path = tmp_path / run["artifact"]
    artifact = json.loads(artifact_path.read_text())
    artifact["used_for_method_changes"] = True
    artifact_path.write_text(json.dumps(artifact))
    run["artifact_sha256"] = hashlib.sha256(artifact_path.read_bytes()).hexdigest()

    report, _ = _controlled_input_report(tmp_path, run)

    audit = report["required_binding_audit"][0]
    assert audit["current_status"] == "INVALID_ARTIFACT"
    assert "DATA_ROLE_INVALID" in audit["artifact_issues"]


def test_stage_a_baseline_covers_all_bindings_and_preserves_history(tmp_path):
    contract = json.loads(CONTRACT_PATH.read_text())

    report, _ = build_report(
        REGISTRY_PATH,
        STAGE_A_INDEX_PATH,
        repo_root=REPO_ROOT,
        required_portfolio=contract["required_dataset_portfolio"],
        required_endpoint_portfolio=contract["required_endpoint_portfolio"],
        contract_path=CONTRACT_PATH,
    )

    audit = report["required_binding_audit"]
    assert len(audit) == 83
    assert sum(row["module"] == "qc" for row in audit) == 34
    assert sum(row["module"] == "preprocess" for row in audit) == 49
    assert report["required_binding_count"] == 83
    ambient = next(
        row
        for row in audit
        if row["dataset_id"] == "tenx_hgmm_6k"
        and row["endpoint_id"] == "qc_ambient_correction"
    )
    assert ambient["historical_status"] == "FAIL"
    assert ambient["historical_metric_snapshot"]["contamination_reduction"] == 0.0
    assert ambient["current_status"] == "MISSING_ARTIFACT"
    assert ambient["historical_result_preserved"] is True
    assert ambient["source_hashes"]["acceptance_contract"]
    assert ambient["minimal_next_action"]
    selector = next(
        row
        for row in audit
        if row["dataset_id"] == "scmixology_gse118767"
        and row["endpoint_id"] == "pp_selector_regret"
    )
    assert selector["historical_status"] == "PASS"
    assert selector["current_status"] == "MISSING_ARTIFACT"


def test_blocked_artifact_can_be_valid_without_becoming_passing_evidence(tmp_path):
    run = _valid_run(
        tmp_path,
        dataset_id="real_project_panel",
        endpoint_id="pp_selector_regret",
        metrics={},
        status="BLOCKED",
        data_role="real_project_review",
    )

    report, _ = _controlled_input_report(
        tmp_path,
        run,
        required_endpoint_portfolio={
            "preprocess": {"pp_selector_regret": ["real_project_panel"]}
        },
    )

    audit = report["required_binding_audit"][0]
    assert audit["artifact_validation_status"] == "VALID"
    assert audit["current_status"] == "BLOCKED"
    assert report["artifact_integrity_status"] == "PASS"
    assert report["endpoint_gates"]["preprocess"]["pp_selector_regret"]["status"] == "BLOCKED"
