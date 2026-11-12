from __future__ import annotations

import hashlib
import json

import pytest

from validation.qc_preprocess.build_maturity_gate_report import build_report


def _write(path, payload):
    path.write_text(json.dumps(payload))
    return path


def _sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _inputs(tmp_path):
    contract = _write(
        tmp_path / "contract.json",
        {
            "schema_version": "sclucid_qc_preprocess_acceptance_v1.2",
            "external_projects": ["P1", "P2", "P3"],
            "required_endpoint_portfolio": {
                "qc": {"qc_input_contract": ["qc_fixture"]},
                "preprocess": {"pp_policy_execution": ["pp_fixture"]},
            },
        },
    )
    portfolio = _write(
        tmp_path / "portfolio.json",
        {
            "schema_version": "sclucid_dataset_evidence_readiness_v1.2",
            "registry_schema_status": "PASS",
            "artifact_integrity_status": "PASS",
            "artifact_integrity_by_module": {
                "qc": {"status": "PASS"},
                "preprocess": {"status": "PASS"},
            },
            "source_acceptance_contract_sha256": _sha256(contract),
            "required_endpoint_portfolio": {
                "qc": {"qc_input_contract": ["qc_fixture"]},
                "preprocess": {"pp_policy_execution": ["pp_fixture"]},
            },
            "required_binding_count": 2,
            "module_gates": {
                "qc": {"status": "PASS"},
                "preprocess": {"status": "PASS"},
                "analysis": {"status": "PASS"},
            },
        },
    )
    qc = _write(
        tmp_path / "qc.json",
        {
            "status": "PASS",
            "dataset_coverage": {"status": "PASS"},
            "label_gate": {"status": "PASS"},
        },
    )
    preprocess = _write(
        tmp_path / "preprocess.json",
        {
            "candidate_acceptance": {"status": "PASS"},
            "integration_review": {"status": "PASS_BASELINE"},
            "release_gate": {"status": "PASS"},
        },
    )
    ux = _write(
        tmp_path / "ux.json",
        {
            "schema_version": "sclucid_real_project_ux_acceptance_v1",
            "status": "PASS",
            "projects": [
                {"project": project, "status": "PASS"} for project in ("P1", "P2", "P3")
            ],
        },
    )
    full_qc = _write(
        tmp_path / "full_qc.json",
        {
            "schema_version": "sclucid_full_qc_validation_readiness_v1.1",
            "status": "PASS",
            "source_acceptance_contract_sha256": _sha256(contract),
            "source_readiness_sha256": _sha256(portfolio),
            "required_binding_count": 1,
            "head_count": 1,
            "blocked_heads": [],
            "upstream_issues": [],
            "contract_issues": [],
            "evidence_heads": [
                {
                    "endpoint_id": "qc_input_contract",
                    "status": "PASS",
                    "required_datasets": ["qc_fixture"],
                    "dataset_statuses": {"qc_fixture": "PASS"},
                    "blockers": [],
                }
            ],
        },
    )
    full_preprocess = _write(
        tmp_path / "full_preprocess.json",
        {
            "schema_version": "sclucid_full_preprocess_validation_readiness_v1.1",
            "status": "PASS",
            "source_acceptance_contract_sha256": _sha256(contract),
            "source_readiness_sha256": _sha256(portfolio),
            "required_binding_count": 1,
            "head_count": 1,
            "blocked_heads": [],
            "upstream_issues": [],
            "contract_issues": [],
            "evidence_heads": [
                {
                    "endpoint_id": "pp_policy_execution",
                    "status": "PASS",
                    "required_datasets": ["pp_fixture"],
                    "dataset_statuses": {"pp_fixture": "PASS"},
                    "blockers": [],
                }
            ],
        },
    )
    return contract, qc, preprocess, ux, portfolio, full_qc, full_preprocess


def _build(paths):
    contract, qc, preprocess, ux, portfolio, full_qc, full_preprocess = paths
    return build_report(
        qc,
        preprocess,
        ux,
        portfolio,
        full_qc,
        full_preprocess,
        contract_path=contract,
    )


def test_complete_report_chain_can_pass_without_promoting_analysis(tmp_path):
    report = _build(_inputs(tmp_path))

    assert report["status"] == "READY"
    assert report["combined_status"] == "READY"
    assert report["module_status"] == {
        "qc": "CORE",
        "preprocess": "CORE",
        "analysis": "REVIEW",
    }
    assert report["gates"]["analysis_scientific_acceptance"]["status"] == "BLOCKED"
    assert report["downstream_feature_development"] == "UNFROZEN"


@pytest.mark.parametrize("missing_index", [5, 6])
def test_missing_full_head_report_fails_closed(tmp_path, missing_index):
    paths = list(_inputs(tmp_path))
    paths[missing_index] = tmp_path / f"missing_{missing_index}.json"

    report = _build(paths)

    gate_name = "qc_full_head_acceptance" if missing_index == 5 else "preprocess_full_head_acceptance"
    assert report["status"] == "BLOCKED"
    assert report["gates"][gate_name]["status"] == "BLOCKED"
    assert "MISSING_REPORT" in report["gates"][gate_name]["issues"]
    assert report["gates"][gate_name]["compatibility_mode"] is False


@pytest.mark.parametrize("full_index", [5, 6])
def test_malformed_full_head_report_returns_structured_block(tmp_path, full_index):
    paths = list(_inputs(tmp_path))
    paths[full_index].write_text("{not-json")

    report = _build(paths)

    gate_name = "qc_full_head_acceptance" if full_index == 5 else "preprocess_full_head_acceptance"
    assert report["status"] == "BLOCKED"
    assert "INVALID_JSON" in report["gates"][gate_name]["issues"]


def test_full_head_contract_mismatch_cannot_be_hidden_by_top_level_pass(tmp_path):
    paths = list(_inputs(tmp_path))
    full_qc = json.loads(paths[5].read_text())
    full_qc["source_acceptance_contract_sha256"] = "0" * 64
    paths[5].write_text(json.dumps(full_qc))

    report = _build(paths)

    assert report["status"] == "BLOCKED"
    assert report["module_status"]["qc"] == "REVIEW"
    assert "CONTRACT_HASH_MISMATCH" in report["gates"]["qc_full_head_acceptance"]["issues"]


def test_full_head_binding_mismatch_cannot_be_hidden_by_top_level_pass(tmp_path):
    paths = list(_inputs(tmp_path))
    full_preprocess = json.loads(paths[6].read_text())
    full_preprocess["evidence_heads"][0]["required_datasets"] = ["stale_fixture"]
    paths[6].write_text(json.dumps(full_preprocess))

    report = _build(paths)

    assert report["status"] == "BLOCKED"
    assert report["module_status"]["preprocess"] == "REVIEW"
    assert "BINDING_SET_MISMATCH" in report["gates"]["preprocess_full_head_acceptance"]["issues"]


@pytest.mark.parametrize("module,full_index", [("qc", 5), ("preprocess", 6)])
@pytest.mark.parametrize(
    "corruption",
    [
        "head_failed",
        "head_status_missing",
        "dataset_failed",
        "dataset_missing",
        "dataset_statuses_missing",
        "dataset_statuses_invalid",
        "dataset_statuses_extra",
        "duplicate_head",
        "missing_head",
        "head_blockers",
        "blocked_heads",
        "upstream_issues",
        "contract_issues",
        "missing_blocked_heads",
        "missing_upstream_issues",
        "missing_contract_issues",
    ],
)
def test_full_head_subresults_cannot_be_hidden_by_top_level_pass(
    tmp_path, module, full_index, corruption
):
    paths = _inputs(tmp_path)
    full = json.loads(paths[full_index].read_text())
    head = full["evidence_heads"][0]
    dataset = head["required_datasets"][0]
    if corruption == "head_failed":
        head["status"] = "FAIL"
    elif corruption == "head_status_missing":
        del head["status"]
    elif corruption == "dataset_failed":
        head["dataset_statuses"][dataset] = "FAIL"
    elif corruption == "dataset_missing":
        del head["dataset_statuses"][dataset]
    elif corruption == "dataset_statuses_missing":
        del head["dataset_statuses"]
    elif corruption == "dataset_statuses_invalid":
        head["dataset_statuses"] = ["PASS"]
    elif corruption == "dataset_statuses_extra":
        head["dataset_statuses"]["unregistered_dataset"] = "PASS"
    elif corruption == "duplicate_head":
        full["evidence_heads"].append(dict(head))
    elif corruption == "missing_head":
        full["evidence_heads"] = []
    elif corruption == "head_blockers":
        head["blockers"] = ["unresolved source evidence"]
    elif corruption.startswith("missing_"):
        del full[corruption.removeprefix("missing_")]
    else:
        full[corruption] = [head["endpoint_id"]]
    _write(paths[full_index], full)

    report = _build(paths)

    assert report["module_status"][module] == "REVIEW"
    assert report["combined_status"] == "BLOCKED"
    assert report["gates"][f"{module}_full_head_acceptance"]["status"] == "BLOCKED"
    assert report["gates"][f"{module}_full_head_acceptance"]["issues"]


@pytest.mark.parametrize("full_index", [5, 6])
def test_full_head_accepts_pass_baseline_dataset_evidence(tmp_path, full_index):
    paths = _inputs(tmp_path)
    full = json.loads(paths[full_index].read_text())
    head = full["evidence_heads"][0]
    head["dataset_statuses"][head["required_datasets"][0]] = "PASS_BASELINE"
    _write(paths[full_index], full)

    assert _build(paths)["combined_status"] == "READY"


def _refresh_full_head_portfolio_hashes(paths):
    for path in paths[5:]:
        full = json.loads(path.read_text())
        full["source_readiness_sha256"] = _sha256(paths[4])
        _write(path, full)


@pytest.mark.parametrize("blocked_module,full_index", [("qc", 5), ("preprocess", 6)])
def test_artifact_integrity_blocks_only_its_own_module(tmp_path, blocked_module, full_index):
    paths = _inputs(tmp_path)
    portfolio = json.loads(paths[4].read_text())
    portfolio["artifact_integrity_status"] = "BLOCKED"
    portfolio["artifact_integrity_by_module"][blocked_module]["status"] = "BLOCKED"
    portfolio["module_gates"][blocked_module]["status"] = "BLOCKED"
    _write(paths[4], portfolio)
    full = json.loads(paths[full_index].read_text())
    head = full["evidence_heads"][0]
    full["status"] = "BLOCKED"
    full["blocked_heads"] = [head["endpoint_id"]]
    head["status"] = "BLOCKED"
    head["dataset_statuses"][head["required_datasets"][0]] = "MISSING_ARTIFACT"
    _write(paths[full_index], full)
    _refresh_full_head_portfolio_hashes(paths)

    report = _build(paths)

    other_module = "preprocess" if blocked_module == "qc" else "qc"
    assert report["module_status"][blocked_module] == "REVIEW"
    assert report["module_status"][other_module] == "CORE"
    assert report["combined_status"] == "BLOCKED"
    assert report["gates"]["dataset_portfolio"]["status"] == "BLOCKED"


@pytest.mark.parametrize("module", ["qc", "preprocess"])
@pytest.mark.parametrize("mode", ["missing", "null", "invalid", "missing_status"])
def test_module_integrity_cannot_fall_back_to_global_pass(tmp_path, module, mode):
    paths = _inputs(tmp_path)
    portfolio = json.loads(paths[4].read_text())
    if mode == "missing":
        del portfolio["artifact_integrity_by_module"][module]
    else:
        portfolio["artifact_integrity_by_module"][module] = {
            "null": None,
            "invalid": [],
            "missing_status": {},
        }[mode]
    _write(paths[4], portfolio)
    _refresh_full_head_portfolio_hashes(paths)

    report = _build(paths)

    other_module = "preprocess" if module == "qc" else "qc"
    assert report["module_status"][module] == "REVIEW"
    assert report["module_status"][other_module] == "CORE"
    assert report["combined_status"] == "BLOCKED"


@pytest.mark.parametrize("mode", ["missing", "null", "invalid"])
def test_missing_integrity_collection_blocks_both_modules(tmp_path, mode):
    paths = _inputs(tmp_path)
    portfolio = json.loads(paths[4].read_text())
    if mode == "missing":
        del portfolio["artifact_integrity_by_module"]
    else:
        portfolio["artifact_integrity_by_module"] = None if mode == "null" else []
    _write(paths[4], portfolio)
    _refresh_full_head_portfolio_hashes(paths)

    report = _build(paths)

    assert report["module_status"]["qc"] == "REVIEW"
    assert report["module_status"]["preprocess"] == "REVIEW"
    assert report["combined_status"] == "BLOCKED"


def test_shared_portfolio_contract_gate_still_blocks_both_modules(tmp_path):
    paths = _inputs(tmp_path)
    portfolio = json.loads(paths[4].read_text())
    portfolio["source_acceptance_contract_sha256"] = "0" * 64
    _write(paths[4], portfolio)
    _refresh_full_head_portfolio_hashes(paths)

    report = _build(paths)

    assert report["module_status"]["qc"] == "REVIEW"
    assert report["module_status"]["preprocess"] == "REVIEW"
    assert "CONTRACT_HASH_MISMATCH" in report["report_chain_issues"]["dataset_portfolio"]


def test_qc_can_be_core_while_preprocess_and_combined_release_remain_blocked(tmp_path):
    paths = list(_inputs(tmp_path))
    full_preprocess = json.loads(paths[6].read_text())
    full_preprocess["status"] = "BLOCKED"
    full_preprocess["blocked_heads"] = ["pp_policy_execution"]
    full_preprocess["evidence_heads"][0]["status"] = "BLOCKED"
    paths[6].write_text(json.dumps(full_preprocess))

    report = _build(paths)

    assert report["module_status"]["qc"] == "CORE"
    assert report["module_status"]["preprocess"] == "REVIEW"
    assert report["combined_status"] == "BLOCKED"


def test_shared_real_project_ux_gate_applies_to_both_modules(tmp_path):
    paths = list(_inputs(tmp_path))
    paths[3] = _write(tmp_path / "ux_blocked.json", {"status": "BLOCKED"})

    report = _build(paths)

    assert report["gates"]["real_project_ux"]["status"] == "BLOCKED"
    assert report["module_status"]["qc"] == "REVIEW"
    assert report["module_status"]["preprocess"] == "REVIEW"
    assert report["combined_status"] == "BLOCKED"


def test_maturity_gate_rejects_pooled_real_project_ux_pass(tmp_path):
    paths = list(_inputs(tmp_path))
    paths[3] = _write(
        tmp_path / "ux_pooled.json",
        {
            "schema_version": "sclucid_real_project_ux_acceptance_v1",
            "status": "PASS",
            "projects": [{"project": "real_project_panel", "status": "PASS"}],
        },
    )

    report = _build(paths)

    assert report["gates"]["real_project_ux"]["status"] == "BLOCKED"
    assert "PROJECT_COVERAGE_MISMATCH" in report["gates"]["real_project_ux"]["issues"]
    assert report["module_status"] == {
        "qc": "REVIEW",
        "preprocess": "REVIEW",
        "analysis": "REVIEW",
    }


def test_maturity_gate_rejects_missing_individual_project_result(tmp_path):
    paths = list(_inputs(tmp_path))
    ux = json.loads(paths[3].read_text())
    ux["projects"] = ux["projects"][:2]
    paths[3].write_text(json.dumps(ux))

    report = _build(paths)

    assert report["gates"]["real_project_ux"]["status"] == "BLOCKED"
    assert "PROJECT_COVERAGE_MISMATCH" in report["gates"]["real_project_ux"]["issues"]


def test_maturity_gate_allows_bounded_tasks_without_promoting_scientific_readiness(tmp_path):
    paths = list(_inputs(tmp_path))
    paths[1] = _write(
        tmp_path / "qc_blocked.json",
        {
            "status": "BLOCKED",
            "dataset_coverage": {"status": "PASS"},
            "label_gate": {"status": "BLOCKED"},
        },
    )

    report = _build(paths)

    assert report["status"] == "BLOCKED"
    assert report["downstream_feature_development"] == "FROZEN"
    scope = report["development_scope"]
    assert scope["bounded_task_prototypes"] == ["Q1", "Q2"]
    assert scope["necessary_reliability_fixes"] == "ALLOWED"
    assert scope["broad_feature_expansion"] == "FROZEN"
    assert scope["scientific_release_promoted_by_prototype"] is False
