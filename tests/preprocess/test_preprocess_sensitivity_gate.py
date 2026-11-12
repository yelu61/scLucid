from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pytest

from validation.preprocess.build_preprocess_sensitivity_gate import build_gate

REGISTERED_VARIANTS = [
    {"n_top_genes": 1000, "n_pcs": 20},
    {"n_top_genes": 2000, "n_pcs": 30},
    {"n_top_genes": 3000, "n_pcs": 50},
]


def _sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _default_contract_path():
    return Path("validation/qc_preprocess/acceptance_contract.json")


def _report(
    path,
    *,
    selected="standard_unintegrated",
    regret=0.01,
    status="PASS",
    variant=None,
    dataset="scmixology_gse118767",
    input_sha256="a" * 64,
    contract_sha256=None,
    seed=17,
):
    path.write_text(
        json.dumps(
            {
                "schema_version": "sclucid_mixology_preprocess_benchmark_v1.2",
                "variant": {**(variant if variant is not None else REGISTERED_VARIANTS[1]), "seed": seed},
                "dataset_registry_id": dataset,
                "source_sha256": input_sha256,
                "acceptance_contract": {
                    "sha256": contract_sha256 or _sha256(_default_contract_path())
                },
                "candidate_acceptance": {
                    "status": status,
                    "datasets": [{"regret": regret}],
                },
                "product_policy": {"selected_candidate": selected},
                "integration_review": {"status": "PASS_BASELINE"},
            }
        )
    )
    return path


def _native_manifest(reports):
    path = reports[0].parent / "native_manifest.json"
    path.write_text(json.dumps({
        "schema_version": "sclucid_native_evidence_manifest_v1",
        "reports": [
            {"path": report.name, "sha256": _sha256(report)} for report in reports
        ],
    }))
    return path


def _build_gate(reports):
    return build_gate(reports, native_manifest_path=_native_manifest(reports))


def test_sensitivity_gate_requires_three_consistent_passing_variants(tmp_path):
    reports = [
        _report(
            tmp_path / f"run_{index}.json",
            regret=0.01 * (index + 1),
            variant=variant,
        )
        for index, variant in enumerate(REGISTERED_VARIANTS)
    ]

    gate = _build_gate(reports)

    assert gate["status"] == "PASS"
    assert gate["selected_candidates"] == ["standard_unintegrated"]


def test_sensitivity_gate_blocks_selector_instability(tmp_path):
    reports = [
        _report(tmp_path / f"{letter}.json", variant=variant, **kwargs)
        for letter, variant, kwargs in (
            ("a", REGISTERED_VARIANTS[0], {}),
            ("b", REGISTERED_VARIANTS[1], {}),
            ("c", REGISTERED_VARIANTS[2], {"selected": "complex"}),
        )
    ]

    gate = _build_gate(reports)

    assert gate["status"] == "BLOCKED"
    assert gate["checks"]["selection_stability"] == "BLOCKED"


def test_sensitivity_gate_rejects_duplicate_registered_variants(tmp_path):
    reports = [
        _report(tmp_path / f"run_{index}.json", variant=REGISTERED_VARIANTS[0])
        for index in range(3)
    ]

    gate = _build_gate(reports)

    assert gate["status"] == "BLOCKED"
    assert gate["checks"]["unique_registered_variants"] == "BLOCKED"
    assert gate["checks"]["exact_registered_variants"] == "BLOCKED"


def test_sensitivity_gate_rejects_unregistered_variant_substitution(tmp_path):
    reports = [
        _report(tmp_path / "a.json", variant=REGISTERED_VARIANTS[0]),
        _report(tmp_path / "b.json", variant=REGISTERED_VARIANTS[1]),
        _report(tmp_path / "c.json", variant={"n_top_genes": 5000, "n_pcs": 100}),
    ]

    gate = _build_gate(reports)

    assert gate["status"] == "BLOCKED"
    assert gate["checks"]["exact_registered_variants"] == "BLOCKED"


@pytest.mark.parametrize(
    "override",
    [
        {"dataset": "another_dataset"},
        {"input_sha256": "b" * 64},
        {"contract_sha256": "0" * 64},
        {"seed": 18},
    ],
)
def test_sensitivity_gate_requires_the_same_dataset_input_contract_and_seed(
    tmp_path, override
):
    reports = [
        _report(tmp_path / f"run_{index}.json", variant=variant)
        for index, variant in enumerate(REGISTERED_VARIANTS)
    ]
    _report(tmp_path / "run_2.json", variant=REGISTERED_VARIANTS[2], **override)

    gate = _build_gate(reports)

    assert gate["status"] == "BLOCKED"
    assert gate["checks"]["same_source"] == "BLOCKED"


def test_sensitivity_gate_requires_hash_bound_native_report_manifest(tmp_path):
    reports = [
        _report(tmp_path / f"run_{index}.json", variant=variant)
        for index, variant in enumerate(REGISTERED_VARIANTS)
    ]
    manifest = _native_manifest(reports)
    reports[0].write_text(reports[0].read_text() + "\n")

    gate = build_gate(reports, native_manifest_path=manifest)

    assert gate["status"] == "BLOCKED"
    assert gate["checks"]["native_manifest"] == "BLOCKED"
