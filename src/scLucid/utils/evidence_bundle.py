"""Strict, sidecar-backed persistence for QC and Preprocess RunEvidence."""

from __future__ import annotations

import hashlib
import importlib.metadata
import json
import math
import os
import platform
from collections.abc import Mapping
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
from anndata import AnnData, read_h5ad
from pydantic import BaseModel, ValidationError

from ..decision import (
    POLICY_SCHEMA_VERSION,
    RUN_EVIDENCE_SCHEMA_VERSION,
    DecisionCard,
    PreprocessPolicy,
    QCPolicy,
    RunEvidence,
)
from .context import ProjectContext
from .helpers import _policy_output_fingerprint
from .sanitize import sanitize_for_hdf5

BUNDLE_SCHEMA_NAME = "scLucidRunEvidenceBundle"
BUNDLE_SCHEMA_VERSION = "1.1.0"
BUNDLE_COMPLETION_SCHEMA_VERSION = "sclucid_run_evidence_bundle_complete_v1"
H5AD_LINK_SCHEMA_VERSION = "sclucid_h5ad_evidence_link_v2"
H5AD_DELIVERY_SCHEMA_VERSION = "sclucid_h5ad_run_evidence_delivery_v2"
_BUNDLE_FILES = ("decision_card", "policy", "run_evidence")
_OUTPUT_CORE_FIELDS = (
    "n_obs", "n_vars", "obs_names_sha256", "var_names_sha256",
    "matrix_source", "matrix_sha256",
)


class EvidenceBundleError(ValueError):
    """Raised when persisted scientific evidence fails strict verification."""


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _json_value(value: Any, *, path: str = "evidence") -> Any:
    """Convert explicitly supported values without lossy string fallbacks."""
    if isinstance(value, BaseModel):
        excluded = {"adata", "decision_card"} if isinstance(value, RunEvidence) else set()
        return _json_value(value.model_dump(mode="python", exclude=excluded), path=path)
    if value is None or isinstance(value, (str, bool, int)):
        return value
    if isinstance(value, float):
        if not math.isfinite(value):
            raise TypeError(f"Unsupported non-finite number at {path}.")
        return value
    if isinstance(value, np.generic):
        return _json_value(value.item(), path=path)
    if isinstance(value, Mapping):
        converted: dict[str, Any] = {}
        for key, item in value.items():
            if not isinstance(key, str):
                raise TypeError(f"Unsupported non-string JSON key at {path}: {key!r}.")
            converted[key] = _json_value(item, path=f"{path}.{key}")
        return converted
    if isinstance(value, (list, tuple)):
        return [_json_value(item, path=f"{path}[{index}]") for index, item in enumerate(value)]
    raise TypeError(f"Unsupported value at {path}: {type(value).__name__}.")


def _content_sha256(value: Any) -> str:
    converted = _json_value(value)
    encoded = json.dumps(
        converted, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False
    ).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


def _no_duplicate_keys(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    result: dict[str, Any] = {}
    for key, value in pairs:
        if key in result:
            raise EvidenceBundleError(f"Duplicate JSON key: {key}.")
        result[key] = value
    return result


def _read_json(path: Path) -> dict[str, Any]:
    try:
        payload = json.loads(
            path.read_text(),
            object_pairs_hook=_no_duplicate_keys,
            parse_constant=lambda value: (_ for _ in ()).throw(
                EvidenceBundleError(f"Non-finite JSON number: {value}.")
            ),
        )
    except EvidenceBundleError:
        raise
    except (OSError, UnicodeError, json.JSONDecodeError) as exc:
        raise EvidenceBundleError(f"Cannot read valid JSON from {path}: {exc}") from exc
    if not isinstance(payload, dict):
        raise EvidenceBundleError(f"Expected a JSON object in {path}.")
    return payload


def _write_json(path: Path, payload: Mapping[str, Any]) -> None:
    converted = _json_value(payload, path=path.name)
    try:
        with path.open("x", encoding="utf-8") as handle:
            json.dump(converted, handle, indent=2, allow_nan=False)
            handle.write("\n")
    except FileExistsError as exc:
        raise FileExistsError(f"Refusing to overwrite evidence file: {path}") from exc


def _strict_model(model_type: type[BaseModel], payload: Any, *, label: str) -> BaseModel:
    if not isinstance(payload, dict):
        raise EvidenceBundleError(f"{label} must be a JSON object.")
    unexpected = sorted(set(payload) - set(model_type.model_fields))
    if unexpected:
        raise EvidenceBundleError(f"{label} contains unexpected fields: {unexpected}.")
    try:
        return model_type.model_validate(payload)
    except ValidationError as exc:
        raise EvidenceBundleError(f"{label} failed strict schema validation: {exc}") from exc


def _policy_type(stage: str) -> type[QCPolicy] | type[PreprocessPolicy]:
    if stage == "qc":
        return QCPolicy
    if stage == "preprocess":
        return PreprocessPolicy
    raise EvidenceBundleError(f"Unsupported evidence stage: {stage!r}.")


def _validate_payloads(
    card_payload: dict[str, Any],
    policy_payload: dict[str, Any],
    run_payload: dict[str, Any],
    *,
    stage: str,
) -> tuple[DecisionCard, QCPolicy | PreprocessPolicy, RunEvidence]:
    policy_class = _policy_type(stage)
    if "context" in policy_payload:
        _strict_model(ProjectContext, policy_payload["context"], label=f"{stage} policy context")
    policy = _strict_model(policy_class, policy_payload, label=f"{stage} policy")
    card = _strict_model(DecisionCard, card_payload, label=f"{stage} decision card")
    run = _strict_model(RunEvidence, run_payload, label=f"{stage} RunEvidence")
    assert isinstance(card, DecisionCard)
    assert isinstance(run, RunEvidence)

    if policy.schema_version != POLICY_SCHEMA_VERSION:
        raise EvidenceBundleError(f"Unsupported policy schema: {policy.schema_version!r}.")
    if run.schema_version != RUN_EVIDENCE_SCHEMA_VERSION:
        raise EvidenceBundleError(f"Unsupported RunEvidence schema: {run.schema_version!r}.")
    if card.stage != stage or run.stage != stage:
        raise EvidenceBundleError("DecisionCard/RunEvidence stage is inconsistent with the bundle.")
    if card.status != policy.status or run.status != policy.status:
        raise EvidenceBundleError("Card, policy, and RunEvidence statuses are inconsistent.")
    if _json_value(card.policy) != _json_value(policy_payload):
        raise EvidenceBundleError("DecisionCard policy does not match the standalone policy.")
    if _json_value(run.policy) != _json_value(policy_payload):
        raise EvidenceBundleError("RunEvidence policy does not match the standalone policy.")
    if run.result.get("run_id") != run.run_id or run.result.get("policy_id") != policy.policy_id:
        raise EvidenceBundleError("RunEvidence result IDs do not match the run and policy.")
    output = run.result.get("output_fingerprint")
    if (
        not isinstance(output, dict)
        or output.get("schema_version") != "sclucid_policy_output_v1"
        or output.get("stage") != stage
        or any(field not in output for field in _OUTPUT_CORE_FIELDS)
    ):
        raise EvidenceBundleError("RunEvidence has no valid stage-specific output fingerprint.")

    card.policy = policy
    run.policy = policy
    run.decision_card = card
    return card, policy, run


def _validate_upstream_lineage(
    run: RunEvidence,
    *,
    upstream_stage: str,
    upstream_run: RunEvidence,
) -> None:
    """Require the declared QC output to be the actual Preprocess input."""
    declared = run.result.get("upstream_evidence", {})
    if run.stage != "preprocess" or upstream_stage != "qc" or not isinstance(declared, dict):
        raise EvidenceBundleError("Unsupported upstream evidence lineage.")
    declared_qc = declared.get("qc")
    if _json_value(declared_qc) != _json_value(upstream_run.result):
        raise EvidenceBundleError("QC upstream lineage does not match the Preprocess apply input.")
    qc_output = upstream_run.result.get("output_fingerprint", {})
    pp_input = run.policy.input_fingerprint
    if any(qc_output.get(field) != pp_input.get(field) for field in _OUTPUT_CORE_FIELDS):
        raise EvidenceBundleError(
            "QC output fingerprint does not match the Preprocess policy input fingerprint."
        )


def _load_bundle(
    bundle_dir: Path,
    *,
    require_complete: bool = True,
) -> tuple[dict[str, Any], DecisionCard, QCPolicy | PreprocessPolicy, RunEvidence]:
    bundle_dir = bundle_dir.resolve()
    manifest_path = bundle_dir / "manifest.json"
    complete_path = bundle_dir / "_COMPLETE.json"
    if require_complete and not complete_path.is_file():
        raise EvidenceBundleError(f"Evidence bundle is not marked COMPLETE: {bundle_dir}.")
    manifest = _read_json(manifest_path)
    if (
        manifest.get("schema_name") != BUNDLE_SCHEMA_NAME
        or manifest.get("schema_version") != BUNDLE_SCHEMA_VERSION
    ):
        raise EvidenceBundleError("Unsupported evidence bundle schema or version.")
    manifest_hash = _sha256(manifest_path)
    if require_complete:
        complete = _read_json(complete_path)
        if complete.get("schema_version") != BUNDLE_COMPLETION_SCHEMA_VERSION:
            raise EvidenceBundleError("Unsupported bundle completion-record schema.")
        if complete.get("manifest_sha256") != manifest_hash:
            raise EvidenceBundleError("Bundle completion record has a manifest hash mismatch.")

    files = manifest.get("files")
    if not isinstance(files, dict) or set(files) != set(_BUNDLE_FILES):
        raise EvidenceBundleError("Bundle manifest does not declare the three required evidence files.")
    payloads: dict[str, dict[str, Any]] = {}
    for name in _BUNDLE_FILES:
        record = files[name]
        if not isinstance(record, dict) or record.get("path") != f"{name}.json":
            raise EvidenceBundleError(f"Invalid manifest path for {name}.")
        path = bundle_dir / record["path"]
        if not path.is_file() or _sha256(path) != record.get("sha256"):
            raise EvidenceBundleError(f"Evidence file hash mismatch: {path}.")
        payloads[name] = _read_json(path)

    stage = manifest.get("stage")
    card, policy, run = _validate_payloads(
        payloads["decision_card"],
        payloads["policy"],
        payloads["run_evidence"],
        stage=str(stage),
    )
    expected_ids = {
        "run_id": run.run_id,
        "policy_id": policy.policy_id,
        "evidence_id": run.evidence_id,
    }
    for key, expected in expected_ids.items():
        if manifest.get(key) != expected:
            raise EvidenceBundleError(f"Manifest {key} does not match the evidence payload.")

    upstream = manifest.get("upstream", {})
    if not isinstance(upstream, dict):
        raise EvidenceBundleError("Bundle upstream evidence must be a mapping.")
    for upstream_stage, reference in upstream.items():
        if not isinstance(reference, dict) or not reference.get("bundle"):
            raise EvidenceBundleError("Invalid upstream evidence reference.")
        upstream_dir = (bundle_dir / reference["bundle"]).resolve()
        upstream_report, _, upstream_policy, upstream_run = _load_bundle(upstream_dir)
        if (
            upstream_stage != upstream_report["stage"]
            or reference.get("manifest_sha256") != upstream_report["manifest_sha256"]
            or reference.get("run_id") != upstream_run.run_id
            or reference.get("policy_id") != upstream_policy.policy_id
        ):
            raise EvidenceBundleError(f"Upstream evidence binding mismatch: {upstream_stage}.")
        _validate_upstream_lineage(
            run, upstream_stage=upstream_stage, upstream_run=upstream_run
        )

    declared_upstream = run.result.get("upstream_evidence", {})
    if not isinstance(declared_upstream, dict) or set(declared_upstream) != set(upstream):
        raise EvidenceBundleError("Declared and exported upstream evidence stages do not match.")

    report = {
        "status": "COMPLETE",
        "schema_name": BUNDLE_SCHEMA_NAME,
        "schema_version": BUNDLE_SCHEMA_VERSION,
        "bundle_dir": str(bundle_dir),
        "manifest_sha256": manifest_hash,
        "stage": stage,
        **expected_ids,
        "files": files,
        "upstream": upstream,
        "source": manifest.get("source", {}),
        "output_fingerprint": run.result["output_fingerprint"],
        "run_result_content_sha256": _content_sha256(run.result),
        "run_evidence_content_sha256": _content_sha256(run),
        "decision_card_content_sha256": _content_sha256(card),
        "policy_content_sha256": _content_sha256(policy),
    }
    return report, card, policy, run


def export_run_evidence_bundle(
    evidence: RunEvidence,
    bundle_dir: str | Path,
    *,
    card: DecisionCard | None = None,
    upstream: Mapping[str, Mapping[str, Any]] | None = None,
) -> dict[str, Any]:
    """Export and verify a complete card/policy/RunEvidence sidecar bundle."""
    if not isinstance(evidence, RunEvidence):
        raise TypeError("evidence must be a RunEvidence instance.")
    card = card or evidence.decision_card
    if not isinstance(card, DecisionCard):
        raise TypeError("A DecisionCard is required for complete evidence export.")
    policy = evidence.policy
    expected_policy = _policy_type(evidence.stage)
    if not isinstance(policy, expected_policy):
        raise TypeError(f"{evidence.stage} evidence requires a {expected_policy.__name__}.")
    bundle_dir = Path(bundle_dir).resolve()

    upstream_manifest: dict[str, dict[str, Any]] = {}
    declared_upstream = evidence.result.get("upstream_evidence", {})
    if not isinstance(declared_upstream, Mapping) or set(declared_upstream) != set(upstream or {}):
        raise EvidenceBundleError(
            "Preprocess export must supply exactly the upstream evidence recorded at apply."
        )
    for stage, reference in (upstream or {}).items():
        if evidence.stage != "preprocess" or stage != "qc":
            raise EvidenceBundleError("Only Preprocess evidence may declare QC upstream evidence.")
        if not isinstance(reference, Mapping) or not reference.get("bundle_dir"):
            raise EvidenceBundleError("QC upstream evidence must come from a verified bundle export.")
        upstream_dir = Path(str(reference["bundle_dir"])).resolve()
        upstream_report, _, upstream_policy, upstream_run = _load_bundle(upstream_dir)
        if upstream_report["stage"] != stage:
            raise EvidenceBundleError("Upstream evidence stage mismatch.")
        _validate_upstream_lineage(
            evidence, upstream_stage=stage, upstream_run=upstream_run
        )
        upstream_manifest[stage] = {
            "stage": stage,
            "bundle": os.path.relpath(upstream_dir, bundle_dir),
            "manifest_sha256": upstream_report["manifest_sha256"],
            "run_id": upstream_run.run_id,
            "policy_id": upstream_policy.policy_id,
        }

    # Serialize before creating the run directory so unsupported values cannot
    # be mistaken for a partially valid export.
    payloads = {
        "decision_card": _json_value(card, path="decision_card"),
        "policy": _json_value(policy, path="policy"),
        "run_evidence": _json_value(evidence, path="run_evidence"),
    }
    _validate_payloads(
        payloads["decision_card"],
        payloads["policy"],
        payloads["run_evidence"],
        stage=evidence.stage,
    )
    bundle_dir.mkdir(parents=True, exist_ok=False)
    files: dict[str, dict[str, str]] = {}
    for name, payload in payloads.items():
        path = bundle_dir / f"{name}.json"
        _write_json(path, payload)
        files[name] = {"path": path.name, "sha256": _sha256(path)}
    try:
        package_version = importlib.metadata.version("scLucid")
    except importlib.metadata.PackageNotFoundError:
        package_version = "unknown"
    manifest = {
        "schema_name": BUNDLE_SCHEMA_NAME,
        "schema_version": BUNDLE_SCHEMA_VERSION,
        "stage": evidence.stage,
        "run_id": evidence.run_id,
        "policy_id": policy.policy_id,
        "evidence_id": evidence.evidence_id,
        "policy_schema_version": policy.schema_version,
        "run_evidence_schema_version": evidence.schema_version,
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "source": {
            "package": "scLucid",
            "package_version": package_version,
            "python_version": platform.python_version(),
        },
        "files": files,
        "upstream": upstream_manifest,
    }
    manifest_path = bundle_dir / "manifest.json"
    _write_json(manifest_path, manifest)
    _load_bundle(bundle_dir, require_complete=False)
    _write_json(
        bundle_dir / "_COMPLETE.json",
        {
            "schema_version": BUNDLE_COMPLETION_SCHEMA_VERSION,
            "manifest_sha256": _sha256(manifest_path),
        },
    )
    report, _, _, _ = _load_bundle(bundle_dir)
    return report


def verify_run_evidence_bundle(bundle_dir: str | Path) -> dict[str, Any]:
    """Verify schema, hashes, concrete policy type, IDs, stage, and upstream links."""
    report, _, _, _ = _load_bundle(Path(bundle_dir))
    return report


def load_run_evidence_bundle(bundle_dir: str | Path) -> RunEvidence:
    """Load a verified bundle with a concrete policy and linked DecisionCard."""
    _, _, _, run = _load_bundle(Path(bundle_dir))
    return run


def _link_for_h5ad(export: Mapping[str, Any], h5ad_path: Path) -> dict[str, Any]:
    return {
        "schema_version": H5AD_LINK_SCHEMA_VERSION,
        "path": os.path.relpath(Path(str(export["bundle_dir"])), h5ad_path.parent),
        "manifest_sha256": export["manifest_sha256"],
        "stage": export["stage"],
        "run_id": export["run_id"],
        "policy_id": export["policy_id"],
    }


def save_run_evidence_h5ad(
    evidence: RunEvidence,
    h5ad_path: str | Path,
    *,
    card: DecisionCard | None = None,
    bundle_dir: str | Path | None = None,
    upstream: Mapping[str, Mapping[str, Any]] | None = None,
) -> dict[str, Any]:
    """Export sidecars, write/read H5AD, then bind both in a completion record."""
    if not isinstance(evidence.adata, AnnData):
        raise TypeError("Saving H5AD evidence requires RunEvidence.adata.")
    h5ad_path = Path(h5ad_path).resolve()
    if h5ad_path.exists():
        raise FileExistsError(f"Refusing to overwrite H5AD evidence: {h5ad_path}")
    bundle_dir = Path(bundle_dir) if bundle_dir else h5ad_path.parent / f"{evidence.stage}_evidence"
    expected_output = evidence.result.get("output_fingerprint")
    observed_output = _policy_output_fingerprint(evidence.adata, stage=evidence.stage)
    if _json_value(expected_output) != _json_value(observed_output):
        raise EvidenceBundleError(
            "AnnData output fingerprint does not match the apply run; refusing to save it as that run."
        )
    export = export_run_evidence_bundle(evidence, bundle_dir, card=card, upstream=upstream)
    h5ad_path.parent.mkdir(parents=True, exist_ok=True)
    link = _link_for_h5ad(export, h5ad_path)
    namespace = evidence.adata.uns.setdefault("sclucid", {}).setdefault(evidence.stage, {})
    namespace["policy_run_evidence"] = sanitize_for_hdf5(_json_value(evidence.result))
    namespace["evidence_bundle"] = sanitize_for_hdf5(link)
    upstream_links: dict[str, dict[str, Any]] = {}
    for stage, reference in export["upstream"].items():
        upstream_dir = (Path(export["bundle_dir"]) / reference["bundle"]).resolve()
        upstream_export = {
            "bundle_dir": str(upstream_dir),
            "manifest_sha256": reference["manifest_sha256"],
            "stage": stage,
            "run_id": reference["run_id"],
            "policy_id": reference["policy_id"],
        }
        upstream_links[stage] = _link_for_h5ad(upstream_export, h5ad_path)
    if upstream_links:
        namespace["upstream_evidence"] = sanitize_for_hdf5(upstream_links)

    evidence.adata.write_h5ad(h5ad_path)
    roundtrip = read_h5ad(h5ad_path)
    stored_link = roundtrip.uns.get("sclucid", {}).get(evidence.stage, {}).get("evidence_bundle")
    if stored_link != sanitize_for_hdf5(link):
        raise EvidenceBundleError("H5AD readback did not preserve the evidence bundle link.")
    if _json_value(_policy_output_fingerprint(roundtrip, stage=evidence.stage)) != _json_value(
        expected_output
    ):
        raise EvidenceBundleError("H5AD readback output fingerprint does not match the apply run.")
    h5ad_hash = _sha256(h5ad_path)
    record = {
        "schema_version": H5AD_DELIVERY_SCHEMA_VERSION,
        "status": "COMPLETE",
        "stage": evidence.stage,
        "run_id": evidence.run_id,
        "policy_id": evidence.policy.policy_id,
        "h5ad": h5ad_path.name,
        "h5ad_sha256": h5ad_hash,
        "evidence_bundle": link,
        "upstream": upstream_links,
    }
    completion_record = h5ad_path.with_suffix(h5ad_path.suffix + ".evidence.json")
    _write_json(completion_record, record)
    return {
        **record,
        "h5ad_path": str(h5ad_path),
        "completion_record": str(completion_record),
        "bundle": export,
    }


def verify_h5ad_run_evidence(
    h5ad_path: str | Path,
    *,
    stage: str | None = None,
) -> dict[str, Any]:
    """Return COMPLETE/INCOMPLETE without preventing ordinary matrix inspection."""
    h5ad_path = Path(h5ad_path).resolve()
    issues: list[str] = []
    try:
        adata = read_h5ad(h5ad_path)
    except (OSError, ValueError) as exc:
        return {"status": "INCOMPLETE", "issues": [f"UNREADABLE_H5AD: {exc}"], "upstream": {}}
    record_path = h5ad_path.with_suffix(h5ad_path.suffix + ".evidence.json")
    namespace = adata.uns.get("sclucid", {})
    if not record_path.is_file():
        legacy = any(
            isinstance(namespace.get(module), dict)
            and "policy_run_evidence" in namespace[module]
            and "evidence_bundle" not in namespace[module]
            for module in ("qc", "preprocess")
        )
        return {
            "status": "LEGACY_SUMMARY" if legacy else "INCOMPLETE",
            "issues": ["MISSING_DELIVERY_RECORD"],
            "upstream": {},
        }
    try:
        record = _read_json(record_path)
        if record.get("schema_version") != H5AD_DELIVERY_SCHEMA_VERSION:
            raise EvidenceBundleError("Unsupported H5AD delivery-record schema.")
        if record.get("h5ad") != h5ad_path.name or record.get("h5ad_sha256") != _sha256(h5ad_path):
            raise EvidenceBundleError("H5AD delivery-record hash mismatch.")
        primary_stage = record.get("stage")
        selected_stage = stage or primary_stage
        if selected_stage == primary_stage:
            link = record.get("evidence_bundle")
            stored_link = namespace.get(selected_stage, {}).get("evidence_bundle")
        elif selected_stage in record.get("upstream", {}):
            link = record["upstream"][selected_stage]
            stored_link = namespace.get(primary_stage, {}).get("upstream_evidence", {}).get(
                selected_stage
            )
        else:
            raise EvidenceBundleError("Requested stage has no primary or upstream evidence link.")
        if stored_link != sanitize_for_hdf5(link):
            raise EvidenceBundleError("H5AD and delivery record contain different evidence links.")
        if link.get("schema_version") != H5AD_LINK_SCHEMA_VERSION:
            raise EvidenceBundleError("Unsupported H5AD evidence-link schema.")
        bundle_dir = (h5ad_path.parent / link["path"]).resolve()
        bundle_report, _, policy, run = _load_bundle(bundle_dir)
        if (
            bundle_report["manifest_sha256"] != link.get("manifest_sha256")
            or run.run_id != link.get("run_id")
            or policy.policy_id != link.get("policy_id")
            or run.stage != selected_stage
        ):
            raise EvidenceBundleError("H5AD, sidecar, and delivery-record IDs do not match.")
        compact = namespace.get(selected_stage, {}).get("policy_run_evidence", {})
        if compact.get("run_id") != run.run_id or compact.get("policy_id") != policy.policy_id:
            raise EvidenceBundleError("Compact H5AD evidence does not match the sidecar run.")
        if compact.get("output_fingerprint") != run.result["output_fingerprint"]:
            raise EvidenceBundleError("Compact H5AD output fingerprint does not match the sidecar run.")
        if selected_stage == primary_stage and _json_value(
            _policy_output_fingerprint(adata, stage=selected_stage)
        ) != _json_value(run.result["output_fingerprint"]):
            raise EvidenceBundleError("Saved H5AD output fingerprint does not match the apply run.")

        upstream_reports: dict[str, dict[str, Any]] = {}
        upstream_records = record.get("upstream", {}) if selected_stage == primary_stage else {}
        for upstream_stage, upstream_link in upstream_records.items():
            stored_upstream = namespace.get(selected_stage, {}).get("upstream_evidence", {})
            if stored_upstream.get(upstream_stage) != sanitize_for_hdf5(upstream_link):
                raise EvidenceBundleError(f"Upstream H5AD link mismatch: {upstream_stage}.")
            upstream_dir = (h5ad_path.parent / upstream_link["path"]).resolve()
            upstream_report, _, upstream_policy, upstream_run = _load_bundle(upstream_dir)
            if (
                upstream_report["manifest_sha256"] != upstream_link.get("manifest_sha256")
                or upstream_run.run_id != upstream_link.get("run_id")
                or upstream_policy.policy_id != upstream_link.get("policy_id")
                or upstream_run.stage != upstream_stage
            ):
                raise EvidenceBundleError(f"Upstream sidecar mismatch: {upstream_stage}.")
            upstream_compact = namespace.get(upstream_stage, {}).get("policy_run_evidence")
            if _content_sha256(sanitize_for_hdf5(upstream_compact)) != upstream_report[
                "run_result_content_sha256"
            ]:
                raise EvidenceBundleError(
                    f"Current H5AD {upstream_stage} compact evidence does not match its sidecar."
                )
            upstream_reports[upstream_stage] = upstream_report
        return {
            "status": "COMPLETE",
            "issues": [],
            "stage": selected_stage,
            "primary_stage": primary_stage,
            "run_id": run.run_id,
            "policy_id": policy.policy_id,
            "manifest_sha256": bundle_report["manifest_sha256"],
            "h5ad_sha256": record["h5ad_sha256"],
            "output_fingerprint": run.result["output_fingerprint"],
            "run_result_content_sha256": bundle_report["run_result_content_sha256"],
            "run_evidence_content_sha256": bundle_report["run_evidence_content_sha256"],
            "decision_card_content_sha256": bundle_report["decision_card_content_sha256"],
            "policy_content_sha256": bundle_report["policy_content_sha256"],
            "upstream": upstream_reports,
        }
    except (EvidenceBundleError, KeyError, TypeError, ValueError, OSError) as exc:
        issues.append(str(exc))
        return {"status": "INCOMPLETE", "issues": issues, "upstream": {}}


__all__ = [
    "BUNDLE_SCHEMA_NAME",
    "BUNDLE_SCHEMA_VERSION",
    "H5AD_DELIVERY_SCHEMA_VERSION",
    "H5AD_LINK_SCHEMA_VERSION",
    "EvidenceBundleError",
    "export_run_evidence_bundle",
    "load_run_evidence_bundle",
    "save_run_evidence_h5ad",
    "verify_h5ad_run_evidence",
    "verify_run_evidence_bundle",
]
