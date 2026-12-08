"""Evidence feedback and explicit research revisions, with no automatic approval."""

from __future__ import annotations

import json
import re
from copy import deepcopy
from pathlib import Path

from .store import IntegrityError, directory_record, file_record


def _read_sealed_run(store_root, run_id):
    """Read a sealed run; refuse missing, edited or path-escaping history."""
    if not isinstance(run_id, str) or re.fullmatch(r"[A-Za-z0-9_-]+", run_id) is None:
        raise ValueError("Invalid run ID")
    root = Path(store_root).resolve()
    directory = root / "runs" / run_id
    if directory.resolve() != directory or any(
        (directory / n).is_symlink() for n in ["run.json", "receipt.json", "report.md"]
    ):
        raise IntegrityError("Run history cannot follow symlinks")
    try:
        receipt = json.loads((directory / "receipt.json").read_text())
        if receipt["run"] != file_record(directory / "run.json"):
            raise IntegrityError("Run record changed after sealing")
        if receipt["report"] != file_record(directory / "report.md"):
            raise IntegrityError("Run report changed after sealing")
        record = json.loads((directory / "run.json").read_text())
        if record["run_id"] != run_id or record["execution_status"] not in {"COMPLETED", "FAILED"}:
            raise IntegrityError("Run is not sealed or has a changed identity")
        for task_id, task in record.get("tasks", {}).items():
            diagnostic = task.get("diagnostics")
            if diagnostic is None:
                continue
            target = directory / "diagnostics" / task_id
            if (
                not isinstance(task_id, str)
                or re.fullmatch(r"[A-Za-z][A-Za-z0-9_-]*", task_id) is None
                or diagnostic["path"] != str(target.relative_to(root))
                or target.resolve() != target
                or directory_record(target)
                != {key: diagnostic[key] for key in ("sha256", "bytes", "files")}
            ):
                raise IntegrityError("Failed task diagnostics changed after sealing")
        return record
    except (OSError, KeyError, TypeError, json.JSONDecodeError) as exc:
        raise IntegrityError(f"Cannot verify research run: {run_id}") from exc


def read_research_run(store_root, run_id):
    """Read sealed history and verify its revision ancestry; no external input I/O."""
    result = _read_sealed_run(store_root, run_id)
    current, seen = result, {run_id}
    while current.get("parent_run"):
        parent = current["parent_run"]
        if parent["run_id"] in seen:
            raise IntegrityError("Cycle in research revision history")
        seen.add(parent["run_id"])
        current = _read_sealed_run(store_root, parent["run_id"])
        path = Path(store_root) / "runs" / parent["run_id"] / "run.json"
        if file_record(path)["sha256"] != parent["sha256"]:
            raise IntegrityError("Research parent record changed")
    return result


def read_task_output(store_root, run_id, task_id, output):
    """Read a verified output with exact floats and saved table provenance."""
    from .artifact_types import DIRECTORY_KINDS
    from .store import ArtifactStore
    from .workflow import _load, _verify_node

    record = read_research_run(store_root, run_id)
    node = record["nodes"][task_id]
    binding = record["tasks"][task_id]["outputs"][output]
    if not isinstance(node["key"], str) or re.fullmatch(r"[0-9a-f]{64}", node["key"]) is None:
        raise IntegrityError("Invalid task object key")
    store = ArtifactStore(store_root)
    path = store.root / "objects" / node["key"]
    if str(path.relative_to(store.root)) != node["path"]:
        raise IntegrityError("Invalid task object path")
    _verify_node(store, node)
    metadata = json.loads((path / "task.json").read_text())
    item = metadata["outputs"][output]
    expected_path = str((path / item["file"]).relative_to(store.root))
    if (
        binding["path"] != expected_path
        or binding["kind"] != item["kind"]
        or (
            directory_record(store.root / binding["path"])
            if binding["kind"] in DIRECTORY_KINDS
            else file_record(store.root / binding["path"])
        )["sha256"]
        != binding["sha256"]
    ):
        raise IntegrityError("Task output binding changed")
    result = _load(store.root / binding["path"], binding["kind"])
    if binding["kind"] in {"table", "cell_annotations"}:
        result.attrs.update(metadata["table_attributes"].get(output, {}))
    return result


def build_research_feedback(record):
    """Link task coverage/estimability to R without interpreting p-values as truth."""
    research = record["specification"]["research"]
    evidence, actions = [], []
    for task_id, task in record["tasks"].items():
        evidence.append(
            {
                "task_id": task_id,
                "question_ids": task["question_ids"],
                "status": task["status"],
                "outputs": task.get("outputs", {}),
                "summary": task.get("summary", {}),
                "limitations": task["limitations"],
            }
        )
        if task["status"] != "COMPLETED":
            actions.append(
                {
                    "task_id": task_id,
                    "reason": task["status"],
                    "action": "Resolve the recorded failure/dependency before interpreting this task.",
                }
            )
        for name, summary in task.get("summary", {}).items():
            counts = summary.get("status_counts", {})
            incomplete = {
                k: n
                for k, n in counts.items()
                if k
                not in {
                    "ok",
                    "measured",
                    "READY",
                    "eligible",
                    "projected",
                    "not_selected",
                    "selected",
                    "accepted",
                    "malignant",
                    "non_malignant",
                }
                and n
            }
            if (
                summary.get("rows") == 0
                or incomplete
                or summary.get("ineligible_rows", 0)
                or summary.get("excluded_rows", 0)
                or summary.get("noninferential_rows", 0)
                or summary.get("partial_gene_coverage_rows", 0)
                or summary.get("partial_spectrum_coverage_rows", 0)
                or summary.get("source_design_status", "READY") != "READY"
            ):
                identity = bool(set(task["question_ids"]) & {"Q01", "Q02"})
                selection = "source_design_status" in summary
                actions.append(
                    {
                        "task_id": task_id,
                        "output": name,
                        "reason": (
                            "identity_review"
                            if identity
                            else (
                                "selection_or_source_estimability"
                                if selection
                                else "coverage_or_estimability"
                            )
                        ),
                        "details": summary,
                        "action": (
                            "Review uncertain identity/malignancy and evidence notes; retain unresolved labels until an explicit review revision."
                            if identity
                            else (
                                "Review source estimability and the declared gene-selection rules; retain empty results and do not relax thresholds merely to produce enrichment."
                                if selection
                                else "Review missingness, units and coverage; retain non-estimable rows and original estimates."
                            )
                        ),
                    }
                )
    return {
        "question": research["question"],
        "entry": research["entry"],
        "research_status": "REVIEW_REQUIRED",
        "scientific_validation": "NOT_EVALUATED",
        "evidence": evidence,
        "actions": actions,
        "alternatives": research["alternatives"],
        "unanswered": research["unanswered"],
        "next_step": "Review evidence and alternatives; use revise_research with an explicit rationale if the question, inputs or tasks change.",
    }


def revise_research(store_root, run_id, specification, *, rationale, decisions):
    """Return a new declaration bound to immutable prior feedback; perform no run.

    Revised task selections and parameters are supplied by the researcher. They
    pass normal eligibility again. No output overwrites or automatic retries.
    """
    if not isinstance(rationale, str) or not rationale.strip():
        raise ValueError("Declare the revision rationale")
    if (
        not isinstance(decisions, list)
        or not decisions
        or any(not isinstance(v, str) or not v.strip() for v in decisions)
    ):
        raise ValueError("Record nonempty review decisions")
    prior = read_research_run(store_root, run_id)
    if prior["schema_version"] != "research-v0.2":
        raise ValueError("Explicit migration is required before revising legacy research runs")
    result = deepcopy(specification)
    result["revision"] = {
        "parent_run_id": run_id,
        "parent_sha256": file_record(Path(store_root) / "runs" / run_id / "run.json")["sha256"],
        "rationale": rationale,
        "decisions": list(decisions),
    }
    return result
