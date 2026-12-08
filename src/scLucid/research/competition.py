"""Frozen numeric method comparisons over independent research workflows.

The driver preserves complete candidate ledgers in the shared local store. It
never fits an evaluator or chooses a winner. Source declarations and absence of
known leakage are not independently verified biological validity.
"""

from __future__ import annotations

import hashlib
import json
import re
import time
import uuid
from datetime import datetime, timezone
from pathlib import Path

from ..utils._table_io import read_table
from .adapters import ADAPTERS
from .catalog import get_catalog
from .feedback import read_research_run, read_task_output
from .inputs import InputRegistry, _stable_file_record
from .runner import _implementation, plan_research, run_research
from .store import (
    IntegrityError,
    _directory_record,
    digest,
    directory_record,
    file_record,
    write_json,
)

SCHEMA = "method-competition-v0.1"
_ID = re.compile(r"[A-Za-z][A-Za-z0-9_-]*")
_RUN_ID = re.compile(r"[A-Za-z0-9_-]+")
_HASH = re.compile(r"[0-9a-f]{64}")
_METHOD_FIELDS = {
    "method_id",
    "implementation_provenance",
    "adoption_evidence",
    "maintenance_evidence",
    "representation_id",
    "supervision_id",
    "quantity_id",
    "scale_id",
    "value_unit",
    "known_training_unit_ids",
}
_OUTPUT_FIELDS = {
    "task",
    "values_port",
    "identities_port",
    "observation_key",
    "sample_key",
    "unit_key",
    "value_key",
    "eligibility",
    "components",
    "single_component_id",
}


def _text(value):
    return isinstance(value, str) and bool(value.strip())


def _fields(value, expected, name):
    if not isinstance(value, dict) or set(value) != set(expected):
        raise ValueError(f"{name} must declare exactly {sorted(expected)}")


def _strict_json(value):
    def visit(item):
        if isinstance(item, dict):
            if any(not isinstance(key, str) for key in item):
                raise ValueError("JSON object keys must be strings")
            for nested in item.values():
                visit(nested)
        elif isinstance(item, list):
            for nested in item:
                visit(nested)
        elif type(item) not in {str, int, float, bool, type(None)}:
            raise ValueError("Declarations must contain only JSON objects, arrays and scalars")

    visit(value)
    return json.loads(json.dumps(value, allow_nan=False))


def _texts(values, name, *, allow_empty=False):
    if (
        not isinstance(values, list)
        or (not values and not allow_empty)
        or any(not _text(value) for value in values)
        or len(values) != len(set(values))
    ):
        raise ValueError(f"{name} must be a unique list of nonempty strings")


def _validate_outputs(candidate):
    outputs, workflow = candidate["outputs"], candidate["workflow"]
    _fields(outputs, _OUTPUT_FIELDS, "outputs")
    for name in _OUTPUT_FIELDS - {"components", "eligibility", "single_component_id"}:
        if not _text(outputs[name]):
            raise ValueError(f"outputs.{name} must be a nonempty string")
    if not isinstance(workflow, dict) or not isinstance(workflow.get("tasks"), list):
        raise ValueError("Output bindings require a declared research task")
    tasks = [
        task
        for task in workflow["tasks"]
        if isinstance(task, dict) and task.get("id") == outputs["task"]
    ]
    if (
        len(tasks) != 1
        or not isinstance(tasks[0].get("adapter"), str)
        or tasks[0]["adapter"] not in ADAPTERS
    ):
        raise ValueError("Output bindings require exactly one known task/adapter")
    adapter = ADAPTERS[tasks[0]["adapter"]]
    ports = [outputs["values_port"], outputs["identities_port"]]
    components = outputs["components"]
    if components is None:
        if not _text(outputs["single_component_id"]):
            raise ValueError("Declare single_component_id when components is null")
    else:
        _fields(components, {"column", "inventory_port", "inventory_column"}, "components")
        if outputs["single_component_id"] is not None or not all(
            _text(value) for value in components.values()
        ):
            raise ValueError(
                "Component inventory requires explicit columns/port and null single_component_id"
            )
        ports.append(components["inventory_port"])
    if any(adapter.outputs.get(port) != "table" for port in ports):
        raise ValueError("All output ports must be actual table ports from the same declared task")
    eligibility = outputs["eligibility"]
    if eligibility is not None:
        _fields(eligibility, {"column", "allowed_values"}, "eligibility")
        values = eligibility["allowed_values"]
        if (
            not _text(eligibility["column"])
            or not isinstance(values, list)
            or not values
            or any(type(value) not in {str, int, float, bool} for value in values)
        ):
            raise ValueError("Eligibility needs a column and nonnull JSON scalar allowed_values")
        # Match evaluation's scalar semantics: 1 and 1.0 (including signed
        # zero) are one numeric state, while booleans and text stay distinct.
        kinds = {bool: "boolean", str: "text", int: "number", float: "number"}
        typed = [(kinds[type(value)], value) for value in values]
        if len(typed) != len(set(typed)):
            raise ValueError(
                "Eligibility allowed_values must be distinct boolean/text/number states"
            )


def _validate_declaration(spec):
    from .competition_metrics import _validate_parameters

    _fields(
        spec, {"schema_version", "question", "reference", "candidates", "evaluation"}, "competition"
    )
    if spec["schema_version"] != SCHEMA:
        raise ValueError(f"Requires {SCHEMA}")
    question = spec["question"]
    _fields(
        question,
        {"research_entry", "question", "estimand", "population", "data_role", "limitations"},
        "question",
    )
    if any(not _text(question[name]) for name in set(question) - {"limitations"}):
        raise ValueError("Question fields must be nonempty text")
    if question["research_entry"] not in get_catalog()["research_entries"]:
        raise ValueError("Unknown research entry")
    if question["data_role"] not in {
        "engineering_simulation",
        "development",
        "declared_independent_evaluation",
    }:
        raise ValueError("Unknown evaluation data role")
    _texts(question["limitations"], "limitations")
    _fields(spec["reference"], {"path", "provenance", "contract"}, "reference")
    if (
        not _text(spec["reference"]["path"])
        or not Path(spec["reference"]["path"]).is_absolute()
        or not _text(spec["reference"]["provenance"])
    ):
        raise ValueError("Reference requires an absolute table path and provenance")
    _fields(spec["evaluation"], {"metrics", "mode", "comparability"}, "evaluation")
    _validate_parameters(
        reference_contract=spec["reference"]["contract"],
        metric_specs=spec["evaluation"]["metrics"],
        comparison_design={key: spec["evaluation"][key] for key in ("mode", "comparability")},
    )
    candidates = spec["candidates"]
    if not isinstance(candidates, list) or len(candidates) < 2:
        raise ValueError("Declare at least two candidates, including a baseline")
    identities = set()
    for candidate in candidates:
        _fields(
            candidate,
            {"id", "role", "applicability", "reason", "workflow", "outputs", "method"},
            "candidate",
        )
        cid = candidate["id"]
        if not isinstance(cid, str) or _ID.fullmatch(cid) is None or cid in identities:
            raise ValueError("Candidate IDs must be unique simple names")
        identities.add(cid)
        if (
            candidate["role"] not in {"baseline", "challenger"}
            or candidate["applicability"] not in {"eligible", "not_applicable"}
            or not _text(candidate["reason"])
        ):
            raise ValueError("Declare candidate role, applicability and reason")
        method = candidate["method"]
        _fields(method, _METHOD_FIELDS, "method")
        if any(not _text(method[key]) for key in _METHOD_FIELDS - {"known_training_unit_ids"}):
            raise ValueError("Method provenance and semantic fields must be nonempty text")
        _texts(method["known_training_unit_ids"], "known_training_unit_ids", allow_empty=True)
        if candidate["applicability"] == "not_applicable":
            if candidate["workflow"] is not None or candidate["outputs"] is not None:
                raise ValueError("Not-applicable candidates must have null workflow and outputs")
        else:
            _validate_outputs(candidate)
            if candidate["workflow"].get("schema_version") != "research-v0.2":
                raise ValueError("Candidate workflows must use research-v0.2")
    if not any(candidate["role"] == "baseline" for candidate in candidates):
        raise ValueError("At least one candidate must be declared as baseline")
    if spec["evaluation"]["comparability"] == "matched":
        for key in ("representation_id", "supervision_id"):
            if len({candidate["method"][key] for candidate in candidates}) != 1:
                raise ValueError(
                    "Matched comparisons require the same representation and supervision declarations"
                )
    if any(metric["name"] in {"mae", "rmse"} for metric in spec["evaluation"]["metrics"]):
        for candidate in candidates:
            if any(
                candidate["method"][key] != spec["reference"]["contract"][key]
                for key in ("quantity_id", "scale_id", "value_unit")
            ):
                raise ValueError("Error metrics require reference-matched quantity, scale and unit")


def _ancestry(source, store_root):
    pending = list(source.get("parents", {}).values())
    if source.get("reference_key"):
        pending.append(source["reference_key"])
    records = {}
    while pending:
        key = pending.pop()
        if key in records:
            continue
        record = InputRegistry(store_root).resolve(key)
        records[key] = record
        pending.extend(record["parents"].values())
    return records


def _source_hashes(source):
    return {source["sha256"], *(entry["sha256"] for entry in source.get("files", {}).values())}


def plan_method_competition(specification, store_root=None):
    """Validate a frozen comparison declaration without analysis or writes.

    Invalid shared schema/reference/output bindings block the declaration.
    Candidate workflow eligibility failures are retained individually and do
    not remove otherwise executable alternatives.
    """
    checks, candidates = [], {}
    plan = {
        "schema_version": SCHEMA,
        "eligible": False,
        "checks": checks,
        "candidates": candidates,
        "scientific_review": "DECLARED_NOT_INDEPENDENTLY_VERIFIED",
        "scientific_validation": "NOT_EVALUATED",
    }
    try:
        spec = _strict_json(specification)
        _validate_declaration(spec)
        checks.append({"subject": "declaration", "status": "PASS"})
        from .competition_metrics import _validate_reference

        path = Path(spec["reference"]["path"]).resolve(strict=True)
        source = _stable_file_record(path)
        reference = _validate_reference(
            read_table(path),
            reference_contract=spec["reference"]["contract"],
            comparison_design={key: spec["evaluation"][key] for key in ("mode", "comparability")},
        )
        if reference.empty:
            raise ValueError("Reference roster must not be empty")
        if _stable_file_record(path) != source:
            raise IntegrityError("Reference changed during planning")
        plan["reference"] = {"path": str(path), **source}
        checks.append({"subject": "reference", "status": "PASS"})
        independent = spec["question"]["data_role"] == "declared_independent_evaluation"
        for candidate in spec["candidates"]:
            cid = candidate["id"]
            if independent and set(candidate["method"]["known_training_unit_ids"]) & set(
                reference.unit_id
            ):
                raise ValueError(f"Known training/evaluation unit overlap for candidate {cid}")
            if candidate["applicability"] == "not_applicable":
                candidates[cid] = {
                    "status": "NOT_APPLICABLE",
                    "reason": candidate["reason"],
                    "plan": None,
                    "inputs": {},
                    "ancestors": {},
                }
                continue
            candidate_plan = plan_research(candidate["workflow"], store_root)
            inputs = candidate_plan.get("inputs", {})
            ancestors = {}
            for value in inputs.values():
                ancestors.update(_ancestry(value, store_root))
            if independent and any(
                source["sha256"] in _source_hashes(value)
                for value in [*inputs.values(), *ancestors.values()]
            ):
                raise ValueError(
                    f"Evaluation reference bytes occur in candidate {cid} input ancestry"
                )
            candidates[cid] = {
                "status": "ELIGIBLE" if candidate_plan["eligible"] else "BLOCKED",
                "reason": (
                    candidate["reason"]
                    if candidate_plan["eligible"]
                    else "Workflow eligibility blocked"
                ),
                "plan": candidate_plan,
                "inputs": inputs,
                "ancestors": ancestors,
            }
        plan["eligible"] = True
        checks.append(
            {
                "subject": "candidate_workflows",
                "status": "PASS",
                "detail": "Candidate-specific blocked states retained",
            }
        )
    except (ValueError, TypeError, KeyError, OSError) as exc:
        checks.append({"subject": "competition", "status": "BLOCKED", "detail": str(exc)})
    return plan


def _distributions(workflow):
    names = (
        {"scikit-learn"}
        if any(task["adapter"].startswith("program_") for task in workflow["tasks"])
        else set()
    )
    for task in workflow["tasks"]:
        names.update(ADAPTERS[task["adapter"]].distributions)
        if (
            task["adapter"] == "program_discovery"
            and task["parameters"]["config"]["method"] == "cnmf"
        ):
            names.add("cnmf")
    return names


def _candidate_environments(workflow):
    from .workflow import _external_environment

    return {
        task["id"]: _external_environment(ADAPTERS[task["adapter"]], task["parameters"])
        for task in workflow["tasks"]
        if ADAPTERS[task["adapter"]].environment_probe is not None
    }


def _check_run_environments(run, expected):
    actual = run.get("external_environments", {})
    if not set(actual).issubset(expected) or (
        run["execution_status"] == "COMPLETED" and set(actual) != set(expected)
    ):
        raise IntegrityError("Candidate run backend inventory differs from competition freeze")
    if any(digest(identity) != digest(expected[tid]) for tid, identity in actual.items()):
        raise IntegrityError("Candidate run backend identity differs from competition freeze")


def _recheck(record, store_root):
    frozen = record["frozen"]
    if _implementation() != frozen["implementation"]:
        raise IntegrityError("Implementation changed after competition freeze")
    for cid, identity in frozen["candidate_implementations"].items():
        workflow = next(
            candidate["workflow"]
            for candidate in record["specification"]["candidates"]
            if candidate["id"] == cid
        )
        if _implementation(_distributions(workflow)) != identity:
            raise IntegrityError(f"Candidate implementation changed after freeze: {cid}")
        if digest(_candidate_environments(workflow)) != digest(
            frozen["candidate_external_environments"][cid]
        ):
            raise IntegrityError(f"Candidate backend changed after freeze: {cid}")
    reference = frozen["reference"]
    if _stable_file_record(Path(reference["source_path"])) != {
        key: reference[key] for key in ("sha256", "bytes")
    }:
        raise IntegrityError("Reference changed after competition freeze")
    for sources in frozen["inputs"].values():
        for source in sources.values():
            actual = (
                directory_record(source["path"])
                if source.get("storage_type") == "directory"
                else _stable_file_record(Path(source["path"]))
            )
            if any(actual[key] != source[key] for key in actual):
                raise IntegrityError("Candidate input changed after competition freeze")
            _ancestry(source, store_root)


def _costs(run, elapsed):
    nodes = list(run.get("nodes", {}).values()) if run is not None else []
    reused = sum(node["reused"] for node in nodes)
    return {
        "elapsed_seconds": elapsed,
        "cache_mode": (
            "unknown"
            if not nodes
            else "reused" if reused == len(nodes) else "cold" if not reused else "mixed"
        ),
        "peak_rss": None,
    }


def _check_run_inputs(run, expected):
    actual = run["inputs"]
    # An initial environment-probe failure precedes input registration. Any
    # registered subset must still have exactly the frozen identities.
    if not set(actual).issubset(expected) or (
        run["execution_status"] == "COMPLETED" and set(actual) != set(expected)
    ):
        raise IntegrityError("Candidate run input inventory differs from competition freeze")
    for name, binding in actual.items():
        reference = binding["reference"]
        fields = {"path", "kind", "provenance", "parents", "sha256", "bytes"}
        if "files" in expected[name]:
            fields.add("files")
        if any(reference.get(field) != expected[name][field] for field in fields):
            raise IntegrityError("Candidate run inputs differ from competition freeze")


def _check_reference_history(store_root, frozen_inputs, frozen_ancestors, run_inputs):
    """Verify local input-reference objects and their complete frozen parent graph."""
    expected = dict(frozen_ancestors)
    pending = []
    for source in frozen_inputs.values():
        pending.extend(source.get("parents", {}).values())
        if source.get("reference_key"):
            pending.append(source["reference_key"])
    for binding in run_inputs.values():
        key, reference = binding["key"], binding["reference"]
        if key in expected and expected[key] != reference:
            raise IntegrityError("Run input reference differs from its frozen ancestor")
        expected[key] = reference
        pending.append(key)
    registry, seen = InputRegistry(store_root), set()
    while pending:
        key = pending.pop()
        if key in seen:
            continue
        if key not in expected:
            raise IntegrityError("Input reference parent is absent from competition freeze")
        reference = registry._read_reference(key)
        if reference != expected[key]:
            raise IntegrityError("Stored input reference differs from competition freeze")
        seen.add(key)
        pending.extend(reference["parents"].values())
    if seen != set(expected):
        raise IntegrityError("Frozen input ancestry differs from the bound parent graph")


def _seal(directory, record):
    lines = [
        "# Method competition",
        "",
        record["specification"]["question"]["question"],
        "",
        f"Execution: {record['execution_status']}.",
        "Scientific validation: NOT_EVALUATED. Selection: not_performed.",
        "",
    ]
    for cid, state in record["candidates"].items():
        lines.append(f"- {cid}: {state['status']} — {state['reason']}")
    if record.get("error"):
        lines += ["", f"Invalidation: {record['error']['message']}"]
    lines += [
        "",
        "Reference content and complete run bindings are frozen. Provenance and independence remain declarations.",
    ]
    (directory / "report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    write_json(directory / "competition.json", record)
    inventory = _directory_record(directory)
    write_json(
        directory / "receipt.json",
        {
            "schema_version": "method-competition-receipt-v1",
            "files": inventory["files"],
            "directories": inventory["directories"],
        },
    )


def run_method_candidates(specification, store_root):
    """Freeze inputs/reference, run each eligible workflow, and seal all outcomes.

    Ordinary candidate failures continue. Shared source/input/reference drift
    invalidates the competition and blocks remaining candidates. The shared
    store retains successful nodes and sealed research failures independently.
    """
    plan = plan_method_competition(specification, store_root)
    if not plan["eligible"]:
        raise ValueError(f"Eligibility blocked: {json.dumps(plan['checks'])}")
    spec = _strict_json(specification)
    root = Path(store_root).resolve()
    parent = root / "competitions"
    if parent.is_symlink() or parent.resolve() != parent:
        raise IntegrityError("Competition store may not follow symbolic links")
    common_implementation = _implementation()
    candidate_implementations = {}
    candidate_external_environments = {}
    states = {}
    for candidate in spec["candidates"]:
        cid = candidate["id"]
        planned = plan["candidates"][cid]
        state = {
            "status": "PENDING" if planned["status"] == "ELIGIBLE" else planned["status"],
            "reason": planned["reason"],
            "plan": planned["plan"],
            "run": None,
            "outputs": candidate["outputs"],
            "costs": _costs(None, None),
        }
        if state["status"] == "PENDING":
            try:
                implementation = _implementation(_distributions(candidate["workflow"]))
                environments = _candidate_environments(candidate["workflow"])
                candidate_implementations[cid] = implementation
                candidate_external_environments[cid] = environments
            except Exception as exc:
                state.update(
                    status="BLOCKED",
                    reason=f"Implementation unavailable: {type(exc).__name__}: {exc}",
                )
        states[cid] = state
    reference = plan["reference"]
    snapshot = Path(reference["path"]).read_bytes()
    if {"sha256": hashlib.sha256(snapshot).hexdigest(), "bytes": len(snapshot)} != {
        key: reference[key] for key in ("sha256", "bytes")
    }:
        raise IntegrityError("Reference changed while freezing snapshot")
    competition_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ-") + uuid.uuid4().hex[:12]
    directory = parent / competition_id
    directory.mkdir(parents=True)
    record = {
        "schema_version": SCHEMA,
        "competition_id": competition_id,
        "execution_status": "RUNNING",
        "scientific_validation": "NOT_EVALUATED",
        "scientific_review": "DECLARED_NOT_INDEPENDENTLY_VERIFIED",
        "selection_status": "not_performed",
        "specification": spec,
        "frozen": {
            "specification_sha256": digest(spec),
            "implementation": common_implementation,
            "candidate_implementations": candidate_implementations,
            "candidate_external_environments": candidate_external_environments,
            "inputs": {cid: state["inputs"] for cid, state in plan["candidates"].items()},
            "ancestors": {cid: state["ancestors"] for cid, state in plan["candidates"].items()},
            "reference": {
                "path": "reference.json",
                "source_path": reference["path"],
                **{key: reference[key] for key in ("sha256", "bytes")},
            },
        },
        "candidates": states,
    }
    write_json(directory / "competition.json", record)
    try:
        (directory / "reference.json").write_bytes(snapshot)
        if file_record(directory / "reference.json") != {
            key: reference[key] for key in ("sha256", "bytes")
        }:
            raise IntegrityError("Reference changed while freezing snapshot")
        _recheck(record, root)
        for candidate in spec["candidates"]:
            cid = candidate["id"]
            state = states[cid]
            if state["status"] != "PENDING":
                continue
            _recheck(record, root)
            started = time.perf_counter()
            run = None
            try:
                run = run_research(candidate["workflow"], root, return_failed=True)
                sealed = read_research_run(root, run["run_id"])
                if (
                    sealed != run
                    or digest(run["specification"]) != digest(candidate["workflow"])
                    or run["implementation"] != candidate_implementations[cid]
                ):
                    raise IntegrityError(
                        "Candidate run does not match frozen specification/implementation"
                    )
                _check_run_inputs(run, record["frozen"]["inputs"][cid])
                _check_run_environments(run, candidate_external_environments[cid])
                state["run"] = {
                    "run_id": run["run_id"],
                    "sha256": file_record(root / "runs" / run["run_id"] / "run.json")["sha256"],
                }
                state.update(
                    status=run["execution_status"],
                    reason=run.get("error", {}).get("message", candidate["reason"]),
                )
            except IntegrityError as exc:
                state.update(status="FAILED", reason=f"Run binding rejected: {exc}")
                raise
            except Exception as exc:
                state.update(
                    status="FAILED",
                    reason=f"Failure before sealed run return: {type(exc).__name__}: {exc}",
                )
            finally:
                state["costs"] = _costs(run, time.perf_counter() - started)
            write_json(directory / "competition.json", record)
            _recheck(record, root)
        _recheck(record, root)
        record["execution_status"] = "COMPLETED"
    except Exception as exc:
        record["execution_status"] = "INVALIDATED"
        record["error"] = {"type": type(exc).__name__, "message": str(exc)}
        for state in states.values():
            if state["status"] == "PENDING":
                state.update(
                    status="BLOCKED", reason="Competition invalidated before candidate execution"
                )
    _seal(directory, record)
    return read_method_competition(root, competition_id)


def read_method_competition(store_root, competition_id):
    """Verify sealed history and all available candidate outputs without source I/O.

    Original datasets/references and current method installations are not needed.
    Every run's stored implementation and full specification are checked, and
    every available task output is read through the public research reader.
    """
    if not isinstance(competition_id, str) or _RUN_ID.fullmatch(competition_id) is None:
        raise ValueError("Invalid competition ID")
    root = Path(store_root).resolve()
    directory = root / "competitions" / competition_id
    if directory.is_symlink() or directory.resolve() != directory:
        raise IntegrityError("Competition history cannot follow symbolic links")
    try:
        tree = _directory_record(directory)
        inventory = tree["files"]
        receipt = json.loads((directory / "receipt.json").read_text())
        if (
            receipt.get("schema_version") != "method-competition-receipt-v1"
            or receipt.get("files")
            != {name: value for name, value in inventory.items() if name != "receipt.json"}
            or receipt.get("directories") != tree["directories"]
        ):
            raise IntegrityError("Competition files changed after sealing")
        record = json.loads((directory / "competition.json").read_text())
        if (
            record["schema_version"] != SCHEMA
            or record["competition_id"] != competition_id
            or record["execution_status"] not in {"COMPLETED", "INVALIDATED"}
        ):
            raise IntegrityError("Competition history is incomplete or has changed identity")
        if digest(record["specification"]) != record["frozen"]["specification_sha256"]:
            raise IntegrityError("Frozen competition specification changed")
        reference = record["frozen"]["reference"]
        if reference["path"] != "reference.json" or inventory.get("reference.json") != {
            key: reference[key] for key in ("sha256", "bytes")
        }:
            raise IntegrityError("Frozen reference snapshot changed")
        declarations = {
            candidate["id"]: candidate for candidate in record["specification"]["candidates"]
        }
        if set(declarations) != set(record["candidates"]):
            raise IntegrityError("Competition candidate ledger changed")
        for cid, state in record["candidates"].items():
            if (
                state["status"] not in {"COMPLETED", "FAILED", "BLOCKED", "NOT_APPLICABLE"}
                or state["outputs"] != declarations[cid]["outputs"]
            ):
                raise IntegrityError("Candidate status or selected output binding changed")
            binding = state["run"]
            if binding is None:
                if state["status"] == "COMPLETED":
                    raise IntegrityError("Completed candidate is missing its run")
                _check_reference_history(
                    root,
                    record["frozen"]["inputs"][cid],
                    record["frozen"]["ancestors"][cid],
                    {},
                )
                continue
            if (
                set(binding) != {"run_id", "sha256"}
                or not isinstance(binding["sha256"], str)
                or _HASH.fullmatch(binding["sha256"]) is None
            ):
                raise IntegrityError("Invalid candidate run binding")
            run = read_research_run(root, binding["run_id"])
            if (
                file_record(root / "runs" / binding["run_id"] / "run.json")["sha256"]
                != binding["sha256"]
            ):
                raise IntegrityError("Candidate research run changed")
            if (
                digest(run["specification"]) != digest(declarations[cid]["workflow"])
                or run["implementation"] != record["frozen"]["candidate_implementations"][cid]
                or state["status"] != run["execution_status"]
            ):
                raise IntegrityError("Candidate run differs from its frozen identity")
            _check_run_inputs(run, record["frozen"]["inputs"][cid])
            # Older sealed histories predate backend prefreeze. Keep them
            # readable without fabricating an identity guarantee they lack.
            if "candidate_external_environments" in record["frozen"]:
                _check_run_environments(
                    run, record["frozen"]["candidate_external_environments"][cid]
                )
            _check_reference_history(
                root,
                record["frozen"]["inputs"][cid],
                record["frozen"]["ancestors"][cid],
                run["inputs"],
            )
            for tid, task in run["tasks"].items():
                for port in task.get("outputs", {}):
                    read_task_output(root, run["run_id"], tid, port)
        return record
    except IntegrityError:
        raise
    except (OSError, KeyError, TypeError, ValueError) as exc:
        raise IntegrityError(f"Cannot verify method competition: {competition_id}") from exc
