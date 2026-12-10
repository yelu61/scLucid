"""Explicit R/Q DAGs over typed, reusable analysis functions and immutable artifacts."""

from __future__ import annotations

import json
import re
import subprocess
import uuid
from copy import deepcopy
from datetime import datetime, timezone
from pathlib import Path

import anndata as ad
import pandas as pd

from ..utils._table_io import read_table, write_table
from .adapters import ADAPTERS
from .annotations import apply_annotations, read_annotations, write_annotations
from .artifact_types import DIRECTORY_KINDS
from .catalog import CATALOG_VERSION, get_catalog
from .clone_adapters import validate_clone_annotations, validate_clone_bindings
from .feedback import build_research_feedback, read_research_run
from .inputs import InputRegistry, _declarations, _stable_file_record
from .outcome_adapters import validate_outcome_bindings
from .prediction_adapters import validate_prediction_bindings
from .regulator_adapters import validate_regulator_bindings
from .store import ArtifactStore, IntegrityError, digest, directory_record, file_record, write_json

SCHEMA = "research-v0.2"
_ID = re.compile(r"[A-Za-z][A-Za-z0-9_-]*")


def _text(value):
    return isinstance(value, str) and bool(value.strip())


def _texts(value):
    return isinstance(value, list) and bool(value) and all(_text(v) for v in value)


def _check_fields(value, required, optional=()):
    if (
        not isinstance(value, dict)
        or not set(required).issubset(value)
        or set(value) - set(required) - set(optional)
    ):
        raise ValueError(f"Expected fields {sorted(required)}; optional {sorted(optional)}")


def _input_declaration(declaration, store_root):
    if isinstance(declaration, dict) and set(declaration) == {"reference"}:
        if store_root is None:
            raise ValueError("store_root is required to resolve registered input references")
        reference = InputRegistry(store_root).resolve(declaration["reference"])
        return {**reference, "reference_key": declaration["reference"]}
    _check_fields(declaration, {"path", "kind", "provenance"}, {"parents"})
    kind, provenance, parents = _declarations(
        declaration["kind"], declaration["provenance"], declaration.get("parents")
    )
    path = Path(declaration["path"]).expanduser()
    if not path.is_absolute():
        raise ValueError("Input paths must be absolute")
    if kind in DIRECTORY_KINDS and path.is_symlink():
        raise ValueError("Directory inputs cannot be symlinks")
    path = path.resolve(strict=True)
    for key in parents.values():
        if store_root is None:
            raise ValueError("store_root is required to verify upstream references")
        InputRegistry(store_root).resolve(key)
    return {
        "path": str(path),
        "kind": kind,
        "provenance": provenance,
        "parents": parents,
        "storage_type": "directory" if kind in DIRECTORY_KINDS else "file",
        **(directory_record(path) if kind in DIRECTORY_KINDS else _stable_file_record(path)),
    }


def plan_workflow(specification, store_root=None):
    """Validate declarations and graph without writing outputs or running analysis.

    These are schema/lineage/design declarations. Runtime data/model validation
    remains in the owning function; a plan PASS is not scientific approval.
    """
    spec = deepcopy(specification)
    checks, sources, task_map, order = [], {}, {}, []

    def check(domain, subject, operation):
        try:
            result = operation()
            checks.append(dict(domain=domain, subject=subject, status="PASS"))
            return result
        except (ValueError, TypeError, KeyError, OSError) as exc:
            checks.append(dict(domain=domain, subject=subject, status="BLOCKED", detail=str(exc)))
            return None

    def schema():
        _check_fields(
            spec, {"schema_version", "catalog_version", "research", "inputs", "tasks"}, {"revision"}
        )
        if spec["schema_version"] != SCHEMA or spec["catalog_version"] != CATALOG_VERSION:
            raise ValueError(f"Requires {SCHEMA}, {CATALOG_VERSION}")
        # Reject NaN, arbitrary objects and non-JSON parameter declarations before any output.
        json.dumps(spec, allow_nan=False)
        if not isinstance(spec["inputs"], dict) or not spec["inputs"]:
            raise ValueError("Declare named inputs")
        if not isinstance(spec["tasks"], list) or not spec["tasks"]:
            raise ValueError(
                "Declare explicit tasks; R entries do not automatically schedule all candidate Qs"
            )
        return True

    if not check("implementation", "schema", schema):
        return dict(schema_version=SCHEMA, eligible=False, checks=checks, order=[], inputs={})

    def research():
        value = spec["research"]
        _check_fields(
            value,
            {
                "entry",
                "question",
                "intended_use",
                "alternatives",
                "unanswered",
                "requires_malignancy",
            },
        )
        if value["entry"] not in get_catalog()["research_entries"]:
            raise ValueError("Unknown R entry; use a catalog ID or R-custom")
        if (
            not _text(value["question"])
            or not _texts(value["alternatives"])
            or not _texts(value["unanswered"])
        ):
            raise ValueError("Declare question, alternatives and unanswered questions")
        if value["intended_use"] not in {"exploratory", "descriptive_association"}:
            raise ValueError(
                "Current scheduler supports exploratory/descriptive_association intended use"
            )
        if type(value["requires_malignancy"]) is not bool:
            raise ValueError("Declare requires_malignancy as a boolean")
        return True

    check("scientific_design", "research", research)
    for name, declaration in spec["inputs"].items():

        def inspect_input(name=name, declaration=declaration):
            if not isinstance(name, str) or _ID.fullmatch(name) is None:
                raise ValueError("Input identifiers must be simple names")
            source = _input_declaration(declaration, store_root)
            if source["kind"] not in {
                "h5ad",
                "table",
                "json",
                "cell_annotations",
                *DIRECTORY_KINDS,
            }:
                raise ValueError("Input kind is not a supported data/table/JSON/program artifact")
            if (source["kind"] in DIRECTORY_KINDS) != (source.get("storage_type") == "directory"):
                raise ValueError("Input storage type does not match its semantic artifact kind")
            return source

        result = check("input", name, inspect_input)
        if result is not None:
            sources[name] = result

    for index, task in enumerate(spec["tasks"]):

        def task_contract(task=task):
            _check_fields(task, {"id", "adapter", "question_ids", "inputs", "parameters", "review"})
            tid = task["id"]
            if not isinstance(tid, str) or _ID.fullmatch(tid) is None or tid in task_map:
                raise ValueError("Task IDs must be unique simple names")
            if not isinstance(task["adapter"], str) or task["adapter"] not in ADAPTERS:
                raise ValueError(
                    "Unsupported adapter; inspect get_catalog() for supported branches"
                )
            adapter = ADAPTERS[task["adapter"]]
            questions = task["question_ids"]
            if (
                not _texts(questions)
                or len(questions) != len(set(questions))
                or set(questions) != set(adapter.questions)
            ):
                raise ValueError(
                    f"Adapter binds exactly {adapter.questions}; do not relabel its evidence or multiplicity family"
                )
            if (
                not isinstance(task["inputs"], dict)
                or not set(adapter.inputs).issubset(task["inputs"])
                or set(task["inputs"]) - set(adapter.input_types)
            ):
                raise ValueError(f"Adapter requires input ports {adapter.inputs}")
            if ("annotations" in task["inputs"]) != ("annotation_columns" in task["parameters"]):
                raise ValueError(
                    "annotations input and explicit annotation_columns must be declared together"
                )
            validate_clone_annotations(task)
            adapter.validate(task["parameters"])
            task_map[tid] = task
            return True

        check("implementation", f"task[{index}]", task_contract)

    for tid, task in task_map.items():

        def review_contract(task=task):
            review = task["review"]
            adapter = ADAPTERS[task["adapter"]]
            _check_fields(
                review, {"status", "evidence", "limitations"}, {"measurement", "malignancy"}
            )
            if (
                review["status"] not in {"accepted", "accepted_with_limits"}
                or not _text(review["evidence"])
                or not _texts(review["limitations"])
            ):
                raise ValueError(
                    "Task review requires accepted declaration, evidence and explicit limitations"
                )
            if set(task["question_ids"]) & {"Q06", "Q17"}:
                measurement = review.get("measurement", {})
                _check_fields(measurement, {"definition", "origin", "evaluation_role"})
                if not _text(measurement["definition"]) or measurement["origin"] not in {
                    "external_fixed",
                    "frozen_discovery",
                }:
                    raise ValueError(
                        "Q06/Q17 need a versioned fixed measurement definition and origin"
                    )
                if measurement["evaluation_role"] not in {"development", "independent_evaluation"}:
                    raise ValueError("Declare the measurement evaluation role")
                if (
                    measurement["origin"] == "frozen_discovery"
                    and measurement["evaluation_role"] == "independent_evaluation"
                    and not adapter.frozen_measurement
                    and "Q17" not in task["question_ids"]
                ):
                    raise ValueError(
                        "Discovered features need an independently audited transfer branch; not supported here"
                    )
                if adapter.frozen_measurement and (
                    measurement["origin"] != "frozen_discovery"
                    or measurement["evaluation_role"] != task["parameters"].get("evaluation_role")
                ):
                    raise ValueError(
                        "Program measurement review must match its frozen-discovery evaluation role"
                    )
            if adapter.requires_malignancy or (
                isinstance(spec["research"], dict) and spec["research"].get("requires_malignancy")
            ):
                malignancy = review.get("malignancy", {})
                if not isinstance(malignancy, dict):
                    raise ValueError("Malignancy review must be an object with status and evidence")
                if malignancy.get("status") not in {
                    "accepted",
                    "accepted_with_limits",
                } or not _text(malignancy.get("evidence")):
                    raise ValueError(
                        "Malignancy-dependent tasks require an explicit reviewed upstream evidence reference"
                    )
            return True

        check("scientific_design", tid, review_contract)

    def graph():
        dependencies = {}
        for tid, task in task_map.items():
            adapter = ADAPTERS[task["adapter"]]
            dependencies[tid] = set()
            validate_outcome_bindings(task, task_map)
            validate_clone_bindings(task, task_map)
            validate_regulator_bindings(task, task_map)
            validate_prediction_bindings(task, task_map, sources, store_root)
            if task["adapter"] == "de_enrichment":
                table, design = task["inputs"]["table"], task["inputs"]["design"]
                for binding in (table, design):
                    if not isinstance(binding, dict) or set(binding) not in (
                        {"input"},
                        {"task", "output"},
                    ):
                        raise ValueError("DE table/design require an input or task/output binding")
                if "task" in table or "task" in design:
                    if (
                        table.get("task") != design.get("task")
                        or not table.get("task")
                        or table.get("output") != "table"
                        or design.get("output") != "design"
                        or task_map[table["task"]]["adapter"]
                        not in {"pseudobulk_de", "pseudobulk_de_from_counts"}
                    ):
                        raise ValueError(
                            "DE table and design must bind the same pseudobulk_de task and its exact output ports"
                        )
            for port, binding in task["inputs"].items():
                if isinstance(binding, dict) and set(binding) == {"input"}:
                    source = sources[binding["input"]]
                    kind = source["kind"]
                elif isinstance(binding, dict) and set(binding) == {"task", "output"}:
                    parent = task_map[binding["task"]]
                    kind = ADAPTERS[parent["adapter"]].outputs[binding["output"]]
                    dependencies[tid].add(binding["task"])
                    if set(parent["question_ids"]) & {"Q06", "Q17"} and set(
                        task["question_ids"]
                    ) & {"Q06", "Q17"}:
                        if not isinstance(parent["review"], dict) or not isinstance(
                            task["review"], dict
                        ):
                            raise ValueError(
                                "Q06/Q17 handoff requires object-shaped review declarations"
                            )
                        if parent["review"].get("measurement") != task["review"].get("measurement"):
                            raise ValueError(
                                "Q06/Q17 handoff changed the frozen measurement declaration"
                            )
                else:
                    raise ValueError(f"Invalid binding: {tid}.{port}")
                if kind != adapter.input_types[port]:
                    raise ValueError(
                        f"Input kind mismatch: {tid}.{port} needs {adapter.input_types[port]}, got {kind}"
                    )
        while dependencies:
            ready = [tid for tid, parents in dependencies.items() if not parents]
            if not ready:
                raise ValueError("Task dependency cycle")
            for tid in ready:
                order.append(tid)
                del dependencies[tid]
            for parents in dependencies.values():
                parents.difference_update(ready)
        return True

    check("implementation", "graph", graph)

    if "revision" in spec:

        def revision():
            value = spec["revision"]
            _check_fields(value, {"parent_run_id", "parent_sha256", "rationale", "decisions"})
            if (
                store_root is None
                or not _text(value["rationale"])
                or not _texts(value["decisions"])
            ):
                raise ValueError("Revision requires store_root, rationale and review decisions")
            read_research_run(store_root, value["parent_run_id"])
            if (
                file_record(Path(store_root) / "runs" / value["parent_run_id"] / "run.json")[
                    "sha256"
                ]
                != value["parent_sha256"]
            ):
                raise IntegrityError("Revision parent binding changed")
            return True

        check("lineage", "revision", revision)
    return dict(
        schema_version=SCHEMA,
        catalog_version=CATALOG_VERSION,
        eligible=all(c["status"] == "PASS" for c in checks),
        checks=checks,
        inputs=sources,
        order=order,
        scientific_review="DECLARED_NOT_INDEPENDENTLY_VERIFIED",
        data_validation="RUNTIME_FUNCTION_CONTRACTS",
    )


def _load(path, kind, *, obs_only=False, obsm_keys=()):
    if kind == "cell_annotations":
        return read_annotations(Path(path))
    if kind in DIRECTORY_KINDS:
        return Path(path)
    if kind == "h5ad":
        if not obs_only:
            data = ad.read_h5ad(path)
            if not data.obs_names.is_unique or not data.var_names.is_unique:
                raise ValueError("Expression inputs require unique cell and gene identifiers")
            return data
        from ._h5ad import read_metadata

        return read_metadata(path, obsm_keys=obsm_keys)
    if kind == "table":
        return read_table(path)
    return json.loads(Path(path).read_text())


def _table_summary(table):
    summary = {"rows": len(table)}
    if "status" in table:
        summary["status_counts"] = {
            str(k): int(v) for k, v in table.status.value_counts(dropna=False).items()
        }
    elif "fit_status" in table:
        summary["status_counts"] = {
            str(k): int(v) for k, v in table.fit_status.value_counts(dropna=False).items()
        }
    for column in ["gene_coverage", "spectrum_coverage"]:
        if column in table:
            summary[f"partial_{column}_rows"] = int(
                (pd.to_numeric(table[column], errors="raise") < 1 - 1e-12).sum()
            )
    for column in ["eligible", "state_eligible"]:
        if column in table and pd.api.types.is_bool_dtype(table[column]):
            summary["ineligible_rows"] = int((~table[column]).sum())
    if "included" in table and pd.api.types.is_bool_dtype(table.included):
        summary["excluded_rows"] = int((~table.included).sum())
    if "valid_for_publication_inference" in table:
        summary["noninferential_rows"] = int(
            (~table.valid_for_publication_inference.eq(True).fillna(False)).sum()
        )
    if "inference_level" in table:
        summary["inference_levels"] = {
            str(k): int(v) for k, v in table.inference_level.value_counts(dropna=False).items()
        }
    return summary


def _verify_node(store, node):
    """Verify the persisted computation and its original per-run file binding."""
    if not isinstance(node.get("key"), str) or re.fullmatch(r"[0-9a-f]{64}", node["key"]) is None:
        raise IntegrityError("Invalid computation node key")
    path = store.root / "objects" / node["key"]
    if node["path"] != str(path.relative_to(store.root)):
        raise IntegrityError("Computation node path changed")
    try:
        saved = json.loads((path / "manifest.json").read_text())
        manifest = store._verify(path, saved["payload"])
        if (
            manifest["files"] != node["files"]
            or manifest["payload"]["parents"] != node["parents"]
            or manifest["payload"]["kind"] != node["kind"]
        ):
            raise IntegrityError("Computation node binding changed")
        return manifest
    except (OSError, KeyError, TypeError, json.JSONDecodeError) as exc:
        raise IntegrityError("Cannot verify computation node") from exc


def _write_table(path, table):
    write_table(path, table, index=False)


def _execution_error(exc):
    """Retain backend causes even when a staging directory cannot be kept."""
    chain, seen = [], set()
    current = exc
    while current is not None and id(current) not in seen:
        seen.add(id(current))
        entry = {"type": type(current).__name__, "message": str(current)}
        if isinstance(current, (subprocess.CalledProcessError, subprocess.TimeoutExpired)):
            for name in ("stdout", "stderr"):
                value = getattr(current, name, None)
                if isinstance(value, bytes):
                    value = value.decode("utf-8", errors="replace")
                entry[name] = value
            if isinstance(current, subprocess.CalledProcessError):
                entry["returncode"] = current.returncode
        chain.append(entry)
        current = current.__cause__ or (
            None if current.__suppress_context__ else current.__context__
        )
    return {**chain[0], "chain": chain}


def _retain_failed_workspace(path, directory, tid, state):
    """Move a safe failed workspace to sealed history, never the reusable cache."""
    try:
        if not any(path.iterdir()):
            return
        inventory = directory_record(path)
        parent = directory / "diagnostics"
        parent.mkdir(exist_ok=True)
        target = parent / tid
        if parent.is_symlink() or parent.resolve() != parent or target.exists():
            raise IntegrityError("Unsafe failure diagnostic destination")
        path.rename(target)
        state["diagnostics"] = {
            "path": str(target.relative_to(directory.parent.parent)),
            **inventory,
        }
    except Exception as exc:
        # Never hide the original analysis error, or follow links/special files
        # merely to retain a failed output. The store removes rejected staging.
        state["diagnostic_error"] = {"type": type(exc).__name__, "message": str(exc)}


def _seal(directory, record):
    record["feedback"] = build_research_feedback(record)
    research = record["specification"]["research"]
    lines = [
        f"# {research['question']}",
        "",
        f"Execution: {record['execution_status']}.",
        "Scientific validation: NOT_EVALUATED. Research synthesis: REVIEW_REQUIRED.",
        "",
        "[Specification, input provenance, task outputs and feedback](run.json)",
        "",
        "## Evidence and limits",
        "",
    ]
    for tid, task in record["tasks"].items():
        lines.append(f"- {tid} ({', '.join(task['question_ids'])}): {task['status']}")
        for name, output in task.get("outputs", {}).items():
            lines.append(f"  - [{name}](../../{output['path']})")
        if "diagnostics" in task:
            lines.append(f"  - [Failed task diagnostics](../../{task['diagnostics']['path']})")
        lines.extend(f"  - {limit}" for limit in task["limitations"])
    lines += [
        "",
        "## Alternative explanations",
        *[f"- {v}" for v in research["alternatives"]],
        "",
        "## Unanswered",
        *[f"- {v}" for v in research["unanswered"]],
        "",
        "## Feedback",
        *[f"- {a['task_id']}: {a['action']}" for a in record["feedback"]["actions"]],
        "",
        record["feedback"]["next_step"],
    ]
    if record.get("error"):
        lines += ["", f"Execution error: {record['error']['message']}"]
    (directory / "report.md").write_text("\n".join(lines) + "\n")
    write_json(directory / "run.json", record)
    write_json(
        directory / "receipt.json",
        {
            "run": file_record(directory / "run.json"),
            "report": file_record(directory / "report.md"),
        },
    )


def _external_environment(adapter, parameters):
    """Snapshot a probe's content identity without permitting lossy JSON coercions."""
    identity = adapter.environment_probe(deepcopy(parameters))
    if not isinstance(identity, dict) or not identity:
        raise ValueError("External environment identity must be a nonempty JSON object")

    def validate(value):
        if isinstance(value, dict):
            if any(not isinstance(key, str) for key in value):
                raise ValueError("External environment object keys must be strings")
            for child in value.values():
                validate(child)
        elif isinstance(value, list):
            for child in value:
                validate(child)
        elif value is not None and type(value) not in {str, bool, int, float}:
            raise ValueError("External environment identity must contain only JSON values")

    validate(identity)
    # Also rejects NaN/Inf and owns any mutable containers returned by the probe.
    return json.loads(json.dumps(identity, sort_keys=True, allow_nan=False))


_PSEUDOBULK_ADAPTERS = {"pseudobulk_de", "pseudobulk_de_from_counts"}


def _task_uses_external_environment(task):
    """Only the two R methods of the shared Q04 adapters need an external probe."""
    if task["adapter"] in _PSEUDOBULK_ADAPTERS:
        from ..analysis.config import _R_PSEUDOBULK_METHODS

        return task["parameters"]["config"]["method"] in _R_PSEUDOBULK_METHODS
    return ADAPTERS[task["adapter"]].environment_probe is not None


def _task_distributions(task):
    """Scope optional software to its caller, retaining existing program backends."""
    distributions = set(ADAPTERS[task["adapter"]].distributions)
    if (
        task["adapter"] in _PSEUDOBULK_ADAPTERS
        and task["parameters"]["config"]["method"] == "deseq2"
    ):
        distributions.add("pydeseq2")
    if task["adapter"].startswith("program_"):
        distributions.add("scikit-learn")
    if task["adapter"] == "program_discovery" and task["parameters"]["config"]["method"] == "cnmf":
        distributions.add("cnmf")
    return frozenset(distributions)


def run_workflow(specification, store_root, *, return_failed=False):
    """Execute one finite DAG; preserve successes and diagnostics on failure."""
    from .runner import _implementation

    if type(return_failed) is not bool:
        raise ValueError("return_failed must be an explicit boolean")
    spec = deepcopy(specification)
    plan = plan_workflow(spec, store_root)
    if not plan["eligible"]:
        raise ValueError(f"Eligibility blocked: {json.dumps(plan['checks'])}")
    task_distributions = {task["id"]: _task_distributions(task) for task in spec["tasks"]}
    extra_distributions = frozenset().union(*task_distributions.values())
    implementation = _implementation(extra_distributions)
    # Keep the full union in run provenance and the completion drift check. A
    # node uses only its adapter's optional dependencies plus the shared runtime
    # returned by _implementation; adding an unrelated task cannot change it.
    # Sampling each distinct scope also preserves backend-specific identities
    # such as cnmf_source_sha256 without duplicating runner's software policy.
    scoped_implementations = {extra_distributions: implementation}
    task_environments = {}
    for tid, distributions in task_distributions.items():
        if distributions not in scoped_implementations:
            scoped_implementations[distributions] = _implementation(distributions)
        scoped = scoped_implementations[distributions]
        if scoped["source_digest"] != implementation["source_digest"] or any(
            implementation["software"].get(name) != value
            for name, value in scoped["software"].items()
        ):
            raise IntegrityError("Implementation changed while resolving task software scopes")
        task_environments[tid] = {key: scoped[key] for key in ("source_digest", "software")}
    store = ArtifactStore(store_root)
    registry = InputRegistry(store_root)
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ-") + uuid.uuid4().hex[:12]
    directory = store.root / "runs" / run_id
    directory.mkdir(parents=True)
    tasks = {t["id"]: t for t in spec["tasks"]}
    record = dict(
        schema_version=SCHEMA,
        catalog_version=CATALOG_VERSION,
        run_id=run_id,
        execution_status="RUNNING",
        scientific_validation="NOT_EVALUATED",
        specification=spec,
        eligibility=plan,
        implementation=implementation,
        external_environments={},
        inputs={},
        nodes={},
        tasks={},
    )
    if "revision" in spec:
        record["revision"] = spec["revision"]
        record["parent_run"] = {
            "run_id": spec["revision"]["parent_run_id"],
            "sha256": spec["revision"]["parent_sha256"],
        }
    for tid, task in tasks.items():
        record["tasks"][tid] = dict(
            question_ids=task["question_ids"],
            adapter=task["adapter"],
            status="PENDING",
            limitations=[*ADAPTERS[task["adapter"]].limitations, *task["review"]["limitations"]],
        )
    write_json(directory / "run.json", record)
    current = None

    def probe_environment(tid, phase, *, initial=False):
        task, state = tasks[tid], record["tasks"][tid]
        adapter = ADAPTERS[task["adapter"]]
        if not _task_uses_external_environment(task):
            return
        try:
            identity = _external_environment(adapter, task["parameters"])
            if initial:
                record["external_environments"][tid] = identity
                state["external_environment"] = identity
            elif digest(identity) != digest(record["external_environments"][tid]):
                state["observed_external_environment"] = identity
                raise IntegrityError(f"External environment changed for task {tid!r}")
            state["environment_verification"] = {"status": "VERIFIED", "phase": phase}
        except Exception as exc:
            state["environment_verification"] = {"status": "FAILED", "phase": phase}
            state["environment_error"] = {"type": type(exc).__name__, "message": str(exc)}
            raise IntegrityError(
                f"External environment probe failed for task {tid!r} during {phase}: {exc}"
            ) from exc

    try:
        # Probe every declared external task before reading any artifact cache.
        # The run already exists so partial identities and probe errors are sealed.
        for tid in plan["order"]:
            current = tid
            probe_environment(tid, "initial", initial=True)
            write_json(directory / "run.json", record)
        current = None
        for name, source in plan["inputs"].items():
            is_directory = source["kind"] in DIRECTORY_KINDS
            current_source = (
                directory_record(source["path"])
                if is_directory
                else _stable_file_record(Path(source["path"]))
            )
            if any(current_source[k] != source[k] for k in ["sha256", "bytes"]):
                raise IntegrityError("Input changed after planning")
            register = registry.register_directory if is_directory else registry.register_file
            binding = register(
                source["path"],
                kind=source["kind"],
                provenance=source["provenance"],
                parents=source["parents"],
            )
            if any(binding["reference"][key] != source[key] for key in ["sha256", "bytes"]):
                raise IntegrityError("Input changed during registration")
            record["inputs"][name] = binding
            # Input references are parents of task nodes and retained transitively by inventory.
            write_json(directory / "run.json", record)
        for tid in plan["order"]:
            current = tid
            task, state = tasks[tid], record["tasks"][tid]
            adapter = ADAPTERS[task["adapter"]]
            state["status"] = "RUNNING"
            write_json(directory / "run.json", record)
            parents, locations, table_attributes = {}, {}, {}
            for port, binding in task["inputs"].items():
                if "input" in binding:
                    parent = record["inputs"][binding["input"]]
                    reference = registry.resolve(parent["key"])
                    locations[port] = reference["path"]
                    parents[port] = parent["key"]
                else:
                    parent = record["nodes"][binding["task"]]
                    _verify_node(store, parent)
                    output = record["tasks"][binding["task"]]["outputs"][binding["output"]]
                    locations[port] = store.root / output["path"]
                    parents[port] = parent["key"]
                    # Table JSON preserves numeric/dtype values; verified task metadata
                    # carries attrs. Internal DAG handoffs need the same provenance as
                    # the public read_task_output API.
                    parent_metadata = json.loads(
                        (store.root / parent["path"] / "task.json").read_text()
                    )
                    table_attributes[port] = parent_metadata.get("table_attributes", {}).get(
                        binding["output"], {}
                    )
            # Output selectors are computation inputs too; two ports of a parent are not interchangeable.
            selectors = {port: binding.get("output") for port, binding in task["inputs"].items()}
            external_identity = record["external_environments"].get(tid)

            def produce_task(
                path,
                adapter=adapter,
                locations=locations,
                parameters=task["parameters"],
                table_attributes=table_attributes,
                tid=tid,
                external_identity=external_identity,
            ):
                values = {
                    port: _load(
                        location,
                        adapter.input_types[port],
                        obs_only=adapter.obs_only,
                        obsm_keys=tuple(parameters[name] for name in adapter.obsm_parameters),
                    )
                    for port, location in locations.items()
                }
                for port, attrs in table_attributes.items():
                    if isinstance(values[port], pd.DataFrame):
                        values[port].attrs.update(deepcopy(attrs))
                parameters = dict(parameters)
                annotation_columns = parameters.pop("annotation_columns", None)
                annotations = values.pop("annotations", None)
                target = adapter.annotation_target
                source = file_record(locations[target]) if target else None
                cells = values[target].obs_names.copy() if target else None
                if annotations is not None:
                    apply_annotations(
                        values[target], annotations, source=source, columns=annotation_columns
                    )
                injected = {"_output_root": path} if adapter.uses_workspace else {}
                outputs = adapter.function(**values, **parameters, **injected)
                if set(outputs) != set(adapter.outputs):
                    raise ValueError("Adapter output contract mismatch")
                metadata = {"outputs": {}, "summary": {}, "table_attributes": {}}
                for name, kind in adapter.outputs.items():
                    filename = f"{name}.json"
                    value = outputs[name]
                    if kind in DIRECTORY_KINDS:
                        directory = Path(value)
                        if (
                            directory.is_symlink()
                            or directory.resolve() != (path / name).resolve()
                            or not directory.is_dir()
                        ):
                            raise ValueError(
                                "Directory outputs must be created at their runtime-owned output port"
                            )
                        filename = name
                        record = directory_record(directory)
                    elif kind in {"table", "cell_annotations"}:
                        if not isinstance(value, pd.DataFrame):
                            raise TypeError(f"Output {name} is not a table")
                        if kind == "cell_annotations":
                            write_annotations(
                                path / filename,
                                value,
                                source=source,
                                cells=cells,
                                inherited=annotations,
                                inherited_columns=annotation_columns,
                            )
                        else:
                            _write_table(path / filename, value)
                        metadata["summary"][name] = _table_summary(value)
                        metadata["table_attributes"][name] = value.attrs
                        record = file_record(path / filename)
                    else:
                        write_json(path / filename, value)
                        record = file_record(path / filename)
                        if name == "audit" and isinstance(value, dict):
                            summary = {}
                            if "status_counts" in value:
                                summary["status_counts"] = value["status_counts"]
                            elif "status" in value:
                                summary["status_counts"] = {value["status"]: 1}
                            for key in [
                                "reason",
                                "source_design_status",
                                "n_tested_genes",
                                "n_selected_genes",
                            ]:
                                if key in value:
                                    summary[key] = value[key]
                            if summary:
                                metadata["summary"][name] = summary
                        if name == "design" and isinstance(value, dict):
                            contrasts = value.get("contrasts", [])
                            if isinstance(contrasts, dict):
                                contrasts = list(contrasts.values())
                            statuses = pd.Series(
                                [row.get("status", "UNKNOWN") for row in contrasts], dtype=object
                            )
                            metadata["summary"][name] = {
                                "status_counts": {
                                    str(k): int(v) for k, v in statuses.value_counts().items()
                                }
                            }
                    metadata["outputs"][name] = {
                        "file": filename,
                        "kind": kind,
                        "sha256": record["sha256"],
                    }
                if external_identity is not None:
                    metadata["external_environment"] = external_identity
                write_json(path / "task.json", metadata)
                # The store publishes only after this producer returns. A changed
                # or unavailable backend therefore leaves no successful node.
                probe_environment(tid, "before_publication")

            def produce(path, produce_task=produce_task, tid=tid, state=state):
                try:
                    produce_task(path)
                except Exception:
                    _retain_failed_workspace(path, directory, tid, state)
                    raise

            materialize = store.materialize_tree if adapter.uses_workspace else store.materialize
            node_parameters = {
                "parameters": task["parameters"],
                "selectors": selectors,
                "measurement": task["review"].get("measurement"),
                "implementation": task_environments[tid],
            }
            if external_identity is not None:
                node_parameters["external_environment"] = external_identity
            probe_environment(tid, "before_materialization")
            node = materialize(
                f"task:{task['adapter']}",
                node_parameters,
                parents,
                produce,
            )
            probe_environment(tid, "after_materialization")
            record["nodes"][tid] = node
            metadata = json.loads((store.root / node["path"] / "task.json").read_text())
            state.update(
                status="COMPLETED",
                node_key=node["key"],
                summary=metadata["summary"],
                outputs={
                    name: {
                        "path": str(Path(node["path"]) / out["file"]),
                        "kind": out["kind"],
                        "sha256": out.get(
                            "sha256", node["files"].get(out["file"], {}).get("sha256")
                        ),
                    }
                    for name, out in metadata["outputs"].items()
                },
            )
            write_json(directory / "run.json", record)
        for binding in record["inputs"].values():
            registry.resolve(binding["key"])
        for node in record["nodes"].values():
            _verify_node(store, node)
        if _implementation(extra_distributions) != implementation:
            raise IntegrityError("Implementation changed during execution")
        for tid in plan["order"]:
            current = tid
            probe_environment(tid, "run_completion")
        record["execution_status"] = "COMPLETED"
    except Exception as exc:
        record["execution_status"] = "FAILED"
        record["error"] = _execution_error(exc)
        if current is not None:
            record["tasks"][current]["status"] = "FAILED"
        for state in record["tasks"].values():
            if state["status"] == "PENDING":
                state["status"] = "BLOCKED"
        _seal(directory, record)
        if return_failed:
            return record
        raise
    _seal(directory, record)
    return record
