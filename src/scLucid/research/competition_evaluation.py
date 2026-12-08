"""Frozen-only evaluation of independently recorded method candidates."""

from __future__ import annotations

import json
import re
from copy import deepcopy
from numbers import Real
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from ..utils._table_io import read_table, write_table
from .competition_metrics import evaluate_numeric_candidates
from .feedback import read_task_output
from .runner import _implementation
from .store import IntegrityError, _directory_record, digest, file_record, write_json

_SCHEMA = "method-evaluation-v0.1"
_TABLES = ("metrics", "coverage", "observations", "candidate_status", "costs")
_JSON_OUTPUTS = ("audit", "feedback")
_PREDICTIONS = [
    "candidate_id",
    "component_id",
    "observation_id",
    "prediction_value",
    "eligible",
    "source_status",
    "source_reason",
]


def _labels(values, *, unique=False):
    if any(not isinstance(value, str) or not value.strip() for value in values):
        raise ValueError("Output identities and component IDs must be nonempty strings")
    if unique and len(values) != len(set(values)):
        raise ValueError("Output identities must be unique")


def _status_token(value):
    if value is None or value is pd.NA:
        return None
    if isinstance(value, (bool, np.bool_)):
        return ("boolean", bool(value))
    if isinstance(value, str):
        return ("text", value)
    if isinstance(value, Real):
        if pd.isna(value):
            return None
        if not np.isfinite(value):
            raise ValueError("Eligibility status must be finite")
        return ("number", value.item() if hasattr(value, "item") else value)
    raise ValueError("Eligibility status must be a JSON scalar")


def _table(outputs, port, required):
    value = outputs.get(port)
    if (
        not isinstance(value, pd.DataFrame)
        or not value.columns.is_unique
        or set(required) - set(value)
    ):
        raise ValueError(f"Output {port!r} requires a table with columns {required}")
    return value


def _normalise_outputs(candidate_id, binding, outputs, reference):
    """Bind native observations/components without filtering or changing their values."""
    obs, sample, unit = (binding[name] for name in ("observation_key", "sample_key", "unit_key"))
    identities = _table(outputs, binding["identities_port"], [obs, sample, unit])
    _labels(identities[obs].tolist(), unique=True)
    _labels(identities[sample].tolist())
    _labels(identities[unit].tolist())
    expected = reference.set_index("observation_id")
    if set(identities[obs]) - set(expected.index):
        raise ValueError("Output identities contain observations outside the frozen roster")
    for identifier, sample_id, unit_id in identities[[obs, sample, unit]].itertuples(
        index=False, name=None
    ):
        row = expected.loc[identifier]
        if sample_id != row.sample_id or unit_id != row.unit_id:
            raise ValueError("Output sample/unit identity conflicts with the frozen reference")
    values = _table(outputs, binding["values_port"], [obs, binding["value_key"]])
    _labels(values[obs].tolist())
    if set(values[obs]) - set(identities[obs]):
        raise ValueError("Prediction has an unknown observation or missing source identity")
    component_binding = binding["components"]
    if component_binding is None:
        name = binding["single_component_id"]
        _labels([name], unique=True)
        component_ids = [name]
        labels = pd.Series([name] * len(values), index=values.index)
        inventory_attrs = {}
    else:
        column = component_binding["column"]
        _table(outputs, binding["values_port"], [column])
        labels = values[column]
        _labels(labels.tolist())
        inventory = _table(
            outputs, component_binding["inventory_port"], [component_binding["inventory_column"]]
        )
        inventory_ids = inventory[component_binding["inventory_column"]].tolist()
        _labels(inventory_ids)
        component_ids = list(dict.fromkeys(inventory_ids))
        if set(labels) - set(component_ids):
            raise ValueError("Prediction component is absent from the native inventory")
        inventory_attrs = deepcopy(inventory.attrs)
    if (
        pd.DataFrame({"observation": values[obs].tolist(), "component": labels.tolist()})
        .duplicated()
        .any()
    ):
        raise ValueError("Prediction observations must be unique within each component")
    eligibility = binding["eligibility"]
    if eligibility is None:
        eligible, statuses = [True] * len(values), ["not_filtered"] * len(values)
    else:
        _table(outputs, binding["values_port"], [eligibility["column"]])
        allowed = eligibility["allowed_values"]
        if not isinstance(allowed, list) or not allowed:
            raise ValueError("Declare nonempty allowed eligibility values")
        tokens = [_status_token(value) for value in allowed]
        if None in tokens or len(tokens) != len(set(tokens)):
            raise ValueError("Allowed eligibility states must be distinct and nonmissing")
        native = [_status_token(value) for value in values[eligibility["column"]]]
        eligible = [value is not None and value in tokens for value in native]
        statuses = [
            "missing" if value is None else f"{value[0]}:{json.dumps(value[1])}" for value in native
        ]
    predictions = pd.DataFrame(
        {
            "candidate_id": [candidate_id] * len(values),
            "component_id": labels.tolist(),
            "observation_id": values[obs].tolist(),
            "prediction_value": values[binding["value_key"]].reset_index(drop=True).copy(deep=True),
            "eligible": pd.Series(eligible, dtype=bool),
            "source_status": statuses,
            "source_reason": [
                "" if flag else "Source status is outside the frozen eligibility set"
                for flag in eligible
            ],
        },
        columns=_PREDICTIONS,
    )
    components = pd.DataFrame(
        [
            {
                "candidate_id": candidate_id,
                "component_id": name,
                "component_kind": "native_component" if component_binding else "scalar_output",
            }
            for name in component_ids
        ],
        columns=["candidate_id", "component_id", "component_kind"],
    )
    return (
        predictions,
        components,
        {
            "binding": deepcopy(binding),
            "values_attributes": deepcopy(values.attrs),
            "identities_attributes": deepcopy(identities.attrs),
            "component_inventory_attributes": inventory_attrs,
            "component_inventory_source": (
                component_binding["inventory_port"] if component_binding else None
            ),
            "source_identity_checked_against_complete_reference_roster": True,
        },
    )


def _evaluation_directory(store_root, evaluation_id):
    if not isinstance(evaluation_id, str) or re.fullmatch(r"[A-Za-z0-9_-]+", evaluation_id) is None:
        raise ValueError("Invalid evaluation ID")
    root = Path(store_root).resolve()
    directory = root / "method_evaluations" / evaluation_id
    if directory.resolve() != directory:
        raise IntegrityError("Evaluation directories may not follow symlinks")
    return root, directory


def _seal(directory):
    inventory = _directory_record(directory)
    write_json(
        directory / "receipt.json",
        {"files": inventory["files"], "directories": inventory["directories"]},
    )


def _verify(directory):
    try:
        inventory = _directory_record(directory)
        receipt = json.loads((directory / "receipt.json").read_text())
        files = {
            name: value for name, value in inventory["files"].items() if name != "receipt.json"
        }
        if receipt != {"files": files, "directories": inventory["directories"]}:
            raise IntegrityError("Method evaluation files or inventory changed after sealing")
    except (OSError, KeyError, TypeError, json.JSONDecodeError) as exc:
        raise IntegrityError("Cannot verify a completed method evaluation") from exc


def read_method_evaluation(store_root, competition_id, evaluation_id):
    """Read all verified evaluation tables without accessing external input files."""
    from .competition import read_method_competition

    root, directory = _evaluation_directory(store_root, evaluation_id)
    _verify(directory)
    record = json.loads((directory / "evaluation.json").read_text())
    if (
        record.get("schema_version") != _SCHEMA
        or record.get("evaluation_id") != evaluation_id
        or record.get("execution_status") != "COMPLETED"
        or record.get("competition_id") != competition_id
    ):
        raise IntegrityError("Evaluation identity or state is not the requested completed record")
    expected_id = "eval-" + digest(
        {
            "competition_id": competition_id,
            "competition_record": record["competition_record"],
            "implementation": record["implementation"],
        }
    )
    if expected_id != evaluation_id:
        raise IntegrityError("Evaluation content identity does not match its directory")
    competition = read_method_competition(root, competition_id)
    if (
        competition["execution_status"] != "COMPLETED"
        or file_record(root / "competitions" / competition_id / "competition.json")
        != record["competition_record"]
    ):
        raise IntegrityError("Evaluation competition binding changed")
    result = {"record": record}
    for name in _TABLES:
        result[name] = read_table(directory / f"{name}.json")
    for name in _JSON_OUTPUTS:
        result[name] = json.loads((directory / f"{name}.json").read_text())
    return result


def evaluate_method_candidates(store_root, competition_id):
    """Evaluate exactly the frozen competition; no analysis call or refit occurs.

    Returns the record and complete tables. Exact reevaluation reuses verified
    evaluation files. New metric choices require a new explicit competition
    declaration; its candidate computation nodes can still reuse the shared store.
    """
    from .competition import read_method_competition

    root = Path(store_root).resolve()
    competition = read_method_competition(root, competition_id)
    if competition["execution_status"] != "COMPLETED":
        raise ValueError("An invalidated competition cannot produce an evaluation")
    competition_record = file_record(root / "competitions" / competition_id / "competition.json")
    implementation = _implementation()
    identity = {
        "competition_id": competition_id,
        "competition_record": competition_record,
        "implementation": implementation,
    }
    evaluation_id = "eval-" + digest(identity)
    _, directory = _evaluation_directory(root, evaluation_id)
    if directory.exists():
        result = read_method_evaluation(root, competition_id, evaluation_id)
        result["reused"] = True
        return result
    reference = read_table(root / "competitions" / competition_id / "reference.json")
    spec = competition["specification"]
    predictions, components, candidates, statuses, costs, bindings = [], [], [], [], [], {}
    for candidate in spec["candidates"]:
        cid, method = candidate["id"], candidate["method"]
        state = competition["candidates"][cid]
        status = state["status"]
        source_identity = digest({"candidate": candidate, "run": state.get("run")})
        candidates.append(
            {
                "candidate_id": cid,
                "execution_status": status,
                "source_identity": source_identity,
                **{
                    name: method[name]
                    for name in (
                        "representation_id",
                        "supervision_id",
                        "quantity_id",
                        "scale_id",
                        "value_unit",
                    )
                },
            }
        )
        statuses.append(
            {
                "candidate_id": cid,
                "role": candidate["role"],
                "status": status,
                "reason": state["reason"],
                "run_id": (state.get("run") or {}).get("run_id"),
            }
        )
        cost = state.get("costs", {})
        costs.append(
            {
                "candidate_id": cid,
                "elapsed_seconds": cost.get("elapsed_seconds"),
                "cache_mode": cost.get("cache_mode", "unknown"),
                "peak_rss_bytes": None,
            }
        )
        if status != "COMPLETED":
            continue
        binding = candidate["outputs"]
        ports = {binding["values_port"], binding["identities_port"]}
        if binding["components"] is not None:
            ports.add(binding["components"]["inventory_port"])
        outputs = {
            port: read_task_output(root, state["run"]["run_id"], binding["task"], port)
            for port in ports
        }
        prediction, component, audit = _normalise_outputs(cid, binding, outputs, reference)
        # Concatenating native integer and floating candidates otherwise rounds
        # large integers before the evaluator sees them. Preserve scalar values;
        # the numeric helper still rejects booleans, text and non-real objects.
        prediction["prediction_value"] = prediction.prediction_value.astype(object)
        predictions.append(prediction)
        components.append(component)
        bindings[cid] = {"run": deepcopy(state["run"]), **audit}
    prediction_table = (
        pd.concat(predictions, ignore_index=True)
        if predictions
        else pd.DataFrame(columns=_PREDICTIONS)
    )
    component_table = (
        pd.concat(components, ignore_index=True)
        if components
        else pd.DataFrame(columns=["candidate_id", "component_id", "component_kind"])
    )
    results = evaluate_numeric_candidates(
        reference,
        prediction_table,
        pd.DataFrame(candidates),
        component_table,
        reference_contract=spec["reference"]["contract"],
        metric_specs=spec["evaluation"]["metrics"],
        comparison_design={
            "mode": spec["evaluation"]["mode"],
            "comparability": spec["evaluation"]["comparability"],
        },
    )
    results["candidate_status"] = pd.DataFrame(statuses)
    results["costs"] = pd.DataFrame(costs)
    results["audit"].update(
        {
            "competition_id": competition_id,
            "competition_record": competition_record,
            "source_bindings": bindings,
            "reference_freeze_status": "verified_against_preexecution_competition_snapshot",
            "source_identity_status": "verified_run_and_artifact_bytes; scientific_provenance_remains_declared",
            "selection_status": "not_performed",
        }
    )
    results["feedback"] = {
        "research_entry": spec["question"]["research_entry"],
        "question": spec["question"]["question"],
        "research_status": "REVIEW_REQUIRED",
        "scientific_validation": "NOT_EVALUATED",
        "selection_status": "not_performed",
        "actions": [
            {
                "candidate_id": row["candidate_id"],
                "reason": row["status"],
                "action": "Review candidate failure or applicability without dropping its denominator",
            }
            for row in statuses
            if row["status"] != "COMPLETED"
        ],
        "metric_status_counts": {
            str(k): int(v) for k, v in results["metrics"].status.value_counts(dropna=False).items()
        },
        "next_step": "Review all coverage, method-specific supervision and reference limits before an explicit new declaration; no winner was selected",
        "limitations": spec["question"]["limitations"],
    }
    read_method_competition(root, competition_id)
    if (
        file_record(root / "competitions" / competition_id / "competition.json")
        != competition_record
        or _implementation() != implementation
    ):
        raise IntegrityError("Competition or evaluator implementation changed during evaluation")
    directory.parent.mkdir(parents=True, exist_ok=True)
    if directory.parent.resolve() != directory.parent:
        raise IntegrityError("Evaluation parent may not follow a symbolic link")
    record = {
        "schema_version": _SCHEMA,
        "evaluation_id": evaluation_id,
        "competition_id": competition_id,
        "competition_record": competition_record,
        "implementation": implementation,
        "execution_status": "COMPLETED",
        "scientific_validation": "NOT_EVALUATED",
        "selection_status": "not_performed",
        "outputs": {name: f"{name}.json" for name in (*_TABLES, *_JSON_OUTPUTS)},
    }
    # Only complete, verified evaluations acquire a public deterministic ID.
    # A failed write removes its private temporary output and remains retryable.
    with TemporaryDirectory(prefix=".pending-evaluation-", dir=directory.parent) as temporary:
        staging = Path(temporary)
        for name in _TABLES:
            write_table(staging / f"{name}.json", results[name], index=False)
        for name in _JSON_OUTPUTS:
            write_json(staging / f"{name}.json", results[name])
        write_json(staging / "evaluation.json", record)
        (staging / "report.md").write_text(
            "# Method comparison\n\n"
            + spec["question"]["question"]
            + "\n\nScientific validation: NOT_EVALUATED. Selection: not_performed.\n\n"
            + "Complete candidate status, per-unit metrics and original denominator rows are in the adjacent JSON tables.\n"
        )
        _seal(staging)
        _verify(staging)
        read_method_competition(root, competition_id)
        if (
            file_record(root / "competitions" / competition_id / "competition.json")
            != competition_record
            or _implementation() != implementation
        ):
            raise IntegrityError(
                "Competition or evaluator implementation changed during serialization"
            )
        staging.rename(directory)
    result = read_method_evaluation(root, competition_id, evaluation_id)
    result["reused"] = False
    return result
