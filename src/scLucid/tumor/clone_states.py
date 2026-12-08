"""Descriptive measured clone/state summaries and declared specimen contrasts.

No expression matrix, phylogeny, inferred clone assignment or patient-level
significance is involved. Provenance declarations are retained, not verified.
"""

from __future__ import annotations

import hashlib
import importlib.metadata
import json
from copy import deepcopy
from numbers import Real

import numpy as np
import pandas as pd
from anndata import AnnData
from scipy.spatial.distance import jensenshannon
from scipy.stats.contingency import association

_SUMMARY_SCHEMA = "clone_state_summary_v1"
_COMPARISON_SCHEMA = "clone_state_comparison_v1"
_SELECTORS = [
    "sample_key",
    "unit_key",
    "clone_key",
    "clone_status_key",
    "clone_evidence_key",
    "state_key",
    "state_status_key",
    "state_evidence_key",
]
_SUMMARY_PARAMETERS = set(_SELECTORS) | {
    "states",
    "min_clone_cells",
    "min_joint_cells",
    "clone_provenance",
    "state_provenance",
}
_SAMPLE_COUNTS = ["n_cells", "n_clone_accepted", "n_state_accepted", "n_joint_accepted"]
_CLONE_COUNTS = ["n_clone_cells", "n_clone_joint_cells", "n_clone_unknown_state"]
_COUNTS = _SAMPLE_COUNTS + _CLONE_COUNTS + ["n_clone_state"]
_PROPORTIONS = ["assigned_clone_fraction", "clone_fraction_among_assigned", "state_given_clone"]
_TABLE_COLUMNS = (
    ["sample_id", "unit_id", "visit_id", "clone_id", "state_id"]
    + _COUNTS
    + _PROPORTIONS
    + ["abundance_eligible", "eligible", "status", "reason"]
)
_SAMPLES_COLUMNS = (
    ["sample_id", "unit_id", "visit_id", "sample_status"]
    + _SAMPLE_COUNTS
    + ["n_clone_uncertain", "n_state_uncertain", "n_both_uncertain", "status", "reason"]
)
_ATTRS = {"schema_version": _SUMMARY_SCHEMA, "scientific_validation": "NOT_EVALUATED"}


def _text(value):
    return isinstance(value, str) and bool(value.strip())


def _integer(value, minimum):
    return (
        isinstance(value, (int, np.integer))
        and not isinstance(value, (bool, np.bool_))
        and value >= minimum
    )


def _missing(value):
    return (
        value is None
        or value is pd.NA
        or (isinstance(value, (float, np.floating)) and np.isnan(value))
    )


def _canonical(value):
    """Exact type-aware scalar encoding; JSON null and all missing scalars agree."""
    if _missing(value):
        return ["missing"]
    if isinstance(value, (bool, np.bool_)):
        return ["bool", bool(value)]
    if isinstance(value, (int, np.integer)):
        return ["int", str(int(value))]
    if isinstance(value, (float, np.floating)):
        if not np.isfinite(value):
            raise ValueError("Infinite values cannot enter a clone/state content binding")
        return ["float", float(value).hex()]
    if isinstance(value, str):
        return ["str", value]
    if isinstance(value, dict):
        if any(not isinstance(key, str) for key in value):
            raise ValueError("Audit dictionary keys must be strings")
        return ["dict", [[key, _canonical(value[key])] for key in sorted(value)]]
    if isinstance(value, (list, tuple)):
        return ["list", [_canonical(item) for item in value]]
    raise ValueError(f"Unsupported clone/state content type: {type(value).__name__}")


def _digest(value):
    return hashlib.sha256(
        json.dumps(
            _canonical(value), ensure_ascii=False, separators=(",", ":"), allow_nan=False
        ).encode()
    ).hexdigest()


def _frame_digest(frame):
    if not isinstance(frame, pd.DataFrame) or not frame.columns.is_unique:
        raise ValueError("A bound output must be a DataFrame with unique columns")
    return _digest(
        {
            "columns": frame.columns.tolist(),
            "index_names": list(frame.index.names),
            "index": frame.index.tolist(),
            "rows": [list(row) for row in frame.itertuples(index=False, name=None)],
        }
    )


def _provenance(value, keys, name):
    if (
        not isinstance(value, dict)
        or set(value) != set(keys)
        or any(not _text(item) for item in value.values())
    ):
        raise ValueError(f"{name} requires exactly nonempty strings: {sorted(keys)}")


def _validate_summary_parameters(parameters):
    """Planning/direct parameter validation; never reads expression or fits a model."""
    if not isinstance(parameters, dict) or set(parameters) != _SUMMARY_PARAMETERS:
        raise ValueError(f"Summary parameters must be exactly {sorted(_SUMMARY_PARAMETERS)}")
    selectors = [parameters[key] for key in _SELECTORS]
    if any(not _text(key) for key in selectors) or len(set(selectors)) != 8:
        raise ValueError("The eight metadata selectors must be distinct nonempty strings")
    states = parameters["states"]
    if (
        not isinstance(states, list)
        or not states
        or any(not _text(x) for x in states)
        or len(set(states)) != len(states)
    ):
        raise ValueError("states must be a nonempty unique list of strings")
    for key, minimum in [("min_clone_cells", 1), ("min_joint_cells", 2)]:
        if not _integer(parameters[key], minimum):
            raise ValueError(f"{key} must be an integer >= {minimum}")
    cp, sp = parameters["clone_provenance"], parameters["state_provenance"]
    _provenance(
        cp,
        [
            "definition",
            "method",
            "version",
            "source",
            "evidence_type",
            "namespace",
            "cross_sample_identity",
        ],
        "clone_provenance",
    )
    if cp["namespace"] != "unit_local" or cp["evidence_type"] not in {
        "dna_genotype",
        "mitochondrial_variant",
        "lineage_barcode",
        "vdj_clonotype",
    }:
        raise ValueError(
            "Measured clone provenance requires unit_local namespace and a supported measured evidence_type"
        )
    _provenance(sp, ["definition", "method", "version", "source", "origin"], "state_provenance")
    if sp["origin"] not in {"external_fixed", "frozen_discovery", "same_data_derived"}:
        raise ValueError("Unsupported state provenance origin")


def _validate_comparison_parameters(parameters):
    """Validate explicit directed comparisons without selecting endpoints."""
    if not isinstance(parameters, dict) or set(parameters) != {"contrasts", "contrast_provenance"}:
        raise ValueError("Comparison requires contrasts and contrast_provenance")
    _provenance(
        parameters["contrast_provenance"],
        ["definition", "source", "rationale"],
        "contrast_provenance",
    )
    contrasts = parameters["contrasts"]
    if not isinstance(contrasts, list) or not contrasts:
        raise ValueError("contrasts must be a nonempty explicit list")
    ids, pairs = set(), set()
    for item in contrasts:
        if (
            not isinstance(item, dict)
            or set(item) != {"contrast_id", "sample_from", "sample_to"}
            or any(not _text(x) for x in item.values())
        ):
            raise ValueError(
                "Each contrast requires contrast_id, sample_from and sample_to strings"
            )
        pair = (item["sample_from"], item["sample_to"])
        if pair[0] == pair[1] or item["contrast_id"] in ids or pair in pairs:
            raise ValueError(
                "Contrasts require distinct endpoints, unique IDs and unique directed pairs"
            )
        ids.add(item["contrast_id"])
        pairs.add(pair)


def _string_table(frame, columns, name):
    if (
        not isinstance(frame, pd.DataFrame)
        or not frame.columns.is_unique
        or set(frame.columns) != set(columns)
    ):
        raise ValueError(f"{name} requires exactly {columns}")
    result = frame.loc[:, columns].copy(deep=True).reset_index(drop=True)
    if result.empty or any(not _text(x) for column in columns for x in result[column]):
        raise ValueError(f"{name} requires nonempty rows of complete string identifiers")
    return result


def _finish(frame, schema=_SUMMARY_SCHEMA):
    for column in frame.columns:
        if column.startswith("n_"):
            frame[column] = frame[column].astype("Int64")
    frame.attrs = {"schema_version": schema, "scientific_validation": "NOT_EVALUATED"}
    return frame


def _versions():
    return {
        name: importlib.metadata.version(name) for name in ["scipy", "numpy", "pandas", "anndata"]
    }


def summarize_clone_states(
    adata,
    samples,
    clone_inventory,
    *,
    sample_key,
    unit_key,
    clone_key,
    clone_status_key,
    clone_evidence_key,
    state_key,
    state_status_key,
    state_evidence_key,
    states,
    min_clone_cells,
    min_joint_cells,
    clone_provenance,
    state_provenance,
) -> dict:
    """Summarize fixed measured clone labels and reviewed categorical states.

    Only obs is read. Complete sample and unit-local clone rosters define the
    output domain; accepted clone/state labels contribute jointly to conditional
    distributions. Uncertain assignments stay in captured-cell denominators and
    in the cell audit. Cramer's V is descriptive, with no published P-value.
    Inputs remain unchanged; provenance declarations do not verify measurements.
    """
    parameters = {
        key: value
        for key, value in locals().items()
        if key not in {"adata", "samples", "clone_inventory"}
    }
    _validate_summary_parameters(parameters)
    if (
        not isinstance(adata, AnnData)
        or not adata.obs_names.is_unique
        or any(not _text(x) for x in adata.obs_names)
    ):
        raise ValueError("AnnData requires unique nonempty string cell IDs")
    if not adata.obs.columns.is_unique or any(not _text(x) for x in adata.obs.columns):
        raise ValueError("obs column names must be unique nonempty strings")
    selected = [parameters[key] for key in _SELECTORS]
    if set(selected) - set(adata.obs.columns):
        raise ValueError(
            f"Missing selected obs fields: {sorted(set(selected)-set(adata.obs.columns))}"
        )
    roster = _string_table(samples, ["sample_id", "unit_id", "visit_id", "status"], "samples")
    if roster.sample_id.duplicated().any() or not set(roster.status).issubset(
        {"observed", "missing"}
    ):
        raise ValueError("Samples require unique IDs and observed/missing status")
    inventory = _string_table(clone_inventory, ["unit_id", "clone_id"], "clone_inventory")
    if inventory.duplicated().any() or set(inventory.unit_id) != set(roster.unit_id):
        raise ValueError(
            "Clone inventory requires unique unit/clone pairs and exactly the roster units"
        )
    inventory_map = {
        unit: frame.clone_id.tolist() for unit, frame in inventory.groupby("unit_id", sort=False)
    }
    roster_map = roster.set_index("sample_id").to_dict("index")
    obs = adata.obs
    cells = pd.DataFrame(
        {
            "cell_id": adata.obs_names.tolist(),
            "sample_id": obs[sample_key].tolist(),
            "unit_id": obs[unit_key].tolist(),
            "clone_id": obs[clone_key].tolist(),
            "state_id": obs[state_key].tolist(),
            "clone_status": obs[clone_status_key].tolist(),
            "state_status": obs[state_status_key].tolist(),
            "clone_evidence": obs[clone_evidence_key].tolist(),
            "state_evidence": obs[state_evidence_key].tolist(),
        }
    )
    for record in cells.to_dict("records"):
        for key in ["sample_id", "unit_id", "clone_evidence", "state_evidence"]:
            if not _text(record[key]):
                raise ValueError(f"Every cell requires complete {key}")
        sample, unit = record["sample_id"], record["unit_id"]
        if sample not in roster_map or roster_map[sample]["unit_id"] != unit:
            raise ValueError("Cell sample/unit identities disagree with the roster")
        if roster_map[sample]["status"] == "missing":
            raise ValueError("A missing roster sample cannot contain observed cells")
        for kind, universe in [("clone", inventory_map[unit]), ("state", states)]:
            status, label = record[f"{kind}_status"], record[f"{kind}_id"]
            if not _text(status) or status not in {"accepted", "uncertain"}:
                raise ValueError(f"Invalid {kind} status; require accepted or uncertain")
            if status == "accepted":
                if not _text(label) or label not in universe:
                    raise ValueError(
                        f"Accepted {kind} label is missing or outside its declared universe"
                    )
            elif not _missing(label) and not _text(label):
                raise ValueError(f"Uncertain {kind} labels must be null or nonempty strings")
    cells["clone_accepted"] = cells.clone_status.eq("accepted")
    cells["state_accepted"] = cells.state_status.eq("accepted")
    cells["joint_accepted"] = cells.clone_accepted & cells.state_accepted
    table_rows, sample_rows, association_rows = [], [], []
    for sample in roster.to_dict("records"):
        sid, unit = sample["sample_id"], sample["unit_id"]
        block = cells.loc[cells.sample_id.eq(sid)]
        missing = sample["status"] == "missing"
        n = len(block)
        nc, ns, nj = (
            int(block.clone_accepted.sum()),
            int(block.state_accepted.sum()),
            int(block.joint_accepted.sum()),
        )
        denominators = dict(
            zip(_SAMPLE_COUNTS, [pd.NA] * 4 if missing else [n, nc, ns, nj], strict=True)
        )
        sample_status, sample_reason = (
            ("missing", "missing_sample")
            if missing
            else (
                ("empty", "empty_sample")
                if not n
                else (
                    ("unavailable", "no_clone_calls")
                    if not nc
                    else (
                        ("unavailable", "no_state_calls")
                        if not ns
                        else (
                            ("unavailable", "no_joint_calls")
                            if not nj
                            else (
                                ("partial", "uncertain_assignments")
                                if nj < n
                                else ("measured", None)
                            )
                        )
                    )
                )
            )
        )
        sample_rows.append(
            {
                "sample_id": sid,
                "unit_id": unit,
                "visit_id": sample["visit_id"],
                "sample_status": sample["status"],
                **denominators,
                "n_clone_uncertain": pd.NA if missing else n - nc,
                "n_state_uncertain": pd.NA if missing else n - ns,
                "n_both_uncertain": (
                    pd.NA if missing else int((~block.clone_accepted & ~block.state_accepted).sum())
                ),
                "status": sample_status,
                "reason": sample_reason,
            }
        )
        count_matrix = np.zeros((len(inventory_map[unit]), len(states)), dtype=np.int64)
        for ci, clone in enumerate(inventory_map[unit]):
            clone_block = block.loc[block.clone_accepted & block.clone_id.eq(clone)]
            nclone, njoint = len(clone_block), int(clone_block.state_accepted.sum())
            reason = (
                "missing_sample"
                if missing
                else (
                    "empty_sample"
                    if not n
                    else (
                        "no_clone_calls"
                        if not nc
                        else (
                            "clone_not_observed"
                            if not nclone
                            else (
                                "no_state_calls"
                                if not njoint
                                else (
                                    "insufficient_clone_cells" if njoint < min_clone_cells else None
                                )
                            )
                        )
                    )
                )
            )
            eligible = reason is None
            abundance = not missing and n > 0 and nc > 0
            for si, state in enumerate(states):
                value = int((clone_block.state_accepted & clone_block.state_id.eq(state)).sum())
                count_matrix[ci, si] = value
                table_rows.append(
                    {
                        "sample_id": sid,
                        "unit_id": unit,
                        "visit_id": sample["visit_id"],
                        "clone_id": clone,
                        "state_id": state,
                        **denominators,
                        "n_clone_cells": pd.NA if missing else nclone,
                        "n_clone_joint_cells": pd.NA if missing else njoint,
                        "n_clone_unknown_state": pd.NA if missing else nclone - njoint,
                        "n_clone_state": pd.NA if missing else value,
                        "assigned_clone_fraction": nclone / n if abundance else np.nan,
                        "clone_fraction_among_assigned": nclone / nc if abundance else np.nan,
                        "state_given_clone": value / njoint if eligible else np.nan,
                        "abundance_eligible": abundance,
                        "eligible": eligible,
                        "status": "measured" if eligible else reason,
                        "reason": reason,
                    }
                )
        positive_clones = np.any(count_matrix > 0, axis=1)
        positive_states = np.any(count_matrix > 0, axis=0)
        assoc_reason = (
            "missing_sample"
            if missing
            else (
                "empty_sample"
                if not n
                else (
                    "insufficient_joint_cells"
                    if nj < min_joint_cells
                    else (
                        "insufficient_clones"
                        if positive_clones.sum() < 2
                        else "insufficient_states" if positive_states.sum() < 2 else None
                    )
                )
            )
        )
        value = np.nan
        if assoc_reason is None:
            value = float(
                association(
                    count_matrix[np.ix_(positive_clones, positive_states)],
                    method="cramer",
                    correction=False,
                )
            )
            if not np.isfinite(value) or not 0 <= value <= 1 + 1e-12:
                raise ValueError("SciPy returned an invalid Cramer's V")
        association_rows.append(
            {
                "sample_id": sid,
                "unit_id": unit,
                "visit_id": sample["visit_id"],
                "n_joint_accepted": pd.NA if missing else nj,
                "n_positive_clones": pd.NA if missing else int(positive_clones.sum()),
                "n_positive_states": pd.NA if missing else int(positive_states.sum()),
                "cramers_v": value,
                "eligible": assoc_reason is None,
                "status": "measured" if assoc_reason is None else "non_estimable",
                "reason": assoc_reason,
            }
        )
    table = _finish(pd.DataFrame(table_rows, columns=_TABLE_COLUMNS))
    sample_output = _finish(pd.DataFrame(sample_rows, columns=_SAMPLES_COLUMNS))
    clone_output, cell_output = _finish(inventory), _finish(cells)
    clean_parameters = deepcopy(parameters)
    clean_parameters["min_clone_cells"], clean_parameters["min_joint_cells"] = int(
        min_clone_cells
    ), int(min_joint_cells)
    audit = {
        "schema_version": _SUMMARY_SCHEMA,
        "parameters": clean_parameters,
        "sample_roster": roster.to_dict("records"),
        "clone_inventory": inventory.to_dict("records"),
        "table_sha256": _frame_digest(table),
        "samples_sha256": _frame_digest(sample_output),
        "cells_sha256": _frame_digest(cell_output),
        "clone_inventory_sha256": _frame_digest(clone_output),
        "obs_metadata_sha256": _digest(
            {
                "selectors": dict(zip(_SELECTORS, selected, strict=True)),
                "cells": cells.to_dict("records"),
            }
        ),
        "runtime_versions": _versions(),
        "scientific_validation": "NOT_EVALUATED",
        "provenance_verified": False,
        "independent_unit_inference": "not_performed",
        "numerical_implementation": {
            "association": "scipy.stats.contingency.association",
            "method": "cramer",
            "correction": False,
        },
        "rules": {
            "clone_namespace": "unit_local; measured cross-sample mapping is declared, not independently verified",
            "abundance_denominator": "all captured cells; unavailable if no accepted clone calls",
            "conditional_denominator": "jointly accepted clone/state cells within each clone",
            "unknowns": "retained in captured-cell denominator and cell audit; never combined as a biological clone",
            "association": "descriptive Cramer's V of jointly accepted cells; zero margins omitted only for this calculation",
            "claim_boundary": "No clone inference, phylogeny, selection, heritability, direction of state transition, patient P-value or causal inference",
        },
    }
    audit["summary_id"] = _digest(audit)
    return {
        "table": table,
        "samples": sample_output,
        "association": _finish(pd.DataFrame(association_rows)),
        "cells": cell_output,
        "clones": clone_output,
        "audit": audit,
    }


def _validate_bound_summary(table, samples, audit):
    if (
        not isinstance(audit, dict)
        or audit.get("schema_version") != _SUMMARY_SCHEMA
        or audit.get("scientific_validation") != "NOT_EVALUATED"
    ):
        raise ValueError("A compatible unmodified clone/state summary audit is required")
    if audit.get("summary_id") != _digest(
        {key: value for key, value in audit.items() if key != "summary_id"}
    ):
        raise ValueError("Summary audit content binding does not match")
    _validate_summary_parameters(audit.get("parameters"))
    for frame, columns, key in [
        (table, _TABLE_COLUMNS, "table_sha256"),
        (samples, _SAMPLES_COLUMNS, "samples_sha256"),
    ]:
        if not isinstance(frame, pd.DataFrame) or list(frame.columns) != columns:
            raise ValueError("Bound summary table schema does not match")
        if any(
            frame.attrs.get(key) != value for key, value in _ATTRS.items() if key in frame.attrs
        ):
            raise ValueError("Summary table attributes conflict with its scientific audit")
        if _frame_digest(frame) != audit.get(key):
            raise ValueError(f"Summary {key} content binding does not match")
    roster = _string_table(
        pd.DataFrame(audit.get("sample_roster", [])),
        ["sample_id", "unit_id", "visit_id", "status"],
        "bound sample roster",
    )
    inventory = _string_table(
        pd.DataFrame(audit.get("clone_inventory", [])),
        ["unit_id", "clone_id"],
        "bound clone inventory",
    )
    if (
        roster.sample_id.duplicated().any()
        or inventory.duplicated().any()
        or set(roster.unit_id) != set(inventory.unit_id)
    ):
        raise ValueError("Invalid bound roster or clone inventory")
    if (
        samples.sample_id.duplicated().any()
        or samples.sample_id.tolist() != roster.sample_id.tolist()
    ):
        raise ValueError("Summary samples disagree with its bound roster")
    for actual, declared in zip(samples.to_dict("records"), roster.to_dict("records"), strict=True):
        if (
            any(actual[key] != declared[key] for key in ["sample_id", "unit_id", "visit_id"])
            or actual["sample_status"] != declared["status"]
        ):
            raise ValueError("Summary sample identity disagrees with audit")
    expected = [
        (s.sample_id, s.unit_id, s.visit_id, c, state)
        for s in roster.itertuples(index=False)
        for c in inventory.loc[inventory.unit_id.eq(s.unit_id), "clone_id"]
        for state in audit["parameters"]["states"]
    ]
    if list(table.iloc[:, :5].itertuples(index=False, name=None)) != expected:
        raise ValueError("Summary does not contain the complete bound clone/state grid")
    for flag in ["eligible", "abundance_eligible"]:
        if any(not isinstance(value, (bool, np.bool_)) for value in table[flag]):
            raise ValueError("Bound eligibility fields must be booleans")
    for key in _COUNTS:
        if any(not _missing(value) and not _integer(value, 0) for value in table[key]):
            raise ValueError("Bound count columns require nonnegative integers or missing values")
    return roster, inventory


def _distribution(frame, states):
    if frame.state_id.tolist() != states or frame.state_id.duplicated().any():
        raise ValueError("Conditional distribution must contain every fixed state exactly once")
    values = frame.state_given_clone.tolist()
    if any(
        not isinstance(value, Real)
        or isinstance(value, (bool, np.bool_))
        or not np.isfinite(value)
        or value < 0
        for value in values
    ):
        raise ValueError("Conditional distribution must be finite and nonnegative")
    vector = np.asarray(values, dtype=float)
    if not np.isclose(vector.sum(), 1, rtol=0, atol=8 * len(states) * np.finfo(float).eps):
        raise ValueError(
            "Conditional distribution must sum to one before Jensen-Shannon calculation"
        )
    return vector


def compare_clone_states(table, samples, audit, *, contrasts, contrast_provenance) -> dict:
    """Describe explicit within-unit specimen differences from one bound summary.

    Conditional differences and base-2 Jensen-Shannon distance use full fixed
    state vectors. Assigned-clone-fraction changes have separate eligibility.
    Neither a directed contrast nor shared clone names establishes time, ancestry,
    selective fitness or a causal effect. All inputs and upstream history remain
    unchanged; stale, mixed or edited summary handoffs are rejected.
    """
    parameters = {"contrasts": contrasts, "contrast_provenance": contrast_provenance}
    _validate_comparison_parameters(parameters)
    roster, inventory = _validate_bound_summary(table, samples, audit)
    roster_map = roster.set_index("sample_id").to_dict("index")
    for contrast in contrasts:
        a, b = contrast["sample_from"], contrast["sample_to"]
        if (
            a not in roster_map
            or b not in roster_map
            or roster_map[a]["unit_id"] != roster_map[b]["unit_id"]
        ):
            raise ValueError("Contrast endpoints must be declared samples in the same unit")
    state_rows, clone_rows, contrast_rows = [], [], []
    states = audit["parameters"]["states"]
    for contrast in contrasts:
        a, b = contrast["sample_from"], contrast["sample_to"]
        unit = roster_map[a]["unit_id"]
        base = {
            **contrast,
            "unit_id": unit,
            "visit_from": roster_map[a]["visit_id"],
            "visit_to": roster_map[b]["visit_id"],
        }
        unit_clones = inventory.loc[inventory.unit_id.eq(unit), "clone_id"]
        nconditional, nabundance = 0, 0
        for clone in unit_clones:
            left = table.loc[table.sample_id.eq(a) & table.clone_id.eq(clone)]
            right = table.loc[table.sample_id.eq(b) & table.clone_id.eq(clone)]
            if left.state_id.tolist() != states or right.state_id.tolist() != states:
                raise ValueError("Comparison is missing a declared state")
            first, second = left.iloc[0], right.iloc[0]
            eligible = bool(left.eligible.all() and right.eligible.all())
            abundance = bool(left.abundance_eligible.all() and right.abundance_eligible.all())
            distance = np.nan
            if eligible:
                p, q = _distribution(left, states), _distribution(right, states)
                distance = float(jensenshannon(p, q, base=2))
                if not np.isfinite(distance) or not 0 <= distance <= 1 + 1e-12:
                    raise ValueError("SciPy returned an invalid Jensen-Shannon distance")
            nconditional += int(eligible)
            nabundance += int(abundance)
            shared = {
                **base,
                "clone_id": clone,
                "eligible": eligible,
                "abundance_eligible": abundance,
                "status": "measured" if eligible else "unavailable",
                "reason": None if eligible else "conditional_endpoint_unavailable",
                "status_from": first.status,
                "status_to": second.status,
                "reason_from": first.reason,
                "reason_to": second.reason,
                "assigned_clone_fraction_from": first.assigned_clone_fraction,
                "assigned_clone_fraction_to": second.assigned_clone_fraction,
                "delta_assigned_clone_fraction": (
                    float(second.assigned_clone_fraction - first.assigned_clone_fraction)
                    if abundance
                    else np.nan
                ),
            }
            for key in _SAMPLE_COUNTS + _CLONE_COUNTS:
                shared[f"{key}_from"], shared[f"{key}_to"] = first[key], second[key]
            clone_rows.append({**shared, "js_distance": distance})
            for lhs, rhs in zip(left.to_dict("records"), right.to_dict("records"), strict=True):
                state_rows.append(
                    {
                        **shared,
                        "state_id": lhs["state_id"],
                        "n_clone_state_from": lhs["n_clone_state"],
                        "n_clone_state_to": rhs["n_clone_state"],
                        "state_given_clone_from": lhs["state_given_clone"],
                        "state_given_clone_to": rhs["state_given_clone"],
                        "delta_state_given_clone": (
                            float(rhs["state_given_clone"] - lhs["state_given_clone"])
                            if eligible
                            else np.nan
                        ),
                    }
                )
        contrast_rows.append(
            {
                **base,
                "n_clones_expected": len(unit_clones),
                "n_clones_evaluable": nconditional,
                "n_clones_abundance_evaluable": nabundance,
                "n_states_declared": len(states),
                "status": (
                    "measured"
                    if nconditional == len(unit_clones)
                    else "partial" if nconditional or nabundance else "unavailable"
                ),
                "reason": (
                    None if nconditional == len(unit_clones) else "incomplete_endpoint_coverage"
                ),
            }
        )
    state_output = _finish(pd.DataFrame(state_rows), _COMPARISON_SCHEMA)
    clone_output = _finish(pd.DataFrame(clone_rows), _COMPARISON_SCHEMA)
    contrast_output = _finish(pd.DataFrame(contrast_rows), _COMPARISON_SCHEMA)
    result_audit = {
        "schema_version": _COMPARISON_SCHEMA,
        "parameters": deepcopy(parameters),
        "upstream_summary_id": audit["summary_id"],
        "upstream_table_sha256": audit["table_sha256"],
        "upstream_samples_sha256": audit["samples_sha256"],
        "upstream_parameters": deepcopy(audit["parameters"]),
        "states": list(states),
        "table_sha256": _frame_digest(state_output),
        "clones_sha256": _frame_digest(clone_output),
        "contrasts_sha256": _frame_digest(contrast_output),
        "runtime_versions": _versions(),
        "scientific_validation": "NOT_EVALUATED",
        "independent_unit_inference": "not_performed",
        "numerical_implementation": {
            "distance": "scipy.spatial.distance.jensenshannon",
            "base": 2,
            "quantity": "distance_not_divergence",
            "difference": "to_minus_from",
        },
        "claim_boundary": "Descriptive observed specimen differences only; no temporal order, ancestry, absolute expansion, selection or causal state transition",
    }
    result_audit["comparison_id"] = _digest(result_audit)
    return {
        "table": state_output,
        "clones": clone_output,
        "contrasts": contrast_output,
        "audit": result_audit,
    }
