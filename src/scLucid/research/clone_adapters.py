"""Measured clone/state evidence with explicit review and same-producer handoffs."""


def validate_clone_annotations(task):
    """New labels must carry their own status and evidence into the task."""
    if task["adapter"] != "clone_state_summary":
        return
    parameters = task["parameters"]
    if not isinstance(parameters, dict):
        return
    selected = parameters.get("annotation_columns")
    if not isinstance(selected, list):
        return  # The ordinary adapter contract reports malformed declarations.
    selected = set(selected)
    for prefix in ("clone", "state"):
        trio = {
            parameters.get(f"{prefix}_{field}") for field in ("key", "status_key", "evidence_key")
        }
        if selected & trio and not trio.issubset(selected):
            raise ValueError(f"The {prefix} label/status/evidence trio must be selected together")


def validate_clone_bindings(task, tasks):
    """The comparison consumes exactly one audited Q10 summary producer."""
    if task["adapter"] != "clone_state_comparison":
        return
    parents = set()
    for port in ("table", "samples", "audit"):
        binding = task["inputs"][port]
        if (
            not isinstance(binding, dict)
            or set(binding) != {"task", "output"}
            or binding["output"] != port
        ):
            raise ValueError(
                "Clone comparison requires the exact table/samples/audit ports of one clone_state_summary task"
            )
        parents.add(binding["task"])
    if len(parents) != 1 or tasks[next(iter(parents))]["adapter"] != "clone_state_summary":
        raise ValueError("Clone comparison requires one clone_state_summary producer")


def _validate_summary(parameters):
    from ..tumor.clone_states import _validate_summary_parameters

    _validate_summary_parameters(parameters)


def _validate_comparison(parameters):
    from ..tumor.clone_states import _validate_comparison_parameters

    _validate_comparison_parameters(parameters)


def _clone_state_summary(
    data,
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
):
    from ..tumor.clone_states import summarize_clone_states

    return summarize_clone_states(
        data,
        samples,
        clone_inventory,
        sample_key=sample_key,
        unit_key=unit_key,
        clone_key=clone_key,
        clone_status_key=clone_status_key,
        clone_evidence_key=clone_evidence_key,
        state_key=state_key,
        state_status_key=state_status_key,
        state_evidence_key=state_evidence_key,
        states=states,
        min_clone_cells=min_clone_cells,
        min_joint_cells=min_joint_cells,
        clone_provenance=clone_provenance,
        state_provenance=state_provenance,
    )


def _clone_state_comparison(table, samples, audit, *, contrasts, contrast_provenance):
    from ..tumor.clone_states import compare_clone_states

    return compare_clone_states(
        table, samples, audit, contrasts=contrasts, contrast_provenance=contrast_provenance
    )


def clone_adapters(builder):
    return {
        "clone_state_summary": builder(
            ["Q10"],
            {"data": "h5ad", "samples": "table", "clone_inventory": "table"},
            {
                "table": "table",
                "samples": "table",
                "association": "table",
                "cells": "table",
                "clones": "table",
                "audit": "json",
            },
            _clone_state_summary,
            [
                "Fixed measured clone assignments and reviewed states remain declared evidence; no clone calling, verified ancestry or automatic malignancy inference.",
                "Complete sample-local counts, conditional distributions and descriptive Cramer's V; no cell-level P value or pooling repeated specimens as independent patients.",
            ],
            obs_only=True,
            parameter_validator=_validate_summary,
        ),
        "clone_state_comparison": builder(
            ["Q10"],
            {"table": "table", "samples": "table", "audit": "json"},
            {"table": "table", "clones": "table", "contrasts": "table", "audit": "json"},
            _clone_state_comparison,
            [
                "Explicit within-unit sample contrasts over one bound summary; no cross-patient clone matching or automatic visit aggregation.",
                "Assigned abundance and conditional-state changes have separate coverage; Jensen-Shannon distance does not establish selection, lineage transitions or causal treatment effects.",
            ],
            parameter_validator=_validate_comparison,
        ),
    }
