"""Patient-level outcome tasks with bound measurement and cohort provenance."""

from copy import deepcopy


def validate_outcome_bindings(task, tasks):
    """Keep related output ports together and preserve the declared feature role."""
    name = task["adapter"]
    if name not in {"outcome_cohort", "program_outcome_cohort", "outcome_association"}:
        return
    parameters = task["parameters"]
    review = task["review"]
    if not isinstance(review, dict):
        raise ValueError("Q17 requires an object-shaped measurement review")
    if name in {"outcome_cohort", "program_outcome_cohort"}:
        if parameters["measurement"] != review.get("measurement"):
            raise ValueError("Cohort parameter and review measurement declarations disagree")
    if name == "program_outcome_cohort":
        bindings = [
            ("table", "table"),
            ("coverage", "coverage"),
            ("measurement_source", "measurement"),
        ]
        parent_ids = set()
        for port, output in bindings:
            binding = task["inputs"][port]
            if (
                not isinstance(binding, dict)
                or set(binding) != {"task", "output"}
                or binding["output"] != output
            ):
                raise ValueError(
                    "Program table/coverage/measurement must bind exact ports of one program_features task"
                )
            parent_ids.add(binding["task"])
        if len(parent_ids) != 1 or tasks[next(iter(parent_ids))]["adapter"] != "program_features":
            raise ValueError("Program handoff requires one program_features producer")
    if name == "outcome_association":
        bindings = task["inputs"]
        for port in ("cohort", "audit"):
            value = bindings[port]
            if (
                not isinstance(value, dict)
                or set(value) != {"task", "output"}
                or value["output"] != port
            ):
                raise ValueError(
                    "Outcome model must bind the cohort and audit of a preparation task"
                )
        if bindings["cohort"]["task"] != bindings["audit"]["task"]:
            raise ValueError("Outcome cohort and audit must come from the same producer")
        parent = tasks[bindings["cohort"]["task"]]
        if parent["adapter"] not in {"outcome_cohort", "program_outcome_cohort"}:
            raise ValueError("Outcome model requires an audited cohort preparation task")
        prepared = parent["parameters"]
        if parameters["unit_key"] != prepared["unit_key"]:
            raise ValueError("Outcome model changed the independent unit key")
        if parameters["measurement_timing"]["index_definition"] != prepared["index_definition"]:
            raise ValueError("Outcome model changed the cohort index definition")
        if not set(parameters["features"]).issubset(f["name"] for f in prepared["feature_specs"]):
            raise ValueError("Outcome features must be declared cohort measurements")
        outcome = parameters["outcome"]
        clinical_fields = (
            {outcome["time"], outcome["event"]}
            if outcome["kind"] == "survival"
            else {outcome["column"]}
        )
        clinical_fields.update(parameters["covariates"]["numeric"])
        clinical_fields.update(parameters["covariates"]["categorical"])
        if not clinical_fields.issubset(prepared["clinical_columns"]):
            raise ValueError("Outcome and covariates must be declared cohort clinical_columns")


def _validate_cohort(parameters):
    from ..analysis.outcome_cohort import _validate_parameters

    _validate_parameters(**parameters)


def _validate_fixed_cohort(parameters):
    _validate_cohort(parameters)
    if parameters["measurement"]["origin"] != "external_fixed":
        raise ValueError("Discovered programs require the program_outcome_cohort handoff")


def _validate_program_cohort(parameters):
    _validate_cohort(parameters)
    if parameters["measurement"]["origin"] != "frozen_discovery":
        raise ValueError("Program cohorts must retain frozen_discovery measurement origin")


def _validate_model(parameters):
    from ..analysis.outcomes import _validate_parameters

    _validate_parameters(**parameters)


def _outcome_cohort(
    table,
    clinical,
    *,
    sample_key,
    unit_key,
    index_sample_key,
    population_key,
    feature_specs,
    clinical_columns,
    alignment,
    index_definition,
    measurement,
):
    from ..analysis.outcome_cohort import prepare_outcome_cohort

    if measurement["origin"] != "external_fixed":
        raise ValueError("Program measurement tables require their bound coverage and metadata")
    if any(c in table for c in ("definition_id", "feature_definition")):
        raise ValueError("Frozen feature tables require program_outcome_cohort")
    return prepare_outcome_cohort(
        table,
        clinical,
        sample_key=sample_key,
        unit_key=unit_key,
        index_sample_key=index_sample_key,
        population_key=population_key,
        feature_specs=feature_specs,
        clinical_columns=clinical_columns,
        alignment=alignment,
        index_definition=index_definition,
        measurement=measurement,
    )


def _program_outcome_cohort(
    table,
    clinical,
    coverage,
    measurement_source,
    *,
    sample_key,
    unit_key,
    index_sample_key,
    population_key,
    feature_specs,
    clinical_columns,
    alignment,
    index_definition,
    measurement,
):
    from ..analysis.outcome_cohort import prepare_outcome_cohort

    if not isinstance(measurement_source, dict) or not measurement_source:
        raise ValueError("Program handoff requires actual measurement metadata")
    if table.attrs.get("measurement") != measurement_source:
        raise ValueError("Program table and actual measurement metadata disagree")
    return prepare_outcome_cohort(
        table,
        clinical,
        sample_key=sample_key,
        unit_key=unit_key,
        index_sample_key=index_sample_key,
        population_key=population_key,
        feature_specs=feature_specs,
        clinical_columns=clinical_columns,
        alignment=alignment,
        index_definition=index_definition,
        measurement=measurement,
        coverage=coverage,
    )


def _outcome_association(
    cohort,
    audit,
    *,
    unit_key,
    features,
    outcome,
    covariates,
    feature_scales,
    min_units,
    min_events,
    missing_policy,
    family_id,
    measurement_timing,
    maxiter,
    tolerance,
):
    from ..analysis.outcomes import analyze_outcomes

    if not isinstance(audit, dict):
        raise ValueError("Outcome association requires a cohort preparation audit")
    for field in ("measurement", "source_measurement", "index_definition"):
        if field not in cohort.attrs or cohort.attrs[field] != audit.get(field):
            raise ValueError(f"Cohort and preparation audit disagree: {field}")
    if measurement_timing["index_definition"] != audit["index_definition"]:
        raise ValueError("Model timing does not use the declared cohort index definition")
    result = analyze_outcomes(
        cohort,
        unit_key=unit_key,
        features=features,
        outcome=outcome,
        covariates=covariates,
        feature_scales=feature_scales,
        min_units=min_units,
        min_events=min_events,
        missing_policy=missing_policy,
        family_id=family_id,
        measurement_timing=measurement_timing,
        maxiter=maxiter,
        tolerance=tolerance,
    )
    result["audit"]["cohort_preparation"] = deepcopy(audit)
    for value in result.values():
        if hasattr(value, "attrs"):
            value.attrs.update(deepcopy(cohort.attrs))
    return result


def outcome_adapters(builder):
    cohort_outputs = {"cohort": "table", "selection": "table", "coverage": "table", "audit": "json"}
    limitations = [
        "One explicitly selected baseline sample per independent unit; no implicit visit aggregation or substitution.",
        "Measurement origin, timing and index selection are declarations, not independent validation.",
    ]
    return {
        "outcome_cohort": builder(
            ["Q17"],
            {"table": "table", "clinical": "table"},
            cohort_outputs,
            _outcome_cohort,
            limitations,
            parameter_validator=_validate_fixed_cohort,
        ),
        "program_outcome_cohort": builder(
            ["Q17"],
            {
                "table": "table",
                "clinical": "table",
                "coverage": "table",
                "measurement_source": "json",
            },
            cohort_outputs,
            _program_outcome_cohort,
            limitations,
            parameter_validator=_validate_program_cohort,
        ),
        "outcome_association": builder(
            ["Q17"],
            {"cohort": "table", "audit": "json"},
            {"table": "table", "participants": "table", "audit": "json"},
            _outcome_association,
            [
                "Prespecified adjusted baseline association only; no prediction performance, causal effect or clinical utility claim.",
                "Complete-case Wald inference does not establish model assumptions, independent censoring or clinical timing validity.",
            ],
            parameter_validator=_validate_model,
            distributions=("statsmodels",),
        ),
    }
