"""Q08 fixed-prior activity over one audited sample/population profile producer."""


def validate_regulator_bindings(task, tasks):
    """Reject mixed, substituted or external profile ports during planning."""
    if task["adapter"] != "regulator_activity":
        return
    parents = set()
    for port in ("profiles", "observations", "genes", "audit"):
        binding = task["inputs"][port]
        if (
            not isinstance(binding, dict)
            or set(binding) != {"task", "output"}
            or binding["output"] != port
        ):
            raise ValueError("Activity requires exact ports from one regulator_profiles task")
        parents.add(binding["task"])
    if (
        len(parents) != 1
        or tasks.get(next(iter(parents)), {}).get("adapter") != "regulator_profiles"
    ):
        raise ValueError("Activity requires one regulator_profiles producer")


def _validate_profiles(parameters):
    from ..tools.regulators import _validate_profile_parameters

    _validate_profile_parameters(parameters)


def _validate_activity(parameters):
    from ..tools.regulators import _validate_activity_parameters

    _validate_activity_parameters(parameters)


def _environment(parameters):
    from ..tools.regulators import probe_regulator_environment

    return probe_regulator_environment(parameters)


def _regulator_profiles(
    data,
    samples,
    *,
    sample_key,
    unit_key,
    groupby,
    populations,
    layer,
    min_cells,
    expression_provenance,
    population_provenance,
):
    from ..tools.regulators import prepare_regulator_profiles

    return prepare_regulator_profiles(
        data,
        samples,
        sample_key=sample_key,
        unit_key=unit_key,
        groupby=groupby,
        populations=populations,
        layer=layer,
        min_cells=min_cells,
        expression_provenance=expression_provenance,
        population_provenance=population_provenance,
    )


def _regulator_activity(
    profiles,
    observations,
    genes,
    audit,
    resource,
    *,
    method,
    min_targets,
    resource_provenance,
):
    from ..tools.regulators import run_regulator_activity

    return run_regulator_activity(
        profiles,
        observations,
        genes,
        audit,
        resource,
        method=method,
        min_targets=min_targets,
        resource_provenance=resource_provenance,
    )


def regulator_adapters(builder):
    return {
        "regulator_profiles": builder(
            ["Q08"],
            {"data": "h5ad", "samples": "table"},
            {"profiles": "table", "observations": "table", "genes": "table", "audit": "json"},
            _regulator_profiles,
            [
                "Arithmetic mean of selected log1p expression per declared sample/population; not mean per-cell activity or a differential-expression contrast.",
                "Complete declared coverage and all measured genes are retained; population/normalization provenance is declared, not independently verified.",
            ],
            parameter_validator=_validate_profiles,
        ),
        "regulator_activity": builder(
            ["Q08"],
            {
                "profiles": "table",
                "observations": "table",
                "genes": "table",
                "audit": "json",
                "resource": "table",
            },
            {
                "table": "table",
                "sample_table": "table",
                "observations": "table",
                "regulators": "table",
                "resource": "table",
                "audit": "json",
            },
            _regulator_activity,
            [
                "Real decoupler ULM/MLM with a fixed signed TF-target prior; not new regulatory edges or causal TF discovery.",
                "Native gene-model P values differ in multiplicity handling and are not independent-unit differential P values.",
                "Complete regulator/observation coverage, missing values and the full measured gene background are retained.",
            ],
            parameter_validator=_validate_activity,
            distributions=("decoupler", "numba", "llvmlite"),
            environment_probe=_environment,
        ),
    }
