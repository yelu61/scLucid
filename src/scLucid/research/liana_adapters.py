"""Q13 execution through explicitly named LIANA method implementations."""


def _validate(parameters):
    from ..tools.liana import _validate_parameters

    _validate_parameters(parameters)


def _environment(parameters):
    from ..tools.liana import probe_liana_environment

    return probe_liana_environment(parameters)


def _liana_interactions(
    data,
    resource,
    samples,
    *,
    method,
    sample_key,
    unit_key,
    groupby,
    layer,
    populations,
    pairs,
    expr_prop,
    min_cells,
    n_permutations,
    random_state,
    expression_provenance,
    resource_provenance,
):
    from ..tools.liana import run_liana_sample_interactions

    return run_liana_sample_interactions(
        data,
        resource,
        samples,
        method=method,
        sample_key=sample_key,
        unit_key=unit_key,
        groupby=groupby,
        layer=layer,
        populations=populations,
        pairs=pairs,
        expr_prop=expr_prop,
        min_cells=min_cells,
        n_permutations=n_permutations,
        random_state=random_state,
        expression_provenance=expression_provenance,
        resource_provenance=resource_provenance,
    )


def liana_adapters(builder):
    return {
        "liana_interactions": builder(
            ["Q13"],
            {"data": "h5ad", "resource": "table", "samples": "table"},
            {
                "table": "table",
                "native": "table",
                "samples": "table",
                "units": "table",
                "resource": "table",
                "audit": "json",
            },
            _liana_interactions,
            [
                "LIANA implementations of CellPhoneDB or Connectome on each sample; not the original external CLIs.",
                "Expression/resource candidates and native within-sample diagnostics do not establish signaling, patient-level differences, causal effects or clinical utility.",
                "All declared sample/pair/resource rows remain visible; missing coverage and repeated specimens are not independent patients.",
            ],
            parameter_validator=_validate,
            distributions=("liana", "scanpy", "numba"),
            environment_probe=_environment,
        )
    }
