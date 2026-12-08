"""Section-aware Q12 execution over explicitly selected metadata and coordinates."""


def _validate(parameters):
    from ..tools.spatial.organization import _validate_parameters

    _validate_parameters(parameters)


def _spatial_organization(
    data,
    *,
    features,
    section_key,
    sample_key,
    unit_key,
    spatial_key,
    coordinate_unit,
    graph,
    mode,
    n_permutations,
    random_state,
    alternative,
    missing_policy,
    min_observations,
    max_missing_fraction,
    feature_provenance,
):
    from ..tools.spatial.organization import summarize_spatial_organization

    return summarize_spatial_organization(
        data,
        features=features,
        section_key=section_key,
        sample_key=sample_key,
        unit_key=unit_key,
        spatial_key=spatial_key,
        coordinate_unit=coordinate_unit,
        graph=graph,
        mode=mode,
        n_permutations=n_permutations,
        random_state=random_state,
        alternative=alternative,
        missing_policy=missing_policy,
        min_observations=min_observations,
        max_missing_fraction=max_missing_fraction,
        feature_provenance=feature_provenance,
    )


def spatial_adapters(builder):
    return {
        "spatial_organization": builder(
            ["Q12"],
            {"data": "h5ad"},
            {
                "table": "table",
                "sections": "table",
                "units": "table",
                "edges": "table",
                "audit": "json",
            },
            _spatial_organization,
            [
                "Within-section feature autocorrelation under a declared exchangeability null; "
                "not patient-level condition inference, spatial interaction, or causal mechanism.",
                "Retained sections and independent-unit support do not make fields of view independent patients.",
            ],
            obs_only=True,
            obsm_parameters=("spatial_key",),
            distributions=("scikit-learn", "h5py"),
            parameter_validator=_validate,
        )
    }
