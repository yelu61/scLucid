"""Standalone Q03 adapters without a Q06 state-score dependency."""

from __future__ import annotations


def _composition_features(
    data,
    *,
    sample_col,
    population_col,
    metadata_cols,
    pseudocount,
    denominator,
):
    from ..analysis.composition import build_composition_features

    return {
        "table": build_composition_features(
            data,
            sample_col=sample_col,
            population_col=population_col,
            metadata_cols=metadata_cols,
            pseudocount=pseudocount,
            denominator=denominator,
        )
    }


def _composition_comparison(
    table,
    *,
    sample_col,
    population_col,
    condition_col,
    contrasts,
    experimental_unit_col,
    method,
    min_samples_per_condition,
    pairing_col=None,
):
    from ..analysis.composition import compare_composition_features

    return {
        "table": compare_composition_features(
            table,
            sample_col=sample_col,
            population_col=population_col,
            condition_col=condition_col,
            contrasts=contrasts,
            experimental_unit_col=experimental_unit_col,
            method=method,
            min_samples_per_condition=min_samples_per_condition,
            pairing_col=pairing_col,
        )
    }


def composition_adapters(builder):
    """Build the two bounded Q03-only adapters with explicit scientific settings."""
    return {
        "composition_features": builder(
            ["Q03"],
            {"data": "h5ad"},
            {"table": "table"},
            _composition_features,
            [
                "Fixed observed population universe and captured-cell denominator; no absolute tissue abundance."
            ],
            obs_only=True,
        ),
        "composition_comparison": builder(
            ["Q03"],
            {"table": "table"},
            {"table": "table"},
            _composition_comparison,
            [
                "Composition-only BH family; explicit independent units and Welch/paired t, no state or interaction model."
            ],
        ),
    }
