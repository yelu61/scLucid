"""Exploratory cross-patient associations and frozen-pair external validation.

Inputs are independently constructed patient-level features, not pooled cells.
CLR association is denominator-dependent and is not functional communication.
"""

from __future__ import annotations

from itertools import combinations

import numpy as np
import pandas as pd
from scipy.stats import t as student_t
from statsmodels.stats.multitest import multipletests

__all__ = ["analyze_ecosystem_covariation", "validate_ecosystem_covariation"]


def _design(frame, covariates):
    columns = [np.ones((len(frame), 1))]
    for name in covariates:
        values = frame[name]
        if pd.api.types.is_numeric_dtype(values.dtype) and not pd.api.types.is_bool_dtype(
            values.dtype
        ):
            x = values.to_numpy(dtype=float)
            if not np.isfinite(x).all() or np.std(x) == 0:
                raise ValueError("constant_or_nonfinite_covariate")
            columns.append(((x - x.mean()) / x.std())[:, None])
        else:
            encoded = pd.get_dummies(values.astype(str), drop_first=True, dtype=float)
            if encoded.shape[1] == 0:
                raise ValueError("constant_covariate")
            columns.append(encoded.to_numpy())
    design = np.column_stack(columns)
    if np.linalg.matrix_rank(design) < design.shape[1]:
        raise ValueError("rank_deficient_adjustment")
    return design


def _partial_correlation(frame, first, second, covariates):
    design = _design(frame, covariates)
    values = frame[[first, second]].to_numpy(dtype=float)
    residual = values - design @ np.linalg.lstsq(design, values, rcond=None)[0]
    norms = np.linalg.norm(residual, axis=0)
    if (norms <= 1e-12 * np.maximum(1, np.linalg.norm(values, axis=0))).any():
        raise ValueError("constant_residual")
    df = len(frame) - design.shape[1] - 1
    if df < 1:
        raise ValueError("insufficient_residual_degrees_of_freedom")
    r = float(np.clip(np.dot(residual[:, 0], residual[:, 1]) / np.prod(norms), -1, 1))
    statistic = abs(r) * np.sqrt(df / max(1 - r * r, np.finfo(float).eps))
    return r, float(2 * student_t.sf(statistic, df)), df


def analyze_ecosystem_covariation(
    table: pd.DataFrame,
    *,
    unit_col: str,
    feature_cols: list[str],
    feature_definition: str,
    feature_scale: str,
    covariates: list[str] | None = None,
    pairs: list[tuple[str, str]] | None = None,
    min_units: int = 6,
    n_bootstrap: int = 200,
    random_state: int = 42,
) -> dict:
    """Pearson/partial Pearson edges with unit bootstrap and BH-adjusted p-values.

    Exactly one row per independent unit is required. Features must already be
    on a declared scale (``clr``, ``program_score`` or
    ``program_usage_fraction``). Usage fractions are compositional expression
    activities, not gene-set scores or cell-type abundances. ``feature_definition``
    must version the gene sets, annotation and/or CLR population denominator.
    Numeric covariates are continuous; categories/booleans/strings are factors.
    P-values assume the linear correlation model; bootstrap percentile bounds
    describe resampling stability, not causal evidence or module membership.
    NaN features use pairwise complete cases, which are reported per edge.
    """
    covariates = list(covariates or [])
    if (
        feature_scale not in {"clr", "program_score", "program_usage_fraction"}
        or not isinstance(feature_definition, str)
        or not feature_definition.strip()
    ):
        raise ValueError(
            "Declare feature_scale (clr/program_score/program_usage_fraction) and a versioned feature_definition"
        )
    if len(feature_cols) < 2 or len(set(feature_cols)) != len(feature_cols):
        raise ValueError("At least two unique features are required")
    if (
        len(set(covariates)) != len(covariates)
        or set(feature_cols) & {unit_col, *covariates}
        or unit_col in covariates
    ):
        raise ValueError("Unit, feature and covariate roles must be distinct")
    if not isinstance(min_units, int) or min_units < 4:
        raise ValueError("min_units must be at least four")
    if not isinstance(n_bootstrap, int) or (n_bootstrap != 0 and n_bootstrap < 20):
        raise ValueError("Use zero or at least 20 bootstrap replicates")
    frame = table[[unit_col, *feature_cols, *covariates]].copy()
    metadata = frame[[unit_col, *covariates]]
    if (
        frame.empty
        or metadata.isna().any().any()
        or metadata.astype(str).apply(lambda x: x.str.strip().eq("")).any().any()
    ):
        raise ValueError("Complete nonempty independent-unit and covariate metadata required")
    if frame[unit_col].astype(str).duplicated().any():
        raise ValueError("Exactly one observation per independent unit is required")
    for name in feature_cols:
        frame[name] = pd.to_numeric(frame[name], errors="raise").astype(float)
        if np.isinf(frame[name]).any():
            raise ValueError("Feature values may be missing but cannot be infinite")
        if feature_scale == "program_usage_fraction" and (
            (frame[name] < 0).any() or (frame[name] > 1).any()
        ):
            raise ValueError("Program usage fractions must lie in [0, 1] or be missing")
    for name in covariates:
        if (
            pd.api.types.is_numeric_dtype(frame[name].dtype)
            and not np.isfinite(frame[name].to_numpy(dtype=float)).all()
        ):
            raise ValueError("Numeric covariates must be finite")
    tested = list(combinations(feature_cols, 2)) if pairs is None else list(map(tuple, pairs))
    if not tested or any(
        len(pair) != 2 or pair[0] == pair[1] or not set(pair).issubset(feature_cols)
        for pair in tested
    ):
        raise ValueError("Provide nonempty pairs of different declared features")
    if len({frozenset(pair) for pair in tested}) != len(tested):
        raise ValueError("Duplicate or reversed feature pairs")
    rng = np.random.default_rng(random_state)
    rows = []
    for first, second in tested:
        block = frame.dropna(subset=[first, second])
        row = {
            "feature1": first,
            "feature2": second,
            "n_units": len(block),
            "n_missing": len(frame) - len(block),
            "effect": np.nan,
            "p_value": np.nan,
            "q_value": np.nan,
            "degrees_of_freedom": np.nan,
            "ci_low": np.nan,
            "ci_high": np.nan,
            "bootstrap_valid": 0,
            "bootstrap_requested": n_bootstrap,
            "bootstrap_sign_agreement": np.nan,
            "status": "ok",
            "reason": "",
        }
        try:
            if len(block) < min_units:
                raise ValueError("insufficient_units")
            row["effect"], row["p_value"], row["degrees_of_freedom"] = _partial_correlation(
                block, first, second, covariates
            )
        except ValueError as exc:
            row.update(status="not_estimable", reason=str(exc))
        estimates = []
        if row["status"] == "ok":
            for _ in range(n_bootstrap):
                bootstrap = block.iloc[rng.integers(0, len(block), len(block))]
                try:
                    estimates.append(_partial_correlation(bootstrap, first, second, covariates)[0])
                except ValueError:
                    continue
            row["bootstrap_valid"] = len(estimates)
            if n_bootstrap and len(estimates) >= max(20, int(np.ceil(0.8 * n_bootstrap))):
                row["ci_low"], row["ci_high"] = np.quantile(estimates, [0.025, 0.975])
                if row["effect"] != 0:
                    row["bootstrap_sign_agreement"] = float(
                        (np.sign(estimates) == np.sign(row["effect"])).mean()
                    )
        rows.append(row)
    edges = pd.DataFrame(rows)
    valid = edges.p_value.notna()
    if valid.any():
        edges.loc[valid, "q_value"] = multipletests(edges.loc[valid, "p_value"], method="fdr_bh")[1]
    settings = dict(
        unit_col=unit_col,
        feature_cols=list(feature_cols),
        covariates=covariates,
        feature_definition=feature_definition,
        feature_scale=feature_scale,
        min_units=min_units,
        covariate_types={
            name: (
                "continuous"
                if pd.api.types.is_numeric_dtype(frame[name].dtype)
                and not pd.api.types.is_bool_dtype(frame[name].dtype)
                else "categorical"
            )
            for name in covariates
        },
        n_bootstrap=n_bootstrap,
        random_state=random_state,
        pairs=tested,
        method="partial_pearson" if covariates else "pearson",
        multiplicity_family="all estimable declared pairs in this call",
        claim_boundary="Cross-unit association; not functional cooperation, spatial proximity or communication",
    )
    return {"edges": edges, "features": frame, "settings": settings}


def validate_ecosystem_covariation(
    discovery: dict,
    validation_table: pd.DataFrame,
    *,
    feature_definition: str,
) -> dict:
    """Evaluate the unchanged discovery pair list on disjoint independent units.

    Definitions, covariates and analysis settings are frozen. Unit IDs must be
    globally harmonized; absence of matching strings alone does not prove the
    underlying patients/cohorts are independent. No tuning on validation data.
    """
    settings = discovery["settings"]
    if feature_definition != settings["feature_definition"]:
        raise ValueError("Feature definition differs from discovery")
    for name, expected_type in settings["covariate_types"].items():
        actual_type = (
            "continuous"
            if pd.api.types.is_numeric_dtype(validation_table[name].dtype)
            and not pd.api.types.is_bool_dtype(validation_table[name].dtype)
            else "categorical"
        )
        if actual_type != expected_type:
            raise ValueError(f"Covariate type differs from discovery: {name}")
    unit = settings["unit_col"]
    if set(discovery["features"][unit].astype(str)) & set(validation_table[unit].astype(str)):
        raise ValueError("Discovery and validation independent units overlap")
    actual_pairs = list(
        discovery["edges"][["feature1", "feature2"]].itertuples(index=False, name=None)
    )
    if actual_pairs != list(map(tuple, settings["pairs"])):
        raise ValueError("Discovery edge list changed; validate the frozen family")
    kwargs = {
        key: settings[key]
        for key in (
            "unit_col",
            "feature_cols",
            "feature_scale",
            "covariates",
            "pairs",
            "min_units",
            "n_bootstrap",
            "random_state",
        )
    }
    validation = analyze_ecosystem_covariation(
        validation_table, feature_definition=feature_definition, **kwargs
    )
    compared = discovery["edges"].merge(
        validation["edges"],
        on=["feature1", "feature2"],
        suffixes=("_discovery", "_validation"),
        validate="one_to_one",
    )
    comparable = compared.status_discovery.eq("ok") & compared.status_validation.eq("ok")
    compared["direction_reproduced"] = pd.Series(pd.NA, index=compared.index, dtype="boolean")
    compared.loc[comparable, "direction_reproduced"] = np.sign(
        compared.loc[comparable, "effect_discovery"]
    ) == np.sign(compared.loc[comparable, "effect_validation"])
    validation["comparison"] = compared
    return validation
