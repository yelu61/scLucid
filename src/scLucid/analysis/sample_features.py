"""Patient-level research tables composed from existing proportion/score APIs.

Abundance is relative to all cells in the supplied object. State means remain
missing for absent populations; no abundance change is interpreted as a state
change. Statistical comparisons reuse the sample-score inference contract.
"""

from __future__ import annotations

import json
from numbers import Integral, Real

import numpy as np
import pandas as pd
from anndata import AnnData

from .proportion.stats import composition_transform, compute_celltype_proportion
from .scoring import compare_sample_scores, summarize_sample_scores

__all__ = [
    "build_population_features",
    "compare_population_features",
    "leave_one_unit_out_scores",
    "compare_paired_changes",
]


def _complete(frame: pd.DataFrame, columns: list[str]) -> None:
    selected = frame[columns]
    if (
        selected.empty
        or selected.isna().any().any()
        or selected.astype(str).apply(lambda col: col.str.strip().eq("")).any().any()
    ):
        raise ValueError(f"Complete nonempty metadata required: {columns}")


def _numeric_scores(frame: pd.DataFrame, score_keys: list[str]) -> None:
    """Normalize numeric state columns while preserving genuinely missing values."""
    for key in score_keys:
        try:
            if frame[key].map(lambda value: isinstance(value, str) and not value.strip()).any():
                raise ValueError("empty score string")
            frame[key] = pd.to_numeric(frame[key], errors="raise").to_numpy(
                dtype=float, na_value=np.nan
            )
        except (TypeError, ValueError) as exc:
            raise ValueError(f"State score {key!r} must be numeric or missing") from exc


def _validate_population_table(
    frame: pd.DataFrame, *, sample_col: str, population_col: str,
) -> None:
    """Validate persisted abundance definitions without reconstructing missing rows."""
    provenance = {"population_universe", "state_min_cells"}
    if not provenance.issubset(frame.columns):
        raise ValueError(
            "Population feature provenance is missing; rebuild with build_population_features "
            "before comparison (CSV must retain population_universe and state_min_cells)."
        )
    for column in ["denominator", "clr_pseudocount", "population_universe", "state_min_cells"]:
        if frame[column].nunique(dropna=False) != 1 or frame[column].isna().any():
            raise ValueError(f"Mixed or missing {column} definitions")
    if not isinstance(frame.denominator.iloc[0], str) or not frame.denominator.iloc[0].strip():
        raise ValueError("Describe the abundance denominator")
    try:
        universe = json.loads(frame.population_universe.iloc[0])
    except (TypeError, ValueError) as exc:
        raise ValueError("Invalid population_universe; rebuild the population features") from exc
    if (
        not isinstance(universe, list)
        or len(universe) < 2
        or not all(isinstance(label, str) and label.strip() for label in universe)
        or len(set(universe)) != len(universe)
    ):
        raise ValueError("population_universe must contain unique nonempty population labels")
    if frame.duplicated([sample_col, population_col]).any():
        raise ValueError("Duplicate sample/population rows; retain one complete feature table")
    if (
        frame[population_col].nunique() != len(universe)
        or set(frame[population_col].astype(str)) != set(universe)
        or not frame.groupby(sample_col, observed=True).size().eq(len(universe)).all()
    ):
        raise ValueError(
            "Incomplete sample x population universe; missing rows are not zero abundance. "
            "Compare the full feature table, then select populations from the results."
        )
    for column in ["n_cells", "total_cells", "proportion", "abundance_clr", "clr_pseudocount", "state_min_cells"]:
        try:
            frame[column] = pd.to_numeric(frame[column], errors="raise").to_numpy(
                dtype=float, na_value=np.nan
            )
        except (TypeError, ValueError) as exc:
            raise ValueError(f"Population feature {column!r} must be numeric") from exc
        if not np.isfinite(frame[column]).all():
            raise ValueError(f"Population feature {column!r} must be finite")
    if (
        (frame.n_cells < 0).any()
        or not np.equal(frame.n_cells, np.floor(frame.n_cells)).all()
        or (frame.total_cells <= 0).any()
        or not np.equal(frame.total_cells, np.floor(frame.total_cells)).all()
        or (frame.clr_pseudocount <= 0).any()
        or (frame.state_min_cells < 1).any()
        or not np.equal(frame.state_min_cells, np.floor(frame.state_min_cells)).all()
    ):
        raise ValueError("Invalid cell counts, totals, pseudocount or state_min_cells")
    totals = frame.groupby(sample_col, observed=True).n_cells.transform("sum")
    if not np.array_equal(frame.total_cells.to_numpy(), totals.to_numpy()):
        raise ValueError("total_cells must equal the fixed population-universe count sum per sample")
    expected_proportion = frame.n_cells / frame.total_cells
    logs = np.log(frame.n_cells + frame.clr_pseudocount)
    expected_clr = logs - logs.groupby(frame[sample_col], observed=True).transform("mean")
    for column, expected in [("proportion", expected_proportion), ("abundance_clr", expected_clr)]:
        if not np.allclose(frame[column], expected, rtol=1e-10, atol=1e-12):
            raise ValueError(f"{column} is inconsistent with the fixed counts and denominator")
    if (
        not pd.api.types.is_bool_dtype(frame.state_eligible)
        or frame.state_eligible.isna().any()
        or not np.array_equal(frame.state_eligible, frame.n_cells.ge(frame.state_min_cells))
    ):
        raise ValueError("state_eligible must contain booleans consistent with state_min_cells")


def build_population_features(
    adata: AnnData,
    *,
    sample_col: str,
    population_col: str,
    score_keys: list[str],
    metadata_cols: list[str] | None = None,
    min_cells: int = 20,
    pseudocount: float = 0.5,
    denominator: str = "all cells in the supplied object",
) -> pd.DataFrame:
    """Build a complete sample × population table for abundance and state.

    Reuses public counts and score aggregators. CLR uses natural logs of counts
    plus ``pseudocount`` over the fixed set of all observed populations. Scores
    for absent or low-coverage populations are NaN, never zero. The population
    universe and state coverage threshold are persisted as ordinary columns so
    CSV round trips retain them. Compare the complete table and select output
    populations afterwards; do not drop zero-abundance rows or rebuild a subset.
    """
    metadata_cols = list(dict.fromkeys(metadata_cols or []))
    keys = [sample_col, population_col]
    reserved = {
        "n_cells",
        "total_cells",
        "proportion",
        "abundance_clr",
        "state_eligible",
        "denominator",
        "clr_pseudocount",
        "population_universe",
        "state_min_cells",
    }
    if sample_col == population_col or set(keys + metadata_cols + score_keys) & reserved:
        raise ValueError("Input columns overlap grouping or reserved output names")
    if (
        set(score_keys) & set(keys + metadata_cols)
        or not score_keys
        or len(set(score_keys)) != len(score_keys)
    ):
        raise ValueError("Provide unique scores distinct from identifiers/metadata")
    if (
        not isinstance(min_cells, Integral)
        or isinstance(min_cells, bool)
        or min_cells < 1
        or not isinstance(pseudocount, Real)
        or isinstance(pseudocount, bool)
        or not np.isfinite(pseudocount)
        or pseudocount <= 0
    ):
        raise ValueError("min_cells must be positive integer and pseudocount finite positive")
    if not isinstance(denominator, str) or not denominator.strip():
        raise ValueError("Describe the abundance denominator")
    _complete(adata.obs, list(dict.fromkeys(keys + metadata_cols)))
    counts = compute_celltype_proportion(adata, population_col, sample_col, normalize=False)
    if counts.shape[1] < 2:
        raise ValueError("Composition comparisons need at least two observed populations")
    universe = sorted(counts.columns.astype(str))
    if len(set(universe)) != len(universe):
        raise ValueError("Population labels must remain distinct when serialized as strings")
    clr = composition_transform(counts + pseudocount, pseudocount=0)
    result = counts.stack().rename("n_cells").reset_index()
    # H5AD commonly stores sample IDs as categorical. A one-to-one mapping to
    # distinct sample totals then remains categorical unless converted explicitly.
    result["total_cells"] = result[sample_col].map(counts.sum(axis=1)).astype(np.int64)
    result["proportion"] = result.n_cells / result.total_cells
    result = result.merge(
        clr.stack().rename("abundance_clr").reset_index(), on=keys, validate="one_to_one"
    )
    # Only obs are needed by the aggregator; do not copy the expression matrix.
    score_obs = adata.obs[list(dict.fromkeys(keys + metadata_cols + score_keys))].copy()
    _numeric_scores(score_obs, score_keys)
    means = summarize_sample_scores(
        AnnData(obs=score_obs),
        score_keys,
        sample_col=sample_col,
        groupby=population_col,
        metadata_cols=metadata_cols,
        min_cells=min_cells,
    )
    result = result.merge(means[keys + score_keys], on=keys, how="left", validate="one_to_one")
    result["state_eligible"] = result.n_cells.ge(min_cells)
    result.loc[~result.state_eligible, score_keys] = np.nan
    metadata_cols = [c for c in metadata_cols if c not in keys]
    if metadata_cols:
        metadata = adata.obs[[sample_col, *metadata_cols]].drop_duplicates()
        result = result.merge(metadata, on=sample_col, validate="many_to_one")
    result["denominator"] = denominator
    result["clr_pseudocount"] = pseudocount
    result["population_universe"] = json.dumps(universe, ensure_ascii=False)
    result["state_min_cells"] = int(min_cells)
    result.attrs.update(
        sample_col=sample_col,
        population_col=population_col,
        score_keys=score_keys,
        population_universe=list(counts.columns),
        min_cells=min_cells,
    )
    return result


def compare_population_features(
    table: pd.DataFrame,
    *,
    score_keys: list[str],
    sample_col: str,
    population_col: str,
    condition_col: str,
    contrasts: list[tuple[str, str]],
    experimental_unit_col: str,
    pairing_col: str | None = None,
    method: str = "welch",
    min_samples_per_condition: int = 3,
) -> pd.DataFrame:
    """Jointly report separate CLR abundance and within-population score effects.

    BH correction covers all finite tests in this call. This is a two-condition
    Welch/paired-t path, not an adjusted regression or an interaction model.
    No combined 'mechanism score' or significance-based class is assigned.
    All sample x population rows and the persisted build-time definitions are
    required. Missing state values are allowed; absent population rows are not
    inferred to be zero. Legacy tables without these definitions must be rebuilt.
    """
    frame = table.copy()
    if not frame.columns.is_unique:
        raise ValueError("Population feature columns must be unique")
    if "abundance_clr" in score_keys or not score_keys or len(set(score_keys)) != len(score_keys):
        raise ValueError("Provide unique state score keys distinct from abundance_clr")
    if set(score_keys) & {
        sample_col, population_col, condition_col, experimental_unit_col, pairing_col,
        "n_cells", "total_cells", "proportion", "state_eligible", "denominator",
        "clr_pseudocount", "population_universe", "state_min_cells",
    }:
        raise ValueError("State score keys must differ from metadata and abundance columns")
    metadata = list(dict.fromkeys([
        sample_col, population_col, condition_col, experimental_unit_col,
        *([pairing_col] if pairing_col else []),
    ]))
    _complete(frame, metadata)
    _validate_population_table(frame, sample_col=sample_col, population_col=population_col)
    _numeric_scores(frame, score_keys)
    if not contrasts or any(
        not isinstance(pair, (tuple, list)) or len(pair) != 2 or pair[0] == pair[1]
        for pair in contrasts
    ):
        raise ValueError("contrasts must contain explicit (reference, target) pairs")
    frame.loc[~frame.state_eligible.astype(bool), score_keys] = np.nan
    result = compare_sample_scores(
        frame,
        score_keys=["abundance_clr", *score_keys],
        sample_col=sample_col,
        groupby=population_col,
        condition_col=condition_col,
        contrasts=contrasts,
        experimental_unit_col=experimental_unit_col,
        pairing_col=pairing_col,
        method=method,
        min_samples_per_condition=min_samples_per_condition,
    )
    result["feature_type"] = np.where(
        result.score.eq("abundance_clr"), "relative_abundance", "within_population_state"
    )
    result["effect_scale"] = np.where(
        result.score.eq("abundance_clr"), "natural_log_CLR_difference", "score_mean_difference"
    )
    result["denominator"] = frame.denominator.iloc[0]
    result["clr_pseudocount"] = frame.clr_pseudocount.iloc[0]
    result["population_universe"] = frame.population_universe.iloc[0]
    result["state_min_cells"] = int(frame.state_min_cells.iloc[0])
    result["multiplicity_family"] = "all finite population x feature x contrast tests in this call"
    return result


def leave_one_unit_out_scores(
    table: pd.DataFrame,
    *,
    omit_col: str,
    **comparison_kwargs,
) -> dict[str, pd.DataFrame]:
    """Rerun ``compare_sample_scores`` omitting every row of a patient/cohort.

    Pass its ordinary keyword arguments in ``comparison_kwargs``. A biological
    unit cannot span omission groups. Return full results, all omission results
    (including unestimable cases), and effect sensitivity summaries. Do not use
    these diagnostics to select which patients to remove from primary inference.
    """
    _complete(table, [omit_col])
    unit = (
        comparison_kwargs.get("experimental_unit_col")
        or comparison_kwargs.get("pairing_col")
        or comparison_kwargs["sample_col"]
    )
    if table.groupby(unit, observed=True)[omit_col].nunique().gt(1).any():
        raise ValueError("An independent unit spans omission groups")
    full = compare_sample_scores(table, **comparison_kwargs)
    key = ["group", "score", "condition1", "condition2"]
    omissions = []
    for omitted in pd.unique(table[omit_col]):
        subset = table.loc[table[omit_col] != omitted]
        try:
            result = compare_sample_scores(subset, **comparison_kwargs)
        except ValueError as exc:
            result = full[key].copy()
            for col in ["difference", "ci_low", "ci_high", "p_value", "q_value", "statistic"]:
                result[col] = np.nan
            result["status"], result["reason"] = "not_estimable", str(exc)
        result = full[key].merge(result, on=key, how="left", validate="one_to_one")
        result["status"] = result.status.fillna("not_estimable")
        result["omitted_unit"] = omitted
        omissions.append(result)
    runs = pd.concat(omissions, ignore_index=True)
    summaries = []
    for _, row in full.iterrows():
        block = runs.loc[(runs[key] == row[key]).all(axis=1)]
        valid = block.loc[block.status.eq("ok") & np.isfinite(block.difference)]
        shifts = (valid.difference - row.difference).abs()
        summaries.append(
            {
                **row[key].to_dict(),
                "full_effect": row.difference,
                "full_status": row.status,
                "n_omissions": len(block),
                "n_estimable": len(valid),
                "effect_min": valid.difference.min(),
                "effect_max": valid.difference.max(),
                "max_absolute_shift": shifts.max(),
                "most_influential_omission": valid.loc[shifts.idxmax(), "omitted_unit"]
                if len(valid) and shifts.notna().any()
                else None,
                "sign_agreement": float(
                    (np.sign(valid.difference) == np.sign(row.difference)).mean()
                )
                if len(valid)
                and row.status == "ok"
                and np.isfinite(row.difference)
                and row.difference != 0
                else np.nan,
            }
        )
    return {"full": full, "omissions": runs, "summary": pd.DataFrame(summaries)}


def compare_paired_changes(
    table: pd.DataFrame,
    *,
    unit_col: str,
    time_col: str,
    condition_col: str,
    baseline,
    followup,
    contrast: tuple[str, str],
    score_keys: list[str],
    groupby: str | None = None,
    min_units: int = 3,
) -> dict[str, pd.DataFrame]:
    """Compare (followup-baseline) between two independent patient groups.

    Supports two actual visits and one observation per unit/visit/population.
    Incomplete pairs and nonfinite values remain missing per score and are
    counted in the returned comparison. No visit imputation, causal treatment
    claim, or replacement of real time by pseudotime is made.
    """
    if (
        baseline == followup
        or not isinstance(contrast, (tuple, list))
        or len(contrast) != 2
        or contrast[0] == contrast[1]
    ):
        raise ValueError("Specify distinct visits and two distinct conditions")
    keys = [unit_col] + ([groupby] if groupby else [])
    roles = [*keys, time_col, condition_col]
    if len(set(roles)) != len(roles):
        raise ValueError("Unit, population, time and condition roles must differ")
    _complete(table, list(dict.fromkeys(keys + [time_col, condition_col])))
    if (
        not score_keys
        or len(set(score_keys)) != len(score_keys)
        or set(score_keys) & set(keys + [time_col, condition_col])
    ):
        raise ValueError("Scores must be unique and distinct from metadata")
    if table.groupby(unit_col, observed=True)[condition_col].nunique().gt(1).any():
        raise ValueError("Response/condition must be constant within each patient")
    selected = table.loc[
        table[time_col].isin([baseline, followup]) & table[condition_col].isin(contrast)
    ].copy()
    if selected.duplicated(keys + [time_col]).any():
        raise ValueError(
            "Repeated observations per patient/visit/population; select or aggregate explicitly"
        )
    if not {baseline, followup}.issubset(set(selected[time_col])):
        raise ValueError("Both actual visits must be observed")
    left = selected.loc[selected[time_col] == baseline, keys + [condition_col, *score_keys]]
    right = selected.loc[selected[time_col] == followup, keys + score_keys]
    joined = left.merge(
        right, on=keys, how="outer", suffixes=("__baseline", "__followup"), indicator=True
    )
    conditions = (
        table[[unit_col, condition_col]].drop_duplicates().set_index(unit_col)[condition_col]
    )
    deltas = joined[keys].copy()
    deltas[condition_col] = deltas[unit_col].map(conditions)
    coverage = joined[keys].copy()
    coverage["pair_status"] = joined["_merge"].map(
        {"both": "paired", "left_only": "missing_followup", "right_only": "missing_baseline"}
    )
    for score in score_keys:
        before = pd.to_numeric(joined[f"{score}__baseline"], errors="raise").to_numpy(
            dtype=float, na_value=np.nan
        )
        after = pd.to_numeric(joined[f"{score}__followup"], errors="raise").to_numpy(
            dtype=float, na_value=np.nan
        )
        valid = np.isfinite(before) & np.isfinite(after)
        deltas[score] = np.where(valid, after - before, np.nan)
        coverage[f"{score}__complete"] = valid
    effects = compare_sample_scores(
        deltas,
        score_keys=score_keys,
        sample_col=unit_col,
        condition_col=condition_col,
        contrasts=[contrast],
        groupby=groupby,
        experimental_unit_col=unit_col,
        min_samples_per_condition=min_units,
    )
    effects["estimand"] = f"({followup} - {baseline}) in {contrast[1]} minus {contrast[0]}"
    return {"changes": deltas, "coverage": coverage, "effects": effects}
