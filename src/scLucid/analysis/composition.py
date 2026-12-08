"""Standalone sample-level composition features and explicit Q03 comparisons."""

from __future__ import annotations

import json
from numbers import Integral, Real

import numpy as np
import pandas as pd
from anndata import AnnData

from .proportion.stats import composition_transform, compute_celltype_proportion
from .scoring import compare_sample_scores

__all__ = ["build_composition_features", "compare_composition_features"]

_DEFINITIONS = ["denominator", "clr_pseudocount", "population_universe"]
_NUMERIC = ["n_cells", "total_cells", "proportion", "abundance_clr", "clr_pseudocount"]
_RESERVED = set(_DEFINITIONS + _NUMERIC)
_FAMILY = "all finite population x contrast composition tests in this call"


def _column_name(value, name):
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"Declare a nonempty {name}")
    if value in _RESERVED:
        raise ValueError(f"{name} overlaps a reserved composition output column")


def _complete(frame, columns):
    if not frame.columns.is_unique:
        raise ValueError("Composition input columns must be unique")
    missing = set(columns) - set(frame.columns)
    if missing:
        raise ValueError(f"Missing composition columns: {sorted(missing)}")
    selected = frame[columns]
    if (
        selected.empty
        or selected.isna().any().any()
        or selected.astype(str).apply(lambda col: col.str.strip().eq("")).any().any()
    ):
        raise ValueError(f"Complete nonempty metadata required: {columns}")


def _validate_composition_table(frame, sample_col, population_col):
    """Validate persisted definitions and zero rows before any inference."""
    if not set(_DEFINITIONS + _NUMERIC).issubset(frame.columns):
        raise ValueError(
            "Composition provenance is missing; rebuild with build_composition_features"
        )
    for column in _DEFINITIONS:
        if frame[column].isna().any() or frame[column].nunique(dropna=False) != 1:
            raise ValueError(f"Mixed or missing {column} definitions")
    if not isinstance(frame.denominator.iloc[0], str) or not frame.denominator.iloc[0].strip():
        raise ValueError("Describe the composition denominator")
    try:
        universe = json.loads(frame.population_universe.iloc[0])
    except (ValueError, TypeError) as exc:
        raise ValueError("Invalid population_universe provenance") from exc
    if (
        not isinstance(universe, list)
        or len(universe) < 2
        or not all(isinstance(label, str) and label.strip() for label in universe)
        or len(set(universe)) != len(universe)
    ):
        raise ValueError("population_universe must contain distinct nonempty population labels")
    if frame.duplicated([sample_col, population_col]).any():
        raise ValueError("Duplicate sample/population rows; supply one complete composition table")
    if (
        frame[population_col].nunique() != len(universe)
        or set(frame[population_col].astype(str)) != set(universe)
        or not frame.groupby(sample_col, observed=True).size().eq(len(universe)).all()
    ):
        raise ValueError(
            "Incomplete sample x population universe; missing rows are not zero abundance. "
            "Compare the complete table, then select populations from the results."
        )
    for column in _NUMERIC:
        try:
            frame[column] = pd.to_numeric(frame[column], errors="raise").to_numpy(
                dtype=float, na_value=np.nan
            )
        except (ValueError, TypeError) as exc:
            raise ValueError(f"Composition feature {column!r} must be numeric") from exc
        if not np.isfinite(frame[column]).all():
            raise ValueError(f"Composition feature {column!r} must be finite")
    if (
        (frame.n_cells < 0).any()
        or not np.equal(frame.n_cells, np.floor(frame.n_cells)).all()
        or (frame.total_cells <= 0).any()
        or not np.equal(frame.total_cells, np.floor(frame.total_cells)).all()
        or (frame.clr_pseudocount <= 0).any()
    ):
        raise ValueError("Cell counts and totals must be integers; pseudocount must be positive")
    totals = frame.groupby(sample_col, observed=True).n_cells.transform("sum")
    if not np.array_equal(frame.total_cells, totals):
        raise ValueError("total_cells must equal the fixed population-universe count sum")
    logs = np.log(frame.n_cells + frame.clr_pseudocount)
    expected_clr = logs - logs.groupby(frame[sample_col], observed=True).transform("mean")
    for column, expected in [
        ("proportion", frame.n_cells / frame.total_cells),
        ("abundance_clr", expected_clr),
    ]:
        if not np.allclose(frame[column], expected, rtol=1e-10, atol=1e-12):
            raise ValueError(f"{column} is inconsistent with the fixed counts and denominator")


def build_composition_features(
    adata: AnnData,
    *,
    sample_col: str,
    population_col: str,
    metadata_cols: list[str],
    pseudocount: float,
    denominator: str,
) -> pd.DataFrame:
    """Count every observed sample × observed population, preserving zero cells.

    Only ``adata.obs`` is read. ``metadata_cols`` explicitly names sample-constant
    fields such as patient and condition; an empty list is permitted for a
    descriptive count table. The denominator is all cells in the supplied object,
    described by the caller; no hidden filtering changes that denominator.
    Unused categorical levels are excluded. CLR is the natural log of counts
    plus the declared positive pseudocount, centered over the complete observed
    population universe. Counts, totals, proportions and definitions are retained
    as ordinary columns for persisted-table validation. No state score is needed.
    """
    _column_name(sample_col, "sample_col")
    _column_name(population_col, "population_col")
    if sample_col == population_col:
        raise ValueError("sample_col and population_col must be distinct")
    if not isinstance(metadata_cols, list):
        raise ValueError("metadata_cols must be an explicit list")
    for column in metadata_cols:
        _column_name(column, "metadata column")
    if len(set(metadata_cols)) != len(metadata_cols) or set(metadata_cols) & {
        sample_col,
        population_col,
    }:
        raise ValueError("metadata columns must be unique and distinct from sample/population")
    if (
        not isinstance(pseudocount, Real)
        or isinstance(pseudocount, bool)
        or not np.isfinite(pseudocount)
        or pseudocount <= 0
    ):
        raise ValueError("pseudocount must be finite and positive")
    if not isinstance(denominator, str) or not denominator.strip():
        raise ValueError("Describe the composition denominator")
    if not adata.obs_names.is_unique:
        raise ValueError("Composition inputs require unique cell identifiers")
    keys = [sample_col, population_col]
    _complete(adata.obs, keys + metadata_cols)
    metadata = adata.obs[[sample_col, *metadata_cols]].drop_duplicates()
    if metadata.duplicated(sample_col).any():
        raise ValueError("Sample metadata must be constant across all cells/populations")
    counts = compute_celltype_proportion(adata, population_col, sample_col, normalize=False)
    if counts.shape[1] < 2:
        raise ValueError("Composition comparisons need at least two observed populations")
    universe = sorted(counts.columns.astype(str))
    if len(set(universe)) != len(universe):
        raise ValueError("Population labels must remain distinct when serialized as strings")
    clr = composition_transform(counts + pseudocount, pseudocount=0)
    result = counts.stack().rename("n_cells").reset_index()
    result["total_cells"] = result[sample_col].map(counts.sum(axis=1)).astype(np.int64)
    result["proportion"] = result.n_cells / result.total_cells
    result = result.merge(
        clr.stack().rename("abundance_clr").reset_index(), on=keys, validate="one_to_one"
    ).merge(metadata, on=sample_col, validate="many_to_one")
    result["denominator"] = denominator
    result["clr_pseudocount"] = pseudocount
    result["population_universe"] = json.dumps(universe, ensure_ascii=False)
    result.attrs.update(
        sample_col=sample_col,
        population_col=population_col,
        metadata_cols=list(metadata_cols),
        population_universe=universe,
        denominator=denominator,
        clr_pseudocount=pseudocount,
    )
    return result


def compare_composition_features(
    table: pd.DataFrame,
    *,
    sample_col: str,
    population_col: str,
    condition_col: str,
    contrasts: list[tuple[str, str]],
    experimental_unit_col: str,
    method: str,
    min_samples_per_condition: int,
    pairing_col: str | None = None,
) -> pd.DataFrame:
    """Compare sample CLR values; BH covers composition tests in this call only.

    Explicit biological units and Welch or paired-t design are mandatory.
    Repeated units within conditions and unmodelled cross-condition pairing are
    rejected by the shared sample-comparison contract. No cell-level fallback or
    implicit pooling is used. Effects are target minus reference in natural-log
    CLR units; insufficient samples retain descriptive effects and missing
    inference. Retain the complete feature table, including zero-count rows,
    when comparing; select populations only from the resulting tests.
    """
    names = dict(
        sample_col=sample_col,
        population_col=population_col,
        condition_col=condition_col,
        experimental_unit_col=experimental_unit_col,
        **({"pairing_col": pairing_col} if pairing_col is not None else {}),
    )
    for name, value in names.items():
        _column_name(value, name)
    if population_col in {sample_col, condition_col, experimental_unit_col, pairing_col}:
        raise ValueError("population_col must differ from sample design columns")
    if (
        not isinstance(min_samples_per_condition, Integral)
        or isinstance(min_samples_per_condition, bool)
        or min_samples_per_condition < 2
    ):
        raise ValueError("min_samples_per_condition must be an integer of at least 2")
    if (
        not isinstance(contrasts, (list, tuple))
        or not contrasts
        or any(
            not isinstance(pair, (tuple, list)) or len(pair) != 2 or pair[0] == pair[1]
            for pair in contrasts
        )
    ):
        raise ValueError("contrasts must contain explicit (reference, target) pairs")
    frame = table.copy()
    _complete(frame, list(dict.fromkeys(names.values())))
    _validate_composition_table(frame, sample_col, population_col)
    result = compare_sample_scores(
        frame,
        score_keys=["abundance_clr"],
        sample_col=sample_col,
        groupby=population_col,
        condition_col=condition_col,
        contrasts=contrasts,
        experimental_unit_col=experimental_unit_col,
        pairing_col=pairing_col,
        method=method,
        min_samples_per_condition=int(min_samples_per_condition),
        p_adjust_method="fdr_bh",
    )
    result["feature_type"] = "relative_abundance"
    result["effect_scale"] = "natural_log_CLR_difference"
    for column in _DEFINITIONS:
        result[column] = frame[column].iloc[0]
    result["multiplicity_family"] = _FAMILY
    result.attrs["multiplicity_family"] = _FAMILY
    return result
