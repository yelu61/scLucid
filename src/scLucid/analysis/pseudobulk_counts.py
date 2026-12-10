"""Use real sample aggregates without representing specimens as artificial cells."""

from __future__ import annotations

import numpy as np
import pandas as pd

from .config import _Q04_METHODS, PseudobulkDEConfig


def _validate_counts_config(config):
    if config.method not in _Q04_METHODS:
        raise ValueError(f"Preaggregated counts require an explicit model: {sorted(_Q04_METHODS)}")
    if config.layer is not None or config.use_raw or config.fallback_to_cell_level:
        raise ValueError(
            "Preaggregated counts require layer=None, use_raw=False and no cell fallback"
        )
    if config.groupby is not None or config.group_names is not None:
        raise ValueError("Supply one prespecified population per preaggregated input")
    if not config.experimental_unit_col:
        raise ValueError("Declare experimental_unit_col explicitly")
    if config.sample_col == config.condition_key:
        raise ValueError("Sample and condition columns must differ")
    if {
        config.sample_col,
        config.condition_key,
        config.experimental_unit_col,
        config.block_col,
        *config.design_covariates,
    } & {"n_cells", "library_size"}:
        raise ValueError("n_cells and library_size are reserved coverage columns")


def _labels(index, name):
    if (
        not index.is_unique
        or isinstance(index, pd.MultiIndex)
        or any(not isinstance(v, str) or not v.strip() or v != v.strip() for v in index)
    ):
        raise ValueError(f"{name} must be unique, nonempty, unpadded string identifiers")


def run_pseudobulk_de_from_counts(
    counts: pd.DataFrame,
    metadata: pd.DataFrame,
    config: PseudobulkDEConfig | None = None,
    **kwargs,
) -> dict:
    """Test one population's raw summed counts using the existing DE engine.

    ``counts`` has specimens as its string index and genes as columns.
    ``metadata`` contains one row per specimen, an explicit ``sample_col``,
    ``n_cells`` (including zero-coverage specimens), condition and unit fields.
    Metadata are aligned by identifier, never row position. Zero-cell rows must
    have zero counts. Coverage is filtered before inference and recorded in the
    returned design audit. No cell-level fallback or automatic model selection
    is available. Return ``table`` and ``design`` for the Q04 → Q07 handoff.

    Choose Welch or linear-model logCPM, PyDESeq2, edgeR QLF or limma voom.
    Paired models require a categorical block. Input aggregation, population
    labels and the suitability of the model still require scientific review.
    """
    supplied = {**(config.model_dump() if config is not None else {}), **kwargs}
    if set(supplied) - PseudobulkDEConfig.model_fields.keys():
        raise ValueError("Unknown pseudobulk config fields")
    active = PseudobulkDEConfig(**supplied)
    _validate_counts_config(active)
    if not isinstance(counts, pd.DataFrame) or counts.empty:
        raise ValueError("counts must be a nonempty specimen-by-gene DataFrame")
    if not isinstance(metadata, pd.DataFrame) or not metadata.columns.is_unique:
        raise ValueError("metadata must have unique columns")
    _labels(counts.index, "Specimens")
    _labels(counts.columns, "Genes")
    required = {
        active.sample_col,
        active.condition_key,
        active.experimental_unit_col,
        "n_cells",
        *active.design_covariates,
    }
    if active.block_col:
        required.add(active.block_col)
    if not required.issubset(metadata):
        raise ValueError(f"Missing metadata columns: {sorted(required - set(metadata))}")
    _labels(pd.Index(metadata[active.sample_col]), "Metadata specimens")
    if set(metadata[active.sample_col]) != set(counts.index):
        raise ValueError("Metadata and counts must contain exactly the same specimens")
    meta = metadata.set_index(active.sample_col, drop=False).loc[counts.index].copy()
    # Grouping by the sample column must also work when it is the independent unit.
    meta.index.name = None
    for name in required - {"n_cells"}:
        values = meta[name]
        if values.isna().any() or values.astype(str).str.strip().eq("").any():
            raise ValueError(f"Complete nonempty metadata required: {name}")
    if any(
        not pd.api.types.is_numeric_dtype(dtype)
        or pd.api.types.is_bool_dtype(dtype)
        or pd.api.types.is_complex_dtype(dtype)
        for dtype in counts.dtypes
    ):
        raise ValueError("Counts must be numeric nonnegative integers, not strings or booleans")
    values = counts.to_numpy(dtype=float)
    if (
        not np.isfinite(values).all()
        or (values < 0).any()
        or not np.equal(values, np.floor(values)).all()
        or values.sum() > 2**53 - 1
    ):
        raise ValueError("Counts must be finite nonnegative integers within exact numeric range")
    coverage = meta["n_cells"]
    if (
        not pd.api.types.is_numeric_dtype(coverage)
        or pd.api.types.is_bool_dtype(coverage)
        or pd.api.types.is_complex_dtype(coverage)
        or coverage.isna().any()
        or not np.isfinite(coverage).all()
        or (coverage < 0).any()
        or not np.equal(coverage, np.floor(coverage)).all()
        or (coverage > 2**53 - 1).any()
    ):
        raise ValueError("n_cells must be finite nonnegative integer coverage")
    totals = values.sum(axis=1)
    if (totals[coverage.eq(0)] != 0).any():
        raise ValueError("Zero-cell specimens cannot contain expression counts")
    if "library_size" in meta:
        declared = pd.to_numeric(meta["library_size"], errors="raise").to_numpy()
        if not np.array_equal(declared, totals):
            raise ValueError("library_size must equal the sum of supplied counts")
    meta["library_size"] = totals

    from .differential_expression.de_core import _run_pseudobulk_de

    table, design, _ = _run_pseudobulk_de(None, active, aggregated=(counts, meta))
    design["input_kind"] = "preaggregated_raw_counts"
    design["coverage"] = {
        "min_cells_per_sample": active.min_cells_per_sample,
        "n_input_genes": len(counts.columns),
        "samples": [
            {
                "sample": str(sample),
                "n_cells": int(row.n_cells),
                "library_size": int(row.library_size),
                "eligible": bool(row.n_cells >= active.min_cells_per_sample),
            }
            for sample, row in meta.iterrows()
        ],
    }
    return {"table": table, "design": design}
