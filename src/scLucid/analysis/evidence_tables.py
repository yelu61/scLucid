"""Small offline evidence functions with explicit measurement and universe contracts.

These tables report descriptive RNA coverage and gene-set representation. Neither
function establishes malignancy, protein availability, clinical efficacy, safety,
or independent scientific validation.
"""

from __future__ import annotations

import hashlib
import json
from collections.abc import Mapping
from numbers import Integral, Real

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests

__all__ = ["summarize_target_coverage", "overrepresentation_table"]


def _text(value, name):
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"Declare a nonempty {name}")
    return value


def _gene_ids(values, name, *, empty=False, unique=False):
    if isinstance(values, (str, bytes, Mapping)):
        raise ValueError(f"{name} must be a collection of gene identifiers")
    try:
        values = list(values)
    except TypeError as exc:
        raise ValueError(f"{name} must be a collection of gene identifiers") from exc
    if (not empty and not values) or any(
        not isinstance(value, str) or not value.strip() for value in values
    ):
        raise ValueError(f"{name} must contain nonempty string gene identifiers")
    if unique and len(values) != len(set(values)):
        raise ValueError(f"{name} must contain unique gene identifiers")
    return list(dict.fromkeys(values))


def _positive_integer(value, name):
    if isinstance(value, bool) or not isinstance(value, Integral) or value < 1:
        raise ValueError(f"{name} must be a positive integer")
    return int(value)


def _identifier_hash(values):
    return hashlib.sha256(json.dumps(sorted(values), ensure_ascii=False).encode()).hexdigest()


def summarize_target_coverage(
    adata,
    *,
    targets: list[str],
    sample_col: str,
    population_col: str,
    experimental_unit_col: str,
    layer: str,
    expression_threshold: float,
    min_cells: int,
    reference_role: str,
) -> pd.DataFrame:
    """Summarize target RNA measurements within observed sample/population groups.

    ``layer`` names the exact expression source; only the literal ``"X"`` uses
    ``adata.X``. Detection means expression strictly above the nonnegative
    ``expression_threshold``. Counts and normalized nonnegative expression are
    accepted, but a threshold cannot be interpreted across different scales.
    Metadata must map each sample to one biological unit; multiple samples from
    a unit are retained separately and are not treated as independent replicates.

    Missing genes have zero measured cells and missing detected-cell counts,
    fractions and means. Groups below ``min_cells`` retain observed measured and
    detected counts but withhold fractions/means with ``insufficient_cells``.
    Absent populations do not create synthetic observations. ``reference_role``
    records the caller's data-role declaration, never verifies a normal reference
    or computes a tumor-normal comparison. Input objects are not modified.
    """
    targets = _gene_ids(targets, "targets", unique=True)
    for name, value in (
        ("sample_col", sample_col),
        ("population_col", population_col),
        ("experimental_unit_col", experimental_unit_col),
        ("layer", layer),
        ("reference_role", reference_role),
    ):
        _text(value, name)
    min_cells = _positive_integer(min_cells, "min_cells")
    if (
        isinstance(expression_threshold, bool)
        or not isinstance(expression_threshold, Real)
        or not np.isfinite(expression_threshold)
        or expression_threshold < 0
    ):
        raise ValueError("expression_threshold must be finite nonnegative numeric")
    if population_col in {sample_col, experimental_unit_col}:
        raise ValueError("Population, sample and biological-unit roles must be distinct")
    output_fields = {
        "target",
        "n_cells",
        "measured_cells",
        "detected_cells",
        "fraction_detected",
        "mean_expression",
        "status",
        "layer",
        "expression_threshold",
        "min_cells",
        "reference_role",
        "evidence_level",
    }
    roles = list(dict.fromkeys([sample_col, population_col, experimental_unit_col]))
    if set(roles) & output_fields:
        raise ValueError("Metadata columns overlap reserved coverage output names")
    if not adata.obs_names.is_unique or not adata.var_names.is_unique:
        raise ValueError("Cell and gene identifiers must be unique")
    _gene_ids(adata.var_names, "adata.var_names", unique=True)
    if not adata.obs.columns.is_unique:
        raise ValueError("Observation metadata columns must be unique")
    metadata = adata.obs[roles]
    if (
        metadata.empty
        or metadata.isna().any().any()
        or metadata.astype(str).apply(lambda column: column.str.strip().eq("")).any().any()
    ):
        raise ValueError("Complete nonempty sample/population/biological-unit metadata required")
    if metadata.groupby(sample_col, observed=True)[experimental_unit_col].nunique().gt(1).any():
        raise ValueError("Each sample must map to exactly one biological unit")
    if layer == "X":
        matrix = adata.X
    elif layer in adata.layers:
        matrix = adata.layers[layer]
    else:
        raise ValueError(f"Declared expression layer is missing: {layer!r}")
    if not isinstance(matrix, np.ndarray) and not sparse.issparse(matrix):
        raise ValueError("Use an in-memory dense or scipy sparse expression matrix")
    values = matrix.data if sparse.issparse(matrix) else matrix
    if not np.issubdtype(values.dtype, np.number) or not np.isrealobj(values):
        raise ValueError("Expression must be finite nonnegative real numeric values")
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError("Expression must be finite nonnegative real numeric values")
    positions = adata.var_names.get_indexer(targets)
    # Copy only requested sparse columns, not the full expression matrix. This
    # also avoids changing duplicate-index storage in the caller's object.
    if sparse.issparse(matrix):
        measured_positions = positions[positions >= 0]
        matrix = matrix[:, measured_positions].astype(np.float64).tocsr(copy=True)
        matrix.sum_duplicates()
        if not np.isfinite(matrix.data).all():
            raise ValueError("Expression must remain finite nonnegative after summing duplicates")
        positions = np.array(
            [
                int(np.flatnonzero(measured_positions == position)[0]) if position >= 0 else -1
                for position in positions
            ]
        )
    rows = []
    groups = metadata.groupby([sample_col, population_col], observed=True, sort=False).indices
    for (sample, population), indices in groups.items():
        n_cells = len(indices)
        unit = metadata.iloc[indices[0]][experimental_unit_col]
        for target, position in zip(targets, positions):
            detected, fraction, mean = np.nan, np.nan, np.nan
            if position < 0:
                measured, status = 0, "missing_gene"
            else:
                measured = n_cells
                status = "ok" if n_cells >= min_cells else "insufficient_cells"
                column = matrix[indices, position]
                measured_values = column.data if sparse.issparse(column) else np.asarray(column)
                detected = int(np.count_nonzero(measured_values > expression_threshold))
                if status == "ok":
                    fraction = detected / n_cells
                    mean = float(np.sum(measured_values, dtype=np.float64) / n_cells)
                    if not np.isfinite(mean):
                        raise ValueError("Expression group mean overflowed; supply a usable scale")
            rows.append(
                {
                    sample_col: sample,
                    population_col: population,
                    experimental_unit_col: unit,
                    "target": target,
                    "n_cells": n_cells,
                    "measured_cells": measured,
                    "detected_cells": detected,
                    "fraction_detected": fraction,
                    "mean_expression": mean,
                    "status": status,
                    "layer": layer,
                    "expression_threshold": float(expression_threshold),
                    "min_cells": min_cells,
                    "reference_role": reference_role,
                    "evidence_level": "descriptive_RNA_coverage",
                }
            )
    return pd.DataFrame(rows)


def overrepresentation_table(
    genes,
    *,
    background,
    gene_sets: dict[str, list[str]],
    collection_id: str,
    source_role: str,
    min_set_size: int = 1,
    max_set_size: int | None = None,
) -> pd.DataFrame:
    """Test offline gene-set overrepresentation against an explicit measured universe.

    Query and set memberships are deduplicated, then intersected with background.
    Size filters apply after intersection. The one-sided hypergeometric test and
    BH correction include every eligible set, including zero-overlap sets and
    q=1 rows. A query with no measured genes is rejected, rather than reported as
    a null biological result. No significance filtering is performed.

    ``collection_id`` must identify the caller's versioned collection, while
    ``source_role`` preserves whether genes came from markers, DE or a program.
    Enrichment cannot upgrade the inference level of that source. Universe and
    query digests/counts are in ordinary columns; full gene lists and size-filter
    declarations are in ``DataFrame.attrs`` and should accompany exported tables.
    """
    query = set(_gene_ids(genes, "genes"))
    universe = set(_gene_ids(background, "background"))
    _text(collection_id, "collection_id")
    _text(source_role, "source_role")
    min_set_size = _positive_integer(min_set_size, "min_set_size")
    if max_set_size is not None:
        max_set_size = _positive_integer(max_set_size, "max_set_size")
        if max_set_size < min_set_size:
            raise ValueError("max_set_size must be at least min_set_size")
    if not isinstance(gene_sets, Mapping) or not gene_sets:
        raise ValueError("gene_sets must be a nonempty mapping of names to gene collections")
    measured_query = query & universe
    if not measured_query:
        raise ValueError("Query must contain at least one gene in the measured background")
    columns = [
        "term",
        "overlap_size",
        "query_size",
        "set_size",
        "background_size",
        "query_missing_size",
        "set_missing_size",
        "overlap_genes",
        "p_value",
        "q_value",
        "background_sha256",
        "query_sha256",
        "collection_id",
        "source_role",
        "multiplicity_family",
    ]
    rows = []
    background_hash = _identifier_hash(universe)
    query_hash = _identifier_hash(measured_query)
    for term, members in gene_sets.items():
        _text(term, "gene-set name")
        members = set(_gene_ids(members, f"gene_sets[{term!r}]", empty=True))
        measured_set = members & universe
        if len(measured_set) < min_set_size or (
            max_set_size is not None and len(measured_set) > max_set_size
        ):
            continue
        overlap = measured_query & measured_set
        rows.append(
            {
                "term": term,
                "overlap_size": len(overlap),
                "query_size": len(measured_query),
                "set_size": len(measured_set),
                "background_size": len(universe),
                "query_missing_size": len(query - universe),
                "set_missing_size": len(members - universe),
                "overlap_genes": json.dumps(sorted(overlap), ensure_ascii=False),
                "p_value": float(
                    hypergeom.sf(
                        len(overlap) - 1, len(universe), len(measured_set), len(measured_query)
                    )
                ),
                "background_sha256": background_hash,
                "query_sha256": query_hash,
                "collection_id": collection_id,
                "source_role": source_role,
                "multiplicity_family": "all eligible gene sets in this call",
            }
        )
    result = pd.DataFrame(rows, columns=columns)
    if not result.empty:
        result["q_value"] = multipletests(result.p_value.to_numpy(), method="fdr_bh")[1]
    result.attrs.update(
        background_genes=sorted(universe),
        query_genes=sorted(measured_query),
        query_missing_genes=sorted(query - universe),
        collection_id=collection_id,
        source_role=source_role,
        min_set_size=min_set_size,
        max_set_size=max_set_size,
        eligible_sets=len(result),
        excluded_sets=len(gene_sets) - len(result),
    )
    return result
