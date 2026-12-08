"""Source-bound cell metadata, shared without serializing expression matrices."""

from __future__ import annotations

import json
import re

import pandas as pd

from ..utils._table_io import read_table, write_table
from .store import IntegrityError, write_json

_BINDING = "scLucid_annotations"


def _source(source):
    if (
        not isinstance(source, dict)
        or set(source) != {"sha256", "bytes"}
        or not isinstance(source["sha256"], str)
        or re.fullmatch(r"[0-9a-f]{64}", source["sha256"]) is None
        or type(source["bytes"]) is not int
        or source["bytes"] < 0
    ):
        raise IntegrityError("Invalid annotation source identity")
    return source


def _frame(table, cells=None):
    if (
        not isinstance(table, pd.DataFrame)
        or table.empty
        or not table.columns.is_unique
        or "cell_id" not in table
        or any(not isinstance(c, str) or not c.strip() for c in table.columns)
        or any(not isinstance(c, str) or not c.strip() for c in table.cell_id)
        or table.cell_id.duplicated().any()
    ):
        raise ValueError("Annotations require unique string cell_id and column names")
    frame = table.set_index("cell_id")
    if cells is not None:
        cells = pd.Index(cells)
        if not cells.is_unique or set(frame.index) != set(cells):
            raise ValueError("Annotations must cover exactly the input cells")
        frame = frame.reindex(cells).rename_axis("cell_id")
    return frame


def _columns(columns, available):
    if (
        not isinstance(columns, list)
        or not columns
        or any(not isinstance(c, str) or not c.strip() for c in columns)
        or len(set(columns)) != len(columns)
        or not set(columns).issubset(available)
        or "cell_id" in columns
    ):
        raise ValueError("Declare unique existing annotation_columns excluding cell_id")
    return columns


def _bound_frame(table, source, cells):
    binding = table.attrs.get(_BINDING, {})
    if binding.get("schema_version") != 1 or binding.get("source_h5ad") != _source(source):
        raise IntegrityError("Annotations do not belong to this source H5AD")
    return _frame(table, cells)


def _same(left, right):
    left, right = left.astype(object), right.astype(object)
    missing = left.isna()
    if not missing.equals(right.isna()):
        return False
    return bool(left.loc[~missing].eq(right.loc[~missing]).all())


def apply_annotations(data, table, *, source, columns):
    """Apply explicitly selected columns atomically; existing values cannot change.

    Patient/sample/cluster keys and any other existing observation fields are
    protected. Use a new column name for a revised interpretation and explicitly
    configure the analysis to consume it. Expression matrices remain untouched.
    """
    frame = _bound_frame(table, source, data.obs_names)
    _columns(columns, frame.columns)
    for column in columns:
        if column in data.obs and not _same(data.obs[column], frame[column]):
            raise ValueError(f"Annotations cannot overwrite existing observation field {column!r}")
    updated = data.obs.copy()
    for column in columns:
        if column not in updated:
            updated[column] = frame[column].array
    data.obs = updated


def write_annotations(path, table, *, source, cells, inherited=None, inherited_columns=None):
    """Write a typed metadata artifact bound to the exact original H5AD bytes."""
    _source(source)
    frame = _frame(table, cells).copy()
    if inherited is not None:
        previous = _bound_frame(inherited, source, cells)
        _columns(inherited_columns, previous.columns)
        for column in inherited_columns:
            if column in frame and not _same(frame[column], previous[column]):
                raise ValueError(f"Output conflicts with inherited annotation {column!r}")
            if column not in frame:
                frame[column] = previous[column].array
    table = frame.reset_index()
    write_table(path, table, index=False)
    content = json.loads(path.read_text())
    content[_BINDING] = {"schema_version": 1, "source_h5ad": source, "columns": list(table)}
    write_json(path, content)


def read_annotations(path):
    """Read bound metadata; a bare table is not a typed annotation artifact."""
    try:
        binding = json.loads(path.read_text())[_BINDING]
        if binding["schema_version"] != 1:
            raise IntegrityError("Unsupported annotation artifact schema")
        _source(binding["source_h5ad"])
        table = read_table(path)
        if list(table) != binding["columns"]:
            raise IntegrityError("Annotation column binding changed")
        _frame(table)
        table.attrs[_BINDING] = binding
        return table
    except (OSError, KeyError, TypeError, ValueError) as exc:
        if isinstance(exc, IntegrityError):
            raise
        raise IntegrityError("Cannot read bound annotation artifact") from exc
