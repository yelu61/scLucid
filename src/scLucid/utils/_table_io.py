"""Lossless floating-point handoff for schema-bearing analysis tables."""

from __future__ import annotations

import json
from datetime import date
from io import StringIO
from pathlib import Path

import pandas as pd
from pandas.io.json import build_table_schema


def _scalar(value):
    if value is None or value is pd.NA or (pd.api.types.is_scalar(value) and pd.isna(value)):
        return None
    if isinstance(value, date):
        return value.isoformat()
    if hasattr(value, "item"):
        return _scalar(value.item())
    return value


def _json_default(value):
    converted = _scalar(value)
    if converted is value:
        raise TypeError(f"Cannot encode table value of type {type(value).__name__}")
    return converted


def write_table(path, table, *, index=True):
    """Write pandas table JSON using Python's round-trip float encoding.

    Pandas' JSON writer caps decimal precision. Rounding a nearly constant
    paired difference can change its estimability, so analysis handoffs must
    preserve the exact finite float values. The standard table schema retains
    index names, categories and extension dtypes for ordinary pandas readers.
    """
    schema = build_table_schema(table, index=index)
    if index:
        names = [field["name"] for field in schema["fields"][: table.index.nlevels]]
        frame = table.rename_axis(names).reset_index()
    else:
        frame = table
    records = [
        {key: _scalar(value) for key, value in row.items()}
        for row in frame.to_dict(orient="records")
    ]
    Path(path).write_text(
        json.dumps({"schema": schema, "data": records}, allow_nan=False, default=_json_default),
        encoding="utf-8",
    )


def read_table(path):
    """Read table JSON without inferring integer/object columns through floats.

    Pandas constructs a frame before applying the table schema, which can round
    large integers beside nulls or mixed real values. Decode those scalars with
    Python first and restore them using the schema-derived dtype. Pandas still
    owns category, datetime, timezone and extension-dtype interpretation.
    """
    text = Path(path).read_text(encoding="utf-8")
    table = json.loads(text)
    restore = {}
    for field in table["schema"]["fields"]:
        kind = field["type"]
        is_object = (
            kind in {"string", "any"} and "extDtype" not in field and "constraints" not in field
        )
        if kind in {"integer", "number"} or is_object:
            name = field["name"]
            restore[name] = ([row.get(name) for row in table["data"]], is_object)
            # Only placeholders enter pandas' infer-then-cast path. This also
            # avoids its JSON decoder's range error for valid subnormal floats.
            for row in table["data"]:
                row[name] = None if row.get(name) is None else 0
    if not restore:
        return pd.read_json(StringIO(text), orient="table", precise_float=True)
    primary_key = table["schema"].pop("primaryKey", None)
    frame = pd.read_json(StringIO(json.dumps(table)), orient="table", precise_float=True)
    for name, (values, is_object) in restore.items():
        dtype = object if is_object else frame[name].dtype
        frame[name] = pd.Series(values, dtype=dtype).array
    if primary_key is not None:
        frame = frame.set_index(primary_key)
        # Match pandas' established table-schema convention for unnamed indices.
        if len(frame.index.names) == 1:
            if frame.index.name == "index":
                frame.index.name = None
        else:
            frame.index.names = [
                None if isinstance(name, str) and name.startswith("level_") else name
                for name in frame.index.names
            ]
    return frame
