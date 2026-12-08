"""Table schema decoding must not round integers before restoring their dtype."""

from copy import deepcopy

import numpy as np
import pandas as pd
import pytest

from scLucid.utils._table_io import read_table, write_table


@pytest.mark.parametrize(
    "dtype, values",
    [
        ("Int64", [2**60, 2**60 + 1, None]),
        ("Int64", [-(2**60), -(2**60) - 1, None]),
        ("UInt64", [2**64 - 2, 2**64 - 1, None]),
    ],
)
@pytest.mark.parametrize("writer", ["sclucid", "pandas"])
def test_nullable_integer_values_are_exact_before_dtype_restoration(
    tmp_path, dtype, values, writer
):
    table = pd.DataFrame(
        {"value": pd.array(values, dtype=dtype)},
        index=pd.Index(["cell_c", "cell_a", "cell_b"], name="cell_id"),
    )
    before = deepcopy(table)
    path = tmp_path / "nullable.json"
    if writer == "sclucid":
        write_table(path, table)
    else:
        table.to_json(path, orient="table")
    loaded = read_table(path)
    pd.testing.assert_frame_equal(loaded, before, check_exact=True)
    pd.testing.assert_frame_equal(table, before, check_exact=True)
    assert int(loaded.value.iloc[0]) == values[0]
    assert int(loaded.value.iloc[1]) == values[1]
    assert loaded.value.iloc[2] is pd.NA


@pytest.mark.parametrize("values", [[2**60 + 1, 1.5, None], [2**60 + 1, None, -(2**60) - 1]])
@pytest.mark.parametrize("index", [False, True])
def test_mixed_numeric_object_preserves_each_json_scalar(tmp_path, values, index):
    table = pd.DataFrame({"value": pd.Series(values, dtype=object)})
    if index:
        table.index = pd.Index(["c", "a", "b"], name="observation_id")
    path = tmp_path / "mixed.json"
    write_table(path, table, index=index)
    loaded = read_table(path)
    pd.testing.assert_frame_equal(loaded, table, check_exact=True)
    for actual, expected in zip(loaded.value, values):
        assert type(actual) is type(expected)
        assert actual == expected


@pytest.mark.parametrize("kind", ["named", "multi"])
def test_large_integer_index_is_restored_without_float_inference(tmp_path, kind):
    integers = pd.Index(pd.array([2**60, 2**60 + 1, None], dtype="Int64"), name="cell_id")
    index = (
        integers
        if kind == "named"
        else pd.MultiIndex.from_arrays(
            [integers, ["s1", "s2", "s3"]], names=["cell_id", "sample_id"]
        )
    )
    table = pd.DataFrame({"value": [0.5, 1.5, 2.5]}, index=index)
    path = tmp_path / "indexed.json"
    write_table(path, table)
    pd.testing.assert_frame_equal(read_table(path), table, check_exact=True)


def test_precision_restoration_keeps_categories_dates_extensions_and_index(tmp_path):
    table = pd.DataFrame(
        {
            "large": pd.array([2**60, 2**60 + 1, None], dtype="Int64"),
            "status": pd.Categorical(
                ["ok", "review", None], categories=["review", "ok", "unused"], ordered=True
            ),
            "date": pd.to_datetime(["2026-01-01", "2026-01-02", None]),
            "time": pd.to_datetime(["2026-01-01T00:00:00Z", "2026-01-02T00:00:00Z", None]),
            "selected": pd.array([True, False, None], dtype="boolean"),
            "score": pd.array([np.nextafter(0.2, 0), 0.2, None], dtype="Float64"),
            "label": pd.array(["a", "b", None], dtype="string"),
        },
        index=pd.Index(["c", "a", "b"], name="observation_id"),
    )
    path = tmp_path / "all-types.json"
    write_table(path, table)
    pd.testing.assert_frame_equal(read_table(path), table, check_exact=True)


def test_float_round_trip_keeps_adjacent_and_subnormal_values(tmp_path):
    table = pd.DataFrame(
        {"value": [np.nextafter(0.2, 0), 0.2, np.nextafter(0.2, 1), np.nextafter(0.0, 1.0)]}
    )
    path = tmp_path / "floats.json"
    write_table(path, table, index=False)
    pd.testing.assert_frame_equal(read_table(path), table, check_exact=True)
