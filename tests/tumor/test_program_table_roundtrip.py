"""Program directory handoffs preserve numerical inference and table identity."""

from datetime import date

import numpy as np
import pandas as pd
import pytest

from scLucid.analysis.scoring import compare_sample_scores
from scLucid.tumor.program_annotation import _read_analysis
from scLucid.tumor.programs_joint import _save_tables


def test_program_table_roundtrip_preserves_paired_estimability(tmp_path):
    table = pd.DataFrame(
        {
            "sample_id": ["a0", "a1", "a2", "b0", "b1", "b2"],
            "patient_id": ["p0", "p1", "p2"] * 2,
            "condition": ["A"] * 3 + ["B"] * 3,
            "usage::program": [0.2] * 3 + [np.nextafter(0.2, 0), 0.2, np.nextafter(0.2, 1)],
        }
    )
    design = dict(
        score_keys=["usage::program"],
        sample_col="sample_id",
        experimental_unit_col="patient_id",
        condition_col="condition",
        contrasts=[["A", "B"]],
        pairing_col="patient_id",
        method="paired_t",
        min_samples_per_condition=3,
    )
    expected = compare_sample_scores(table, **design)
    assert expected.loc[0, "status"] == "ok"
    assert expected.loc[0, "p_value"] == 1

    _save_tables(tmp_path, {"sample_table": table}, {}, {})
    restored = _read_analysis(tmp_path)["sample_table"]
    actual = compare_sample_scores(restored, **design)

    # Rounding adjacent floats to 0.2 must not turn finite paired variance into zero.
    assert actual.loc[0, "status"] == expected.loc[0, "status"]
    pd.testing.assert_frame_equal(actual, expected, check_exact=True)
    pd.testing.assert_frame_equal(restored, table, check_exact=True)


@pytest.mark.parametrize("index_kind", ["named", "multi"])
def test_program_table_roundtrip_preserves_named_indices_and_dtypes(tmp_path, index_kind):
    index = (
        pd.Index(["cell_b", "cell_a", "cell_c"], name="cell_id")
        if index_kind == "named"
        else pd.MultiIndex.from_tuples(
            [("p2", "s2"), ("p1", "s1b"), ("p1", "s1a")],
            names=["patient_id", "sample_id"],
        )
    )
    table = pd.DataFrame(
        {
            "mean_usage_fraction": [0.25, 0.5, np.nan],
            "status": pd.Categorical(
                ["ok", "review", None],
                categories=["ok", "review", "non_estimable"],
                ordered=True,
            ),
            "selected_for_fit": pd.array([True, False, pd.NA], dtype="boolean"),
        },
        index=index,
    )
    original = table.copy(deep=True)

    _save_tables(tmp_path, {"features": table}, {}, {})
    restored = _read_analysis(tmp_path)["features"]

    pd.testing.assert_frame_equal(restored, original, check_exact=True)
    pd.testing.assert_frame_equal(table, original, check_exact=True)


def test_direct_program_resume_detects_shared_table_implementation_change(tmp_path, monkeypatch):
    from scLucid.tumor.programs import run_malignant_programs
    from scLucid.utils import _table_io
    from tests.tumor.test_programs import mixture, settings

    data, _, _ = mixture()
    options = settings(data, tmp_path / "fit")
    run_malignant_programs(data, **options)
    changed = tmp_path / "changed_table_io.py"
    changed.write_text("# changed table handoff implementation\n")
    monkeypatch.setattr(_table_io, "__file__", str(changed))
    with pytest.raises(ValueError, match="Stale run"):
        run_malignant_programs(data, **{**options, "resume": True})


@pytest.mark.parametrize("categorical", [False, True])
def test_program_metadata_dates_remain_serializable(tmp_path, categorical):
    values = [date(2026, 1, 2), date(2026, 1, 3), None]
    column = pd.Categorical(pd.to_datetime(values), ordered=True) if categorical else values
    table = pd.DataFrame({"visit": column}, index=pd.Index(["s1", "s2", "s3"], name="sample_id"))
    _save_tables(tmp_path, {"sample_table": table}, {}, {})
    restored = _read_analysis(tmp_path)["sample_table"]
    pd.testing.assert_series_equal(pd.to_datetime(restored.visit), pd.to_datetime(table.visit))
    if categorical:
        assert restored.visit.cat.ordered
        assert len(restored.visit.cat.categories) == 2
