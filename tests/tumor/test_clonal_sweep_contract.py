"""Relative clone frequencies respect independent units and missing visits."""

import json

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData

from scLucid.tumor.heterogeneity.temporal import detect_clonal_sweep


def cells(counts):
    rows = [
        dict(patient=unit, time_point=time, clone_id=clone)
        for unit, time, clone, count in counts
        for _ in range(count)
    ]
    return AnnData(obs=pd.DataFrame(rows, index=[f"c{i}" for i in range(len(rows))]))


def test_unit_declaration_is_required_instead_of_pooled_sweep():
    obj = cells([("p1", 0, "A", 1), ("p2", 0, "B", 9), ("p1", 1, "A", 9), ("p2", 1, "B", 1)])
    with pytest.raises(ValueError, match="experimental_unit_col"):
        detect_clonal_sweep(obj)


def test_sampling_swap_cannot_create_cross_patient_sweep():
    obj = cells([("p1", 0, "A", 1), ("p2", 0, "B", 9), ("p1", 1, "A", 9), ("p2", 1, "B", 1)])
    before = obj.obs.copy(deep=True)
    result = detect_clonal_sweep(obj, experimental_unit_col="patient")
    assert len(result) == 4
    assert not result.is_sweep.any()
    assert result.frequency.eq(1).all()
    assert result.comparison_status.eq("ok").all()
    assert result.attrs["scientific_validation"] == "NOT_EVALUATED"
    pd.testing.assert_frame_equal(obj.obs, before)
    assert not obj.uns


def test_real_within_unit_increase_and_local_clone_names_are_separate():
    obj = cells(
        [
            ("p1", 0, "A", 1),
            ("p1", 0, "B", 9),
            ("p1", 1, "A", 9),
            ("p1", 1, "B", 1),
            ("p2", 0, "A", 5),
            ("p2", 0, "B", 5),
            ("p2", 1, "A", 5),
            ("p2", 1, "B", 5),
        ]
    )
    result = detect_clonal_sweep(obj, experimental_unit_col="patient", time_order=[0, 1])
    assert len(result) == 8
    assert result.loc[result.unit.eq("p1") & result.clone.eq("A"), "is_sweep"].all()
    assert not result.loc[result.unit.eq("p2"), "is_sweep"].any()
    assert result.loc[result.unit.eq("p1") & result.clone.eq("A"), "fold_change"].eq(9).all()


def test_missing_visit_is_na_and_cannot_be_a_sweep():
    obj = cells(
        [
            ("p1", 0, "A", 1),
            ("p1", 2, "A", 9),
            ("p2", 0, "B", 2),
            ("p2", 1, "B", 2),
            ("p2", 2, "B", 2),
        ]
    )
    result = detect_clonal_sweep(obj, experimental_unit_col="patient", time_order=[0, 1, 2])
    p1 = result.loc[result.unit.eq("p1")]
    missing = p1.loc[p1.time_point.eq(1)].iloc[0]
    assert (
        pd.isna(missing.frequency) and pd.isna(missing.n_cells) and pd.isna(missing.n_clone_cells)
    )
    assert not missing.time_observed
    assert p1.is_sweep.isna().all()
    assert p1.comparison_status.eq("non_estimable").all()
    assert p1.reason.eq("missing_timepoints").all()


def test_observed_absence_is_zero_but_zero_baseline_has_no_pseudocount_fold_change():
    obj = cells([("p1", 0, "B", 10), ("p1", 1, "A", 9), ("p1", 1, "B", 1)])
    result = detect_clonal_sweep(obj, experimental_unit_col="patient", time_order=[0, 1])
    observed = result.loc[result.clone.eq("A")]
    assert observed.loc[observed.time_point.eq(0), "frequency"].eq(0).all()
    assert observed.is_sweep.all() and observed.fold_change.isna().all()


def test_string_times_need_explicit_order_and_planned_unobserved_visits_are_retained():
    obj = cells([("p1", "baseline", "A", 3), ("p1", "after", "A", 3)])
    with pytest.raises(ValueError, match="time_order"):
        detect_clonal_sweep(obj, experimental_unit_col="patient")
    result = detect_clonal_sweep(
        obj, experimental_unit_col="patient", time_order=["baseline", "middle", "after"]
    )
    assert result.time_point.tolist() == ["baseline", "middle", "after"]
    assert result.frequency.isna().sum() == 1


@pytest.mark.parametrize("threshold", [True, np.nan, np.inf, -0.1, 1.1])
def test_invalid_thresholds_rejected(threshold):
    with pytest.raises(ValueError, match="frequency_threshold"):
        detect_clonal_sweep(
            cells([("p1", 0, "A", 3)]),
            experimental_unit_col="patient",
            frequency_threshold=threshold,
        )


@pytest.mark.parametrize("column", ["patient", "time_point", "clone_id"])
def test_missing_assignment_metadata_is_rejected_without_changing_input(column):
    obj = cells([("p1", 0, "A", 3), ("p1", 1, "A", 3)])
    obj.obs.loc[obj.obs_names[0], column] = None
    original = obj.obs.copy(deep=True)
    with pytest.raises(ValueError, match="complete|Times"):
        detect_clonal_sweep(obj, experimental_unit_col="patient")
    pd.testing.assert_frame_equal(obj.obs, original)


def test_missing_visit_trajectory_roundtrips_with_nullable_counts_and_flags(tmp_path):
    from scLucid.utils._table_io import read_table, write_table

    result = detect_clonal_sweep(
        cells([("p1", 0, "A", 3), ("p1", 2, "A", 3)]),
        experimental_unit_col="patient",
        time_order=[0, 1, 2],
    )
    path = tmp_path / "trajectory.json"
    write_table(path, result)
    restored = read_table(path)
    pd.testing.assert_frame_equal(restored, result)
    # The low-level writer handles table values; the runtime stores attrs separately.
    assert json.loads(json.dumps(result.attrs, allow_nan=False)) == result.attrs


def test_single_visit_has_no_sweep_comparison():
    result = detect_clonal_sweep(cells([("p1", 0, "A", 3)]), experimental_unit_col="patient")
    assert result.is_sweep.isna().all()
    assert result.reason.eq("insufficient_timepoints").all()
