"""Numeric competition keeps native components, units and unavailable evidence."""

import json
from copy import deepcopy

import numpy as np
import pandas as pd
import pytest

from scLucid.research.competition_metrics import evaluate_numeric_candidates
from scLucid.utils._table_io import read_table, write_table


@pytest.fixture
def inputs():
    reference = pd.DataFrame(
        {
            "observation_id": list("abcdef"),
            "sample_id": ["s1"] * 3 + ["s2"] * 3,
            "unit_id": ["u1"] * 3 + ["u2"] * 3,
            "reference_value": [0.0, 1.0, 2.0, 0.0, 1.0, 2.0],
            "reference_status": ["available"] * 6,
        }
    )
    predictions = pd.DataFrame(
        {
            "candidate_id": ["method"] * 6,
            "component_id": ["native"] * 6,
            "observation_id": list("abcdef"),
            "prediction_value": [0.0, 2.0, 4.0, 2.0, 1.0, 0.0],
            "eligible": [True] * 6,
            "source_status": ["measured"] * 6,
            "source_reason": [""] * 6,
        }
    )
    candidates = pd.DataFrame(
        [
            {
                "candidate_id": "method",
                "execution_status": "COMPLETED",
                "source_identity": "source1",
                "representation_id": "representation1",
                "supervision_id": "root1",
                "quantity_id": "quantity1",
                "scale_id": "scale1",
                "value_unit": "unit1",
            }
        ]
    )
    components = pd.DataFrame(
        [
            {
                "candidate_id": "method",
                "component_id": "native",
                "component_kind": "graph_distance",
            }
        ]
    )
    options = {
        "reference_contract": {
            "target_id": "frozen_target",
            "reference_kind": "external_fixed",
            "quantity_id": "quantity1",
            "scale_id": "scale1",
            "value_unit": "unit1",
            "provenance": "Prespecified independent reference declaration",
        },
        "metric_specs": [
            {"name": "signed_spearman", "min_pairs": 3},
            {"name": "mae", "min_pairs": 1},
            {"name": "rmse", "min_pairs": 1},
        ],
        "comparison_design": {"mode": "within_unit", "comparability": "matched"},
    }
    return reference, predictions, candidates, components, options


def run(inputs):
    return evaluate_numeric_candidates(*inputs[:4], **inputs[4])


def test_signed_unit_oracle_and_absolute_errors(inputs):
    result = run(inputs)
    table = result["metrics"].set_index(["unit_id", "metric"])
    assert len(table) == 6
    assert table.loc[("u1", "signed_spearman"), "value"] == pytest.approx(1.0)
    assert table.loc[("u2", "signed_spearman"), "value"] == pytest.approx(-1.0)
    assert table.loc[("u1", "mae"), "value"] == pytest.approx(1.0)
    assert table.loc[("u1", "rmse"), "value"] == pytest.approx(np.sqrt(5 / 3))
    assert table.n_expected.eq(3).all() and table.n_paired.eq(3).all()
    assert not any("pval" in c or "winner" in c for c in table)
    assert result["audit"]["scientific_validation"] == "NOT_EVALUATED"


def test_partial_denominators_and_ineligible_finite_values(inputs):
    reference, predictions, _, _, options = inputs
    reference.loc[0, ["reference_value", "reference_status"]] = [np.nan, "unavailable"]
    predictions.loc[1, "prediction_value"] = np.nan
    predictions.loc[2, "eligible"] = False
    predictions.drop(index=3, inplace=True)
    result = run(inputs)
    coverage = result["coverage"].set_index("unit_id")
    assert coverage.loc["u1", "n_expected"] == 3
    assert coverage.loc["u1", "n_reference_defined"] == 2
    assert coverage.loc["u1", "n_prediction_defined"] == 2
    assert coverage.loc["u1", "n_ineligible"] == 1
    assert coverage.loc["u1", "n_paired"] == 0
    assert coverage.loc["u2", "n_missing_prediction_rows"] == 1
    obs = result["observations"].set_index("observation_id")
    assert obs.loc["c", "prediction_value"] == 4
    assert not obs.loc["c", "paired"]
    assert obs.loc["d", "prediction_status"] == "missing_prediction_row"
    assert len(obs) == 6


def test_all_lineages_kept_including_na_and_no_best_selection(inputs):
    _, predictions, _, components, _ = inputs
    second = predictions.copy()
    second["component_id"], second["prediction_value"] = "unassigned", np.nan
    inputs = (
        inputs[0],
        pd.concat([predictions, second]),
        inputs[2],
        pd.concat([components, components.assign(component_id="unassigned")]),
        inputs[4],
    )
    result = run(inputs)
    assert set(result["metrics"].component_id) == {"native", "unassigned"}
    missing = result["metrics"].query("component_id == 'unassigned'")
    assert missing.value.isna().all() and missing.n_expected.eq(3).all()
    assert missing.n_prediction_defined.eq(0).all()
    assert len(result["observations"]) == 12


@pytest.mark.parametrize("status", ["FAILED", "BLOCKED", "NOT_APPLICABLE"])
def test_noncompleted_candidate_retains_unknown_coverage(inputs, status):
    reference, predictions, candidates, components, options = inputs
    failed = candidates.assign(candidate_id="absent", execution_status=status)
    result = evaluate_numeric_candidates(
        reference, predictions, pd.concat([candidates, failed]), components, **options
    )
    rows = result["metrics"].query("candidate_id == 'absent'")
    assert len(rows) == 6 and rows.component_id.isna().all()
    assert rows.n_expected.eq(3).all() and rows.value.isna().all()
    assert rows.n_prediction_defined.isna().all() and rows.n_paired.isna().all()
    assert rows.status.eq(status.lower()).all()


def test_no_components_and_empty_reference_are_explicit(inputs):
    reference, predictions, candidates, components, options = inputs
    result = evaluate_numeric_candidates(
        reference, predictions.iloc[:0], candidates, components.iloc[:0], **options
    )
    assert result["metrics"].status.eq("no_components").all()
    assert result["metrics"].n_expected.eq(3).all()
    empty = evaluate_numeric_candidates(
        reference.iloc[:0], predictions.iloc[:0], candidates, components, **options
    )
    assert len(empty["metrics"]) == 3
    assert empty["metrics"].status.eq("empty_reference").all()
    assert empty["metrics"].n_expected.eq(0).all()
    assert empty["metrics"].unit_id.isna().all()


def test_null_reference_and_constant_metric_specific_status(inputs):
    inputs[0]["reference_value"] = np.nan
    inputs[0]["reference_status"] = "unavailable"
    inputs[4]["reference_contract"]["reference_kind"] = "unavailable"
    result = run(inputs)
    assert result["metrics"].value.isna().all()
    assert result["metrics"].status.eq("reference_unavailable").all()
    assert result["metrics"].n_prediction_defined.eq(3).all()
    inputs[0]["reference_value"] = 1.0
    inputs[0]["reference_status"] = "available"
    inputs[4]["reference_contract"]["reference_kind"] = "external_fixed"
    result = run(inputs)["metrics"]
    assert result.query("metric == 'signed_spearman'").status.eq("constant_reference").all()
    assert result.query("metric != 'signed_spearman'").value.notna().all()


def test_across_units_requires_frozen_single_observation_per_unit(inputs):
    inputs[4]["comparison_design"]["mode"] = "across_units"
    with pytest.raises(ValueError, match="one observation per unit"):
        run(inputs)
    inputs[0]["sample_id"] = [f"s{i}" for i in range(6)]
    inputs[0]["unit_id"] = [f"u{i}" for i in range(6)]
    result = run(inputs)
    assert len(result["metrics"]) == 3
    assert result["metrics"].n_units.eq(6).all()
    assert result["metrics"].unit_id.isna().all()


@pytest.mark.parametrize("field", ["quantity_id", "scale_id", "value_unit"])
def test_errors_require_exact_quantity_scale_and_unit(inputs, field):
    inputs[2].loc[0, field] = "different"
    with pytest.raises(ValueError, match="same quantity, scale and unit"):
        run(inputs)
    inputs[4]["metric_specs"] = [{"name": "signed_spearman", "min_pairs": 3}]
    assert len(run(inputs)["metrics"]) == 2


def test_mixed_supervision_is_explicit_and_retained(inputs):
    reference, predictions, candidates, components, options = inputs
    second = candidates.assign(candidate_id="other", supervision_id="other_root")
    combined = pd.concat([candidates, second])
    with pytest.raises(ValueError, match="matched"):
        evaluate_numeric_candidates(reference, predictions, combined, components, **options)
    options["comparison_design"]["comparability"] = "mixed_descriptive"
    result = evaluate_numeric_candidates(reference, predictions, combined, components, **options)
    assert set(result["metrics"].supervision_id) == {"root1", "other_root"}
    assert result["metrics"].comparability.eq("mixed_descriptive").all()


@pytest.mark.parametrize(
    "value", [np.inf, -np.inf, True, complex(1, 2), "1", pd.Timestamp("2020-01-01")]
)
def test_invalid_numeric_values_are_rejected_without_mutation(inputs, value):
    inputs[1]["prediction_value"] = inputs[1].prediction_value.astype(object)
    inputs[1].at[0, "prediction_value"] = value
    before = deepcopy(inputs)
    with pytest.raises(ValueError, match="numeric|finite|real"):
        run(inputs)
    for left, right in zip(inputs[:4], before[:4]):
        pd.testing.assert_frame_equal(left, right)


@pytest.mark.parametrize(
    "problem",
    [
        "unknown_observation",
        "duplicate_prediction",
        "duplicate_reference",
        "nonstring_id",
        "sample_unit_conflict",
        "unknown_component",
        "unknown_candidate",
        "nonbool_eligibility",
        "inconsistent_reference",
        "failed_with_predictions",
    ],
)
def test_invalid_identity_and_status_contracts(inputs, problem):
    reference, predictions, candidates, components, options = inputs
    if problem == "unknown_observation":
        predictions.loc[0, "observation_id"] = "unknown"
    elif problem == "duplicate_prediction":
        predictions.loc[1, "observation_id"] = "a"
    elif problem == "duplicate_reference":
        reference.loc[1, "observation_id"] = "a"
    elif problem == "nonstring_id":
        reference.loc[0, "observation_id"] = 1
    elif problem == "sample_unit_conflict":
        reference.loc[0, "unit_id"] = "other"
    elif problem == "unknown_component":
        predictions.loc[0, "component_id"] = "unknown"
    elif problem == "unknown_candidate":
        components.loc[0, "candidate_id"] = "unknown"
    elif problem == "nonbool_eligibility":
        predictions["eligible"] = "False"
    elif problem == "inconsistent_reference":
        reference.loc[0, "reference_status"] = "unavailable"
    else:
        candidates.loc[0, "execution_status"] = "FAILED"
    with pytest.raises(ValueError):
        run(inputs)


def test_immutability_row_reordering_and_json_table_roundtrip(inputs, tmp_path):
    inputs[0].attrs = {"nested": {"labels": ["original"]}}
    before = deepcopy(inputs)
    result = run(inputs)
    shuffled = tuple(frame.sample(frac=1, random_state=17) for frame in inputs[:4]) + (inputs[4],)
    reordered = run(shuffled)
    keys = ["candidate_id", "component_id", "unit_id", "metric"]
    pd.testing.assert_frame_equal(
        result["metrics"].sort_values(keys).reset_index(drop=True),
        reordered["metrics"].sort_values(keys).reset_index(drop=True),
    )
    for name in ["metrics", "coverage", "observations"]:
        path = tmp_path / f"{name}.json"
        write_table(path, result[name], index=False)
        pd.testing.assert_frame_equal(result[name], read_table(path))
    json.dumps(result["audit"], allow_nan=False)
    result["audit"]["reference_contract"]["provenance"] = "changed"
    for left, right in zip(inputs[:4], before[:4]):
        pd.testing.assert_frame_equal(left, right)
        assert left.attrs == right.attrs
    assert inputs[4] == before[4]


def test_ties_have_known_signed_rank_value(inputs):
    reference, predictions, candidates, components, options = inputs
    reference = reference.iloc[:4].copy()
    reference[["sample_id", "unit_id"]] = ["s1", "u1"]
    reference["reference_value"] = [1.0, 1.0, 2.0, 3.0]
    predictions = predictions.iloc[:4].copy()
    predictions["prediction_value"] = [1.0, 2.0, 3.0, 4.0]
    result = evaluate_numeric_candidates(reference, predictions, candidates, components, **options)
    assert result["metrics"].query("metric == 'signed_spearman'").value.iloc[0] == pytest.approx(
        np.sqrt(0.9)
    )


def test_large_integer_values_keep_order_and_unit_errors(inputs):
    base = 2**60
    inputs[0]["reference_value"] = [base + i for i in range(6)]
    inputs[1]["prediction_value"] = [base + i + 1 for i in range(6)]
    result = run(inputs)
    assert result["metrics"].value.eq(1).all()
    assert result["observations"].reference_value.tolist() == [base + i for i in range(6)]


def test_mixed_integer_reference_and_float_prediction_keep_exact_unit_errors(inputs, tmp_path):
    base = 2**53
    reference = [base + i for i in (1, 5, 9, 13, 17, 21)]
    prediction = [float(base + i) for i in (0, 4, 8, 12, 16, 20)]
    inputs[0]["reference_value"] = reference
    inputs[1]["prediction_value"] = prediction
    result = run(inputs)
    errors = result["metrics"].query("metric != 'signed_spearman'")
    assert errors.value.eq(1).all()
    assert result["observations"].reference_value.tolist() == reference
    assert result["observations"].prediction_value.tolist() == prediction
    path = tmp_path / "observations.json"
    write_table(path, result["observations"], index=False)
    restored = read_table(path)
    assert restored.reference_value.tolist() == reference
    assert restored.prediction_value.tolist() == prediction


def test_large_representable_rmse_does_not_overflow_intermediate_square(inputs):
    inputs[0]["reference_value"] = 0.0
    inputs[1]["prediction_value"] = [1e200, -1e200, 1e200] * 2
    result = run(inputs)["metrics"]
    errors = result.query("metric != 'signed_spearman'")
    np.testing.assert_allclose(errors.value, 1e200, rtol=1e-15)


def test_positive_errors_underflowing_final_float_are_not_reported_as_perfect(inputs):
    inputs[0]["sample_id"], inputs[0]["unit_id"] = "sample", "unit"
    inputs[0]["reference_value"] = 0.0
    inputs[1]["prediction_value"] = [np.nextafter(0.0, 1.0), 0.0, 0.0, 0.0, 0.0, 0.0]
    result = run(inputs)["metrics"].query("metric != 'signed_spearman'")
    assert result.value.isna().all()
    assert result.status.eq("numeric_out_of_range").all()
    inputs[1]["prediction_value"] = 0.0
    exact = run(inputs)["metrics"].query("metric != 'signed_spearman'")
    assert exact.value.eq(0).all() and exact.status.eq("ok").all()


def test_mixed_candidate_numeric_scalars_keep_exact_rank_and_original_values(inputs):
    base = 2**53
    reference = [base + i for i in (1, 5, 9, 13, 17, 21)]
    inputs[0]["reference_value"] = reference
    first = inputs[1].copy()
    first["prediction_value"] = pd.Series(reference, dtype=object)
    second = first.assign(candidate_id="float_candidate")
    second["prediction_value"] = pd.Series([float(value - 1) for value in reference], dtype=object)
    candidates = pd.concat(
        [
            inputs[2],
            inputs[2].assign(candidate_id="float_candidate"),
            inputs[2].assign(candidate_id="failed", execution_status="FAILED"),
        ]
    )
    components = pd.concat([inputs[3], inputs[3].assign(candidate_id="float_candidate")])
    result = evaluate_numeric_candidates(
        inputs[0], pd.concat([first, second]), candidates, components, **inputs[4]
    )
    metrics = result["metrics"]
    assert (
        metrics.query("candidate_id == 'method' and metric != 'signed_spearman'").value.eq(0).all()
    )
    assert (
        metrics.query("candidate_id == 'float_candidate' and metric != 'signed_spearman'")
        .value.eq(1)
        .all()
    )
    assert (
        metrics.query("candidate_id != 'failed' and metric == 'signed_spearman'").value.eq(1).all()
    )
    observed = result["observations"].query("candidate_id == 'method'").prediction_value.tolist()
    assert observed == reference and all(type(value) is int for value in observed)


def test_mixed_integer_float_ties_are_not_created_by_rank_conversion(inputs):
    base = 2**53
    inputs[0]["reference_value"] = pd.Series([base, base + 1, base + 2] * 2, dtype=object)
    inputs[1]["prediction_value"] = pd.Series(
        [float(base), base + 1, float(base + 2)] * 2, dtype=object
    )
    result = run(inputs)["metrics"]
    assert result.query("metric == 'signed_spearman'").value.eq(1).all()


@pytest.mark.parametrize(
    "problem",
    [
        "bad_mode",
        "bad_comparability",
        "bad_metric",
        "boolean_pairs",
        "too_few_spearman",
        "duplicate_metric",
        "extra_contract",
        "invalid_reference_kind",
    ],
)
def test_invalid_parameters_fail_with_clear_value_error(inputs, problem):
    options = inputs[4]
    if problem == "bad_mode":
        options["comparison_design"]["mode"] = []
    elif problem == "bad_comparability":
        options["comparison_design"]["comparability"] = []
    elif problem == "bad_metric":
        options["metric_specs"][0]["name"] = []
    elif problem == "boolean_pairs":
        options["metric_specs"][0]["min_pairs"] = True
    elif problem == "too_few_spearman":
        options["metric_specs"][0]["min_pairs"] = 2
    elif problem == "duplicate_metric":
        options["metric_specs"].append(dict(options["metric_specs"][0]))
    elif problem == "extra_contract":
        options["reference_contract"]["implicit_scaling"] = True
    else:
        options["reference_contract"]["reference_kind"] = []
    with pytest.raises(ValueError):
        run(inputs)


@pytest.mark.parametrize("state", ["FAILED", "no_components", "empty_reference", "missing"])
def test_unavailable_outputs_roundtrip_without_zero_coverage(inputs, tmp_path, state):
    reference, predictions, candidates, components, options = inputs
    if state == "FAILED":
        candidates["execution_status"] = "FAILED"
        predictions = predictions.iloc[:0]
    elif state == "no_components":
        components, predictions = components.iloc[:0], predictions.iloc[:0]
    elif state == "empty_reference":
        reference, predictions = reference.iloc[:0], predictions.iloc[:0]
    else:
        predictions["prediction_value"] = None
    result = evaluate_numeric_candidates(reference, predictions, candidates, components, **options)
    for name in ["metrics", "coverage", "observations"]:
        path = tmp_path / f"{name}.json"
        write_table(path, result[name], index=False)
        pd.testing.assert_frame_equal(result[name], read_table(path))
    if state in {"FAILED", "no_components"}:
        assert result["coverage"].n_prediction_defined.isna().all()
    elif state == "missing":
        assert result["coverage"].n_prediction_defined.eq(0).all()
        assert result["coverage"].n_prediction_na.eq(3).all()


def test_unit_size_change_does_not_pool_or_change_other_units(inputs):
    original = run(inputs)["metrics"]
    reference, predictions, candidates, components, options = inputs
    extra_ref, extra_pred = reference.iloc[:3].copy(), predictions.iloc[:3].copy()
    extra_ref["observation_id"] = extra_pred["observation_id"] = list("ghi")
    enlarged = evaluate_numeric_candidates(
        pd.concat([reference, extra_ref]),
        pd.concat([predictions, extra_pred]),
        candidates,
        components,
        **options,
    )["metrics"]
    pd.testing.assert_frame_equal(
        original.query("unit_id == 'u2'").reset_index(drop=True),
        enlarged.query("unit_id == 'u2'").reset_index(drop=True),
    )
    assert enlarged.query("unit_id == 'u1'").n_expected.eq(6).all()
    assert set(enlarged.unit_id) == {"u1", "u2"}
