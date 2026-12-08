"""Index-sample selection and auditable frozen-feature outcome handoffs."""

import json
from copy import deepcopy

import numpy as np
import pandas as pd
import pytest

from scLucid.analysis.outcome_cohort import prepare_outcome_cohort


def _inputs():
    table = pd.DataFrame(
        {
            "sample": ["s1", "s1", "later", "s2", "s3"],
            "patient": ["p1", "p1", "p1", "p2", "p3"],
            "population": ["T", "B", "T", "B", "T"],
            "score": [1.0, 2.0, 99.0, 4.0, np.nan],
            "eligible": [True] * 5,
            "n_cells": [10] * 5,
        }
    )
    clinical = pd.DataFrame(
        {
            "patient": ["p3", "p1", "p2"],
            "index_sample": ["s3", "s1", "s2"],
            "outcome": [3.0, 1.0, np.nan],
            "unused": [1, 2, 3],
        }
    )
    return table, clinical


def _params(**changes):
    parameters = dict(
        sample_key="sample",
        unit_key="patient",
        index_sample_key="index_sample",
        population_key="population",
        feature_specs=[{"name": "T_score", "value_col": "score", "population": "T"}],
        clinical_columns=["outcome"],
        alignment="exact",
        index_definition="baseline specimen v1",
        measurement={
            "definition": "fixed score v1",
            "origin": "external_fixed",
            "evaluation_role": "development",
        },
    )
    parameters.update(changes)
    return parameters


def test_real_table_oracle_no_visit_averaging_or_population_zero_fill():
    table, clinical = _inputs()
    result = prepare_outcome_cohort(table, clinical, **_params())
    cohort = result["cohort"]
    assert set(result) == {"cohort", "selection", "coverage", "audit"}
    assert cohort.columns.tolist() == ["patient", "index_sample", "outcome", "T_score"]
    assert cohort.patient.tolist() == ["p3", "p1", "p2"]
    assert cohort.set_index("patient").loc["p1", "T_score"] == 1.0
    assert cohort.set_index("patient").loc[["p2", "p3"], "T_score"].isna().all()
    rows = result["coverage"].set_index("unit")
    assert rows.loc["p2", "reason"] == "missing_population"
    assert rows.loc["p3", "reason"] == "missing_feature_value"
    assert rows.loc["p3", "source_eligible"]
    later = result["selection"].set_index("sample").loc["later"]
    assert later.status == "excluded" and later.reason == "not_index_sample"
    assert result["audit"]["n_units"] == 3
    assert result["audit"]["clinical_missing_counts"] == {"outcome": 1}
    assert result["audit"]["scientific_validation"] == "NOT_EVALUATED"
    assert cohort.attrs["source_measurement"] is None


def test_missing_declared_index_is_not_replaced_with_another_visit():
    table, clinical = _inputs()
    clinical.loc[clinical.patient == "p1", "index_sample"] = "absent"
    result = prepare_outcome_cohort(table, clinical, **_params())
    assert np.isnan(result["cohort"].set_index("patient").loc["p1", "T_score"])
    assert result["coverage"].set_index("unit").loc["p1", "reason"] == "missing_index_sample"
    missing = result["selection"].query("sample == 'absent'").iloc[0]
    assert not missing.source_present


def test_low_coverage_never_becomes_a_finite_outcome_feature():
    table, clinical = _inputs()
    table.loc[0, "eligible"] = False
    result = prepare_outcome_cohort(table, clinical, **_params())
    assert result["coverage"].set_index("unit").loc["p1", "reason"] == "source_ineligible"
    assert np.isnan(result["cohort"].set_index("patient").loc["p1", "T_score"])


@pytest.mark.parametrize(
    "issue",
    [
        "clinical_duplicate",
        "source_duplicate",
        "unit_conflict",
        "unit_mismatch",
        "index_other_patient",
        "id_collision",
        "blank_id",
    ],
)
def test_invalid_identity_rejected_without_mutating_inputs(issue):
    table, clinical = _inputs()
    if issue == "clinical_duplicate":
        clinical = pd.concat([clinical, clinical.iloc[[0]]], ignore_index=True)
    elif issue == "source_duplicate":
        table = pd.concat([table, table.iloc[[0]]], ignore_index=True)
    elif issue == "unit_conflict":
        table.loc[1, "patient"] = "p2"
    elif issue == "unit_mismatch":
        clinical.loc[0, "patient"] = "extra"
    elif issue == "index_other_patient":
        clinical.loc[clinical.patient == "p1", "index_sample"] = "s3"
    elif issue == "id_collision":
        table.loc[table.patient == "p1", "patient"] = 1
        clinical.loc[clinical.patient == "p1", "patient"] = "1"
    else:
        table.loc[0, "sample"] = " "
    before_table, before_clinical = table.copy(deep=True), clinical.copy(deep=True)
    with pytest.raises(ValueError):
        prepare_outcome_cohort(table, clinical, **_params())
    pd.testing.assert_frame_equal(table, before_table)
    pd.testing.assert_frame_equal(clinical, before_clinical)


@pytest.mark.parametrize(
    "bad", [True, "1", pd.Timestamp("2020-01-01"), pd.Timedelta("1d"), complex(1), np.inf]
)
def test_source_scores_are_real_numeric_and_finite_or_missing(bad):
    table, clinical = _inputs()
    table["score"] = [bad] * len(table)
    with pytest.raises(ValueError, match="score|numeric|infinite"):
        prepare_outcome_cohort(table, clinical, **_params())


@pytest.mark.parametrize(
    "change",
    [
        {"alignment": "inner"},
        {"clinical_columns": ["patient"]},
        {"feature_specs": [{"name": "outcome", "value_col": "score", "population": "T"}]},
        {"feature_specs": [{"name": "x", "value_col": "score"}]},
        {"population_key": None},
        {"index_definition": ""},
        {
            "measurement": {
                "definition": "v1",
                "origin": "unknown",
                "evaluation_role": "development",
            }
        },
    ],
)
def test_invalid_parameter_contract_is_rejected(change):
    with pytest.raises(ValueError):
        prepare_outcome_cohort(*_inputs(), **_params(**change))


def _program_inputs():
    table = pd.DataFrame(
        {
            "sample_id": ["s1", "s2"],
            "patient_id": ["p1", "p2"],
            "usage::P1": [0.25, np.nan],
            "definition_id": ["MODEL_v1"] * 2,
            "feature_definition": ["FEATURE_v1"] * 2,
        }
    )
    actual = {
        "kind": "program_sample_features",
        "definition_id": "MODEL_v1",
        "feature_definition": "FEATURE_v1",
        "feature_cols": ["usage::P1"],
        "sample_col": "sample_id",
        "experimental_unit_col": "patient_id",
        "feature_scale": "program_usage_fraction",
        "evaluation_role": "independent_evaluation",
        "reference_manifest_sha256": "a" * 64,
        "projection_source_sha256": "b" * 64,
        "discovery_roles_recorded": True,
        "independence_status": "disjoint_declared_identifiers",
        "unit_overlap": [],
        "sample_overlap": [],
        "cell_overlap": [],
        "query_patient_ids": ["p1", "p2"],
        "discovery_patient_ids": ["training"],
    }
    table.attrs["measurement"] = actual
    coverage = pd.DataFrame(
        {
            "sample_id": ["s1", "s2"],
            "patient_id": ["p1", "p2"],
            "program_id": ["P1"] * 2,
            "definition_id": ["MODEL_v1"] * 2,
            "feature_definition": ["FEATURE_v1"] * 2,
            "mean_usage_fraction": [0.25, np.nan],
            "status": ["ok", "non_estimable"],
            "reason": ["", "insufficient_valid_cells"],
            "n_input": [12, 2],
            "n_selected": [12, 2],
            "n_valid": [10, 1],
            "valid_fraction": [10 / 12, 0.5],
            "gene_coverage": [0.9, 0.9],
            "spectrum_coverage": [0.8, 0.8],
            "source_status": ["not_assessed"] * 2,
        }
    )
    clinical = pd.DataFrame(
        {"patient_id": ["p2", "p1"], "index_sample": ["s2", "s1"], "outcome": [0, 1]}
    )
    parameters = _params(
        sample_key="sample_id",
        unit_key="patient_id",
        population_key=None,
        feature_specs=[{"name": "program", "value_col": "usage::P1", "population": None}],
        measurement={
            "definition": "frozen usage v1",
            "origin": "frozen_discovery",
            "evaluation_role": "independent_evaluation",
        },
    )
    return table, clinical, coverage, parameters


def test_program_binding_retains_real_measurement_and_per_program_coverage():
    table, clinical, coverage, parameters = _program_inputs()
    before = deepcopy((table, clinical, coverage, parameters))
    result = prepare_outcome_cohort(table, clinical, coverage=coverage, **parameters)
    assert result["cohort"].set_index("patient_id").loc["p1", "program"] == 0.25
    assert result["cohort"].attrs == {
        "measurement": parameters["measurement"],
        "source_measurement": table.attrs["measurement"],
        "index_definition": parameters["index_definition"],
    }
    row = result["coverage"].set_index("unit").loc["p2"]
    assert row.reason == "insufficient_valid_cells"
    assert row.source_n_valid == 1 and row.source_gene_coverage == 0.9
    assert result["coverage"].set_index("unit").loc["p1", "eligible"]
    assert result["audit"]["source_measurement"] == table.attrs["measurement"]
    json.dumps(result["audit"], allow_nan=False)
    for actual, saved in zip((table, clinical, coverage), before[:3]):
        pd.testing.assert_frame_equal(actual, saved)
        assert actual.attrs == saved.attrs
    assert parameters == before[3]


@pytest.mark.parametrize(
    "issue",
    [
        "missing_coverage",
        "missing_attrs",
        "role_change",
        "origin_change",
        "wrong_definition",
        "wrong_unit",
        "wrong_value",
        "missing_row",
        "duplicate_row",
        "wrong_program",
    ],
)
def test_program_sources_cannot_be_detached_or_relabelled(issue):
    table, clinical, coverage, parameters = _program_inputs()
    if issue == "missing_coverage":
        coverage = None
    elif issue == "missing_attrs":
        table.attrs.clear()
    elif issue == "role_change":
        parameters["measurement"]["evaluation_role"] = "development"
    elif issue == "origin_change":
        parameters["measurement"]["origin"] = "external_fixed"
    elif issue == "wrong_definition":
        coverage.loc[0, "feature_definition"] = "OTHER"
    elif issue == "wrong_unit":
        coverage.loc[0, "patient_id"] = "p2"
    elif issue == "wrong_value":
        coverage.loc[0, "mean_usage_fraction"] = 0.7
    elif issue == "missing_row":
        coverage = coverage.iloc[:1].copy()
    elif issue == "duplicate_row":
        coverage = pd.concat([coverage, coverage.iloc[[0]]], ignore_index=True)
    else:
        coverage.loc[0, "program_id"] = "P2"
    with pytest.raises(ValueError):
        prepare_outcome_cohort(table, clinical, coverage=coverage, **parameters)


def test_existing_declared_measurement_cannot_be_changed():
    table, clinical = _inputs()
    table.attrs["measurement"] = _params()["measurement"]
    params = _params()
    params["measurement"]["definition"] = "redefined v2"
    with pytest.raises(ValueError, match="measurement"):
        prepare_outcome_cohort(table, clinical, **params)


@pytest.mark.parametrize("marker", ["definition_id", "feature_definition", "usage::program"])
def test_program_identifiers_cannot_be_redeclared_as_external_scores(marker):
    table, clinical = _inputs()
    table[marker] = "unbound-program"
    with pytest.raises(ValueError, match="program|Program"):
        prepare_outcome_cohort(table, clinical, **_params())


def test_program_reference_hash_must_be_real_digest_shape():
    table, clinical, coverage, parameters = _program_inputs()
    table.attrs["measurement"]["reference_manifest_sha256"] = "unbound"
    with pytest.raises(ValueError, match="sha256"):
        prepare_outcome_cohort(table, clinical, coverage=coverage, **parameters)


@pytest.mark.parametrize("program", [False, True])
def test_successful_handoff_and_attrs_survive_public_table_encoding(tmp_path, program):
    from scLucid.utils._table_io import read_table, write_table

    if program:
        table, clinical, coverage, parameters = _program_inputs()
    else:
        table, clinical = _inputs()
        coverage, parameters = None, _params()
    result = prepare_outcome_cohort(table, clinical, coverage=coverage, **parameters)
    for port in ("cohort", "selection", "coverage"):
        path = tmp_path / f"{port}.json"
        write_table(path, result[port])
        restored = read_table(path)
        pd.testing.assert_frame_equal(restored, result[port])
    restored_attrs = json.loads(json.dumps(result["cohort"].attrs, allow_nan=False))
    assert restored_attrs == result["cohort"].attrs


def test_generic_inputs_and_measurement_are_unchanged_and_output_attrs_are_owned():
    table, clinical = _inputs()
    params = _params()
    table.attrs["measurement"] = deepcopy(params["measurement"])
    before = deepcopy((table, clinical, params))
    result = prepare_outcome_cohort(table, clinical, **params)
    result["cohort"].attrs["measurement"]["definition"] = "local change"
    result["cohort"].attrs["source_measurement"]["definition"] = "another local change"
    pd.testing.assert_frame_equal(table, before[0])
    pd.testing.assert_frame_equal(clinical, before[1])
    assert table.attrs == before[0].attrs and params == before[2]
    assert result["audit"]["measurement"] == params["measurement"]


def test_population_free_generic_table_and_missing_clinical_values_are_retained():
    table, clinical = _inputs()
    table = table.drop_duplicates("sample").drop(columns="population")
    result = prepare_outcome_cohort(
        table,
        clinical,
        **_params(
            population_key=None,
            feature_specs=[{"name": "feature", "value_col": "score", "population": None}],
        ),
    )
    assert result["cohort"].set_index("patient").loc["p2", "feature"] == 4.0
    assert np.isnan(result["cohort"].set_index("patient").loc["p2", "outcome"])


@pytest.mark.parametrize("bad_eligible", ["True", 1, None])
def test_eligibility_is_not_truthiness(bad_eligible):
    table, clinical = _inputs()
    table["eligible"] = [bad_eligible] * len(table)
    with pytest.raises(ValueError, match="eligible"):
        prepare_outcome_cohort(table, clinical, **_params())


def test_zero_cell_row_cannot_claim_an_eligible_measurement():
    table, clinical = _inputs()
    table.loc[0, "n_cells"] = 0
    with pytest.raises(ValueError, match="eligible|cells"):
        prepare_outcome_cohort(table, clinical, **_params())


def test_frozen_usage_fraction_retains_its_numeric_scale():
    table, clinical, coverage, params = _program_inputs()
    table.loc[0, "usage::P1"] = 2.0
    coverage.loc[0, "mean_usage_fraction"] = 2.0
    with pytest.raises(ValueError, match="fraction|range"):
        prepare_outcome_cohort(table, clinical, coverage=coverage, **params)


@pytest.mark.parametrize("where", ["table", "coverage"])
def test_nullable_missing_frozen_definition_is_not_a_matching_definition(where):
    table, clinical, coverage, parameters = _program_inputs()
    target = table if where == "table" else coverage
    target["definition_id"] = pd.array(["MODEL_v1", None], dtype="string")
    with pytest.raises(ValueError, match="definition_id"):
        prepare_outcome_cohort(table, clinical, coverage=coverage, **parameters)


@pytest.mark.parametrize(
    "issue",
    [
        "overlap",
        "no_discovery_ids",
        "no_query_ids",
        "duplicate_ids",
        "missing_query_unit",
        "extra_query_unit",
    ],
)
def test_independence_is_rechecked_against_actual_patient_sets(issue):
    table, clinical, coverage, parameters = _program_inputs()
    actual = table.attrs["measurement"]
    if issue == "overlap":
        actual["discovery_patient_ids"] = ["p1"]
    elif issue == "no_discovery_ids":
        del actual["discovery_patient_ids"]
    elif issue == "no_query_ids":
        del actual["query_patient_ids"]
    elif issue == "duplicate_ids":
        actual["query_patient_ids"] = ["p1", "p2", "p1"]
    elif issue == "missing_query_unit":
        actual["query_patient_ids"] = ["p1"]
    else:
        actual["query_patient_ids"].append("not_in_table")
    with pytest.raises(ValueError, match="patient|query|Independent"):
        prepare_outcome_cohort(table, clinical, coverage=coverage, **parameters)


@pytest.mark.parametrize(
    "field",
    [
        "source_status",
        "n_input",
        "n_selected",
        "n_valid",
        "valid_fraction",
        "gene_coverage",
        "spectrum_coverage",
    ],
)
def test_program_coverage_cannot_drop_required_source_evidence(field):
    table, clinical, coverage, parameters = _program_inputs()
    coverage = coverage.drop(columns=field)
    with pytest.raises(ValueError, match=field):
        prepare_outcome_cohort(table, clinical, coverage=coverage, **parameters)


@pytest.mark.parametrize(
    ("field", "bad"),
    [
        ("source_status", None),
        ("n_input", True),
        ("n_selected", 13),
        ("n_valid", 13),
        ("n_valid", 1.5),
        ("n_valid", -1),
        ("n_valid", np.nan),
        ("valid_fraction", 0.1),
        ("valid_fraction", np.nan),
        ("valid_fraction", 1.1),
        ("gene_coverage", -0.1),
        ("gene_coverage", np.nan),
        ("spectrum_coverage", np.inf),
    ],
)
def test_program_coverage_checks_ranges_counts_and_completeness(field, bad):
    table, clinical, coverage, parameters = _program_inputs()
    if isinstance(bad, bool):
        coverage[field] = [bad] * len(coverage)
    else:
        if isinstance(bad, float) and pd.api.types.is_numeric_dtype(coverage[field]):
            coverage[field] = coverage[field].astype(float)
        coverage.loc[0, field] = bad
    with pytest.raises(ValueError):
        prepare_outcome_cohort(table, clinical, coverage=coverage, **parameters)


@pytest.mark.parametrize("field", ["n_excluded", "n_missing_label"])
def test_optional_count_details_must_remain_consistent(field):
    table, clinical, coverage, parameters = _program_inputs()
    coverage[field] = [99, 0]
    with pytest.raises(ValueError, match=field):
        prepare_outcome_cohort(table, clinical, coverage=coverage, **parameters)


def test_declared_sample_without_selected_cells_remains_missing_not_a_query_patient():
    table, clinical, coverage, parameters = _program_inputs()
    table.attrs["measurement"]["query_patient_ids"] = ["p1"]
    coverage.loc[1, ["n_input", "n_selected", "n_valid"]] = 0
    coverage.loc[1, "valid_fraction"] = np.nan
    coverage.loc[1, "reason"] = "no_selected_malignant_cells"
    result = prepare_outcome_cohort(table, clinical, coverage=coverage, **parameters)
    assert np.isnan(result["cohort"].set_index("patient_id").loc["p2", "program"])
    assert result["coverage"].set_index("unit").loc["p2", "reason"] == "no_selected_malignant_cells"
