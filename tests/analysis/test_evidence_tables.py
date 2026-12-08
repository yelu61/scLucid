"""Descriptive target coverage and offline ORA preserve evidence boundaries."""

import json

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData
from scipy import sparse

from scLucid.analysis.evidence_tables import (
    overrepresentation_table,
    summarize_target_coverage,
)


def target_data():
    obj = AnnData(
        np.full((5, 2), 99.0),
        obs=pd.DataFrame(
            {
                "sample": ["s1", "s1", "s1", "s2", "s2"],
                "population": ["A", "A", "B", "A", "A"],
                "patient": ["p1", "p1", "p1", "p2", "p2"],
            },
            index=[f"c{i}" for i in range(5)],
        ),
        var=pd.DataFrame(index=["G1", "G2"]),
    )
    obj.layers["counts"] = np.array([[0, 2], [2, 0], [9, 1], [0, 0], [0, 4]])
    return obj


def coverage(obj, **kwargs):
    options = dict(
        targets=["G1", "G2", "missing"],
        sample_col="sample",
        population_col="population",
        experimental_unit_col="patient",
        layer="counts",
        expression_threshold=0,
        min_cells=2,
        reference_role="tumor-only synthetic fixture; normal reference unavailable",
    )
    options.update(kwargs)
    return summarize_target_coverage(obj, **options)


def test_target_coverage_uses_declared_layer_and_keeps_missingness():
    obj = target_data()
    before = obj.copy()
    result = coverage(obj).set_index(["sample", "population", "target"])
    row = result.loc[("s1", "A", "G1")]
    assert row.n_cells == row.measured_cells == 2
    assert row.detected_cells == 1
    assert row.fraction_detected == 0.5
    assert row.mean_expression == 1
    assert row.status == "ok"
    absent = result.loc[("s1", "A", "missing")]
    assert absent.status == "missing_gene"
    assert absent.measured_cells == 0
    assert np.isnan(absent.detected_cells)
    assert np.isnan(absent.fraction_detected)
    low_n = result.loc[("s1", "B", "G1")]
    assert low_n.status == "insufficient_cells"
    assert low_n.detected_cells == low_n.measured_cells == 1
    assert np.isnan(low_n.fraction_detected)
    assert np.isnan(low_n.mean_expression)
    assert ("s2", "B", "G1") not in result.index
    assert result.evidence_level.eq("descriptive_RNA_coverage").all()
    assert "normal" not in result.columns
    np.testing.assert_array_equal(obj.X, before.X)
    np.testing.assert_array_equal(obj.layers["counts"], before.layers["counts"])
    pd.testing.assert_frame_equal(obj.obs, before.obs)


@pytest.mark.parametrize("format_name", ["csr_matrix", "csc_matrix"])
def test_target_sparse_matches_dense_without_densification(format_name, monkeypatch):
    obj = target_data()
    expected = coverage(obj, expression_threshold=2)
    obj.layers["counts"] = getattr(sparse, format_name)(obj.layers["counts"])

    def forbid_dense(*args, **kwargs):
        raise AssertionError("sparse expression was densified")

    monkeypatch.setattr(sparse.csr_matrix, "toarray", forbid_dense)
    monkeypatch.setattr(sparse.csc_matrix, "toarray", forbid_dense)
    actual = coverage(obj, expression_threshold=2)
    pd.testing.assert_frame_equal(actual, expected)
    row = actual.loc[actual.target.eq("G2") & actual["sample"].eq("s2")].iloc[0]
    assert row.fraction_detected == 0.5


def test_duplicate_sparse_entries_are_measured_once_without_integer_overflow():
    obj = target_data()
    obj.layers["counts"] = sparse.csr_matrix(
        (
            np.array([100, 100], dtype=np.int8),
            np.array([0, 0]),
            np.array([0, 2, 2, 2, 2, 2]),
        ),
        shape=(5, 2),
    )
    before = obj.layers["counts"].data.copy()
    result = coverage(obj, expression_threshold=150)
    row = result.loc[
        result.target.eq("G1") & result["sample"].eq("s1") & result.population.eq("A")
    ].iloc[0]
    assert row.detected_cells == 1
    assert row.mean_expression == 100
    np.testing.assert_array_equal(obj.layers["counts"].data, before)


@pytest.mark.parametrize("value", [-1, np.nan, np.inf])
def test_invalid_expression_is_rejected(value):
    obj = target_data()
    obj.layers["counts"] = obj.layers["counts"].astype(float)
    obj.layers["counts"][0, 0] = value
    with pytest.raises(ValueError, match="finite nonnegative"):
        coverage(obj)


def test_target_metadata_and_identity_are_not_guessed():
    obj = target_data()
    obj.obs.loc["c0", "patient"] = "different"
    with pytest.raises(ValueError, match="one biological unit"):
        coverage(obj)
    obj = target_data()
    obj.obs.loc["c0", "population"] = " "
    with pytest.raises(ValueError, match="Complete"):
        coverage(obj)
    obj = target_data()
    obj.var_names = ["G1", "G1"]
    with pytest.raises(ValueError, match="unique"):
        coverage(obj)
    obj = target_data()
    obj.obs_names = ["c1"] * 5
    with pytest.raises(ValueError, match="unique"):
        coverage(obj)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"min_cells": True},
        {"min_cells": 0},
        {"expression_threshold": -1},
        {"expression_threshold": True},
        {"expression_threshold": np.inf},
        {"targets": ["G1", "G1"]},
        {"targets": "G1"},
        {"targets": [None]},
        {"reference_role": ""},
        {"layer": "missing"},
    ],
)
def test_target_contract_rejects_ambiguous_parameters(kwargs):
    with pytest.raises((ValueError, KeyError)):
        coverage(target_data(), **kwargs)


def ora(**kwargs):
    options = dict(
        background=["A", "B", "C", "D", "E"],
        gene_sets={"hit": ["A", "B", "outside"], "none": ["C", "D"]},
        collection_id="fixture-v1",
        source_role="descriptive cluster markers; not patient-level DE",
    )
    options.update(kwargs)
    return overrepresentation_table(["A", "B", "unknown"], **options)


def test_ora_known_combinatorial_result_and_full_bh_family():
    result = ora().set_index("term")
    hit = result.loc["hit"]
    # Drawing 2 of 5 genes: exactly the two members occurs in 1 / choose(5, 2).
    assert hit.p_value == pytest.approx(0.1)
    assert hit.q_value == pytest.approx(0.2)
    assert hit.overlap_size == hit.query_size == hit.set_size == 2
    assert hit.background_size == 5
    assert hit.query_missing_size == 1
    assert hit.set_missing_size == 1
    assert json.loads(hit.overlap_genes) == ["A", "B"]
    assert result.loc["none"].p_value == result.loc["none"].q_value == 1
    assert result.loc["none"].overlap_size == 0
    assert result.source_role.str.contains("not patient-level").all()
    assert result.multiplicity_family.eq("all eligible gene sets in this call").all()


def test_ora_size_filter_is_applied_after_universe_intersection():
    result = ora(min_set_size=2, max_set_size=2)
    assert set(result.term) == {"hit", "none"}
    result = ora(min_set_size=3)
    assert result.empty
    assert "p_value" in result.columns


def test_ora_deduplicates_gene_membership_without_inflating_overlap():
    result = overrepresentation_table(
        ["A", "A"],
        background=["A", "A", "B"],
        gene_sets={"a": ["A", "A"]},
        collection_id="fixture",
        source_role="marker",
    ).iloc[0]
    assert result.overlap_size == result.query_size == result.set_size == 1
    assert result.background_size == 2
    assert result.p_value == 0.5


@pytest.mark.parametrize(
    "kwargs",
    [
        {"background": []},
        {"background": [None]},
        {"background": "AB"},
        {"gene_sets": {}},
        {"gene_sets": {"x": "AB"}},
        {"gene_sets": {"x": [" "]}},
        {"gene_sets": {"": ["A"]}},
        {"collection_id": ""},
        {"source_role": ""},
        {"min_set_size": True},
        {"min_set_size": 0},
        {"max_set_size": 0},
    ],
)
def test_ora_rejects_malformed_or_undeclared_inputs(kwargs):
    with pytest.raises(ValueError):
        ora(**kwargs)


def test_ora_query_with_no_measured_genes_is_not_a_valid_test():
    with pytest.raises(ValueError, match="measured background"):
        ora(background=["X", "Y"])
