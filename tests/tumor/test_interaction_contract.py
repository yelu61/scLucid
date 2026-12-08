"""Descriptive interaction scores preserve missing resources and pooled scope."""

from copy import deepcopy

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from scLucid.tumor.microenvironment.interaction import (
    InteractionAnalyzer,
    find_dominant_interactions,
)


def data(sparse_input=False):
    x = np.array([[10.0, 0.0], [0.0, 10.0], [0.0, 0.0], [0.0, 0.0]])
    return ad.AnnData(
        sparse.csr_matrix(x) if sparse_input else x,
        obs=pd.DataFrame(
            {"type": ["A", "B", "A", "B"], "patient": ["p1", "p2", "p2", "p1"]}, index=list("abcd")
        ),
        var=pd.DataFrame(index=["L", "R"]),
    )


def test_missing_builtin_pairs_return_schema_and_coverage_without_crashing():
    a = data()
    result = find_dominant_interactions(a, groupby="type")
    assert result.empty
    assert {"sender", "receiver", "interaction_score"}.issubset(result)
    assert result.attrs["measured_lr_pairs"] == 0
    assert result.attrs["missing_lr_pairs"]


@pytest.mark.parametrize("sparse_input", [False, True])
def test_pooled_scores_do_not_claim_patient_support_and_inputs_remain_owned(sparse_input):
    a = data(sparse_input)
    pairs = {"toy": [("L", "R"), ("missing", "R")]}
    model = InteractionAnalyzer(pairs)
    original = deepcopy(pairs)
    before = a.copy()
    result = model.analyze_interactions(a, "type", "type")
    row = result.loc[result.sender.eq("A") & result.receiver.eq("B")].iloc[0]
    assert row.interaction_score == 25
    assert result.attrs["aggregation"] == "pooled_cell_groups"
    assert result.attrs["independent_unit_support"] == "not_assessed"
    assert result.attrs["scientific_validation"] == "NOT_EVALUATED"
    assert result.attrs["missing_lr_pairs"] == [
        {"category": "toy", "ligand": "missing", "receptor": "R", "missing_genes": ["missing"]}
    ]
    assert not {"pvalue", "pvalue_adj"}.intersection(result.columns)
    for patient in ["p1", "p2"]:
        local = InteractionAnalyzer({"toy": [("L", "R")]}).analyze_interactions(
            a[a.obs.patient.eq(patient)], "type", "type"
        )
        assert (
            local.loc[local.sender.eq("A") & local.receiver.eq("B"), "interaction_score"].item()
            == 0
        )
    pd.testing.assert_frame_equal(a.obs, before.obs)
    assert not a.uns and pairs == original
    pairs["toy"].append(("L", "L"))
    assert model.lr_pairs == original


def test_explicit_empty_resource_stays_empty_and_unknown_method_always_fails():
    model = InteractionAnalyzer({})
    assert model.analyze_interactions(data(), "type", "type").empty
    with pytest.raises(ValueError, match="method"):
        model.analyze_interactions(data(), "type", "type", method="unknown")


@pytest.mark.parametrize(
    "fault", ["missing_label", "duplicate_gene", "negative", "infinite", "complex"]
)
def test_invalid_source_does_not_replace_previous_result(fault):
    a = data()
    model = InteractionAnalyzer({"toy": [("L", "R")]})
    previous = model.analyze_interactions(a, "type", "type").copy()
    if fault == "missing_label":
        a.obs.loc["a", "type"] = None
    elif fault == "duplicate_gene":
        a.var_names = ["L", "L"]
    elif fault == "negative":
        a.X[0, 0] = -1
    elif fault == "infinite":
        a.X[0, 0] = np.inf
    else:
        a.X = a.X.astype(complex) + 1j
    with pytest.raises(ValueError):
        model.analyze_interactions(a, "type", "type")
    pd.testing.assert_frame_equal(model.interaction_scores_, previous)


@pytest.mark.parametrize("top_n", [0, -1, True, 1.5])
def test_top_n_is_a_positive_integer_even_for_empty_results(top_n):
    with pytest.raises(ValueError, match="top_n"):
        find_dominant_interactions(data(), groupby="type", top_n=top_n)
