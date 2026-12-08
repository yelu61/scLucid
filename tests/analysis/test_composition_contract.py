"""Standalone Q03 composition uses complete tables and biological replicates."""

from io import StringIO

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData
from scipy.stats import ttest_ind, ttest_rel
from statsmodels.stats.multitest import multipletests

from scLucid.analysis.composition import (
    build_composition_features,
    compare_composition_features,
)


def composition_data(*, paired=False):
    counts = [(0, 5, 3), (2, 3, 3), (3, 1, 4), (5, 2, 1), (4, 3, 1), (6, 1, 1)]
    rows = []
    for i, values in enumerate(counts):
        for population, n_cells in zip(["A", "B", "C"], values):
            rows.extend(
                dict(
                    sample=f"s{i}",
                    population=population,
                    patient=f"p{i % 3 if paired else i}",
                    condition="before" if i < 3 else "after",
                )
                for _ in range(n_cells)
            )
    obs = pd.DataFrame(rows, index=[f"c{i}" for i in range(len(rows))])
    obs["sample"] = pd.Categorical(obs["sample"], categories=[f"s{i}" for i in range(7)])
    obs["population"] = pd.Categorical(obs["population"], categories=["A", "B", "C", "unused"])
    return AnnData(obs=obs)


def build(data, **changes):
    parameters = dict(
        sample_col="sample",
        population_col="population",
        metadata_cols=["patient", "condition"],
        pseudocount=0.5,
        denominator="all captured cells in the supplied object",
    )
    return build_composition_features(data, **{**parameters, **changes})


def compare(table, **changes):
    parameters = dict(
        sample_col="sample",
        population_col="population",
        condition_col="condition",
        experimental_unit_col="patient",
        contrasts=[("before", "after")],
        method="welch",
        min_samples_per_condition=3,
    )
    return compare_composition_features(table, **{**parameters, **changes})


def test_complete_zero_preserving_table_and_analytic_clr_without_state_scores():
    data = composition_data()
    original = data.obs.copy(deep=True)
    table = build(data)
    pd.testing.assert_frame_equal(data.obs, original)
    assert len(table) == 6 * 3
    assert set(table.population.astype(str)) == {"A", "B", "C"}
    assert not any("state" in name for name in table.columns)
    first = table.loc[table["sample"].eq("s0")].set_index("population").loc[["A", "B", "C"]]
    np.testing.assert_array_equal(first.n_cells, [0, 5, 3])
    np.testing.assert_array_equal(first.total_cells, [8, 8, 8])
    np.testing.assert_allclose(first.proportion, np.array([0, 5, 3]) / 8)
    logs = np.log(np.array([0, 5, 3]) + 0.5)
    np.testing.assert_allclose(first.abundance_clr, logs - logs.mean())
    assert table.groupby("sample", observed=True).patient.nunique().eq(1).all()
    assert table.population_universe.eq('["A", "B", "C"]').all()


def test_welch_matches_independent_calculation_and_composition_only_bh_after_csv():
    table = pd.read_csv(StringIO(build(composition_data()).to_csv(index=False)))
    original = table.copy(deep=True)
    actual = compare(table).set_index("group").loc[["A", "B", "C"]]
    expected_p = []
    for population in ["A", "B", "C"]:
        values = table.loc[table.population.eq(population)]
        x = values.loc[values.condition.eq("before"), "abundance_clr"].to_numpy()
        y = values.loc[values.condition.eq("after"), "abundance_clr"].to_numpy()
        expected_p.append(ttest_ind(y, x, equal_var=False).pvalue)
        assert actual.loc[population, "difference"] == pytest.approx(y.mean() - x.mean())
    np.testing.assert_allclose(actual.p_value, expected_p)
    np.testing.assert_allclose(actual.q_value, multipletests(expected_p, method="fdr_bh")[1])
    assert actual.score.eq("abundance_clr").all()
    assert actual.feature_type.eq("relative_abundance").all()
    assert actual.n_units_condition1.eq(3).all()
    assert actual.n_units_condition2.eq(3).all()
    assert actual.multiplicity_family.str.contains("population x contrast").all()
    pd.testing.assert_frame_equal(table, original)


def test_paired_comparison_uses_patients_and_complete_pairs():
    table = build(composition_data(paired=True))
    actual = compare(table, method="paired_t", pairing_col="patient").set_index("group")
    values = table.loc[table.population.eq("A")].pivot(
        index="patient", columns="condition", values="abundance_clr"
    )
    expected = ttest_rel(values.after, values.before)
    assert actual.loc["A", "p_value"] == pytest.approx(expected.pvalue)
    assert actual.n_pairs.eq(3).all()
    with pytest.raises(ValueError, match="paired design"):
        compare(table)


@pytest.mark.parametrize(
    "fault",
    [
        "one_row",
        "population",
        "duplicate",
        "provenance",
        "counts",
        "total",
        "clr",
        "proportion",
        "mixed_denominator",
        "mixed_pseudocount",
    ],
)
def test_persisted_composition_contract_rejects_drift(fault):
    table = build(composition_data())
    if fault == "one_row":
        table = table.drop(table.index[0])
    elif fault == "population":
        table = table.loc[table.population.ne("A")]
    elif fault == "duplicate":
        table = pd.concat([table, table.iloc[[0]]], ignore_index=True)
    elif fault == "provenance":
        table = table.drop(columns="population_universe")
    elif fault == "counts":
        table["n_cells"] = table.n_cells.astype(float)
        table.loc[0, "n_cells"] = 0.5
    elif fault == "total":
        table.loc[0, "total_cells"] += 1
    elif fault == "clr":
        table.loc[0, "abundance_clr"] += 0.1
    elif fault == "proportion":
        table.loc[0, "proportion"] += 0.1
    elif fault == "mixed_denominator":
        table.loc[0, "denominator"] = "another cell subset"
    else:
        table.loc[0, "clr_pseudocount"] = 1.0
    with pytest.raises(ValueError):
        compare(table)


def test_repeated_units_and_inconsistent_sample_metadata_do_not_become_replicates():
    data = composition_data()
    data.obs.loc[data.obs["sample"].eq("s1"), "patient"] = "p0"
    with pytest.raises(ValueError, match="Repeated experimental units"):
        compare(build(data))
    data = composition_data()
    data.obs.loc[data.obs.index[0], "condition"] = "after"
    with pytest.raises(ValueError, match="metadata"):
        build(data)


@pytest.mark.parametrize("unit", [None, "", " ", False])
def test_unit_must_be_explicit_even_for_direct_function_call(unit):
    with pytest.raises(ValueError, match="experimental_unit_col"):
        compare(build(composition_data()), experimental_unit_col=unit)


@pytest.mark.parametrize("value", [0, -1, np.inf, np.nan, True])
def test_pseudocount_must_be_finite_positive(value):
    with pytest.raises(ValueError, match="pseudocount"):
        build(composition_data(), pseudocount=value)


def test_missing_labels_duplicate_cell_ids_and_unobserved_only_universe_fail():
    data = composition_data()
    data.obs.loc[data.obs.index[0], "population"] = np.nan
    with pytest.raises(ValueError):
        build(data)
    data = composition_data()
    data.obs_names = ["duplicate"] * data.n_obs
    with pytest.raises(ValueError, match="unique cell"):
        build(data)
    data = composition_data()
    with pytest.raises(ValueError, match="two observed"):
        build(data[data.obs.population.eq("A")])


def test_insufficient_samples_remain_reported_without_inferential_pvalues():
    table = build(composition_data())
    result = compare(table, min_samples_per_condition=4)
    assert len(result) == 3
    assert result.status.eq("insufficient_samples").all()
    assert result.p_value.isna().all() and result.q_value.isna().all()
    assert result.difference.notna().all()


def test_all_declared_contrasts_share_one_composition_bh_family():
    table = build(composition_data())
    table["condition"] = (
        table["sample"]
        .map({"s0": "A", "s1": "A", "s2": "B", "s3": "B", "s4": "C", "s5": "C"})
        .astype(str)
    )
    result = compare(table, contrasts=[("A", "B"), ("A", "C")], min_samples_per_condition=2)
    assert len(result) == 6
    assert result.status.eq("ok").all()
    np.testing.assert_allclose(result.q_value, multipletests(result.p_value, method="fdr_bh")[1])


@pytest.mark.parametrize(
    "contrasts", [[], ["AB"], [("before", "before")], [("before", "after")] * 2]
)
def test_contrasts_are_explicit_and_unique(contrasts):
    with pytest.raises(ValueError, match="contrasts|Contrast"):
        compare(build(composition_data()), contrasts=contrasts)
