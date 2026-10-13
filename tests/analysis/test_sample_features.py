"""Sample-unit contracts and independently recomputed effects."""

from io import StringIO

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData, read_h5ad
from scipy.stats import ttest_ind, ttest_rel
from statsmodels.stats.multitest import multipletests

from scLucid.analysis import (
    build_population_features,
    compare_paired_changes,
    compare_population_features,
    leave_one_unit_out_scores,
)


def fixture_data():
    rows = []
    for i in range(8):
        count_a = (3 + i % 3) if i < 4 else (8 + i % 3)
        for cell in range(12):
            rows.append(
                dict(
                    sample=f"s{i}",
                    patient=f"p{i}",
                    condition="ctrl" if i < 4 else "tx",
                    population="A" if cell < count_a else "B",
                    state=float(i % 4),
                )
            )
    return AnnData(
        np.ones((len(rows), 2)), obs=pd.DataFrame(rows, index=[f"c{i}" for i in range(len(rows))])
    )


def build(a):
    return build_population_features(
        a,
        sample_col="sample",
        population_col="population",
        score_keys=["state"],
        metadata_cols=["patient", "condition"],
        min_cells=2,
    )


def compare(table, **overrides):
    options = dict(
        score_keys=["state"], sample_col="sample", population_col="population",
        condition_col="condition", contrasts=[("ctrl", "tx")],
        experimental_unit_col="patient", min_samples_per_condition=2,
    )
    options.update(overrides)
    return compare_population_features(table, **options)


def test_population_abundance_and_state_do_not_collapse():
    a = fixture_data()
    table = build(a)
    counts = pd.crosstab(a.obs["sample"], a.obs["population"])
    np.testing.assert_array_equal(
        table.pivot(index="sample", columns="population", values="n_cells"), counts
    )
    expected_clr = np.log(counts + 0.5).sub(np.log(counts + 0.5).mean(axis=1), axis=0)
    np.testing.assert_allclose(
        table.pivot(index="sample", columns="population", values="abundance_clr"), expected_clr
    )
    result = compare_population_features(
        table,
        score_keys=["state"],
        sample_col="sample",
        population_col="population",
        condition_col="condition",
        contrasts=[("ctrl", "tx")],
        experimental_unit_col="patient",
    )
    assert result.loc[result.score == "state", "difference"].eq(0).all()
    abundance = result.loc[(result.group == "A") & (result.score == "abundance_clr")].iloc[0]
    assert abundance.difference > 0
    assert abundance.p_value == pytest.approx(
        ttest_ind(expected_clr.A.iloc[4:], expected_clr.A.iloc[:4], equal_var=False).pvalue
    )
    assert set(result.feature_type) == {"relative_abundance", "within_population_state"}


def test_absent_population_is_zero_abundance_but_missing_state():
    a = fixture_data()
    a.obs.loc[a.obs["sample"] == "s0", "population"] = "A"
    table = build(a)
    absent = table.loc[(table["sample"] == "s0") & (table.population == "B")].iloc[0]
    assert absent.n_cells == absent.proportion == 0
    assert np.isnan(absent.state)
    assert not absent.state_eligible
    a.obs["condition"] = a.obs.condition.astype(str)
    a.obs.loc[a.obs_names[0], "condition"] = "bad"
    with pytest.raises(ValueError, match="inconsistent"):
        build(a)


def test_csv_roundtrip_preserves_fixed_denominator_and_effects():
    table = build(fixture_data())
    expected = compare(table)
    restored = pd.read_csv(StringIO(table.to_csv(index=False)))
    assert not restored.attrs
    actual = compare(restored)
    pd.testing.assert_frame_equal(actual, expected, check_dtype=False, atol=1e-12)
    assert actual.population_universe.eq('["A", "B"]').all()
    assert actual.state_min_cells.eq(2).all()
    assert actual.multiplicity_family.nunique() == 1


def test_h5ad_categorical_samples_with_distinct_totals_have_numeric_denominators(tmp_path):
    adata = fixture_data()
    positions = np.concatenate([
        indices[:12 - number]
        for number, indices in enumerate(adata.obs.groupby("sample").indices.values())
    ])
    adata = adata[positions].copy()
    path = tmp_path / "unequal_depth_samples.h5ad"
    adata.write_h5ad(path)
    restored = read_h5ad(path)
    assert isinstance(restored.obs["sample"].dtype, pd.CategoricalDtype)
    expected_totals = restored.obs.groupby("sample", observed=True).size()
    assert expected_totals.nunique() == 8
    table = build(restored)
    assert pd.api.types.is_integer_dtype(table.total_cells)
    np.testing.assert_array_equal(
        table.groupby("sample", observed=True).total_cells.first(), expected_totals
    )
    np.testing.assert_allclose(table.groupby("sample", observed=True).proportion.sum(), 1.0)
    np.testing.assert_allclose(table.proportion, table.n_cells / table.total_cells)
    numeric_result = compare(table)
    restored.obs["sample"] = restored.obs["sample"].astype(str)
    reference = compare(build(restored))
    np.testing.assert_allclose(
        numeric_result[["difference", "p_value", "q_value"]],
        reference[["difference", "p_value", "q_value"]], equal_nan=True,
    )


@pytest.mark.parametrize("column", ["population_universe", "state_min_cells"])
def test_legacy_exports_require_rebuild_not_guessed_denominators(column):
    table = build(fixture_data()).drop(columns=column)
    with pytest.raises(ValueError, match="provenance is missing; rebuild"):
        compare(table)


def test_independently_built_population_universes_cannot_be_mixed():
    adata = fixture_data()
    controls = build(adata[adata.obs.condition.eq("ctrl")].copy())
    treated = adata[adata.obs.condition.eq("tx")].copy()
    treated.obs["population"] = treated.obs.population.replace({"B": "C"})
    table = pd.concat([controls, build(treated)], ignore_index=True)
    with pytest.raises(ValueError, match="Mixed or missing population_universe"):
        compare(table)


def test_missing_population_row_is_not_imputed_as_observed_zero():
    adata = fixture_data()
    adata.obs.loc[adata.obs["sample"] == "s0", "population"] = "A"
    complete = build(adata)
    effects = compare(complete)
    abundance = effects.loc[(effects.group == "B") & effects.score.eq("abundance_clr")].iloc[0]
    state = effects.loc[(effects.group == "B") & effects.score.eq("state")].iloc[0]
    assert abundance.n_units_condition1 == 4
    assert state.n_units_condition1 == 3
    missing = complete.loc[~(complete["sample"].eq("s0") & complete.population.eq("B"))]
    with pytest.raises(ValueError, match="missing rows are not zero abundance"):
        compare(missing)
    with pytest.raises(ValueError, match="Incomplete sample x population universe"):
        compare(complete.loc[complete.population.eq("A")])


def test_mixed_csv_label_types_cannot_silently_split_one_population():
    adata = fixture_data()
    adata.obs["population"] = adata.obs.population.replace({"A": "1", "B": "2"})
    table = build(adata)
    table["population"] = table.population.astype(object)
    mask = table.condition.eq("tx")
    table.loc[mask, "population"] = table.loc[mask, "population"].astype(int)
    with pytest.raises(ValueError, match="Incomplete sample x population universe"):
        compare(table)


def test_min_cells_only_changes_state_coverage_not_abundance():
    adata = fixture_data()
    permissive = build(adata)
    strict = build_population_features(
        adata, sample_col="sample", population_col="population", score_keys=["state"],
        metadata_cols=["patient", "condition"], min_cells=6,
    )
    columns = ["sample", "population", "n_cells", "total_cells", "proportion", "abundance_clr"]
    pd.testing.assert_frame_equal(permissive[columns], strict[columns])
    effects = compare(strict)
    abundance = effects.loc[effects.score.eq("abundance_clr")]
    assert abundance.n_units_condition1.eq(4).all()
    assert abundance.n_units_condition2.eq(4).all()
    assert strict.loc[strict.n_cells < 6, "state"].isna().all()
    assert effects.loc[effects.score.eq("state"), "status"].eq("insufficient_samples").all()


@pytest.mark.parametrize("column", ["n_cells", "total_cells", "proportion", "abundance_clr"])
def test_inconsistent_abundance_numbers_are_rejected(column):
    table = build(fixture_data())
    table.loc[0, column] += 1
    with pytest.raises(ValueError, match="count sum|inconsistent"):
        compare(table)


def test_state_coverage_flag_must_match_recorded_threshold():
    table = build(fixture_data())
    table.loc[0, "state_eligible"] = False
    with pytest.raises(ValueError, match="state_eligible"):
        compare(table)


def test_missing_numeric_state_is_preserved_but_text_is_rejected():
    adata = fixture_data()
    adata.obs["state"] = adata.obs.state.astype("Float64")
    adata.obs.loc[adata.obs_names[0], "state"] = pd.NA
    table = build(adata)
    affected = table.loc[table["sample"].eq("s0") & table.population.eq("A")].iloc[0]
    assert affected.state_eligible and np.isnan(affected.state)
    result = compare(table)
    assert result.loc[(result.group == "A") & result.score.eq("state"), "n_nonfinite_condition1"].iloc[0] == 1
    table["state"] = table.state.astype(object)
    table.loc[0, "state"] = "typo"
    with pytest.raises(ValueError, match="must be numeric or missing"):
        compare(table)
    adata.obs["state"] = adata.obs.state.astype(object)
    adata.obs.loc[adata.obs_names[0], "state"] = "typo"
    with pytest.raises(ValueError, match="must be numeric or missing"):
        build(adata)


@pytest.mark.parametrize("column", ["patient", "condition", "sample"])
def test_empty_unit_or_condition_metadata_is_rejected(column):
    table = build(fixture_data())
    table.loc[0, column] = " "
    with pytest.raises(ValueError, match="Complete nonempty metadata"):
        compare(table)


def test_repeated_units_require_actual_paired_design():
    table = build(fixture_data())
    table["patient"] = table.patient.replace({"p1": "p0"})
    with pytest.raises(ValueError, match="Repeated experimental units"):
        compare(table)
    table = build(fixture_data())
    table["patient"] = table["sample"].map(lambda sample: f"p{int(sample[1:]) % 4}")
    with pytest.raises(ValueError, match="explicit paired design"):
        compare(table)


def test_paired_state_missingness_does_not_drop_abundance_pairs():
    table = build(fixture_data())
    table["patient"] = table["sample"].map(lambda sample: f"p{int(sample[1:]) % 4}")
    table["state"] = table["sample"].map({
        "s0": 0, "s1": 1, "s2": 2, "s3": 3, "s4": 1, "s5": 3, "s6": 6, "s7": 8,
    }).astype(float)
    table.loc[table["sample"].eq("s4") & table.population.eq("A"), "state"] = np.nan
    result = compare(table, method="paired_t", pairing_col="patient")
    abundance = result.loc[result.group.eq("A") & result.score.eq("abundance_clr")].iloc[0]
    state = result.loc[result.group.eq("A") & result.score.eq("state")].iloc[0]
    assert abundance.n_pairs == 4
    assert state.n_pairs == 3
    assert state.n_unpaired_condition1 == 1
    assert state.difference == pytest.approx(np.mean([2, 4, 5]))
    assert state.p_value == pytest.approx(ttest_rel([3, 6, 8], [1, 2, 3]).pvalue)


def test_direction_and_bh_use_all_populations_features_and_contrasts():
    table = build(fixture_data())
    table["condition"] = table["sample"].map({
        "s0": "ctrl", "s1": "ctrl", "s2": "ctrl", "s3": "tx", "s4": "tx", "s5": "tx",
        "s6": "other", "s7": "other",
    })
    result = compare(table, contrasts=[("ctrl", "tx"), ("ctrl", "other")])
    expected_p = []
    for _, row in result.iterrows():
        group = table.loc[table.population == row.group]
        left = group.loc[group.condition == row.condition1, row.score].to_numpy()
        right = group.loc[group.condition == row.condition2, row.score].to_numpy()
        assert row.difference == pytest.approx(right.mean() - left.mean())
        expected_p.append(ttest_ind(right, left, equal_var=False).pvalue)
    np.testing.assert_allclose(result.p_value, expected_p)
    np.testing.assert_allclose(result.q_value, multipletests(expected_p, method="fdr_bh")[1])
    reverse = compare(table, contrasts=[("tx", "ctrl")])
    forward = compare(table, contrasts=[("ctrl", "tx")])
    np.testing.assert_allclose(reverse.difference, -forward.difference)
    np.testing.assert_allclose(reverse.p_value, forward.p_value)


def test_bh_family_includes_multiple_scores_and_excludes_only_nonfinite_tests():
    adata = fixture_data()
    adata.obs["second_state"] = adata.obs["sample"].map(lambda sample: float(int(sample[1:]) ** 2))
    adata.obs.loc[adata.obs["sample"].eq("s1"), "second_state"] = np.nan
    adata.obs["unmeasured_state"] = np.nan
    scores = ["state", "second_state", "unmeasured_state"]
    table = build_population_features(
        adata, sample_col="sample", population_col="population", score_keys=scores,
        metadata_cols=["patient", "condition"], min_cells=2,
    )
    result = compare(table, score_keys=scores)
    estimable = result.loc[result.score.ne("unmeasured_state")]
    expected_p = []
    for _, row in estimable.iterrows():
        group = table.loc[table.population == row.group]
        left = group.loc[group.condition.eq("ctrl"), row.score].dropna()
        right = group.loc[group.condition.eq("tx"), row.score].dropna()
        expected_p.append(ttest_ind(right, left, equal_var=False).pvalue)
    np.testing.assert_allclose(estimable.p_value, expected_p)
    np.testing.assert_allclose(estimable.q_value, multipletests(expected_p, method="fdr_bh")[1])
    assert result.loc[result.score.eq("unmeasured_state"), ["p_value", "q_value"]].isna().all().all()
    assert estimable.loc[estimable.score.eq("second_state"), "n_nonfinite_condition1"].eq(1).all()


@pytest.mark.parametrize("contrasts", [["ct"], [("ctrl", "tx"), ("ctrl", "tx")], [("ctrl", "absent")]])
def test_malformed_duplicate_or_unobserved_contrasts_are_rejected(contrasts):
    with pytest.raises(ValueError, match="contrasts|Contrast"):
        compare(build(fixture_data()), contrasts=contrasts)


def test_leave_one_patient_removes_all_population_rows_and_detects_influence():
    table = build(fixture_data())
    table.loc[table.patient == "p7", "state"] = 30
    result = leave_one_unit_out_scores(
        table,
        omit_col="patient",
        score_keys=["state"],
        sample_col="sample",
        condition_col="condition",
        contrasts=[("ctrl", "tx")],
        groupby="population",
        experimental_unit_col="patient",
        min_samples_per_condition=2,
    )
    assert len(result["omissions"]) == 16
    assert result["summary"].most_influential_omission.eq("p7").all()
    assert (
        result["omissions"]
        .loc[result["omissions"].omitted_unit == "p7", "n_units_condition2"]
        .eq(3)
        .all()
    )
    assert table.loc[table.patient == "p7", "state"].eq(30).all()


def test_leave_one_cohort_missing_condition_retains_failed_rows():
    table = build(fixture_data())
    table["cohort"] = table.condition
    result = leave_one_unit_out_scores(
        table,
        omit_col="cohort",
        score_keys=["state"],
        sample_col="sample",
        condition_col="condition",
        contrasts=[("ctrl", "tx")],
        groupby="population",
        experimental_unit_col="patient",
    )
    assert result["omissions"].status.eq("not_estimable").all()
    assert result["omissions"].difference.isna().all()
    assert result["summary"].n_estimable.eq(0).all()


def paired_table():
    return pd.DataFrame(
        [
            dict(
                patient=f"p{i}",
                visit=t,
                response="NR" if i < 4 else "R",
                value=10 * i + (i % 4 + (4 if i >= 4 else 0)) * t,
            )
            for i in range(8)
            for t in [0, 1]
        ]
    )


def changes(table):
    return compare_paired_changes(
        table,
        unit_col="patient",
        time_col="visit",
        condition_col="response",
        baseline=0,
        followup=1,
        contrast=("NR", "R"),
        score_keys=["value"],
    )


def test_change_comparison_uses_patient_changes_not_pooled_visits():
    result = changes(paired_table())
    effect = result["effects"].iloc[0]
    assert effect.difference == pytest.approx(4)
    assert effect.p_value == pytest.approx(
        ttest_ind([4, 5, 6, 7], [0, 1, 2, 3], equal_var=False).pvalue
    )
    assert result["coverage"].pair_status.eq("paired").all()


def test_incomplete_pairs_not_imputed_and_duplicate_visits_rejected():
    table = paired_table()
    result = changes(table.iloc[1:])
    assert np.isnan(result["changes"].set_index("patient").loc["p0", "value"])
    assert result["coverage"].pair_status.eq("missing_baseline").sum() == 1
    assert result["effects"].n_units_condition1.iloc[0] == 3
    with pytest.raises(ValueError, match="Repeated"):
        changes(pd.concat([table, table.iloc[:1]]))
    table.loc[0, "response"] = "R"
    with pytest.raises(ValueError, match="constant"):
        changes(table)
