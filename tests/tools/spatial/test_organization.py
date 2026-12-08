"""Section-specific spatial organization with auditable missingness and replication."""

import json
from copy import deepcopy

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData
from scipy import sparse
from statsmodels.stats.multitest import multipletests

from scLucid.tools.spatial.organization import (
    _validate_parameters,
    summarize_spatial_organization,
)


def _parameters(**overrides):
    values = dict(
        features=["signal", "constant", "missing"],
        section_key="section_id",
        sample_key="sample_id",
        unit_key="patient_id",
        spatial_key="spatial",
        coordinate_unit="micrometers",
        graph={"method": "radius", "n_neigh": None, "radius": 1.1},
        mode="moran",
        n_permutations=19,
        random_state=23,
        alternative="two-sided",
        missing_policy="omit",
        min_observations=3,
        max_missing_fraction=0.25,
        feature_provenance={
            "signal": "prespecified synthetic signal, arbitrary units",
            "constant": "prespecified constant negative control",
            "missing": "prespecified synthetic signal with missing values",
        },
    )
    values.update(overrides)
    return values


def _adata():
    obs = pd.DataFrame(
        {
            "sample_id": np.repeat(["s1", "s1", "s2"], 4),
            "section_id": np.repeat(["a", "b", "a"], 4),
            "patient_id": np.repeat(["p1", "p1", "p2"], 4),
            "signal": np.tile([0.0, 0.0, 2.0, 3.0], 3),
            "constant": 1.0,
            "missing": np.tile([0.0, np.nan, 2.0, 3.0], 3),
        },
        index=[f"cell{i}" for i in range(12)],
    )
    adata = AnnData(sparse.csr_matrix(np.arange(24).reshape(12, 2)), obs=obs)
    adata.obsm["spatial"] = np.tile([[0.0, 0], [1, 0], [2, 0], [3, 0]], (3, 1))
    return adata


def test_sections_do_not_cross_and_units_do_not_count_fields_as_patients():
    data = _adata()
    result = summarize_spatial_organization(data, **_parameters())
    assert set(result) == {"table", "sections", "units", "edges", "audit"}
    table = result["table"]
    assert len(table) == 9
    assert len(result["sections"]) == 3
    assert len(result["units"]) == 2
    p1 = result["units"].set_index("unit").loc["p1"]
    assert (p1.n_samples, p1.n_sections, p1.n_observations) == (1, 2, 8)
    assert len(result["edges"]) == 9
    for edge in result["edges"].itertuples():
        for cell in (edge.source, edge.target):
            assert data.obs.loc[cell, "sample_id"] == edge.sample
            assert data.obs.loc[cell, "section_id"] == edge.section
    constant = table[table.feature == "constant"]
    assert constant.reason.eq("constant_feature").all()
    assert constant.statistic.isna().all()
    assert table.inference_level.eq("exploratory_within_section").all()
    assert not table.valid_for_publication_inference.any()
    assert result["audit"]["scientific_validation"] == "NOT_EVALUATED"


def test_missing_features_use_induced_graph_and_retain_isolates():
    result = summarize_spatial_organization(_adata(), **_parameters())
    rows = result["table"].query("feature == 'missing'")
    # Original path 0--1--2--3 loses edges 0--1 and 1--2. Never reconnect 0--2.
    assert rows.n_nodes.eq(3).all()
    assert rows.n_edges.eq(1).all()
    assert rows.n_isolates.eq(1).all()
    assert rows.n_components.eq(2).all()
    assert rows.coverage.eq(0.75).all()
    assert rows.status.eq("ok").all()
    assert result["audit"]["isolate_policy"] == "retain"


@pytest.mark.parametrize("mode", ["moran", "geary"])
def test_joint_bh_reproducible_permutations_and_no_input_mutation(mode):
    data = _adata()
    data.obsp["spatial_connectivities"] = sparse.eye(data.n_obs, format="csr")
    data.uns["existing"] = {"kept": [1, 2]}
    before = data.copy()
    a = summarize_spatial_organization(data, **_parameters(mode=mode))
    b = summarize_spatial_organization(data, **_parameters(mode=mode))
    pd.testing.assert_frame_equal(a["table"], b["table"])
    valid = a["table"].pval.notna()
    assert valid.sum() == 6
    np.testing.assert_allclose(
        a["table"].loc[valid, "pvals_adj"],
        multipletests(a["table"].loc[valid, "pval"], method="fdr_bh")[1],
    )
    assert a["table"].loc[~valid, "pvals_adj"].isna().all()
    assert a["audit"]["multiplicity"]["n_declared"] == 9
    assert a["audit"]["multiplicity"]["n_tested"] == 6
    pd.testing.assert_frame_equal(data.obs, before.obs)
    np.testing.assert_array_equal(data.obsm["spatial"], before.obsm["spatial"])
    assert (data.X != before.X).nnz == 0
    assert (data.obsp["spatial_connectivities"] != before.obsp["spatial_connectivities"]).nnz == 0
    assert data.uns == before.uns
    json.dumps(a["audit"], allow_nan=False)


def test_no_permutations_is_descriptive_without_invented_pvalues():
    result = summarize_spatial_organization(_adata(), **_parameters(n_permutations=0))
    table = result["table"]
    assert table.pval.isna().all() and table.pvals_adj.isna().all()
    assert table.loc[table.feature == "signal", "statistic"].notna().all()
    assert result["audit"]["multiplicity"]["n_tested"] == 0


@pytest.mark.parametrize(
    ("overrides", "reason"),
    [
        ({"graph": {"method": "radius", "n_neigh": None, "radius": 0.1}}, "no_edges"),
        ({"graph": {"method": "knn", "n_neigh": 4, "radius": None}}, "insufficient_neighbors"),
        ({"min_observations": 5}, "insufficient_observations"),
    ],
)
def test_unestimable_graphs_retain_all_rows(overrides, reason):
    result = summarize_spatial_organization(_adata(), **_parameters(**overrides))
    table = result["table"]
    assert len(table) == 9
    assert table.status.eq("non_estimable").all()
    assert table.reason.eq(reason).all()
    assert table.statistic.isna().all()
    assert not table.eligible.any()
    assert result["units"].n_eligible_tests.eq(0).all()


def test_undersized_section_does_not_cancel_other_sections():
    data = _adata()[[0, 4, 5, 6, 7], :].copy()
    result = summarize_spatial_organization(data, **_parameters())
    table = result["table"]
    assert len(table) == 6
    assert table.loc[table.section == "a", "reason"].eq("insufficient_observations").all()
    assert table.loc[(table.section == "b") & (table.feature == "signal"), "eligible"].all()


def test_missing_threshold_and_all_missing_remain_visible():
    data = _adata()
    data.obs.loc[data.obs.section_id == "b", "missing"] = np.nan
    result = summarize_spatial_organization(data, **_parameters(max_missing_fraction=0.2))
    rows = result["table"].query("feature == 'missing'")
    assert rows.reason.eq("excess_missingness").all()
    assert rows.pval.isna().all()
    assert rows.loc[rows.section == "b", "n_nodes"].eq(0).all()


@pytest.mark.parametrize(
    "override",
    [
        {"features": []},
        {"features": ["signal", "signal"]},
        {"feature_provenance": {"signal": "only one"}},
        {"feature_provenance": {"signal": "", "constant": "a", "missing": "b"}},
        {"section_key": " "},
        {"coordinate_unit": None},
        {"graph": {"method": "radius", "radius": 1}},
        {"graph": {"method": "radius", "n_neigh": 1, "radius": 1}},
        {"graph": {"method": "knn", "n_neigh": True, "radius": None}},
        {"graph": {"method": "radius", "n_neigh": None, "radius": np.inf}},
        {"mode": "bogus"},
        {"n_permutations": True},
        {"random_state": -1},
        {"alternative": "bogus"},
        {"missing_policy": "fill_zero"},
        {"min_observations": 2},
        {"max_missing_fraction": np.nan},
        {"max_missing_fraction": True},
    ],
)
def test_plan_and_direct_share_strict_parameter_validation(override):
    parameters = _parameters(**override)
    with pytest.raises((ValueError, TypeError)):
        _validate_parameters(parameters)
    with pytest.raises((ValueError, TypeError)):
        summarize_spatial_organization(_adata(), **parameters)


@pytest.mark.parametrize("bad", [True, "1", pd.Timestamp("2020-01-01"), pd.Timedelta("1d"), 1j])
def test_nonreal_obs_features_rejected_before_graph_build(bad, monkeypatch):
    data = _adata()
    data.obs["signal"] = [bad] * data.n_obs
    monkeypatch.setattr(
        "scLucid.tools.spatial.organization.build_spatial_neighbors",
        lambda *args, **kwargs: pytest.fail("invalid metadata reached graph build"),
    )
    with pytest.raises((ValueError, TypeError), match="signal"):
        summarize_spatial_organization(data, **_parameters())


@pytest.mark.parametrize(
    "issue",
    [
        "hierarchy",
        "missing_id",
        "collision",
        "duplicate_cells",
        "infinity",
        "bad_coords",
        "extra_dimension",
        "missing_policy",
    ],
)
def test_invalid_metadata_is_atomic(issue):
    data = _adata()
    parameters = _parameters()
    if issue == "hierarchy":
        data.obs.loc["cell0", "patient_id"] = "other"
    elif issue == "missing_id":
        data.obs.loc["cell0", "section_id"] = None
    elif issue == "collision":
        data.obs["section_id"] = [1, "1"] + ["a"] * 10
    elif issue == "duplicate_cells":
        data.obs_names = ["duplicate"] * data.n_obs
    elif issue == "infinity":
        data.obs.loc["cell0", "signal"] = np.inf
    elif issue == "bad_coords":
        data.obsm["spatial"][0, 0] = np.nan
    elif issue == "extra_dimension":
        data.obsm["spatial"] = np.zeros((data.n_obs, 3))
    else:
        parameters["missing_policy"] = "error"
    before = deepcopy(data.obs)
    with pytest.raises((ValueError, TypeError)):
        summarize_spatial_organization(data, **parameters)
    pd.testing.assert_frame_equal(data.obs, before)
    assert not data.obsp and not data.uns


def test_analysis_never_reads_expression_matrix(monkeypatch):
    data = _adata()

    def forbidden(*args, **kwargs):
        pytest.fail("Q12 accessed expression matrix")

    monkeypatch.setattr(AnnData, "X", property(forbidden))
    result = summarize_spatial_organization(data, **_parameters())
    assert len(result["table"]) == 9


def test_exact_missing_fraction_threshold_is_inclusive():
    data = _adata()[:10, :].copy()
    data.obs["sample_id"] = "one"
    data.obs["section_id"] = "one"
    data.obs["patient_id"] = "one"
    data.obs["missing"] = [np.nan] * 3 + list(range(7))
    result = summarize_spatial_organization(data, **_parameters(max_missing_fraction=0.3))
    row = result["table"].set_index("feature").loc["missing"]
    assert row.missing_fraction == 0.3
    assert row.status == "ok"


def test_nullable_numeric_features_and_zero_distance_edges():
    data = _adata()
    data.obs["missing"] = pd.array(data.obs["missing"], dtype="Float64")
    data.obsm["spatial"][1] = data.obsm["spatial"][0]
    result = summarize_spatial_organization(data, **_parameters())
    edges = result["edges"]
    assert len(edges.query("source == 'cell0' and target == 'cell1'")) == 1
    assert edges.query("source == 'cell0' and target == 'cell1'").distance.iloc[0] == 0
    assert result["sections"].n_duplicate_coordinates.sum() == 1


@pytest.mark.parametrize("empty_graph", [False, True])
def test_output_tables_roundtrip_with_null_statistics(tmp_path, empty_graph):
    from scLucid.utils._table_io import read_table, write_table

    params = _parameters()
    if empty_graph:
        params["graph"]["radius"] = 0.1
    result = summarize_spatial_organization(_adata(), **params)
    for name in ("table", "sections", "units", "edges"):
        path = tmp_path / f"{name}.json"
        write_table(path, result[name])
        restored = read_table(path)
        pd.testing.assert_frame_equal(restored, result[name])


def test_mixed_object_numeric_and_boolean_feature_is_rejected():
    data = _adata()
    data.obs["signal"] = pd.Series([True] + [1] * 11, index=data.obs_names, dtype=object)
    with pytest.raises(ValueError, match="signal"):
        summarize_spatial_organization(data, **_parameters())
