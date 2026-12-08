"""Spatial permutation inference uses declared tails and preserves its inputs."""

from copy import deepcopy
from itertools import permutations

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData
from scipy import sparse

from scLucid.tools.spatial import (
    SpatialAutocorrConfig,
    compute_moran_i,
    compute_spatial_autocorr,
)


def _path(n=4):
    return np.diag(np.ones(n - 1), 1) + np.diag(np.ones(n - 1), -1)


def _data(weights=None, n=4):
    data = AnnData(np.zeros((n, 2)), obs=pd.DataFrame(index=[f"cell_{i}" for i in range(n)]))
    if weights is not None:
        data.obsp["spatial_connectivities"] = weights
    return data


def _oracle(values, weights, mode):
    # Independent scalar sums, without the production sparse/matrix operations.
    n = len(values)
    mean = sum(values) / n
    denominator = sum((value - mean) ** 2 for value in values)
    total_weight = sum(weights[i, j] for i in range(n) for j in range(n))
    if mode == "moran":
        numerator = sum(
            weights[i, j] * (values[i] - mean) * (values[j] - mean)
            for i in range(n)
            for j in range(n)
        )
        return n * numerator / (total_weight * denominator)
    numerator = sum(
        weights[i, j] * (values[i] - values[j]) ** 2 for i in range(n) for j in range(n)
    )
    return (n - 1) * numerator / (2 * total_weight * denominator)


@pytest.mark.parametrize("mode", ["moran", "geary"])
@pytest.mark.parametrize("alternative", ["two-sided", "greater", "less"])
@pytest.mark.parametrize("seed", [42, 0])
def test_permutation_inference_matches_independent_oracle(mode, alternative, seed):
    weights = _path()
    values = np.arange(4, dtype=float)
    center = -1 / 3 if mode == "moran" else 1.0
    observed = _oracle(values, weights, mode)
    rng = np.random.default_rng(seed)
    simulated = [_oracle(rng.permutation(values), weights, mode) for _ in range(19)]
    if alternative == "two-sided":
        extreme = sum(abs(value - center) >= abs(observed - center) - 1e-14 for value in simulated)
    elif alternative == "greater":
        extreme = sum(value >= observed - 1e-14 for value in simulated)
    else:
        extreme = sum(value <= observed + 1e-14 for value in simulated)

    result = compute_spatial_autocorr(
        _data(sparse.csr_matrix(weights)),
        values,
        SpatialAutocorrConfig(
            mode=mode, n_permutations=19, random_state=seed, alternative=alternative
        ),
    )
    assert result[f"{mode}_{'i' if mode == 'moran' else 'c'}"] == pytest.approx(observed)
    assert result["pval"] == pytest.approx((extreme + 1) / 20)
    assert result["null_center"] == pytest.approx(center)
    assert result["n_permutations"] == result["n_permutations_performed"] == 19
    assert result["random_state"] == seed
    assert result["alternative"] == alternative
    assert result["status"] == "ok"
    assert result["reason"] is None


def test_exhaustive_small_graph_confirms_moran_null_center_and_two_sided_tail():
    weights = _path()
    values = np.arange(4, dtype=float)
    distribution = np.array([_oracle(p, weights, "moran") for p in permutations(values)])
    assert distribution.mean() == pytest.approx(-1 / 3)
    # Four of 24 arrangements are as far from the null as the ordered path;
    # comparing absolute I to zero would incorrectly count fourteen.
    assert np.count_nonzero(abs(distribution + 1 / 3) >= 2 / 3 - 1e-14) == 4
    assert np.count_nonzero(abs(distribution) >= 1 / 3 - 1e-14) == 14
    assert compute_moran_i(_data(sparse.csr_matrix(weights)), values, 19)["pval"] == 0.15


@pytest.mark.parametrize("mode", ["moran", "geary"])
@pytest.mark.parametrize("as_sparse", [False, True])
def test_supplied_asymmetric_weighted_graph_is_not_renormalized(mode, as_sparse):
    weights = np.array([[0, 2, 0], [1, 0, 3], [0, 4, 0]], dtype=float)
    values = np.array([0.0, 1.0, 3.0])
    graph = sparse.csr_matrix(weights) if as_sparse else weights.copy()
    result = compute_spatial_autocorr(_data(graph, n=3), values, SpatialAutocorrConfig(mode=mode))
    assert result[f"{mode}_{'i' if mode == 'moran' else 'c'}"] == pytest.approx(
        _oracle(values, weights, mode)
    )


@pytest.mark.parametrize("mode", ["moran", "geary"])
@pytest.mark.parametrize("case", ["constant", "no_edges", "one_observation"])
def test_undefined_statistic_has_no_p_value_or_performed_permutations(mode, case):
    n = 1 if case == "one_observation" else 4
    values = np.ones(n) if case == "constant" else np.arange(n, dtype=float)
    weights = np.zeros((n, n)) if case != "constant" else _path(n)
    result = compute_spatial_autocorr(
        _data(sparse.csr_matrix(weights), n=n),
        values,
        SpatialAutocorrConfig(mode=mode, n_permutations=99),
    )
    assert np.isnan(result[f"{mode}_{'i' if mode == 'moran' else 'c'}"])
    assert np.isnan(result["pval"])
    assert result["status"] == "non_estimable"
    expected_reason = {
        "constant": "constant_values",
        "no_edges": "no_edges",
        "one_observation": "insufficient_observations",
    }
    assert result["reason"] == expected_reason[case]
    assert result["n_permutations"] == 99
    assert result["n_permutations_performed"] == 0


@pytest.mark.parametrize(
    "values",
    [
        np.ones((4, 2)),
        np.arange(7.0),
        np.array([0.0] * 7 + [np.nan]),
        np.array([0.0] * 7 + [np.inf]),
        np.array([0.0] * 7 + [-np.inf]),
        np.array(["1"] * 8),
    ],
)
def test_invalid_values_fail_before_building_graph_or_mutating_input(values):
    data = _data(n=8)
    data.obsm["spatial"] = np.column_stack([np.arange(8), np.zeros(8)])
    before_obs, before_uns = data.obs.copy(), deepcopy(data.uns)
    with pytest.raises(ValueError, match="values|numeric|finite|dimensional|length"):
        compute_moran_i(data, values, 99)
    assert not data.obsp
    pd.testing.assert_frame_equal(data.obs, before_obs)
    assert data.uns == before_uns


def test_series_values_must_have_exact_unique_observation_ids():
    data = _data(sparse.csr_matrix(_path()))
    values = pd.Series(np.arange(4.0), index=data.obs_names)
    assert compute_moran_i(data, values)["moran_i"] == pytest.approx(1 / 3)
    for bad in [values.iloc[::-1], values.set_axis(["x", "y", "z", "w"])]:
        with pytest.raises(ValueError, match="index|identit|obs_names"):
            compute_moran_i(data, bad)
    data.obs_names = ["a", "a", "b", "c"]
    with pytest.raises(ValueError, match="unique|duplicat"):
        compute_moran_i(data, values.set_axis(data.obs_names))


@pytest.mark.parametrize("case", ["negative", "nan", "infinity", "self_loop"])
@pytest.mark.parametrize("as_sparse", [False, True])
def test_invalid_graph_is_rejected_without_changes(case, as_sparse):
    weights = _path()
    if case == "self_loop":
        weights[0, 0] = 1.0
    else:
        weights[0, 1] = {"negative": -1.0, "nan": np.nan, "infinity": np.inf}[case]
    graph = sparse.csr_matrix(weights) if as_sparse else weights.copy()
    data = _data(graph)
    with pytest.raises(ValueError, match="weights|graph|diagonal|finite|negative"):
        compute_moran_i(data, np.arange(4.0), 19)
    assert data.obsp["spatial_connectivities"] is graph
    np.testing.assert_array_equal(graph.toarray() if as_sparse else graph, weights)


def test_autobuild_respects_spatial_key_and_does_not_copy_or_write_expression(monkeypatch):
    data = _data(n=8)
    data.obsm["alternate"] = np.column_stack([np.arange(8), np.zeros(8)])
    data.layers["counts"] = np.ones(data.shape)
    data.raw = data
    data.uns["source"] = {"retain": "unchanged"}
    original_x, original_counts, original_raw = data.X, data.layers["counts"], data.raw.X
    before_obs, before_var, before_uns = data.obs.copy(), data.var.copy(), deepcopy(data.uns)

    def reject_copy(*args, **kwargs):
        raise AssertionError("Auto graph construction must not copy the input AnnData")

    monkeypatch.setattr(AnnData, "copy", reject_copy)
    result = compute_spatial_autocorr(
        data, np.arange(8.0), SpatialAutocorrConfig(spatial_key="alternate", n_permutations=19)
    )
    assert np.isfinite(result["moran_i"])
    assert 0 < result["pval"] <= 1
    assert not data.obsp
    assert data.uns == before_uns
    pd.testing.assert_frame_equal(data.obs, before_obs)
    pd.testing.assert_frame_equal(data.var, before_var)
    assert data.X is original_x
    assert data.layers["counts"] is original_counts
    assert data.raw.X is original_raw


@pytest.mark.parametrize("mode", ["moran", "geary"])
def test_existing_sparse_graph_is_not_densified_or_modified(monkeypatch, mode):
    data = _data(sparse.csr_matrix(_path()))
    graph = data.obsp["spatial_connectivities"]
    before = graph.copy()

    def reject_dense(*args, **kwargs):
        raise AssertionError("Sparse autocorrelation must not densify its graph")

    monkeypatch.setattr(sparse.csr_matrix, "toarray", reject_dense)
    compute_spatial_autocorr(
        data, np.arange(4.0), SpatialAutocorrConfig(mode=mode, n_permutations=19)
    )
    assert data.obsp["spatial_connectivities"] is graph
    np.testing.assert_array_equal(graph.data, before.data)
    np.testing.assert_array_equal(graph.indices, before.indices)
    np.testing.assert_array_equal(graph.indptr, before.indptr)


def test_legacy_wrapper_default_and_new_keyword_parameters():
    data = _data(sparse.csr_matrix(_path()))
    values = np.arange(4.0)
    default = compute_moran_i(data, values)
    assert default["moran_i"] == pytest.approx(1 / 3)
    assert np.isnan(default["pval"])
    assert default["n_permutations"] == default["n_permutations_performed"] == 0
    explicit = compute_moran_i(data, values, 19, random_state=2026, alternative="greater")
    config = SpatialAutocorrConfig(n_permutations=19, random_state=2026, alternative="greater")
    assert explicit == compute_spatial_autocorr(data, values, config)


@pytest.mark.parametrize("field", ["n_permutations", "random_state"])
@pytest.mark.parametrize("value", [True, -1, 2.5, "19"])
def test_randomization_configuration_rejects_coercions(field, value):
    with pytest.raises(ValueError):
        SpatialAutocorrConfig(**{field: value})


@pytest.mark.parametrize(
    "update",
    [
        {"mode": "unknown"},
        {"alternative": "unknown"},
        {"n_permutations": True},
        {"random_state": True},
    ],
)
def test_unvalidated_configuration_updates_cannot_change_declared_method(update):
    config = SpatialAutocorrConfig(n_permutations=19).model_copy(update=update)
    data = _data(sparse.csr_matrix(_path()))
    with pytest.raises(ValueError):
        compute_spatial_autocorr(data, np.arange(4.0), config)
