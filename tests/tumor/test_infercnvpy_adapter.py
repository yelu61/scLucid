"""Regression coverage for the infercnvpy adapter; no project data required."""

import importlib
import importlib.util
import os

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData, read_h5ad
from scipy import sparse

pytest.importorskip("infercnvpy")


@pytest.fixture
def adapter():
    staged = os.environ.get("SCLUCID_TEST_INFERCNVPY_SOURCE")
    if staged:
        spec = importlib.util.spec_from_file_location("cnv_adapter_under_test", staged)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        return module
    return importlib.import_module("scLucid.tumor.cnv.infercnvpy")


@pytest.fixture
def cells():
    rng = np.random.default_rng(71)
    x = np.log1p(rng.poisson(4, (24, 120))).astype(np.float32)
    x[12:, :40] += 1.3
    obs = pd.DataFrame(
        {"sample": ["a", "b"] * 12, "cell_type": ["T"] * 6 + ["NK"] * 6 + ["Other"] * 12},
        index=[f"cell_{i}" for i in range(24)],
    )
    var = pd.DataFrame(
        {
            "chromosome": ["chr1"] * 60 + ["chr2"] * 60,
            "start": np.arange(120) * 100,
            "end": np.arange(120) * 100 + 90,
        },
        index=[f"gene_{i}" for i in range(120)],
    )
    a = AnnData(sparse.csr_matrix(x), obs=obs, var=var)
    a.obsm["X_umap"] = rng.normal(size=(24, 2))
    return a


def run(adapter, cells, **kwargs):
    options = dict(
        sample_key="sample",
        ref_keys=["T", "NK"],
        window_size=10,
        step=5,
        score_groupby=None,
        find_tumor_cells=False,
        plot_heatmap=False,
        plot_umap=False,
        plot_tumor=False,
        n_jobs=1,
        key_added="test_cnv",
    )
    options.update(kwargs)
    return adapter.run_cnv_analysis(cells, **options)


@pytest.fixture
def fake_inference(adapter, monkeypatch):
    calls = []

    def infer(data, **kwargs):
        calls.append(data.obs_names.tolist())
        values = np.array([int(s.split("_")[1]) + 1 for s in data.obs_names])
        key = kwargs["key_added"]
        data.obsm[f"X_{key}"] = sparse.csr_matrix(
            values[:, None] * np.array([[1.0, -2.0, 3.0, -4.0]])
        )
        data.uns[key] = {"chr_pos": {"chr1": 0, "chr2": 2}}

    monkeypatch.setattr(adapter.cnv.tl, "infercnv", infer)
    return calls


def test_custom_key_alignment_matrix_score_and_copy(adapter, cells, fake_inference, tmp_path):
    result = run(adapter, cells, copy=True)
    np.testing.assert_allclose(result.obs.test_cnv_score, np.arange(1, 25) * 2.5)
    np.testing.assert_array_equal(result.obsm["X_test_cnv"].toarray()[:, 0], np.arange(1, 25))
    assert result.uns["test_cnv"]["chr_pos"] == {"chr1": 0, "chr2": 2}
    assert "test_cnv_score" not in cells.obs
    assert "test_cnv_tumor" not in result.obs
    assert result.uns["test_cnv_stats"]["classification"] == "not_run"
    np.testing.assert_array_equal(result.X.toarray(), cells.X.toarray())
    np.testing.assert_array_equal(result.obsm["X_umap"], cells.obsm["X_umap"])
    result.write_h5ad(tmp_path / "roundtrip.h5ad")
    restored = read_h5ad(tmp_path / "roundtrip.h5ad")
    np.testing.assert_array_equal(
        restored.obsm["X_test_cnv"].toarray(), result.obsm["X_test_cnv"].toarray()
    )


@pytest.mark.parametrize(
    "problem",
    ["missing_column", "missing_sample_ref", "nan_sample", "bad_coordinate", "negative_X"],
)
def test_preflight_no_partial_mutation(adapter, cells, fake_inference, problem):
    if problem == "missing_column":
        del cells.obs["sample"]
    elif problem == "missing_sample_ref":
        cells.obs.loc[(cells.obs["sample"] == "b") & (cells.obs.cell_type == "T"), "cell_type"] = (
            "Other"
        )
    elif problem == "nan_sample":
        cells.obs.loc["cell_0", "sample"] = None
    elif problem == "bad_coordinate":
        cells.var.iloc[0, cells.var.columns.get_loc("start")] = np.nan
    else:
        cells.X.data[0] = -1
    with pytest.raises(ValueError):
        run(adapter, cells)
    assert fake_inference == []
    assert "test_cnv_score" not in cells.obs


def test_failed_second_sample_preserves_previous_results(
    adapter, cells, monkeypatch, fake_inference
):
    cells.obs["test_cnv_score"] = 42.0
    original = adapter.cnv.tl.infercnv

    def inconsistent(data, **kwargs):
        original(data, **kwargs)
        if data.obs["sample"].iloc[0] == "b":
            data.uns["test_cnv"]["chr_pos"]["chr2"] = 1

    monkeypatch.setattr(adapter.cnv.tl, "infercnv", inconsistent)
    with pytest.raises(ValueError, match="axes differ"):
        run(adapter, cells)
    assert (cells.obs.test_cnv_score == 42).all()
    assert "X_test_cnv" not in cells.obsm


def test_existing_group_score_uses_backend_correct_key(adapter, cells, fake_inference):
    result = run(adapter, cells, score_groupby="cell_type")
    for (_, _), rows in result.obs.groupby(["sample", "cell_type"], observed=True):
        ids = [int(s.split("_")[1]) + 1 for s in rows.index]
        np.testing.assert_allclose(rows.test_cnv_score, np.mean(ids) * 2.5)


def test_cluster_score_runs_graph_before_scoring(adapter, cells, fake_inference, monkeypatch):
    events = []

    def pca(data, **kwargs):
        assert kwargs["use_rep"] == "test_cnv"
        assert kwargs["key_added"] == "test_cnv_pca"
        events.append("pca")

    def neighbors(data, **kwargs):
        assert kwargs["use_rep"] == "test_cnv_pca"
        assert kwargs["key_added"] == "test_cnv_neighbors"
        events.append("neighbors")

    def leiden(data, **kwargs):
        assert events[-2:] == ["pca", "neighbors"]
        assert kwargs["neighbors_key"] == "test_cnv_neighbors"
        data.obs[kwargs["key_added"]] = "0"
        events.append("leiden")

    monkeypatch.setattr(adapter.cnv.tl, "pca", pca)
    monkeypatch.setattr(adapter.cnv.pp, "neighbors", neighbors)
    monkeypatch.setattr(adapter.cnv.tl, "leiden", leiden)
    result = run(adapter, cells, score_groupby="cnv_leiden")
    assert set(result.obs.test_cnv_leiden) == {"a:0", "b:0"}
    assert result.obs.test_cnv_score.min() > 0


def test_disabled_classification_removes_stale_label(adapter, cells, fake_inference):
    cells.obs["test_cnv_tumor"] = 1
    cells.obs["test_cnv_leiden"] = "old"
    cells.obsm["X_test_cnv_umap"] = np.ones((cells.n_obs, 2))
    result = run(adapter, cells)
    assert "test_cnv_tumor" not in result.obs
    assert "test_cnv_leiden" not in result.obs
    assert "X_test_cnv_umap" not in result.obsm


def test_heatmap_saves_direct_path_nondefault_key(adapter, cells, fake_inference, tmp_path):
    run(adapter, cells, plot_heatmap=True, save_dir=str(tmp_path))
    assert len(list(tmp_path.glob("cnv_heatmap_*.png"))) == 2


def test_real_backend_matches_direct_call_and_layer(adapter, cells):
    cells.layers["logexpr"] = cells.X.copy()
    cells.X = sparse.csr_matrix(cells.shape, dtype=np.float32)
    result = run(adapter, cells, layer="logexpr", dynamic_threshold=None)
    for sample in ["a", "b"]:
        positions = np.flatnonzero(cells.obs["sample"].eq(sample))
        expected = AnnData(
            X=cells.layers["logexpr"][positions].copy(),
            obs=cells.obs.iloc[positions].copy(),
            var=cells.var.copy(),
        )
        adapter.cnv.tl.infercnv(
            expected,
            reference_key="cell_type",
            reference_cat=["T", "NK"],
            window_size=10,
            step=5,
            n_jobs=1,
            dynamic_threshold=None,
        )
        np.testing.assert_allclose(
            result.obsm["X_test_cnv"][positions].toarray(), expected.obsm["X_cnv"].toarray()
        )
    assert result.obs.test_cnv_score.max() > 0
    assert result.X.nnz == 0


@pytest.mark.parametrize("classify", [False, True])
def test_real_graph_umap_custom_prefix_and_tumor_option(adapter, cells, tmp_path, classify):
    result = run(
        adapter,
        cells,
        score_groupby="cnv_leiden",
        plot_umap=True,
        plot_tumor=True,
        find_tumor_cells=classify,
        save_dir=str(tmp_path),
        dynamic_threshold=None,
    )
    assert len(list(tmp_path.glob("umap_cnv_*.png"))) == 2
    assert "test_cnv_leiden" in result.obs
    assert ("test_cnv_tumor" in result.obs) == classify
    assert "X_test_cnv_umap" not in result.obsm
    assert result.obs.test_cnv_score.max() > 0
