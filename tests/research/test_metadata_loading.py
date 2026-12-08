"""Metadata tasks must not load expression, layers, raw or unrelated embeddings."""

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from scLucid.research.runner import _load_observations
from scLucid.research.workflow import _load


@pytest.fixture
def stored(tmp_path):
    data = ad.AnnData(
        sparse.csr_matrix(np.ones((5, 4))),
        obs=pd.DataFrame({"sample": pd.Categorical(["s"] * 5)}, index=[f"c{i}" for i in range(5)]),
    )
    data.layers["counts"] = data.X.copy()
    data.raw = data.copy()
    data.obsm["xy"] = np.arange(10).reshape(5, 2).astype(float)
    data.obsm["unrelated"] = np.ones((5, 100))
    path = tmp_path / "cells.h5ad"
    data.write_h5ad(path)
    return path, data


@pytest.mark.parametrize("legacy", [False, True])
def test_observation_loaders_never_open_full_anndata(stored, monkeypatch, legacy):
    path, expected = stored
    monkeypatch.setattr(
        ad, "read_h5ad", lambda *a, **k: pytest.fail("Full AnnData load reads unrelated arrays")
    )
    value = _load_observations(path) if legacy else _load(path, "h5ad", obs_only=True)
    pd.testing.assert_frame_equal(value.obs, expected.obs)
    assert value.X is None and value.n_vars == 0
    assert not value.obsm and not value.layers and value.raw is None


def test_only_declared_obsm_arrays_are_loaded(stored, monkeypatch):
    from scLucid.research import _h5ad

    path, expected = stored
    original = path.read_bytes()
    seen = []
    native = _h5ad.read_elem

    def observe(element):
        seen.append(element.name)
        return native(element)

    monkeypatch.setattr(_h5ad, "read_elem", observe)
    value = _load(path, "h5ad", obs_only=True, obsm_keys=("xy",))
    assert seen == ["/obs", "/obsm/xy"]
    assert value.X is None and value.n_vars == 0
    assert list(value.obsm) == ["xy"]
    np.testing.assert_array_equal(value.obsm["xy"], expected.obsm["xy"])
    assert path.read_bytes() == original


@pytest.mark.parametrize("keys", [("missing",), ("xy", "xy"), ("",)])
def test_missing_or_ambiguous_coordinate_selectors_fail(stored, keys):
    path, _ = stored
    with pytest.raises((ValueError, KeyError)):
        _load(path, "h5ad", obs_only=True, obsm_keys=keys)


def test_duplicate_observation_ids_rejected_without_reading_expression(stored):
    path, data = stored
    data.obs_names = ["same"] * data.n_obs
    data.write_h5ad(path)
    with pytest.raises(ValueError, match="unique cell"):
        _load(path, "h5ad", obs_only=True, obsm_keys=("xy",))


@pytest.mark.parametrize("key", ["/X", "../X", "xy/../xy", ".", ".."])
def test_obsm_selector_cannot_traverse_hdf5_paths(stored, key):
    path, _ = stored
    with pytest.raises(ValueError, match="obsm"):
        _load(path, "h5ad", obs_only=True, obsm_keys=(key,))


@pytest.mark.parametrize("external", [False, True])
@pytest.mark.parametrize("target", ["obs", "coordinate", "column"])
def test_selected_metadata_rejects_hdf5_links(stored, tmp_path, external, target):
    path, _ = stored
    outside = tmp_path / "outside.h5ad"
    outside.write_bytes(path.read_bytes())
    with h5py.File(path, "r+") as source:
        key = {"obs": "obs", "coordinate": "obsm/xy", "column": "obs/_index"}[target]
        if external:
            del source[key]
            source[key] = h5py.ExternalLink(str(outside), "/" + key)
        else:
            source.move(key, "saved_metadata")
            source[key] = h5py.SoftLink("/saved_metadata")
    with pytest.raises(ValueError, match="link"):
        _load(path, "h5ad", obs_only=True, obsm_keys=("xy",))


@pytest.mark.parametrize("external_storage", [False, True])
def test_selected_dataset_cannot_depend_on_unhashed_external_storage(
    stored, tmp_path, external_storage
):
    path, data = stored
    outside = tmp_path / "outside.h5ad"
    outside.write_bytes(path.read_bytes())
    with h5py.File(path, "r+") as source:
        attrs = dict(source["obsm/xy"].attrs)
        del source["obsm/xy"]
        if external_storage:
            array = source["obsm"].create_dataset(
                "xy", data=data.obsm["xy"], external=[(str(tmp_path / "coordinates.raw"), 0, 80)]
            )
        else:
            layout = h5py.VirtualLayout(shape=(5, 2), dtype=float)
            layout[:] = h5py.VirtualSource(str(outside), "/obsm/xy", shape=(5, 2))
            array = source["obsm"].create_virtual_dataset("xy", layout)
        array.attrs.update(attrs)
    with pytest.raises(ValueError, match="external|virtual"):
        _load(path, "h5ad", obs_only=True, obsm_keys=("xy",))


def test_unselected_external_arrays_are_never_dereferenced(stored):
    path, expected = stored
    with h5py.File(path, "r+") as source:
        for key in ("X", "obsm/unrelated", "layers/counts", "raw/X"):
            del source[key]
            source[key] = h5py.ExternalLink("missing-payload.h5ad", "/missing")
    value = _load(path, "h5ad", obs_only=True, obsm_keys=("xy",))
    pd.testing.assert_frame_equal(value.obs, expected.obs)
    np.testing.assert_array_equal(value.obsm["xy"], expected.obsm["xy"])
    assert value.X is None and value.raw is None and not value.layers
