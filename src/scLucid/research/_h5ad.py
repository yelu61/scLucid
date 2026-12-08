"""Selective H5AD metadata reads without materializing expression payloads."""

import anndata as ad
import h5py
import pandas as pd
from anndata.io import read_elem


def _check_embedded(parent, key, seen):
    """Selected data must be physically bound to this file's content hash."""
    if not isinstance(parent.get(key, getlink=True), h5py.HardLink):
        raise ValueError("Selected H5AD metadata cannot use soft or external links")
    element = parent[key]
    if isinstance(element, h5py.Dataset):
        if element.is_virtual or element.external:
            raise ValueError(
                "Selected H5AD metadata cannot use virtual or external dataset storage"
            )
        return
    address = h5py.h5o.get_info(element.id).addr
    if address in seen:
        raise ValueError("Selected H5AD metadata cannot contain cyclic group links")
    for child in element:
        _check_embedded(element, child, seen | {address})


def read_metadata(path, *, obsm_keys=()):
    """Read only obs and explicitly requested aligned arrays; close every handle."""
    if (
        isinstance(obsm_keys, str)
        or any(
            not isinstance(key, str) or not key.strip() or "/" in key or key in {".", ".."}
            for key in obsm_keys
        )
        or len(set(obsm_keys)) != len(obsm_keys)
    ):
        raise ValueError("Declare unique nonempty single-component obsm keys")
    with h5py.File(path, "r") as source:
        _check_embedded(source, "obs", set())
        obs = read_elem(source["obs"])
        if not isinstance(obs, pd.DataFrame) or not obs.index.is_unique:
            raise ValueError("Analysis inputs require unique cell identifiers in obs")
        result = ad.AnnData(obs=obs)
        if obsm_keys:
            if "obsm" not in source:
                raise KeyError("Requested obsm arrays are unavailable")
            if not isinstance(source.get("obsm", getlink=True), h5py.HardLink):
                raise ValueError("Selected H5AD metadata cannot use soft or external group links")
        for key in obsm_keys:
            if "obsm" not in source or key not in source["obsm"]:
                raise KeyError(f"Requested obsm array '{key}' not found")
            _check_embedded(source["obsm"], key, set())
            result.obsm[key] = read_elem(source["obsm"][key])
    return result
