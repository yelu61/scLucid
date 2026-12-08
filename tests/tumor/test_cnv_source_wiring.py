"""Explicit count layers reach the CNV backend without guessing another source."""

from copy import deepcopy
from importlib import import_module

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData

from scLucid.tumor.config import TumorAnalysisConfig
from scLucid.tumor.steps import CNVInferenceStep


def _data():
    data = AnnData(-np.ones((2, 2)), obs=pd.DataFrame(index=["a", "b"]))
    data.layers["low_counts"] = np.array([[1.0, 0.0], [0.0, 2.0]])
    data.layers["counts"] = np.full(data.shape, 100.0)
    return data


def test_step_forwards_named_low_count_layer_and_reports_actual_source(monkeypatch):
    seen = {}

    def infer(data, **kwargs):
        seen.update(kwargs)
        return data

    monkeypatch.setattr(import_module("scLucid.tumor.cnv.infercnv"), "infer_cnv", infer)
    data = _data()
    step = CNVInferenceStep(TumorAnalysisConfig(cnv_layer="low_counts"))
    assert step.run(data) is data
    assert seen["layer"] == "low_counts"
    summary = step.make_step_result().to_storage_dict()
    assert summary["outputs"]["count_layer_used"] == "low_counts"
    assert summary["outputs"]["has_count_input"] is True
    assert summary["evidence_level"] == "heuristic"


@pytest.mark.parametrize("problem", ["missing", "fractional", "negative", "infinite"])
def test_bad_explicit_counts_fail_before_backend_without_fallback(monkeypatch, problem):
    data = _data()
    if problem == "missing":
        del data.layers["low_counts"]
    else:
        data.layers["low_counts"][0, 0] = {"fractional": 0.5, "negative": -1.0, "infinite": np.inf}[
            problem
        ]
    before_obs, before_uns = data.obs.copy(), deepcopy(data.uns)
    monkeypatch.setattr(
        import_module("scLucid.tumor.cnv.infercnv"),
        "infer_cnv",
        lambda *a, **k: pytest.fail("Invalid source reached backend"),
    )
    step = CNVInferenceStep(TumorAnalysisConfig(cnv_layer="low_counts"))
    with pytest.raises(ValueError, match="count|layer"):
        step.run(data)
    pd.testing.assert_frame_equal(data.obs, before_obs)
    assert data.uns == before_uns
    assert step.get_summary()["status"] == "not_run"


def test_explicit_none_rejects_scaled_x_despite_available_counts(monkeypatch):
    data = _data()
    monkeypatch.setattr(
        import_module("scLucid.tumor.cnv.infercnv"),
        "infer_cnv",
        lambda *a, **k: pytest.fail("Invalid explicit X reached backend"),
    )
    with pytest.raises(ValueError, match="count"):
        CNVInferenceStep(TumorAnalysisConfig(cnv_layer=None)).run(data)
    assert "cnv_score" not in data.obs


@pytest.mark.parametrize("fail", [False, True])
def test_explicit_none_binds_low_count_x_and_cleans_temporary_layer(monkeypatch, fail):
    data = _data()
    data.X = data.layers["low_counts"].copy()
    data.layers["_sclucid_cnv_counts"] = np.full(data.shape, 7.0)
    before_layers = dict(data.layers)

    def infer(obj, **kwargs):
        assert obj.layers[kwargs["layer"]] is data.X
        assert kwargs["layer"] != "counts"
        if fail:
            raise RuntimeError("backend failure")
        return obj

    monkeypatch.setattr(import_module("scLucid.tumor.cnv.infercnv"), "infer_cnv", infer)
    step = CNVInferenceStep(TumorAnalysisConfig(cnv_layer=None))
    if fail:
        with pytest.raises(RuntimeError, match="backend failure"):
            step.run(data)
    else:
        assert step.run(data) is data
        assert step.get_summary()["outputs"]["count_layer_used"] is None
        assert step.get_summary()["outputs"]["has_count_input"] is True
    assert data.layers.keys() == before_layers.keys()
    assert all(data.layers[name] is matrix for name, matrix in before_layers.items())
