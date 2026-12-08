"""Cluster marker discovery consumes its declared expression source."""

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData

from scLucid.analysis.config import AnalysisWorkflowConfig, ClusteringConfig, DifferentialConfig
from scLucid.analysis.workflow import run_standard_analysis


def _data():
    expression = np.log1p(
        np.array([[9, 1, 8], [8, 1, 7], [7, 1, 6], [1, 9, 1], [1, 8, 1], [1, 7, 1]], dtype=float)
    )
    data = AnnData(
        expression.copy(),
        obs=pd.DataFrame(
            {"cluster": pd.Categorical(["a"] * 3 + ["b"] * 3)}, index=[f"c{i}" for i in range(6)]
        ),
        var=pd.DataFrame(index=["A", "B", "Full_gene"]),
    )
    data.raw = data.copy()
    data = data[:, ["A", "B"]].copy()
    data.layers["log1p"] = data.X.copy()
    data.X = np.full(data.shape, -1.0)
    return data


@pytest.mark.parametrize(
    "layer,use_raw,expected", [("log1p", False, {"A", "B"}), (None, True, {"A", "B", "Full_gene"})]
)
def test_marker_workflow_preserves_declared_expression_and_full_raw_genes(layer, use_raw, expected):
    data = _data()
    config = AnalysisWorkflowConfig(
        clustering=ClusteringConfig(key_added="cluster"),
        de=DifferentialConfig(layer=layer, use_raw=use_raw),
        annotation=None,
        report=False,
        plot=False,
    )
    before = config.model_dump()
    x, expression, raw = data.X, data.layers["log1p"], data.raw.X
    assert (
        run_standard_analysis(data, config=config, steps=["markers"], show_progress=False) is data
    )
    stored = data.uns["sclucid"]["analysis"]["de"]
    assert set(stored["rank_genes_groups_df"].names) == expected
    assert np.isfinite(stored["rank_genes_groups_df"].logfoldchanges).all()
    assert stored["rank_genes_groups_params"]["layer"] == (layer or "")
    assert stored["rank_genes_groups_params"]["use_raw"] is use_raw
    assert config.model_dump() == before
    assert data.X is x and data.layers["log1p"] is expression and data.raw.X is raw


@pytest.mark.parametrize("layer,use_raw", [("missing", False), (None, True)])
def test_requested_marker_source_does_not_fall_back(layer, use_raw):
    data = _data()
    data.raw = None
    config = AnalysisWorkflowConfig(
        clustering=ClusteringConfig(key_added="cluster"),
        de=DifferentialConfig(layer=layer, use_raw=use_raw),
        annotation=None,
        report=False,
        plot=False,
    )
    with pytest.raises(Exception, match="missing|raw"):
        run_standard_analysis(data, config=config, steps=["markers"], show_progress=False)
    assert "rank_genes_groups" not in data.uns
