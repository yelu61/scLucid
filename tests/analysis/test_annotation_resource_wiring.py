"""The configured marker resource owns both scoring and final annotation."""

import json

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData

from scLucid.analysis.annotation.workflow import run_annotation
from scLucid.analysis.config import AnnotationConfig


@pytest.mark.parametrize("method", ["combined", "max_score", "enrichment"])
def test_local_resource_is_used_with_full_gene_raw(tmp_path, monkeypatch, method):
    rng = np.random.default_rng(8)
    counts = rng.poisson(2, size=(40, 100)).astype(float)
    counts[:20, :3] += 20
    counts[20:, 3:6] += 20
    genes = [f"g{i}" for i in range(100)]
    data = AnnData(
        np.log1p(counts),
        obs=pd.DataFrame({"cluster": ["a"] * 20 + ["b"] * 20}, index=[f"c{i}" for i in range(40)]),
        var=pd.DataFrame(index=genes),
    )
    data.raw = data.copy()
    data = data[:, 6:].copy()
    data.X[:] = -1  # Scaled/HVG X is deliberately unusable for annotation.
    original_x, original_raw = data.X.copy(), data.raw.X.copy()
    resource = tmp_path / "local.json"
    resource.write_text(
        json.dumps(
            {
                "types": [
                    {"name": "Local_A", "markers": genes[:3]},
                    {"name": "Local_B", "markers": genes[3:6]},
                ]
            }
        )
    )

    def forbidden_default(**kwargs):
        pytest.fail("An explicit local marker file must not load the default registry")

    monkeypatch.setattr(
        "scLucid.analysis.annotation.workflow.get_marker_manager", forbidden_default
    )
    config = AnnotationConfig(
        cluster_key="cluster",
        lineage_marker_config=str(resource),
        final_method=method,
        use_raw=True,
        plot=False,
    )
    before = config.model_dump()
    result = run_annotation(data, config)
    assert result is data
    assert result.obs.loc[result.obs["cluster"] == "a", config.key_added].eq("Local_A").all()
    assert result.obs.loc[result.obs["cluster"] == "b", config.key_added].eq("Local_B").all()
    params = result.uns["sclucid"]["analysis"]["annotation"][f"{config.key_added}_params"]
    assert params["n_markers"] == {"Local_A": 3, "Local_B": 3}
    assert params["expression_source"] == "raw"
    np.testing.assert_array_equal(data.X, original_x)
    np.testing.assert_array_equal(data.raw.X, original_raw)
    assert config.model_dump() == before


def test_missing_local_resource_fails_without_builtin_fallback(tmp_path):
    data = AnnData(
        np.ones((4, 4)), obs=pd.DataFrame({"cluster": ["a", "a", "b", "b"]}, index=list("abcd"))
    )
    with pytest.raises(FileNotFoundError):
        run_annotation(
            data,
            AnnotationConfig(
                cluster_key="cluster",
                lineage_marker_config=str(tmp_path / "missing.json"),
                plot=False,
            ),
        )
    assert "cell_type_auto" not in data.obs
    assert "sclucid" not in data.uns
