"""Smoke tests for tumor microenvironment analysis."""

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData, read_h5ad


class TestMicroenvironment:
    def test_import(self):
        from scLucid.tumor.microenvironment.deconvolution import (
            TMEProfiler,
            analyze_immune_infiltration,
            deconvolve_tme,
            estimate_stromal_content,
        )
        assert callable(deconvolve_tme)
        assert callable(estimate_stromal_content)
        assert callable(analyze_immune_infiltration)

    def test_tme_profiler_init(self):
        from scLucid.tumor.microenvironment.deconvolution import TMEProfiler

        profiler = TMEProfiler()
        assert profiler is not None

    def test_tme_profiler_normalizes_label_variants(self):
        from scLucid.tumor.microenvironment.deconvolution import TMEProfiler

        adata = AnnData(np.zeros((8, 2)))
        adata.obs["cell_type"] = pd.Categorical(
            ["T_cell", "T cell", "CD8_T", "B_cell", "B cell", "Fibroblast", "CAF", "Tumor"]
        )
        profiler = TMEProfiler()
        profiler.fit(adata)

        assert profiler.immune_score_ == pytest.approx(5 / 8, abs=1e-6)
        assert profiler.stromal_score_ == pytest.approx(2 / 8, abs=1e-6)
        assert profiler.malignant_score_ == pytest.approx(1 / 8, abs=1e-6)
        assert set(profiler.proportions_.index.tolist()) == {"immune", "stromal", "malignant"}

    def test_tme_profiler_tracks_unmapped_labels(self):
        from scLucid.tumor.microenvironment.deconvolution import TMEProfiler

        adata = AnnData(np.zeros((3, 2)))
        adata.obs["cell_type"] = pd.Categorical([" WeirdType", "weird_type", "Tumor"])
        profiler = TMEProfiler()
        profiler.fit(adata)

        assert "weird type" in profiler.unmapped_labels_
        assert profiler.malignant_score_ == pytest.approx(1 / 3, abs=1e-6)
        assert profiler.proportions_["other"] == pytest.approx(2 / 3, abs=1e-6)

    def test_tme_profiler_does_not_call_normal_epithelial_malignant(self):
        from scLucid.tumor.microenvironment.deconvolution import TMEProfiler

        adata = AnnData(np.zeros((3, 2)))
        adata.obs["cell_type"] = pd.Categorical(["normal_epithelial", "Tumor", "Cancer"])
        profiler = TMEProfiler()
        profiler.fit(adata)

        assert profiler.malignant_score_ == pytest.approx(2 / 3, abs=1e-6)
        assert profiler.proportions_["other"] == pytest.approx(1 / 3, abs=1e-6)
        assert "normal epithelial" not in profiler.unmapped_labels_

    def test_deconvolve_tme_adds_compartment_claim(self):
        from scLucid.tumor.microenvironment.deconvolution import deconvolve_tme

        adata = AnnData(np.zeros((4, 2)))
        adata.obs["cell_type"] = pd.Categorical(["T_cell", "Fibroblast", "Tumor", "Tumor"])
        result = deconvolve_tme(adata, copy=True)

        assert "tme_compartment_claim" in result.uns
        assert "annotation-derived" in result.uns["tme_compartment_claim"]
        assert "tme_compartment" in result.obs.columns
        assert set(result.obs["tme_compartment"].unique().tolist()) == {"immune", "stromal", "malignant"}

    def test_deconvolve_tme_smoke(self, qc_test_adata):
        from scLucid.tumor.microenvironment.deconvolution import deconvolve_tme

        result = deconvolve_tme(qc_test_adata)
        assert result is not None

    def test_immune_infiltration(self, qc_test_adata):
        from scLucid.tumor.microenvironment.deconvolution import analyze_immune_infiltration

        result = analyze_immune_infiltration(qc_test_adata)
        assert result is not None

    def test_stromal_content(self, qc_test_adata):
        from scLucid.tumor.microenvironment.deconvolution import estimate_stromal_content

        result = estimate_stromal_content(qc_test_adata)
        assert result is not None

    def test_ecosystem_import(self):
        from scLucid.tumor.microenvironment.ecosystem import (
            EcosystemAnalyzer,
        )
        assert EcosystemAnalyzer

    def test_interaction_import(self):
        from scLucid.tumor.microenvironment.interaction import (
            InteractionAnalyzer,
        )
        assert InteractionAnalyzer


@pytest.mark.parametrize("copy", [False, True])
@pytest.mark.parametrize("writer", ["native", "safe"])
def test_tme_results_persist_all_compartments_without_changing_profiler_api(tmp_path, copy, writer):
    from scLucid.tumor.microenvironment.deconvolution import TMEProfiler, deconvolve_tme
    from scLucid.utils import write_h5ad_safe

    data = AnnData(
        np.arange(12).reshape(6, 2),
        obs=pd.DataFrame(
            {
                "cell_type": pd.Categorical(
                    ["T cell", "T_cell", "Fibroblast", "Tumor", "Unresolved", "epithelial"]
                )
            },
            index=[f"cell_{i}" for i in range(6)],
        ),
    )
    data.layers["counts"] = data.X.copy()
    data.uns["existing"] = {"retain": "source"}
    original = data.copy()
    profiler = TMEProfiler().fit(data)
    assert isinstance(profiler.proportions_, pd.Series)
    assert isinstance(profiler.get_immune_infiltration(), pd.Series)
    assert isinstance(profiler.get_stromal_content(), pd.Series)

    result = deconvolve_tme(data, copy=copy)
    assert (result is data) is (not copy)
    expected = {"immune": 2 / 6, "stromal": 1 / 6, "malignant": 1 / 6, "other": 2 / 6}
    assert dict(result.uns["tme_proportions"]) == pytest.approx(expected)
    path = tmp_path / f"tme_{writer}.h5ad"
    if writer == "native":
        result.write_h5ad(path)
    else:
        assert write_h5ad_safe(result, path) == path
    restored = read_h5ad(path)

    assert restored.uns["tme_proportions"] == pytest.approx(expected)
    assert restored.uns["tme_immune_score"] == pytest.approx(2 / 6)
    assert restored.uns["tme_stromal_score"] == pytest.approx(1 / 6)
    assert restored.uns["tme_malignant_score"] == pytest.approx(1 / 6)
    assert list(restored.uns["tme_unmapped_labels"]) == ["unresolved"]
    assert restored.uns["tme_compartment_claim"] == result.uns["tme_compartment_claim"]
    assert restored.uns["existing"] == original.uns["existing"]
    pd.testing.assert_frame_equal(restored.obs, result.obs)
    np.testing.assert_array_equal(restored.X, original.X)
    np.testing.assert_array_equal(restored.layers["counts"], original.layers["counts"])
    if copy:
        pd.testing.assert_frame_equal(data.obs, original.obs)
        assert data.uns == original.uns


def test_tme_step_results_remain_saveable_with_custom_output_key(tmp_path):
    from scLucid.tumor.config import TumorAnalysisConfig
    from scLucid.tumor.steps import TMEDeconvolutionStep
    from scLucid.utils import write_h5ad_safe

    data = AnnData(
        np.ones((3, 2)),
        obs=pd.DataFrame({"identity": ["T cell", "Tumor", "Unknown"]}, index=["a", "b", "c"]),
    )
    step = TMEDeconvolutionStep(TumorAnalysisConfig(tme_cell_type_key="identity"))
    result = step.run(data, key_added="review_tme")
    assert result is data
    expected = {"immune": 1 / 3, "malignant": 1 / 3, "other": 1 / 3}
    assert step.make_step_result().outputs["proportions"] == pytest.approx(expected)
    path = write_h5ad_safe(result, tmp_path / "step.h5ad")
    restored = read_h5ad(path)
    assert restored.uns["review_tme_proportions"] == pytest.approx(expected)
    assert restored.obs.review_tme_compartment.tolist() == ["immune", "malignant", "other"]
