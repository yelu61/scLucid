"""Workflow configuration preserves explicitly chosen malignancy evidence sources."""

from importlib import import_module

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData

from scLucid.analysis.config import AnalysisWorkflowConfig, AnnotationConfig
from scLucid.analysis.trace import build_malignancy_interpretation_summary
from scLucid.analysis.workflow import run_standard_analysis
from scLucid.tumor.config import TumorAnalysisConfig, TumorWorkflowConfig
from scLucid.utils.manager import Manager

SOURCES = {
    "malignancy_expression_layer": "log1p",
    "malignancy_use_raw": False,
    "malignancy_cnv_layer": "counts",
    "malignancy_precomputed_signature_key": "reviewed_signature",
    "malignancy_cnv_score_key": "reviewed_cnv",
    "malignancy_reference_labels": ["T cell"],
    "run_malignancy_score": False,
}


def test_analysis_summary_preserves_unavailable_purity_assessment():
    data = AnnData(
        obs=pd.DataFrame({"malignancy_call": ["unresolved", "unresolved"]}, index=["a", "b"])
    )
    data.uns["sclucid"] = {
        "analysis": {
            "malignancy": {
                "malignancy_interpretation_summary": {
                    "purity_assessment_status": "insufficient_evidence",
                    "low_tumor_purity_warning": False,
                    "purity_message": "Not assessed: incomplete evidence",
                    "review_required": True,
                }
            }
        }
    }
    result = build_malignancy_interpretation_summary(data, config=AnalysisWorkflowConfig())
    assert result["purity_assessment_status"] == "insufficient_evidence"
    assert result["low_tumor_purity_warning"] is False
    assert result["review_required"] is True
    assert result["purity_message"] == "Not assessed: incomplete evidence"


@pytest.mark.parametrize("config_type", [AnalysisWorkflowConfig, TumorAnalysisConfig])
def test_source_configuration_survives_roundtrip(config_type):
    config = config_type(**SOURCES)
    restored = config_type.model_validate(config.model_dump())
    assert {key: getattr(restored, key, None) for key in SOURCES} == SOURCES


def test_tumor_simple_config_retains_source_selection():
    config = TumorWorkflowConfig.from_simple_dict(SOURCES)
    assert {key: getattr(config.tumor_config, key, None) for key in SOURCES} == SOURCES


def test_standard_workflow_executes_real_interpretation_on_selected_expression(
    monkeypatch, tmp_path
):
    marker_path = tmp_path / "markers.json"
    marker_path.write_text('{"types": [{"name": "Tumor", "markers": ["A"]}]}')
    manager = Manager(str(marker_path))
    monkeypatch.setattr(
        import_module("scLucid.tumor.malignancy.interpretation"),
        "get_marker_manager",
        lambda **kwargs: manager,
    )
    data = AnnData(
        -np.ones((2, 2)),
        obs=pd.DataFrame({"identity": ["epithelial", "T cell"]}, index=["a", "b"]),
        var=pd.DataFrame(index=["A", "B"]),
    )
    data.layers["log1p"] = np.array([[0.9, 0.0], [0.0, 0.9]])
    config = AnalysisWorkflowConfig(
        annotation=AnnotationConfig(key_added="identity"),
        malignancy_expression_layer="log1p",
        run_malignancy_score=False,
        run_cnv_for_malignancy=False,
        report=False,
        plot=False,
    )
    with pytest.warns(FutureWarning, match="deprecated"):
        result = run_standard_analysis(
            data,
            config=config,
            steps=["malignancy_interpretation"],
            show_progress=False,
        )
    assert result is data
    assert result.obs["malignancy_call"].astype(str).tolist() == ["malignant", "non_malignant"]
    review = result.uns["sclucid"]["analysis"]["malignancy"]["malignancy_interpretation_table"]
    assert review.needs_review.all()
    np.testing.assert_array_equal(data.X, -np.ones((2, 2)))


@pytest.mark.parametrize("use_raw", [False, True])
def test_standard_workflow_forwards_sources_without_annotation_source_fallback(
    monkeypatch, use_raw
):
    seen = {}

    def interpret(data, **kwargs):
        seen.update(kwargs)
        return pd.DataFrame({"group": ["epithelial"], "needs_review": [True]})

    monkeypatch.setattr(
        import_module("scLucid.tumor.malignancy"), "run_malignancy_interpretation", interpret
    )
    data = AnnData(
        np.ones((2, 2)), obs=pd.DataFrame({"identity": ["epithelial", "T cell"]}, index=["a", "b"])
    )
    source_config = {
        **SOURCES,
        "malignancy_expression_layer": None if use_raw else "log1p",
        "malignancy_use_raw": use_raw,
    }
    config = AnalysisWorkflowConfig(
        **source_config,
        annotation=AnnotationConfig(
            key_added="identity", expression_layer="unrelated_annotation_layer"
        ),
        report=False,
        plot=False,
    )
    with pytest.warns(FutureWarning, match="deprecated"):
        result = run_standard_analysis(
            data, config=config, steps=["malignancy_interpretation"], show_progress=False
        )
    assert result is data
    assert {
        key: seen.get(key)
        for key in [
            "layer",
            "use_raw",
            "cnv_layer",
            "precomputed_signature_key",
            "cnv_score_key",
            "reference_labels",
            "run_malignancy_score",
        ]
    } == {
        "layer": source_config["malignancy_expression_layer"],
        "use_raw": use_raw,
        "cnv_layer": "counts",
        "precomputed_signature_key": "reviewed_signature",
        "cnv_score_key": "reviewed_cnv",
        "reference_labels": ["T cell"],
        "run_malignancy_score": False,
    }
