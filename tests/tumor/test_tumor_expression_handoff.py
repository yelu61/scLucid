"""The full workflow binds its own expression products without overriding callers."""

from importlib import import_module

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData

from scLucid.analysis.config import AnalysisWorkflowConfig, AnnotationConfig
from scLucid.preprocess.config import WorkflowConfig as PreprocessWorkflowConfig
from scLucid.tumor.config import TumorAnalysisConfig, TumorWorkflowConfig
from scLucid.tumor.workflow import run_tumor_analysis, run_tumor_analysis_expert
from scLucid.utils.storage import load_result


@pytest.fixture
def captured_stages(monkeypatch):
    seen = {}
    monkeypatch.setattr(
        import_module("scLucid.qc.workflow"), "run_standard_qc", lambda data, **kwargs: data
    )

    def preprocess(data, *, config, **kwargs):
        seen["preprocess_config"] = config
        data.layers[config.normalized_layer] = np.log1p(data.X)
        data.raw = AnnData(
            data.layers[config.normalized_layer], obs=data.obs.copy(), var=data.var.copy()
        )
        data.uns.setdefault("sclucid", {}).setdefault("preprocess", {})["normalization"] = {
            "log_transformed": seen.get("log_transformed", True),
            "output_layer": config.normalized_layer,
        }
        data.X = -np.ones(data.shape)
        if seen.get("subset_hvg", False):
            data = data[:, :1].copy()
        return data

    def analysis(data, *, config):
        seen["analysis_config"] = config
        return data

    def tumor(data, config, **kwargs):
        seen["tumor_config"] = config
        seen["tumor_options"] = kwargs
        return data, [], [], []

    monkeypatch.setattr(
        import_module("scLucid.preprocess.workflow"), "run_preprocessing", preprocess
    )
    monkeypatch.setattr(
        import_module("scLucid.analysis.workflow"), "run_standard_analysis", analysis
    )
    monkeypatch.setattr(import_module("scLucid.tumor.workflow"), "_run_tumor_stage", tumor)
    return seen


def _data():
    return AnnData(
        np.array([[1, 2], [3, 4]]),
        obs=pd.DataFrame(index=["c1", "c2"]),
        var=pd.DataFrame(index=["A", "B"]),
    )


def test_unspecified_sources_bind_generated_raw_and_counts_without_mutating_config(captured_stages):
    analysis = AnalysisWorkflowConfig()
    tumor = TumorAnalysisConfig()
    preprocess = PreprocessWorkflowConfig(normalized_layer="my_log1p")
    before = [config.model_dump() for config in (analysis, tumor, preprocess)]
    data = _data()
    result = run_tumor_analysis_expert(
        data,
        analysis_config=analysis,
        tumor_config=tumor,
        preprocess_config=preprocess,
        use_recommendations=False,
    )
    selected = captured_stages["analysis_config"].annotation
    assert selected.expression_layer is None and selected.use_raw is True
    assert captured_stages["analysis_config"].de.use_raw is True
    selected_tumor = captured_stages["tumor_config"]
    assert selected_tumor.malignancy_use_raw is True
    assert selected_tumor.malignancy_expression_layer is None
    assert selected_tumor.malignancy_cnv_layer == "counts"
    assert selected_tumor.cnv_layer == "counts"
    assert [config.model_dump() for config in (analysis, tumor, preprocess)] == before
    assert "counts" not in data.layers
    np.testing.assert_array_equal(result.layers["counts"], data.X)
    audit = load_result(result, "tumor", "execution_trace")["expression_sources"]
    assert audit["annotation"]["source"] == "raw"
    assert audit["annotation"]["normalized_layer"] == "my_log1p"
    assert audit["annotation"]["selection"] == "workflow_generated_log1p"


@pytest.mark.parametrize("source", ["X", "layer", "raw"])
def test_explicit_sources_including_none_false_are_preserved(captured_stages, source):
    layer = "provided" if source == "layer" else None
    use_raw = source == "raw"
    analysis = AnalysisWorkflowConfig(
        annotation=AnnotationConfig(expression_layer=layer, use_raw=use_raw)
    )
    tumor = TumorAnalysisConfig(
        malignancy_expression_layer=layer,
        malignancy_use_raw=use_raw,
        malignancy_cnv_layer=None,
        cnv_layer=None,
    )
    data = _data()
    data.layers["provided"] = np.log1p(data.X)
    run_tumor_analysis_expert(
        data, analysis_config=analysis, tumor_config=tumor, use_recommendations=False
    )
    selected = captured_stages["analysis_config"].annotation
    assert (selected.expression_layer, selected.use_raw) == (layer, use_raw)
    selected_tumor = captured_stages["tumor_config"]
    assert (selected_tumor.malignancy_expression_layer, selected_tumor.malignancy_use_raw) == (
        layer,
        use_raw,
    )
    assert selected_tumor.malignancy_cnv_layer is None
    assert selected_tumor.cnv_layer is None
    assert captured_stages["tumor_options"]["allow_cnv_handoff"] is False


def test_custom_count_source_is_preserved_and_missing_source_is_not_replaced(captured_stages):
    config = PreprocessWorkflowConfig(counts_layer="original_umis")
    data = _data()
    with pytest.raises(ValueError, match="original_umis"):
        run_tumor_analysis_expert(data, preprocess_config=config, use_recommendations=False)
    data.layers["original_umis"] = data.X.copy()
    run_tumor_analysis_expert(data, preprocess_config=config, use_recommendations=False)
    assert captured_stages["tumor_config"].cnv_layer == "original_umis"


def test_top_level_overrides_do_not_mutate_caller_config(monkeypatch):
    config = TumorWorkflowConfig.quick(cancer_type="lung")
    before = config.model_dump()
    seen = {}

    def expert(data, **kwargs):
        seen.update(kwargs)
        return data

    monkeypatch.setattr(
        import_module("scLucid.tumor.workflow"), "run_tumor_analysis_expert", expert
    )
    run_tumor_analysis(_data(), config, cancer_type="breast")
    assert seen["cancer_type"] == "breast"
    assert config.model_dump() == before


def test_default_binding_refuses_non_log1p_product(captured_stages):
    captured_stages["log_transformed"] = False
    with pytest.raises(ValueError, match="full-gene log1p raw"):
        run_tumor_analysis_expert(_data(), use_recommendations=False)


def test_default_annotation_keeps_full_gene_universe_after_hvg_subset(captured_stages):
    captured_stages["subset_hvg"] = True
    result = run_tumor_analysis_expert(_data(), use_recommendations=False)
    assert result.n_vars == 1 and result.raw.n_vars == 2
    sources = load_result(result, "tumor", "execution_trace")["expression_sources"]
    assert sources["annotation"]["n_features"] == 2
    assert sources["markers"]["n_features"] == 2
    assert sources["malignancy"]["n_features"] == 2


def test_legacy_scoring_uses_shared_selected_matrix_without_replacing_scaled_x(monkeypatch):
    from scLucid.tumor.steps import MalignancyInterpretationStep, MalignancyScoringStep
    from scLucid.tumor.workflow import _run_tumor_stage

    data = _data()
    data.raw = AnnData(np.log1p(data.X), obs=data.obs.copy(), var=data.var.copy())
    data = data[:, :1].copy()
    data.X = -np.ones(data.shape)
    original_x = data.X

    def score(self, working, **kwargs):
        assert working.X is data.raw.X
        assert working.n_vars == 2
        assert working.obs is not data.obs
        working.obs["new_score"] = [0.2, 0.8]
        self._results = {}
        return working

    monkeypatch.setattr(MalignancyScoringStep, "run", score)
    monkeypatch.setattr(
        MalignancyInterpretationStep, "run", lambda self, working, **kwargs: working
    )
    result, _, steps, _ = _run_tumor_stage(
        data,
        TumorAnalysisConfig(
            malignancy_use_raw=True,
            run_cnv=False,
            run_tme=False,
        ),
    )
    assert result is data and result.X is original_x
    assert result.obs["new_score"].tolist() == [0.2, 0.8]
    scored = next(item for item in steps if item.name == "malignancy_scoring")
    assert scored.outputs["expression_source"] == "raw"
    assert scored.outputs["scientific_validation"] == "NOT_EVALUATED"
    assert set(scored.outputs["unmeasured_signature_families"]) == {
        "proliferation_genes",
        "oncogene_genes",
        "tumor_suppressor_genes",
    }


def test_recommendation_cannot_replace_explicit_sources(monkeypatch, captured_stages):
    from scLucid.recommendation.schema import RecommendationSection, WorkflowRecommendations

    replacement = WorkflowRecommendations(
        sections={
            "annotation": RecommendationSection(
                name="annotation",
                summary="test",
                confidence=0.8,
                raw_result=AnnotationConfig(expression_layer="unrequested"),
            ),
            "tumor": RecommendationSection(
                name="tumor",
                summary="test",
                confidence=0.8,
                raw_result=TumorAnalysisConfig(
                    malignancy_expression_layer="unrequested", cnv_layer="unrequested"
                ),
            ),
        },
        overall_confidence=0.8,
    )
    monkeypatch.setattr(
        import_module("scLucid.recommendation.engine").RecommendationEngine,
        "recommend",
        lambda *args, **kwargs: replacement,
    )
    analysis = AnalysisWorkflowConfig(
        annotation=AnnotationConfig(expression_layer="provided", use_raw=False)
    )
    tumor = TumorAnalysisConfig(
        malignancy_expression_layer="provided", malignancy_use_raw=False, cnv_layer="counts"
    )
    before = [analysis.model_dump(), tumor.model_dump()]
    data = _data()
    data.layers["provided"] = np.log1p(data.X)
    data.layers["counts"] = data.X.copy()
    run_tumor_analysis_expert(
        data, analysis_config=analysis, tumor_config=tumor, use_recommendations=True
    )
    assert captured_stages["analysis_config"].annotation.expression_layer == "provided"
    assert captured_stages["tumor_config"].malignancy_expression_layer == "provided"
    assert captured_stages["tumor_config"].cnv_layer == "counts"
    assert [analysis.model_dump(), tumor.model_dump()] == before


@pytest.mark.parametrize(
    "case",
    [
        "success",
        "failed",
        "explicit_none",
        "explicit_external",
        "explicit_layer",
        "explicit_layer_none",
        "explicit_references",
    ],
)
def test_cnv_handoff_requires_this_run_success_and_preserves_explicit_selection(monkeypatch, case):
    from scLucid.tumor.steps import (
        CNVInferenceStep,
        MalignancyInterpretationStep,
        MalignancyScoringStep,
    )
    from scLucid.tumor.workflow import _run_tumor_stage

    seen = {}

    def score(self, data, **kwargs):
        self._results = {}
        return data

    def cnv(self, data, **kwargs):
        if case == "failed":
            raise RuntimeError("current CNV generation failed")
        data.obs["cnv_score"] = [0.0, 0.8]
        self._outputs = {"score_key": "cnv_score"}
        self._results = {}
        return data

    def interpret(self, data, **kwargs):
        seen["cnv_score_key"] = self.config.malignancy_cnv_score_key
        self._results = {}
        return data

    monkeypatch.setattr(MalignancyScoringStep, "run", score)
    monkeypatch.setattr(CNVInferenceStep, "run", cnv)
    monkeypatch.setattr(MalignancyInterpretationStep, "run", interpret)
    data = _data()
    data.obs["cnv_score"] = 1.0  # stale input must not be consumed after failure
    data.obs["external"] = 0.1
    explicit = {
        "explicit_none": {"malignancy_cnv_score_key": None},
        "explicit_external": {"malignancy_cnv_score_key": "external"},
        "explicit_layer": {"malignancy_cnv_layer": "counts_B"},
        "explicit_layer_none": {"malignancy_cnv_layer": None},
        "explicit_references": {"malignancy_reference_labels": ["T cell"]},
    }.get(case, {})
    config = TumorAnalysisConfig(run_tme=False, **explicit)
    before = config.model_dump()
    _, _, results, _ = _run_tumor_stage(data, config)
    assert (
        seen["cnv_score_key"]
        == {
            "success": "cnv_score",
            "failed": None,
            "explicit_none": None,
            "explicit_external": "external",
            "explicit_layer": None,
            "explicit_layer_none": None,
            "explicit_references": None,
        }[case]
    )
    result = next(item for item in results if item.name == "malignancy_interpretation")
    if case == "success":
        assert result.outputs["cnv_handoff"] == {
            "producer_step": "cnv_inference",
            "evidence_level": "heuristic",
            "score_key": "cnv_score",
        }
    else:
        assert "cnv_handoff" not in result.outputs
    assert config.model_dump() == before
