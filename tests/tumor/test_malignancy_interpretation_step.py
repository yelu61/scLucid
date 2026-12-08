"""The interpretation adapter retains AnnData and the heuristic evidence boundary."""

from importlib import import_module

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData

from scLucid.tumor.config import TumorAnalysisConfig
from scLucid.tumor.steps import MalignancyInterpretationStep


def _input():
    return AnnData(
        np.ones((2, 2)),
        obs=pd.DataFrame({"cell_type_auto": ["epithelial", "T cell"]}, index=["c1", "c2"]),
        var=pd.DataFrame(index=["g1", "g2"]),
    )


@pytest.mark.parametrize("source_count", [1, 3, 4])
def test_interpretation_returns_input_and_keeps_review_separate(monkeypatch, source_count):
    adata = _input()
    review = pd.DataFrame({"group": ["epithelial", "T cell"], "needs_review": [True, True]})

    def interpret(data, **kwargs):
        assert data is adata
        data.obs["malignancy_call"] = ["suspect_malignant", "non_malignant"]
        data.uns.setdefault("sclucid", {}).setdefault("analysis", {})["malignancy"] = {
            "malignancy_interpretation_table": review,
            "malignancy_interpretation_summary": {
                "evidence_sources": [f"source_{i}" for i in range(source_count)],
                "review_required": True,
                "n_malignant": 0,
            },
        }
        return review

    monkeypatch.setattr(
        import_module("scLucid.tumor.malignancy.interpretation"),
        "run_malignancy_interpretation",
        interpret,
    )
    step = MalignancyInterpretationStep(TumorAnalysisConfig(run_cnv=False))
    assert step.run(adata) is adata
    result = step.make_step_result().to_storage_dict()
    assert result["status"] == "completed"
    assert result["evidence_level"] == "heuristic"
    assert result["outputs"]["scientific_validation"] == "NOT_EVALUATED"
    assert result["outputs"]["review_table_rows"] == 2
    assert result["outputs"]["review_table_key"] == (
        "sclucid.analysis.malignancy.malignancy_interpretation_table"
    )
    assert (
        adata.uns["sclucid"]["analysis"]["malignancy"]["malignancy_interpretation_table"] is review
    )


def test_failed_rerun_cannot_retain_completed_review(monkeypatch):
    module = import_module("scLucid.tumor.malignancy.interpretation")
    monkeypatch.setattr(
        module, "run_malignancy_interpretation", lambda *args, **kwargs: pd.DataFrame()
    )
    step = MalignancyInterpretationStep(TumorAnalysisConfig(run_cnv=False))
    step.run(_input())

    def fail(*args, **kwargs):
        raise RuntimeError("interpretation failed")

    monkeypatch.setattr(module, "run_malignancy_interpretation", fail)
    with pytest.raises(RuntimeError, match="interpretation failed"):
        step.run(_input())
    summary = step.get_summary()
    assert summary["status"] == "not_run"
    assert "review_table_rows" not in summary["outputs"]
    assert step.default_evidence_level == "heuristic"


def test_missing_annotation_is_rejected_before_backend(monkeypatch):
    def unexpected(*args, **kwargs):
        raise AssertionError("backend must not run on invalid annotations")

    monkeypatch.setattr(
        import_module("scLucid.tumor.malignancy.interpretation"),
        "run_malignancy_interpretation",
        unexpected,
    )
    adata = _input()
    del adata.obs["cell_type_auto"]
    step = MalignancyInterpretationStep(TumorAnalysisConfig(run_cnv=False))
    with pytest.raises(ValueError, match="Annotation key"):
        step.run(adata)
    assert step.get_summary()["status"] == "not_run"


@pytest.mark.parametrize("use_raw", [False, True])
def test_step_forwards_explicit_sources(monkeypatch, use_raw):
    seen = {}

    def interpret(data, **kwargs):
        seen.update(kwargs)
        return pd.DataFrame()

    monkeypatch.setattr(
        import_module("scLucid.tumor.malignancy.interpretation"),
        "run_malignancy_interpretation",
        interpret,
    )
    step = MalignancyInterpretationStep(
        TumorAnalysisConfig(
            malignancy_expression_layer=None if use_raw else "log1p",
            malignancy_use_raw=use_raw,
            malignancy_cnv_layer="counts",
            malignancy_precomputed_signature_key="external_signature",
            malignancy_cnv_score_key="external_cnv",
            malignancy_reference_labels=["T cell"],
            run_malignancy_score=False,
        )
    )
    step.run(_input())
    assert {
        key: seen[key]
        for key in (
            "layer",
            "use_raw",
            "cnv_layer",
            "precomputed_signature_key",
            "cnv_score_key",
            "reference_labels",
            "run_malignancy_score",
        )
    } == {
        "layer": None if use_raw else "log1p",
        "use_raw": use_raw,
        "cnv_layer": "counts",
        "precomputed_signature_key": "external_signature",
        "cnv_score_key": "external_cnv",
        "reference_labels": ["T cell"],
        "run_malignancy_score": False,
    }


@pytest.mark.parametrize("source", ["config", "run_keyword"])
def test_explicit_missing_annotation_does_not_fall_back(monkeypatch, source):
    def unexpected(*args, **kwargs):
        raise AssertionError("backend must not run on an explicit missing annotation")

    monkeypatch.setattr(
        import_module("scLucid.tumor.malignancy.interpretation"),
        "run_malignancy_interpretation",
        unexpected,
    )
    step = MalignancyInterpretationStep(
        TumorAnalysisConfig(
            malignancy_annotation_key="absent" if source == "config" else None,
        )
    )
    with pytest.raises(ValueError, match="Annotation key 'absent'"):
        step.run(_input(), **({"annotation_key": "absent"} if source == "run_keyword" else {}))


@pytest.mark.parametrize("name", ["malignancy_use_raw", "run_cnv", "run_malignancy_score"])
def test_dict_config_boolean_strings_are_rejected_before_backend(monkeypatch, name):
    def unexpected(*args, **kwargs):
        raise AssertionError("invalid source flag must not reach the backend")

    monkeypatch.setattr(
        import_module("scLucid.tumor.malignancy.interpretation"),
        "run_malignancy_interpretation",
        unexpected,
    )
    step = MalignancyInterpretationStep({name: "False"})
    with pytest.raises(ValueError, match="must be bool"):
        step.run(_input())
