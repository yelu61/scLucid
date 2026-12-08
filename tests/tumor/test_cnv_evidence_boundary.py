"""CNV input completeness never constitutes independent scientific validation."""

from importlib import import_module

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData

from scLucid.tumor.config import TumorAnalysisConfig
from scLucid.tumor.steps import CNVInferenceStep


def _input(*, reference=True, coordinates=True):
    adata = AnnData(
        np.array([[1, 2], [3, 4], [5, 6]], dtype=float),
        obs=pd.DataFrame(
            {"reference_group": ["normal" if reference else "tumor", "tumor", "tumor"]},
            index=["c1", "c2", "c3"],
        ),
        var=pd.DataFrame(index=["g1", "g2"]),
    )
    adata.layers["counts"] = adata.X.copy()
    if coordinates:
        adata.var["chromosome"] = ["1", "1"]
        adata.var["start"] = [10, 20]
        adata.var["end"] = [15, 25]
    return adata


@pytest.fixture
def cnv_backend(monkeypatch):
    calls = []

    def infer(adata, *, reference_cells, reference_key, key_added):
        calls.append((reference_cells, reference_key, key_added))
        adata.obs[f"{key_added}_score"] = [0.0, 0.4, 0.8]
        adata.uns[f"{key_added}_summary"] = {
            "input_quality": {"has_genomic_coordinates": "chromosome" in adata.var},
            "n_aneuploid": 2,
            "n_diploid": 1,
        }
        return adata

    monkeypatch.setattr(import_module("scLucid.tumor.cnv.infercnv"), "infer_cnv", infer)
    return calls


@pytest.mark.parametrize("reference,coordinates", [(True, True), (False, True), (True, False)])
def test_structural_cnv_inputs_never_promote_evidence(cnv_backend, reference, coordinates):
    adata = _input(reference=reference, coordinates=coordinates)
    step = CNVInferenceStep(TumorAnalysisConfig(cnv_reference_key="reference_group"))
    assert step.run(adata, key_added="review_cnv") is adata
    result = step.make_step_result().to_storage_dict()
    assert result["status"] == "completed"
    assert result["evidence_level"] == "heuristic"
    assert result["outputs"]["has_reference_cells"] is reference
    assert result["outputs"]["has_genomic_coordinates"] is coordinates
    assert result["outputs"]["evidence_type"] == "expression_cnv_proxy"
    assert result["outputs"]["scientific_validation"] == "NOT_EVALUATED"
    assert cnv_backend == [(["normal"] if reference else None, "reference_group", "review_cnv")]


def test_reused_adapter_resets_evidence_and_reference_warnings(cnv_backend):
    step = CNVInferenceStep(TumorAnalysisConfig(cnv_reference_key="reference_group"))
    for has_reference in (True, False, True):
        step.run(_input(reference=has_reference))
        result = step.make_step_result()
        assert result.evidence_level == "heuristic"
        assert result.outputs["has_reference_cells"] is has_reference
        assert (
            any("No reference cells" in warning for warning in result.warnings) is not has_reference
        )


def test_failed_rerun_cannot_retain_completed_outputs(cnv_backend, monkeypatch):
    step = CNVInferenceStep(TumorAnalysisConfig(cnv_reference_key="reference_group"))
    step.run(_input())

    def fail(*args, **kwargs):
        raise RuntimeError("backend failed")

    monkeypatch.setattr(import_module("scLucid.tumor.cnv.infercnv"), "infer_cnv", fail)
    with pytest.raises(RuntimeError, match="backend failed"):
        step.run(_input(reference=False, coordinates=False))
    summary = step.get_summary()
    assert summary["status"] == "not_run"
    assert "n_aneuploid" not in summary["outputs"]
    assert step.default_evidence_level == "heuristic"
