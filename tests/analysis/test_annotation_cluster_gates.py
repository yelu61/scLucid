"""Regression tests for marker-scoped candidate selection and abstention."""

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData

import scLucid.analysis.annotation.cluster as cluster_module
from scLucid.analysis.annotation import annotate_clusters
from scLucid.utils import Manager


def _inputs(tmp_path, markers_a=("A",), markers_b=("B",)):
    config = tmp_path / "markers.toml"
    config.write_text(
        f'[["Synthetic"]]\nname = "Type_A"\nmarkers = {list(markers_a)!r}\n'
        f'[["Synthetic"]]\nname = "Type_B"\nmarkers = {list(markers_b)!r}\n'
    )
    adata = AnnData(np.ones((8, 4)), var=pd.DataFrame(index=["A", "B", "C", "D"]))
    adata.obs["cluster"] = pd.Categorical(["0"] * 4 + ["1"] * 4)
    adata.obs["Type_A_score"] = [0.9, 1.0, 1.1, 1.2, 0.1, 0.2, 0.3, 0.4]
    adata.obs["Type_B_score"] = 0.2
    return adata, Manager(str(config), case_sensitive=True)


def _mock_rank(monkeypatch, genes=("A",), scores=None):
    table = pd.DataFrame(
        {"group": ["0"] * len(genes) + ["1"] * len(genes), "names": list(genes) * 2}
    )
    if scores is not None:
        table["scores"] = list(scores) * 2

    def rank(adata, **kwargs):
        adata.uns[kwargs["key_added"]] = {"mock": True}

    monkeypatch.setattr(cluster_module.sc.tl, "rank_genes_groups", rank)
    monkeypatch.setattr(
        cluster_module.sc.get, "rank_genes_groups_df", lambda *args, **kwargs: table
    )


def _run(adata, manager, method, **kwargs):
    result = annotate_clusters(
        adata, "cluster", manager, method=method, significance_threshold=1.0, **kwargs
    )
    params = result.uns["sclucid"]["analysis"]["annotation"]["cluster_annotated_params"]
    return params["mapping"]["0"], params["annotation_evidence"]["0"]


@pytest.mark.parametrize("method", ["max_score", "combined"])
def test_unrelated_score_cannot_win(tmp_path, monkeypatch, method):
    adata, manager = _inputs(tmp_path)
    adata.obs["unrelated_score"] = 1000.0
    _mock_rank(monkeypatch)
    label, evidence = _run(adata, manager, method)
    assert label == "Type_A"
    assert set(evidence["candidate_scores"]) == {"Type_A", "Type_B"}
    assert "unrelated_score" not in evidence["score_columns"]


@pytest.mark.parametrize("method", ["max_score", "enrichment", "combined"])
def test_exact_ties_are_unknown_with_zero_margin(tmp_path, monkeypatch, method):
    adata, manager = _inputs(tmp_path)
    adata.obs["Type_B_score"] = adata.obs["Type_A_score"]
    _mock_rank(monkeypatch, genes=("A", "B"))
    label, evidence = _run(adata, manager, method, min_score_margin=0)
    assert label == "Unknown"
    assert evidence["reason"] == "ambiguous_margin"
    assert evidence["margin"] == 0
    assert set(evidence["candidate_scores"]) == {"Type_A", "Type_B"}


@pytest.mark.parametrize("method", ["enrichment", "combined"])
def test_positive_candidate_margin_is_enforced(tmp_path, monkeypatch, method):
    adata, manager = _inputs(tmp_path, markers_a=("A",), markers_b=("B", "C"))
    adata.obs["Type_A_score"] = 1.0
    adata.obs["Type_B_score"] = 0.8
    _mock_rank(monkeypatch, genes=("A", "B"))
    label, evidence = _run(adata, manager, method, min_score_margin=0.6)
    assert label == "Unknown"
    assert evidence["candidate_label"] == "Type_A"
    assert 0 < evidence["margin"] < 0.6
    assert evidence["reason"] == "ambiguous_margin"
    assert evidence["matched_markers"]["Type_A"] == ["A"]
    label, evidence = _run(adata, manager, method, min_score_margin=0.1)
    assert label == "Type_A"
    assert evidence["reason"] == "accepted"


@pytest.mark.parametrize("method", ["max_score", "enrichment", "combined"])
def test_no_positive_evidence_rejected_even_with_zero_minimum(tmp_path, monkeypatch, method):
    adata, manager = _inputs(tmp_path)
    adata.obs["Type_A_score"] = 0.0
    adata.obs["Type_B_score"] = -1.0
    _mock_rank(monkeypatch, genes=("D",))
    label, evidence = _run(adata, manager, method, min_score=0)
    assert label == "Unknown"
    assert evidence["reason"] == "no_positive_evidence"


@pytest.mark.parametrize("method", ["max_score", "enrichment", "combined"])
def test_missing_markers_cannot_be_rescued_by_stale_score(tmp_path, monkeypatch, method):
    adata, manager = _inputs(tmp_path, markers_a=("absent",))
    adata.obs["Type_A_score"] = 1000.0
    adata.obs["Type_B_score"] = 0.5
    _mock_rank(monkeypatch, genes=("B",))
    label, evidence = _run(adata, manager, method)
    assert label == "Type_B"
    assert set(evidence["candidate_scores"]) == {"Type_B"}


@pytest.mark.parametrize("method", ["max_score", "enrichment", "combined"])
def test_all_missing_markers_return_unknown(tmp_path, method):
    adata, manager = _inputs(tmp_path, markers_a=("absent",), markers_b=("missing",))
    label, evidence = _run(adata, manager, method)
    assert label == "Unknown"
    assert evidence["reason"] == "no_markers"


def test_depleted_ranked_markers_are_not_enrichment_support(tmp_path, monkeypatch):
    adata, manager = _inputs(tmp_path)
    _mock_rank(monkeypatch, genes=("A", "B"), scores=(0.0, -2.0))
    label, evidence = _run(adata, manager, "enrichment", min_score=0)
    assert label == "Unknown"
    assert evidence["matched_markers"] == {"Type_A": [], "Type_B": []}


def test_max_score_retains_compatibility_evidence_alias(tmp_path):
    adata, manager = _inputs(tmp_path)
    _run(adata, manager, "max_score")
    params = adata.uns["sclucid"]["analysis"]["annotation"]["cluster_annotated_params"]
    assert params["max_score_evidence"] == params["annotation_evidence"]


def test_marker_manager_is_not_mutated_by_intersection(tmp_path, monkeypatch):
    adata, manager = _inputs(tmp_path, markers_a=("A", "absent"))
    _mock_rank(monkeypatch)
    _run(adata, manager, "enrichment")
    assert manager.CELLS["Type_A"].markers == ["A", "absent"]


def test_enrichment_uses_explicit_layer_and_preserves_rank_results(tmp_path, monkeypatch):
    adata, manager = _inputs(tmp_path)
    adata.raw = adata.copy()
    adata.layers["normalized"] = np.full(adata.shape, 0.7)
    table = pd.DataFrame({"group": ["0", "1"], "names": ["A", "B"], "scores": [2.0, 2.0]})

    def rank(expression, **kwargs):
        assert expression.raw is None
        assert not expression.layers
        assert np.all(expression.X == 0.7)
        assert kwargs["use_raw"] is False
        expression.uns[kwargs["key_added"]] = {"selected_layer": "normalized"}

    monkeypatch.setattr(cluster_module.sc.tl, "rank_genes_groups", rank)
    monkeypatch.setattr(
        cluster_module.sc.get, "rank_genes_groups_df", lambda *args, **kwargs: table
    )
    label, evidence = _run(adata, manager, "enrichment", layer="normalized")
    assert label == "Type_A"
    assert adata.uns[evidence["rank_genes_key"]] == {"selected_layer": "normalized"}
    assert np.all(adata.X == 1.0)
