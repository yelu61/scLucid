"""Boundary tests for shared annotation evidence APIs and standard workflows."""

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData, read_h5ad

from scLucid.analysis.annotation import merge_annotation_evidence, run_annotation_evidence, run_marker_annotation_evidence
from scLucid.analysis.config import AnalysisWorkflowConfig, AnnotationConfig, ClusteringConfig
from scLucid.analysis.workflow import run_standard_analysis
from scLucid.utils.manager import Manager


@pytest.fixture
def data():
    a = AnnData(np.array([[3., 0.], [2., 0.], [0., 3.], [0., 2.]]),
                obs=pd.DataFrame({"cluster": ["0", "0", "1", "1"], "sample": ["s1", "s2", "s1", "s2"]}, index=list("abcd")),
                var=pd.DataFrame(index=["A", "B"]))
    a.layers["normalized"] = a.X.copy()
    return a


@pytest.fixture
def marker_path(tmp_path):
    p = tmp_path / "markers.toml"
    p.write_text('[[types]]\nname="Type_A"\nmarkers=["A"]\n[[types]]\nname="Type_B"\nmarkers=["B"]\n')
    return str(p)


def test_disabled_reference_is_absent_from_llm_payload_and_consensus(data):
    data.obs["ref"] = "T"
    seen = []
    marker_rows = pd.DataFrame({"group": ["0", "1"], "names": ["A", "B"]})
    result = run_annotation_evidence(data, "cluster", methods=("data_driven",),
        markers_df=marker_rows, reference_key="ref", reference_confidence_key="missing",
        llm_annotator=lambda payload: seen.append(payload))
    assert seen and all(not item["reference_annotation"] for item in seen)
    assert result.reference_label.eq("Unknown").all()
    assert result.final_label.eq("Unknown").all()


@pytest.mark.parametrize("kwargs,match", [
    ({"reference_key": "missing"}, "Reference label"),
    ({"reference_key": "ref", "reference_confidence_key": "missing"}, "Reference confidence"),
    ({"reference_confidence_key": "score"}, "requires reference_key"),
])
def test_explicit_missing_reference_request_fails_before_callback(data, kwargs, match):
    data.obs["ref"] = "T"
    with pytest.raises((KeyError, ValueError), match=match):
        run_annotation_evidence(data, "cluster", methods=("reference", "data_driven"),
            llm_annotator=lambda _: pytest.fail("callback called before source validation"), **kwargs)


def test_missing_reference_score_values_do_not_become_perfect_confidence(data):
    data.obs["ref"] = "T"
    data.obs["score"] = np.nan
    result = merge_annotation_evidence(data, "cluster", reference_key="ref", reference_confidence_key="score")
    assert result.reference_confidence.isna().all()
    assert result.reference_majority_fraction.eq(1.).all()
    assert result.final_label.eq("Unknown").all()


@pytest.mark.parametrize("labels", [["0", None, "1", "1"], ["0", "", "1", "1"], [1, "1", 2, "2"]])
def test_hierarchy_rejects_invalid_or_colliding_cluster_ids(data, marker_path, labels):
    data.obs["cluster"] = labels
    with pytest.raises(ValueError, match="cluster IDs"):
        run_annotation_evidence(data, "cluster", methods=("marker_manager",), marker_config=marker_path,
            marker_method="auroc_detection", hierarchical=True)


def test_hierarchy_without_eligible_identities_has_savable_unknown_rows(data, marker_path, tmp_path):
    manager = Manager(marker_path)
    for cell in manager.CELLS.values():
        cell.metadata["kind"] = "state"
    result = run_annotation_evidence(data, "cluster", methods=("marker_manager",), marker_config=manager,
        marker_method="auroc_detection", hierarchical=True)
    assert result.final_label.eq("Unknown").all()
    assert result.lineage_label.eq("Unknown").all()
    saved = tmp_path / "empty_hierarchy.h5ad"
    data.write_h5ad(saved)
    reloaded = read_h5ad(saved)
    stored = reloaded.uns["sclucid"]["analysis"]["annotation"]
    assert stored["hierarchical_marker_stages"].empty
    assert stored["annotation_review_table"].cluster.tolist() == ["0", "1"]


def test_hierarchy_unreachable_cycle_is_rejected(data, marker_path):
    manager = Manager(marker_path)
    manager.CELLS["Type_A"].parent = manager.CELLS["Type_B"]
    manager.CELLS["Type_B"].parent = manager.CELLS["Type_A"]
    with pytest.raises(ValueError, match="Cycle"):
        run_annotation_evidence(data, "cluster", methods=("marker_manager",), marker_config=manager,
            marker_method="auroc_detection", hierarchical=True)


@pytest.mark.parametrize("method", ["auroc_detection", "auroc_consensus"])
def test_standard_workflow_runs_configured_native_backend_and_preserves_reference_threshold(data, marker_path, method):
    # Scaled X must not leak into the explicitly chosen expression layer.
    data.X = data.X - 2.
    data.obs["celltypist_predicted_labels"] = ["Type_A", "Type_A", "Type_B", "Type_B"]
    data.obs["celltypist_conf_score"] = 0.7
    annotation = AnnotationConfig(expression_layer="normalized", lineage_marker_config=marker_path,
        evidence_marker_method=method, evidence_hierarchical=True,
        evidence_marker_options={"min_detection": 0.2, "min_confidence": 0.25,
            "refinement_min_confidence": 0.03, "refinement_min_score_margin": 0.01},
        celltypist_confidence_threshold=0.9)
    config = AnalysisWorkflowConfig(clustering=ClusteringConfig(key_added="cluster"), annotation=annotation,
        annotation_methods=("reference", "marker_manager"), report=False, plot=False)
    result = run_standard_analysis(data, config=config, steps=["annotation_evidence"], sample_col="sample", show_progress=False)
    ns = result.uns["sclucid"]["analysis"]["annotation"]
    assert ns["hierarchical_marker_params"]["method"] == method
    assert ns["hierarchical_marker_params"]["layer"] == "normalized"
    assert ns["hierarchical_marker_params"]["options"]["sample_col"] == "sample"
    assert ns["hierarchical_marker_params"]["options"]["min_detection"] == 0.2
    assert ns["hierarchical_marker_params"]["options"]["refinement_min_confidence"] == 0.03
    assert ns["hierarchical_marker_params"]["options"]["refinement_min_score_margin"] == 0.01
    root_params = ns["hierarchical_marker_params"]["stages"]["0"]["scorer"]
    assert root_params["min_confidence"] == 0.25
    assert root_params["min_score_margin"] == 0.0
    params = ns["annotation_review_table_params"]
    assert params["reference_key"] == "celltypist_predicted_labels"
    assert params["reference_confidence_key"] == "celltypist_conf_score"
    assert params["min_reference_confidence"] == 0.9
    review = ns["annotation_review_table"]
    assert review.final_label.tolist() == ["Type_A", "Type_B"]
    assert review.warnings.str.contains("reference_below_source_threshold").all()


def test_nullable_reference_labels_do_not_form_an_artificial_candidate(data):
    data.obs["ref"] = pd.array([pd.NA, pd.NA, "T", pd.NA], dtype="string")
    data.obs["score"] = 0.99
    result = merge_annotation_evidence(data, "cluster", reference_key="ref", reference_confidence_key="score")
    assert result.reference_label.eq("Unknown").all()
    assert result.reference_majority_fraction.tolist() == [0., 0.5]
    assert result.final_label.eq("Unknown").all()


def test_hierarchical_side_table_cluster_identifiers_are_normalized(data):
    lineage = pd.DataFrame({"cluster": [0, 1], "marker_label": ["T", "B"], "marker_confidence": [0.9, 0.8]})
    result = merge_annotation_evidence(data, "cluster", lineage_evidence=lineage)
    assert result.lineage_label.tolist() == ["T", "B"]
    duplicated = pd.concat([lineage, lineage.iloc[:1]])
    with pytest.raises(ValueError, match="Hierarchical evidence.*one row"):
        merge_annotation_evidence(data, "cluster", lineage_evidence=duplicated)


@pytest.mark.parametrize("method", ["auroc_detection", "auroc_consensus"])
def test_native_backend_receives_explicit_consensus_switch(data, marker_path, monkeypatch, method):
    captured = {}

    def scorer(*args, **kwargs):
        captured.update(kwargs)
        return pd.DataFrame()

    monkeypatch.setattr("scLucid.analysis.annotation.evidence.marker_auroc_evidence", scorer)
    run_marker_annotation_evidence(data, "cluster", marker_path, method=method,
        min_support_fraction=0.7, negative_penalty=0.4)
    assert captured["consensus"] is (method == "auroc_consensus")
    assert captured["min_support_fraction"] == 0.7
    assert captured["negative_penalty"] == 0.4


@pytest.mark.parametrize("parameter", ["min_support_fraction", "negative_penalty"])
@pytest.mark.parametrize("value", [-0.1, 1.1, np.nan, np.inf])
def test_consensus_parameters_fail_closed(data, marker_path, parameter, value):
    with pytest.raises(ValueError, match=parameter):
        run_marker_annotation_evidence(data, "cluster", marker_path,
            method="auroc_consensus", **{parameter: value})


@pytest.mark.parametrize("parameter", ["refinement_min_confidence", "refinement_min_score_margin"])
def test_flat_api_rejects_hierarchy_only_thresholds(data, marker_path, parameter):
    with pytest.raises(ValueError, match="hierarchical=True"):
        run_marker_annotation_evidence(data, "cluster", marker_path,
            method="auroc_consensus", **{parameter: 0.03})
    with pytest.raises(ValueError, match="hierarchical=True"):
        run_annotation_evidence(data, "cluster", marker_config=marker_path,
            methods=("marker_manager",), marker_method="auroc_consensus",
            marker_options={parameter: 0.03})


@pytest.mark.parametrize("parameter", ["refinement_min_confidence", "refinement_min_score_margin"])
@pytest.mark.parametrize("value", [-0.1, 1.1, np.nan, np.inf])
def test_hierarchy_refinement_thresholds_are_validated(data, marker_path, parameter, value):
    with pytest.raises(ValueError, match=parameter):
        run_annotation_evidence(data, "cluster", marker_config=marker_path,
            methods=("marker_manager",), marker_method="auroc_consensus", hierarchical=True,
            marker_options={parameter: value})


@pytest.mark.parametrize("hierarchical", [False, True])
def test_step2_consensus_records_method_parameters_and_keeps_manual_review(tmp_path, hierarchical):
    import scLucid as scl

    notebook_path = Path(__file__).resolve().parents[2] / "examples/03_notebooks/Step2-Celltype_annotation.ipynb"
    cells = json.loads(notebook_path.read_text())["cells"]

    def cell(tag):
        return "".join(next(c["source"] for c in cells if tag in c.get("metadata", {}).get("tags", [])))

    parameters = next("".join(c["source"]) for c in cells if "RUN_MARKER_EVIDENCE = False" in "".join(c["source"]))
    matrix = np.array([[3., 2., 0., 0.], [2., 3., 0., 0.],
                       [0., 0., 3., 2.], [0., 0., 2., 3.]])
    obj = AnnData(matrix, obs=pd.DataFrame({"cluster": ["0", "0", "1", "1"],
        "sample": ["s1", "s2", "s1", "s2"], "manual_label": "pending"}, index=list("abcd")),
        var=pd.DataFrame(index=["A1", "A2", "B1", "B2"]))
    obj.layers["normalized_full"] = matrix.copy()
    obj.X = matrix - 10  # Explicit layer must be honored in both routing paths.
    obj.uns["notebook_project"] = {"species": "human"}
    markers = tmp_path / "markers.toml"
    markers.write_text('[[identity]]\nname="A"\nmarkers=["A1","A2"]\n'
                       '[[identity]]\nname="B"\nmarkers=["B1","B2"]\n')
    ns = dict(adata=obj, scl=scl, Path=Path, pd=pd, json=json, hashlib=hashlib,
        PROJECT_ROOT=tmp_path, RESULTS_DIR=tmp_path, CLUSTER_KEY="cluster",
        SAMPLE_KEY="sample", RESOLUTION=0.6, display=lambda *args: None)
    exec(parameters, ns)
    assert ns["RUN_MARKER_EVIDENCE"] is False
    assert ns["MARKER_METHOD"] == "auroc_consensus"
    assert ns["MARKER_OPTIONS"]["min_support_fraction"] == 0.4
    assert ns["MARKER_OPTIONS"]["negative_penalty"] == 0.25
    assert ns["MARKER_OPTIONS"]["marker_summary"] == "mean"
    assert ns["MARKER_OPTIONS"]["refinement_min_confidence"] is None
    assert ns["MARKER_OPTIONS"]["refinement_min_score_margin"] is None
    ns.update(RUN_MARKER_EVIDENCE=True, ANNOTATION_MARKER_FILE=str(markers), MARKER_HIERARCHICAL=hierarchical)
    ns["MARKER_OPTIONS"].update(refinement_min_confidence=0.03, refinement_min_score_margin=0.01)
    original_obs = obj.obs.copy(deep=True)
    for tag in ["annotation-evidence-state", "celltypist-evidence", "marker-evidence"]:
        exec(cell("sclucid:" + tag), ns)
    assert ns["candidate_review"].final_label.tolist() == ["A", "B"]
    assert ns["candidate_review"].needs_review.all()
    assert "annotation_review" not in obj.uns
    pd.testing.assert_frame_equal(obj.obs, original_obs)
    config = json.loads((tmp_path / "annotation_evidence_config.json").read_text())
    saved_config = json.loads(config["executed"]["marker"]["config_json"])
    assert saved_config["marker_method"] == "auroc_consensus"
    assert saved_config["marker_options"] == ns["MARKER_OPTIONS"]
    assert saved_config["effective_marker_options"] == ns["_annotation_marker_options"]()
    prefix = "hierarchical_marker" if hierarchical else "marker_annotation_evidence"
    scorer = config["scorer_params"][prefix + "_params"]
    assert scorer["method"] == "auroc_consensus"
    if hierarchical:
        assert scorer["options"]["refinement_min_confidence"] == 0.03
        assert scorer["options"]["refinement_min_score_margin"] == 0.01
    else:
        assert "refinement_min_confidence" not in saved_config["effective_marker_options"]
        assert "refinement_min_score_margin" not in saved_config["effective_marker_options"]
        assert scorer["min_support_fraction"] == 0.4
        assert scorer["negative_penalty"] == 0.25
    ns["_require_annotation_evidence"]()
    obj.write_h5ad(tmp_path / "evidence.h5ad")
    restored = read_h5ad(tmp_path / "evidence.h5ad")
    stored = restored.uns["sclucid"]["analysis"]["annotation"]
    assert stored[prefix + "_params"]["method"] == "auroc_consensus"
    assert stored["annotation_review_table"].needs_review.all()
    for parameter in ("refinement_min_confidence", "refinement_min_score_margin"):
        original = ns["MARKER_OPTIONS"][parameter]
        ns["MARKER_OPTIONS"][parameter] = 0.2
        with pytest.raises(ValueError, match="missing/stale"):
            ns["_require_annotation_evidence"]()
        ns["MARKER_OPTIONS"][parameter] = original
    ns["MARKER_METHOD"] = "auroc_detection"
    with pytest.raises(ValueError, match="missing/stale"):
        ns["_require_annotation_evidence"]()
