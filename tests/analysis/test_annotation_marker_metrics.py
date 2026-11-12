"""Behavioral checks for native marker evidence and conservative consensus."""

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData, read_h5ad
from scipy import sparse
from sklearn.metrics import roc_auc_score

from scLucid.analysis.annotation import (
    merge_annotation_evidence,
    run_annotation_evidence,
    run_marker_annotation_evidence,
)
from scLucid.utils.manager import Manager


@pytest.fixture
def data():
    x = np.array([[3, 0, 1], [2, 0, 0], [0, 3, 1], [0, 2, 0]], dtype=float)
    a = AnnData(
        sparse.csr_matrix(x),
        obs=pd.DataFrame(
            {"cluster": ["0", "0", "1", "1"], "sample": ["a", "b", "a", "b"]}, index=list("abcd")
        ),
        var=pd.DataFrame(index=["A", "B", "C"]),
    )
    a.layers["lognorm"] = a.X.copy()
    return a


@pytest.fixture
def manager(tmp_path):
    p = tmp_path / "markers.toml"
    p.write_text(
        '[[identity]]\nname="Type_A"\nmarkers=["A", "MISSING"]\n[[identity]]\nname="Type_B"\nmarkers=["B"]\n'
    )
    return Manager(str(p), case_sensitive=True)


def run(data, manager, **kwargs):
    return run_marker_annotation_evidence(
        data, "cluster", manager, method="auroc_detection", layer="lognorm", **kwargs
    )


def namespace(data):
    return data.uns["sclucid"]["analysis"]["annotation"]


def test_auc_matches_sklearn_ties_and_zero_values(data, manager):
    result = run(data, manager, sample_col="sample")
    genes = namespace(data)["marker_annotation_evidence_marker_table"]
    for row in genes.itertuples():
        expected = roc_auc_score(
            data.obs.cluster.eq(row.cluster), data[:, row.gene].X.toarray().ravel()
        )
        assert row.auroc == pytest.approx(expected)
    assert result.marker_label.tolist() == ["Type_A", "Type_B"]
    assert result.marker_coverage.tolist() == [0.5, 1]
    assert result.n_samples.tolist() == [2, 2]
    assert manager.CELLS["Type_A"].markers == ["A", "MISSING"]
    assert namespace(data)["marker_annotation_evidence_sample_markers"].shape[0] == 8


def test_missing_markers_and_no_positive_support_stay_unknown(data, manager):
    result = run(data, manager, min_marker_coverage=0.9)
    assert result.marker_label.tolist() == ["Unknown", "Type_B"]
    data.layers["lognorm"] = sparse.csr_matrix(data.shape)
    assert run(data, manager).marker_label.eq("Unknown").all()
    manager.CELLS["Type_A"].markers = ["NOT_PRESENT"]
    manager.CELLS["Type_B"].markers = ["ALSO_MISSING"]
    assert run(data, manager).marker_label.eq("Unknown").all()


def test_tie_and_negative_marker_conflict_reject(data, manager):
    manager.CELLS["Type_B"].markers = ["A"]
    result = run(data, manager)
    assert result.loc[0, "marker_label"] == "Unknown"
    assert result.loc[0, "marker_decision"] == "ambiguous_margin"
    manager.CELLS["Type_B"].markers = ["B"]
    manager.CELLS["Type_A"].negative_markers = ["A"]
    assert run(data, manager).loc[0, "marker_label"] == "Unknown"
    candidates = namespace(data)["marker_annotation_evidence_candidates"]
    assert "negative_marker_conflict" in set(candidates.reason)


def test_one_cluster_has_no_auc_comparator(data, manager):
    data.obs["cluster"] = "only"
    result = run(data, manager)
    assert result.marker_label.tolist() == ["Unknown"]
    assert namespace(data)["marker_annotation_evidence_marker_table"].auroc.isna().all()


def test_explicit_parent_restriction_changes_comparison(data, manager):
    data.obs["parent"] = ["T", "T", "B", "B"]
    result = run(
        data, manager, parent_key="parent", candidate_parents={"Type_A": "T", "Type_B": "B"}
    )
    assert result.marker_label.eq("Unknown").all()  # No within-parent comparison
    assert namespace(data)["marker_annotation_evidence_marker_table"].n_out.eq(0).all()
    with pytest.raises(ValueError, match="candidate parent"):
        run(data, manager, parent_key="parent", candidate_parents={})


def test_full_gene_raw_and_no_source_fallback(data, manager):
    data.raw = data.copy()
    data = data[:, ["C"]].copy()
    result = run_marker_annotation_evidence(
        data, "cluster", manager, method="auroc_detection", use_raw=True
    )
    assert result.marker_label.tolist() == ["Type_A", "Type_B"]
    with pytest.raises(ValueError, match="not found"):
        run_marker_annotation_evidence(
            data, "cluster", manager, method="auroc_detection", layer="absent"
        )


def test_evidence_survives_h5ad_roundtrip(data, manager, tmp_path):
    run(data, manager, sample_col="sample")
    path = tmp_path / "evidence.h5ad"
    data.write_h5ad(path)
    restored = read_h5ad(path)
    pd.testing.assert_frame_equal(
        namespace(data)["marker_annotation_evidence_candidates"],
        namespace(restored)["marker_annotation_evidence_candidates"],
        check_categorical=False,
        check_dtype=False,
    )
    assert not namespace(restored)["marker_annotation_evidence_params"]["score_is_probability"]


def test_native_does_not_densify_whole_matrix(data, manager, monkeypatch):
    original = sparse.csc_matrix.toarray

    def guarded(self, *args, **kwargs):
        assert self.shape[1] == 1
        return original(self, *args, **kwargs)

    monkeypatch.setattr(sparse.csc_matrix, "toarray", guarded)
    run(data, manager)


def test_recursive_hierarchy_refines_and_keeps_parent(tmp_path):
    p = tmp_path / "tree.toml"
    p.write_text("""[[identity]]
name="T"
markers=["T"]
[[identity.minor]]
name="T1"
markers=["A"]
[[identity.minor]]
name="T2"
markers=["B"]
[[identity]]
name="Other"
markers=["O"]
[[identity.minor]]
name="OtherChild"
markers=["O"]
""")
    a = AnnData(
        sparse.csr_matrix(np.repeat([[4, 4, 0, 0], [4, 0, 4, 0], [0, 0, 0, 4]], 3, axis=0)),
        obs=pd.DataFrame(
            {"cluster": np.repeat(["0", "1", "2"], 3)}, index=[f"c{i}" for i in range(9)]
        ),
        var=pd.DataFrame(index=["T", "A", "B", "O"]),
    )
    result = run_annotation_evidence(
        a,
        "cluster",
        methods=("marker_manager",),
        marker_config=str(p),
        marker_method="auroc_detection",
        hierarchical=True,
    )
    assert result.final_label.tolist() == ["T1", "T2", "Other"]
    stages = namespace(a)["hierarchical_marker_marker_table"]
    within = stages[stages.comparison_parent == "T"]
    assert set(within.cluster) == {"0", "1"}
    assert within.n_out.eq(3).all()
    assert result.needs_review.all()
    assert (
        namespace(a)["hierarchical_marker_evidence"].loc[2, "refinement_status"]
        == "no_within_parent_comparator"
    )
    assert result.n_cells.tolist() == [3, 3, 3]
    assert result.lineage_confidence.tolist() == [0.875, 0.875, 1.0]
    assert result.subtype_confidence.iloc[:2].tolist() == [1.0, 1.0]
    assert pd.isna(result.subtype_confidence.iloc[2])
    params = namespace(a)["hierarchical_marker_params"]["stages"]["0"]["scorer"]
    assert len(params["marker_sha256"]) == 64
    a.write_h5ad(tmp_path / "hierarchy.h5ad")


def test_consensus_no_cross_scale_competition_or_llm_override(data):
    data.obs["reference"] = ["B"] * 4
    marker = pd.DataFrame(
        {
            "cluster": ["0", "1"],
            "marker_label": ["A", "B"],
            "marker_confidence": [0.1, 0.1],
            "needs_review": [False, False],
        }
    )
    llm = {
        "0": {"llm_label": "C", "llm_confidence": 1},
        "1": {"llm_label": "C", "llm_confidence": 1},
    }
    result = merge_annotation_evidence(
        data,
        "cluster",
        marker_evidence=marker,
        reference_key="reference",
        llm_annotations=llm,
        prefer_llm_when_confident=True,
    )
    assert result.final_label.tolist() == ["Unknown", "B"]
    assert result.annotation_confidence.tolist() == [0, 0.1]
    assert result.needs_review.all()
    result = merge_annotation_evidence(data, "cluster", llm_annotations=llm)
    assert result.final_label.eq("Unknown").all()
    marker = pd.concat([marker, marker.iloc[:1]], ignore_index=True)
    with pytest.raises(ValueError, match="one row per cluster"):
        merge_annotation_evidence(data, "cluster", marker_evidence=marker)


def test_case_insensitive_mouse_symbols_and_collision(data, manager):
    data.var_names = ["GeneA", "GeneB", "GeneC"]
    manager.case_sensitive = False
    manager.CELLS["Type_A"].markers = ["GENEA"]
    manager.CELLS["Type_B"].markers = ["GENEB"]
    assert run(data, manager).marker_label.tolist() == ["Type_A", "Type_B"]
    data.var_names = ["GeneA", "GENEA", "GeneC"]
    with pytest.raises(ValueError, match="Ambiguous feature"):
        run(data, manager)


def test_reference_score_and_purity_gate_are_separate(data):
    data.obs["reference"] = "T"
    data.obs["reference_score"] = 0.001
    result = merge_annotation_evidence(
        data, "cluster", reference_key="reference", reference_confidence_key="reference_score"
    )
    assert result.final_label.eq("Unknown").all()
    assert result.reference_label.eq("T").all()  # original prediction retained for review
    assert result.warnings.str.contains("reference_below_source_threshold").all()
    result = merge_annotation_evidence(
        data,
        "cluster",
        reference_key="reference",
        reference_confidence_key="reference_score",
        min_reference_confidence=0,
    )
    assert result.final_label.eq("T").all()
    data.obs["reference"] = ["T", "B", "T", "B"]
    data.obs["reference_score"] = 0.99
    assert (
        merge_annotation_evidence(
            data, "cluster", reference_key="reference", reference_confidence_key="reference_score"
        )
        .final_label.eq("Unknown")
        .all()
    )


def test_overlap_rejects_depleted_ranked_markers(data, manager):
    ranks = pd.DataFrame(
        {
            "group": ["0", "1"],
            "names": ["A", "B"],
            "scores": [-2.0, -3.0],
            "logfoldchanges": [-1.0, -2.0],
        }
    )
    result = run_marker_annotation_evidence(
        data, "cluster", manager, markers_df=ranks, layer="lognorm"
    )
    assert result.marker_label.eq("Unknown").all()


def test_program_evidence_uses_explicit_expression(data, manager, monkeypatch):
    import scLucid.analysis.annotation.evidence as module

    data.X = sparse.csr_matrix(-np.ones(data.shape))
    observed = []

    def score(expression, *, gene_list, score_name, use_raw):
        assert use_raw is False
        observed.append(expression.X.copy())
        expression.obs[score_name] = np.asarray(expression.X.sum(axis=1)).ravel()

    monkeypatch.setattr(module.sc.tl, "score_genes", score)
    result = module.run_program_annotation_evidence(
        data, "cluster", program_config=manager, layer="lognorm", min_genes=1
    )
    assert len(result) == 4
    assert observed
    assert (observed[0] != data.layers["lognorm"]).nnz == 0
    with pytest.raises(ValueError, match="raw"):
        module.run_program_annotation_evidence(data, "cluster", manager, use_raw=True)
