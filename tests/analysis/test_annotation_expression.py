"""Expression provenance regression tests for annotation helpers."""

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData
from scipy import sparse

from scLucid.analysis.annotation.expression import resolve_annotation_expression
from scLucid.analysis.annotation.scoring import score_cell_types
from scLucid.analysis.config import AnnotationConfig


@pytest.fixture
def expression_data():
    data = AnnData(
        X=sparse.csr_matrix([[4.0, 0.0, 1.0], [0.0, 4.0, 1.0]]),
        obs=pd.DataFrame(index=["c1", "c2"]),
        var=pd.DataFrame(index=["A", "B", "C"]),
    )
    data.raw = data.copy()
    data = data[:, ["A", "B"]].copy()
    data.layers["normalized"] = sparse.csr_matrix([[0.0, 3.0], [3.0, 0.0]])
    return data


def test_raw_retains_full_gene_universe_without_copy(expression_data):
    selected = resolve_annotation_expression(expression_data, use_raw=True)
    assert selected.var_names.tolist() == ["A", "B", "C"]
    assert selected.X is expression_data.raw.X
    assert selected.raw is None
    selected.obs["new"] = True
    selected.var["new"] = True
    assert "new" not in expression_data.obs
    assert "new" not in expression_data.raw.var


def test_explicit_layer_and_default_x_ignore_raw(expression_data):
    selected = resolve_annotation_expression(expression_data, layer="normalized")
    assert selected.X is expression_data.layers["normalized"]
    assert resolve_annotation_expression(expression_data).X is expression_data.X
    assert selected.raw is None


@pytest.mark.parametrize("kwargs", [{"layer": "missing"}, {"layer": "normalized", "use_raw": True}])
def test_source_never_silently_falls_back(expression_data, kwargs):
    with pytest.raises(ValueError):
        resolve_annotation_expression(expression_data, **kwargs)


def test_missing_raw_fails(expression_data):
    expression_data.raw = None
    with pytest.raises(ValueError, match="requires adata.raw"):
        resolve_annotation_expression(expression_data, use_raw=True)


@pytest.mark.parametrize("bad_value", [-1.0, np.nan, np.inf])
@pytest.mark.parametrize("sparse_input", [True, False])
def test_invalid_expression_fails(expression_data, bad_value, sparse_input):
    values = expression_data.X.toarray()
    values[0, 0] = bad_value
    expression_data.X = sparse.csr_matrix(values) if sparse_input else values
    with pytest.raises(ValueError, match="finite and nonnegative"):
        resolve_annotation_expression(expression_data)


@pytest.mark.parametrize(
    "axis,ids", [("obs", ["c", "c"]), ("var", ["A", "A"]), ("obs", ["", "c"]), ("var", ["A", " "])]
)
def test_invalid_identifiers_fail(expression_data, axis, ids):
    setattr(expression_data, f"{axis}_names", ids)
    with pytest.raises(ValueError, match="nonempty, unique"):
        resolve_annotation_expression(expression_data)


def test_scanpy_receives_selected_layer_never_implicit_raw(expression_data, tmp_path, monkeypatch):
    marker_file = tmp_path / "markers.toml"
    marker_file.write_text('[["types"]]\nname = "Type_A"\nmarkers = ["A"]\n')
    original_x = expression_data.X.copy()
    original_raw = expression_data.raw.X.copy()

    def fake_score(data, genes, *, score_name, use_raw, **kwargs):
        assert use_raw is False
        assert data.raw is None
        assert data.X is expression_data.layers["normalized"]
        data.obs[score_name] = data.X[:, 0].toarray().ravel()

    monkeypatch.setattr("scLucid.analysis.annotation.scoring.sc.tl.score_genes", fake_score)
    score_cell_types(expression_data, str(marker_file), layer="normalized", min_genes=1)
    assert expression_data.obs["Type_A_score"].tolist() == [0.0, 3.0]
    assert (original_x != expression_data.X).nnz == 0
    assert (original_raw != expression_data.raw.X).nnz == 0


def test_raw_scoring_finds_markers_excluded_from_hvg(expression_data, tmp_path):
    marker_file = tmp_path / "markers.toml"
    marker_file.write_text('[["types"]]\nname = "Type_C"\nmarkers = ["C"]\n')
    result = score_cell_types(
        expression_data,
        str(marker_file),
        use_raw=True,
        min_genes=1,
        scoring_backend="ucell",
        copy=True,
    )
    assert result.obs["Type_C_score"].notna().all()
    assert "Type_C_score" not in expression_data.obs


def test_config_exposes_source_and_margin():
    config = AnnotationConfig(expression_layer="log1p_norm", min_score_margin=0.15)
    assert config.expression_layer == "log1p_norm"
    assert config.min_score_margin == 0.15
    assert config.use_raw is False
    with pytest.raises(ValueError):
        AnnotationConfig(min_score_margin=float("inf"))


@pytest.mark.parametrize("layer,use_raw", [(None, False), ("normalized", False), (None, True)])
def test_workflow_passes_explicit_source_and_margin(
    expression_data, tmp_path, monkeypatch, layer, use_raw
):
    from scLucid.analysis.annotation.workflow import run_annotation
    from scLucid.utils.manager import Manager

    expression_data.obs["cluster"] = ["0", "1"]
    marker_file = tmp_path / "markers.toml"
    marker_file.write_text('[["types"]]\nname = "Type_A"\nmarkers = ["A"]\n')
    monkeypatch.setattr(
        "scLucid.analysis.annotation.workflow.get_marker_manager",
        lambda **kwargs: Manager(str(marker_file)),
    )
    seen = []

    def fake_score(data, **kwargs):
        seen.append((kwargs["layer"], kwargs["use_raw"]))
        data.obs["Type_A_score"] = [1.0, 1.0]
        return data

    def fake_annotate(data, **kwargs):
        assert kwargs["layer"] == layer
        assert kwargs["use_raw"] == use_raw
        assert kwargs["min_score_margin"] == 0.15
        data.obs[kwargs["key_added"]] = ["Type_A", "Type_A"]
        return data

    monkeypatch.setattr("scLucid.analysis.annotation.workflow.score_cell_types", fake_score)
    monkeypatch.setattr("scLucid.analysis.annotation.workflow.annotate_clusters", fake_annotate)
    run_annotation(
        expression_data,
        AnnotationConfig(
            cluster_key="cluster",
            final_method="max_score",
            expression_layer=layer,
            use_raw=use_raw,
            min_score_margin=0.15,
            plot=False,
        ),
    )
    assert seen == [(layer, use_raw)]


def test_summary_does_not_average_purity_or_unrelated_score(expression_data):
    from scLucid.analysis.annotation.workflow import _build_annotation_evidence_summary

    expression_data.obs["cluster"] = ["0", "0"]
    expression_data.obs["label"] = ["Type_A", "Type_A"]
    expression_data.obs["Type_A_score"] = [0.2, 0.4]
    expression_data.obs["Unrelated_score"] = [100.0, 100.0]
    summary = _build_annotation_evidence_summary(
        expression_data,
        "cluster",
        "label",
        params={"annotation_evidence": {"0": {"score_columns": ["Type_A_score"]}}},
    )
    assert summary.loc[0, "label_purity"] == 1.0
    assert np.isnan(summary.loc[0, "annotation_confidence"])
    assert summary.loc[0, "marker_label"] == "Type_A"
    assert summary.loc[0, "assigned_marker_score"] == pytest.approx(0.3)
    assert (
        summary.loc[0, "annotation_confidence_reason"] == "uncalibrated_sources_reported_separately"
    )


def test_subtype_workflow_uses_each_accepted_parent_only(tmp_path, monkeypatch):
    from scLucid.analysis.annotation.workflow import run_lineage_state_annotation

    data = AnnData(
        X=np.ones((6, 3)),
        obs=pd.DataFrame({"cluster": ["0", "1", "2", "3", "4", "5"]}, index=list("abcdef")),
        var=pd.DataFrame(index=["A", "B", "C"]),
    )
    data.layers["normalized"] = np.full((6, 3), 2.0)
    data.obs["T_child_score"] = 1.0
    data.obs["B_child_score"] = 100.0
    marker = tmp_path / "marker.toml"
    marker.write_text(
        '[["types"]]\nname = "T_child"\nmarkers = ["A"]\n[["types"]]\nname = "B_child"\nmarkers = ["B"]\n'
    )
    lineage = tmp_path / "lineage.toml"
    lineage.write_text(
        '[["types"]]\nname = "T"\nmarkers = ["A"]\n[["types"]]\nname = "B"\nmarkers = ["B"]\n'
    )
    seen = []

    def fake_annotation(obj, **kwargs):
        if kwargs["key_added"] == "lineage":
            obj.obs["lineage"] = ["T", "T", "B", "B", "Unknown", "Unknown"]
        else:
            seen.append(tuple(obj.obs_names))
            assert np.all(obj.X == 2.0)
            assert kwargs["use_raw"] is False
            assert kwargs["layer"] is None
            candidates = list(kwargs["marker_config"].CELLS)
            expected = "T_child" if obj.obs_names[0] == "a" else "B_child"
            assert candidates == [expected]
            # B's higher existing score must not compete inside T.
            winner = max(candidates, key=lambda name: obj.obs[f"{name}_score"].mean())
            obj.obs[kwargs["key_added"]] = [winner, "Unknown"]
            obj.uns.setdefault("sclucid", {}).setdefault("analysis", {}).setdefault(
                "annotation", {}
            )
        return obj

    monkeypatch.setattr("scLucid.analysis.annotation.workflow.annotate_clusters", fake_annotation)
    result = run_lineage_state_annotation(
        data,
        AnnotationConfig(
            cluster_key="cluster",
            lineage_key="lineage",
            subtype_key="subtype",
            key_added="label",
            lineage_marker_config=str(lineage),
            subtype_marker_config=str(marker),
            subtype_parent_map={"T_child": "T", "B_child": "B"},
            expression_layer="normalized",
            run_scoring=False,
        ),
    )
    assert seen == [("a", "b"), ("c", "d")]
    assert result.obs["subtype"].astype(str).tolist() == [
        "T_child",
        "Unknown",
        "B_child",
        "Unknown",
        "Not_applicable",
        "Not_applicable",
    ]
    assert result.obs["label"].astype(str).tolist() == [
        "T_child",
        "T",
        "B_child",
        "B",
        "Unknown",
        "Unknown",
    ]


@pytest.mark.parametrize(
    "parent_map,reason",
    [
        ({"Child": "T"}, "no_within_parent_comparison"),
        (None, "no_eligible_subtypes"),
        ({"Child": "Wrong"}, "no_eligible_subtypes"),
    ],
)
def test_single_parent_cluster_retains_parent_label(
    expression_data, tmp_path, monkeypatch, parent_map, reason
):
    from scLucid.analysis.annotation.workflow import run_lineage_state_annotation

    expression_data.obs["cluster"] = ["0", "0"]
    marker = tmp_path / "marker.toml"
    marker.write_text('[["types"]]\nname = "Child"\nmarkers = ["A"]\n')
    lineage = tmp_path / "lineage.toml"
    lineage.write_text('[["types"]]\nname = "T"\nmarkers = ["A"]\n')

    def fake_annotation(obj, **kwargs):
        assert kwargs["key_added"] == "lineage"
        obj.obs["lineage"] = ["T", "T"]
        return obj

    monkeypatch.setattr("scLucid.analysis.annotation.workflow.annotate_clusters", fake_annotation)
    result = run_lineage_state_annotation(
        expression_data,
        AnnotationConfig(
            cluster_key="cluster",
            lineage_key="lineage",
            subtype_key="subtype",
            key_added="label",
            lineage_marker_config=str(lineage),
            subtype_marker_config=str(marker),
            subtype_parent_map=parent_map,
            run_scoring=False,
        ),
    )
    assert result.obs["label"].astype(str).tolist() == ["T", "T"]
    assert result.obs["subtype"].astype(str).tolist() == ["Unknown", "Unknown"]
    audit = result.uns["sclucid"]["analysis"]["annotation"]["subtype_parent_evidence"]
    assert audit["T"]["reason"] == reason


def test_subtype_parent_inference_preserves_original_ancestry_and_metadata(tmp_path):
    from scLucid.analysis.annotation.workflow import _resolve_subtype_parents
    from scLucid.utils.manager import Manager

    marker = tmp_path / "marker.toml"
    marker.write_text("""[[types]]
name = "T"
markers = ["A"]
[[types.minor]]
name = "T_child"
markers = ["A"]
[[types]]
name = "B_child"
markers = ["B"]
parent_lineage = "B"
[[types]]
name = "Unscoped"
markers = ["C"]
""")
    manager = Manager(str(marker))
    parents = _resolve_subtype_parents(manager, {"T", "B"}, explicit_map=None, target_lineage=None)
    assert parents == {"T_child": "T", "B_child": "B"}
    scoped = _resolve_subtype_parents(manager, {"T", "B"}, explicit_map=None, target_lineage="T")
    assert scoped == {"T_child": "T", "B_child": "B", "Unscoped": "T"}
    assert _resolve_subtype_parents(
        manager, {"T", "B"}, explicit_map={"Unscoped": "B"}, target_lineage="T"
    ) == {"Unscoped": "B"}
