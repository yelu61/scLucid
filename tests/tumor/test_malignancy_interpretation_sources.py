"""Missing and explicitly selected evidence remain auditable heuristic inputs."""

from copy import deepcopy
from importlib import import_module
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData, read_h5ad
from scipy import sparse

from scLucid.tumor.malignancy.interpretation import run_malignancy_interpretation


def _data():
    return AnnData(
        np.array([[0.0, 0.0, 0.0, 1.0], [0.9, 1.0, 1.0, 0.0]]),
        obs=pd.DataFrame(
            {"identity": ["T cell", "epithelial"], "cluster": ["a", "b"]}, index=["c1", "c2"]
        ),
        var=pd.DataFrame(index=["EPCAM", "MKI67", "KRAS", "TP53"]),
    )


def _manager(markers=("EPCAM",)):
    return SimpleNamespace(CELLS={"tumor": SimpleNamespace(markers=list(markers), metadata={})})


def _run(data, **kwargs):
    return run_malignancy_interpretation(
        data,
        annotation_key="identity",
        cluster_key="cluster",
        marker_manager=kwargs.pop("marker_manager", _manager()),
        run_malignancy_score=kwargs.pop("run_malignancy_score", False),
        **kwargs,
    )


def _namespace(data):
    return data.uns["sclucid"]["analysis"]["malignancy"]


def test_real_marker_scores_and_all_calls_remain_reviewable_after_h5ad_roundtrip(tmp_path):
    data = _data()
    review = _run(data)
    assert data.obs.malignancy_call.tolist() == ["non_malignant", "malignant"]
    assert data.obs.malignancy_call_needs_review.all()
    assert data.obs.malignancy_call_evidence_complete.all()
    assert review.needs_review.all()
    summary = _namespace(data)["malignancy_interpretation_summary"]
    assert summary["review_required"] is True
    assert summary["scientific_validation"] == "NOT_EVALUATED"
    assert summary["evidence_level"] == "heuristic"
    np.testing.assert_allclose(
        _namespace(data)["malignancy_interpretation_evidence"].tumor_marker_score, [0.0, 0.9]
    )
    data.write_h5ad(tmp_path / "interpretation.h5ad")
    restored = read_h5ad(tmp_path / "interpretation.h5ad")
    pd.testing.assert_frame_equal(restored.obs, data.obs)
    pd.testing.assert_frame_equal(
        _namespace(restored)["malignancy_interpretation_evidence"],
        _namespace(data)["malignancy_interpretation_evidence"],
    )
    assert (
        _namespace(restored)["malignancy_interpretation_sources"]["tumor_marker_score"]["status"]
        == "available"
    )


@pytest.mark.parametrize("problem", ["no_markers", "resource_failure"])
def test_unavailable_marker_evidence_is_not_negative(monkeypatch, problem):
    data = _data()
    data.obs["external_cnv"] = [0.0, 1.0]
    options = {"marker_manager": _manager(["unmeasured"])}
    if problem == "resource_failure":

        def fail(**kwargs):
            raise OSError("resource not readable")

        monkeypatch.setattr(
            import_module("scLucid.tumor.malignancy.interpretation"), "get_marker_manager", fail
        )
        options["marker_manager"] = None
    _run(data, cnv_score_key="external_cnv", **options)
    assert data.obs.malignancy_call.eq("unresolved").all()
    assert data.obs.malignancy_interpretation_score.isna().all()
    assert not data.obs.malignancy_call_evidence_complete.any()
    audit = _namespace(data)["malignancy_interpretation_sources"]["tumor_marker_score"]
    assert audit["status"] == "unavailable"
    assert audit["reason"]


def test_requested_partial_score_keeps_missing_cells_unresolved_without_reweighting():
    data = _data()
    data.obs["external_cnv"] = [np.nan, 0.8]
    _run(data, cnv_score_key="external_cnv")
    assert data.obs.malignancy_call.iloc[0] == "unresolved"
    assert np.isnan(data.obs.malignancy_interpretation_score.iloc[0])
    assert np.isnan(data.obs.malignancy_call_confidence.iloc[0])
    assert data.obs.malignancy_interpretation_score.iloc[1] == pytest.approx(
        (0.65 * 0.15 + 0.9 * 0.20 + 0.8 * 0.40) / 0.75
    )
    assert _namespace(data)["malignancy_interpretation_sources"]["cnv_score"]["status"] == "partial"


def test_disabled_sources_ignore_stale_scores_and_output_name_is_not_input():
    baseline = _data()
    _run(baseline)
    data = _data()
    for name in (
        "cnv_score",
        "analysis_cnv_score",
        "malignancy",
        "analysis_malignancy",
        "chosen_output",
    ):
        data.obs[name] = [1.0, 0.0]
    _run(data, malignancy_score_key="chosen_output")
    pd.testing.assert_series_equal(
        data.obs.malignancy_interpretation_score, baseline.obs.malignancy_interpretation_score
    )
    assert (
        _namespace(data)["malignancy_interpretation_sources"]["cnv_score"]["status"] == "disabled"
    )
    assert (
        _namespace(data)["malignancy_interpretation_sources"]["malignancy_signature_score"][
            "status"
        ]
        == "disabled"
    )


def test_explicit_signature_consumed_with_generation_disabled():
    data = _data()
    data.obs["external"] = [0.1, 1.0]
    _run(data, precomputed_signature_key="external")
    assert data.obs.malignancy_interpretation_score.iloc[1] == pytest.approx(
        (0.65 * 0.15 + 0.9 * 0.20 + 1.0 * 0.25) / 0.60
    )
    assert "analysis_malignancy" not in data.obs
    assert (
        _namespace(data)["malignancy_interpretation_sources"]["malignancy_signature_score"][
            "source_key"
        ]
        == "external"
    )


@pytest.mark.parametrize("source", ["layer", "raw"])
def test_expression_source_preserves_selected_gene_universe_and_input(source):
    full = _data()
    full.X = sparse.csr_matrix(full.X)
    data = full.copy()
    if source == "layer":
        data.layers["log1p"] = full.X.copy()
        data.X = sparse.csr_matrix(-np.ones(full.shape))
        options = {"layer": "log1p"}
    else:
        data.raw = full
        data = data[:, ["MKI67"]].copy()
        data.X = sparse.csr_matrix(-np.ones(data.shape))
        options = {"use_raw": True}
    before = data.X.copy()
    _run(data, **options)
    assert data.obs.malignancy_call.tolist() == ["non_malignant", "malignant"]
    assert (before != data.X).nnz == 0
    assert _namespace(data)["malignancy_interpretation_params"]["expression_source"] == (
        "layer:log1p" if source == "layer" else "raw"
    )


@pytest.mark.parametrize(
    "options",
    [
        {"layer": "absent"},
        {"use_raw": True},
        {"layer": "log1p", "use_raw": True},
        {"cnv_score_key": "absent"},
        {"precomputed_signature_key": "absent"},
        {"cnv_score_key": "invalid"},
        {"precomputed_signature_key": "invalid"},
        {"run_cnv": True, "cnv_layer": "absent"},
    ],
)
def test_invalid_explicit_source_rejected_atomically(options):
    data = _data()
    data.obs["invalid"] = [np.inf, 1.0]
    data.obs["malignancy_call"] = "existing"
    data.uns["sentinel"] = {"unchanged": True}
    obs_before = data.obs.copy(deep=True)
    uns_before = deepcopy(data.uns)
    with pytest.raises((ValueError, KeyError)):
        _run(data, **options)
    pd.testing.assert_frame_equal(data.obs, obs_before)
    assert data.uns == uns_before


def test_annotation_alone_never_triggers_positive_call_at_low_threshold():
    data = _data()
    data.obs["identity"] = "epithelial"
    data.X[:] = 0
    _run(data, threshold=0.1, suspect_threshold=0.05)
    assert data.obs.malignancy_call.eq("unresolved").all()


def test_generated_signature_with_missing_component_is_unavailable():
    data = _data()[:, ["EPCAM", "MKI67", "KRAS"]].copy()
    _run(data, run_malignancy_score=True)
    assert data.obs.malignancy_call.eq("unresolved").all()
    assert data.obs.analysis_malignancy.isna().all()
    source = _namespace(data)["malignancy_interpretation_sources"]["malignancy_signature_score"]
    assert source["status"] == "unavailable"
    assert "tumor_suppressor" in source["reason"]


@pytest.mark.parametrize("matrix_type", [np.asarray, sparse.csr_matrix, sparse.csc_matrix])
def test_real_signature_backend_uses_selected_expression_without_old_score_reuse(matrix_type):
    data = _data()
    data.X = matrix_type(data.X)
    data.obs["analysis_malignancy"] = [1.0, 0.0]
    _run(data, run_malignancy_score=True)
    np.testing.assert_allclose(data.obs.analysis_malignancy, [0.0, 1.0], atol=1e-9)
    assert data.obs.malignancy_call.tolist() == ["non_malignant", "malignant"]


@pytest.mark.parametrize("low_umi", [False, True])
def test_real_cnv_backend_respects_separate_count_source_and_preserves_input(low_umi):
    rng = np.random.default_rng(11)
    counts = rng.poisson(8, size=(120, 100)).astype(float)
    counts[60:, :50] += rng.poisson(12, size=(60, 50))
    if low_umi:
        counts = rng.integers(0, 5, size=counts.shape).astype(float)
    data = AnnData(
        -np.ones_like(counts),
        obs=pd.DataFrame(
            {"identity": ["T cell"] * 60 + ["epithelial"] * 60, "cluster": ["a"] * 60 + ["b"] * 60},
            index=[f"cell_{i}" for i in range(120)],
        ),
        var=pd.DataFrame(
            {
                "chromosome": ["1"] * 50 + ["2"] * 50,
                "start": np.arange(100),
                "end": np.arange(1, 101),
            },
            index=["EPCAM", *[f"gene_{i}" for i in range(99)]],
        ),
    )
    data.layers["counts"] = sparse.csr_matrix(counts)
    data.layers["log1p"] = sparse.csr_matrix(np.log1p(counts))
    before_var = data.var.copy()
    _run(data, layer="log1p", cnv_layer="counts", run_cnv=True, reference_labels=["T cell"])
    assert (
        _namespace(data)["malignancy_interpretation_sources"]["cnv_score"]["status"] == "available"
    )
    assert np.isfinite(data.obs.analysis_cnv_score).all()
    np.testing.assert_array_equal(data.X, -np.ones_like(counts))
    np.testing.assert_array_equal(data.layers["counts"].toarray(), counts)
    np.testing.assert_array_equal(data.layers["log1p"].toarray(), np.log1p(counts))
    pd.testing.assert_frame_equal(data.var, before_var)


def test_cnv_backend_uses_separate_source_and_no_reference_means_unavailable(monkeypatch):
    seen = []

    def infer(data, *, reference_cells, reference_key, key_added, layer):
        assert layer == "_sclucid_cnv_counts"
        assert data.layers[layer] is data.X
        seen.append((reference_cells, reference_key, layer, data.X.copy()))
        data.obs[f"{key_added}_score"] = [0.0, 1.0]
        return data

    monkeypatch.setattr(import_module("scLucid.tumor.cnv.infercnv"), "infer_cnv", infer)
    data = _data()
    data.layers["counts"] = np.array([[40, 1, 1, 20], [80, 20, 20, 1]])
    _run(data, run_cnv=True, cnv_layer="counts", reference_labels=["T cell"])
    assert seen[0][:2] == (["T cell"], "identity")
    np.testing.assert_array_equal(seen[0][3], data.layers["counts"])
    assert (
        _namespace(data)["malignancy_interpretation_sources"]["cnv_score"]["expression_source"]
        == "layer:counts"
    )
    no_reference = _data()
    no_reference.obs["identity"] = "epithelial"
    no_reference.layers["counts"] = data.layers["counts"].copy()
    _run(no_reference, run_cnv=True, cnv_layer="counts")
    assert len(seen) == 1
    assert no_reference.obs.malignancy_call.eq("unresolved").all()


def test_backend_failure_cannot_publish_partial_backend_mutations(monkeypatch):
    data = _data()
    data.layers["counts"] = np.full(data.shape, 40)
    before = data.layers["counts"].copy()

    def fail(working, **kwargs):
        assert working.X is data.layers["counts"]
        working.obs["leaked_backend_column"] = 1
        working.var["leaked_backend_column"] = 1
        working.uns["leaked_backend_metadata"] = True
        raise RuntimeError("backend interrupted")

    monkeypatch.setattr(import_module("scLucid.tumor.cnv.infercnv"), "infer_cnv", fail)
    _run(data, run_cnv=True, cnv_layer="counts", reference_labels=["T cell"])
    assert "leaked_backend_column" not in data.obs
    assert "leaked_backend_column" not in data.var
    assert "leaked_backend_metadata" not in data.uns
    np.testing.assert_array_equal(data.layers["counts"], before)
    assert data.obs.malignancy_call.eq("unresolved").all()
    assert (
        "backend interrupted"
        in _namespace(data)["malignancy_interpretation_sources"]["cnv_score"]["reason"]
    )


@pytest.mark.parametrize(
    "values",
    [
        pd.to_datetime(["2025-01-01", "2025-01-02"]),
        pd.to_timedelta([1, 2], unit="days"),
        pd.Series([True, 0.5], dtype=object),
        [False, True],
        [1 + 0j, 0.5 + 0j],
        ["0", "1"],
    ],
)
def test_external_score_requires_real_numeric_values_and_rejects_atomically(values):
    data = _data()
    data.obs["external"] = np.asarray(values)
    before = data.obs.copy()
    with pytest.raises(ValueError, match="real numeric"):
        _run(data, precomputed_signature_key="external")
    pd.testing.assert_frame_equal(data.obs, before)
    assert not data.uns


def test_mutation_api_rejects_views_without_materializing_them():
    data = _data()
    view = data[:1]
    before = data.obs.copy()
    with pytest.raises(ValueError, match="view"):
        _run(view)
    assert view.is_view
    pd.testing.assert_frame_equal(data.obs, before)
    assert not data.uns


def test_signature_staging_shares_matrix_but_owns_metadata(monkeypatch):
    data = _data()

    def score(working, **kwargs):
        assert working.X is data.X
        working.obs[kwargs["key_added"]] = [0.0, 1.0]
        working.obs["private_backend_obs"] = "private"
        working.var["private_backend_var"] = "private"
        working.uns["private_backend_uns"] = "private"
        return working

    monkeypatch.setattr(
        import_module("scLucid.tumor.malignancy.scoring"), "score_malignancy", score
    )
    _run(data, run_malignancy_score=True)
    assert "private_backend_obs" not in data.obs
    assert "private_backend_var" not in data.var
    assert "private_backend_uns" not in data.uns
    assert data.obs.analysis_malignancy.tolist() == [0.0, 1.0]


def test_source_audit_retains_requested_and_unmeasured_genes():
    data = _data()
    _run(data, marker_manager=_manager(["EPCAM", "absent"]), run_malignancy_score=True)
    sources = _namespace(data)["malignancy_interpretation_sources"]
    assert sources["tumor_marker_score"]["requested_genes"] == ["EPCAM", "absent"]
    assert sources["tumor_marker_score"]["measured_genes"] == ["EPCAM"]
    assert sources["tumor_marker_score"]["missing_genes"] == ["absent"]
    assert (
        "PTEN" in sources["malignancy_signature_score"]["requested_genes"]["tumor_suppressor_genes"]
    )
    assert (
        "PTEN" in sources["malignancy_signature_score"]["missing_genes"]["tumor_suppressor_genes"]
    )


def test_nonestimable_constant_external_score_is_not_zero_evidence():
    data = _data()
    data.obs["external"] = 5.0
    _run(data, precomputed_signature_key="external")
    assert data.obs.malignancy_call.eq("unresolved").all()
    assert data.obs.malignancy_interpretation_score.isna().all()


@pytest.mark.parametrize("name", ["use_raw", "run_cnv", "run_malignancy_score"])
def test_source_flags_reject_truthy_strings_before_mutation(name):
    data = _data()
    before = data.obs.copy()
    with pytest.raises(ValueError, match="must be bool"):
        _run(data, **{name: "False"})
    pd.testing.assert_frame_equal(data.obs, before)
    assert not data.uns


@pytest.mark.parametrize("partial", [False, True])
def test_missing_evidence_never_becomes_low_purity_warning(partial):
    data = _data()
    data.obs["external"] = [np.nan, 0.9 if partial else np.nan]
    _run(data, precomputed_signature_key="external")
    summary = _namespace(data)["malignancy_interpretation_summary"]
    assert summary["purity_assessment_status"] == "insufficient_evidence"
    assert summary["low_tumor_purity_warning"] is False
    assert "not assessed" in summary["purity_message"].lower()


def test_case_insensitive_manager_preserves_feature_mapping():
    data = _data()
    data.var_names = ["Epcam", "Mki67", "Kras", "Tp53"]
    manager = _manager(["EPCAM", "ABSENT"])
    manager.case_sensitive = False
    _run(data, marker_manager=manager)
    assert data.obs.malignancy_call.tolist() == ["non_malignant", "malignant"]
    source = _namespace(data)["malignancy_interpretation_sources"]["tumor_marker_score"]
    assert source["feature_mapping"] == {"EPCAM": "Epcam"}
    assert source["missing_genes"] == ["ABSENT"]
    assert source["measured_genes"] == ["Epcam"]


def test_case_insensitive_feature_collision_rejected_atomically():
    data = _data()
    data.var_names = ["EPCAM", "Epcam", "KRAS", "TP53"]
    manager = _manager()
    manager.case_sensitive = False
    before = data.obs.copy()
    with pytest.raises(ValueError, match="case-insensitive"):
        _run(data, marker_manager=manager)
    pd.testing.assert_frame_equal(data.obs, before)
    assert not data.uns
