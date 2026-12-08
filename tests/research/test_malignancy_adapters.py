"""Q02 candidates preserve explicit sources, missing evidence and review boundaries."""

import json
from copy import deepcopy
from importlib import import_module

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from scLucid.research import plan_research, read_research_run, run_research
from scLucid.research.adapters import ADAPTERS, _adapter
from scLucid.research.malignancy_adapters import malignancy_adapters


def config(**overrides):
    return {
        "annotation_key": "identity",
        "cluster_key": "cluster",
        "species": "human",
        "cancer_type": None,
        "layer": "log1p",
        "use_raw": False,
        "expression_provenance": "Synthetic unintegrated log1p expression v1",
        "run_cnv": False,
        "cnv_layer": None,
        "cnv_score_key": None,
        "reference_labels": None,
        "cnv_provenance": None,
        "run_malignancy_score": False,
        "precomputed_signature_key": None,
        "signature_provenance": None,
        "threshold": 0.55,
        "suspect_threshold": 0.35,
        **overrides,
    }


def resource(**overrides):
    return {
        "resource_id": "synthetic-tumor-context",
        "version": "1",
        "species": "human",
        "case_sensitive": True,
        "evidence_role": "tumor_marker_context",
        "genes": ["EPCAM", "MISSING"],
        **overrides,
    }


@pytest.fixture
def data():
    expression = np.array([[0.0, 0.0, 0.0, 1.0], [0.9, 1.0, 1.0, 0.0]])
    obj = ad.AnnData(
        expression[::-1].copy(),
        obs=pd.DataFrame(
            {"identity": ["T cell", "epithelial"], "cluster": ["a", "b"]},
            index=["cell_0", "cell_1"],
        ),
        var=pd.DataFrame(index=["EPCAM", "MKI67", "KRAS", "TP53"]),
    )
    obj.layers["log1p"] = expression
    obj.layers["counts"] = np.array([[0, 0, 0, 2], [2, 2, 2, 0]])
    raw = ad.AnnData(expression.copy(), obs=obj.obs.copy(), var=obj.var.copy())
    obj.raw = raw
    obj.uns["existing"] = {"retain": [1, 2]}
    return obj


def adapter():
    return malignancy_adapters(_adapter)["malignancy_candidates"]


def run(data, root, *, definition=None, options=None):
    return adapter().function(
        data,
        resource() if definition is None else definition,
        config=config() if options is None else options,
        _output_root=root,
    )


def assert_unchanged(data, original):
    pd.testing.assert_frame_equal(data.obs, original.obs)
    pd.testing.assert_frame_equal(data.var, original.var)
    assert data.uns == original.uns
    for left, right in [
        (data.X, original.X),
        *[(data.layers[key], original.layers[key]) for key in data.layers],
        (data.raw.X, original.raw.X),
    ]:
        if sparse.issparse(left):
            assert (left != right).nnz == 0
        else:
            np.testing.assert_array_equal(left, right)
    pd.testing.assert_frame_equal(data.raw.var, original.raw.var)


@pytest.mark.parametrize("matrix_type", [np.asarray, sparse.csr_matrix, sparse.csc_matrix])
def test_real_marker_and_signature_backend_keep_source_and_review_boundary(
    data, tmp_path, monkeypatch, matrix_type
):
    data.X = matrix_type(data.X)
    data.layers["log1p"] = matrix_type(data.layers["log1p"])
    data.layers["counts"] = matrix_type(data.layers["counts"])
    original = data.copy()
    owner = import_module("scLucid.tumor.malignancy.interpretation")

    def forbidden(*args, **kwargs):
        raise AssertionError("A supplied marker resource must avoid implicit resource discovery")

    monkeypatch.setattr(owner, "get_marker_manager", forbidden)
    definition, options = resource(), config(
        run_malignancy_score=True, signature_provenance="Native human signature v1"
    )
    definition_before, options_before = deepcopy(definition), deepcopy(options)
    result = run(data, tmp_path, definition=definition, options=options)
    assert set(result) == set(adapter().outputs)
    assert adapter().questions == ("Q02",)
    assert adapter().input_types["annotations"] == "cell_annotations"
    assert "cell_annotations" not in adapter().outputs.values()
    assert not adapter().requires_malignancy
    assert result["cells"].cell_id.tolist() == data.obs_names.tolist()
    assert result["cells"].malignancy_call.tolist() == ["non_malignant", "malignant"]
    np.testing.assert_allclose(result["evidence"].tumor_marker_score, [0.0, 0.9])
    np.testing.assert_allclose(result["evidence"].malignancy_signature_score, [0.0, 1.0], atol=1e-9)
    for name in ["table", "cells", "evidence"]:
        assert result[name].needs_review.all()
        assert result[name].status.eq("review_required").all()
    assert result["sources"]["tumor_marker_score"]["missing_genes"] == ["MISSING"]
    assert result["sources"]["cnv_score"]["status"] == "disabled"
    assert result["sources"]["malignancy_signature_score"]["origin"] == "generated"
    assert result["audit"]["config"] == options
    assert result["audit"]["scientific_validation"] == "NOT_EVALUATED"
    assert result["audit"]["provenance_verified"] is False
    assert result["resource"] == definition
    assert definition == definition_before and options == options_before
    for name in ["sources", "summary", "resource", "audit"]:
        json.dumps(result[name], allow_nan=False)
    assert_unchanged(data, original)


def test_staging_owns_metadata_but_shares_all_expression_matrices(data):
    from scLucid.research.malignancy_adapters import _working_data

    staged = _working_data(data)
    assert not staged.is_view
    assert staged.X is data.X
    assert all(staged.layers[key] is data.layers[key] for key in data.layers)
    assert staged.raw.X is data.raw.X
    assert staged.obs is not data.obs and staged.var is not data.var
    assert staged.raw.var is not data.raw.var
    assert staged.uns == {}
    staged.obs["new"] = "candidate"
    staged.raw.var["new"] = "metadata"
    assert "new" not in data.obs and "new" not in data.raw.var


def test_x_raw_and_precomputed_sources_are_selected_exactly(data, tmp_path):
    root_x = tmp_path / "x"
    root_x.mkdir()
    x_result = run(data, root_x, options=config(layer=None))
    np.testing.assert_allclose(x_result["evidence"].tumor_marker_score, [0.9, 0.0])
    data.obs["chosen_cnv"] = [np.nan, 0.8]
    data.obs["chosen_signature"] = [0.1, 0.9]
    data.obs["analysis_cnv_score"] = [1.0, 0.0]
    data.obs["analysis_malignancy"] = [1.0, 0.0]
    restricted = data[:, ["TP53"]].copy()
    original = restricted.copy()
    root_raw = tmp_path / "raw"
    root_raw.mkdir()
    result = run(
        restricted,
        root_raw,
        options=config(
            layer=None,
            use_raw=True,
            cnv_score_key="chosen_cnv",
            cnv_provenance="External CNV v1",
            precomputed_signature_key="chosen_signature",
            signature_provenance="External signature v1",
        ),
    )
    assert result["sources"]["tumor_marker_score"]["expression_source"] == "raw"
    assert result["sources"]["cnv_score"]["source_key"] == "chosen_cnv"
    assert result["sources"]["cnv_score"]["status"] == "partial"
    assert result["sources"]["malignancy_signature_score"]["origin"] == "precomputed"
    assert result["cells"].malignancy_call.iloc[0] == "unresolved"
    assert np.isnan(result["cells"].malignancy_interpretation_score.iloc[0])
    assert result["evidence"].cnv_score.iloc[1] == 0.8
    assert result["evidence"].malignancy_signature_score.iloc[1] == 0.9
    assert_unchanged(restricted, original)


def test_disabled_sources_ignore_stale_columns_and_missing_markers_stay_unresolved(data, tmp_path):
    data.obs["cnv_score"] = [1.0, 0.0]
    data.obs["analysis_cnv_score"] = [1.0, 0.0]
    data.obs["analysis_malignancy"] = [1.0, 0.0]
    result = run(data, tmp_path, definition=resource(genes=["not_measured"]))
    assert result["cells"].malignancy_call.eq("unresolved").all()
    assert result["cells"].malignancy_interpretation_score.isna().all()
    assert result["sources"]["tumor_marker_score"]["status"] == "unavailable"
    assert result["sources"]["cnv_score"]["status"] == "disabled"
    assert result["sources"]["malignancy_signature_score"]["status"] == "disabled"
    assert result["summary"]["n_evidence_incomplete"] == len(data)


def test_requested_unmeasured_signature_remains_missing(data, tmp_path):
    result = run(
        data[:, ["EPCAM"]].copy(),
        tmp_path,
        options=config(
            run_malignancy_score=True,
            signature_provenance="Native human signature v1",
        ),
    )
    assert result["cells"].malignancy_call.eq("unresolved").all()
    assert result["evidence"].malignancy_signature_score.isna().all()
    assert result["sources"]["malignancy_signature_score"]["status"] == "unavailable"


@pytest.mark.parametrize(
    "overrides",
    [
        {"unknown": True},
        {"use_raw": "False"},
        {"run_cnv": 1},
        {"run_malignancy_score": "yes"},
        {"threshold": np.nan},
        {"threshold": True},
        {"suspect_threshold": 0.8},
        {"layer": "log1p", "use_raw": True},
        {"expression_provenance": ""},
        {"annotation_key": ""},
        {"cluster_key": ""},
        {"run_cnv": True, "cnv_score_key": "cnv", "cnv_provenance": "declared"},
        {"run_cnv": True, "cnv_provenance": "declared"},
        {"run_cnv": True, "cnv_provenance": "declared", "reference_labels": "T cell"},
        {"run_cnv": True, "cnv_provenance": "declared", "reference_labels": ["T cell", "T cell"]},
        {"cnv_layer": "counts"},
        {"reference_labels": ["T cell"]},
        {"cnv_provenance": "unused"},
        {"cnv_score_key": "external"},
        {"precomputed_signature_key": "external"},
        {"run_malignancy_score": True},
        {
            "run_malignancy_score": True,
            "precomputed_signature_key": "external",
            "signature_provenance": "declared",
        },
        {"signature_provenance": "unused"},
        {"species": "mouse", "run_malignancy_score": True, "signature_provenance": "declared"},
        {
            "species": "mouse",
            "run_cnv": True,
            "cnv_provenance": "declared",
            "reference_labels": ["T cell"],
        },
    ],
)
def test_configuration_requires_explicit_unambiguous_source_choices(overrides):
    with pytest.raises(ValueError):
        adapter().validate({"config": config(**overrides)})


def test_every_config_field_is_required():
    for key in config():
        options = config()
        del options[key]
        with pytest.raises(ValueError):
            adapter().validate({"config": options})


@pytest.mark.parametrize(
    "overrides",
    [
        {"unknown": "field"},
        {"species": "mouse"},
        {"version": ""},
        {"evidence_role": "malignancy_validation"},
        {"genes": []},
        {"genes": "EPCAM"},
        {"genes": ["EPCAM", "EPCAM"]},
        {"genes": [" Epcam"]},
        {"genes": [42]},
        {"case_sensitive": "False"},
        {"case_sensitive": False, "genes": ["EPCAM", "epcam"]},
    ],
)
def test_resource_requires_explicit_tumor_context_and_nonambiguous_genes(data, tmp_path, overrides):
    with pytest.raises(ValueError):
        run(data, tmp_path, definition=resource(**overrides))
    assert not list(tmp_path.iterdir())


def test_case_policy_and_resource_version_are_audited(data, tmp_path):
    data.var_names = ["epcam", "mki67", "kras", "tp53"]
    result = run(data, tmp_path, definition=resource(case_sensitive=False))
    assert result["sources"]["tumor_marker_score"]["feature_mapping"] == {"EPCAM": "epcam"}
    changed_root = tmp_path / "changed"
    changed_root.mkdir()
    changed = run(data, changed_root, definition=resource(case_sensitive=False, version="2"))
    pd.testing.assert_frame_equal(result["cells"], changed["cells"])
    assert result["audit"]["resource_sha256"] != changed["audit"]["resource_sha256"]
    data.var_names = ["EPCAM", "epcam", "KRAS", "TP53"]
    failed_root = tmp_path / "failed"
    failed_root.mkdir()
    with pytest.raises(ValueError, match="Ambiguous"):
        run(data, failed_root, definition=resource(case_sensitive=False))


@pytest.mark.parametrize(
    "options",
    [
        config(layer="absent"),
        config(cnv_score_key="absent", cnv_provenance="declared"),
        config(precomputed_signature_key="absent", signature_provenance="declared"),
    ],
)
def test_missing_explicit_sources_never_fall_back(data, tmp_path, options):
    original = data.copy()
    with pytest.raises((ValueError, KeyError)):
        run(data, tmp_path, options=options)
    assert_unchanged(data, original)


def test_raw_full_gene_expression_and_original_gene_counts_drive_real_independent_backends(
    tmp_path,
):
    rng = np.random.default_rng(23)
    counts = rng.poisson(8, size=(110, 72)).astype(float)
    counts[60:, :36] += rng.poisson(12, size=(50, 36))
    full = ad.AnnData(
        np.log1p(counts / counts.sum(axis=1, keepdims=True) * 10000),
        obs=pd.DataFrame(
            {"identity": ["T cell"] * 60 + ["epithelial"] * 50, "cluster": ["a"] * 60 + ["b"] * 50},
            index=[f"cell_{i}" for i in range(110)],
        ),
        var=pd.DataFrame(
            {
                "chromosome": ["1"] * 36 + ["2"] * 36,
                "start": np.arange(72),
                "end": np.arange(1, 73),
            },
            index=["EPCAM", "MKI67", "KRAS", "TP53", *[f"gene_{i}" for i in range(68)]],
        ),
    )
    full.layers["counts"] = sparse.csr_matrix(counts)
    full.raw = full
    restricted = full[:, 3:].copy()
    restricted.X = -np.ones(restricted.shape)
    original = restricted.copy()
    result = run(
        restricted,
        tmp_path,
        options=config(
            layer=None,
            use_raw=True,
            run_cnv=True,
            cnv_layer="counts",
            reference_labels=["T cell"],
            cnv_provenance="Native expression CNV proxy from original-gene counts",
            run_malignancy_score=True,
            signature_provenance="Native human signature from full-gene raw",
        ),
    )
    assert "EPCAM" not in restricted.var_names and "EPCAM" in restricted.raw.var_names
    assert result["audit"]["source"]["gene_ids"] == full.var_names.tolist()
    assert result["sources"]["tumor_marker_score"]["expression_source"] == "raw"
    assert result["sources"]["cnv_score"]["expression_source"] == "layer:counts"
    assert result["sources"]["malignancy_signature_score"]["expression_source"] == "raw"
    for name in ["cnv_score", "malignancy_signature_score"]:
        assert result["sources"][name]["origin"] == "generated"
        assert result["sources"][name]["status"] == "available"
        assert np.isfinite(result["evidence"][name]).all()
    assert result["cells"].malignancy_call_evidence_complete.all()
    assert_unchanged(restricted, original)


def test_external_scores_allow_other_species_without_claiming_generation(data, tmp_path):
    data.obs["external_cnv"] = [0.0, 1.0]
    data.obs["external_signature"] = [0.0, 1.0]
    result = run(
        data,
        tmp_path,
        definition=resource(species="mouse"),
        options=config(
            species="mouse",
            cnv_score_key="external_cnv",
            cnv_provenance="External declared mouse CNV",
            precomputed_signature_key="external_signature",
            signature_provenance="External declared mouse score",
        ),
    )
    assert result["sources"]["cnv_score"]["origin"] == "precomputed"
    assert result["sources"]["malignancy_signature_score"]["origin"] == "precomputed"
    assert result["audit"]["provenance_verified"] is False


@pytest.fixture
def workflow(data, tmp_path, monkeypatch):
    monkeypatch.setitem(ADAPTERS, "malignancy_candidates", adapter())
    data.obs["sample"] = ["s0", "s1"]
    source = tmp_path / "cells.h5ad"
    data.write_h5ad(source)
    markers = tmp_path / "markers.json"
    markers.write_text(json.dumps(resource()), encoding="utf-8")
    review = {
        "status": "accepted_with_limits",
        "evidence": "Synthetic source declarations",
        "limitations": ["Candidates are not reviewed malignancy labels"],
    }
    spec = {
        "schema_version": "research-v0.2",
        "catalog_version": "rq-v2-draft",
        "research": {
            "entry": "R01",
            "question": "Which cells need malignancy review?",
            "intended_use": "exploratory",
            "alternatives": ["Missing evidence"],
            "unanswered": ["Independent validation"],
            "requires_malignancy": False,
        },
        "inputs": {
            name: {
                "path": str(path),
                "kind": kind,
                "provenance": {"source": "synthetic", "evidence_role": "engineering"},
            }
            for name, path, kind in [("cells", source, "h5ad"), ("markers", markers, "json")]
        },
        "tasks": [
            {
                "id": "candidates",
                "adapter": "malignancy_candidates",
                "question_ids": ["Q02"],
                "inputs": {"data": {"input": "cells"}, "resource": {"input": "markers"}},
                "parameters": {"config": config()},
                "review": review,
            }
        ],
    }
    return spec, tmp_path / "store", {path: path.read_bytes() for path in (source, markers)}


def test_candidate_cells_cannot_bind_as_reviewed_annotations(workflow):
    spec, store, originals = workflow
    assert plan_research(spec, store)["eligible"]
    consumer = deepcopy(spec["tasks"][0])
    consumer["id"] = "overlay"
    consumer["inputs"]["annotations"] = {"task": "candidates", "output": "cells"}
    consumer["parameters"]["annotation_columns"] = ["malignancy_call"]
    spec["tasks"].append(consumer)
    plan = plan_research(spec, store)
    assert not plan["eligible"]
    assert any(
        row.get("detail")
        == "Input kind mismatch: overlay.annotations needs cell_annotations, got table"
        for row in plan["checks"]
    )
    assert not store.exists()
    assert all(path.read_bytes() == original for path, original in originals.items())


def test_candidate_group_table_cannot_replace_explicit_malignancy_review(workflow):
    spec, store, originals = workflow
    spec["tasks"].append(
        {
            "id": "reviewed",
            "adapter": "malignancy_review",
            "question_ids": ["Q02"],
            "inputs": {
                "data": {"input": "cells"},
                "review": {"task": "candidates", "output": "table"},
            },
            "parameters": {
                "sample_key": "sample",
                "cluster_key": "cluster",
                "key_added": "reviewed_malignancy",
            },
            "review": deepcopy(spec["tasks"][0]["review"]),
        }
    )
    assert plan_research(spec, store)["eligible"]
    with pytest.raises(ValueError, match="Review status and evidence_note must be explicit"):
        run_research(spec, store)
    (run_file,) = (store / "runs").glob("*/run.json")
    record = read_research_run(store, run_file.parent.name)
    assert record["execution_status"] == "FAILED"
    assert set(record["nodes"]) == {"candidates"}
    assert record["tasks"]["candidates"]["status"] == "COMPLETED"
    assert record["tasks"]["reviewed"]["status"] == "FAILED"
    assert "outputs" not in record["tasks"]["reviewed"]
    assert not list(store.rglob("annotations.json"))
    assert not list(store.rglob("*.h5ad"))
    assert all(path.read_bytes() == original for path, original in originals.items())
