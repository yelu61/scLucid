"""Native marker candidates retain source definitions without applying identities."""

import json
from copy import deepcopy

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from scLucid.research import plan_research, read_research_run, run_research
from scLucid.research.adapters import _adapter
from scLucid.research.candidate_adapters import candidate_adapters


@pytest.fixture
def data():
    normalized = np.array([[3, 0, 1], [2, 0, 0], [0, 3, 1], [0, 2, 0]], dtype=float)
    obj = ad.AnnData(
        sparse.csr_matrix(normalized[:, [1, 0, 2]]),
        obs=pd.DataFrame(
            {"cluster": ["0", "0", "1", "1"], "sample": ["s0", "s1", "s0", "s1"]},
            index=["a", "b", "c", "d"],
        ),
        var=pd.DataFrame(index=["A", "B", "C"]),
    )
    obj.layers["lognorm"] = sparse.csr_matrix(normalized)
    obj.uns["existing"] = {"retain": [1, 2]}
    return obj


def resource():
    return {
        "resource_id": "synthetic-identities",
        "version": "1",
        "species": "synthetic",
        "case_sensitive": True,
        "candidates": [
            {"label": "Type_A", "positive": ["A", "MISSING"], "negative": ["B", "NEG_MISSING"]},
            {"label": "Type_B", "positive": ["B"], "negative": ["A"]},
        ],
    }


def config(**overrides):
    return {
        "cluster_key": "cluster",
        "sample_col": "sample",
        "species": "synthetic",
        "layer": "lognorm",
        "use_raw": False,
        "expression_provenance": "Synthetic nonnegative unintegrated log1p expression v1",
        "method": "auroc_detection",
        "min_overlap": 1,
        "min_confidence": 0.05,
        "min_score_margin": 0.0,
        "min_marker_coverage": 0.5,
        "min_detection": 0.1,
        "min_auc": 0.5,
        "marker_summary": "mean",
        **overrides,
    }


def adapter():
    return candidate_adapters(_adapter)["marker_candidates"]


def run(data, tmp_path, *, definition=None, options=None):
    return adapter().function(
        data,
        resource() if definition is None else definition,
        config=config() if options is None else options,
        _output_root=tmp_path,
    )


def test_native_candidates_keep_all_tables_resources_and_input_immutable(
    data, tmp_path, monkeypatch
):
    import scLucid.analysis.annotation.evidence as owner

    def forbidden(*args, **kwargs):
        raise AssertionError(
            "Candidate scoring cannot call composite annotation or implicit marker resources"
        )

    monkeypatch.setattr(owner, "run_annotation_evidence", forbidden)
    monkeypatch.setattr(owner, "get_marker_manager", forbidden)
    monkeypatch.setattr(owner.sc.tl, "rank_genes_groups", forbidden)
    original_obs, original_uns = data.obs.copy(deep=True), deepcopy(data.uns)
    original_x, original_layer = data.X.copy(), data.layers["lognorm"].copy()
    definition = resource()
    original_resource = deepcopy(definition)
    result = run(data, tmp_path, definition=definition)
    assert set(result) == set(adapter().outputs)
    assert result["table"].marker_label.tolist() == ["Type_A", "Type_B"]
    assert result["table"].needs_review.all()
    assert result["table"].status.eq("review_required").all()
    assert len(result["candidates"]) == 4
    assert len(result["genes"]) == 4
    assert len(result["sample_markers"]) == 8
    assert result["resource"] == original_resource
    assert result["audit"]["config"] == config()
    assert result["audit"]["source"]["kind"] == "layer"
    assert result["audit"]["source"]["layer"] == "lognorm"
    assert result["audit"]["expression_provenance_verified"] is False
    assert result["audit"]["scientific_validation"] == "NOT_EVALUATED"
    assert not result["audit"]["native_parameters"]["score_is_probability"]
    assert "cell_annotations" not in result
    coverage = result["coverage"]
    assert coverage.loc[coverage.gene.eq("NEG_MISSING"), "status"].tolist() == ["missing_gene"]
    assert coverage.loc[coverage.gene.eq("MISSING"), "role"].tolist() == ["positive"]
    assert definition == original_resource
    pd.testing.assert_frame_equal(data.obs, original_obs)
    assert data.uns == original_uns
    assert (original_x != data.X).nnz == (data.layers["lognorm"] != original_layer).nnz == 0


def test_explicit_x_and_raw_keep_their_own_gene_universe(data, tmp_path):
    x_output = run(data, tmp_path, options=config(layer=None))
    assert x_output["table"].marker_label.tolist() == ["Type_B", "Type_A"]
    full = data.copy()
    full.X = full.layers["lognorm"].copy()
    data.raw = full
    restricted = data[:, ["C"]].copy()
    raw_root = tmp_path / "raw"
    raw_root.mkdir()
    raw_output = run(restricted, raw_root, options=config(layer=None, use_raw=True))
    assert raw_output["table"].marker_label.tolist() == ["Type_A", "Type_B"]
    assert raw_output["audit"]["source"]["kind"] == "raw"
    assert raw_output["audit"]["source"]["gene_ids"] == ["A", "B", "C"]
    assert restricted.var_names.tolist() == ["C"]


def test_missing_marker_coverage_and_no_comparator_remain_reviewable(data, tmp_path):
    result = run(data, tmp_path, options=config(min_marker_coverage=0.9))
    assert result["table"].marker_label.tolist() == ["Unknown", "Type_B"]
    assert "low_marker_coverage" in set(result["candidates"].reason)
    one = data.copy()
    one.obs["cluster"] = "only"
    single_root = tmp_path / "single"
    single_root.mkdir()
    single = run(one, single_root)
    assert single["table"].marker_label.tolist() == ["Unknown"]
    assert single["genes"].auroc.isna().all()
    assert single["genes"].n_out.eq(0).all()


def test_consensus_reuses_existing_metric_and_records_its_thresholds(data, tmp_path):
    options = config(method="auroc_consensus", min_support_fraction=0.5, negative_penalty=0.25)
    adapter().validate({"config": options})
    result = run(data, tmp_path, options=options)
    assert result["table"].marker_label.tolist() == ["Type_A", "Type_B"]
    assert result["audit"]["native_parameters"]["min_support_fraction"] == 0.5
    candidates = result["candidates"].set_index(["cluster", "candidate_label"])
    assert candidates.loc[("0", "Type_A"), "score"] == 0.5
    assert candidates.loc[("0", "Type_A"), "n_expected_markers"] == 2


def test_resource_version_and_membership_changes_have_distinct_identity(data, tmp_path):
    first = run(data, tmp_path)
    changed = resource()
    changed["version"] = "2"
    changed["candidates"][0]["positive"] = ["C"]
    changed_root = tmp_path / "changed"
    changed_root.mkdir()
    second = run(data, changed_root, definition=changed)
    assert first["audit"]["resource_sha256"] != second["audit"]["resource_sha256"]
    assert second["resource"] == changed
    assert second["table"].marker_label.iloc[0] == "Unknown"


def test_resource_metadata_alone_is_part_of_identity(data, tmp_path):
    first = run(data, tmp_path)
    changed = resource()
    changed["version"] = "2"
    changed_root = tmp_path / "metadata_only"
    changed_root.mkdir()
    second = run(data, changed_root, definition=changed)
    pd.testing.assert_frame_equal(first["table"], second["table"])
    assert (
        first["audit"]["native_parameters"]["marker_sha256"]
        == second["audit"]["native_parameters"]["marker_sha256"]
    )
    assert first["audit"]["resource_sha256"] != second["audit"]["resource_sha256"]


def test_no_measured_markers_and_no_sample_column_survive_handoff(data, tmp_path):
    from scLucid.utils._table_io import read_table, write_table

    restricted = data[:, ["C"]].copy()
    result = run(restricted, tmp_path, options=config(sample_col=None))
    assert adapter().uses_workspace
    assert result["table"].marker_label.eq("Unknown").all()
    assert result["table"].status.eq("review_required").all()
    assert result["genes"].empty
    assert result["sample_markers"].empty
    assert result["candidates"].reason.eq("no_comparable_marker_evidence").all()
    assert result["coverage"].status.eq("missing_gene").all()
    for name, kind in adapter().outputs.items():
        if kind == "table":
            path = tmp_path / f"{name}.json"
            write_table(path, result[name], index=False)
            restored = read_table(path)
            pd.testing.assert_frame_equal(restored, result[name], check_index_type=False)
        else:
            json.dumps(result[name], allow_nan=False)


def test_case_insensitive_matching_is_explicit_and_feature_collisions_fail(data, tmp_path):
    definition = resource()
    definition["case_sensitive"] = False
    data.var_names = ["a", "b", "c"]
    result = run(data, tmp_path, definition=definition)
    assert result["table"].marker_label.tolist() == ["Type_A", "Type_B"]
    assert set(result["coverage"].loc[result["coverage"].present, "matched_gene"]) == {"a", "b"}
    data.var_names = ["a", "A", "c"]
    bad_root = tmp_path / "collision"
    bad_root.mkdir()
    with pytest.raises(ValueError, match="Ambiguous feature IDs"):
        run(data, bad_root, definition=definition)
    assert not list(bad_root.iterdir())


@pytest.mark.parametrize(
    "fault",
    [
        "unknown",
        "candidate_unknown",
        "duplicate_label",
        "folded_label",
        "empty_positive",
        "string_genes",
        "duplicate_gene",
        "duplicate_negative",
        "fold_collision",
        "contradictory_gene",
        "case_type",
        "species",
        "no_candidates",
        "empty_version",
    ],
)
def test_invalid_resources_are_rejected_before_staging(data, tmp_path, fault):
    definition = resource()
    if fault == "unknown":
        definition["url"] = "https://invalid.example/markers"
    elif fault == "candidate_unknown":
        definition["candidates"][0]["url"] = "https://invalid.example/markers"
    elif fault == "duplicate_label":
        definition["candidates"][1]["label"] = "Type_A"
    elif fault == "folded_label":
        definition["case_sensitive"] = False
        definition["candidates"][1]["label"] = "type_a"
    elif fault == "empty_positive":
        definition["candidates"][0]["positive"] = []
    elif fault == "string_genes":
        definition["candidates"][0]["positive"] = "A"
    elif fault == "duplicate_gene":
        definition["candidates"][0]["positive"] = ["A", "A"]
    elif fault == "duplicate_negative":
        definition["candidates"][0]["negative"] = ["B", "B"]
    elif fault == "fold_collision":
        definition["case_sensitive"] = False
        definition["candidates"][0]["positive"] = ["A", "a"]
    elif fault == "contradictory_gene":
        definition["candidates"][0]["negative"] = ["A"]
    elif fault == "case_type":
        definition["case_sensitive"] = "false"
    elif fault == "species":
        definition["species"] = "other"
    elif fault == "no_candidates":
        definition["candidates"] = []
    elif fault == "empty_version":
        definition["version"] = ""
    with pytest.raises(ValueError):
        run(data, tmp_path, definition=definition)
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize(
    "overrides", [{"layer": "missing"}, {"use_raw": True}, {"layer": None, "use_raw": True}]
)
def test_missing_or_ambiguous_expression_never_falls_back(data, tmp_path, overrides):
    with pytest.raises(ValueError):
        run(data, tmp_path, options=config(**overrides))
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize(
    "overrides",
    [
        {"method": "overlap"},
        {"typo": 1},
        {"min_overlap": True},
        {"min_confidence": float("nan")},
        {"min_marker_coverage": 1.1},
        {"expression_provenance": ""},
        {"negative_penalty": 0.25},
    ],
)
def test_configuration_typos_or_implicit_methods_are_blocked(overrides):
    with pytest.raises(ValueError):
        adapter().validate({"config": config(**overrides)})


def test_every_used_parameter_must_be_explicit():
    for name in config():
        missing = config()
        del missing[name]
        with pytest.raises(ValueError):
            adapter().validate({"config": missing})


@pytest.fixture
def candidate_workflow(data, tmp_path):
    source = tmp_path / "cells.h5ad"
    data.write_h5ad(source)
    markers = tmp_path / "markers.json"
    markers.write_text(json.dumps(resource()), encoding="utf-8")
    spec = {
        "schema_version": "research-v0.2",
        "catalog_version": "rq-v2-draft",
        "research": {
            "entry": "R01",
            "question": "Which marker candidates require identity review?",
            "intended_use": "exploratory",
            "alternatives": ["Shared markers"],
            "unanswered": ["Reviewed cell identities"],
            "requires_malignancy": False,
        },
        "inputs": {
            name: {
                "path": str(path),
                "kind": kind,
                "provenance": {"source": "synthetic fixture", "evidence_role": "engineering"},
            }
            for name, path, kind in [("cells", source, "h5ad"), ("markers", markers, "json")]
        },
        "tasks": [
            {
                "id": "candidates",
                "adapter": "marker_candidates",
                "question_ids": ["Q01"],
                "inputs": {"data": {"input": "cells"}, "resource": {"input": "markers"}},
                "parameters": {"config": config()},
                "review": {
                    "status": "accepted_with_limits",
                    "evidence": "Synthetic marker comparison only",
                    "limitations": ["Candidates are not reviewed cell identities"],
                },
            }
        ],
    }
    return spec, tmp_path / "store", {path: path.read_bytes() for path in (source, markers)}


def test_candidate_table_cannot_bind_to_annotations_port(candidate_workflow):
    spec, store, original_sources = candidate_workflow
    assert plan_research(spec, store)["eligible"]
    consumer = deepcopy(spec["tasks"][0])
    consumer["id"] = "overlay"
    consumer["inputs"]["annotations"] = {"task": "candidates", "output": "table"}
    consumer["parameters"]["annotation_columns"] = ["marker_label"]
    spec["tasks"].append(consumer)

    plan = plan_research(spec, store)

    assert not plan["eligible"]
    failures = [check for check in plan["checks"] if check["status"] != "PASS"]
    assert failures == [
        {
            "domain": "implementation",
            "subject": "graph",
            "status": "BLOCKED",
            "detail": "Input kind mismatch: overlay.annotations needs cell_annotations, got table",
        }
    ]
    assert not store.exists()
    assert all(path.read_bytes() == original for path, original in original_sources.items())


def test_candidate_table_cannot_replace_explicit_identity_review(candidate_workflow):
    spec, store, original_sources = candidate_workflow
    spec["tasks"].append(
        {
            "id": "identity",
            "adapter": "identity_review",
            "question_ids": ["Q01"],
            "inputs": {
                "data": {"input": "cells"},
                "review": {"task": "candidates", "output": "table"},
            },
            "parameters": {"sample_key": None, "cluster_key": "cluster", "key_added": "identity"},
            "review": deepcopy(spec["tasks"][0]["review"]),
        }
    )
    assert plan_research(spec, store)["eligible"]

    with pytest.raises(ValueError, match="Review status and evidence_note must be explicit"):
        run_research(spec, store)

    (run_file,) = (store / "runs").glob("*/run.json")
    record = read_research_run(store, run_file.parent.name)
    assert record["execution_status"] == "FAILED"
    assert record["tasks"]["candidates"]["status"] == "COMPLETED"
    assert record["tasks"]["identity"]["status"] == "FAILED"
    assert set(record["nodes"]) == {"candidates"}
    assert "outputs" not in record["tasks"]["identity"]
    assert all(
        output["kind"] != "cell_annotations"
        for task in record["tasks"].values()
        for output in task.get("outputs", {}).values()
    )
    assert not list(store.rglob("annotations.json"))
    assert not list(store.rglob("*.h5ad"))
    assert all(path.read_bytes() == original for path, original in original_sources.items())
