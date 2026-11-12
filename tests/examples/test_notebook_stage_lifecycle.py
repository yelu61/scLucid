"""Exercise canonical notebook recovery cells and handoff contracts.

Small deterministic representations below test lifecycle integrity, not biological
validity or performance of PCA/integration. The smoke runner covers computation.
"""

from __future__ import annotations

import ast
import hashlib
import json
import os
import uuid
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scanpy as sc
from scipy import sparse

import scLucid as scl

NOTEBOOKS = Path(__file__).resolve().parents[2] / "examples" / "03_notebooks"


def _cell(name, tag):
    notebook = json.loads((NOTEBOOKS / name).read_text())
    cells = [c for c in notebook["cells"] if tag in c.get("metadata", {}).get("tags", [])]
    assert len(cells) == 1, (name, tag)
    return "".join(cells[0]["source"])


def _run(source, namespace, overrides=None):
    """Inject test choices at real assignment boundaries; retain actual API calls."""
    overrides = overrides or {}
    tree = ast.parse(source)
    body = []
    for statement in tree.body:
        body.append(statement)
        if isinstance(statement, ast.Assign):
            for target in statement.targets:
                if isinstance(target, ast.Name) and target.id in overrides:
                    body.extend(ast.parse(f"{target.id} = {overrides[target.id]}").body)
    tree.body = body
    exec(compile(ast.fix_missing_locations(tree), "<canonical-notebook-cell>", "exec"), namespace)


def _namespace(tmp_path, monkeypatch):
    monkeypatch.setenv("SCLUCID_PROJECT_ROOT", str(tmp_path))
    ns = dict(
        Path=Path,
        os=os,
        json=json,
        hashlib=hashlib,
        uuid=uuid,
        np=np,
        pd=pd,
        sc=sc,
        ad=ad,
        scl=scl,
        display=lambda *args, **kwargs: None,
    )
    rows = [
        dict(
            sample_id=f"s{i}",
            experimental_unit=f"u{i}",
            condition=f"c{i}",
            batch="b",
            capture_id=f"cap{i}",
            matrix_path=f"s{i}.h5ad",
        )
        for i in range(2)
    ]
    pd.DataFrame(rows).to_csv(tmp_path / "sample_manifest.csv", index=False)
    _run(_cell("Step1-Data_preprosessing.ipynb", "sclucid:setup"), ns)
    _run(
        _cell("Step1-Data_preprosessing.ipynb", "sclucid:parameters"), ns, {"RUN_DOUBLET": "False"}
    )
    return ns


def _source(ns):
    matrix = np.array(
        [[1, 0, 0, 0], [1, 1, 0, 0], [1, 1, 1, 1], [2, 0, 0, 0], [1, 2, 0, 0], [1, 1, 2, 1]]
    )
    obj = ad.AnnData(sparse.csr_matrix(matrix))
    obj.obs_names = [f"c{i}" for i in range(6)]
    obj.var_names = [f"G{i}" for i in range(4)]
    obj.layers["counts"] = obj.X.copy()
    for column in ["sample_id", "experimental_unit", "condition", "batch", "capture_id"]:
        obj.obs[column] = np.repeat(ns["manifest"][column].to_numpy(), 3)
    obj.obs["n_genes_by_counts"] = (matrix > 0).sum(axis=1)
    obj.obs["total_counts"] = matrix.sum(axis=1)
    obj.obs["pct_counts_mt"] = 0.0
    obj.uns["notebook_project"] = {
        "manifest_sha256": ns["manifest_sha256"],
        "species": "human",
        "qc_input_config": {
            "species": "human",
            "counts_layer": "counts",
            "mt_pattern": "^MT-",
            "doublets_run": False,
            "doublet_method": "scrublet",
            "expected_doublet_rate": 0.06,
            "seed": 42,
        },
    }
    scl.utils.write_h5ad_safe(obj, ns["DATA_DIR"] / "Step1-qc_input.h5ad")
    return obj


def _review_qc(ns, min_genes):
    _run(
        _cell("Step1-Data_preprosessing.ipynb", "sclucid:qc-mark"),
        ns,
        {"qc_thresholds": f"scl.qc.QCThresholds(min_genes={min_genes}, max_genes=None, pc_mt=20)"},
    )
    _run(_cell("Step1-Data_preprosessing.ipynb", "sclucid:qc-filter"), ns)
    _run(
        _cell("Step1-Data_preprosessing.ipynb", "sclucid:qc-review"),
        ns,
        {
            "REVIEWED_HASH": "review_candidate['review_hash']",
            "REVIEWER": "'test'",
            "REVIEW_REASON": "'Synthetic regression; doublets intentionally skipped.'",
        },
    )
    return ns["cleaned"]


def _preprocessed(cleaned):
    obj = cleaned.copy()
    obj.layers["normalized_full"] = obj.layers["counts"].astype(float).copy()
    obj.layers["normalized_full"].data = np.log1p(obj.layers["normalized_full"].data)
    obj.X = obj.layers["normalized_full"].copy()
    obj.var["discovery_feature"] = True
    obj.obsm["X_pca"] = np.arange(obj.n_obs * 2, dtype=float).reshape(-1, 2)
    obj.obsm["X_umap"] = obj.obsm["X_pca"].copy()
    obj.obsp["connectivities"] = sparse.eye(obj.n_obs, format="csr")
    obj.obsp["distances"] = sparse.eye(obj.n_obs, format="csr")
    obj.uns["neighbors"] = {
        "params": {"use_rep": "X_pca", "n_neighbors": 2, "n_pcs": 2},
        "connectivities_key": "connectivities",
        "distances_key": "distances",
    }
    obj.uns["notebook_project"]["analysis_rep"] = "X_pca"
    scl.utils.record_preprocessed_handoff(obj, config={"analysis_rep": "X_pca", "n_pcs": 2})
    return obj


@pytest.fixture
def notebook_project(tmp_path, monkeypatch):
    # Plot/report generation is not the behavior under test; no analysis function is mocked.
    monkeypatch.setattr(scl.qc, "generate_qc_report", lambda *args, **kwargs: None)
    ns = _namespace(tmp_path, monkeypatch)
    source = _source(ns)
    yield ns, source
    import matplotlib.pyplot as plt

    plt.close("all")


def test_qc_relaxation_recovers_cells_after_preprocessing_and_new_kernel(
    notebook_project, monkeypatch
):
    ns, source = notebook_project
    strict = _review_qc(ns, 3)
    assert strict.n_obs == 2
    ns["adata"] = _preprocessed(strict)  # Simulate having finished preprocessing in this kernel.
    relaxed = _review_qc(ns, 1)
    assert relaxed.obs_names.equals(source.obs_names)
    np.testing.assert_array_equal(
        relaxed.layers["counts"].toarray(), source.layers["counts"].toarray()
    )
    # Recovery imports/setup/parameters, then preproc-load; no old Python objects are reused.
    fresh = _namespace(ns["PROJECT_ROOT"], monkeypatch)
    _run(_cell("Step1-Data_preprosessing.ipynb", "sclucid:preprocess-load"), fresh)
    assert fresh["adata"].obs_names.equals(source.obs_names)
    assert fresh["adata"].uns["qc_review"]["review_hash"] == relaxed.uns["qc_review"]["review_hash"]


def test_qc_change_blocks_old_preprocessing_without_overwriting_it(notebook_project):
    ns, _ = notebook_project
    strict = _review_qc(ns, 3)
    pre = _preprocessed(strict)
    path = ns["DATA_DIR"] / "Step1-sce_preprocessed.h5ad"
    scl.utils.write_h5ad_safe(pre, path)
    previous_bytes = path.read_bytes()
    _review_qc(ns, 1)
    with pytest.raises(ValueError, match="QC decision changed"):
        scl.utils.require_notebook_handoff(
            pre, data_dir=ns["DATA_DIR"], manifest_sha256=ns["manifest_sha256"]
        )
    assert path.read_bytes() == previous_bytes


def test_input_change_blocks_current_cleaned_load(notebook_project):
    ns, source = notebook_project
    _review_qc(ns, 1)
    source.layers["counts"].data[0] += 1
    scl.utils.write_h5ad_safe(source, ns["DATA_DIR"] / "Step1-qc_input.h5ad")
    with pytest.raises(ValueError, match="QC input changed"):
        _run(_cell("Step1-Data_preprosessing.ipynb", "sclucid:preprocess-load"), ns)


def test_preprocessed_roundtrip_and_representation_or_parameter_change(notebook_project):
    ns, _ = notebook_project
    pre = _preprocessed(_review_qc(ns, 1))
    path = ns["DATA_DIR"] / "Step1-sce_preprocessed.h5ad"
    scl.utils.write_h5ad_safe(pre, path)
    restored = ad.read_h5ad(path)
    scl.utils.require_notebook_handoff(
        restored, data_dir=ns["DATA_DIR"], manifest_sha256=ns["manifest_sha256"]
    )
    original_id = restored.uns["notebook_project"]["preprocess_run_id"]
    scl.utils.record_preprocessed_handoff(restored, config={"analysis_rep": "X_pca", "n_pcs": 2})
    assert restored.uns["notebook_project"]["preprocess_run_id"] == original_id
    with pytest.raises(scl.utils.ValidationError, match="parameters changed"):
        scl.utils.validate_preprocessed_handoff(
            restored,
            analysis_rep="X_pca",
            require_review=True,
            expected_config={"analysis_rep": "X_pca", "n_pcs": 3},
        )
    restored.obsm["X_pca"][0, 0] += 1
    with pytest.raises(scl.utils.ValidationError, match="stale"):
        scl.utils.validate_preprocessed_handoff(restored, analysis_rep="X_pca", require_review=True)


def test_changed_preprocessing_blocks_existing_annotation(notebook_project):
    ns, _ = notebook_project
    pre = _preprocessed(_review_qc(ns, 1))
    annotated = pre.copy()
    annotated.obs["cell_type"] = "type_A"
    signature = hashlib.sha256(
        pd.util.hash_pandas_object(
            annotated.obs[["cell_type"]].astype(str).sort_index(), index=True
        )
        .to_numpy()
        .tobytes()
    ).hexdigest()
    annotated.uns["annotation_review"] = {
        "reviewed": True,
        "signature_columns": ["cell_type"],
        "signature": signature,
    }
    scl.utils.write_h5ad_safe(annotated, ns["DATA_DIR"] / "Step2-sce_annotated.h5ad")
    pre.obsm["X_pca"][0, 0] += 1
    scl.utils.record_preprocessed_handoff(pre, config={"analysis_rep": "X_pca", "n_pcs": 2})
    scl.utils.write_h5ad_safe(pre, ns["DATA_DIR"] / "Step1-sce_preprocessed.h5ad")
    with pytest.raises(ValueError, match="Step2 is stale"):
        _run(_cell("Step3-Composition_Pseudobulk_DE.ipynb", "sclucid:downstream-load"), ns)


@pytest.mark.parametrize("field", ["condition", "experimental_unit", "capture_id"])
def test_declared_metadata_change_invalidates_qc(notebook_project, field):
    ns, _ = notebook_project
    cleaned = _review_qc(ns, 1)
    cleaned.obs[field] = cleaned.obs[field].astype(str)
    cleaned.obs.loc[cleaned.obs_names[0], field] = "changed"
    with pytest.raises(ValueError, match="changed after review"):
        scl.utils.require_qc_review(cleaned)


@pytest.mark.parametrize("target", ["normalized", "graph", "graph_params"])
def test_changed_expression_or_graph_invalidates_preprocessing(notebook_project, target):
    ns, _ = notebook_project
    pre = _preprocessed(_review_qc(ns, 1))
    if target == "normalized":
        pre.layers["normalized_full"].data[0] += 1
    elif target == "graph":
        pre.obsp["connectivities"].data[0] += 1
    else:
        pre.uns["neighbors"]["params"]["n_neighbors"] = 3
    report = scl.utils.validate_preprocessed_handoff(
        pre, analysis_rep="X_pca", require_review=True, raise_on_error=False
    )
    assert not report["valid"]
    assert any("stale" in error for error in report["errors"])


def test_missing_bound_feature_state_returns_validation_report(notebook_project):
    ns, _ = notebook_project
    pre = _preprocessed(_review_qc(ns, 1))
    del pre.var["discovery_feature"]
    report = scl.utils.validate_preprocessed_handoff(
        pre, analysis_rep="X_pca", require_review=True, raise_on_error=False
    )
    assert not report["valid"]
    assert any("cannot be verified" in error for error in report["errors"])


def test_canonical_input_cell_reads_manifest_with_current_public_api(notebook_project):
    ns, source = notebook_project
    for sample_id in ns["manifest"]["sample_id"]:
        subset = source[source.obs["sample_id"].eq(sample_id)].copy()
        subset.write_h5ad(ns["PROJECT_ROOT"] / f"{sample_id}.h5ad")
    _run(_cell("Step1-Data_preprosessing.ipynb", "sclucid:input"), ns)
    loaded = ns["qc_input"]
    assert loaded.shape == source.shape
    np.testing.assert_array_equal(
        loaded.layers["counts"].toarray(), source.layers["counts"].toarray()
    )
    assert loaded.obs["sample_id"].tolist() == source.obs["sample_id"].tolist()


def test_renormalizing_invalidates_existing_discovery_state(notebook_project):
    ns, _ = notebook_project
    ns["adata"] = _preprocessed(_review_qc(ns, 1))
    _run(_cell("Step1-Data_preprosessing.ipynb", "sclucid:normalize"), ns)
    obj = ns["adata"]
    assert "discovery_feature" not in obj.var
    assert "X_pca" not in obj.obsm
    assert "neighbors" not in obj.uns
    assert "preprocess_review" not in obj.uns
    with pytest.raises(scl.utils.ValidationError, match="run the final graph"):
        scl.utils.record_preprocessed_handoff(obj, config={"analysis_rep": "X_pca", "n_pcs": 2})


def _step2_evidence(ns, overrides=None):
    name = 'Step2-Celltype_annotation.ipynb'
    ns.setdefault('RESOLUTION', 0.6)
    ns.update(hashlib=hashlib, json=json)
    _run(_cell(name, 'sclucid:annotation-parameters'), ns, overrides)
    _run(_cell(name, 'sclucid:annotation-evidence-state'), ns)
    _run(_cell(name, 'sclucid:celltypist-evidence'), ns)
    _run(_cell(name, 'sclucid:marker-evidence'), ns)


def test_reclustering_cannot_reapprove_old_annotation_mapping(notebook_project, monkeypatch):
    ns, _ = notebook_project
    ns["adata"] = _preprocessed(_review_qc(ns, 1))
    ns["adata"].obs["cluster"] = ["0", "0", "0", "1", "1", "1"]
    monkeypatch.setattr(sc.pl, "umap", lambda *args, **kwargs: None)
    _step2_evidence(ns)
    _run(
        _cell("Step2-Celltype_annotation.ipynb", "sclucid:annotation-review"),
        ns,
        {
            "MANUAL_CELLTYPE_MAP": "{'0': 'type_A', '1': 'type_B'}",
            "MANUAL_LINEAGE_MAP": "{'0': 'lineage_A', '1': 'lineage_A'}",
        },
    )
    assert ns["adata"].uns["annotation_mapping_signature"]
    ns["adata"].obs["cluster"] = ns["adata"].obs["cluster"].astype(str)
    ns["adata"].obs.loc[ns["adata"].obs_names[0], "cluster"] = "1"
    with pytest.raises(ValueError, match="Annotation evidence is missing/stale"):
        _run(
            _cell("Step2-Celltype_annotation.ipynb", "sclucid:annotation-save"),
            ns,
            {"ANNOTATION_REVIEWED": "True", "ANNOTATION_REVIEW_NOTE": "'Previous review'"},
        )


def _annotation_signature(obj):
    columns = ['cell_type']
    signature = hashlib.sha256(
        pd.util.hash_pandas_object(obj.obs[columns].astype(str).sort_index(), index=True)
        .to_numpy().tobytes()
    ).hexdigest()
    obj.uns['annotation_review'] = {
        'reviewed': True, 'signature_columns': columns, 'signature': signature,
    }
    return signature


def _downstream_project(ns):
    import matplotlib.pyplot as plt

    ns['plt'] = plt
    pre = _preprocessed(_review_qc(ns, 1))
    scl.utils.write_h5ad_safe(pre, ns['DATA_DIR'] / 'Step1-sce_preprocessed.h5ad')
    annotated = pre.copy()
    annotated.obs['cell_type'] = pd.Categorical(['type_A'] * annotated.n_obs)
    _annotation_signature(annotated)
    scl.utils.write_h5ad_safe(annotated, ns['DATA_DIR'] / 'Step2-sce_annotated.h5ad')
    return annotated


def test_current_annotation_check_rejects_new_reviewed_step2(notebook_project):
    ns, _ = notebook_project
    previous = _downstream_project(ns)
    current = previous.copy()
    current.obs['cell_type'] = pd.Categorical(['type_B'] * current.n_obs)
    _annotation_signature(current)
    scl.utils.write_h5ad_safe(current, ns['DATA_DIR'] / 'Step2-sce_annotated.h5ad')
    # Step2 can still create a new valid annotation; only downstream exports
    # require that their source is the currently saved Step2 checkpoint.
    scl.utils.require_notebook_handoff(
        previous, data_dir=ns['DATA_DIR'], manifest_sha256=ns['manifest_sha256'],
        require_annotation=True,
    )
    with pytest.raises(ValueError, match='Step2 annotation changed'):
        scl.utils.require_notebook_handoff(
            previous, data_dir=ns['DATA_DIR'], manifest_sha256=ns['manifest_sha256'],
            require_annotation=True, require_current_annotation=True,
        )


def _run_step3_description(ns):
    name = 'Step3-Composition_Pseudobulk_DE.ipynb'
    for tag in ('analysis-description', 'analysis-composition', 'analysis-de',
                'analysis-report', 'analysis-enrichment'):
        _run(_cell(name, 'sclucid:' + tag), ns)


def test_step3_save_binds_executed_parameters_and_preserves_previous_run(notebook_project):
    ns, _ = notebook_project
    _downstream_project(ns)
    name = 'Step3-Composition_Pseudobulk_DE.ipynb'
    _run(_cell(name, 'sclucid:downstream-load'), ns)
    _run(_cell(name, 'sclucid:analysis-parameters'), ns)
    _run_step3_description(ns)
    _run(_cell(name, 'sclucid:analysis-save'), ns)
    previous_dir = ns['RESULTS_DIR']
    saved = (previous_dir / 'analysis_design.json').read_bytes()
    ns['MIN_CELLS'] += 1
    with pytest.raises(ValueError, match='Analysis parameters changed'):
        _run(_cell(name, 'sclucid:analysis-save'), ns)
    assert (previous_dir / 'analysis_design.json').read_bytes() == saved
    _run(_cell(name, 'sclucid:analysis-parameters'), ns)
    assert ns['RESULTS_DIR'] != previous_dir
    with pytest.raises(ValueError, match='description is missing/stale'):
        _run(_cell(name, 'sclucid:analysis-save'), ns)
    _run_step3_description(ns)
    _run(_cell(name, 'sclucid:analysis-save'), ns)
    assert (previous_dir / 'analysis_design.json').read_bytes() == saved


@pytest.mark.parametrize('notebook,save_tag,config_tags', [
    ('Step3-Composition_Pseudobulk_DE.ipynb', 'analysis-save', ['analysis-parameters']),
    ('Step4-Optional_Advanced_Analyses.ipynb', 'scoring-save',
     ['scoring-parameters', 'scoring-coverage', 'scoring-tests']),
])
def test_downstream_save_rejects_changed_disk_annotation(
    notebook_project, notebook, save_tag, config_tags,
):
    ns, _ = notebook_project
    annotated = _downstream_project(ns)
    _run(_cell(notebook, 'sclucid:downstream-load'), ns)
    for tag in config_tags:
        _run(_cell(notebook, 'sclucid:' + tag), ns)
    changed = annotated.copy()
    changed.obs['cell_type'] = pd.Categorical(['type_B'] * changed.n_obs)
    _annotation_signature(changed)
    scl.utils.write_h5ad_safe(changed, ns['DATA_DIR'] / 'Step2-sce_annotated.h5ad')
    with pytest.raises(ValueError, match='Step2 annotation changed'):
        _run(_cell(notebook, 'sclucid:' + save_tag), ns)


def test_step4_save_rejects_stale_coverage_or_comparison(notebook_project):
    ns, _ = notebook_project
    _downstream_project(ns)
    name = 'Step4-Optional_Advanced_Analyses.ipynb'
    _run(_cell(name, 'sclucid:downstream-load'), ns)
    for tag in ('scoring-parameters', 'scoring-coverage', 'scoring-tests'):
        _run(_cell(name, 'sclucid:' + tag), ns)
    ns['selected_genes'] = []
    _run(_cell(name, 'sclucid:scoring-save'), ns)
    saved = (ns['RESULTS_DIR'] / 'scoring_design.json').read_bytes()
    ns['MIN_CELLS'] += 1
    with pytest.raises(ValueError, match='Coverage parameters changed'):
        _run(_cell(name, 'sclucid:scoring-save'), ns)
    _run(_cell(name, 'sclucid:scoring-coverage'), ns)
    with pytest.raises(ValueError, match='Score test settings changed'):
        _run(_cell(name, 'sclucid:scoring-save'), ns)
    _run(_cell(name, 'sclucid:scoring-tests'), ns)
    _run(_cell(name, 'sclucid:scoring-save'), ns)
    assert (ns['RESULTS_DIR'] / 'scoring_design.json').read_bytes() != saved
    ns['MODULES'] = {'changed': ['G0', 'G1']}
    with pytest.raises(ValueError, match='Scoring parameters changed'):
        _run(_cell(name, 'sclucid:scoring-save'), ns)


def test_doublet_diagnostics_can_be_reviewed_without_automatic_removal(notebook_project):
    ns, source = notebook_project
    ns['RUN_DOUBLET'] = True
    ns['REMOVE_PREDICTED_DOUBLETS'] = False
    source.uns['notebook_project']['qc_input_config']['doublets_run'] = True
    source.obs['predicted_doublet'] = [True, False, False, False, False, True]
    scl.utils.write_h5ad_safe(source, ns['DATA_DIR'] / 'Step1-qc_input.h5ad')
    retained = _review_qc(ns, 1)
    assert retained.n_obs == source.n_obs
    assert retained.obs['predicted_doublet'].sum() == 2
    diagnostic_hash = retained.uns['qc_review']['review_hash']
    assert not retained.uns['qc_review']['doublets_removed']
    ns['REMOVE_PREDICTED_DOUBLETS'] = True
    filtered = _review_qc(ns, 1)
    assert filtered.n_obs == source.n_obs - 2
    assert not filtered.obs['predicted_doublet'].any()
    assert filtered.uns['qc_review']['doublets_removed']
    assert filtered.uns['qc_review']['review_hash'] != diagnostic_hash


def test_changing_doublet_removal_switch_cannot_reapprove_old_candidate(notebook_project):
    ns, source = notebook_project
    ns['RUN_DOUBLET'] = True
    ns['REMOVE_PREDICTED_DOUBLETS'] = False
    source.uns['notebook_project']['qc_input_config']['doublets_run'] = True
    source.obs['predicted_doublet'] = [True, False, False, False, False, True]
    scl.utils.write_h5ad_safe(source, ns['DATA_DIR'] / 'Step1-qc_input.h5ad')
    retained = _review_qc(ns, 1)
    before = (ns['DATA_DIR'] / 'Step1-sce_cleaned.h5ad').read_bytes()
    ns['REMOVE_PREDICTED_DOUBLETS'] = True
    with pytest.raises(ValueError, match='Doublet removal policy changed'):
        _run(_cell('Step1-Data_preprosessing.ipynb', 'sclucid:qc-review'), ns)
    assert (ns['DATA_DIR'] / 'Step1-sce_cleaned.h5ad').read_bytes() == before
    assert retained.n_obs == source.n_obs


def test_step2_optional_marker_evidence_exports_without_applying_labels(tmp_path):
    marker_path = tmp_path / "markers.toml"
    marker_path.write_text(
        '[[identity]]\nname="T"\nmarkers=["T1","T2"]\n'
        '[[identity]]\nname="B"\nmarkers=["B1","B2"]\n'
    )
    matrix = sparse.csr_matrix([[3., 3., 0., 0.], [2., 2., 0., 0.], [0., 0., 3., 3.], [0., 0., 2., 2.]])
    obj = ad.AnnData(matrix, var=pd.DataFrame(index=["T1", "T2", "B1", "B2"]))
    obj.obs["cluster"] = ["0", "0", "1", "1"]
    obj.obs["sample"] = ["a", "b", "a", "b"]
    obj.obs["manual_label"] = "pending"
    obj.layers["normalized_full"] = matrix.copy()
    obj.X = sparse.csr_matrix(-np.ones(obj.shape))
    obj.uns["notebook_project"] = {"species": "human"}
    original_obs = obj.obs.copy(deep=True)
    ns = dict(adata=obj, scl=scl, Path=Path, pd=pd, PROJECT_ROOT=tmp_path,
              RESULTS_DIR=tmp_path, CLUSTER_KEY="cluster", SAMPLE_KEY="sample",
              RUN_CELLTYPIST=False, display=lambda *args: None)
    _step2_evidence(ns, {"RUN_MARKER_EVIDENCE": "True", "ANNOTATION_MARKER_FILE": repr(str(marker_path))})
    assert ns["candidate_review"].final_label.tolist() == ["T", "B"]
    assert ns["candidate_review"].needs_review.all()
    pd.testing.assert_frame_equal(obj.obs, original_obs)
    for name in ["candidate_review", "marker_table", "candidates", "sample_markers"]:
        assert not pd.read_csv(tmp_path / f"annotation_{name}.csv").empty


def _reviewable_step2(ns, monkeypatch):
    pre = _preprocessed(_review_qc(ns, 1))
    scl.utils.write_h5ad_safe(pre, ns['DATA_DIR'] / 'Step1-sce_preprocessed.h5ad')
    _run(_cell('Step2-Celltype_annotation.ipynb', 'sclucid:setup'), ns)
    ns['adata'] = pre.copy()
    ns['adata'].obs['cluster'] = pd.Categorical(['0'] * 3 + ['1'] * 3)
    ns['RUN_MALIGNANCY'] = False
    monkeypatch.setattr(sc.pl, 'umap', lambda *args, **kwargs: None)
    marker = ns['PROJECT_ROOT'] / 'project_markers.toml'
    marker.write_text('[[identity]]\nname="A"\nmarkers=["G0"]\n'
                      '[[identity]]\nname="B"\nmarkers=["G3"]\n')
    _step2_evidence(ns, {'RUN_MARKER_EVIDENCE': 'True', 'ANNOTATION_MARKER_FILE': repr(str(marker))})
    return marker


def _map_and_save_step2(ns):
    name = 'Step2-Celltype_annotation.ipynb'
    _run(_cell(name, 'sclucid:annotation-review'), ns, {
        'MANUAL_CELLTYPE_MAP': "{'0': 'Reviewed_A', '1': 'Unknown'}",
        'MANUAL_LINEAGE_MAP': "{'0': 'Lymphoid', '1': 'Unknown'}",
    })
    _run(_cell(name, 'sclucid:annotation-save'), ns, {
        'ANNOTATION_REVIEWED': 'True',
        'ANNOTATION_REVIEW_NOTE': "'Synthetic test: reviewed candidates, retain uncertain cluster.'",
    })


def test_step2_evidence_manual_review_save_reload_and_downstream(notebook_project, monkeypatch):
    ns, _ = notebook_project
    _reviewable_step2(ns, monkeypatch)
    _map_and_save_step2(ns)
    restored = ad.read_h5ad(ns['DATA_DIR'] / 'Step2-sce_annotated.h5ad')
    assert restored.obs.cell_type.astype(str).tolist() == ['Reviewed_A'] * 3 + ['Unknown'] * 3
    evidence = restored.uns['sclucid']['analysis']['annotation']
    assert evidence['annotation_review_table'].needs_review.all()
    assert restored.uns['annotation_review']['evidence_signature']
    assert restored.uns['annotation_evidence_run']['marker']['config_json']
    decisions = pd.read_csv(ns['RESULTS_DIR'] / 'annotation_review_decisions.csv')
    assert decisions['review_note'].notna().all()
    assert {'candidate_label', 'candidate_decision', 'cell_type'} <= set(decisions)
    exported = json.loads((ns['RESULTS_DIR'] / 'annotation_evidence_config.json').read_text())
    assert 'hierarchical_marker_params' in exported['scorer_params']
    scl.utils.require_notebook_handoff(restored, data_dir=ns['DATA_DIR'],
        manifest_sha256=ns['manifest_sha256'], require_annotation=True, require_current_annotation=True)
    _run(_cell('Step3-Composition_Pseudobulk_DE.ipynb', 'sclucid:downstream-load'), ns)
    assert ns['adata'].obs.cell_type.astype(str).tolist() == restored.obs.cell_type.astype(str).tolist()
    # Candidate edits invalidate the saved evidence binding independently of final labels.
    restored.uns['sclucid']['analysis']['annotation']['annotation_review_table'].loc[0, 'final_label'] = 'edited'
    with pytest.raises(ValueError, match='evidence changed after review'):
        scl.utils.require_notebook_handoff(restored, data_dir=ns['DATA_DIR'],
            manifest_sha256=ns['manifest_sha256'], require_annotation=True)


@pytest.mark.parametrize('mutation', ['threshold', 'marker_file', 'disabled', 'expression'])
def test_step2_changed_evidence_blocks_save_preserves_checkpoint(notebook_project, monkeypatch, mutation):
    ns, _ = notebook_project
    marker = _reviewable_step2(ns, monkeypatch)
    _map_and_save_step2(ns)
    path = ns['DATA_DIR'] / 'Step2-sce_annotated.h5ad'
    before = path.read_bytes()
    if mutation == 'threshold':
        ns['REFERENCE_MIN_MAJORITY'] = 0.8
    elif mutation == 'marker_file':
        marker.write_text(marker.read_text() + '\n# revised panel\n')
    elif mutation == 'disabled':
        ns['RUN_MARKER_EVIDENCE'] = False
    else:
        ns['adata'].layers['normalized_full'].data[0] += 0.5
    with pytest.raises(ValueError, match='Annotation evidence is missing/stale'):
        _run(_cell('Step2-Celltype_annotation.ipynb', 'sclucid:annotation-save'), ns,
             {'ANNOTATION_REVIEWED': 'True', 'ANNOTATION_REVIEW_NOTE': "'Old review'"})
    assert path.read_bytes() == before
    assert 'annotation_review' not in ns['adata'].uns
    with pytest.raises(ValueError):
        _run(_cell('Step2-Celltype_annotation.ipynb', 'sclucid:annotation-export'), ns)


def test_step2_disabled_and_failed_marker_reruns_clear_old_evidence(notebook_project, monkeypatch):
    ns, _ = notebook_project
    _reviewable_step2(ns, monkeypatch)
    name = 'Step2-Celltype_annotation.ipynb'
    ns['MARKER_OPTIONS']['min_auc'] = 2
    with pytest.raises(ValueError, match='min_auc'):
        _run(_cell(name, 'sclucid:marker-evidence'), ns)
    assert 'marker' not in ns['adata'].uns['annotation_evidence_run']
    assert not (ns['RESULTS_DIR'] / 'annotation_candidate_review.csv').exists()
    ns['MARKER_OPTIONS']['min_auc'] = 0.5
    ns['RUN_MARKER_EVIDENCE'] = False
    _run(_cell(name, 'sclucid:marker-evidence'), ns)
    assert not ns['adata'].uns['sclucid']['analysis']['annotation']
    _map_and_save_step2(ns)


def test_step2_celltypist_output_binding_and_switch_off(notebook_project, monkeypatch):
    ns, _ = notebook_project
    _reviewable_step2(ns, monkeypatch)
    model = ns['PROJECT_ROOT'] / 'model.pkl'
    model.write_bytes(b'synthetic-model-test')

    def fake_celltypist(obj, **kwargs):
        obj.obs['celltypist_predicted_labels'] = 'Reference_T'
        obj.obs['celltypist_conf_score'] = 0.8
        return obj

    monkeypatch.setattr(scl.al, 'run_celltypist', fake_celltypist)
    _step2_evidence(ns, {'RUN_CELLTYPIST': 'True', 'CELLTYPIST_MODEL': repr(str(model))})
    ns['adata'].obs.loc[ns['adata'].obs_names[0], 'celltypist_conf_score'] = 0.1
    with pytest.raises(ValueError, match='celltypist'):
        ns['_require_annotation_evidence']()
    ns['RUN_CELLTYPIST'] = False
    _run(_cell('Step2-Celltype_annotation.ipynb', 'sclucid:celltypist-evidence'), ns)
    assert not any(c.startswith('celltypist_') for c in ns['adata'].obs)
    assert not (ns['RESULTS_DIR'] / 'celltypist_predictions.csv').exists()
    _run(_cell('Step2-Celltype_annotation.ipynb', 'sclucid:marker-evidence'), ns)
    _map_and_save_step2(ns)


@pytest.mark.parametrize('mutation', ['custom_expression', 'gene_evidence', 'scorer_params'])
def test_step2_shared_binding_rejects_changed_source_evidence(notebook_project, monkeypatch, mutation):
    ns, _ = notebook_project
    _reviewable_step2(ns, monkeypatch)
    if mutation == 'custom_expression':
        ns['adata'].layers['custom_log'] = ns['adata'].layers['normalized_full'].copy()
        ns['ANNOTATION_LAYER'] = 'custom_log'
        for tag in ('celltypist-evidence', 'marker-evidence'):
            _run(_cell('Step2-Celltype_annotation.ipynb', 'sclucid:' + tag), ns)
    _map_and_save_step2(ns)
    restored = ad.read_h5ad(ns['DATA_DIR'] / 'Step2-sce_annotated.h5ad')
    evidence = restored.uns['sclucid']['analysis']['annotation']
    if mutation == 'custom_expression':
        restored.layers['custom_log'].data[0] += 1
    elif mutation == 'gene_evidence':
        evidence['hierarchical_marker_marker_table'].loc[0, 'auroc'] = 0.123
    else:
        evidence['hierarchical_marker_params']['options']['min_auc'] = 0.9
    with pytest.raises(ValueError, match='evidence changed after review'):
        scl.utils.require_notebook_handoff(restored, data_dir=ns['DATA_DIR'],
            manifest_sha256=ns['manifest_sha256'], require_annotation=True)
    ns['adata'] = restored
    with pytest.raises(ValueError, match='Annotation evidence is missing/stale'):
        ns['_require_annotation_evidence']()
