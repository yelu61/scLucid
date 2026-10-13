"""Moncada real-data execution/handoff acceptance, using canonical notebook cells.

Author-filtered inDrop counts and reference labels are not QC/annotation truth.
First run stops at annotation evidence; --annotation-review resumes from the saved
preprocessing checkpoint with an explicit technical review JSON. No inference.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import os
import shutil
import sys
import uuid
from collections import Counter
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def write_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2,
        default=lambda item: item.tolist() if hasattr(item, 'tolist') else str(item)) + '\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, default=REPO / 'data/moncada2020.pdac.h5ad')
    parser.add_argument('--output-dir', type=Path, default=REPO / 'validation_outputs/initial_preview_20261005/step2')
    parser.add_argument('--annotation-review', type=Path)
    args = parser.parse_args()
    root = args.output_dir.resolve()
    root.mkdir(parents=True, exist_ok=True)
    if (root / 'acceptance.json').exists():
        raise FileExistsError('Completed acceptance exists; choose a new output directory.')
    import matplotlib
    matplotlib.use('Agg')
    from importlib.metadata import version

    import anndata as ad
    import matplotlib.pyplot as plt
    import numpy as np
    import pandas as pd

    import scLucid as scl

    runner_path = REPO / 'scripts/smoke_standard_notebooks.py'
    spec = importlib.util.spec_from_file_location('notebook_cell_compiler', runner_path)
    runner = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(runner)
    notebooks = runner.standard_notebooks()
    docs = {p.name: json.loads(p.read_text()) for p in notebooks}
    source = ad.read_h5ad(args.input)
    scl.utils.assert_raw_counts(source.layers['counts'])
    assert source.shape == (3659, 19736)
    assert source.obs_names.is_unique and source.var_names.is_unique
    assert (source.layers['counts'] != source.X).nnz == 0
    assert source.obs['condition'].astype(str).unique().tolist() == ['tumor']
    assert source.obs.groupby('sample', observed=True)['patient'].nunique().eq(1).all()
    assert source.obs['patient'].nunique() == 2
    progress_path = root / 'progress.json'
    if args.annotation_review:
        report = json.loads(progress_path.read_text())
        project = Path(report['project'])
        if report['input_sha256'] != sha(args.input):
            raise ValueError('Source counts file changed since the foundation run.')
        if report['notebook_sources'][str(notebooks[0])] != sha(notebooks[0]):
            raise ValueError('Step1 changed since preprocessing; use a fresh acceptance directory.')
        review = json.loads(args.annotation_review.read_text())
        if not review.get('reviewed') or not review.get('note', '').strip():
            raise ValueError('Explicit technical annotation review and note are required.')
    else:
        if progress_path.exists():
            raise FileExistsError('Pending run exists; resume it with --annotation-review.')
        project = root / ('project-' + uuid.uuid4().hex[:8])
        inputs = project / 'inputs'
        inputs.mkdir(parents=True)
        rows = []
        for sample, frame in source.obs.groupby('sample', observed=True):
            obj = source[frame.index].copy()
            obj.obs = obj.obs.rename(columns={'cell_type': 'reference_cell_type', 'cell_subtype': 'reference_cell_subtype'})
            obj.obs['source_cell_id'] = obj.obs_names.astype(str)
            path = inputs / f'{sample}.h5ad'
            obj.write_h5ad(path)
            rows.append({'sample_id': str(sample), 'experimental_unit': str(frame.patient.iloc[0]),
                         'condition': str(frame.condition.iloc[0]), 'batch': 'unreported',
                         'capture_id': str(sample), 'matrix_path': str(path)})
        pd.DataFrame(rows).to_csv(project / 'sample_manifest.csv', index=False)
        report = {'status': 'RUNNING', 'scope': 'real author-filtered data execution and handoff only',
                  'project': str(project), 'input': str(args.input.resolve()), 'input_sha256': sha(args.input),
                  'shape': list(source.shape), 'source_metadata': source.uns['sclucid']['dataset'],
                  'notebook_sources': {str(p): sha(p) for p in notebooks}, 'cells': [],
                  'limitations': ['Author-filtered inDrop matrix; original raw droplets unavailable.',
                    'Official matrix identity NOT_VERIFIED: source endpoints returned HTTP 403.',
                    'No MT- features; mitochondrial percentage is unmeasured, not biological zero.',
                    'Batch unreported; capture_id is a source-sample diagnostic partition only.',
                    'Scrublet rate 0.06 is an explicit diagnostic assumption; no flagged cells removed.',
                    'Author cell labels are public references, not independent truth.',
                    'Two patients, one tumor condition: no treatment or group inference.',
                    'No QC accuracy, annotation accuracy, integration benefit or CORE claim.']}
        write_json(progress_path, report)
        review = None
    os.environ['SCLUCID_PROJECT_ROOT'] = str(project)
    os.environ['SCLUCID_RUNTIME_DIR'] = str(project / 'runtime')
    pictures = root / 'figures'
    pictures.mkdir(exist_ok=True)
    consumed_by_book = {}

    def run_book(name, fixtures, *, start=0, end=None):
        consumed = Counter()
        ns = {'_smoke_fixture': lambda key, scope: fixtures[key](scope) if callable(fixtures[key]) else fixtures[key]}
        for index, cell in enumerate(docs[name]['cells']):
            if cell['cell_type'] != 'code' or index < start or (end is not None and index > end):
                continue
            print('RUN', name, index, flush=True)
            record = {'notebook': name, 'cell': index, 'status': 'RUNNING'}
            report['cells'].append(record)
            code, used = runner.compile_fixture_cell(''.join(cell['source']), f'{name}:cell{index}', set(fixtures))
            consumed.update(used)
            exec(code, ns)
            ns['display'] = lambda *items, **kwargs: [print(str(item)[:2000]) for item in items]
            record.update(status='PASS', fixture_names=sorted(used))
            for number in plt.get_fignums():
                plt.figure(number).savefig(pictures / f'{name[:5]}-{index:02d}-{number:02d}.png', dpi=100, bbox_inches='tight')
            plt.close('all')
            write_json(progress_path, report)
        consumed_by_book[name] = consumed
        return ns

    qc_reason = ('Codex technical acceptance / public-reference review: source is author-filtered inDrop; '
                 'MT features absent, so pc_mt disabled. Retain author cells with min_genes=0. '
                 'The 200-gene sensitivity disproportionately removes RBC/Acinar references. '
                 'Scrublet is diagnostic only, not evidence that flagged cells are valid or invalid. '
                 'This review approves execution and provenance, not scientific QC accuracy.')
    first_fixtures = {'RUN_DOUBLET': True, 'REMOVE_PREDICTED_DOUBLETS': False,
        'RUN_INTEGRATION': False,
        'qc_thresholds': lambda ns: scl.qc.QCThresholds(min_genes=0, max_genes=None, pc_mt=None, pc_hb=None),
        'REVIEWED_HASH': lambda ns: ns['review_candidate']['review_hash'],
        'REVIEWER': 'Codex technical acceptance', 'REVIEW_REASON': qc_reason}
    if review is None:
        first = run_book(notebooks[0].name, first_fixtures)
        runner.check_fixture_coverage(first_fixtures, consumed_by_book[notebooks[0].name])
        before, after = first['qc_input'], first['cleaned']
        table = before.obs[['sample_id', 'reference_cell_type', 'n_genes_by_counts', 'total_counts', 'predicted_doublet']].copy()
        table['retained_main'] = table.index.isin(after.obs_names)
        table['retained_min200_sensitivity'] = table['n_genes_by_counts'].ge(200)
        table['retained_scrublet_sensitivity'] = ~table['predicted_doublet']
        table.to_csv(root / 'qc_cell_diagnostics.csv', index_label='cell_id')
        table.groupby(['sample_id', 'reference_cell_type'], observed=True).agg(
            n_before=('retained_main', 'size'), n_retained=('retained_main', 'sum'),
            n_min200=('retained_min200_sensitivity', 'sum'), n_scrublet_unflagged=('retained_scrublet_sensitivity', 'sum')
        ).to_csv(root / 'qc_retention_by_sample_reference.csv')
        report['qc_review'] = {'reviewer': 'Codex technical acceptance', 'note': qc_reason,
            'n_input': before.n_obs, 'n_retained': after.n_obs, 'n_scrublet_flags': int(table.predicted_doublet.sum()),
            'n_min200_excluded': int((~table.retained_min200_sensitivity).sum()),
            'review_hash': after.uns['qc_review']['review_hash']}
    second_fixtures = {}
    second = run_book(notebooks[1].name, second_fixtures, end=12)
    obj = second['adata']
    reference = obj.obs['reference_cell_type'].astype(str).str.strip()
    broad = reference.map(lambda x: 'Epithelial' if x.startswith(('Ductal', 'Cancer clone')) else
        'Myeloid' if x.startswith(('Monocyte', 'Macrophage', 'mDC', 'pDC')) else
        {'Acinar cells': 'Acinar', 'Endocrine cells': 'Endocrine', 'Tuft cells': 'Tuft',
         'Endothelial cells': 'Endothelial', 'Fibroblasts': 'Fibroblast', 'T cells & NK cells': 'T/NK',
         'Mast cells': 'Mast', 'RBCs': 'Erythroid'}.get(x, 'Unknown'))
    evidence = pd.crosstab(obj.obs['cluster'], broad)
    evidence.to_csv(root / 'annotation_cluster_reference_counts.csv')
    pd.crosstab(obj.obs['cluster'], obj.obs['sample_id']).to_csv(root / 'annotation_cluster_sample_counts.csv')
    second['marker_table'].to_csv(root / 'annotation_cluster_markers.csv', index=False)
    assignment_hash = hashlib.sha256(pd.util.hash_pandas_object(obj.obs[['sample_id', 'cluster']].astype(str), index=True).to_numpy().tobytes()).hexdigest()
    if review is None:
        celltypes = {str(k): str(row.idxmax()) if row.max() / row.sum() >= .8 and row.sum() >= 20 else 'Unknown'
                     for k, row in evidence.iterrows()}
        lineage = {k: 'Epithelial' if v in {'Epithelial', 'Acinar', 'Endocrine', 'Tuft'} else
            'Immune' if v in {'Myeloid', 'T/NK', 'Mast'} else 'Stromal' if v in {'Endothelial', 'Fibroblast'} else v
            for k, v in celltypes.items()}
        write_json(root / 'annotation_review_proposal.json', {'reviewed': False,
            'note': '', 'assignment_sha256': assignment_hash, 'celltype_map': celltypes, 'lineage_map': lineage,
            'proposal_basis': 'Public-reference majority >=0.8 and cluster n>=20; must review markers and patient distribution.'})
        report['status'] = 'ANNOTATION_REVIEW_PENDING'
        write_json(progress_path, report)
        print('REVIEW REQUIRED:', root / 'annotation_review_proposal.json', flush=True)
        return
    if review['assignment_sha256'] != assignment_hash:
        raise ValueError('Cluster assignments changed after the annotation evidence review.')
    remaining = {'MANUAL_CELLTYPE_MAP': review['celltype_map'], 'MANUAL_LINEAGE_MAP': review['lineage_map'],
                 'ANNOTATION_REVIEWED': True, 'ANNOTATION_REVIEW_NOTE': review['note']}
    second['_smoke_fixture'] = lambda key, ns: remaining[key](ns) if callable(remaining[key]) else remaining[key]
    for index, cell in enumerate(docs[notebooks[1].name]['cells']):
        if cell['cell_type'] != 'code' or index <= 12:
            continue
        print('RUN', notebooks[1].name, index, flush=True)
        code, used = runner.compile_fixture_cell(''.join(cell['source']), f'Step2:cell{index}', set(remaining))
        consumed_by_book[notebooks[1].name].update(used)
        exec(code, second)
        report['cells'].append({'notebook': notebooks[1].name, 'cell': index, 'status': 'PASS', 'fixture_names': sorted(used)})
        for number in plt.get_fignums():
            plt.figure(number).savefig(pictures / f'Step2-{index:02d}-{number:02d}.png', dpi=100, bbox_inches='tight')
        plt.close('all')
    runner.check_fixture_coverage(remaining, consumed_by_book[notebooks[1].name])
    third = run_book(notebooks[2].name, {})
    fourth = run_book(notebooks[3].name, {})
    assert not third['RUN_INFERENCE'] and third['de_results'].empty
    assert not fourth['RUN_MODULES'] and not fourth['RUN_SCORE_TESTS']
    annotated = ad.read_h5ad(project / 'data/processed/Step2-sce_annotated.h5ad')
    original = source[annotated.obs['source_cell_id'].astype(str), annotated.var_names]
    assert (annotated.layers['counts'] != original.layers['counts']).nnz == 0
    for target, source_key in [('sample_id', 'sample'), ('experimental_unit', 'patient'), ('condition', 'condition'), ('reference_cell_type', 'cell_type')]:
        np.testing.assert_array_equal(annotated.obs[target].astype(str), original.obs[source_key].astype(str))
    assert annotated.shape == source.shape
    # Fresh namespace: execute actual imports/setup/parameters and cleaned boundary.
    fresh = {}
    for index in (1, 2, 4, 18):
        code, _ = runner.compile_fixture_cell(''.join(docs[notebooks[0].name]['cells'][index]['source']), f'Step1:restart{index}', set(first_fixtures))
        fresh['_smoke_fixture'] = lambda key, ns: first_fixtures[key](ns) if callable(first_fixtures[key]) else first_fixtures[key]
        exec(code, fresh)
    assert fresh['adata'].shape == source.shape
    copied = root / 'stale_check_copies' / uuid.uuid4().hex[:8]
    shutil.copytree(project / 'data/processed', copied)
    pre = ad.read_h5ad(copied / 'Step1-sce_preprocessed.h5ad')
    stale_config = dict(pre.uns['preprocess_review']['config'])
    stale_config['n_pcs'] += 1
    try:
        scl.utils.validate_preprocessed_handoff(pre, analysis_rep='X_pca', require_review=True, expected_config=stale_config)
    except (ValueError, scl.utils.ValidationError) as exc:
        assert 'parameters changed' in str(exc)
    else:
        raise AssertionError('Changed preprocessing parameters accepted')
    changed = ad.read_h5ad(copied / 'Step2-sce_annotated.h5ad')
    changed.obs['cell_type'] = changed.obs['cell_type'].astype(str)
    changed.obs.iloc[0, changed.obs.columns.get_loc('cell_type')] = 'Changed'
    changed.write_h5ad(copied / 'Step2-sce_annotated.h5ad')
    try:
        scl.utils.require_notebook_handoff(annotated, data_dir=copied, manifest_sha256=third['manifest_sha256'], require_annotation=True, require_current_annotation=True)
    except (ValueError, scl.utils.ValidationError) as exc:
        assert 'stale' in str(exc).lower()
    else:
        raise AssertionError('Changed saved annotation accepted')
    report['preprocessing_parameters'] = dict(pre.uns['preprocess_review']['config'])
    report['qc_parameters'] = dict(annotated.uns['qc_review']['config'])
    report['annotation_parameters'] = {'resolution': second['RESOLUTION'], 'manual_celltype_map': review['celltype_map'],
        'manual_lineage_map': review['lineage_map'], 'malignancy': 'NOT_RUN', 'celltypist': 'NOT_RUN'}
    report.update(status='PASS', acceptance='REAL_DATA_EXECUTION_AND_HANDOFF_ONLY',
        annotation_review=review, annotated_shape=list(annotated.shape),
        checks=['canonical_notebook_cells', 'per_source_sample_scrublet_diagnostics',
                'full_author_feature_counts_roundtrip', 'source_metadata_roundtrip',
                'fresh_kernel_cleaned_boundary', 'changed_preprocess_parameters_rejected', 'changed_annotation_rejected'],
        descriptive_outputs={'step3': str(third['RESULTS_DIR']), 'step4': str(fourth['RESULTS_DIR'])},
        versions={name: version(name) for name in ['anndata', 'scanpy', 'numpy', 'scipy', 'scikit-learn', 'scrublet']},
        python=sys.version)
    report['source_hash_capture'] = 'Notebook sources captured before execution; implementation sources captured at final verification.'
    report['implementation_sources'] = {str(p.relative_to(REPO)): sha(p) for p in [Path(__file__), runner_path, *REPO.glob('src/scLucid/**/*.py')]}
    write_json(root / 'acceptance.json', report)
    write_json(progress_path, report)
    print('PASS:', root / 'acceptance.json', flush=True)


if __name__ == '__main__':
    main()
