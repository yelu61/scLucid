"""Exact full-library accumulation and strict source contracts on small matrices."""
from __future__ import annotations

import gzip

import numpy as np
import pytest

from validation.analysis.prepare_gse236581_expression import stream_counts


def matrix(tmp_path, body, dimensions='3 2 5'):
    path = tmp_path / 'counts.mtx.gz'
    with gzip.open(path, 'wt') as stream:
        stream.write('%%MatrixMarket matrix coordinate integer general\n% source\n')
        stream.write(dimensions + '\n' + body)
    return path


def test_full_library_sum_includes_non_score_genes_and_chunk_boundary(tmp_path):
    path = matrix(tmp_path, '1 1 2\n2 1 0\n3 1 8\n1 2 4\n3 2 6\n')
    result = stream_counts(path, n_genes=3, n_cells=2, score_gene_indices=[0, 1], chunksize=2)
    np.testing.assert_array_equal(result['library_umi'], [10, 10])
    np.testing.assert_array_equal(result['n_features'], [2, 2])
    np.testing.assert_array_equal(result['score_counts'], [[2, 0], [4, 0]])
    assert result['checks']['observed_entries'] == 5
    assert result['checks']['explicit_zero_entries'] == 1
    assert result['checks']['gzip_eof_crc']


@pytest.mark.parametrize(('body', 'dimensions', 'message'), [
    ('1 1 2\n1 1 3\n', '3 2 2', 'strictly ordered and unique'),
    ('2 1 2\n1 1 3\n', '3 2 2', 'strictly ordered and unique'),
    ('1 2 2\n2 1 3\n', '3 2 2', 'strictly ordered and unique'),
    ('0 1 2\n', '3 2 1', 'outside declared'),
    ('4 1 2\n', '3 2 1', 'outside declared'),
    ('1 3 2\n', '3 2 1', 'outside declared'),
    ('1 1 -1\n', '3 2 1', 'nonnegative'),
    ('1 1 1.5\n', '3 2 1', None),
    ('1 1 NaN\n', '3 2 1', None),
    ('1 1 inf\n', '3 2 1', None),
    ('1 1 2\n', '3 2 2', 'differ from declared'),
    ('1 1 2\n2 1 3\n', '3 2 1', 'exceed declared'),
    ('1 1 2 9\n', '3 2 1', 'exactly three fields'),
])
def test_bad_counts_fail_including_across_chunk_boundaries(tmp_path, body, dimensions, message):
    path = matrix(tmp_path, body, dimensions)
    with pytest.raises((ValueError, TypeError), match=message):
        stream_counts(path, n_genes=3, n_cells=2, score_gene_indices=[0, 1], chunksize=1)


def test_gzip_truncation_and_crc_are_rejected(tmp_path):
    path = matrix(tmp_path, '1 1 2\n', '3 2 1')
    original = path.read_bytes()
    for data in [original[:-5], original[:-8] + bytes([original[-8] ^ 255]) + original[-7:]]:
        path.write_bytes(data)
        with pytest.raises((EOFError, OSError)):
            stream_counts(path, n_genes=3, n_cells=2, score_gene_indices=[0, 1], chunksize=1)


def test_frozen_dimension_entry_count_is_checked(tmp_path):
    path = matrix(tmp_path, '1 1 2\n', '3 2 1')
    with pytest.raises(ValueError, match='frozen source dimensions'):
        stream_counts(path, n_genes=3, n_cells=2, score_gene_indices=[0, 1], expected_entries=2)


def metadata_sources(tmp_path):
    import csv
    import json

    import pandas as pd

    samples = [('CRC01-T-I', 'P01', 'I', 'Pre'), ('CRC01-T-II', 'P01', 'II', 'Post'),
               ('CRC02-T-I', 'P02', 'I', 'Pre'), ('CRC02-T-III', 'P02', 'III', 'Post'),
               ('CRC02-T-II', 'P02', 'II', 'On')]
    cells, selected, soft = [], [], ['^SERIES = GSE236581']
    for number, (sample, patient, code, stage) in enumerate(samples):
        gsm = f'GSM{number}'
        soft.append(f'!Series_sample_id = {gsm}')
        for i in range(2):
            cells.append([f'{sample}_BC{i}', 'SeuratProject', 10, 2, sample, patient, code,
                          'Tumor', 'T' if i == 0 else 'Epi', 'reference'])
        if stage != 'On':
            selected.append({'Ident': sample, 'Patient': patient, 'Treatment': code,
                             'Tissue': 'Tumor', 'treatment stage': stage, 'n_cells': 2})
    for number, (sample, patient, code, stage) in enumerate(samples):
        soft.extend([f'^SAMPLE = GSM{number}', f'!Sample_geo_accession = GSM{number}',
                     f'!Sample_title = {sample.replace("CRC", "P", 1)}',
                     f'!Sample_characteristics_ch1 = patientid: {patient}',
                     '!Sample_characteristics_ch1 = tissue: Tumor',
                     f'!Sample_characteristics_ch1 = treatment stage: {stage}'])
    paths = {name: tmp_path / filename for name, filename in {
        'cell_metadata': 'metadata.txt.gz', 'barcodes': 'barcodes.tsv.gz', 'features': 'features.tsv.gz',
        'geo_soft': 'family.soft.gz', 'sample_candidates': 'selected.tsv', 'study_design': 'design.json',
        'expression_spec': 'expression_spec.json', 'counts': 'counts.mtx.gz'}.items()}
    with gzip.open(paths['cell_metadata'], 'wt') as stream:
        writer = csv.writer(stream, delimiter=' ', quoting=csv.QUOTE_ALL)
        writer.writerow(['orig.ident', 'nCount_RNA', 'nFeature_RNA', 'Ident', 'Patient',
                         'Treatment', 'Tissue', 'MajorCellType', 'SubCellType'])
        writer.writerows(cells)
    with gzip.open(paths['barcodes'], 'wt') as stream:
        stream.write('\n'.join(row[0] for row in cells) + '\n')
    with gzip.open(paths['features'], 'wt') as stream:
        stream.write('GZMA\tGZMA\tGene Expression\nPRF1\tPRF1\tGene Expression\nOTHER\tOTHER\tGene Expression\n')
    with gzip.open(paths['geo_soft'], 'wt') as stream:
        stream.write('\n'.join(soft) + '\n')
    pd.DataFrame(selected).to_csv(paths['sample_candidates'], sep='\t', index=False)
    paths['study_design'].write_text(json.dumps({'included_patient_ids': ['P01', 'P02'],
        'n_patients': 2, 'n_samples': 4, 'n_cells': 8, 'population_universe': ['T', 'Epi']}))
    paths['expression_spec'].write_text(json.dumps({'status': 'FROZEN_BEFORE_EXPRESSION_EFFECTS',
        'genes': ['GZMA', 'PRF1'], 'score_key': 'cytolytic_2gene_log1p', 'population': 'T',
        'population_column': 'MajorCellType', 'cell_score': 'mean log1p(1e4 * raw / full library)'}))
    with gzip.open(paths['counts'], 'wt') as stream:
        stream.write(f'%%MatrixMarket matrix coordinate integer general\n3 {len(cells)} {3 * len(cells)}\n')
        for index in range(1, len(cells) + 1):
            stream.write(f'1 {index} 2\n2 {index} 0\n3 {index} 8\n')
    return paths


def test_complete_preparation_uses_real_full_library_and_actual_geo_stage(tmp_path, monkeypatch):
    import anndata as ad
    import pandas as pd

    from validation.analysis import prepare_gse236581_expression as prep

    paths = metadata_sources(tmp_path)
    monkeypatch.setattr(prep, 'EXPECTED_DIMENSIONS', (3, 10, 30))
    result = prep.prepare(**paths, output_dir=tmp_path / 'prepared', chunksize=2)
    obs = pd.read_csv(tmp_path / 'prepared/cell_scores.csv.gz', index_col=0)
    assert len(obs) == 8
    assert obs.loc[obs.Ident.eq('CRC01-T-II'), 'condition'].eq('Post').all()
    assert not obs.Ident.eq('CRC02-T-II').any()
    assert obs.full_gene_library_UMI.eq(10).all()
    assert obs.loc[obs.MajorCellType.eq('Epi'), prep.SCORE].isna().all()
    np.testing.assert_allclose(obs.loc[obs.MajorCellType.eq('T'), prep.SCORE], np.log1p(2000) / 2)
    subset = ad.read_h5ad(tmp_path / 'prepared/score_subset.h5ad')
    assert subset.shape == (8, 2) and 'counts' not in subset.layers
    assert 'NOT full-gene' in subset.uns['representation_contract']['scope']
    assert result['status'] == 'PASS' and result['checks']['full_counts_validated']
    assert result['checks']['nCount_RNA_comparison']['different_cells'] == 0
    assert (tmp_path / 'prepared/full_matrix_accumulators.npz').is_file()
    assert result['outputs']['cell_scores']['sha256'] == prep.file_record(tmp_path / 'prepared/cell_scores.csv.gz')['sha256']
    with pytest.raises(FileExistsError):
        prep.prepare(**paths, output_dir=tmp_path / 'prepared')


@pytest.mark.parametrize('corruption', ['barcode_order', 'barcode_duplicate', 'duplicate_gene', 'stage', 'patient'])
def test_metadata_or_feature_mismatch_is_rejected(tmp_path, corruption):
    import pandas as pd

    from validation.analysis.prepare_gse236581_expression import validated_metadata

    paths = metadata_sources(tmp_path)
    if corruption.startswith('barcode'):
        with gzip.open(paths['barcodes'], 'rt') as stream:
            barcodes = stream.readlines()
        if corruption == 'barcode_order':
            barcodes[0], barcodes[1] = barcodes[1], barcodes[0]
        else:
            barcodes[1] = barcodes[0]
        with gzip.open(paths['barcodes'], 'wt') as stream:
            stream.writelines(barcodes)
    elif corruption == 'duplicate_gene':
        with gzip.open(paths['features'], 'at') as stream:
            stream.write('GZMA\tGZMA\tGene Expression\n')
    else:
        selected = pd.read_csv(paths['sample_candidates'], sep='\t')
        selected.loc[0, 'treatment stage' if corruption == 'stage' else 'Patient'] = 'Post' if corruption == 'stage' else 'P99'
        selected.to_csv(paths['sample_candidates'], sep='\t', index=False)
    arguments = {key: value for key, value in paths.items() if key not in {'expression_spec', 'counts'}}
    with pytest.raises(ValueError):
        validated_metadata(**arguments)
