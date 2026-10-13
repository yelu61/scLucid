"""Stream complete GSE236581 counts and prepare a frozen two-gene score input.

No effect is estimated. The exported two-gene H5AD is a score subset, never a
full-gene QC/preprocessing input. Full-feature library totals are computed from
every declared Matrix Market entry before the score genes are selected.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd

from validation.analysis.prepare_q1_gse236581 import build_sample_inventory

REPO = Path(__file__).resolve().parents[2]
GENES = ['GZMA', 'PRF1']
SCORE = 'cytolytic_2gene_log1p'
EXPECTED_DIMENSIONS = (36027, 975275, 1310816895)


def file_record(path):
    path = Path(path).resolve()
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            digest.update(chunk)
    return {'path': str(path), 'bytes': path.stat().st_size, 'sha256': digest.hexdigest()}


def stream_counts(path, *, n_genes, n_cells, score_gene_indices, expected_entries=None,
                  chunksize=2_000_000, progress=None):
    """Validate sorted unique integer coordinates; accumulate exact integer totals.

    Gene indices supplied here are zero-based. Stored zeros are counted separately
    and never counted as detected genes. This source-specific contract requires
    increasing cell index, then increasing gene index within each cell.
    """
    if chunksize < 1 or n_genes < 1 or n_cells < 1:
        raise ValueError('Dimensions and chunksize must be positive')
    max_int = np.iinfo(np.int64).max
    if n_genes * n_cells > max_int:
        raise ValueError('Matrix dimensions exceed safe coordinate validation range')
    if len(set(score_gene_indices)) != len(score_gene_indices) or any(
        gene < 0 or gene >= n_genes for gene in score_gene_indices
    ):
        raise ValueError('Score gene indices must be unique and in range')
    totals = np.zeros(n_cells, dtype=np.int64)
    detected = np.zeros(n_cells, dtype=np.int64)
    scores = np.zeros((n_cells, len(score_gene_indices)), dtype=np.int64)
    observed = zeros = 0
    previous_coordinate = -1
    started = time.monotonic()
    with gzip.open(path, 'rt', encoding='ascii') as stream:
        if stream.readline().strip() != '%%MatrixMarket matrix coordinate integer general':
            raise ValueError('Expected MatrixMarket coordinate integer general header')
        line = stream.readline()
        while line and (line.startswith('%') or not line.strip()):
            line = stream.readline()
        try:
            dimensions = tuple(int(item) for item in line.split())
        except ValueError as exc:
            raise ValueError('Invalid MatrixMarket dimensions') from exc
        if len(dimensions) != 3 or dimensions[:2] != (n_genes, n_cells) or dimensions[2] < 0:
            raise ValueError(f'Matrix dimensions mismatch: {dimensions}')
        declared = dimensions[2]
        if expected_entries is not None and declared != expected_entries:
            raise ValueError('Declared nnz disagrees with the frozen source dimensions')
        reader = pd.read_csv(stream, sep=r'\s+', header=None, dtype=np.int64,
                             chunksize=chunksize, on_bad_lines='error')
        for chunk_number, chunk in enumerate(reader, start=1):
            if chunk.shape[1] != 3:
                raise ValueError('Every MatrixMarket entry must have exactly three fields')
            values = chunk.to_numpy(copy=False)
            genes, cells, counts = values.T
            if (genes < 1).any() or (genes > n_genes).any() or (cells < 1).any() or (cells > n_cells).any():
                raise ValueError('Coordinate is outside declared matrix bounds')
            if (counts < 0).any():
                raise ValueError('Counts must be nonnegative integers')
            if len(counts) and int(counts.max()) > max_int // len(counts):
                raise ValueError('Counts exceed safe integer accumulation range')
            keys = (cells - 1) * n_genes + (genes - 1)
            if len(keys) and (int(keys[0]) <= previous_coordinate or (keys[1:] <= keys[:-1]).any()):
                raise ValueError('Coordinates must be strictly ordered and unique (cell, gene)')
            if len(keys):
                previous_coordinate = int(keys[-1])
            starts = np.r_[0, np.flatnonzero(cells[1:] != cells[:-1]) + 1]
            cell_indices = cells[starts] - 1
            sums = np.add.reduceat(counts, starts, dtype=np.int64)
            if (sums > max_int - totals[cell_indices]).any():
                raise ValueError('Cell library exceeds safe integer accumulation range')
            totals[cell_indices] += sums
            detected[cell_indices] += np.add.reduceat(counts > 0, starts, dtype=np.int64)
            for target, gene_index in enumerate(score_gene_indices):
                selected = genes == gene_index + 1
                scores[cells[selected] - 1, target] = counts[selected]
            observed += len(chunk)
            zeros += int((counts == 0).sum())
            if observed > declared:
                raise ValueError('Observed entries exceed declared nnz')
            if progress is not None and (chunk_number == 1 or chunk_number % 20 == 0):
                progress({'observed_entries': observed, 'declared_nnz': declared,
                          'elapsed_seconds': round(time.monotonic() - started, 1)})
        # Reading through EOF verifies the gzip trailer/CRC, including a final
        # truncated member. A completed pandas chunk alone is not sufficient.
        if stream.read():
            raise ValueError('Unexpected unparsed data after the count stream')
    if observed != declared:
        raise ValueError(f'Observed entries {observed} differ from declared nnz {declared}')
    return {'library_umi': totals, 'n_features': detected, 'score_counts': scores,
            'checks': {'full_counts_validated': True, 'gzip_eof_crc': True,
                       'declared_nnz': declared, 'observed_entries': observed,
                       'explicit_zero_entries': zeros, 'nonzero_entries': observed - zeros,
                       'nonnegative_integer_counts': True, 'coordinates_in_bounds': True,
                       'strict_unique_column_major': True,
                       'elapsed_seconds': round(time.monotonic() - started, 2)}}


def validated_metadata(*, cell_metadata, barcodes, features, geo_soft, sample_candidates, study_design):
    """Match every barcode and every selected specimen to original metadata/GSM."""
    cells = pd.read_csv(cell_metadata, sep=r'\s+', index_col=0, dtype=str, keep_default_na=False)
    required = {'Ident', 'Patient', 'Treatment', 'Tissue', 'MajorCellType', 'SubCellType', 'nCount_RNA', 'nFeature_RNA'}
    if not required.issubset(cells) or not cells.index.is_unique or cells.index.hasnans:
        raise ValueError('Metadata must have unique cell IDs and all required source fields')
    for key in required:
        if cells[key].eq('').any() or not cells[key].eq(cells[key].str.strip()).all():
            raise ValueError(f'Metadata {key} contains empty or padded values')
    barcode_table = pd.read_csv(barcodes, sep='\t', header=None, dtype=str, keep_default_na=False)
    if barcode_table.shape[1] != 1 or barcode_table[0].duplicated().any() or barcode_table[0].eq('').any():
        raise ValueError('Barcode source must have one unique nonempty identifier per line')
    if not np.array_equal(cells.index.astype(str), barcode_table[0].to_numpy()):
        raise ValueError('Barcodes must match all original metadata rows in exact order')
    genes = pd.read_csv(features, sep='\t', header=None, dtype=str, keep_default_na=False)
    if genes.shape[1] != 3 or not genes[2].eq('Gene Expression').all():
        raise ValueError('Feature source must be a three-column Gene Expression table')
    score_indices = []
    for gene in GENES:
        matches = np.flatnonzero(genes[1].eq(gene).to_numpy())
        if len(matches) != 1:
            raise ValueError(f'{gene} must match exactly one feature; found {len(matches)}')
        score_indices.append(int(matches[0]))
    inventory = build_sample_inventory(cell_metadata, geo_soft).set_index('sample_id')
    selected = pd.read_csv(sample_candidates, sep='\t', dtype=str, keep_default_na=False)
    required_sample = ['Ident', 'Patient', 'Treatment', 'Tissue', 'treatment stage', 'n_cells']
    if not set(required_sample).issubset(selected) or selected.Ident.duplicated().any():
        raise ValueError('Selected sample table requires unique Ident and source design fields')
    if not set(selected.Ident).issubset(inventory.index):
        raise ValueError('Selected samples are missing from source inventory')
    selected = selected.set_index('Ident')
    joined = inventory.loc[selected.index]
    mapping = {'Patient': 'patient_id', 'Treatment': 'metadata_time_code_raw',
               'Tissue': 'metadata_tissue_raw', 'treatment stage': 'treatment_stage', 'n_cells': 'n_cells'}
    for candidate_key, inventory_key in mapping.items():
        if not np.array_equal(selected[candidate_key].astype(str), joined[inventory_key].astype(str)):
            raise ValueError(f'Selected sample {candidate_key} disagrees with source-specific GEO/metadata')
    design = json.loads(Path(study_design).read_text())
    if set(selected.Patient) != set(design['included_patient_ids']) or len(selected) != design['n_samples']:
        raise ValueError('Selected patients/samples do not match the frozen design')
    if selected.Patient.nunique() != design['n_patients'] or not selected.Tissue.eq('Tumor').all():
        raise ValueError('Frozen cohort must contain the declared tumor patients')
    if selected.duplicated(['Patient', 'treatment stage']).any() or not selected.groupby('Patient')['treatment stage'].agg(set).map(lambda stages: stages == {'Pre', 'Post'}).all():
        raise ValueError('Each selected patient requires one actual Pre and one Post sample')
    selection = cells.Ident.isin(selected.index).to_numpy()
    if int(selection.sum()) != design['n_cells']:
        raise ValueError('Selected cell count does not match the frozen design')
    if not set(cells.loc[selection, 'MajorCellType']).issubset(design['population_universe']):
        raise ValueError('Selected population labels fall outside the frozen universe')
    return cells, genes, score_indices, selection, inventory


def prepare(*, counts, cell_metadata, barcodes, features, geo_soft, sample_candidates,
            study_design, expression_spec, output_dir, chunksize=2_000_000):
    output_dir = Path(output_dir).resolve()
    if output_dir.exists():
        raise FileExistsError(f'Output directory exists: {output_dir}; choose a new directory')
    spec = json.loads(Path(expression_spec).read_text())
    if spec.get('status') != 'FROZEN_BEFORE_EXPRESSION_EFFECTS' or spec.get('genes') != GENES or spec.get('score_key') != SCORE or spec.get('population') != 'T' or spec.get('population_column') != 'MajorCellType':
        raise ValueError('Expression specification must be the frozen GZMA/PRF1 T-lineage measurement')
    cells, genes, gene_indices, selected, inventory = validated_metadata(
        cell_metadata=cell_metadata, barcodes=barcodes, features=features, geo_soft=geo_soft,
        sample_candidates=sample_candidates, study_design=study_design)
    if (len(genes), len(cells)) != EXPECTED_DIMENSIONS[:2]:
        raise ValueError('Unexpected GSE236581 full matrix dimensions')
    output_dir.mkdir(parents=True, exist_ok=False)
    started = time.monotonic()
    result = stream_counts(counts, n_genes=len(genes), n_cells=len(cells), score_gene_indices=gene_indices,
        expected_entries=EXPECTED_DIMENSIONS[2], chunksize=chunksize,
        progress=lambda record: print(json.dumps(record), flush=True))
    matrix_record = file_record(counts)
    np.savez_compressed(output_dir / 'full_matrix_accumulators.npz',
        library_umi=result['library_umi'], n_features=result['n_features'], score_counts=result['score_counts'])
    (output_dir / 'stream_checks.json').write_text(json.dumps({
        'status': 'STREAM_VALIDATED_SCORE_PREPARATION_PENDING', 'checks': result['checks'],
        'counts_source': matrix_record, 'accumulators': file_record(output_dir / 'full_matrix_accumulators.npz')}, indent=2) + '\n')
    if (result['library_umi'][selected] <= 0).any():
        raise ValueError('Selected score cells must have positive full-feature library totals')
    checks = result['checks']
    audit = pd.DataFrame(index=cells.index)
    audit['full_gene_library_UMI'] = result['library_umi']
    audit['full_gene_n_features'] = result['n_features']
    for author_key, actual_key in [('nCount_RNA', 'full_gene_library_UMI'), ('nFeature_RNA', 'full_gene_n_features')]:
        values = pd.to_numeric(cells[author_key], errors='raise')
        if not np.isfinite(values).all() or (values < 0).any() or not np.equal(values, np.floor(values)).all():
            raise ValueError(f'Author {author_key} must be finite nonnegative integers')
        audit[author_key] = values.astype(np.int64)
        audit[author_key + '_difference'] = audit[actual_key] - audit[author_key]
        delta = audit[author_key + '_difference']
        checks[author_key + '_comparison'] = {'equal_cells': int(delta.eq(0).sum()),
            'different_cells': int(delta.ne(0).sum()), 'min_difference': int(delta.min()), 'max_difference': int(delta.max())}
    audit.to_csv(output_dir / 'all_cell_library_audit.csv.gz', compression='gzip', index_label='cell_id')
    if checks['nCount_RNA_comparison']['different_cells']:
        raise ValueError('Full matrix library totals disagree with author nCount_RNA; inspect audit before scoring')
    obs = cells.loc[selected].copy()
    obs['sample_id'] = obs.Ident
    obs['patient_id'] = obs.Patient
    obs['condition'] = obs.Ident.map(inventory.treatment_stage)
    obs['full_gene_library_UMI'] = result['library_umi'][selected]
    obs['full_gene_n_features'] = result['n_features'][selected]
    raw = result['score_counts'][selected]
    normalized = np.log1p(10000 * raw.astype(float) / obs.full_gene_library_UMI.to_numpy()[:, None])
    for i, gene in enumerate(GENES):
        obs[gene + '_raw_UMI'] = raw[:, i]
        obs[gene + '_log1p'] = normalized[:, i]
    obs[SCORE] = np.where(obs.MajorCellType.eq('T'), normalized.mean(axis=1), np.nan)
    score_path = output_dir / 'cell_scores.csv.gz'
    obs.to_csv(score_path, compression='gzip', index_label='cell_id')
    import anndata as ad
    from scipy import sparse
    obj = ad.AnnData(sparse.csr_matrix(raw), obs=obs, var=pd.DataFrame(index=GENES))
    obj.layers['counts_score_subset'] = obj.X.copy()
    obj.layers['log1p_full_library_normalized_score_subset'] = sparse.csr_matrix(normalized)
    obj.uns['representation_contract'] = {
        'scope': 'two-gene score subset; NOT full-gene QC/preprocessing input',
        'X': 'raw UMI for GZMA and PRF1 only', 'full_gene_library_UMI': 'obs totals streamed across all 36027 features',
        'missing_genes': 'Other features are absent from this artifact, not biological zeros',
        'score_definition': spec['cell_score'], 'frozen_expression_spec_sha256': file_record(expression_spec)['sha256']}
    obj.write_h5ad(output_dir / 'score_subset.h5ad', compression='gzip')
    genes.columns = ['feature_id', 'gene_symbol', 'feature_type']
    genes.to_csv(output_dir / 'source_features.tsv', sep='\t', index=False)
    sources = {key: file_record(path) for key, path in {
        'counts': counts, 'cell_metadata': cell_metadata, 'barcodes': barcodes, 'features': features,
        'geo_soft': geo_soft, 'sample_candidates': sample_candidates, 'study_design': study_design,
        'expression_spec': expression_spec, 'preparation_script': __file__,
        'metadata_validation_script': REPO / 'validation/analysis/prepare_q1_gse236581.py'}.items()}
    outputs = {'cell_scores': file_record(score_path), 'score_subset': file_record(output_dir / 'score_subset.h5ad'),
               'library_audit': file_record(output_dir / 'all_cell_library_audit.csv.gz'),
               'features': file_record(output_dir / 'source_features.tsv')}
    manifest = {'status': 'PASS', 'scope': 'Complete input verification and frozen score preparation; no effects',
        'checks': checks, 'sources': sources, 'outputs': outputs,
        'shape_full_source': [len(cells), len(genes)], 'n_selected_cells': len(obs),
        'n_selected_samples': obs.Ident.nunique(), 'n_selected_patients': obs.Patient.nunique(),
        'n_T_cells_with_score': int(obs[SCORE].notna().sum()), 'score': spec,
        'score_subset_is_full_gene_input': False, 'elapsed_seconds': round(time.monotonic() - started, 2)}
    (output_dir / 'preparation.json').write_text(json.dumps(manifest, indent=2) + '\n')
    print(json.dumps({'status': manifest['status'], 'n_selected_cells': len(obs),
                      'n_T_cells_with_score': manifest['n_T_cells_with_score'], 'elapsed_seconds': manifest['elapsed_seconds']}), flush=True)
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--counts', type=Path, required=True)
    parser.add_argument('--output-dir', type=Path, required=True)
    parser.add_argument('--chunksize', type=int, default=2_000_000)
    defaults = {
        'cell_metadata': 'validation_outputs/gse236581_metadata_20260925/GSE236581_CRC-ICB_metadata.txt.gz',
        'barcodes': 'validation_outputs/gse236581_input_audit_20260925/GSE236581_barcodes.tsv.gz',
        'features': 'validation_outputs/gse236581_input_audit_20260925/GSE236581_features.tsv.gz',
        'geo_soft': 'validation_outputs/gse236581_metadata_20260925/GSE236581_family.soft.gz',
        'sample_candidates': 'validation_outputs/gse236581_q1_design_20260925/primary_sample_candidates.tsv',
        'study_design': 'validation_outputs/gse236581_q1_design_20260925/study_design.json',
        'expression_spec': 'validation/analysis/gse236581_expression_spec.json'}
    for key, value in defaults.items():
        parser.add_argument('--' + key.replace('_', '-'), type=Path, default=REPO / value)
    prepare(**vars(parser.parse_args()))


if __name__ == '__main__':
    main()
