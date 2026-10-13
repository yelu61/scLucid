"""Explicit reviewed calls, with unknown and missing evidence preserved."""
import numpy as np
import pandas as pd
import pytest
from anndata import AnnData, read_h5ad
from scLucid.tumor import apply_malignancy_review, run_malignancy_interpretation
from scLucid.utils import write_h5ad_safe


def data_and_review():
    a = AnnData(np.ones((4, 2)))
    a.obs['sample'] = ['b', 'a', 'b', 'a']
    a.obs['cluster'] = ['0', '0', '1', '1']
    review = pd.DataFrame({'sample': ['a', 'a', 'b', 'b'], 'cluster': ['0', '1', '0', '1'],
        'status': ['malignant', 'non_malignant', 'uncertain', 'non_malignant'],
        'evidence_note': ['genomic evidence', 'reviewed normal', 'conflicting evidence', 'reviewed normal']})
    return a, review


def test_review_alignment_same_cluster_different_sample_and_roundtrip(tmp_path):
    a, review = data_and_review()
    apply_malignancy_review(a, review, sample_key='sample', cluster_key='cluster')
    assert a.obs['malignancy_status'].tolist() == ['uncertain', 'malignant', 'non_malignant', 'non_malignant']
    write_h5ad_safe(a, tmp_path / 'a.h5ad')
    restored = read_h5ad(tmp_path / 'a.h5ad')
    assert restored.obs['malignancy_status'].tolist() == a.obs['malignancy_status'].tolist()


@pytest.mark.parametrize('problem', ['missing', 'duplicate', 'invalid', 'empty_note', 'extra'])
def test_invalid_review_does_not_partially_write(problem):
    a, review = data_and_review()
    a.obs['malignancy_status'] = 'previous'
    if problem == 'missing': review = review.iloc[1:]
    if problem == 'duplicate': review = pd.concat([review, review.iloc[[0]]])
    if problem == 'invalid': review.loc[0, 'status'] = 'normal'
    if problem == 'empty_note': review.loc[0, 'evidence_note'] = ' '
    if problem == 'extra': review.loc[0, 'sample'] = 'not_present'
    with pytest.raises(ValueError):
        apply_malignancy_review(a, review, sample_key='sample', cluster_key='cluster')
    assert a.obs['malignancy_status'].eq('previous').all()


def test_unknown_without_tumor_evidence_stays_unresolved():
    a = AnnData(np.ones((2, 2)))
    a.var_names = ['fake1', 'fake2']
    a.obs['cell_type_auto'] = ['Unknown', 'Unassigned']
    run_malignancy_interpretation(a, run_malignancy_score=False)
    assert a.obs['malignancy_call'].eq('unresolved').all()


def test_explicit_missing_cnv_key_does_not_fall_back():
    a = AnnData(np.ones((2, 2)))
    a.obs['cell_type_auto'] = ['Unknown', 'Unknown']
    a.obs['cnv_score'] = [0., 1.]
    with pytest.raises(KeyError, match='Requested CNV'):
        run_malignancy_interpretation(a, cnv_score_key='typo', run_malignancy_score=False)
