"""CellTypist real result schema and safe source/alignment semantics."""
from types import SimpleNamespace
import numpy as np
import pandas as pd
import pytest
from anndata import AnnData
from scLucid.analysis import run_celltypist


def data():
    a = AnnData(np.ones((3, 3)) * 99)
    a.obs_names = ['a', 'b', 'c']
    a.layers['log'] = np.ones((3, 3)) * 2
    a.obs['cluster'] = ['0', '0', '1']
    return a


def test_current_schema_alignment_no_mutation_and_rerun(monkeypatch):
    celltypist = pytest.importorskip('celltypist')
    a = data()
    def annotate(obj, **kwargs):
        np.testing.assert_array_equal(obj.X, 2)
        assert list(kwargs['over_clustering']) == ['0', '0', '1']
        obj.X[:] = 0  # isolate the caller from third-party mutation
        labels = pd.DataFrame({'predicted_labels': ['T', 'B', 'T'], 'majority_voting': ['T', 'B', 'T']}, index=['c', 'a', 'b'])
        probability = pd.DataFrame({'T': [.9, .1, .8], 'B': [.1, .95, .2]}, index=['c', 'a', 'b'])
        return SimpleNamespace(predicted_labels=labels, probability_matrix=probability)
    monkeypatch.setattr(celltypist, 'annotate', annotate)
    run_celltypist(a, model='local.pkl', layer='log', use_raw=False, over_clustering='cluster')
    np.testing.assert_allclose(a.obs['celltypist_conf_score'], [.95, .8, .9])
    assert a.obs['celltypist_predicted_labels'].tolist() == ['B', 'T', 'T']
    np.testing.assert_array_equal(a.X, 99)
    np.testing.assert_array_equal(a.layers['log'], 2)
    run_celltypist(a, model='local.pkl', layer='log', use_raw=False, over_clustering='cluster', majority_voting=False)
    assert 'celltypist_majority_voting' not in a.obs


def test_missing_raw_is_not_silently_replaced():
    pytest.importorskip('celltypist')
    with pytest.raises(ValueError, match='requires adata.raw'):
        run_celltypist(data(), model='local.pkl')


def test_bad_backend_identity_is_rejected_before_writes(monkeypatch):
    celltypist = pytest.importorskip('celltypist')
    a = data()
    monkeypatch.setattr(celltypist, 'annotate', lambda *args, **kwargs: SimpleNamespace(
        predicted_labels=pd.DataFrame({'predicted_labels': ['T']}, index=['wrong']),
        probability_matrix=pd.DataFrame({'T': [1.]}, index=['wrong'])))
    with pytest.raises(ValueError, match='mismatched'):
        run_celltypist(a, model='local.pkl', use_raw=False, layer='log')
    assert not any(c.startswith('celltypist') for c in a.obs)
