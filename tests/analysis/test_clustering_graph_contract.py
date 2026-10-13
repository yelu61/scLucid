"""An existing graph must match the requested clustering representation."""
import numpy as np
import pytest
import scanpy as sc
from anndata import AnnData
from scLucid.analysis import cluster_cells


def data():
    a = AnnData(np.ones((40, 6)))
    a.obsm['X_pca'] = np.random.default_rng(4).normal(size=(40, 4))
    a.obsm['X_other'] = np.random.default_rng(5).normal(size=(40, 4))
    sc.pp.neighbors(a, use_rep='X_pca', n_neighbors=5)
    return a


def test_wrong_rep_rejected_and_explicit_rebuild_works(monkeypatch):
    a = data()
    monkeypatch.setattr(sc.tl, 'leiden', lambda a, **kw: a.obs.__setitem__(kw['key_added'], '0'))
    with pytest.raises(ValueError, match='does not match'):
        cluster_cells(a, use_rep='X_other')
    cluster_cells(a, use_rep='X_other', recompute_neighbors=True)
    assert a.uns['neighbors']['params']['use_rep'] == 'X_other'
    assert a.uns['neighbors']['params']['n_neighbors'] == 5


def test_mutated_embedding_and_subset_reject_stale_graph(monkeypatch):
    a = data()
    monkeypatch.setattr(sc.tl, 'leiden', lambda a, **kw: a.obs.__setitem__(kw['key_added'], '0'))
    cluster_cells(a)
    sub = a[:20].copy()
    with pytest.raises(ValueError, match='stale'):
        cluster_cells(sub)
    a.obsm['X_pca'][0, 0] += 1
    with pytest.raises(ValueError, match='stale'):
        cluster_cells(a)
    cluster_cells(a, recompute_neighbors=True)
    cluster_cells(a)  # unchanged data are reusable


def test_missing_graph_matrices_are_not_silently_accepted(monkeypatch):
    a = data()
    del a.obsp['connectivities']
    with pytest.raises(ValueError, match='matrices'):
        cluster_cells(a)
