"""Direct API misuse that notebooks should not have to repair locally."""
import numpy as np
import pandas as pd
import pytest
from anndata import AnnData
from scipy import sparse
from scLucid.analysis import compute_celltype_proportion, run_pseudobulk_de, PseudobulkDEConfig
from scLucid.utils import write_h5ad_safe


def test_unused_categories_are_not_zero_samples():
    a = AnnData(np.ones((3, 2)))
    a.obs['sample'] = pd.Categorical(['a', 'a', 'b'], categories=['a', 'b', 'absent'])
    a.obs['type'] = pd.Categorical(['T', 'B', 'T'], categories=['T', 'B', 'absent_type'])
    result = compute_celltype_proportion(a, sample_col='sample', celltype_col='type')
    assert list(result.index) == ['a', 'b']
    assert set(result.columns) == {'T', 'B'}
    assert result.loc['b', 'B'] == 0
    np.testing.assert_allclose(result.sum(axis=1), 1)
    a.obs.loc[a.obs_names[0], 'type'] = None
    with pytest.raises(ValueError, match='complete'):
        compute_celltype_proportion(a, sample_col='sample', celltype_col='type')


@pytest.mark.parametrize('bad', [0.5, -1, np.nan, np.inf])
def test_pseudobulk_rejects_invalid_counts_before_backend(bad):
    a = AnnData(sparse.csr_matrix(np.ones((12, 4))))
    a.X.data[-1] = bad
    a.obs['sample'] = np.repeat(['a', 'b', 'c', 'd'], 3)
    a.obs['condition'] = ['ctrl'] * 6 + ['tx'] * 6
    cfg = PseudobulkDEConfig(sample_col='sample', condition_key='condition',
        contrasts=[('ctrl', 'tx')], method='welch_logcpm', min_cells_per_sample=1)
    with pytest.raises(ValueError, match='pseudobulk input'):
        run_pseudobulk_de(a, cfg)


@pytest.mark.parametrize('fail', [False, True])
def test_safe_save_preserves_live_namespace_even_on_failure(tmp_path, monkeypatch, fail):
    a = AnnData(np.ones((2, 2)))
    original = {'records': [{'value': None}], 'array': np.array([1, 2])}
    a.uns['sclucid'] = original
    if fail:
        def broken(*args, **kwargs):
            raise OSError('disk failure')
        monkeypatch.setattr(AnnData, 'write_h5ad', broken)
        with pytest.raises(OSError):
            write_h5ad_safe(a, tmp_path / 'a.h5ad')
    else:
        write_h5ad_safe(a, tmp_path / 'a.h5ad')
    assert a.uns['sclucid'] is original
    assert original['records'][0]['value'] is None
    assert isinstance(original['array'], np.ndarray)
    assert not (tmp_path / '.a.h5ad.tmp').exists()


def test_subset_typo_cannot_select_whole_atlas():
    from scLucid.utils import subset_adata
    a = AnnData(np.ones((3, 2)))
    a.obs['cell_type'] = ['T', 'T', 'B']
    with pytest.raises(KeyError, match='filter column'):
        subset_adata(a, {'cell_typo': 'T'})
    result = subset_adata(a, {'cell_type': 'T'})
    assert result.n_obs == 2 and a.n_obs == 3
