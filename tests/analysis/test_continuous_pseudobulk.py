"""Continuous covariates remain continuous through aggregation and model design."""
import numpy as np
import pandas as pd
import pytest
from anndata import AnnData
from scLucid.analysis.differential_expression.de_core import (
    _aggregate_counts_by_sample, _validate_pseudobulk_model_design,
    _run_linear_model_logcpm_de,
)


def fixture_data():
    rng = np.random.default_rng(31)
    a = AnnData(rng.poisson(20, size=(24, 8)).astype(float))
    a.obs['sample'] = np.repeat([f's{i}' for i in range(12)], 2)
    a.obs['condition'] = np.repeat(['ctrl'] * 6 + ['tx'] * 6, 2)
    a.obs['age'] = np.repeat([20, 31, 42, 53, 29, 38, 24, 33, 47, 56, 27, 41], 2)
    a.obs['batch'] = pd.Categorical(np.tile([0, 0, 1, 1], 6))
    return a


def aggregate(a):
    return _aggregate_counts_by_sample(a, 'sample', 'condition', None, False, 1,
                                      covariate_cols=['age', 'batch'])


def validate(meta):
    _validate_pseudobulk_model_design(meta, condition_key='condition', condition1='ctrl',
                                    condition2='tx', covariates=['age', 'batch'])


def test_numeric_and_numeric_category_dtypes_and_independent_ols():
    counts, meta = aggregate(fixture_data())
    assert pd.api.types.is_numeric_dtype(meta.age)
    assert isinstance(meta.batch.dtype, pd.CategoricalDtype)
    validate(meta)
    result = _run_linear_model_logcpm_de(counts, meta, 'condition', 'ctrl', 'tx',
        0, 1., 'fdr_bh', covariates=['age', 'batch'])
    # Independently build the design matrix and solve least squares.
    design = np.column_stack([np.ones(12), (meta.condition == 'tx').astype(float),
                              meta.age, (meta.batch == 1).astype(float)])
    y = np.log2(counts.div(counts.sum(axis=1), axis=0) * 1e6 + 1)
    expected = np.linalg.lstsq(design, y, rcond=None)[0][1]
    observed = result.set_index('names').loc[counts.columns, 'logfoldchanges']
    np.testing.assert_allclose(observed, expected, atol=1e-10)
    assert np.isfinite(result.pvals).all()
    assert result.design_formula.str.contains('C(__cov_1)', regex=False).all()
    assert not result.design_formula.str.contains('C(__cov_0)', regex=False).any()


@pytest.mark.parametrize('case', ['nonfinite', 'confounded', 'inconsistent'])
def test_invalid_numeric_design_fails(case):
    a = fixture_data()
    if case == 'nonfinite': a.obs['age'] = np.inf
    if case == 'confounded': a.obs['age'] = (a.obs.condition == 'tx').astype(float)
    if case == 'inconsistent': a.obs.loc[a.obs_names[0], 'age'] = 999
    with pytest.raises(ValueError):
        _, meta = aggregate(a)
        validate(meta)


@pytest.mark.parametrize('method', ['linear_model_logcpm', 'statsmodels_glm', 'statsmodels_gee'])
def test_public_covariate_aware_backends_preserve_numeric_design(method):
    from scLucid.analysis import run_pseudobulk_de, PseudobulkDEConfig
    a = fixture_data()
    cfg = PseudobulkDEConfig(sample_col='sample', condition_key='condition',
        contrasts=[('ctrl', 'tx')], min_cells_per_sample=1, min_counts=0,
        method=method, design_covariates=['age', 'batch'])
    result = run_pseudobulk_de(a, cfg)
    assert not result.empty
    assert np.isfinite(result.pvals).all()
    assert result.design_formula.str.contains('C(__cov_1)', regex=False).all()
    assert not result.design_formula.str.contains('C(__cov_0)', regex=False).any()


def test_numeric_block_ids_are_categorical_in_public_model():
    from scLucid.analysis import run_pseudobulk_de, PseudobulkDEConfig
    a = fixture_data()
    a.obs['donor'] = np.tile(np.repeat(np.arange(6), 2), 2)
    cfg = PseudobulkDEConfig(sample_col='sample', condition_key='condition',
        contrasts=[('ctrl', 'tx')], min_cells_per_sample=1, min_counts=0,
        method='linear_model_logcpm', block_col='donor')
    result = run_pseudobulk_de(a, cfg)
    assert not result.empty
    assert result.design_formula.str.contains('C(__cov_0)', regex=False).all()
