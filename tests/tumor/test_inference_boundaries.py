"""Regression checks for unsupported inferential outputs and scoring alignment."""
import numpy as np
import pandas as pd
import pytest
from anndata import AnnData
from scipy import sparse
from scLucid.tumor import score_therapy_signatures
from scLucid.tumor.therapy.prediction import ResponsePredictor, predict_therapy_response
from scLucid.tumor.microenvironment.interaction import InteractionAnalyzer


def fixture_data(sparse_matrix=False):
    x = np.array([[4., 1.], [1., 3.], [2., 2.]])
    return AnnData(sparse.csr_matrix(x) if sparse_matrix else x,
                   obs=pd.DataFrame(index=['a', 'b', 'c']),
                   var=pd.DataFrame(index=['BAX', 'ABCB1']))


def test_placeholder_significance_is_unavailable_and_scores_unchanged():
    a = fixture_data()
    a.obs['type'] = ['A', 'B', 'B']
    model = InteractionAnalyzer({'example': [('BAX', 'ABCB1')]})
    expected = model.analyze_interactions(a, 'type', 'type').copy()
    with pytest.raises(NotImplementedError, match='placeholder'):
        model.find_significant_interactions(a)
    pd.testing.assert_frame_equal(expected, model.interaction_scores_)


@pytest.mark.parametrize('sparse_matrix', [False, True])
def test_signature_scores_have_no_response_labels(sparse_matrix):
    a = fixture_data(sparse_matrix)
    a.layers['normalized'] = a.X.copy()
    a.obs['therapy_response_predicted_response'] = True
    result = score_therapy_signatures(a, layer='normalized')
    np.testing.assert_allclose(result.response_score, [3., -2., 0.])
    assert 'predicted_response' not in result
    assert 'therapy_response_predicted_response' not in a.obs
    meta = a.uns['sclucid']['tumor']['therapy_signature_scores']['therapy_response']
    assert meta['evidence_level'] == 'exploratory'
    assert meta['expression_source'] == 'layers/normalized'
    with pytest.warns(FutureWarning):
        legacy = predict_therapy_response(a)
    pd.testing.assert_frame_equal(result, legacy)


def test_missing_signature_rejects_without_partial_writes():
    a = fixture_data()[:, ['BAX']].copy()
    with pytest.raises(ValueError, match='Both therapy signatures'):
        score_therapy_signatures(a)
    assert len(a.obs.columns) == 0
    assert 'sclucid' not in a.uns


def test_predictor_recomputes_for_new_cells_and_rejects_training_predictions():
    a = fixture_data()
    predictor = ResponsePredictor()
    predictor.predict_therapy_response(a)
    b = a[['c', 'a']].copy()
    b.X[0, 0] = 10.
    result = predictor.predict_therapy_response(b)
    assert list(result.index) == ['c', 'a']
    np.testing.assert_allclose(result.response_score, [8., 3.])
    for method in ['ml', 'hybrid']:
        with pytest.raises(NotImplementedError, match='held-out'):
            ResponsePredictor(method=method).predict_therapy_response(a)


@pytest.mark.parametrize('label,expected', [
    ('T_cell', 1.), ('B-cells', 1.), ('NK_cells', 1.), ('smooth_muscle', 1.),
    ('Unknown', 0.), ('RareUnknown', 0.),
])
def test_normal_annotation_aliases_do_not_match_unknown(label, expected):
    from scLucid.tumor.malignancy.interpretation import _annotation_normal_prior
    assert _annotation_normal_prior(label) == expected
