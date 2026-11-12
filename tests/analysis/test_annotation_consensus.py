"""Regression cases for the three failures observed before consensus scoring."""
from copy import deepcopy
import numpy as np
import pandas as pd
import pytest
from anndata import AnnData, read_h5ad
from scipy import sparse
from scLucid.analysis.annotation import run_marker_annotation_evidence, run_annotation_evidence
from scLucid.utils.manager import Manager


@pytest.fixture
def example(tmp_path):
    genes=['A1','A2','A3','S','N','B1','B2','TRDC','TRGC']
    a=AnnData(sparse.csr_matrix(np.array([[3,3,3,3,3,0,0,0,0]]*4+[[0,0,0,0,0,3,3,0,0]]*4,dtype=float)),
        obs=pd.DataFrame({'cluster':['a']*4+['b']*4},index=[f'c{i}' for i in range(8)]),var=pd.DataFrame(index=genes))
    a.layers['lognorm']=a.X.copy()
    p=tmp_path/'panel.toml'
    p.write_text('''[[identity]]
name="A"
markers=["A1","A2","A3"]
negative_markers=["N"]
[[identity]]
name="Shared_only"
markers=["S","TRDC","TRGC"]
[[identity]]
name="B"
markers=["B1","B2"]
''')
    return a,Manager(str(p),case_sensitive=True)


def call(a,m,**kw):
    return run_marker_annotation_evidence(a,'cluster',m,layer='lognorm',method='auroc_consensus',
        min_overlap=2,min_confidence=.25,min_support_fraction=.5,**kw)


def candidates(a):
    return a.uns['sclucid']['analysis']['annotation']['marker_annotation_evidence_candidates']


def test_negative_marker_soft_penalty_preserves_strong_positive_signature(example):
    a,m=example
    old=run_marker_annotation_evidence(a,'cluster',m,layer='lognorm',method='auroc_detection',min_overlap=2)
    assert old.loc[0,'marker_label']=='Unknown'
    result=call(a,m)
    assert result.marker_label.tolist()==['A','B']
    row=candidates(a).query("cluster=='a' and candidate_label=='A'").iloc[0]
    assert row.score==pytest.approx(.75)
    assert row.n_negative_hits==1 and row.eligible
    assert result.needs_review.all()
    assert 'cell_type' not in a.obs


def test_shared_marker_not_enough_even_after_removing_correct_candidate(example):
    a,m=example
    call(a,m)
    before=candidates(a).query("cluster=='a' and candidate_label=='Shared_only'").iloc[0]
    assert not before.eligible
    reduced=m.select_cells(['Shared_only','B'],include_children=False)
    assert call(a,reduced).loc[0,'marker_label']=='Unknown'
    after=candidates(a).query("cluster=='a' and candidate_label=='Shared_only'").iloc[0]
    for key in ['score','support_fraction','eligible','reason']:
        assert before[key]==after[key]


def test_missing_markers_do_not_inflate_score_or_support_fraction(example):
    a,m=example
    m.CELLS['A'].markers+=['MISSING1','MISSING2','MISSING3','MISSING4']
    assert call(a,m).loc[0,'marker_label']=='Unknown'
    row=candidates(a).query("cluster=='a' and candidate_label=='A'").iloc[0]
    assert row.support_fraction==pytest.approx(3/7)
    assert row.positive_evidence_score==pytest.approx(3/7)
    assert row.reason=='insufficient_support_fraction'


def test_consensus_no_comparator_and_roundtrip(example,tmp_path):
    a,m=example
    a.obs['cluster']='only'
    assert call(a,m).marker_label.tolist()==['Unknown']
    target=tmp_path/'evidence.h5ad'
    a.write_h5ad(target)
    saved=read_h5ad(target).uns['sclucid']['analysis']['annotation']
    params=saved['marker_annotation_evidence_params']
    assert params['method']=='auroc_consensus'
    assert params['negative_marker_policy']=='bounded_soft_penalty'
    assert not params['score_is_probability']
    assert saved['marker_annotation_evidence_candidates'].reason.eq('no_comparable_marker_evidence').all()


def test_failed_child_signature_keeps_supported_parent(tmp_path):
    p=tmp_path/'tree.toml'
    p.write_text('''[[identity]]
name="Parent"
markers=["P1","P2"]
[[identity.minor]]
name="Child"
markers=["SHARED","ABSENT1","ABSENT2"]
[[identity]]
name="Other"
markers=["O1","O2"]
''')
    x=np.array([[4,4,4,0,0,0,0]]*3+[[4,4,0,0,0,0,0]]*3+[[0,0,0,0,0,4,4]]*3,dtype=float)
    a=AnnData(sparse.csr_matrix(x),obs=pd.DataFrame({'cluster':['a']*3+['b']*3+['c']*3},index=list('abcdefghi')),
        var=pd.DataFrame(index=['P1','P2','SHARED','ABSENT1','ABSENT2','O1','O2']))
    a.layers['lognorm']=a.X.copy()
    result=run_annotation_evidence(a,'cluster',methods=('marker_manager',),marker_config=Manager(str(p)),
        marker_method='auroc_consensus',hierarchical=True,layer='lognorm',
        marker_options={'min_overlap':2,'min_confidence':.25,'min_support_fraction':.5})
    assert result.marker_label.tolist()==['Parent','Parent','Other']
