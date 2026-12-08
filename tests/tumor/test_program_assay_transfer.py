"""Explicit cross-assay transfer preserves species/coverage guards and model bytes."""
import numpy as np
import pandas as pd
import pytest
from scLucid.tumor import programs
from scLucid.tumor.programs_joint import project_malignant_programs
from tests.tumor.test_programs import mixture, settings
from tests.tumor.test_programs_joint_meta import projection_kwargs

@pytest.fixture
def fitted(tmp_path):
    a, _, _ = mixture()
    root = tmp_path / 'fit'
    programs.run_malignant_programs(a, **settings(a, root))
    return a, root

def test_assay_change_rejected_by_default(fitted, tmp_path):
    a, root = fitted
    opts = dict(projection_kwargs(root, tmp_path/'rejected'), assay='snRNA-seq')
    with pytest.raises(ValueError, match='Species/assay'):
        project_malignant_programs(a, **opts)
    assert not (tmp_path/'rejected').exists()

def test_cross_assay_requires_recorded_reason(fitted, tmp_path):
    a, root = fitted
    opts = dict(projection_kwargs(root, tmp_path/'rejected'), assay='snRNA-seq', allow_assay_mismatch=True)
    with pytest.raises(ValueError, match='reason'):
        project_malignant_programs(a, **opts)
    assert not (tmp_path/'rejected').exists()

def test_opt_in_transfer_is_numeric_invariant_and_explicit(fitted, tmp_path):
    a, root = fitted
    before = programs._file_hash(root/'manifest.json')
    same = project_malignant_programs(a, **projection_kwargs(root, tmp_path/'same'))
    opts = dict(projection_kwargs(root, tmp_path/'query'), assay='snRNA-seq', allow_assay_mismatch=True,
                assay_transfer_reason='Explicit exploratory cell-to-nucleus transfer; assess residuals and coverage')
    query = project_malignant_programs(a, **opts)
    pd.testing.assert_frame_equal(same['usage'], query['usage'])
    assert programs._file_hash(root/'manifest.json') == before
    record = query['manifest']['settings']
    assert record['reference_assay'] == 'synthetic counts'
    assert record['query_assay'] == 'snRNA-seq'
    assert record['cross_assay_projection'] is True
    assert record['assay_transfer_reason'] == opts['assay_transfer_reason']
    assert 'exploratory' in record['scope']
    assert same['manifest']['settings']['cross_assay_projection'] is False

def test_opt_in_never_overrides_species_or_coverage(fitted, tmp_path):
    a, root = fitted
    opts = dict(projection_kwargs(root, tmp_path/'species'), assay='snRNA-seq', allow_assay_mismatch=True,
                assay_transfer_reason='exploratory transfer', species='mouse')
    with pytest.raises(ValueError, match='Species/assay'):
        project_malignant_programs(a, **opts)
    opts.update(species='synthetic', output_dir=tmp_path/'coverage')
    with pytest.raises(ValueError, match='coverage'):
        project_malignant_programs(a[:,1:].copy(), **opts)
