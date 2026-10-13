"""Absent assayed features must not become a measured zero in QC decisions."""

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData, read_h5ad
from scipy import sparse

from scLucid.qc.config import MetricsReportingConfig
from scLucid.qc.metrics import calculate_qc_metric
from scLucid.qc.policy.reviewer import (
    _metric_frame,
    apply_evidence_calibrated_qc,
    recommend_evidence_calibrated_qc,
)
from scLucid.utils.context import AnalysisContext
from scLucid.utils.storage import write_h5ad_safe


@pytest.mark.parametrize("mt_feature_present", [False, True])
def test_missing_mt_features_remain_distinct_from_measured_zero(tmp_path, mt_feature_present):
    matrix = sparse.csr_matrix([[1, 2, 0], [2, 1, 0]], dtype=np.int32)
    adata = AnnData(matrix, obs=pd.DataFrame({"sample": ["a", "a"]}, index=["c1", "c2"]))
    adata.var_names = ["G1", "G2", "MT-CO1" if mt_feature_present else "G3"]
    adata.layers["counts"] = matrix.copy()
    calculate_qc_metric(
        adata, sample_key="sample", extra_gene_sets={"mt": "^MT-"},
        reporting_config=MetricsReportingConfig(
            plot=False, report=False,
            plot_violin=False, plot_scatter=False, plot_top_genes=False,
            show_plots=False, export_stats=False, export_xlsx=False,
        ),
    )
    assert adata.obs.pct_counts_mt.eq(0).all()
    path = tmp_path / "metrics.h5ad"
    write_h5ad_safe(adata, path)
    restored = read_h5ad(path)
    frame, provenance = _metric_frame(restored, AnalysisContext(sample_key="sample"))
    assert provenance["mt_available"] is mt_feature_present
    if mt_feature_present:
        assert frame.pct_counts_mt.eq(0).all()
    else:
        assert frame.pct_counts_mt.isna().all()


def test_external_mt_measurement_is_preserved_without_internal_coverage_record():
    adata = AnnData(sparse.csr_matrix([[2, 1], [1, 2]]))
    adata.var_names = ["G1", "G2"]
    adata.obs["pct_counts_mt"] = [10.0, 20.0]
    frame, provenance = _metric_frame(adata, AnalysisContext())
    assert provenance["mt_available"]
    np.testing.assert_array_equal(frame.pct_counts_mt, [10.0, 20.0])


def test_changed_metric_coverage_requires_new_review():
    adata = AnnData(sparse.csr_matrix(np.random.default_rng(41).poisson(2, (24, 300))))
    adata.obs["sample"] = ["a"] * 12 + ["b"] * 12
    adata.obs["pct_counts_mt"] = 0.0
    coverage = {"mt": False}
    adata.uns["sclucid"] = {"qc": {"metrics": {"params": {"metric_availability": coverage}}}}
    card = recommend_evidence_calibrated_qc(adata, AnalysisContext(sample_key="sample"))
    coverage["mt"] = True
    with pytest.raises(ValueError, match="fingerprint"):
        apply_evidence_calibrated_qc(adata, card.policy)
