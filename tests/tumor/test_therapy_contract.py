"""Descriptive therapy evidence never invents missing evidence or response."""

from copy import deepcopy

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData
from scipy import sparse

from scLucid.tumor.therapy.prediction import ResponsePredictor, evaluate_biomarker
from scLucid.tumor.therapy.resistance import ResistanceAnalyzer, compare_resistance_between_groups
from scLucid.tumor.therapy.target import TargetDiscovery, suggest_targeted_therapies


def data(sparse_matrix=False):
    values = np.array([[1.0, 4.0, 5.0], [2.0, 3.0, 6.0], [3.0, 2.0, 1.0], [4.0, 1.0, 2.0]])
    return AnnData(
        sparse.csr_matrix(values) if sparse_matrix else values,
        obs=pd.DataFrame(
            {"is_malignant": [True, True, False, False], "group": ["A", "A", "B", "B"]},
            index=["c0", "c1", "c2", "c3"],
        ),
        var=pd.DataFrame(index=["ERCC1", "BRCA1", "EGFR"]),
    )


def test_missing_resistance_is_na_with_full_coverage():
    a = data()[:, ["EGFR"]].copy()
    result = ResistanceAnalyzer().score_drug_resistance(a, "cisplatin")
    assert result.isna().all()
    assert result.attrs["coverage"]["n_measured"] == 0
    assert result.attrs["coverage"]["n_requested"] == 6
    assert result.attrs["source_status"] == "missing_genes"


def test_sparse_dense_resistance_means_and_input_immutability():
    dense, csr = data(), data(True)
    before = csr.X.copy()
    expected = ResistanceAnalyzer().score_drug_resistance(dense, "cisplatin")
    actual = ResistanceAnalyzer().score_drug_resistance(csr, "cisplatin")
    np.testing.assert_allclose(actual, [2.5] * 4)
    pd.testing.assert_series_equal(actual, expected)
    assert (before != csr.X).nnz == 0 and csr.obs.columns.tolist() == ["is_malignant", "group"]
    assert actual.attrs["coverage"]["n_measured"] == 2
    assert actual.attrs["coverage"]["missing_genes"] == ["BRCA2", "RAD51", "MLH1", "MSH2"]


def test_fit_keeps_unmeasured_signature_columns_and_sparse_parity():
    signatures = {"class": {"known": ["ERCC1", "BRCA1"], "absent": ["NO_GENE"]}}
    d = ResistanceAnalyzer(signatures).fit(data()).resistance_scores_
    s = ResistanceAnalyzer(signatures).fit(data(True)).resistance_scores_
    pd.testing.assert_frame_equal(d, s)
    assert d.class_absent.isna().all()
    assert d.attrs["signature_coverage"]["class_absent"]["n_measured"] == 0


@pytest.mark.parametrize("normal", [False, True])
def test_missing_comparison_side_is_na_not_artificial_ratio(normal):
    a = data()
    a.obs.is_malignant = not normal
    resource = {"kind": {"genes": ["EGFR", "MISSING"]}}
    result = TargetDiscovery(resource).discover_targets(a).set_index("gene")
    assert result.loc["EGFR", "fold_change"] != result.loc["EGFR", "fold_change"]
    assert pd.isna(result.loc["EGFR", "priority_score"])
    assert not result.loc["EGFR", "eligible"]
    assert result.loc["EGFR", "n_malignant"] == (0 if normal else 4)
    assert result.loc["EGFR", "n_normal"] == (4 if normal else 0)
    assert result.loc["MISSING", "source_status"] == "missing_gene"


def test_observed_zero_normal_mean_does_not_create_epsilon_fold_change():
    a = data()
    a.X[2:, 2] = 0
    r = TargetDiscovery({"kind": {"genes": ["EGFR"]}}).discover_targets(a).iloc[0]
    assert r.normal_mean == 0 and pd.isna(r.fold_change)
    assert r.source_status == "zero_reference_mean"


def test_target_dense_sparse_descriptive_parity():
    resource = {"kind": {"genes": ["EGFR", "MISSING"]}}
    dense = TargetDiscovery(resource).discover_targets(data())
    csr = TargetDiscovery(resource).discover_targets(data(True))
    pd.testing.assert_frame_equal(dense, csr)
    r = dense.query("gene == 'EGFR'").iloc[0]
    assert r.malignant_mean == 5.5 and r.normal_mean == 1.5
    assert r.fold_change == pytest.approx(5.5 / 1.5)
    assert dense.attrs["claim_boundary"].startswith("Expression")


def test_stratification_recomputes_new_cells_and_is_cell_descriptive():
    sig = {"chemotherapy_sensitive": ["ERCC1"], "chemotherapy_resistant": ["BRCA1"]}
    a = data()
    model = ResponsePredictor(signatures=sig).fit(a)
    b = a.copy()
    b.obs_names = ["new0", "new1", "new2", "new3"]
    b.X = b.X[::-1].copy()
    result = model.stratify_patients(b, n_strata=2)
    assert result.index.tolist() == b.obs_names.tolist()
    assert result.tolist() == ["low", "low", "high", "high"]
    assert result.attrs["analysis_unit"] == "cell"
    assert "patient" in result.attrs["claim_boundary"]


def test_stratification_does_not_mix_nonresponsive_into_sensitive():
    sig = {"immunotherapy_responsive": ["ERCC1"], "immunotherapy_nonresponsive": ["BRCA1"]}
    result = ResponsePredictor(signatures=sig).stratify_patients(
        data(), n_strata=2, by="sensitivity"
    )
    assert result.tolist() == ["low", "low", "high", "high"]


def test_stratification_missing_or_tied_scores_remains_na():
    model = ResponsePredictor(signatures={"chemotherapy_resistant": ["MISSING"]})
    result = model.stratify_patients(data(), n_strata=2)
    assert result.isna().all() and result.attrs["source_status"] == "missing_genes"
    a = data()
    a.X[:, 1] = 1
    result = ResponsePredictor(signatures={"chemotherapy_resistant": ["BRCA1"]}).stratify_patients(
        a, n_strata=2
    )
    assert result.isna().all() and result.attrs["source_status"] == "insufficient_unique_scores"


def test_hybrid_explicitly_unsupported_before_training_or_state_changes(monkeypatch):
    model = ResponsePredictor(method="hybrid")
    model.predictions_ = pd.DataFrame({"old": [1.0]})
    before = deepcopy(model.predictions_)
    monkeypatch.setattr(model, "_fit_ml", lambda *a, **kw: pytest.fail("No training is allowed"))
    with pytest.raises(NotImplementedError, match="hybrid|Hybrid"):
        model.fit(data(), pd.Series([0, 0, 1, 1], index=data().obs_names))
    pd.testing.assert_frame_equal(model.predictions_, before)


@pytest.mark.parametrize("n", [1, 2, 3])
def test_unimplemented_drug_combinations_fail_explicitly(n):
    with pytest.raises(NotImplementedError, match="combination|Combination"):
        TargetDiscovery().find_drug_combinations(data(), ["EGFR"], n_drugs=n)


def test_empty_target_output_has_stable_schema():
    result = TargetDiscovery({}).discover_targets(data())
    assert result.empty
    assert {"gene", "source_status", "eligible", "priority_score"}.issubset(result)
    suggestions = suggest_targeted_therapies(data(), indication="not_an_indication")
    assert suggestions.empty
    assert {"drug", "mean_target_expression", "n_targets_measured", "source_status"}.issubset(
        suggestions
    )


def test_resistance_comparison_is_descriptive_without_cell_level_p():
    a = data()
    with pytest.warns(FutureWarning):
        result = compare_resistance_between_groups(a, "group", "cisplatin", method="t-test")
    assert not {"pvalue", "statistic"}.intersection(result.columns)
    assert result.iloc[0].n_cells1 == 2 and result.iloc[0].n_cells2 == 2
    assert result.iloc[0]["diff"] == 0
    assert result.attrs["analysis_unit"] == "cell"


def test_biomarker_missing_coverage_and_dense_sparse_parity():
    dense = evaluate_biomarker(data(), "gefitinib")
    csr = evaluate_biomarker(data(True), "gefitinib")
    pd.testing.assert_frame_equal(dense, csr)
    assert dense.attrs["coverage"]["n_requested"] == 4
    assert dense.attrs["coverage"]["n_measured"] == 1
    assert "mutation" in dense.attrs["claim_boundary"]


@pytest.mark.parametrize("bad", [-1.0, np.inf, np.nan])
def test_invalid_expression_rejected_without_mutating_input(bad):
    a = data()
    a.X[0, 0] = bad
    before = a.X.copy()
    with pytest.raises(ValueError):
        ResistanceAnalyzer().score_drug_resistance(a, "cisplatin")
    np.testing.assert_array_equal(a.X, before)


def test_missing_strata_can_save_and_read_h5ad(tmp_path):
    from anndata import read_h5ad

    from scLucid.tumor.therapy.prediction import stratify_patients

    a = data()
    result = stratify_patients(a)
    assert result.isna().all()
    path = tmp_path / "descriptive.h5ad"
    a.write_h5ad(path)
    restored = read_h5ad(path)
    assert restored.obs.stratum.isna().all()


@pytest.mark.parametrize("method", ["sum", "weighted", "unknown"])
def test_ignored_resistance_methods_are_explicitly_unsupported(method):
    with pytest.raises(NotImplementedError):
        ResistanceAnalyzer(method=method)


def test_missing_comparison_scores_and_single_group_empty_schema():
    a = data()[:, ["EGFR"]].copy()
    result = compare_resistance_between_groups(a, "group", "cisplatin")
    assert result[["mean1", "mean2", "diff"]].isna().all().all()
    assert result.iloc[0].n_measured1 == 0
    a.obs["group"] = "only"
    empty = compare_resistance_between_groups(a, "group", "cisplatin")
    assert empty.empty and empty.columns.tolist() == result.columns.tolist()


def test_missing_biomarker_is_na_not_negative_and_unknown_drug_is_audited():
    a = data()[:, ["ERCC1"]].copy()
    result = evaluate_biomarker(a, "gefitinib")
    assert result.biomarker_score.isna().all()
    assert result.EGFR_positive.isna().all()
    assert result.attrs["source_status"] == "missing_genes"
    unknown = evaluate_biomarker(a, "unlisted")
    assert unknown.biomarker_score.isna().all()
    assert unknown.attrs["source_status"] == "unknown_drug"


def test_target_rejects_uncertain_malignancy_mask_and_no_hidden_grouping():
    a = data()
    with pytest.raises(NotImplementedError):
        TargetDiscovery().discover_targets(a, groupby="group")
    a.obs["is_malignant"] = [True, True, None, False]
    with pytest.raises(ValueError, match="boolean"):
        TargetDiscovery().discover_targets(a)
