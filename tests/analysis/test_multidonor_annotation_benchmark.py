"""Denominator, rejection taxonomy and blinding checks for donor benchmark."""
import json
import numpy as np
import pandas as pd
import pytest
from anndata import AnnData
from scipy import sparse

from validation.analysis.run_multidonor_annotation_benchmark import (
    classify_ood_prediction, descendants, score_levels, score_rejection, donor_equal_and_paired, run,
)


@pytest.fixture
def ontology():
    return {
        "Immune": {"parent": None, "lineage": "Immune", "family": "", "subtype": ""},
        "T cells": {"parent": "Immune", "lineage": "Immune", "family": "T cells", "subtype": ""},
        "CD8+ T": {"parent": "T cells", "lineage": "Immune", "family": "T cells", "subtype": "CD8+ T"},
        "NK cells": {"parent": "Immune", "lineage": "Immune", "family": "NK cells", "subtype": ""},
        "B cells": {"parent": "Immune", "lineage": "Immune", "family": "B cells", "subtype": ""},
        "B_sub": {"parent": "B cells", "lineage": "Immune", "family": "B cells", "subtype": "B_sub"},
    }


def test_ood_four_categories_are_disjoint_exhaustive(ontology):
    truth = pd.DataFrame({"reference_label": ["CD8+ T"] * 4, "reference_subtype": ["CD8+ T"] * 4}, index=list("abcd"))
    prediction = pd.Series(["Unknown", "T cells", "B_sub", "B cells"], index=truth.index)
    summary, cells = score_rejection(truth, prediction, ontology, descendants("CD8+ T", ontology))
    assert cells.ood_category.tolist() == ["strict_unknown", "correct_ancestor_fallback", "incorrect_fine_assignment", "incorrect_coarse_assignment"]
    assert sum(summary[f"n_{category}"] for category in cells.ood_category) == 4
    assert summary["n_ood"] == 4
    assert summary["correct_ancestor_fallback_rate"] == .25


def test_coarse_label_is_not_fine_accuracy_and_unmapped_reference_is_excluded(ontology):
    truth = pd.DataFrame({"reference_lineage": ["Immune", "Immune", "Unmapped"],
        "reference_family": ["T cells", "T cells", "Unmapped"],
        "reference_subtype": ["CD8+ T", "CD8+ T", "Unmapped"]})
    metrics, perclass, _ = score_levels(truth, ["T cells", "CD8+ T", "Unknown"], ontology,
        classes_by_level={"lineage": ["Immune"], "family": ["T cells"], "subtype": ["CD8+ T"]})
    result = metrics.set_index("level")
    assert result.loc["subtype", "n_evaluable"] == 2
    assert result.loc["subtype", "n_unmapped_reference"] == 1
    assert result.loc["subtype", "accuracy"] == .5
    assert result.loc["subtype", "coverage"] == .5
    assert result.loc["family", "accuracy"] == 1.


def test_paired_donor_summary_is_equal_weighted_and_complete_case():
    rows = []
    for donor, d, c in [("a", .9, .6), ("b", .3, .4)]:
        for method, value in [("D_auroc_hierarchical", d), ("C_auroc_flat", c), ("B_overlap_flat", .1)]:
            rows.append({"donor": donor, "method": method, "scenario": "full_panel", "level": "family", "reference_source": "proxy",
                "accuracy": value, "macro_f1": value, "coverage": value, "conditional_accuracy": value, "crosslineage_error_rate": value})
    aggregate, paired = donor_equal_and_paired(pd.DataFrame(rows))
    drow = aggregate.loc[(aggregate.method == "D_auroc_hierarchical") & (aggregate.metric == "accuracy")].iloc[0]
    assert drow.donor_equal_mean == pytest.approx(.6)
    prows = paired.loc[(paired.comparison == "D-minus-C") & (paired.metric == "accuracy")]
    assert prows.paired_donor_equal_mean.tolist() == pytest.approx([.1, .1])


def test_multidonor_small_run_uses_test_only_fresh_inputs_and_shared_clusters(tmp_path, ontology, monkeypatch):
    import validation.analysis.run_multidonor_annotation_benchmark as runner

    rng = np.random.default_rng(42)
    counts = rng.poisson(1., (180, 60)).astype(float)
    counts[:, :3] += 2
    records = []
    for i in range(180):
        donor = ["d1", "d2", "dev"][i // 60]
        is_t = i % 60 < 30
        counts[i, 3:8 if is_t else 4] += 5
        if not is_t:
            counts[i, 8:13] += 7
        records.append({"cell_id": f"c{i}", "donor": donor, "split": "development" if donor == "dev" else "test",
            "reference_label": "CD8+ T" if is_t else "NK cells", "reference_lineage": "Immune",
            "reference_family": "T cells" if is_t else "NK cells", "reference_subtype": "CD8+ T" if is_t else "Unmapped", "extra_source_note": "preserve me"})
    truth = pd.DataFrame(records)
    source = AnnData(sparse.csr_matrix(counts), obs=pd.DataFrame(index=truth.cell_id), var=pd.DataFrame(index=[f"G{i}" for i in range(60)]))
    source.write_h5ad(tmp_path / "counts.h5ad")
    truth.to_csv(tmp_path / "truth.tsv", sep="\t", index=False)
    truth[["cell_id", "reference_lineage", "reference_family", "reference_subtype"]].to_csv(tmp_path / "protein.tsv", sep="\t", index=False)
    (tmp_path / "ontology.json").write_text(json.dumps(ontology))
    (tmp_path / "panel.toml").write_text('[[types]]\nname="T cells"\nmarkers=["G3","G4"]\n[[types.minor]]\nname="CD8+ T"\nmarkers=["G5","G6"]\n[[types]]\nname="NK cells"\nmarkers=["G8","G9"]\n[[types]]\nname="B cells"\nmarkers=["G13","G14"]\n')
    seen = []
    flat_fn, tree_fn = runner.run_marker_annotation_evidence, runner.run_annotation_evidence
    def check(obj):
        assert obj.obs.columns.tolist() == ["cluster"]
        assert not obj.uns and obj.raw is None
        assert len(obj) == 60
        assert set(obj.obs_names).isdisjoint(set(truth.loc[truth.donor.eq("dev"), "cell_id"]))
        seen.append(tuple(obj.obs_names))
    def flat(obj, *args, **kwargs):
        check(obj)
        return flat_fn(obj, *args, **kwargs)
    def tree(obj, *args, **kwargs):
        check(obj)
        return tree_fn(obj, *args, **kwargs)
    monkeypatch.setattr(runner, "run_marker_annotation_evidence", flat)
    monkeypatch.setattr(runner, "run_annotation_evidence", tree)
    manifest = run(tmp_path / "counts.h5ad", tmp_path / "truth.tsv", tmp_path / "panel.toml", tmp_path / "ontology.json", tmp_path / "out", protein_truth_tsv=tmp_path / "protein.tsv")
    assert manifest["status"] == "COMPLETED"
    assert manifest["test_donors"] == ["d1", "d2"]
    assert len(seen) == 18
    predicted = pd.read_csv(tmp_path / "out/cell_predictions.tsv", sep="\t")
    assert len(predicted) == 120 * 9
    assert "extra_source_note" in predicted
    assert predicted.groupby("cell_id").cluster.nunique().eq(1).all()
    assert not predicted.loc[predicted.scenario.eq("without_nk"), "raw_prediction"].eq("NK cells").any()
    metrics = pd.read_csv(tmp_path / "out/donor_metrics.tsv", sep="\t")
    assert set(metrics.reference_source) == {"author_multimodal_reference", "protein_posthoc"}
    assert len(metrics) == 2 * 9 * 3 * 2 * 2
    assert set(metrics.evaluation_scope) == {"all_reference", "in_panel"}


def test_in_panel_coarse_fallback_counts_as_subtype_rejection(ontology):
    truth = pd.DataFrame({"reference_label": ["CD8+ T"], "reference_lineage": ["Immune"],
        "reference_family": ["T cells"], "reference_subtype": ["CD8+ T"]}, index=["cell"])
    summary, _ = score_rejection(truth, pd.Series(["T cells"], index=truth.index), ontology, set())
    assert summary["n_in_panel"] == 1
    assert summary["in_panel_strict_unknown_rate"] == 0.
    assert summary["in_panel_subtype_rejection_rate"] == 1.
    assert summary["n_in_panel_evaluable_subtype"] == 1
    assert summary["in_panel_family_rejection_rate"] == 0.


def test_absent_donor_truth_class_does_not_penalize_macro_f1(ontology):
    truth = pd.DataFrame({"reference_lineage": ["Immune", "Immune"],
        "reference_family": ["T cells", "T cells"], "reference_subtype": ["CD8+ T", "CD8+ T"]})
    metrics, perclass, _ = score_levels(truth, ["CD8+ T", "CD8+ T"], ontology,
        classes_by_level={"lineage": ["Immune"], "family": ["T cells", "B cells", "NK cells"],
                          "subtype": ["CD8+ T", "B_sub"]})
    assert metrics.macro_f1.eq(1.).all()
    assert metrics.n_macro_f1_classes.eq(1).all()
    assert perclass.loc[perclass.reference_class.eq("B_sub"), "support"].iloc[0] == 0


def test_unsupported_leaf_not_in_panel_from_family_fallback(ontology):
    from validation.analysis.run_multidonor_annotation_benchmark import panel_level_labels
    truth = pd.DataFrame({"reference_label": ["Unsupported_B"], "reference_lineage": ["Immune"],
        "reference_family": ["B cells"], "reference_subtype": ["Unsupported_B"]}, index=["cell"])
    predictions = pd.Series(["B cells"], index=truth.index)
    classes = {"lineage": ["Immune"], "family": ["B cells"], "subtype": ["Unsupported_B"]}
    full, _, _ = score_levels(truth, predictions, ontology, classes_by_level=classes)
    inside, _, _ = score_levels(truth, predictions, ontology, classes_by_level=classes,
        panel_labels=panel_level_labels(ontology, ["B cells", "B_sub"]))
    assert full.set_index("level").loc["subtype", "n_evaluable"] == 1
    assert inside.set_index("level").loc["subtype", "n_evaluable"] == 0
    assert inside.set_index("level").loc["subtype", "n_out_of_scope_reference"] == 1
    assert inside.set_index("level").loc["family", "n_evaluable"] == 1
    summary, cells = score_rejection(truth, predictions, ontology, set())
    assert cells.panel_status_resolution.iloc[0] == "reference_family"
    assert summary["n_in_panel_evaluable_subtype"] == 0


def test_empty_protein_subtype_has_zero_denominator(ontology):
    truth = pd.DataFrame({"reference_lineage": ["Immune"], "reference_family": ["T cells"], "reference_subtype": [""]})
    metrics, _, _ = score_levels(truth, ["CD8+ T"], ontology,
        classes_by_level={"lineage": ["Immune"], "family": ["T cells"], "subtype": []})
    row = metrics.set_index("level").loc["subtype"]
    assert row.n_evaluable == row.n_macro_f1_classes == 0
    assert pd.isna(row.macro_f1)
