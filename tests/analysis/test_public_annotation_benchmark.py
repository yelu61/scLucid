"""Small checks of frozen public benchmark accounting and blinded method inputs."""
import json

from anndata import AnnData, read_h5ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from validation.analysis.run_public_annotation_benchmark import (
    cluster_purity_ceiling, evaluate_predictions, run,
)


def test_unknown_is_error_and_macro_f1_uses_all_truth_classes():
    metrics, per_class, confusion = evaluate_predictions(
        ["T", "T", "B", "B"], ["T", "Unknown", "Unknown", "Unknown"], ["B", "T"])
    assert metrics["accuracy"] == .25
    assert metrics["coverage"] == .25
    assert metrics["conditional_accuracy"] == 1.
    assert metrics["macro_f1"] == pytest.approx(1 / 3)
    assert per_class.set_index("reference_class").loc["B", "f1"] == 0.
    assert confusion.loc["B", "Unknown"] == 2
    assert confusion.to_numpy().sum() == 4
    assert confusion.columns.tolist() == ["B", "T", "Unknown"]


def test_no_coverage_has_no_conditional_accuracy():
    metrics, _, _ = evaluate_predictions(["T", "B"], ["Unknown", "Unknown"], ["T", "B"])
    assert metrics["accuracy"] == metrics["coverage"] == metrics["macro_f1"] == 0.
    assert metrics["conditional_accuracy"] is None


def test_purity_ceiling_is_cell_weighted_not_mean_cluster_purity():
    ceiling, clusters = cluster_purity_ceiling(["a", "a", "a", "b"], ["T", "T", "B", "B"])
    assert ceiling == .75
    assert clusters.purity.mean() == pytest.approx(5 / 6)


def test_small_frozen_pipeline_runs_and_hides_truth(tmp_path, monkeypatch):
    import validation.analysis.run_public_annotation_benchmark as runner

    rng = np.random.default_rng(42)
    matrix = rng.poisson(1., (90, 80)).astype(float)
    matrix[:45, :10] += 8
    matrix[45:, 10:20] += 8
    data = AnnData(sparse.csr_matrix(matrix), obs=pd.DataFrame({"leaky_truth": ["T"] * 45 + ["B"] * 45}, index=[f"c{i}" for i in range(90)]), var=pd.DataFrame(index=[f"G{i}" for i in range(80)]))
    data.uns["leaky_truth"] = "must not reach methods"
    data.write_h5ad(tmp_path / "input.h5ad")
    pd.DataFrame({"cell_id": data.obs_names, "reference_label": data.obs.leaky_truth}).to_csv(tmp_path / "truth.tsv", sep="\t", index=False)
    (tmp_path / "labels.json").write_text(json.dumps({"T": "T", "B": "B"}))
    (tmp_path / "predictions.json").write_text(json.dumps({"T": "T", "Tsub": "T", "B": "B"}))
    (tmp_path / "markers.toml").write_text('[[identity]]\nname="T"\nmarkers=["G0","G1","G2"]\n[[identity.minor]]\nname="Tsub"\nmarkers=["G3","G4"]\n[[identity]]\nname="B"\nmarkers=["G10","G11","G12"]\n')
    seen = []
    original_flat = runner.run_marker_annotation_evidence
    original_tree = runner.run_annotation_evidence

    def check_blinding(data):
        assert data.obs.columns.tolist() == ["cluster"]
        assert not data.uns and data.raw is None
        assert list(data.layers) == ["lognorm"]
        assert data.n_vars == 80

    def flat(data, cluster, manager, **kwargs):
        check_blinding(data)
        assert set(manager.CELLS) == {"T", "Tsub", "B"}
        if kwargs["method"] == "overlap":
            assert kwargs["min_confidence"] == 0.05
            assert kwargs["min_score_margin"] == 0.
        else:
            assert kwargs["min_confidence"] == 0.5
            assert kwargs["min_score_margin"] == 0.05
            assert kwargs["min_marker_coverage"] == 0.25
        seen.append(kwargs["method"])
        return original_flat(data, cluster, manager, **kwargs)

    def tree(data, *args, **kwargs):
        check_blinding(data)
        assert kwargs["marker_options"] == runner.NATIVE_STEP2_OPTIONS
        seen.append("hierarchy")
        return original_tree(data, *args, **kwargs)

    monkeypatch.setattr(runner, "run_marker_annotation_evidence", flat)
    monkeypatch.setattr(runner, "run_annotation_evidence", tree)
    manifest = run(tmp_path / "input.h5ad", tmp_path / "truth.tsv", tmp_path / "markers.toml",
        tmp_path / "labels.json", tmp_path / "predictions.json", tmp_path / "output", save_prepared=True)
    assert seen == ["overlap", "auroc_detection", "hierarchy"]
    assert manifest["status"] == "COMPLETED"
    assert manifest["historical_A"]["status"] == "NOT_RUN"
    assert not manifest["manual_review_passed"]
    assert manifest["methods"]["C_auroc_flat"]["marker_options"] == manifest["methods"]["D_auroc_hierarchical"]["marker_options"]
    assert "only C versus D isolates" in manifest["comparison_boundary"]
    output = tmp_path / "output"
    assert pd.read_csv(output / "metrics.tsv", sep="\t").shape[0] == 3
    assert pd.read_csv(output / "cell_predictions.tsv", sep="\t").shape[0] == 90
    prepared = read_h5ad(output / "prepared_unreviewed.h5ad")
    assert prepared.obs.columns.tolist() == ["cluster"]
    assert "leaky_truth" not in prepared.uns
    assert prepared.obsm["X_pca"].shape == (90, 30)
    with pytest.raises(ValueError, match="must be empty"):
        run(tmp_path / "input.h5ad", tmp_path / "truth.tsv", tmp_path / "markers.toml",
            tmp_path / "labels.json", tmp_path / "predictions.json", output)
