"""Numerical, held-out-input and native replay checks for the bounded pilot."""

import importlib.util
import json
import os
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData
from scipy import sparse

SCRIPT = Path(__file__).resolve().parents[2] / "validation/analysis/run_kang_q16_pilot.py"
SPEC = importlib.util.spec_from_file_location("kang_q16_pilot", SCRIPT)
pilot = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(pilot)


def observations():
    rows = []
    for donor in ["d1", "d2", "d3"]:
        for condition, capture in [("ctrl", "2.1"), ("stim", "2.2")]:
            for i in range(4):
                rows.append(
                    {
                        "cell": f"{donor}_{condition}_{i}",
                        "donor": donor,
                        "condition": condition,
                        "sample": capture,
                        "cell_type": "CD4 T cells",
                        "demuxlet_multiplets": "singlet",
                    }
                )
    return pd.DataFrame(rows).set_index("cell")


def test_normalization_full_library_and_immutable_counts():
    original = np.array([[1, 3, 6], [0, 4, 16]], dtype=int)
    counts = sparse.csr_matrix(original)
    actual = pilot.normalize_counts(counts, target=10).toarray()
    expected = np.log1p([[1, 3, 6], [0, 2, 8]])
    np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-15)
    np.testing.assert_array_equal(counts.toarray(), original)
    # The first selected gene must retain the omitted genes in its denominator.
    assert actual[0, 0] == pytest.approx(np.log(2))


@pytest.mark.parametrize("counts", [[[0, 0]], [[-1, 2]], [[0.5, 2]], [[np.nan, 2]], [[np.inf, 2]]])
def test_invalid_counts_fail(counts):
    with pytest.raises(ValueError):
        pilot.normalize_counts(counts)


def test_splits_hold_out_both_conditions_and_are_row_order_independent():
    obs = observations()
    before = obs.copy(deep=True)
    args = {"population": "CD4 T cells", "cells_per_group": 2, "seed": 9}
    result = pilot.build_splits(obs, **args)
    assert result == pilot.build_splits(obs.sample(frac=1, random_state=4), **args)
    for fold in result:
        training_ids = {row["cell_id"] for row in fold["training"]}
        assert len(training_ids) == 8
        assert not training_ids.intersection(fold["control_ids"] + fold["stimulated_ids"])
        assert fold["held_out_donor"] not in {row["donor"] for row in fold["training"]}
        assert len(fold["control_ids"]) == len(fold["stimulated_ids"]) == 4
    pd.testing.assert_frame_equal(obs, before)


@pytest.mark.parametrize(
    "defect", ["missing_condition", "wrong_capture", "duplicate_cell", "missing_donor"]
)
def test_bad_design_rejected(defect):
    obs = observations()
    if defect == "missing_condition":
        obs = obs.loc[~(obs.donor.eq("d1") & obs.condition.eq("stim"))]
    elif defect == "wrong_capture":
        obs.loc[obs.index[0], "condition"] = "stim"
    elif defect == "duplicate_cell":
        obs = pd.concat([obs, obs.iloc[:1]])
    else:
        obs.loc[obs.index[0], "donor"] = "nan"
    with pytest.raises(ValueError):
        pilot.build_splits(obs, population="CD4 T cells", cells_per_group=2, seed=9)


def test_equal_donor_response_not_pooled_cells():
    # d1 has delta 2; d2 has delta 10, with unequal group sizes.
    values = np.array([[0], [2], [2], [5], [5], [15]], dtype=float)
    obs = pd.DataFrame(
        {
            "donor": ["d1"] * 3 + ["d2"] * 3,
            "condition": ["ctrl", "stim", "stim", "ctrl", "ctrl", "stim"],
        }
    )
    actual, responses = pilot.donor_response(values, obs, ["d1", "d2"])
    np.testing.assert_array_equal(responses, [[2], [10]])
    np.testing.assert_array_equal(actual, [6])
    assert (
        actual[0]
        != values[obs.condition.eq("stim")].mean() - values[obs.condition.eq("ctrl")].mean()
    )


def test_training_only_gene_selection_oracle_and_ties():
    matrix = sparse.csr_matrix([[0, 0, 4, 0], [2, 4, 4, 4]], dtype=float)
    columns, variances = pilot.select_genes(matrix, np.array(["a", "z", "c", "b"]), 2)
    np.testing.assert_array_equal(columns, [1, 3])
    np.testing.assert_array_equal(variances, [4, 4])
    columns, _ = pilot.select_genes(matrix, np.array(["a", "z", "c", "b"]), 1)
    np.testing.assert_array_equal(columns, [3])


def test_error_oracle_and_undefined_correlations():
    values = {
        name: (value, state)
        for name, value, state in pilot.response_metrics([2, 0, -2], [1, -2, -3])
    }
    assert values["rmse"][0] == pytest.approx(np.sqrt(2))
    assert values["mae"][0] == pytest.approx(4 / 3)
    assert values["signed_spearman"] == (1.0, "ok")
    constant = pilot.response_metrics([0, 0, 0], [1, -2, -3])[-1]
    assert np.isnan(constant[1]) and constant[2] == "constant_vector"
    assert all(
        np.isnan(value) and status == "missing_prediction"
        for _, value, status in pilot.response_metrics([1, np.nan, 3], [1, 2, 3])
    )


def test_bridge_adds_same_tensors_without_changing_native_values():
    mean, variance, sample = object(), object(), object()
    outputs = {"qz_m": mean, "qz_v": variance, "z": sample}
    model = SimpleNamespace(module=SimpleNamespace(inference=lambda: outputs))
    pilot.bridge_posterior_keys(model)
    actual = model.module.inference()
    assert actual["qzm"] is actual["qz_m"] is mean
    assert actual["qzv"] is actual["qz_v"] is variance
    assert actual["z"] is sample and set(outputs) == {"qz_m", "qz_v", "z"}


def test_seal_detects_mutation_missing_and_extra_files(tmp_path):
    (tmp_path / "value.txt").write_text("original")
    pilot.seal(tmp_path, {"status": "completed"})
    pilot.verify_seal(tmp_path)
    (tmp_path / "value.txt").write_text("changed")
    with pytest.raises(ValueError, match="changed"):
        pilot.verify_seal(tmp_path)
    (tmp_path / "value.txt").write_text("original")
    (tmp_path / "extra.txt").write_text("extra")
    with pytest.raises(ValueError, match="changed"):
        pilot.verify_seal(tmp_path)


def test_fit_reads_no_held_out_stimulated_cells_and_test_changes_do_not_change_predictions(
    tmp_path, monkeypatch
):
    obs = observations()
    folds = pilot.build_splits(obs, population="CD4 T cells", cells_per_group=2, seed=9)
    fold = folds[0]
    counts = sparse.csr_matrix(np.random.default_rng(1).poisson(3, (len(obs), 8)))
    adata = AnnData(counts, obs=obs, var=pd.DataFrame(index=[f"g{i}" for i in range(8)]))
    adata.layers["counts"] = counts.copy()
    path = tmp_path / "source.h5ad"
    adata.write_h5ad(path)
    settings = {**pilot.SETTINGS, "n_genes": 5, "n_response_genes": 2}
    protocol = {"settings": settings, "input_path": str(path)}
    original_read = pilot.read_normalized
    read_calls = []

    def observed_read(path, ids, target):
        assert not set(ids).intersection(fold["stimulated_ids"])
        read_calls.append(list(ids))
        return original_read(path, ids, target)

    monkeypatch.setattr(pilot, "read_normalized", observed_read)

    def stub_backend(training, query, settings, seed, output):
        # This stub checks the information boundary, not model accuracy.
        assert not set(training.obs_names).intersection(
            fold["control_ids"] + fold["stimulated_ids"]
        )
        assert query.obs_names.tolist() == fold["control_ids"]
        return query.X.astype(float).mean(axis=0), {"information_boundary_only": True}

    monkeypatch.setattr(pilot, "fit_scgen", stub_backend)
    pilot.fit_fold(protocol, fold, tmp_path / "first")
    changed = counts.toarray()
    changed[obs.index.get_indexer(fold["stimulated_ids"])] = 100000
    adata.layers["counts"] = sparse.csr_matrix(changed)
    adata.write_h5ad(path)
    pilot.fit_fold(protocol, fold, tmp_path / "second")
    assert len(read_calls) == 4
    with (
        np.load(tmp_path / "first/predictions.npz") as a,
        np.load(tmp_path / "second/predictions.npz") as b,
    ):
        for key in a:
            np.testing.assert_array_equal(a[key], b[key])


def test_evaluation_requires_all_folds_before_reading_response(tmp_path, monkeypatch):
    protocol = {"folds": [{"id": "fold_01"}, {"id": "fold_02"}]}
    (tmp_path / "protocol.json").write_text(json.dumps(protocol))
    (tmp_path / "predictions_sealed.json").write_text(
        json.dumps(
            {"protocol": pilot.file_record(tmp_path / "protocol.json"), "folds": {"fold_01": {}}}
        )
    )
    monkeypatch.setattr(pilot, "load_protocol", lambda *a, **kw: protocol)
    monkeypatch.setattr(
        pilot,
        "read_normalized",
        lambda *a: pytest.fail("Read response before predictions were sealed"),
    )
    with pytest.raises(ValueError, match="Incomplete"):
        pilot.evaluate(tmp_path)


def test_failed_candidate_denominator_and_frozen_evaluation_reuse(tmp_path, monkeypatch):
    obs = observations()
    counts = sparse.csr_matrix(np.random.default_rng(8).poisson(3, (len(obs), 8)))
    adata = AnnData(counts, obs=obs, var=pd.DataFrame(index=[f"g{i}" for i in range(8)]))
    adata.layers["counts"] = counts.copy()
    path = tmp_path / "input.h5ad"
    adata.write_h5ad(path)
    output = tmp_path / "run"
    output.mkdir()
    folds = pilot.build_splits(obs, population="CD4 T cells", cells_per_group=2, seed=9)
    protocol = {
        "settings": {**pilot.SETTINGS, "n_genes": 5, "n_response_genes": 2},
        "input_path": str(path),
        "source": pilot.file_record(path),
        "folds": folds,
    }
    pilot.write_json(output / "protocol.json", protocol)
    pilot.write_json(output / "protocol_receipt.json", pilot.file_record(output / "protocol.json"))

    def unavailable(*args, **kwargs):
        raise RuntimeError("backend deliberately unavailable")

    monkeypatch.setattr(pilot, "fit_scgen", unavailable)
    completed = {}
    for fold in folds:
        destination = output / "fits" / fold["id"]
        pilot.fit_fold(protocol, fold, destination)
        assert pilot.verify_seal(destination)["status"]["scgen_bridged"] == "failed"
        completed[fold["id"]] = pilot.file_record(destination / "receipt.json")
    pilot.write_json(
        output / "predictions_sealed.json",
        {
            "protocol": pilot.file_record(output / "protocol.json"),
            "folds": completed,
        },
    )
    monkeypatch.setattr(pilot, "load_protocol", lambda *args, **kwargs: protocol)
    monkeypatch.setattr(pilot, "fit_fold", lambda *args: pytest.fail("Evaluation refitted a model"))
    pilot.evaluate(output)
    metrics = pd.read_csv(output / "evaluation/donor_metrics.tsv", sep="\t")
    assert len(metrics) == 3 * 3 * 2 * 3
    failed = metrics.loc[metrics.method.eq("scgen_bridged")]
    assert failed.value.isna().all() and failed.status.eq("missing_prediction").all()
    summary = pd.read_csv(output / "evaluation/summary.tsv", sep="\t")
    failed_summary = summary.loc[summary.method.eq("scgen_bridged")]
    assert failed_summary.n_donors_planned.eq(3).all()
    assert failed_summary.n_donors_evaluable.eq(0).all() and failed_summary["mean"].isna().all()
    before = {str(p): pilot.file_record(p) for p in output.rglob("*") if p.is_file()}
    monkeypatch.setattr(
        pilot, "read_normalized", lambda *args: pytest.fail("Reused evaluation read expression")
    )
    pilot.evaluate(output)
    pilot.verify(output)
    assert before == {str(p): pilot.file_record(p) for p in output.rglob("*") if p.is_file()}
    with (output / "fits/fold_01/predictions.npz").open("ab") as stream:
        stream.write(b"tampered")
    with pytest.raises(ValueError, match="changed"):
        pilot.evaluate(output)


@pytest.mark.skipif(
    not os.environ.get("SCLUCID_Q16_BACKEND"),
    reason="Explicit pinned scGen source snapshot required",
)
def test_actual_backend_trains_predicts_and_replays_saved_model(tmp_path, monkeypatch):
    root = os.environ["SCLUCID_Q16_BACKEND"]
    pilot.backend_identity(root)
    monkeypatch.syspath_prepend(root)
    rng = np.random.default_rng(3)
    training = AnnData(
        np.log1p(rng.poisson(2, (128, 64))).astype(np.float32),
        obs=pd.DataFrame(
            {"condition": ["ctrl"] * 64 + ["stim"] * 64, "cell_type": ["CD4 T cells"] * 128},
            index=[f"c{i}" for i in range(128)],
        ),
    )
    query = AnnData(
        np.log1p(rng.poisson(2, (16, 64))).astype(np.float32),
        obs=pd.DataFrame(
            {"condition": ["ctrl"] * 16, "cell_type": ["CD4 T cells"] * 16},
            index=[f"q{i}" for i in range(16)],
        ),
    )
    settings = {**pilot.SETTINGS, "max_epochs": 2, "n_hidden": 32, "n_latent": 5, "n_layers": 1}
    mean, audit = pilot.fit_scgen(training, query, settings, 9, tmp_path)
    assert mean.shape == (64,) and np.isfinite(mean).all()
    assert audit["checkpoint_replay_exact"] and audit["native_encoder_decoder_exact"]
    assert audit["epochs"] == 2
