#!/usr/bin/env python3
"""Frozen, donor-held-out Q16 development pilot; not a public model adapter.

See docs/roadmap/Q16_KANG_DEVELOPMENT_PILOT.md for the prespecified estimand.
The fit stage never reads held-out stimulated expression. Evaluation starts
only after all fold predictions are sealed and never imports the model backend.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
import traceback
from functools import wraps
from importlib.metadata import version
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from anndata import AnnData
from anndata.io import read_elem, sparse_dataset
from scipy import sparse, stats

SOURCE_SHA = "cda9f9237dfa7f68ea6cc8d78cc54c1a45cb6348d5380e51d3d3832f82893005"
SCGEN_COMMIT = "d79e1f04233c30f9a4eb5b8d57718127909807d7"
DONORS = ["101.0", "1015.0", "1016.0", "1039.0", "107.0", "1244.0", "1256.0", "1488.0"]
METHODS = ["no_change", "training_donor_mean", "scgen_bridged"]
SETTINGS = {
    "population": "CD4 T cells",
    "seed": 20261203,
    "training_cells_per_donor_condition": 150,
    "n_genes": 2000,
    "n_response_genes": 100,
    "library_target": 10000,
    "n_hidden": 128,
    "n_latent": 20,
    "n_layers": 2,
    "dropout_rate": 0.1,
    "kl_weight": 0.00005,
    "max_epochs": 80,
    "batch_size": 128,
}


def file_record(path):
    path = Path(path)
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return {"sha256": digest.hexdigest(), "bytes": path.stat().st_size}


def write_json(path, obj):
    """Create, never overwrite, a record with strict finite JSON."""
    with Path(path).open("x") as stream:
        json.dump(obj, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")


def read_json(path):
    return json.loads(Path(path).read_text())


def seal(directory, metadata):
    directory = Path(directory)
    inventory = {
        str(p.relative_to(directory)): file_record(p)
        for p in sorted(directory.rglob("*"))
        if p.is_file() and p != directory / "receipt.json"
    }
    write_json(directory / "receipt.json", {"files": inventory, **metadata})


def verify_seal(directory):
    directory = Path(directory)
    record = read_json(directory / "receipt.json")
    actual = {
        str(p.relative_to(directory)): file_record(p)
        for p in sorted(directory.rglob("*"))
        if p.is_file() and p != directory / "receipt.json"
    }
    if actual != record["files"]:
        raise ValueError(f"Sealed output changed: {directory}")
    return record


def backend_identity(root):
    root = Path(root)
    manifest = read_json(root / "source_provenance.json")
    if manifest["commit"] != SCGEN_COMMIT:
        raise ValueError("Unexpected scGen commit")
    records = {}
    for item in manifest["files"]:
        path = root / item["path"]
        data = path.read_bytes()
        blob = hashlib.sha1(b"blob " + str(len(data)).encode() + b"\0" + data).hexdigest()
        if blob != item["git_blob_sha"]:
            raise ValueError(f"Upstream source changed: {path}")
        records[item["path"]] = file_record(path)
    return {"commit": manifest["commit"], "files": records}


def runtime_identity():
    packages = ["numpy", "pandas", "scipy", "anndata", "h5py", "scvi-tools", "torch", "lightning"]
    return {name: version(name) for name in packages}


def build_splits(obs, *, population, cells_per_group, seed, expected_donors=None):
    """Freeze expression-independent, ID-stable training and full test rosters."""
    required = ["sample", "donor", "condition", "cell_type", "demuxlet_multiplets"]
    if not set(required).issubset(obs) or not obs.index.is_unique or obs.index.hasnans:
        raise ValueError("Unique cell IDs and complete design columns are required")
    if (
        isinstance(cells_per_group, bool)
        or not isinstance(cells_per_group, int)
        or cells_per_group < 1
    ):
        raise ValueError("cells_per_group must be a positive integer")
    selected = obs.loc[
        obs["sample"].isin(["2.1", "2.2"])
        & obs["demuxlet_multiplets"].eq("singlet")
        & obs["cell_type"].eq(population),
        required,
    ].copy()
    if selected.empty or selected[required].isna().any().any():
        raise ValueError("Selected design metadata are absent or missing")
    selected["donor"] = selected["donor"].astype(str)
    if selected["donor"].str.lower().isin(["", "nan", "none", "unknown"]).any():
        raise ValueError("Missing donor identity")
    expected_condition = selected["sample"].map({"2.1": "ctrl", "2.2": "stim"}).astype(str)
    if not np.array_equal(expected_condition, selected["condition"].astype(str)):
        raise ValueError("Capture/condition mapping differs from the frozen design")
    donors = sorted(selected["donor"].unique())
    if len(donors) < 3 or (expected_donors is not None and donors != sorted(expected_donors)):
        raise ValueError("Incomplete planned donor roster")
    groups, sampled = {}, {}
    for donor in donors:
        for condition in ["ctrl", "stim"]:
            ids = sorted(
                selected.index[
                    selected["donor"].eq(donor) & selected["condition"].eq(condition)
                ].astype(str)
            )
            if len(ids) < cells_per_group:
                raise ValueError(f"Insufficient cells for {donor}/{condition}: {len(ids)}")
            groups[(donor, condition)] = ids
            ranked = sorted(
                ids, key=lambda x: (hashlib.sha256(f"{seed}\0{x}".encode()).hexdigest(), x)
            )
            sampled[(donor, condition)] = ranked[:cells_per_group]
    folds = []
    for index, donor in enumerate(donors):
        training_donors = [d for d in donors if d != donor]
        training = [
            {"cell_id": cell, "donor": d, "condition": condition}
            for d in training_donors
            for condition in ["ctrl", "stim"]
            for cell in sampled[(d, condition)]
        ]
        folds.append(
            {
                "id": f"fold_{index + 1:02d}",
                "held_out_donor": donor,
                "training_donors": training_donors,
                "training": training,
                "control_ids": groups[(donor, "ctrl")],
                "stimulated_ids": groups[(donor, "stim")],
                "seed": seed + index,
            }
        )
    return folds


def normalize_counts(counts, target=10000):
    """Normalize by every measured gene before any training-only selection."""
    matrix = sparse.csr_matrix(counts, dtype=np.float64, copy=True)
    matrix.sum_duplicates()
    if (
        not np.isfinite(matrix.data).all()
        or (matrix.data < 0).any()
        or not np.equal(matrix.data, np.floor(matrix.data)).all()
    ):
        raise ValueError("The selected layer must contain finite, nonnegative integer counts")
    totals = np.asarray(matrix.sum(axis=1)).ravel()
    if not np.isfinite(totals).all() or (totals <= 0).any():
        raise ValueError("Empty/nonfinite cell libraries cannot be normalized")
    matrix = matrix.multiply((target / totals)[:, None]).tocsr()
    matrix.data = np.log1p(matrix.data)
    return matrix


def read_normalized(path, cell_ids, target):
    """Read only the explicitly requested rows from the stored sparse layer."""
    with h5py.File(path, "r") as handle:
        obs, var = read_elem(handle["obs"]), read_elem(handle["var"])
        positions = obs.index.get_indexer(cell_ids)
        if (positions < 0).any() or len(set(cell_ids)) != len(cell_ids):
            raise ValueError("Absent/duplicate requested cell IDs")
        if not var.index.is_unique or var.index.hasnans:
            raise ValueError("Unique measured gene identifiers are required")
        counts = sparse_dataset(handle["layers"]["counts"])[positions]
    return normalize_counts(counts, target), var.index.to_numpy(dtype=str)


def select_genes(training, names, n_genes):
    means = np.asarray(training.mean(axis=0)).ravel()
    variances = np.maximum(np.asarray(training.power(2).mean(axis=0)).ravel() - means**2, 0)
    eligible = np.flatnonzero(variances > 0)
    if len(eligible) < n_genes:
        raise ValueError("Too few variable genes in training cells")
    ranked = sorted(eligible, key=lambda i: (-variances[i], str(names[i])))[:n_genes]
    columns = np.sort(ranked)
    return columns, variances[columns]


def donor_response(training, obs, donors):
    """Mean of donor deltas, never the difference between unequal pooled means."""
    responses = []
    for donor in donors:
        masks = [obs["donor"].eq(donor) & obs["condition"].eq(c) for c in ["ctrl", "stim"]]
        if not all(mask.any() for mask in masks):
            raise ValueError(f"Missing training condition for {donor}")
        means = [np.asarray(training[mask], dtype=np.float64).mean(axis=0) for mask in masks]
        responses.append(means[1] - means[0])
    responses = np.vstack(responses)
    return responses.mean(axis=0), responses


def bridge_posterior_keys(model):
    """Alias the actual native tensors for the pinned scvi 1.4 latent reader."""
    native = model.module.inference

    @wraps(native)
    def inference(*args, **kwargs):
        outputs = native(*args, **kwargs)
        if "qzm" in outputs or "qzv" in outputs:
            raise ValueError("Unexpected native posterior keys; re-audit the bridge")
        return dict(outputs, qzm=outputs["qz_m"], qzv=outputs["qz_v"])

    model.module.inference = inference
    return model


def predict_native(model, query, seed, population):
    import torch

    np.random.seed(seed)
    torch.manual_seed(seed)
    model.module.eval()
    with torch.no_grad():
        prediction, delta = model.predict(
            ctrl_key="ctrl",
            stim_key="stim",
            adata_to_predict=query,
            restrict_arithmetic_to={"cell_type": [population]},
        )
    return np.asarray(prediction.X), delta


def fit_scgen(training, query, settings, seed, output):
    """Call the actual author model and check its native arithmetic and reload."""
    import scgen
    import scvi
    import torch

    if version("scvi-tools") != "1.4.0.post1" or scgen.__version__ != "2.1.1":
        raise ValueError("This compatibility bridge is audited for scGen 2.1.1 / scvi 1.4.0.post1")
    torch.set_num_threads(1)
    scvi.settings.seed = seed
    scgen.SCGEN.setup_anndata(training, batch_key="condition", labels_key="cell_type")
    model = bridge_posterior_keys(
        scgen.SCGEN(
            training,
            **{
                key: settings[key]
                for key in ["n_hidden", "n_latent", "n_layers", "dropout_rate", "kl_weight"]
            },
        )
    )
    model.train(
        max_epochs=settings["max_epochs"],
        batch_size=settings["batch_size"],
        accelerator="cpu",
        devices=1,
        train_size=1.0,
        validation_size=0.0,
        early_stopping=False,
        enable_progress_bar=False,
        logger=None,
        enable_checkpointing=False,
        deterministic=True,
        benchmark=False,
    )
    predicted, delta = predict_native(model, query, seed + 100, settings["population"])
    if not np.isfinite(predicted).all():
        raise ValueError("Native scGen predictions are nonfinite")
    # Independent calls to the actual encoder/decoder, not to model.predict.
    with torch.no_grad():
        latents = []
        for start in range(0, query.n_obs, scvi.settings.batch_size):
            values = torch.tensor(query.X[start : start + scvi.settings.batch_size])
            latents.append(model.module.z_encoder(values)[0].cpu().numpy())
        latent = np.vstack(latents)
        manual = model.module.generative(torch.tensor(latent + delta))["px"].cpu().numpy()
    np.testing.assert_array_equal(manual, predicted)
    model_path = output / "model"
    model.save(str(model_path), save_anndata=False)
    for name, values in model.history.items():
        values.to_csv(output / f"history_{name}.csv", float_format="%.17g")
    restored = scgen.SCGEN.load(str(model_path), adata=training, accelerator="cpu", device=1)
    restored = bridge_posterior_keys(restored)
    replay, replay_delta = predict_native(restored, query, seed + 100, settings["population"])
    np.testing.assert_array_equal(replay, predicted)
    np.testing.assert_array_equal(replay_delta, delta)
    np.savez_compressed(output / "native_prediction.npz", values=predicted, latent_delta=delta)
    return predicted.astype(np.float64).mean(axis=0), {
        "native_encoder_decoder_exact": True,
        "checkpoint_replay_exact": True,
        "epochs": int(model.trainer.current_epoch),
        "history_keys": sorted(model.history),
        "backend": str(Path(scgen.__file__).resolve()),
    }


def prepare(input_path, backend_root, output):
    input_path, backend_root, output = (
        Path(p).resolve() for p in [input_path, backend_root, output]
    )
    if output.exists():
        raise FileExistsError("Preparation requires a new output directory")
    source = file_record(input_path)
    if source["sha256"] != SOURCE_SHA:
        raise ValueError("Input differs from the previously audited Kang source")
    with h5py.File(input_path, "r") as handle:
        obs = read_elem(handle["obs"])
    folds = build_splits(
        obs,
        population=SETTINGS["population"],
        cells_per_group=SETTINGS["training_cells_per_donor_condition"],
        seed=SETTINGS["seed"],
        expected_donors=DONORS,
    )
    protocol = {
        "schema": "kang-q16-development-v1",
        "settings": SETTINGS,
        "folds": folds,
        "input_path": str(input_path),
        "source": source,
        "backend_root": str(backend_root),
        "backend": backend_identity(backend_root),
        "runtime": runtime_identity(),
        "script": file_record(__file__),
        "methods": METHODS,
        "scientific_validation": "NOT_EVALUATED",
        "target": "donor mean log1p(CP10K) stimulation minus control; float32 cells, float64 means",
        "data_role": "development; Kang was used in scGen's original research",
        "training_exposure": "from scratch; seven donor rosters per fold; no evaluation-donor fitting/adaptation",
        "uncertainty": "not estimated; shared captures and overlapping training sets",
    }
    output.mkdir(parents=True)
    write_json(output / "protocol.json", protocol)
    write_json(output / "protocol_receipt.json", file_record(output / "protocol.json"))
    print(f"Prepared {len(folds)} donor folds before reading expression", flush=True)


def load_protocol(output, *, for_execution=False):
    output = Path(output)
    if file_record(output / "protocol.json") != read_json(output / "protocol_receipt.json"):
        raise ValueError("Frozen protocol changed")
    protocol = read_json(output / "protocol.json")
    if for_execution:
        if file_record(protocol["input_path"]) != protocol["source"]:
            raise ValueError("Input changed since preparation")
        if file_record(__file__) != protocol["script"] or runtime_identity() != protocol["runtime"]:
            raise ValueError("Code/runtime changed; use a new output directory")
    return protocol


def fit_fold(protocol, fold, output):
    output.mkdir(parents=True)
    settings = protocol["settings"]
    training_obs = pd.DataFrame(fold["training"]).set_index("cell_id")
    training_obs["cell_type"] = settings["population"]
    train, names = read_normalized(
        protocol["input_path"], training_obs.index.tolist(), settings["library_target"]
    )
    columns, variances = select_genes(train, names, settings["n_genes"])
    train = train[:, columns].toarray().astype(np.float32)
    names = names[columns]
    query, all_names = read_normalized(
        protocol["input_path"], fold["control_ids"], settings["library_target"]
    )
    if not np.array_equal(all_names[columns], names):
        raise ValueError("Gene order changed")
    query = query[:, columns].toarray().astype(np.float32)
    control_mean = query.astype(np.float64).mean(axis=0)
    average, responses = donor_response(train, training_obs, fold["training_donors"])
    top = sorted(range(len(names)), key=lambda i: (-abs(average[i]), names[i]))[
        : settings["n_response_genes"]
    ]
    panel = np.zeros(len(names), dtype=bool)
    panel[top] = True
    pd.DataFrame({"gene": names, "training_variance": variances, "response_panel": panel}).to_csv(
        output / "gene_selection.tsv", sep="\t", index=False, float_format="%.17g"
    )
    np.savez_compressed(
        output / "training_summary.npz",
        donor_responses=responses,
        training_donors=np.array(fold["training_donors"]),
    )
    training = AnnData(train, obs=training_obs, var=pd.DataFrame(index=names))
    query_obs = pd.DataFrame(
        {"condition": "ctrl", "cell_type": settings["population"]}, index=fold["control_ids"]
    )
    query_data = AnnData(query, obs=query_obs, var=pd.DataFrame(index=names))
    predictions = [np.zeros(len(names)), average]
    status = {"no_change": "completed", "training_donor_mean": "completed"}
    details = {}
    try:
        predicted_mean, details = fit_scgen(training, query_data, settings, fold["seed"], output)
        predictions.append(predicted_mean - control_mean)
        status["scgen_bridged"] = "completed"
    except Exception as exc:
        predictions.append(np.full(len(names), np.nan))
        status["scgen_bridged"] = "failed"
        details = {"error": str(exc), "error_type": type(exc).__name__}
        (output / "scgen_error.txt").write_text(traceback.format_exc())
    np.savez_compressed(
        output / "predictions.npz",
        genes=names,
        responses=np.vstack(predictions),
        response_panel=panel,
        control_mean=control_mean,
        methods=np.array(METHODS),
    )
    seal(
        output,
        {
            "fold_id": fold["id"],
            "donor": fold["held_out_donor"],
            "status": status,
            "details": details,
        },
    )


def fit(output):
    output = Path(output)
    protocol = load_protocol(output, for_execution=True)
    if backend_identity(protocol["backend_root"]) != protocol["backend"]:
        raise ValueError("Backend source changed")
    sys.path.insert(0, protocol["backend_root"])
    import scgen

    if Path(scgen.__file__).resolve().parent != Path(protocol["backend_root"]) / "scgen":
        raise ValueError("An unrelated scGen package was imported")
    completed = {}
    for fold in protocol["folds"]:
        directory = output / "fits" / fold["id"]
        if directory.exists():
            verify_seal(directory)
            print(f"Reused {fold['id']} donor {fold['held_out_donor']}", flush=True)
        else:
            print(f"Fitting {fold['id']} donor {fold['held_out_donor']}", flush=True)
            fit_fold(protocol, fold, directory)
        completed[fold["id"]] = file_record(directory / "receipt.json")
    if (
        file_record(protocol["input_path"]) != protocol["source"]
        or backend_identity(protocol["backend_root"]) != protocol["backend"]
    ):
        raise ValueError("Input/backend drift during fitting")
    manifest = {"protocol": file_record(output / "protocol.json"), "folds": completed}
    path = output / "predictions_sealed.json"
    if path.exists():
        if read_json(path) != manifest:
            raise ValueError("Prediction manifest changed")
    else:
        write_json(path, manifest)


def verify_predictions(output, protocol):
    output = Path(output)
    manifest = read_json(output / "predictions_sealed.json")
    expected = {fold["id"] for fold in protocol["folds"]}
    if set(manifest["folds"]) != expected or manifest["protocol"] != file_record(
        output / "protocol.json"
    ):
        raise ValueError("Incomplete or mismatched frozen predictions")
    for fold in protocol["folds"]:
        directory = output / "fits" / fold["id"]
        record = verify_seal(directory)
        if record["fold_id"] != fold["id"] or record["donor"] != fold["held_out_donor"]:
            raise ValueError("Fold identity mismatch")
        if file_record(directory / "receipt.json") != manifest["folds"][fold["id"]]:
            raise ValueError("Fold receipt changed")
    return manifest


def response_metrics(predicted, observed):
    predicted, observed = np.asarray(predicted, dtype=float), np.asarray(observed, dtype=float)
    if predicted.ndim != 1 or predicted.shape != observed.shape or not len(observed):
        raise ValueError("Nonempty aligned response vectors required")
    if not np.isfinite(observed).all():
        raise ValueError("Nonfinite observed response")
    if not np.isfinite(predicted).all():
        return [(name, np.nan, "missing_prediction") for name in ["rmse", "mae", "signed_spearman"]]
    errors = predicted - observed
    values = [
        ("rmse", float(np.sqrt(np.mean(errors**2))), "ok"),
        ("mae", float(np.mean(np.abs(errors))), "ok"),
    ]
    if np.ptp(predicted) == 0 or np.ptp(observed) == 0:
        values.append(("signed_spearman", np.nan, "constant_vector"))
    else:
        values.append(
            ("signed_spearman", float(stats.spearmanr(predicted, observed).statistic), "ok")
        )
    return values


def evaluate(output):
    output = Path(output)
    protocol = load_protocol(output, for_execution=True)
    verify_predictions(output, protocol)
    destination = output / "evaluation"
    if destination.exists():
        verify_seal(destination)
        print("Reused sealed evaluation", flush=True)
        return
    destination.mkdir()
    rows = []
    for fold in protocol["folds"]:
        directory = output / "fits" / fold["id"]
        with np.load(directory / "predictions.npz", allow_pickle=False) as saved:
            genes, predictions = saved["genes"], saved["responses"]
            response_panel, stored_control = saved["response_panel"], saved["control_mean"]
            if saved["methods"].tolist() != METHODS:
                raise ValueError("Candidate roster changed")
        observed_means = []
        for ids in [fold["control_ids"], fold["stimulated_ids"]]:
            matrix, names = read_normalized(
                protocol["input_path"], ids, protocol["settings"]["library_target"]
            )
            positions = pd.Index(names).get_indexer(genes)
            if (positions < 0).any():
                raise ValueError("A frozen target gene is absent")
            values = matrix[:, positions].toarray().astype(np.float32)
            observed_means.append(values.astype(np.float64).mean(axis=0))
        np.testing.assert_array_equal(observed_means[0], stored_control)
        observed = observed_means[1] - observed_means[0]
        np.savez_compressed(
            destination / f"{fold['id']}_reference.npz",
            genes=genes,
            response=observed,
            control_mean=observed_means[0],
            stimulated_mean=observed_means[1],
        )
        for method, predicted in zip(METHODS, predictions):
            for panel_name, panel in [
                ("all_training_genes", np.ones(len(genes), dtype=bool)),
                ("training_response_top100", response_panel),
            ]:
                for metric, value, status in response_metrics(predicted[panel], observed[panel]):
                    rows.append(
                        {
                            "fold": fold["id"],
                            "donor": fold["held_out_donor"],
                            "method": method,
                            "panel": panel_name,
                            "metric": metric,
                            "value": value,
                            "status": status,
                            "n_genes_planned": int(panel.sum()),
                            "n_control_cells": len(fold["control_ids"]),
                            "n_stimulated_cells": len(fold["stimulated_ids"]),
                        }
                    )
    metrics = pd.DataFrame(rows)
    metrics.to_csv(destination / "donor_metrics.tsv", sep="\t", index=False, float_format="%.17g")
    summary = []
    for (method, panel, metric), group in metrics.groupby(
        ["method", "panel", "metric"], sort=False
    ):
        available = group["status"].eq("ok")
        summary.append(
            {
                "method": method,
                "panel": panel,
                "metric": metric,
                "n_donors_planned": len(protocol["folds"]),
                "n_donors_evaluable": int(available.sum()),
                "mean": float(group["value"].mean()) if available.all() else np.nan,
                "status": "ok" if available.all() else "incomplete_or_undefined",
            }
        )
    summary = pd.DataFrame(summary)
    summary.to_csv(destination / "summary.tsv", sep="\t", index=False, float_format="%.17g")
    report = [
        "# Q16 Kang development pilot",
        "",
        "Eight held-out donors; CD4 T cells; response errors on log1p(CP10K).",
        "All predictions were sealed before response scoring. Smaller RMSE/MAE is better.",
        "",
        "| Candidate | Panel | RMSE | MAE | Signed Spearman |",
        "| --- | --- | ---: | ---: | ---: |",
    ]
    for method in METHODS:
        for panel in ["all_training_genes", "training_response_top100"]:
            selected = summary.loc[summary.method.eq(method) & summary.panel.eq(panel)].set_index(
                "metric"
            )
            values = [selected.loc[key, "mean"] for key in ["rmse", "mae", "signed_spearman"]]
            cells = ["NA" if pd.isna(value) else f"{value:.6f}" for value in values]
            report.append(f"| {method} | {panel} | " + " | ".join(cells) + " |")
    report.extend(
        [
            "",
            "Equal-donor descriptive means; no automatic method selection or independent-run confidence intervals.",
            "Constant zero-response correlations are undefined and remain NA. Failed candidates remain in all denominators.",
            "",
            "Scientific validation: **NOT_EVALUATED**. This known-stimulus development experiment shares one capture per",
            "condition and overlapping training folds. It is not an external cohort, unseen-perturbation or ADC benchmark.",
            "scGen uses the documented posterior-key compatibility bridge; no pretrained weights or held-out-donor fitting.",
        ]
    )
    (destination / "report.md").write_text("\n".join(report) + "\n")
    if file_record(protocol["input_path"]) != protocol["source"]:
        raise ValueError("Input drift during evaluation")
    verify_predictions(output, protocol)
    seal(
        destination,
        {
            "predictions": file_record(output / "predictions_sealed.json"),
            "scientific_validation": "NOT_EVALUATED",
        },
    )
    print(summary.to_string(index=False), flush=True)


def verify(output):
    output = Path(output)
    protocol = load_protocol(output)
    verify_predictions(output, protocol)
    evaluation = verify_seal(output / "evaluation")
    if evaluation["predictions"] != file_record(output / "predictions_sealed.json"):
        raise ValueError("Evaluation/prediction binding changed")
    print(
        f"Verified {len(protocol['folds'])} folds, frozen predictions and separate evaluation",
        flush=True,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["prepare", "fit", "evaluate", "verify"])
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--input", type=Path)
    parser.add_argument("--backend-root", type=Path)
    args = parser.parse_args()
    if args.stage == "prepare":
        if args.input is None or args.backend_root is None:
            parser.error("prepare requires --input and --backend-root")
        prepare(args.input, args.backend_root, args.output)
    else:
        {"fit": fit, "evaluate": evaluate, "verify": verify}[args.stage](args.output)


if __name__ == "__main__":
    main()
