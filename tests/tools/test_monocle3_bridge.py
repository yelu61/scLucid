"""Monocle3 bridge contracts; synthetic protocol fixtures plus opt-in real R runs."""

import json
import os
import shutil
import subprocess
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse
from scipy.io import mmread

from scLucid.tools.trajectory import monocle3 as bridge


def dataset():
    rng = np.random.default_rng(42)
    counts = rng.poisson(4, (30, 12)).astype(float)
    result = ad.AnnData(
        X=np.full_like(counts, -9),
        obs=pd.DataFrame(
            {"sample": ["NA", "s / 2", "s3"] * 10, "patient": ["患者一", "p2", "p3"] * 10},
            index=["NA", "Y_1", 'cell / "three"', *[f"cell{i}" for i in range(3, 30)]],
        ),
        var=pd.DataFrame(index=["NA", *[f"gene{i}" for i in range(1, 12)]]),
        layers={"counts": sparse.csr_matrix(counts)},
    )
    result.uns["preserved"] = {"nested": [1, 2]}
    return result


def arguments(source, tmp_path):
    config = bridge.monocle3_parameters()
    config.update(num_dim=4, umap_n_neighbors=5, cluster_k=5, graph_nn_k=5, ncenter=5)
    return dict(
        layer="counts",
        genes=source.var_names.tolist(),
        root_cells=[source.obs_names[0]],
        sample_key="sample",
        unit_key="patient",
        expression_provenance="synthetic integer counts",
        root_provenance="declared synthetic endpoint",
        population_provenance="all synthetic cells",
        config=config,
        random_state=42,
        output_dir=tmp_path / "run",
    )


def protocol_outputs(run_dir, parameters, *, unreachable=False):
    """Known chain distances exercise collector independently of R fitting."""
    cells = pd.read_csv(run_dir / "inputs/cells.tsv", sep="\t", keep_default_na=False)
    ids = cells.backend_cell_id.tolist()
    n = len(ids)
    ptime = np.arange(n, dtype=float)
    if unreachable:
        ptime[n // 2 :] = np.inf
    native = run_dir / "native"
    pd.DataFrame(
        {
            "cell_id": ids,
            "dim1": np.arange(n),
            "dim2": np.zeros(n),
            "cluster": "1",
            "partition": ["1"] * (n // 2) + (["2"] if unreachable else ["1"]) * (n - n // 2),
            "pseudotime": ptime,
            "closest_principal_node": ["Y_1"] * (n // 2) + ["Y_2"] * (n - n // 2),
        }
    ).to_csv(native / "cells.csv", index=False)
    pd.DataFrame({"node_id": ["Y_1", "Y_2"], "dim1": [0.0, n - 1.0], "dim2": [0.0, 0.0]}).to_csv(
        native / "nodes.csv", index=False
    )
    node_edges = [] if unreachable else [("Y_1", "Y_2", 1.0, n - 1.0)]
    pd.DataFrame(
        node_edges, columns=["source", "target", "native_weight", "euclidean_length"]
    ).to_csv(native / "edges.csv", index=False)
    projected = [
        (ids[i], ids[i + 1], 1.0) for i in range(n - 1) if not (unreachable and i == n // 2 - 1)
    ]
    projected += [("Y_1", ids[0], 0.0), ("Y_2", ids[-1], 0.0)]
    pd.DataFrame(projected, columns=["source", "target", "weight"]).to_csv(
        native / "projected_edges.csv", index=False
    )
    (native / "roots.json").write_text(
        json.dumps(
            {
                "requested_root_cells": parameters["backend_root_cells"],
                "root_principal_nodes": ["Y_1"],
                "effective_root_anchor_cells": ids[:1],
            }
        )
    )
    (native / "audit.json").write_text(
        json.dumps(
            {
                "method": "R_monocle3",
                "config": parameters["config"],
                "random_state": parameters["random_state"],
                "n_cells": n,
                "n_genes": len(parameters["genes"]),
                "n_finite_pseudotime": int(np.isfinite(ptime).sum()),
                "scientific_validation": "NOT_EVALUATED",
            }
        )
    )
    (native / "native_archive").mkdir()
    (native / "native_archive/cds_object.rds").write_bytes(
        b"controlled protocol fixture, not an R model"
    )


@pytest.fixture
def fake_runtime(monkeypatch):
    calls = []

    def execute(**kwargs):
        calls.append(kwargs)
        path = Path(kwargs["output_dir"])
        (path / "inputs").mkdir(parents=True)
        (path / "native").mkdir()
        kwargs["prepare"](path)
        protocol_outputs(path, kwargs["parameters"])
        return {"run_dir": path, "manifest": {}, **kwargs["collect"](path)}

    monkeypatch.setattr(bridge, "execute_trajectory", execute)
    return calls


def test_source_selection_id_restoration_and_input_immutability(tmp_path, fake_runtime):
    source = dataset()
    before = source.copy()
    kwargs = arguments(source, tmp_path)
    kwargs["genes"] = kwargs["genes"][::-1]
    result = bridge.run_monocle3_trajectory(source, **kwargs)
    assert result["cells"].cell_id.tolist() == source.obs_names.tolist()
    assert result["cells"]["sample"].tolist() == source.obs["sample"].tolist()
    assert result["cells"]["unit"].tolist() == source.obs["patient"].tolist()
    assert result["roots"]["requested_root_cells"] == ["NA"]
    assert result["roots"]["effective_root_anchor_cells"] == ["NA"]
    assert result["cells"].pseudotime.tolist() == list(range(30))
    assert set(result["projected_edges"].source_kind) == {"cell", "principal_node"}
    assert fake_runtime[0]["parameters"]["layer"] == "counts"
    assert result["coverage"].n_cells.tolist() == [10, 10, 10]
    assert set(result["coverage"].status) == {"measured"}
    np.testing.assert_array_equal(source.X, before.X)
    np.testing.assert_array_equal(
        source.layers["counts"].toarray(), before.layers["counts"].toarray()
    )
    pd.testing.assert_frame_equal(source.obs, before.obs)
    pd.testing.assert_frame_equal(source.var, before.var)
    assert source.uns == before.uns
    staged = mmread(result["run_dir"] / "inputs/matrix.mtx").toarray()
    np.testing.assert_array_equal(staged.T, source.layers["counts"].toarray()[:, ::-1])
    gene_map = pd.read_csv(result["run_dir"] / "inputs/genes.tsv", sep="\t", keep_default_na=False)
    assert gene_map.gene_id.tolist() == kwargs["genes"]


def test_requested_root_is_not_forced_to_native_anchor_time_zero(tmp_path, fake_runtime):
    source = dataset()
    kwargs = arguments(source, tmp_path)
    kwargs["root_cells"] = ["Y_1"]
    result = bridge.run_monocle3_trajectory(source, **kwargs)
    assert result["cells"].set_index("cell_id").loc["Y_1", "pseudotime"] == 1
    assert result["roots"]["requested_root_cells"] == ["Y_1"]
    assert result["roots"]["effective_root_anchor_cells"] == ["NA"]


@pytest.mark.parametrize(
    "fault",
    [
        "negative",
        "fractional",
        "nan",
        "zero_library",
        "constant_gene",
        "duplicate_cells",
        "duplicate_genes",
        "missing_sample",
        "sample_two_units",
        "unknown_gene",
        "unknown_root",
        "truthy_seed",
        "missing_provenance",
        "absent_layer",
    ],
)
def test_bad_inputs_fail_before_runtime(tmp_path, monkeypatch, fault):
    source = dataset()
    kwargs = arguments(source, tmp_path)
    matrix = source.layers["counts"].toarray()
    if fault == "negative":
        matrix[0, 0] = -1
    elif fault == "fractional":
        matrix[0, 0] = 1.1
    elif fault == "nan":
        matrix[0, 0] = np.nan
    elif fault == "zero_library":
        matrix[0] = 0
    elif fault == "constant_gene":
        matrix[:, 0] = 1
    elif fault == "duplicate_cells":
        source.obs_names = ["same"] * source.n_obs
    elif fault == "duplicate_genes":
        source.var_names = ["same"] * source.n_vars
    elif fault == "missing_sample":
        source.obs.loc[source.obs_names[0], "sample"] = None
    elif fault == "sample_two_units":
        source.obs.loc[source.obs_names[0], "patient"] = "another"
    elif fault == "unknown_gene":
        kwargs["genes"] = ["missing"]
    elif fault == "unknown_root":
        kwargs["root_cells"] = ["missing"]
    elif fault == "truthy_seed":
        kwargs["random_state"] = True
    elif fault == "missing_provenance":
        kwargs["root_provenance"] = ""
    else:
        kwargs["layer"] = "missing"
    source.layers["counts"] = sparse.csr_matrix(matrix)
    monkeypatch.setattr(
        bridge, "execute_trajectory", lambda **kwargs: pytest.fail("invalid source reached runtime")
    )
    with pytest.raises(ValueError):
        bridge.run_monocle3_trajectory(source, **kwargs)
    assert not kwargs["output_dir"].exists()


@pytest.mark.parametrize(
    "change",
    [
        {"extra": 1},
        {"scaling": "False"},
        {"num_dim": True},
        {"umap_min_dist": -1},
        {"cluster_method": "louvain"},
        {"graph_eps": np.inf},
        {"norm_method": "none"},
    ],
)
def test_config_is_exact_strict_and_detached(change):
    config = bridge.monocle3_parameters()
    with pytest.raises(ValueError):
        bridge.validate_monocle3_config(config | change)
    returned = bridge.validate_monocle3_config(config)
    returned["num_dim"] = 3
    assert config["num_dim"] == 15
    with pytest.raises(ValueError):
        bridge.validate_monocle3_config({})


@pytest.mark.parametrize(
    "fault",
    [
        "wrong_cell",
        "duplicate_cell",
        "bad_edge",
        "negative_weight",
        "wrong_pseudotime",
        "wrong_root",
        "nonfinite_embedding",
    ],
)
def test_collector_rejects_backend_integrity_failures(tmp_path, monkeypatch, fault):
    def execute(**kwargs):
        path = Path(kwargs["output_dir"])
        (path / "inputs").mkdir(parents=True)
        (path / "native").mkdir()
        kwargs["prepare"](path)
        protocol_outputs(path, kwargs["parameters"])
        cells = pd.read_csv(path / "native/cells.csv")
        edges = pd.read_csv(path / "native/projected_edges.csv")
        if fault == "wrong_cell":
            cells.loc[0, "cell_id"] = "alien"
        elif fault == "duplicate_cell":
            cells.loc[0, "cell_id"] = cells.loc[1, "cell_id"]
        elif fault == "bad_edge":
            edges.loc[0, "target"] = "alien"
        elif fault == "negative_weight":
            edges.loc[0, "weight"] = -1
        elif fault == "wrong_pseudotime":
            cells.loc[1, "pseudotime"] = 123
        elif fault == "wrong_root":
            roots = json.loads((path / "native/roots.json").read_text())
            roots["effective_root_anchor_cells"] = ["alien"]
            (path / "native/roots.json").write_text(json.dumps(roots))
        else:
            cells["dim1"] = cells["dim1"].astype(float)
            cells.loc[0, "dim1"] = np.inf
        cells.to_csv(path / "native/cells.csv", index=False)
        edges.to_csv(path / "native/projected_edges.csv", index=False)
        return kwargs["collect"](path)

    monkeypatch.setattr(bridge, "execute_trajectory", execute)
    source = dataset()
    with pytest.raises(ValueError):
        bridge.run_monocle3_trajectory(source, **arguments(source, tmp_path))


def test_unreachable_cells_keep_nan_and_explicit_status(tmp_path, monkeypatch):
    def execute(**kwargs):
        path = Path(kwargs["output_dir"])
        (path / "inputs").mkdir(parents=True)
        (path / "native").mkdir()
        kwargs["prepare"](path)
        protocol_outputs(path, kwargs["parameters"], unreachable=True)
        return kwargs["collect"](path)

    monkeypatch.setattr(bridge, "execute_trajectory", execute)
    source = dataset()
    result = bridge.run_monocle3_trajectory(source, **arguments(source, tmp_path))
    assert len(result["cells"]) == 30
    assert result["cells"].pseudotime.isna().sum() == 15
    assert set(result["cells"].pseudotime_status) == {
        "root_connected",
        "unreachable_from_declared_roots",
    }
    assert result["coverage"].n_cells.sum() == 30
    assert result["coverage"].n_defined_pseudotime.sum() == 15
    assert result["coverage"].n_unreachable.sum() == 15
    assert set(result["coverage"].status) == {"partial"}
    another = dataset()
    another.obs["sample"] = ["left"] * 15 + ["right"] * 15
    another.obs["patient"] = ["p1"] * 15 + ["p2"] * 15
    second = bridge.run_monocle3_trajectory(another, **arguments(another, tmp_path / "second"))
    assert second["coverage"].set_index("sample").loc["right", "status"] == "unreachable"
    assert second["coverage"].set_index("sample").loc["right", "n_cells"] == 15


@pytest.mark.integration
@pytest.mark.skipif(
    os.environ.get("SCLUCID_TEST_R_TRAJECTORY") != "1", reason="opt-in installed R Monocle3 backend"
)
def test_real_monocle3_repeat_and_native_archive(tmp_path):
    rng = np.random.default_rng(39121)
    time = np.linspace(0, 1, 200)
    means = np.vstack(
        [1 + 16 * (1 - time) ** 2] * 20
        + [1 + 16 * time**2] * 20
        + [1 + 16 * np.exp(-(((time - 0.5) / 0.2) ** 2))] * 20
        + [1 + 8 * np.sin(np.pi * time) ** 2] * 20
        + [np.full(200, 4.0)] * 20
    )
    counts = rng.poisson(means * np.linspace(0.2, 1.8, 100)[:, None]).T
    source = ad.AnnData(
        X=counts.astype(float),
        obs=pd.DataFrame(
            {"sample": ["NA", "s / 2"] * 100, "patient": ["患者一", "p2"] * 100},
            index=["NA", "Y_1", 'cell "quoted"', *[f"cell / {i}" for i in range(3, 200)]],
        ),
        var=pd.DataFrame(index=["NA", *[f"gene {i}" for i in range(1, 100)]]),
    )
    kwargs = arguments(source, tmp_path)
    kwargs.update(layer=None, config=bridge.monocle3_parameters() | {"use_partition": False})
    first = bridge.run_monocle3_trajectory(source, **kwargs)
    second = bridge.run_monocle3_trajectory(
        source, **(kwargs | {"output_dir": tmp_path / "repeat"})
    )
    pd.testing.assert_frame_equal(first["cells"], second["cells"])
    assert first["cells"].pseudotime.notna().all()
    assert first["audit"]["native_archive_roundtrip"] is True
    assert (first["run_dir"] / "native/native_archive/cds_object.rds").is_file()
    np.testing.assert_array_equal(source.X, counts)
    # ArtifactStore relocates the whole runtime directory; old paths must not
    # be required for the native model or its executable Annoy index.
    from scLucid.tools.trajectory._runtime import read_trajectory_run

    relocated = tmp_path / "cache" / "relocated"
    relocated.parent.mkdir()
    shutil.move(str(first["run_dir"]), relocated)
    assert not first["run_dir"].exists()
    restored = read_trajectory_run(relocated)
    pd.testing.assert_frame_equal(restored["cells"], first["cells"])
    check = subprocess.run(
        [
            "Rscript",
            "--vanilla",
            "-e",
            "x <- monocle3::load_monocle_objects(commandArgs(TRUE)[1]); "
            "set.seed(2016); y <- uwot::umap_transform(SingleCellExperiment::reducedDims(x)$PCA, "
            "model=x@reduce_dim_aux[['UMAP']][['model']][['umap_model']], n_threads=1); "
            "stopifnot(nrow(y)==200L,all(is.finite(y)),all(is.finite(monocle3::pseudotime(x)))); "
            "cat('RELOCATED_NATIVE_MODEL_AND_INDEX_OK')",
            str(relocated / "native/native_archive"),
        ],
        check=True,
        capture_output=True,
        text=True,
        timeout=120,
    )
    assert "RELOCATED_NATIVE_MODEL_AND_INDEX_OK" in check.stdout


@pytest.mark.integration
@pytest.mark.skipif(
    os.environ.get("SCLUCID_TEST_R_TRAJECTORY") != "1", reason="opt-in installed R Monocle3 backend"
)
def test_real_native_partitions_preserve_unreachable_cells(tmp_path):
    rng = np.random.default_rng(18)
    means = np.ones((200, 100))
    means[:100, :50] = np.linspace(10, 30, 100)[:, None]
    means[100:, 50:] = np.linspace(10, 30, 100)[:, None]
    counts = rng.poisson(means).astype(float)
    source = ad.AnnData(
        X=counts,
        obs=pd.DataFrame(
            {"sample": ["s1"] * 100 + ["s2"] * 100, "patient": ["p1"] * 100 + ["p2"] * 100},
            index=[f"c{i}" for i in range(200)],
        ),
        var=pd.DataFrame(index=[f"g{i}" for i in range(100)]),
    )
    kwargs = arguments(source, tmp_path)
    kwargs.update(
        layer=None, config=bridge.monocle3_parameters() | {"ncenter": 10, "graph_nn_k": 8}
    )
    result = bridge.run_monocle3_trajectory(source, **kwargs)
    assert len(result["cells"]) == 200
    assert result["cells"].pseudotime.isna().any()
    assert result["cells"].pseudotime.notna().any()
    assert result["audit"]["graph_components"] > 1
    assert result["coverage"].n_unreachable.sum() == result["cells"].pseudotime.isna().sum()
    assert result["coverage"].n_cells.sum() == 200
    assert result["audit"]["native_archive_roundtrip"] is True
    np.testing.assert_array_equal(source.X, counts)
