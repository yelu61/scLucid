"""Slingshot's real bridge: explicit identity, roots, coverage and native failure."""

import shutil
import subprocess
from copy import deepcopy
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from scLucid.tools.trajectory.slingshot import (
    run_slingshot_trajectory,
    slingshot_parameters,
    validate_slingshot_config,
)


def fixture(branching=False):
    rng = np.random.default_rng(23)
    if branching:
        t = np.r_[np.linspace(0, 1, 40), np.linspace(1.03, 2, 40), np.linspace(1.03, 2, 40)]
        xy = np.c_[t, np.r_[np.zeros(40), t[40:80] - 1, -(t[80:] - 1)]]
        clusters = np.repeat(
            ["root ' region", "fork", "up mid", "up end", "down mid", "down end"], 20
        )
        ends = ["up end", "down end"]
    else:
        t = np.linspace(0, 1, 60)
        xy = np.c_[4 * t, np.zeros(60)]
        clusters = np.repeat(["root ' region", "middle", "terminal"], 20)
        ends = ["terminal"]
    xy += rng.normal(0, 0.02, xy.shape)
    ids = [f"cell {i}; literal" for i in range(len(xy))]
    embedding = pd.DataFrame({"barcode": ids, "PC 1": xy[:, 0], "PC 2": xy[:, 1]})
    metadata = pd.DataFrame(
        {
            "barcode": ids,
            "group": clusters,
            "specimen": "sample A",
            "patient": "unit A",
            "review_note": "synthetic",
        }
    )
    kwargs = dict(
        cell_id="barcode",
        coordinate_columns=["PC 1", "PC 2"],
        cluster_key="group",
        sample_key="specimen",
        unit_key="patient",
        root_region_cells=ids[:10],
        start_cluster="root ' region",
        end_clusters=ends,
        representation_provenance="Synthetic fixed geometry",
        cluster_provenance="Planted labels for engineering checks",
        root_provenance="Predeclared synthetic initial region",
        population_provenance="All generated fixture cells; no biological cohort",
        config=slingshot_parameters(),
        random_state=11,
    )
    return embedding, metadata, kwargs


def test_config_is_complete_independent_and_unknown_keys_fail():
    first = slingshot_parameters()
    assert first["maxit"] == 15 and first["approx_points"] == 100
    first["maxit"] = 1
    assert slingshot_parameters()["maxit"] == 15
    assert validate_slingshot_config(slingshot_parameters()) == slingshot_parameters()
    with pytest.raises(ValueError, match="config|parameter"):
        validate_slingshot_config({**slingshot_parameters(), "invented": True})


@pytest.mark.parametrize(
    "key,value",
    [
        ("maxit", True),
        ("maxit", 0),
        ("shrink", 1.1),
        ("reassign", "False"),
        ("thresh", np.nan),
        ("approx_points", 1),
        ("smoother", "loess"),
        ("dist.method", "other"),
    ],
)
def test_invalid_native_config_is_rejected(key, value):
    with pytest.raises(ValueError):
        validate_slingshot_config({**slingshot_parameters(), key: value})


@pytest.mark.parametrize(
    "bad",
    [
        "wrong_ids",
        "duplicate",
        "unknown_root",
        "wrong_root_region",
        "unknown_end",
        "special_cluster",
        "sample_unit_conflict",
        "nonfinite",
        "alias_collision",
        "missing_provenance",
    ],
)
def test_invalid_input_fails_before_creating_run_directory(tmp_path, bad):
    emb, meta, kwargs = fixture()
    output = tmp_path / "must not exist"
    if bad == "wrong_ids":
        meta.loc[0, "barcode"] = "absent"
    elif bad == "duplicate":
        emb.loc[1, "barcode"] = emb.loc[0, "barcode"]
    elif bad == "unknown_root":
        kwargs["start_cluster"] = "absent"
    elif bad == "wrong_root_region":
        kwargs["root_region_cells"] = [emb.barcode.iloc[-1]]
    elif bad == "unknown_end":
        kwargs["end_clusters"] = ["absent"]
    elif bad == "special_cluster":
        meta.loc[0, "group"] = "-1"
    elif bad == "sample_unit_conflict":
        meta.loc[0, "patient"] = "unit B"
    elif bad == "nonfinite":
        emb.loc[0, "PC 1"] = np.inf
    elif bad == "alias_collision":
        meta["unit"] = "different"
    else:
        kwargs["representation_provenance"] = ""
    before = meta.copy(deep=True)
    with pytest.raises(ValueError):
        run_slingshot_trajectory(emb, meta, output_dir=output, **kwargs)
    assert not output.exists()
    pd.testing.assert_frame_equal(meta, before)


def test_reserved_coordinate_names_fail_before_backend(tmp_path, monkeypatch):
    emb, meta, kwargs = fixture()
    emb = emb.rename(columns={"PC 1": "lineage"})
    kwargs["coordinate_columns"] = ["lineage", "PC 2"]

    def forbidden(**kwargs):
        pytest.fail("reserved result columns reached backend execution")

    monkeypatch.setattr("scLucid.tools.trajectory._runtime.execute_trajectory", forbidden)
    with pytest.raises(ValueError, match="coordinate"):
        run_slingshot_trajectory(emb, meta, output_dir=tmp_path / "reserved", **kwargs)


def test_numeric_declared_canonical_sample_and_unit_fields_are_valid(tmp_path, monkeypatch):
    emb, meta, kwargs = fixture()
    meta = meta.rename(columns={"specimen": "sample", "patient": "unit"})
    meta["sample"] = 17
    meta["unit"] = 23
    kwargs.update(sample_key="sample", unit_key="unit")
    marker = object()
    monkeypatch.setattr(
        "scLucid.tools.trajectory._runtime.execute_trajectory", lambda **kwargs: marker
    )
    assert run_slingshot_trajectory(emb, meta, output_dir=tmp_path / "numeric", **kwargs) is marker


@pytest.mark.parametrize("field", ["cell", "sample", "unit", "cluster"])
@pytest.mark.parametrize("aliases", [(1, 1.0), (0.0, -0.0)])
def test_numerical_identity_aliases_fail_before_backend(tmp_path, monkeypatch, field, aliases):
    emb, meta, kwargs = fixture()
    if field == "cell":
        identifiers = [*aliases, *range(2, len(emb))]
        emb["barcode"] = pd.Series(identifiers, dtype=object)
        meta["barcode"] = pd.Series(identifiers, dtype=object)
        # Reordering must never make equal numerical keys silently choose one row.
        meta["specimen"] = [f"sample {i}" for i in range(len(meta))]
        meta["patient"] = [f"patient {i}" for i in range(len(meta))]
        meta = meta.iloc[::-1].reset_index(drop=True)
        kwargs["root_region_cells"] = [aliases[0]]
    else:
        column = {"sample": "specimen", "unit": "patient", "cluster": "group"}[field]
        meta[column] = pd.Series([aliases[i % 2] for i in range(len(meta))], dtype=object)
        if field == "unit":
            meta["specimen"] = [f"sample {i}" for i in range(len(meta))]
        if field == "cluster":
            kwargs.update(
                start_cluster=aliases[0], end_clusters=[], root_region_cells=[emb.barcode.iloc[0]]
            )
    before = deepcopy((emb, meta, kwargs))

    def forbidden(**kwargs):
        pytest.fail("ambiguous numerical identities reached backend execution")

    monkeypatch.setattr("scLucid.tools.trajectory._runtime.execute_trajectory", forbidden)
    output = tmp_path / "ambiguous"
    with pytest.raises(ValueError, match="duplicate|collid|ambiguous"):
        run_slingshot_trajectory(emb, meta, output_dir=output, **kwargs)
    assert not output.exists()
    pd.testing.assert_frame_equal(emb, before[0])
    pd.testing.assert_frame_equal(meta, before[1])
    assert kwargs == before[2]


@pytest.mark.parametrize("mismatch", ["metadata", "start_cluster", "end_cluster"])
def test_numerical_identity_representation_must_match_declarations(tmp_path, monkeypatch, mismatch):
    emb, meta, kwargs = fixture()
    if mismatch == "metadata":
        emb["barcode"] = np.arange(len(emb), dtype=int)
        meta["barcode"] = np.arange(len(meta), dtype=float)
        kwargs["root_region_cells"] = list(range(10))
    else:
        meta["group"] = np.repeat([1, 2, 3], 20)
        kwargs.update(start_cluster=1, end_clusters=[3])
        if mismatch == "start_cluster":
            kwargs["start_cluster"] = 1.0
        else:
            kwargs["end_clusters"] = [3.0]

    def forbidden(**kwargs):
        pytest.fail("inconsistent ID representations reached backend execution")

    monkeypatch.setattr("scLucid.tools.trajectory._runtime.execute_trajectory", forbidden)
    output = tmp_path / "different representation"
    with pytest.raises(ValueError, match="identit|cluster"):
        run_slingshot_trajectory(emb, meta, output_dir=output, **kwargs)
    assert not output.exists()


@pytest.mark.parametrize("kind", ["integer", "float", "text", "mixed"])
def test_valid_identifiers_reorder_metadata_without_losing_identity(tmp_path, monkeypatch, kind):
    from scLucid.utils._table_io import read_table

    emb, meta, kwargs = fixture()
    identifiers = {
        "integer": list(range(len(emb))),
        "float": [i + 0.5 for i in range(len(emb))],
        "text": [str(i) for i in range(len(emb))],
        "mixed": [i if i % 2 else f"text:{i}" for i in range(len(emb))],
    }[kind]
    emb["barcode"] = pd.Series(identifiers, dtype=object)
    meta["barcode"] = pd.Series(identifiers, dtype=object)
    meta["specimen"] = np.arange(len(meta))
    meta["patient"] = np.arange(len(meta)) + 100
    meta["group"] = np.repeat([1, 2, 3], 20)
    meta = meta.iloc[::-1].reset_index(drop=True)
    kwargs.update(root_region_cells=identifiers[:10], start_cluster=1, end_clusters=[3])
    before = deepcopy((emb, meta, kwargs))

    def prepare_only(**arguments):
        output = Path(arguments["output_dir"])
        (output / "inputs").mkdir(parents=True)
        arguments["prepare"](output)
        return read_table(output / "inputs" / "source_metadata.json")

    monkeypatch.setattr("scLucid.tools.trajectory._runtime.execute_trajectory", prepare_only)
    result = run_slingshot_trajectory(emb, meta, output_dir=tmp_path / "prepared", **kwargs)
    assert result.cell_id.tolist() == [str(value) for value in identifiers]
    assert result.unit.tolist() == [str(i + 100) for i in range(len(emb))]
    assert result.cluster.tolist() == np.repeat(["1", "2", "3"], 20).tolist()
    pd.testing.assert_frame_equal(emb, before[0])
    pd.testing.assert_frame_equal(meta, before[1])
    assert kwargs == before[2]


@pytest.fixture(scope="module")
def rscript():
    executable = shutil.which("Rscript")
    if not executable:
        pytest.skip("Real Slingshot requires installed Rscript")
    probe = subprocess.run(
        [
            executable,
            "-e",
            "stopifnot(requireNamespace('slingshot',quietly=TRUE),requireNamespace('jsonlite',quietly=TRUE),requireNamespace('igraph',quietly=TRUE))",
        ],
        capture_output=True,
        text=True,
    )
    if probe.returncode:
        pytest.skip("Real Slingshot packages are not available: " + probe.stderr[-300:])
    return executable


@pytest.mark.parametrize("branching", [False, True])
def test_real_backend_preserves_full_identity_lineages_na_and_input(tmp_path, rscript, branching):
    from scLucid.tools.trajectory._runtime import read_trajectory_run

    emb, meta, kwargs = fixture(branching)
    if branching:
        meta["specimen"] = np.where(
            meta.group.eq("up end"), "upper terminal sample", "remaining sample"
        )
        meta["patient"] = np.where(meta.group.eq("up end"), "unit U", "unit R")
    meta = meta.iloc[::-1].reset_index(drop=True)
    before = deepcopy((emb, meta, kwargs))
    result = run_slingshot_trajectory(
        emb, meta, output_dir=tmp_path / "R output with spaces", rscript=rscript, **kwargs
    )
    assert result["cells"].cell_id.tolist() == emb.barcode.tolist()
    assert (
        result["cells"].cluster.tolist()
        == before[1].set_index("barcode").loc[emb.barcode, "group"].tolist()
    )
    long = result["cell_lineage"]
    assert len(long) == len(emb) * long.lineage.nunique()
    assert not long.duplicated(["cell_id", "lineage"]).any()
    assert long.pseudotime.isna().equals(long.curve_weight.eq(0))
    assert result["audit"]["convergence_status"] == "not_exposed_by_backend"
    assert result["audit"]["scientific_validation"] == "NOT_EVALUATED"
    assert result["audit"]["root_region_cells"] == kwargs["root_region_cells"]
    assert len(result["audit"]["start_cluster_cells"]) == 20
    assert long.lineage.nunique() == (2 if branching else 1)
    if branching:
        assert long.pseudotime.isna().any()
    coverage = result["coverage"]
    assert len(coverage) == meta.specimen.nunique() * long.lineage.nunique()
    source_sizes = meta.groupby("specimen").size()
    for row in coverage.itertuples():
        assert row.n_cells == source_sizes[row.sample]
        assert row.n_not_assigned == row.n_cells - row.n_native_membership
        assert row.n_defined_pseudotime == row.n_native_membership
    assert coverage.n_defined_pseudotime.sum() == long.pseudotime.notna().sum()
    if branching:
        assert "unassigned" in set(coverage.status)
        assert "partial" in set(coverage.status)
    else:
        assert coverage.status.eq("measured").all()
    assert (Path(result["run_dir"]) / "native" / "slingshot_fit.rds").is_file()
    restored = read_trajectory_run(result["run_dir"])
    for name in [
        "cells",
        "embedding",
        "cell_lineage",
        "lineage_paths",
        "curve_geometry",
        "mst_edges",
        "coverage",
    ]:
        pd.testing.assert_frame_equal(result[name], restored[name])
    assert restored["audit"] == result["audit"]
    assert restored["manifest"]["execution_status"] == "COMPLETED"
    pd.testing.assert_frame_equal(emb, before[0])
    pd.testing.assert_frame_equal(meta, before[1])
    assert kwargs == before[2]


def test_real_backend_failure_is_retained_without_partial_success(tmp_path, rscript):
    from scLucid.tools.trajectory._runtime import read_trajectory_run

    emb, meta, kwargs = fixture()
    emb[["PC 1", "PC 2"]] = 0.0
    output = tmp_path / "singular"
    with pytest.raises(Exception, match="fail|exit|singular|backend|Rscript"):
        run_slingshot_trajectory(emb, meta, output_dir=output, rscript=rscript, **kwargs)
    assert output.is_dir()
    assert (output / "inputs" / "embedding.csv").is_file()
    assert not (output / "native" / "slingshot_fit.rds").exists()
    assert "singular" in (output / "stderr.log").read_text()
    with pytest.raises(ValueError, match="FAILED|complete"):
        read_trajectory_run(output)
