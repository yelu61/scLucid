"""Legacy CLI protocol fixtures, not validation of an installed CellPhoneDB backend."""

import hashlib
import json
import subprocess
import sys
from copy import deepcopy
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

import scLucid.tools.cellphonedb as cpdb


def data():
    result = ad.AnnData(
        X=np.array([[1.0, 0.0], [2.0, 1.0], [0.0, 2.0], [1.0, 3.0]]),
        obs=pd.DataFrame(
            {"type": ["T", "T", "B", "B"], "sample": ["s1", "s1", "s2", "s2"]},
            index=["c1", "c2", "c3", "c4"],
        ),
        var=pd.DataFrame(index=["GENE1", "GENE2"]),
    )
    result.layers["normalized"] = sparse.csr_matrix(result.X * 2)
    result.raw = ad.AnnData(
        X=np.full((4, 3), 3.0),
        obs=result.obs.copy(),
        var=pd.DataFrame(index=["RAW1", "RAW2", "RAW3"]),
    )
    result.uns["sclucid"] = {"cellphonedb": {"old": "preserve"}, "other": "untouched"}
    return result


def outputs(directory, *, empty=False):
    # v3.1.0 build_results/deconvoluted_complex_result_build define these columns;
    # utils.utils.write_to_file uses index=False (the gene index is not exported).
    # https://github.com/ventolab/CellphoneDB/blob/v3.1.0/cellphonedb/src/core/methods/cpdb_statistical_analysis_complex_method.py
    metadata = pd.DataFrame(
        {
            "id_cp_interaction": ["CPI1", "CPI2"],
            "interacting_pair": ["L_R", "X_Y"],
            "partner_a": ["simple:P1", "complex:X"],
            "partner_b": ["simple:P2", "simple:Y"],
            "gene_a": ["GENE1", ""],
            "gene_b": ["GENE2", "GENE2"],
            "secreted": [True, False],
            "receptor_a": [False, False],
            "receptor_b": [True, True],
            "annotation_strategy": ["curated", "curated"],
            "is_integrin": [False, False],
        }
    )
    pair_values = {"T|T": [1.0, 0.0], "T|B": [2.0, 0.0], "B|T": [3.0, 0.0], "B|B": [4.0, 0.0]}
    means = metadata.assign(**pair_values)
    pvalues = metadata.assign(**{key: [0.01 if key == "T|B" else 0.8, 1.0] for key in pair_values})
    significant = metadata.assign(
        rank=[0.25, 0.0], **{key: [2.0 if key == "T|B" else np.nan, np.nan] for key in pair_values}
    )
    deconvoluted = pd.DataFrame(
        {
            "gene_name": ["GENE1", "GENE2", "GENE1", "GENE2"],
            "uniprot": ["P1", "P2", "P3", "Y"],
            "is_complex": [False, False, True, False],
            "protein_name": ["L", "R", "Xsubunit", "Y"],
            "complex_name": ["", "", "X", ""],
            "id_cp_interaction": ["CPI1", "CPI1", "CPI2", "CPI2"],
            "T": [1.0, 2.0, 0.0, 0.0],
            "B": [2.0, 3.0, 0.0, 0.0],
        }
    )
    result = dict(
        means=means, pvalues=pvalues, significant_means=significant, deconvoluted=deconvoluted
    )
    for key, frame in result.items():
        (frame.iloc[:0] if empty else frame).to_csv(
            Path(directory) / f"{key}.txt", sep="\t", index=False
        )
    return result


def settings(tmp_path, **changes):
    database = tmp_path / "reference.db"
    if not database.exists():
        database.write_bytes(b"LOCAL LEGACY DATABASE FIXTURE; NOT A REAL CPDB DATABASE")
    return (
        dict(
            groupby="type",
            out_dir=tmp_path / "runs",
            database=database,
            executable=sys.executable,
            expression_provenance="synthetic normalized expression",
            identifier_type="hgnc_symbol",
        )
        | changes
    )


@pytest.fixture
def fake_backend(monkeypatch):
    calls = []

    def execute(argv, **kwargs):
        calls.append((argv, kwargs))
        assert argv[1:3] == ["method", "statistical_analysis"]
        staged = ad.read_h5ad(argv[4])
        meta = pd.read_csv(argv[3], sep="\t")
        assert staged.obs_names.tolist() == meta.Cell.tolist()
        assert set(meta.cell_type) == {"T", "B"}
        outputs(argv[argv.index("--output-path") + 1])
        return subprocess.CompletedProcess(
            argv, 0, stdout="fixture stdout", stderr="fixture stderr"
        )

    monkeypatch.setattr(cpdb.subprocess, "run", execute)
    return calls


def test_each_run_is_isolated_source_is_explicit_and_saved_results_roundtrip(
    tmp_path, fake_backend
):
    source = data()
    original = source.copy()
    options = settings(tmp_path)
    options["out_dir"].mkdir()
    outputs(options["out_dir"])
    old = (options["out_dir"] / "means.txt").read_bytes()
    first = cpdb.run_cellphonedb(source, copy=True, **options)
    second = cpdb.run_cellphonedb(source, copy=True, layer="normalized", **options)
    first_path = Path(fake_backend[0][0][4])
    second_path = Path(fake_backend[1][0][4])
    assert first_path.parent != second_path.parent
    assert first_path.parent.parent == options["out_dir"]
    np.testing.assert_array_equal(ad.read_h5ad(first_path).X, original.X)
    np.testing.assert_array_equal(ad.read_h5ad(second_path).X.toarray(), original.X * 2)
    assert (options["out_dir"] / "means.txt").read_bytes() == old
    assert source.uns == original.uns
    pd.testing.assert_frame_equal(source.obs, original.obs)
    pd.testing.assert_frame_equal(source.var, original.var)
    np.testing.assert_array_equal(source.X, original.X)
    np.testing.assert_array_equal(
        source.layers["normalized"].toarray(), original.layers["normalized"].toarray()
    )
    np.testing.assert_array_equal(source.raw.X, original.raw.X)
    assert first is not source and second is not source
    assert "--counts-data" in fake_backend[0][0] and "--database" in fake_backend[0][0]
    first.write_h5ad(tmp_path / "result.h5ad")
    saved = ad.read_h5ad(tmp_path / "result.h5ad")
    assert set(saved.uns["sclucid"]["cellphonedb"]["results"]) == {
        "means",
        "pvalues",
        "significant_means",
        "deconvoluted",
    }


def test_raw_uses_its_own_gene_domain_and_copy_false_returns_same_object(tmp_path, fake_backend):
    source = data()
    result = cpdb.run_cellphonedb(source, use_raw=True, **settings(tmp_path))
    assert result is source
    staged = ad.read_h5ad(fake_backend[0][0][4])
    assert staged.var_names.tolist() == ["RAW1", "RAW2", "RAW3"]
    np.testing.assert_array_equal(staged.X, np.full((4, 3), 3.0))
    assert source.shape == (4, 2)


@pytest.mark.parametrize("failure", ["process", "missing", "pair", "ids", "pvalue", "metadata"])
def test_failure_never_uses_old_outputs_or_mutates_uns(tmp_path, monkeypatch, failure):
    source = data()
    original = deepcopy(source.uns)
    options = settings(tmp_path)
    options["out_dir"].mkdir()
    outputs(options["out_dir"])

    def execute(argv, **kwargs):
        directory = Path(argv[argv.index("--output-path") + 1])
        if failure == "process":
            raise subprocess.CalledProcessError(
                2, argv, output="fixture failed", stderr="backend failure"
            )
        if failure == "missing":
            return subprocess.CompletedProcess(argv, 0, stdout="", stderr="")
        tables = outputs(directory)
        target = tables["pvalues"]
        if failure == "pair":
            target.rename(columns={"T|B": "T|alien"}, inplace=True)
        elif failure == "ids":
            target.loc[1, "id_cp_interaction"] = "CPI1"
        elif failure == "pvalue":
            target.loc[0, "T|B"] = 1.5
        else:
            target.loc[0, "partner_a"] = "simple:WRONG"
        target.to_csv(directory / "pvalues.txt", sep="\t", index=False)
        return subprocess.CompletedProcess(argv, 0, stdout="", stderr="")

    monkeypatch.setattr(cpdb.subprocess, "run", execute)
    with pytest.raises((ValueError, RuntimeError)):
        cpdb.run_cellphonedb(source, **options)
    assert source.uns == original


@pytest.mark.parametrize(
    "fault",
    [
        "negative",
        "nan",
        "duplicate_cell",
        "duplicate_gene",
        "missing_label",
        "numeric_label",
        "pair_separator",
        "source_conflict",
        "malformed_uns",
        "no_database",
    ],
)
def test_invalid_input_is_rejected_before_any_directory_or_execution(tmp_path, monkeypatch, fault):
    source = data()
    options = settings(tmp_path)
    if fault == "negative":
        source.X[0, 0] = -1
    elif fault == "nan":
        source.X[0, 0] = np.nan
    elif fault == "duplicate_cell":
        source.obs_names = ["c", "c", "d", "e"]
    elif fault == "duplicate_gene":
        source.var_names = ["gene", "gene"]
    elif fault == "missing_label":
        source.obs.loc["c1", "type"] = None
    elif fault == "numeric_label":
        source.obs["type"] = [1, 1, 2, 2]
    elif fault == "pair_separator":
        source.obs.loc["c1", "type"] = "T|B"
    elif fault == "source_conflict":
        options.update(layer="normalized", use_raw=True)
    elif fault == "malformed_uns":
        source.uns["sclucid"] = "invalid"
    else:
        options["database"] = None

    def execute(*args, **kwargs):
        pytest.fail("Invalid input reached executable boundary")

    monkeypatch.setattr(cpdb.subprocess, "run", execute)
    with pytest.raises(ValueError):
        cpdb.run_cellphonedb(source, **options)
    assert not options["out_dir"].exists()


@pytest.mark.parametrize(
    "ids", [["one"], ["same", "same"], ["ok", "../escape"], ["ok", "/absolute"]]
)
def test_batch_ids_are_all_validated_before_first_run(tmp_path, monkeypatch, ids):
    def execute(*args, **kwargs):
        pytest.fail("Invalid batch identifiers reached runner")

    monkeypatch.setattr(cpdb, "run_cellphonedb", execute)
    with pytest.raises(ValueError):
        cpdb.run_cellphonedb_batch([data(), data()], sample_ids=ids, **settings(tmp_path))
    assert not (tmp_path / "runs").exists()


def test_small_and_missing_split_groups_are_retained_with_explicit_status(tmp_path):
    source = data()
    source.obs["sample"] = ["small", "small", None, "other"]
    result = cpdb.run_cellphonedb_by_group(
        source, split_by="sample", min_cells=10, **settings(tmp_path)
    )
    assert result["small"] is None and result["other"] is None and result[None] is None
    assert result.statuses["small"]["reason"] == "too_few_cells"
    assert result.statuses[None]["reason"] == "missing_split_label"
    assert not (tmp_path / "runs").exists()


def test_summary_uses_actual_pair_columns_preserves_metadata_and_writes_only_on_request(
    tmp_path, monkeypatch
):
    source = data()
    source.uns["sclucid"]["cellphonedb"] = {
        "results": outputs(tmp_path),
        "params": {"groupby": "type"},
    }
    destination = tmp_path / "cwd"
    destination.mkdir()
    monkeypatch.chdir(destination)
    result = cpdb.summarize_cellphonedb(source, top_n=1)
    assert list(destination.iterdir()) == []
    assert len(result["candidates"]) == 8
    row = result["top_interactions"].iloc[0]
    assert row.cell_pair == "T|B" and row.pvalue == 0.01 and row.mean_expression == 2.0
    assert row.partner_a == "simple:P1"
    assert "rank" in result["candidates"]


def test_empty_but_complete_protocol_output_is_successful_no_candidates(tmp_path, monkeypatch):
    def execute(argv, **kwargs):
        outputs(argv[argv.index("--output-path") + 1], empty=True)
        return subprocess.CompletedProcess(argv, 0, stdout="no candidates", stderr="")

    monkeypatch.setattr(cpdb.subprocess, "run", execute)
    result = cpdb.run_cellphonedb(data(), **settings(tmp_path))
    assert cpdb.summarize_cellphonedb(result)["candidates"].empty


@pytest.mark.parametrize("fault", ["empty_database", "reserved_label"])
def test_protocol_collisions_rejected_before_execution(tmp_path, monkeypatch, fault):
    source = data()
    options = settings(tmp_path)
    if fault == "empty_database":
        options["database"].write_bytes(b"")
    else:
        source.obs["type"] = ["gene_name", "gene_name", "B", "B"]
    monkeypatch.setattr(
        cpdb.subprocess,
        "run",
        lambda *a, **kw: pytest.fail("Invalid protocol input reached backend"),
    )
    with pytest.raises(ValueError):
        cpdb.run_cellphonedb(source, **options)
    assert not options["out_dir"].exists()


@pytest.mark.parametrize("changed", ["database", "executable"])
def test_resource_mutation_aborts_atomic_commit(tmp_path, monkeypatch, changed):
    source = data()
    original = deepcopy(source.uns)
    executable = tmp_path / "protocol-stub"
    executable.write_text("#!/bin/sh\nexit 0\n")
    executable.chmod(0o700)
    options = settings(tmp_path, executable=executable)

    def execute(argv, **kwargs):
        outputs(argv[argv.index("--output-path") + 1])
        Path(options[changed]).write_text("changed while subprocess runs")
        return subprocess.CompletedProcess(argv, 0, stdout="", stderr="")

    monkeypatch.setattr(cpdb.subprocess, "run", execute)
    with pytest.raises(ValueError, match="Input changed"):
        cpdb.run_cellphonedb(source, **options)
    assert source.uns == original
    run = next(options["out_dir"].glob("cpdb-run-*/run.json"))
    assert json.loads(run.read_text())["status"] == "failed"


def test_real_executable_protocol_boundary_and_output_hashes(tmp_path):
    """A local protocol stub exercises subprocess/I/O; it is not CellPhoneDB."""
    fixture_dir = tmp_path / "protocol-tables"
    fixture_dir.mkdir()
    outputs(fixture_dir)
    payload = {path.name: path.read_text() for path in fixture_dir.iterdir()}
    executable = tmp_path / "protocol-stub"
    executable.write_text(
        f"#!{sys.executable}\n"
        "import argparse, sys\nfrom pathlib import Path\nimport anndata as ad\nimport pandas as pd\n"
        "assert sys.argv[1:3] == ['method', 'statistical_analysis']\n"
        "parser = argparse.ArgumentParser()\nparser.add_argument('meta')\nparser.add_argument('counts')\n"
        "for key in ['output-path', 'iterations', 'threads', 'counts-data', 'database']: parser.add_argument('--' + key, required=True)\n"
        "args = parser.parse_args(sys.argv[3:])\n"
        "matrix = ad.read_h5ad(args.counts)\nmeta = pd.read_csv(args.meta, sep='\\t')\n"
        "assert matrix.obs_names.tolist() == meta.Cell.tolist()\nassert matrix.shape == (4, 2)\n"
        f"payload = {payload!r}\n"
        "for name, text in payload.items(): (Path(args.output_path) / name).write_text(text)\n"
        "print('PROTOCOL STUB ONLY')\nprint('stub diagnostic', file=sys.stderr)\n"
    )
    executable.chmod(0o700)
    source = data()
    result = cpdb.run_cellphonedb(source, copy=True, **settings(tmp_path, executable=executable))
    record = result.uns["sclucid"]["cellphonedb"]
    directory = Path(record["params"]["out_dir"])
    audit = json.loads((directory / "run.json").read_text())
    assert audit["backend_version"] == "unverified"
    assert audit["scientific_validation"] == "NOT_EVALUATED"
    assert (directory / "stdout.log").read_text() == "PROTOCOL STUB ONLY\n"
    assert (directory / "stderr.log").read_text() == "stub diagnostic\n"
    for name in payload:
        content = (directory / name).read_bytes()
        assert audit["outputs"][name] == {
            "sha256": hashlib.sha256(content).hexdigest(),
            "bytes": len(content),
        }
    assert source.uns["sclucid"]["cellphonedb"] == {"old": "preserve"}


def test_summary_roundtrip_export_retains_parameter_types(tmp_path, fake_backend):
    result = cpdb.run_cellphonedb(data(), **settings(tmp_path))
    result.write_h5ad(tmp_path / "result.h5ad")
    restored = ad.read_h5ad(tmp_path / "result.h5ad")
    summary = cpdb.summarize_cellphonedb(restored, save_dir=tmp_path / "exports")
    params = json.loads((Path(summary["export_dir"]) / "parameters.json").read_text())
    assert params["cell_types"] == ["B", "T"]
    assert params["use_raw"] is False
    assert len(summary["candidates"]) == 8


@pytest.mark.parametrize(
    "fault", ["provenance", "truthy_flag", "sparse_infinity", "raw_duplicate_ids", "no_executable"]
)
def test_selected_source_and_declarations_are_strict(tmp_path, monkeypatch, fault):
    source = data()
    options = settings(tmp_path)
    if fault == "provenance":
        options["expression_provenance"] = None
    elif fault == "truthy_flag":
        options["use_raw"] = "False"
    elif fault == "sparse_infinity":
        options["layer"] = "normalized"
        source.layers["normalized"].data[0] = np.inf
    elif fault == "raw_duplicate_ids":
        options["use_raw"] = True
        source.raw.var.index = ["A", "A", "B"]
    else:
        options["executable"] = str(tmp_path / "uninstalled-backend")
    monkeypatch.setattr(
        cpdb.subprocess, "run", lambda *a, **kw: pytest.fail("Invalid declaration reached backend")
    )
    with pytest.raises((ValueError, FileNotFoundError)):
        cpdb.run_cellphonedb(source, **options)
    assert not options["out_dir"].exists()


@pytest.mark.parametrize(
    "fault",
    [
        "duplicate_header",
        "missing_metadata",
        "symlink_result",
        "boolean_mean",
        "missing_deconvoluted_interaction",
        "extra_deconvoluted_celltype",
    ],
)
def test_corrupt_output_is_not_a_success(tmp_path, monkeypatch, fault):
    source = data()
    original = deepcopy(source.uns)

    def execute(argv, **kwargs):
        directory = Path(argv[argv.index("--output-path") + 1])
        tables = outputs(directory)
        path = directory / "means.txt"
        if fault == "duplicate_header":
            path.write_text(path.read_text().replace("T|B", "T|T", 1))
        elif fault == "missing_metadata":
            tables["means"].drop(columns="partner_a").to_csv(path, sep="\t", index=False)
        elif fault == "symlink_result":
            renamed = directory / "old-means.txt"
            path.rename(renamed)
            path.symlink_to(renamed)
        elif fault == "boolean_mean":
            tables["means"]["T|T"] = [True, False]
            tables["means"].to_csv(path, sep="\t", index=False)
        elif fault == "missing_deconvoluted_interaction":
            tables["deconvoluted"].iloc[:2].to_csv(
                directory / "deconvoluted.txt", sep="\t", index=False
            )
        else:
            tables["deconvoluted"].assign(alien=1.0).to_csv(
                directory / "deconvoluted.txt", sep="\t", index=False
            )
        return subprocess.CompletedProcess(argv, 0, stdout="", stderr="")

    monkeypatch.setattr(cpdb.subprocess, "run", execute)
    with pytest.raises(ValueError):
        cpdb.run_cellphonedb(source, **settings(tmp_path))
    assert source.uns == original


def test_batch_never_loses_failed_input(tmp_path, fake_backend):
    valid, invalid = data(), data()
    invalid.X[0, 0] = -1
    result = cpdb.run_cellphonedb_batch(
        [valid, invalid], sample_ids=["valid", "invalid"], **settings(tmp_path)
    )
    assert list(result) == ["valid", "invalid"]
    assert result["valid"] is valid and result["invalid"] is None
    assert result.statuses["valid"]["status"] == "ok"
    assert result.statuses["invalid"]["status"] == "failed"
    assert invalid.uns["sclucid"]["cellphonedb"] == {"old": "preserve"}


def test_batch_requires_explicit_output_root_before_dispatch(monkeypatch):
    monkeypatch.setattr(
        cpdb, "run_cellphonedb", lambda *a, **kw: pytest.fail("Empty output root reached runner")
    )
    with pytest.raises(ValueError):
        cpdb.run_cellphonedb_batch([data()], "type", "")


def test_outputs_changed_during_validation_cannot_be_committed(tmp_path, fake_backend, monkeypatch):
    validate = cpdb._validate_results

    def mutate_after_read(*args, **kwargs):
        result = validate(*args, **kwargs)
        directory = Path(fake_backend[0][0][4]).parent
        (directory / "means.txt").write_text("replacement after parsing")
        return result

    monkeypatch.setattr(cpdb, "_validate_results", mutate_after_read)
    source = data()
    with pytest.raises(ValueError, match="Output changed"):
        cpdb.run_cellphonedb(source, **settings(tmp_path))
    assert source.uns["sclucid"]["cellphonedb"] == {"old": "preserve"}
