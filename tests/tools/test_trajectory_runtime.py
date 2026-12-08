"""Execution identity and immutable result contracts for external trajectories."""

import json
import os
import subprocess
from pathlib import Path

import pandas as pd
import pytest

from scLucid.tools.trajectory import _runtime as runtime


def settings(tmp_path, monkeypatch):
    script = tmp_path / "source.R"
    script.write_text("# controlled test script\n")
    identity = {"method_packages": ["test"], "version": "fixed", "executable": "/fixture/Rscript"}
    monkeypatch.setattr(runtime, "trajectory_backend_environment", lambda **kwargs: dict(identity))

    def prepare(directory):
        (directory / "inputs" / "source.csv").write_text("cell_id,x\na,1\n")

    def collect(directory):
        return {
            "cells": pd.DataFrame({"cell_id": ["a"], "pseudotime": [1 / 3]}),
            "audit": {"scientific_validation": "NOT_EVALUATED"},
        }

    def execute(argv, **kwargs):
        directory = Path(argv[-1]).parent
        (directory / "native" / "result.txt").write_text("native fixture output\n")
        return subprocess.CompletedProcess(argv, 0, stdout="ran fixture", stderr="")

    monkeypatch.setattr(runtime.subprocess, "run", execute)
    return (
        dict(
            method="fixture",
            parameters={"random_state": 0},
            output_dir=tmp_path / "run",
            rscript="Rscript",
            packages=("test",),
            script=script,
            prepare=prepare,
            collect=collect,
            timeout=10,
        ),
        identity,
    )


def test_roundtrip_records_exact_source_inputs_outputs_and_preserves_old_run(tmp_path, monkeypatch):
    options, _ = settings(tmp_path, monkeypatch)
    result = runtime.execute_trajectory(**options)
    loaded = runtime.read_trajectory_run(result["run_dir"])
    pd.testing.assert_frame_equal(result["cells"], loaded["cells"])
    assert loaded["cells"].pseudotime.iloc[0] == 1 / 3
    manifest = loaded["manifest"]
    assert manifest["execution_status"] == "COMPLETED"
    assert manifest["scientific_validation"] == "NOT_EVALUATED"
    assert {"inputs/source.csv", "bridge.R", "parameters.json", "native/result.txt"}.issubset(
        manifest["files"]
    )
    before = {p: p.read_bytes() for p in result["run_dir"].rglob("*") if p.is_file()}
    with pytest.raises(ValueError, match="empty|existing"):
        runtime.execute_trajectory(**options)
    assert {p: p.read_bytes() for p in before} == before


@pytest.mark.parametrize(
    "fault", ["process", "changed_input", "changed_environment", "collect", "symlink"]
)
def test_failure_never_publishes_success_and_keeps_diagnostics(tmp_path, monkeypatch, fault):
    options, identity = settings(tmp_path, monkeypatch)

    def execute(argv, **kwargs):
        directory = Path(argv[-1]).parent
        if fault == "process":
            raise subprocess.CalledProcessError(
                3, argv, output="partial stdout", stderr="failed backend"
            )
        if fault == "changed_input":
            (directory / "inputs" / "source.csv").write_text("changed")
        if fault == "changed_environment":
            identity["version"] = "different"
        if fault == "symlink":
            (directory / "native" / "linked").symlink_to(options["script"])
        return subprocess.CompletedProcess(argv, 0, stdout="fixture", stderr="")

    monkeypatch.setattr(runtime.subprocess, "run", execute)
    if fault == "collect":
        options["collect"] = lambda directory: (_ for _ in ()).throw(ValueError("bad outputs"))
    with pytest.raises((ValueError, RuntimeError)):
        runtime.execute_trajectory(**options)
    record = json.loads((options["output_dir"] / "run.json").read_text())
    assert record["execution_status"] == "FAILED"
    with pytest.raises(ValueError, match="complete|FAILED"):
        runtime.read_trajectory_run(options["output_dir"])
    if fault == "process":
        assert (options["output_dir"] / "stderr.log").read_text() == "failed backend"


def test_unavailable_backend_fails_before_output_creation(tmp_path, monkeypatch):
    options, _ = settings(tmp_path, monkeypatch)
    monkeypatch.setattr(
        runtime,
        "trajectory_backend_environment",
        lambda **kwargs: (_ for _ in ()).throw(FileNotFoundError("missing R")),
    )
    with pytest.raises(FileNotFoundError):
        runtime.execute_trajectory(**options)
    assert not options["output_dir"].exists()


@pytest.mark.parametrize("change", ["edit", "remove", "extra", "manifest_path_escape"])
def test_reader_rejects_changed_or_unregistered_artifacts(tmp_path, monkeypatch, change):
    options, _ = settings(tmp_path, monkeypatch)
    result = runtime.execute_trajectory(**options)
    directory = result["run_dir"]
    target = directory / "native" / "result.txt"
    if change == "edit":
        target.write_text("different")
    elif change == "remove":
        target.unlink()
    elif change == "extra":
        (directory / "native" / "unexpected.txt").write_text("extra")
    else:
        record = json.loads((directory / "run.json").read_text())
        record["results"]["cells"]["path"] = "../outside.json"
        (directory / "run.json").write_text(json.dumps(record))
    with pytest.raises(ValueError):
        runtime.read_trajectory_run(directory)


def test_environment_fingerprint_hashes_package_bytes_not_mtime(tmp_path):
    package = tmp_path / "pkg"
    package.mkdir()
    source = package / "native.so"
    source.write_bytes(b"first")
    first = runtime._tree_identity(package)
    source.touch()
    assert runtime._tree_identity(package) == first
    source.write_bytes(b"other")
    assert runtime._tree_identity(package) != first


def test_prepare_cannot_change_declared_parameters_before_backend(tmp_path, monkeypatch):
    options, _ = settings(tmp_path, monkeypatch)
    options["prepare"] = lambda directory: (directory / "parameters.json").write_text(
        '{"random_state":999}'
    )
    monkeypatch.setattr(
        runtime.subprocess,
        "run",
        lambda *args, **kwargs: pytest.fail("Changed declaration reached backend"),
    )
    with pytest.raises(ValueError, match="parameter|declared|staging"):
        runtime.execute_trajectory(**options)


@pytest.mark.parametrize("failed_process", [False, True])
def test_log_symlink_is_rejected_before_any_source_write(tmp_path, monkeypatch, failed_process):
    options, _ = settings(tmp_path, monkeypatch)
    original = tmp_path / "original-source.txt"
    original.write_text("never change this input")

    def execute(argv, **kwargs):
        directory = Path(argv[-1]).parent
        (directory / "stdout.log").symlink_to(original)
        if failed_process:
            raise subprocess.CalledProcessError(2, argv, output="unsafe log", stderr="failure")
        return subprocess.CompletedProcess(argv, 0, stdout="unsafe log", stderr="")

    monkeypatch.setattr(runtime.subprocess, "run", execute)
    with pytest.raises((ValueError, RuntimeError)):
        runtime.execute_trajectory(**options)
    assert original.read_text() == "never change this input"


def test_nonregular_artifacts_are_rejected_without_opening_them(tmp_path, monkeypatch):
    options, _ = settings(tmp_path, monkeypatch)
    options["prepare"] = lambda directory: os.mkfifo(directory / "inputs" / "untracked_pipe")
    with pytest.raises(ValueError, match="regular|file type"):
        runtime.execute_trajectory(**options)


def test_runtime_library_bytes_are_part_of_backend_identity(tmp_path, monkeypatch):
    package = tmp_path / "pkg"
    package.mkdir()
    (package / "code.R").write_text("code")
    lib = tmp_path / "Rlib"
    lib.mkdir()
    numerical = lib / "libgfortran.dylib"
    numerical.write_bytes(b"first library")
    executable = tmp_path / "Rscript"
    executable.write_text("stub")
    executable.chmod(0o700)
    info = {
        "r_version": "fixture",
        "packages": {"fixture": {"version": "1", "path": str(package)}},
        "runtime_files": [str(executable)],
        "r_library_path": str(lib),
    }
    monkeypatch.setattr(
        runtime.subprocess,
        "run",
        lambda argv, **kwargs: subprocess.CompletedProcess(
            argv, 0, stdout=json.dumps(info), stderr=""
        ),
    )
    before = runtime.trajectory_backend_environment(rscript=executable, packages=("fixture",))
    numerical.write_bytes(b"second library")
    after = runtime.trajectory_backend_environment(rscript=executable, packages=("fixture",))
    assert before != after
