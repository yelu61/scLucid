"""Fingerprint external R methods and preserve complete, independently readable runs."""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import stat
import subprocess
import tempfile
from copy import deepcopy
from numbers import Real
from pathlib import Path

import pandas as pd

from ...utils._table_io import read_table, write_table


def _json(value):
    def check(item):
        if isinstance(item, dict):
            if any(not isinstance(key, str) for key in item):
                raise ValueError("JSON metadata keys must be strings")
            for nested in item.values():
                check(nested)
        elif isinstance(item, list):
            for nested in item:
                check(nested)
        elif type(item) not in {str, int, float, bool, type(None)}:
            raise ValueError("Use explicit JSON scalars, arrays and objects for metadata")

    check(value)
    return json.dumps(value, sort_keys=True, allow_nan=False, ensure_ascii=False)


def _record(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return {"sha256": digest.hexdigest(), "bytes": Path(path).stat().st_size}


def _tree_identity(directory):
    directory = Path(directory).resolve(strict=True)
    records = {}
    for path in sorted(directory.rglob("*")):
        if path.is_symlink() and path.is_dir():
            raise ValueError(f"Cannot fingerprint a package with a linked subdirectory: {path}")
        if path.is_file():
            record = _record(path)
            if path.is_symlink():
                record["link_target"] = str(path.resolve(strict=True))
            records[str(path.relative_to(directory))] = record
    if not records:
        raise ValueError(f"Installed package contains no fingerprintable files: {directory}")
    return {
        "tree_sha256": hashlib.sha256(_json(records).encode()).hexdigest(),
        "n_files": len(records),
        "bytes": sum(record["bytes"] for record in records.values()),
    }


def _thread_environment():
    env = os.environ.copy()
    for key in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
        "NUMEXPR_NUM_THREADS",
    ):
        env[key] = "1"
    return env


def trajectory_backend_environment(*, rscript="Rscript", packages):
    """Identify actual R, loaded package trees and DLL bytes without fitting a model.

    This is a local dependency check. No packages are installed or downloaded.
    Version labels and byte hashes do not establish package authenticity or
    scientific accuracy. Every call reads content; mtimes are not cache identity.
    """
    if (
        not isinstance(packages, (tuple, list))
        or not packages
        or any(
            not isinstance(p, str) or not p or not all(c.isalnum() or c == "." for c in p)
            for p in packages
        )
        or len(set(packages)) != len(packages)
    ):
        raise ValueError("Declare distinct R package names")
    if not isinstance(rscript, (str, os.PathLike)) or not str(rscript).strip():
        raise ValueError("rscript must name an executable")
    executable = shutil.which(os.fspath(rscript))
    if executable is None:
        raise FileNotFoundError(f"Rscript executable unavailable: {rscript}")
    executable = Path(executable).resolve(strict=True)
    script = Path(__file__).with_name("environment.R")
    before = _record(executable)
    completed = subprocess.run(
        [str(executable), "--vanilla", str(script), *sorted(packages)],
        check=True,
        capture_output=True,
        text=True,
        timeout=120,
        env=_thread_environment(),
    )
    try:
        metadata = json.loads(completed.stdout)
    except (TypeError, json.JSONDecodeError) as exc:
        raise RuntimeError("R environment probe did not return valid JSON") from exc
    if _record(executable) != before:
        raise RuntimeError("Rscript changed during environment inspection")
    package_info = metadata.get("packages", {})
    if not set(packages).issubset(package_info):
        raise RuntimeError("R environment probe omitted required method packages")
    for package, entry in package_info.items():
        if not isinstance(entry, dict) or not isinstance(entry.get("version"), str):
            raise RuntimeError(f"Invalid installed package metadata: {package}")
        entry.update(_tree_identity(entry["path"]))
    files = metadata.pop("runtime_files")
    if isinstance(files, str):
        files = [files]
    metadata["runtime_files"] = {path: _record(path) for path in sorted(files)}
    library = metadata.pop("r_library_path")
    metadata["r_library"] = {"path": library, **_tree_identity(library)}
    metadata.update(
        executable=str(executable),
        executable_record=before,
        environment_probe=_record(script),
        method_packages=sorted(packages),
        thread_policy="single_thread_requested",
        schema_version="r_backend_identity_v1",
    )
    _json(metadata)
    return metadata


def _files(directory, *, exclude=()):
    records = {}
    for path in sorted(directory.rglob("*")):
        if path.is_symlink():
            raise ValueError(f"Trajectory artifacts may not contain symbolic links: {path}")
        mode = path.stat().st_mode
        if not (stat.S_ISREG(mode) or stat.S_ISDIR(mode)):
            raise ValueError(f"Trajectory artifacts must be regular files/directories: {path}")
        if stat.S_ISREG(mode) and str(path.relative_to(directory)) not in exclude:
            records[str(path.relative_to(directory))] = _record(path)
    return records


def _safe_target(path, directory):
    if directory.is_symlink() or directory.resolve() != directory:
        raise ValueError("Trajectory output directory changed or follows a symbolic link")
    if path.parent.resolve() != path.parent or not path.parent.is_dir():
        raise ValueError("Trajectory output parent must be an owned regular directory")
    if path.is_symlink() or (path.exists() and not path.is_file()):
        raise ValueError("Trajectory output target must be a regular file, not a symbolic link")


def _safe_write(path, contents, directory, *, table=False):
    """Atomically replace an owned file; never write through output links."""
    _safe_target(path, directory)
    descriptor, filename = tempfile.mkstemp(prefix=".trajectory-", dir=path.parent)
    temporary = Path(filename)
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8") as handle:
            if not table:
                handle.write(contents)
        if table:
            write_table(temporary, contents)
        _safe_target(path, directory)
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def _write_manifest(directory, manifest):
    _safe_write(directory / "run.json", _json(manifest) + "\n", directory)


def execute_trajectory(
    *,
    method,
    parameters,
    output_dir,
    rscript,
    packages,
    script,
    prepare,
    collect,
    timeout,
):
    """Execute one owned R analysis and publish only verified complete output tables.

    Owning method functions validate scientific/source parameters before this
    boundary. The output directory must be new or empty. All failures after its
    creation retain diagnostics, and no failed run can be read as a result.
    """
    if not isinstance(method, str) or not method.strip() or not isinstance(parameters, dict):
        raise ValueError("Declare an explicit method and parameters object")
    _json(parameters)
    if isinstance(timeout, bool) or not isinstance(timeout, Real) or not 0 < timeout < float("inf"):
        raise ValueError("timeout must be finite and positive")
    if not isinstance(output_dir, (str, os.PathLike)) or not str(output_dir).strip():
        raise ValueError("output_dir must be an explicit path")
    requested = Path(output_dir).expanduser()
    if requested.is_symlink():
        raise ValueError("Output directory may not be a symbolic link")
    directory = requested.resolve()
    if directory.exists() and (not directory.is_dir() or any(directory.iterdir())):
        raise ValueError("Use a new or empty output directory; existing runs are immutable")
    script = Path(script).resolve(strict=True)
    script_record = _record(script)
    environment = trajectory_backend_environment(rscript=rscript, packages=packages)
    directory.mkdir(parents=True, exist_ok=True)
    manifest = {
        "schema_version": "trajectory_run_v1",
        "method": method,
        "parameters": deepcopy(parameters),
        "backend": environment,
        "script": {"name": script.name, **script_record},
        "execution_status": "PREPARING",
        "scientific_validation": "NOT_EVALUATED",
    }
    _write_manifest(directory, manifest)
    try:
        (directory / "inputs").mkdir()
        (directory / "native").mkdir()
        (directory / "results").mkdir()
        _safe_write(directory / "parameters.json", _json(parameters) + "\n", directory)
        shutil.copyfile(script, directory / "bridge.R")
        parameter_record = _record(directory / "parameters.json")
        prepare(directory)
        _files(directory)
        if _record(directory / "parameters.json") != parameter_record:
            raise ValueError("Declared parameters changed during input staging")
        if _record(script) != script_record or _record(directory / "bridge.R") != script_record:
            raise ValueError("Trajectory method script changed during staging")
        staged = _files(directory, exclude={"run.json", "receipt.json"})
        manifest["inputs"] = staged
        manifest["execution_status"] = "RUNNING"
        executable = environment["executable"]
        argv = [
            executable,
            "--vanilla",
            str(directory / "bridge.R"),
            str(directory / "parameters.json"),
        ]
        manifest["argv"] = argv
        _write_manifest(directory, manifest)
        completed = subprocess.run(
            argv,
            check=True,
            capture_output=True,
            text=True,
            cwd=directory,
            timeout=timeout,
            env=_thread_environment(),
        )
        _files(directory)
        _safe_write(directory / "stdout.log", completed.stdout or "", directory)
        _safe_write(directory / "stderr.log", completed.stderr or "", directory)
        for name, record in staged.items():
            if not (directory / name).is_file() or _record(directory / name) != record:
                raise ValueError(f"Staged trajectory input changed: {name}")
        if _record(script) != script_record:
            raise ValueError("Trajectory script changed during execution")
        _files(directory)
        native_before = _files(directory / "native")
        outputs = collect(directory)
        if not isinstance(outputs, dict) or not outputs:
            raise ValueError("Owning method must return nonempty named result tables/audits")
        manifest["results"] = {}
        for name, value in outputs.items():
            if (
                not isinstance(name, str)
                or not name.isidentifier()
                or name in {"run_dir", "manifest"}
            ):
                raise ValueError("Result names must be safe nonreserved identifiers")
            target = directory / "results" / f"{name}.json"
            if isinstance(value, pd.DataFrame):
                if not value.columns.is_unique:
                    raise ValueError("Result table columns must be unique")
                _safe_write(target, value, directory, table=True)
                entry = {"kind": "table", "attrs": deepcopy(value.attrs)}
            elif isinstance(value, dict):
                _safe_write(target, _json(value) + "\n", directory)
                entry = {"kind": "json"}
            else:
                raise ValueError("Trajectory results must be DataFrames or JSON objects")
            manifest["results"][name] = {"path": str(target.relative_to(directory)), **entry}
        if native_before != _files(directory / "native"):
            raise ValueError("Native outputs changed while collecting results")
        for name, record in staged.items():
            if not (directory / name).is_file() or _record(directory / name) != record:
                raise ValueError(
                    f"Staged trajectory input changed while collecting results: {name}"
                )
        if _json(trajectory_backend_environment(rscript=rscript, packages=packages)) != _json(
            environment
        ):
            raise ValueError("Trajectory backend environment changed during execution")
        manifest["files"] = _files(directory, exclude={"run.json", "receipt.json"})
        manifest["execution_status"] = "COMPLETED"
        _write_manifest(directory, manifest)
        _safe_write(
            directory / "receipt.json",
            _json({"run": _record(directory / "run.json")}) + "\n",
            directory,
        )
        return read_trajectory_run(directory)
    except Exception as exc:
        manifest["execution_status"] = "FAILED"
        manifest["error"] = {"type": type(exc).__name__, "message": str(exc)}
        if isinstance(exc, (subprocess.CalledProcessError, subprocess.TimeoutExpired)):
            for name, text in (("stdout", exc.stdout), ("stderr", exc.stderr)):
                if isinstance(text, bytes):
                    text = text.decode("utf-8", errors="replace")
                try:
                    _safe_write(directory / f"{name}.log", text or "", directory)
                except ValueError as log_error:
                    manifest.setdefault("diagnostic_errors", []).append(str(log_error))
        _write_manifest(directory, manifest)
        if isinstance(exc, (subprocess.CalledProcessError, subprocess.TimeoutExpired)):
            raise RuntimeError(f"{method} failed; diagnostic run retained at {directory}") from exc
        raise


def read_trajectory_run(output_dir):
    """Verify every stored file before restoring a completed native analysis run."""
    requested = Path(output_dir)
    if requested.is_symlink():
        raise ValueError("Trajectory run may not be a symbolic link")
    directory = requested.resolve(strict=True)
    _safe_target(directory / "run.json", directory)
    manifest = json.loads((directory / "run.json").read_text(encoding="utf-8"))
    if (
        manifest.get("schema_version") != "trajectory_run_v1"
        or manifest.get("execution_status") != "COMPLETED"
    ):
        raise ValueError("Only complete trajectory runs can be read; run is FAILED or incomplete")
    receipt_path = directory / "receipt.json"
    if not receipt_path.is_file() or receipt_path.is_symlink():
        raise ValueError("Completed trajectory run requires a regular integrity receipt")
    receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
    if receipt.get("run") != _record(directory / "run.json"):
        raise ValueError("Trajectory run manifest changed after publication")
    if manifest.get("files") != _files(directory, exclude={"run.json", "receipt.json"}):
        raise ValueError("Trajectory artifacts changed or no longer match their manifest")
    result = {"run_dir": directory, "manifest": manifest}
    if not isinstance(manifest.get("results"), dict) or not manifest["results"]:
        raise ValueError("Completed trajectory run must have named results")
    for name, entry in manifest.get("results", {}).items():
        if not isinstance(name, str) or not name.isidentifier() or name in {"run_dir", "manifest"}:
            raise ValueError("Invalid trajectory result name")
        relative = entry["path"]
        if (
            relative not in manifest["files"]
            or Path(relative).is_absolute()
            or ".." in Path(relative).parts
        ):
            raise ValueError("Result path is not a registered trajectory artifact")
        target = directory / relative
        if entry["kind"] == "table":
            value = read_table(target)
            value.attrs = deepcopy(entry.get("attrs", {}))
        elif entry["kind"] == "json":
            value = json.loads(target.read_text(encoding="utf-8"))
        else:
            raise ValueError("Unrecognized trajectory result kind")
        result[name] = value
    return result
