"""Content-addressed table artifacts shared by immutable research run records.

Single-process local store. No deletion, concurrent scheduling, remote storage,
or automatic migration of existing AnnData/RunEvidence objects is performed.
"""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import stat
import tempfile
from pathlib import Path, PurePosixPath


class IntegrityError(ValueError):
    """An existing artifact no longer matches its recorded content."""


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, allow_nan=False).encode()).hexdigest()


def file_record(path):
    path = Path(path)
    hasher = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            hasher.update(block)
    return {"sha256": hasher.hexdigest(), "bytes": path.stat().st_size}


def _relative_name(name):
    """Only canonical portable paths may identify files within a stored tree."""
    if (
        not isinstance(name, str)
        or not name
        or "\\" in name
        or PurePosixPath(name).is_absolute()
        or any(part in {"", ".", ".."} for part in name.split("/"))
        or str(PurePosixPath(name)) != name
    ):
        raise IntegrityError(f"Unsafe relative artifact path: {name!r}")
    return name


def _stat_identity(value):
    return tuple(
        getattr(value, field)
        for field in ("st_dev", "st_ino", "st_mode", "st_size", "st_mtime_ns", "st_ctime_ns")
    )


def _tree_snapshot(root, *, exclude_root_manifest=False):
    """Inventory regular files and directories without following any tree symlink."""
    root = Path(root)
    try:
        root_stat = root.lstat()
        if not stat.S_ISDIR(root_stat.st_mode):
            raise IntegrityError(f"Artifact source is not a real directory: {root}")
        snapshot = {"": ("directory", _stat_identity(root_stat))}
        pending = [root]
        while pending:
            directory = pending.pop()
            with os.scandir(directory) as entries:
                for entry in entries:
                    path = Path(entry.path)
                    name = _relative_name(path.relative_to(root).as_posix())
                    attributes = entry.stat(follow_symlinks=False)
                    if stat.S_ISLNK(attributes.st_mode):
                        raise IntegrityError(f"Directory artifacts cannot contain symlinks: {path}")
                    if not (stat.S_ISDIR(attributes.st_mode) or stat.S_ISREG(attributes.st_mode)):
                        raise IntegrityError(f"Unsupported artifact file type: {path}")
                    if exclude_root_manifest and name == "manifest.json":
                        if not stat.S_ISREG(attributes.st_mode):
                            raise IntegrityError("Store manifest must be a regular file")
                        continue
                    is_directory = stat.S_ISDIR(attributes.st_mode)
                    snapshot[name] = (
                        "directory" if is_directory else "file",
                        _stat_identity(attributes),
                    )
                    if is_directory:
                        pending.append(path)
        return snapshot
    except OSError as exc:
        raise IntegrityError(f"Cannot inventory artifact directory: {root}") from exc


def _directory_record(path, *, exclude_root_manifest=False):
    root = Path(path)
    before = _tree_snapshot(root, exclude_root_manifest=exclude_root_manifest)
    names = sorted(name for name, value in before.items() if value[0] == "file")
    if not names:
        raise IntegrityError(f"Directory artifacts require at least one regular file: {root}")
    files = {}
    try:
        for name in names:
            current = root / name
            # Inspect immediately before and after opening each file, then the
            # entire tree again. A concurrent edit is rejected rather than
            # assigned a reference to mixed input versions.
            if _stat_identity(current.lstat()) != before[name][1]:
                raise IntegrityError(f"Artifact directory changed during hashing: {root}")
            files[name] = file_record(current)
            if _stat_identity(current.lstat()) != before[name][1]:
                raise IntegrityError(f"Artifact directory changed during hashing: {root}")
    except OSError as exc:
        raise IntegrityError(f"Artifact directory changed during hashing: {root}") from exc
    after = _tree_snapshot(root, exclude_root_manifest=exclude_root_manifest)
    if before != after:
        raise IntegrityError(f"Artifact directory changed during hashing: {root}")
    directories = sorted(name for name, value in before.items() if name and value[0] == "directory")
    return {
        "sha256": digest({"files": files, "directories": directories}),
        "bytes": sum(value["bytes"] for value in files.values()),
        "files": files,
        "directories": directories,
    }


def directory_record(path):
    """Stream-hash a nonempty directory tree, including its relative inventory.

    ``sha256`` binds file bytes, relative names and all subdirectories (including
    empty ones). It is independent of the absolute location and timestamps.
    Symlinks and special files are rejected; changed files or inventories during
    hashing raise :class:`IntegrityError`. The tree is neither copied nor edited.
    """
    result = _directory_record(path)
    return {name: result[name] for name in ("sha256", "bytes", "files")}


def write_json(path, value):
    """Atomically replace an in-progress record (completed records are never edited)."""
    path = Path(path)
    with tempfile.NamedTemporaryFile(mode="w", dir=path.parent, delete=False) as stream:
        temporary = Path(stream.name)
        try:
            json.dump(value, stream, indent=2, sort_keys=True, allow_nan=False)
            stream.write("\n")
        except Exception:
            temporary.unlink(missing_ok=True)
            raise
    temporary.replace(path)


class ArtifactStore:
    """Reference existing inputs; persist each computed node once, with hashes."""

    def __init__(self, root):
        self.root = Path(root).resolve()

    def _verify(self, path, payload):
        try:
            if (
                path.is_symlink()
                or path.parent.is_symlink()
                or (path / "manifest.json").is_symlink()
            ):
                raise IntegrityError(f"Unsafe node path: {path}")
            manifest = json.loads((path / "manifest.json").read_text())
            if not isinstance(manifest.get("files"), dict):
                raise IntegrityError(f"Invalid node inventory: {path}")
            if manifest["payload"] != payload or digest(payload) != path.name:
                raise IntegrityError(f"Node binding changed: {path}")
            if payload.get("store_schema") == 2:
                for name in manifest["files"]:
                    _relative_name(name)
                directories = manifest.get("directories")
                if not isinstance(directories, list):
                    raise IntegrityError(f"Missing directory inventory: {path}")
                for name in directories:
                    _relative_name(name)
                actual = _directory_record(path, exclude_root_manifest=True)
                if (
                    actual["files"] != manifest["files"]
                    or actual["directories"] != directories
                    or actual["sha256"] != manifest.get("tree_sha256")
                ):
                    raise IntegrityError(f"Directory artifact content or inventory changed: {path}")
                return manifest
            if payload.get("store_schema") != 1:
                raise IntegrityError(f"Unsupported artifact-store schema: {path}")
            names = set(manifest["files"])
            if not names or names != {p.name for p in path.iterdir() if p.name != "manifest.json"}:
                raise IntegrityError(f"Node inventory changed: {path}")
            for name, expected in manifest["files"].items():
                if Path(name).name != name or (path / name).is_symlink():
                    raise IntegrityError(f"Unsafe artifact path: {name}")
                if file_record(path / name) != expected:
                    raise IntegrityError(f"Artifact content changed: {path / name}")
            return manifest
        except (OSError, KeyError, TypeError, json.JSONDecodeError) as exc:
            raise IntegrityError(f"Cannot verify cached node: {path}") from exc

    def materialize(self, kind, parameters, parents, producer):
        """Publish only successful complete nodes. Corrupt cache is never overwritten."""
        return self._materialize(kind, parameters, parents, producer, tree=False)

    def materialize_tree(self, kind, parameters, parents, producer):
        """Publish a verified nested artifact tree using the opt-in v2 store schema.

        Only root ``manifest.json`` is reserved. Nested model manifests and empty
        backend directories are retained and checked on reuse. A failed producer
        never publishes a partial node; existing flat v1 nodes remain unchanged.
        """
        return self._materialize(kind, parameters, parents, producer, tree=True)

    def _materialize(self, kind, parameters, parents, producer, *, tree):
        payload = {
            "store_schema": 2 if tree else 1,
            "kind": kind,
            "parameters": parameters,
            "parents": parents,
        }
        key = digest(payload)
        objects = self.root / "objects"
        target = objects / key
        if objects.is_symlink() or target.is_symlink():
            raise IntegrityError(f"Unsafe artifact-store path: {target}")
        if target.exists():
            manifest = self._verify(target, payload)
            reused = True
        else:
            objects.mkdir(parents=True, exist_ok=True)
            temporary = Path(tempfile.mkdtemp(prefix=".pending-", dir=objects))
            try:
                producer(temporary)
                if (temporary / "manifest.json").exists() or (
                    temporary / "manifest.json"
                ).is_symlink():
                    raise ValueError("manifest.json is reserved for the artifact store")
                if tree:
                    tree_record = _directory_record(temporary)
                    manifest = {
                        "payload": payload,
                        "files": tree_record["files"],
                        "directories": tree_record["directories"],
                        "tree_sha256": tree_record["sha256"],
                    }
                else:
                    entries = list(temporary.iterdir())
                    if not entries or any(
                        p.is_symlink() or not stat.S_ISREG(p.lstat().st_mode) for p in entries
                    ):
                        raise ValueError("Node producers must emit nonempty flat file artifacts")
                    files = {p.name: file_record(p) for p in entries}
                    manifest = {"payload": payload, "files": files}
                write_json(temporary / "manifest.json", manifest)
                temporary.rename(target)
            finally:
                if temporary.exists():
                    shutil.rmtree(temporary)
            reused = False
        return {
            "key": key,
            "kind": kind,
            "reused": reused,
            "path": str(target.relative_to(self.root)),
            "parents": parents,
            "files": manifest["files"],
            "disk_bytes": self._disk_bytes(target, manifest),
        }

    @staticmethod
    def _disk_bytes(path, manifest):
        return (
            sum(value["bytes"] for value in manifest["files"].values())
            + (path / "manifest.json").stat().st_size
        )

    def inventory(self):
        """Disk bytes and run references; cleanup is preview-only, never a delete API.

        Failed/in-progress runs also pin their recorded nodes. External manuscript
        references are not discoverable; even an unreferenced node needs review.
        """
        references = {}
        for path in (self.root / "runs").glob("*/run.json"):
            record = json.loads(path.read_text())
            for node in [*record.get("nodes", {}).values(), *record.get("inputs", {}).values()]:
                references.setdefault(node["key"], []).append(record["run_id"])
        rows = []
        manifests = {}
        for path in sorted((self.root / "objects").glob("*")):
            if path.name.startswith("."):
                continue
            if path.is_symlink():
                raise IntegrityError(f"Unsafe node path: {path}")
            if not path.is_dir():
                continue
            manifest = json.loads((path / "manifest.json").read_text())
            self._verify(path, manifest["payload"])
            manifests[path.name] = manifest
        # A run may name a downstream node only: its ancestors remain pinned.
        for key, run_ids in [(k, tuple(v)) for k, v in references.items()]:
            pending, seen = [key], set()
            while pending:
                current = pending.pop()
                if current in seen or current not in manifests:
                    continue
                seen.add(current)
                references.setdefault(current, []).extend(list(run_ids))
                pending.extend(manifests[current]["payload"]["parents"].values())
        for key, manifest in sorted(manifests.items()):
            path = self.root / "objects" / key
            refs = sorted(set(references.get(path.name, [])))
            rows.append(
                {
                    "key": path.name,
                    "kind": manifest["payload"]["kind"],
                    "parents": manifest["payload"]["parents"],
                    "disk_bytes": self._disk_bytes(path, manifest),
                    "referenced_by": refs,
                    "cleanup_candidate": not refs,
                }
            )
        return rows
