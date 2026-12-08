"""Immutable, no-copy references to local datasets and upstream review artifacts.

References share the research artifact store, so a run that binds a reference
also retains its registered ancestors in the store's inventory. Registration is
an identity/provenance record, not scientific approval or a backup of the file.
External sources must remain available and unchanged for subsequent resolution.
"""

from __future__ import annotations

import json
import re
import stat
from pathlib import Path

from .store import ArtifactStore, IntegrityError, digest, directory_record, file_record, write_json

_SCHEMA = "input-reference-v1"
_DIRECTORY_SCHEMA = "input-reference-v2"
_KIND = "input_reference"
_KEY = re.compile(r"[0-9a-f]{64}")


def _key(value):
    if not isinstance(value, str) or _KEY.fullmatch(value) is None:
        raise ValueError("Input reference keys must be 64 lowercase hexadecimal characters")
    return value


def _declarations(kind, provenance, parents):
    if not isinstance(kind, str) or not kind.strip():
        raise ValueError("Declare a nonempty artifact kind")
    if not isinstance(provenance, dict) or any(
        not isinstance(provenance.get(name), str) or not provenance[name].strip()
        for name in ("source", "evidence_role")
    ):
        raise ValueError("Declare provenance.source and provenance.evidence_role")
    if not all(isinstance(name, str) for name in provenance):
        raise ValueError("Provenance keys must be strings")
    try:
        provenance = json.loads(json.dumps(provenance, allow_nan=False, sort_keys=True))
    except (TypeError, ValueError) as exc:
        raise ValueError("Provenance must contain finite JSON-serializable data") from exc
    if parents is None:
        parents = {}
    if not isinstance(parents, dict) or any(
        not isinstance(name, str) or not name.strip() for name in parents
    ):
        raise ValueError("Parents must map nonempty labels to registered input reference keys")
    return kind, provenance, {name: _key(value) for name, value in parents.items()}


def _stable_file_record(path):
    """Detect mutation/replacement while hashing without loading the file into RAM."""
    try:
        before = path.stat()
        if not stat.S_ISREG(before.st_mode):
            raise IntegrityError(f"External source is not a regular file: {path}")
        record = file_record(path)
        after = path.stat()
    except OSError as exc:
        raise IntegrityError(f"Cannot read external source: {path}") from exc
    fields = ("st_dev", "st_ino", "st_size", "st_mtime_ns", "st_ctime_ns")
    if any(getattr(before, field) != getattr(after, field) for field in fields):
        raise IntegrityError(f"External source changed during hashing: {path}")
    return record


class InputRegistry:
    """Register and verify local external files, including H5AD and review files.

    Parameters
    ----------
    store_root
        Root shared with :class:`ArtifactStore`. Construction and read methods
        do not create directories. Like the underlying store, writes are local
        and single-process; concurrent writers are not supported.
    """

    def __init__(self, store_root):
        self.store = ArtifactStore(store_root)

    def _check_layout(self, key=None):
        root = self.store.root
        objects = root / "objects"
        if root.resolve() != root or root.is_symlink() or objects.is_symlink():
            raise IntegrityError("Input registry cannot follow a symlink in its store layout")
        if key is not None:
            path = objects / _key(key)
            if path.is_symlink() or (path / "manifest.json").is_symlink():
                raise IntegrityError(f"Input registry cannot follow a symlink: {path}")
            return path
        return objects

    def _read_reference(self, key):
        path = self._check_layout(key)
        try:
            manifest = json.loads((path / "manifest.json").read_text())
            manifest = self.store._verify(path, manifest["payload"])
            payload = manifest["payload"]
            if payload["kind"] != _KIND or set(manifest["files"]) != {"reference.json"}:
                raise IntegrityError(f"Not a registered input reference: {key}")
            reference = json.loads((path / "reference.json").read_text())
            if (
                reference != payload["parameters"]["reference"]
                or reference["schema_version"] not in {_SCHEMA, _DIRECTORY_SCHEMA}
                or reference["parents"] != payload["parents"]
            ):
                raise IntegrityError(f"Input reference binding changed: {key}")
            _declarations(reference["kind"], reference["provenance"], reference["parents"])
            if reference["schema_version"] == _DIRECTORY_SCHEMA:
                if (
                    reference.get("storage_type") != "directory"
                    or not isinstance(reference.get("files"), dict)
                    or not reference["files"]
                ):
                    raise IntegrityError(f"Invalid directory reference: {key}")
            elif reference.get("storage_type", "file") != "file":
                raise IntegrityError(f"Invalid file reference storage type: {key}")
            source = Path(reference["path"])
            if not source.is_absolute() or source.resolve() != source:
                raise IntegrityError(f"Input source path changed or is not canonical: {source}")
            if not isinstance(reference["bytes"], int) or reference["bytes"] < 0:
                raise IntegrityError(f"Invalid input reference file size: {key}")
            _key(reference["sha256"])
            return reference
        except IntegrityError:
            raise
        except (OSError, KeyError, TypeError, ValueError) as exc:
            raise IntegrityError(f"Cannot verify input reference: {key}") from exc

    def resolve(self, key):
        """Return metadata only after verifying the file and all registered parents.

        Changed or missing sources, corrupt manifests and path substitutions
        raise :class:`IntegrityError`; resolving never copies or repairs a file.
        Parents must be input reference keys, not unregistered hashes or paths.
        """
        _key(key)
        pending = [key]
        seen = set()
        result = None
        while pending:
            current = pending.pop()
            if current in seen:
                continue
            seen.add(current)
            reference = self._read_reference(current)
            source = Path(reference["path"])
            directory = reference.get("storage_type") == "directory"
            fields = ("sha256", "bytes", "files") if directory else ("sha256", "bytes")
            expected = {field: reference[field] for field in fields}
            actual = directory_record(source) if directory else _stable_file_record(source)
            if actual != expected:
                raise IntegrityError(f"External source changed: {source}")
            if current == key:
                result = reference
            pending.extend(reference["parents"].values())
        return result

    def register_file(self, path, *, kind, provenance, parents=None):
        """Bind an absolute local file and declarations without copying the file.

        ``provenance`` requires nonempty ``source`` and ``evidence_role`` strings;
        additional finite JSON metadata can describe assay, annotation, review
        status or software. ``parents`` maps labels to registered input keys.
        The returned artifact-store binding contains a ``reference`` dictionary.
        Repeated declarations reuse the node; new content or declarations create
        a new identity and never replace an earlier record.
        """
        kind, provenance, parents = _declarations(kind, provenance, parents)
        try:
            source = Path(path).expanduser()
        except TypeError as exc:
            raise ValueError("Input path must be an absolute local file path") from exc
        if not source.is_absolute() or not source.is_file():
            raise ValueError("Input path must be an absolute existing regular file")
        source = source.resolve()
        self._check_layout()
        for parent in parents.values():
            self.resolve(parent)
        expected = _stable_file_record(source)
        reference = {
            "schema_version": _SCHEMA,
            "path": str(source),
            "kind": kind,
            "provenance": provenance,
            **expected,
            "parents": parents,
        }
        parameters = {"reference": reference}
        payload = {"store_schema": 1, "kind": _KIND, "parameters": parameters, "parents": parents}
        self._check_layout(digest(payload))

        def produce(directory):
            # Recheck immediately before publishing: provenance is only useful
            # when the referenced files still have the identities being recorded.
            for parent in parents.values():
                self.resolve(parent)
            if _stable_file_record(source) != expected:
                raise IntegrityError(f"External source changed during registration: {source}")
            write_json(directory / "reference.json", reference)

        binding = self.store.materialize(_KIND, parameters, parents, produce)
        verified = self.resolve(binding["key"])
        return {**binding, "reference": verified}

    def register_directory(self, path, *, kind, provenance, parents=None):
        """Register an immutable external model directory without copying its files.

        The v2 reference binds all nested file hashes and relative inventory,
        including empty subdirectories. Symlinks and special files are rejected.
        ``kind`` remains the caller's semantic type (e.g. ``program_reference``),
        separate from the persisted ``storage_type='directory'``. Existing file
        and directory references can both be registered parents.
        """
        kind, provenance, parents = _declarations(kind, provenance, parents)
        try:
            source = Path(path).expanduser()
        except TypeError as exc:
            raise ValueError("Input path must be an absolute local directory path") from exc
        if not source.is_absolute() or source.is_symlink() or not source.is_dir():
            raise ValueError("Input path must be an absolute existing nonsymlink directory")
        source = source.resolve()
        self._check_layout()
        for parent in parents.values():
            self.resolve(parent)
        expected = directory_record(source)
        reference = {
            "schema_version": _DIRECTORY_SCHEMA,
            "storage_type": "directory",
            "path": str(source),
            "kind": kind,
            "provenance": provenance,
            **expected,
            "parents": parents,
        }
        parameters = {"reference": reference}
        payload = {"store_schema": 1, "kind": _KIND, "parameters": parameters, "parents": parents}
        self._check_layout(digest(payload))

        def produce(directory):
            for parent in parents.values():
                self.resolve(parent)
            if directory_record(source) != expected:
                raise IntegrityError(f"External source changed during registration: {source}")
            write_json(directory / "reference.json", reference)

        binding = self.store.materialize(_KIND, parameters, parents, produce)
        verified = self.resolve(binding["key"])
        return {**binding, "reference": verified}

    def inventory(self):
        """List verified external references; unavailable sources fail closed.

        Rows contain ``key`` plus the reference metadata. For run references and
        stored disk usage, use the shared :meth:`ArtifactStore.inventory`.
        External dataset bytes are not counted as bytes owned by the store.
        """
        objects = self._check_layout()
        rows = []
        for path in sorted(objects.glob("*")):
            if path.name.startswith("."):
                continue
            self._check_layout(path.name)
            try:
                manifest = json.loads((path / "manifest.json").read_text())
                if manifest["payload"]["kind"] == _KIND:
                    rows.append({"key": path.name, **self.resolve(path.name)})
            except (OSError, KeyError, TypeError, ValueError) as exc:
                raise IntegrityError(f"Cannot inventory input reference: {path}") from exc
        return rows


__all__ = ["InputRegistry"]
