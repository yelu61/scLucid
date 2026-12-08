"""Directory artifacts retain nested model identity without copying external data."""

import json
import os

import pytest

from scLucid.research import inputs as input_module
from scLucid.research import store as store_module
from scLucid.research.inputs import InputRegistry
from scLucid.research.store import ArtifactStore, IntegrityError


def model_files(path):
    (path / "model" / "attempt").mkdir(parents=True)
    (path / "model" / "manifest.json").write_text('{"status":"complete"}')
    (path / "model" / "attempt" / "spectra.json").write_text('{"genes":["A","B"]}')
    (path / "model" / "empty_backend_dir").mkdir()
    (path / "task.json").write_text('{"outputs":{"model":"model"}}')


def test_directory_identity_binds_contents_names_and_empty_directories(tmp_path):
    first, second = tmp_path / "a", tmp_path / "b"
    first.mkdir()
    second.mkdir()
    model_files(first)
    model_files(second)
    record = store_module.directory_record(first)
    assert record == store_module.directory_record(second)
    assert list(record["files"]) == sorted(record["files"])
    assert record["bytes"] == sum(v["bytes"] for v in record["files"].values())
    (second / "extra_empty").mkdir()
    assert record["sha256"] != store_module.directory_record(second)["sha256"]
    (second / "extra_empty").rmdir()
    nested = second / "model" / "attempt" / "spectra.json"
    nested.rename(nested.with_name("renamed.json"))
    assert record["sha256"] != store_module.directory_record(second)["sha256"]


def test_tree_materialization_reuse_inventory_and_flat_compatibility(tmp_path):
    store = ArtifactStore(tmp_path / "store")
    first = store.materialize_tree("program_fit", {"rank": 2}, {}, model_files)
    assert "model/manifest.json" in first["files"]
    assert "model/attempt/spectra.json" in first["files"]
    second = store.materialize_tree(
        "program_fit", {"rank": 2}, {}, lambda _: pytest.fail("recomputed")
    )
    assert second["reused"] and second["key"] == first["key"]
    manifest = json.loads((store.root / first["path"] / "manifest.json").read_text())
    assert manifest["payload"]["store_schema"] == 2
    assert (
        first["disk_bytes"]
        == sum(v["bytes"] for v in first["files"].values())
        + (store.root / first["path"] / "manifest.json").stat().st_size
    )
    child = store.materialize(
        "frozen", {}, {"fit": first["key"]}, lambda p: (p / "data.json").write_text("{}")
    )
    assert (
        json.loads((store.root / child["path"] / "manifest.json").read_text())["payload"][
            "store_schema"
        ]
        == 1
    )
    run = store.root / "runs" / "r1"
    run.mkdir(parents=True)
    (run / "run.json").write_text(json.dumps({"run_id": "r1", "nodes": {"freeze": child}}))
    rows = store.inventory()
    assert len(rows) == 2
    assert all(r["referenced_by"] == ["r1"] and not r["cleanup_candidate"] for r in rows)
    assert next(r for r in rows if r["key"] == first["key"])["disk_bytes"] == first["disk_bytes"]


@pytest.mark.parametrize(
    "change", ["edit", "add_file", "add_empty", "delete", "symlink_file", "symlink_dir"]
)
def test_cached_tree_rejects_all_inventory_or_content_changes(tmp_path, change):
    store = ArtifactStore(tmp_path / "store")
    node = store.materialize_tree("program_fit", {}, {}, model_files)
    path = store.root / node["path"]
    target = path / "model" / "attempt" / "spectra.json"
    if change == "edit":
        target.write_text("changed")
    elif change == "add_file":
        (path / "extra").write_text("unrecorded")
    elif change == "add_empty":
        (path / "empty").mkdir()
    elif change == "delete":
        target.unlink()
    elif change == "symlink_file":
        target.unlink()
        outside = tmp_path / "outside.json"
        outside.write_text("outside")
        target.symlink_to(outside)
    else:
        (path / "model" / "empty_backend_dir").rmdir()
        (path / "model" / "empty_backend_dir").symlink_to(tmp_path, target_is_directory=True)
    with pytest.raises(IntegrityError):
        store.materialize_tree(
            "program_fit", {}, {}, lambda _: pytest.fail("corrupt cache overwritten")
        )


@pytest.mark.parametrize(
    "name", ["../outside", "/absolute", "model/../escape", "model//data", "model\\data"]
)
def test_tree_manifest_cannot_introduce_noncanonical_paths(tmp_path, name):
    store = ArtifactStore(tmp_path / "store")
    node = store.materialize_tree("program_fit", {}, {}, model_files)
    manifest_path = store.root / node["path"] / "manifest.json"
    manifest = json.loads(manifest_path.read_text())
    manifest["files"][name] = {"sha256": "0" * 64, "bytes": 0}
    manifest_path.write_text(json.dumps(manifest))
    with pytest.raises(IntegrityError):
        store.materialize_tree("program_fit", {}, {}, lambda _: None)


@pytest.mark.parametrize("kind", ["empty", "root_manifest", "file_link", "directory_link", "fifo"])
def test_invalid_tree_producers_never_publish(tmp_path, kind):
    store = ArtifactStore(tmp_path / "store")

    def producer(path):
        if kind == "empty":
            (path / "empty").mkdir()
        elif kind == "root_manifest":
            (path / "manifest.json").write_text("{}")
        elif kind == "file_link":
            (path / "data").symlink_to(tmp_path / "missing")
        elif kind == "directory_link":
            (path / "data").symlink_to(tmp_path, target_is_directory=True)
        else:
            os.mkfifo(path / "pipe")

    with pytest.raises(ValueError):
        store.materialize_tree("program_fit", {}, {}, producer)
    assert not list((store.root / "objects").glob("*"))


def test_flat_materialize_still_rejects_directories(tmp_path):
    with pytest.raises(ValueError, match="flat"):
        ArtifactStore(tmp_path / "store").materialize("flat", {}, {}, model_files)


def test_directory_registration_is_no_copy_and_verifies_upstream_lineage(tmp_path):
    registry = InputRegistry(tmp_path / "store")
    source = tmp_path / "external_model"
    source.mkdir()
    model_files(source)
    raw = tmp_path / "raw.h5ad"
    raw.write_bytes(b"raw source")
    provenance = {"source": "fixture", "evidence_role": "engineering"}
    parent = registry.register_file(raw, kind="h5ad", provenance=provenance)
    before = store_module.directory_record(source)
    first = registry.register_directory(
        source, kind="program_fit", provenance=provenance, parents={"raw": parent["key"]}
    )
    second = registry.register_directory(
        source, kind="program_fit", provenance=provenance, parents={"raw": parent["key"]}
    )
    assert first["reference"]["schema_version"] == "input-reference-v2"
    assert first["reference"]["storage_type"] == "directory"
    assert first["reference"]["sha256"] == before["sha256"]
    assert second["key"] == first["key"] and second["reused"]
    assert store_module.directory_record(source) == before
    assert not list(registry.store.root.rglob("spectra.json"))
    assert registry.resolve(first["key"]) == first["reference"]
    raw.write_bytes(b"changed source")
    with pytest.raises(IntegrityError, match="changed"):
        registry.resolve(first["key"])


def test_changed_external_directory_gets_new_reference_and_invalidates_old(tmp_path):
    registry = InputRegistry(tmp_path / "store")
    source = tmp_path / "external_model"
    source.mkdir()
    model_files(source)
    kwargs = dict(
        kind="program_reference", provenance={"source": "fixture", "evidence_role": "engineering"}
    )
    first = registry.register_directory(source, **kwargs)
    (source / "new_empty_directory").mkdir()
    with pytest.raises(IntegrityError, match="changed"):
        registry.resolve(first["key"])
    second = registry.register_directory(source, **kwargs)
    assert first["key"] != second["key"]
    assert registry.resolve(second["key"])["storage_type"] == "directory"


def test_directory_record_rejects_source_mutation_during_hashing(tmp_path, monkeypatch):
    source = tmp_path / "model"
    source.mkdir()
    model_files(source)
    original = store_module.file_record
    changed = False

    def mutate(path):
        nonlocal changed
        result = original(path)
        if not changed:
            changed = True
            (source / "late_file").write_text("late")
        return result

    monkeypatch.setattr(store_module, "file_record", mutate)
    with pytest.raises(IntegrityError, match="changed"):
        store_module.directory_record(source)


def test_directory_registration_rejects_source_symlink_and_relative_path(tmp_path):
    registry = InputRegistry(tmp_path / "store")
    source = tmp_path / "model"
    source.mkdir()
    model_files(source)
    link = tmp_path / "link"
    link.symlink_to(source, target_is_directory=True)
    for path in [link, "relative", tmp_path / "missing"]:
        with pytest.raises(ValueError):
            registry.register_directory(
                path, kind="model", provenance={"source": "fixture", "evidence_role": "test"}
            )
    assert not registry.store.root.exists()


def test_directory_change_between_registration_checks_never_publishes(tmp_path, monkeypatch):
    registry = InputRegistry(tmp_path / "store")
    source = tmp_path / "model"
    source.mkdir()
    model_files(source)
    original = input_module.directory_record
    calls = 0

    def mutate_after_first_hash(path):
        nonlocal calls
        result = original(path)
        calls += 1
        if calls == 1:
            (source / "late").write_text("late content")
        return result

    monkeypatch.setattr(input_module, "directory_record", mutate_after_first_hash)
    with pytest.raises(IntegrityError, match="changed"):
        registry.register_directory(
            source, kind="program_fit", provenance={"source": "fixture", "evidence_role": "test"}
        )
    assert not list((registry.store.root / "objects").glob("*"))


def test_dangling_object_symlinks_are_not_silently_omitted_from_inventory(tmp_path):
    store = ArtifactStore(tmp_path / "store")
    (store.root / "objects").mkdir(parents=True)
    (store.root / "objects" / ("a" * 64)).symlink_to(tmp_path / "missing")
    with pytest.raises(IntegrityError, match="Unsafe node path"):
        store.inventory()
