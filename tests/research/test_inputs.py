"""External artifact references must preserve identity without copying datasets."""

import json

import pytest

from scLucid.research import inputs
from scLucid.research.inputs import InputRegistry
from scLucid.research.store import ArtifactStore, IntegrityError


@pytest.fixture
def source(tmp_path):
    path = tmp_path / "input.h5ad"
    path.write_bytes(b"external dataset fixture")
    return path


def register(registry, path, **kwargs):
    return registry.register_file(
        path,
        kind="reviewed_h5ad",
        provenance={"source": "synthetic fixture", "evidence_role": "engineering_test"},
        **kwargs,
    )


def test_register_reuses_reference_without_copying_or_modifying_source(tmp_path, source):
    registry = InputRegistry(tmp_path / "store")
    before = source.read_bytes()
    first = register(registry, source)
    node = registry.store.root / first["path"]
    manifest_before = (node / "manifest.json").read_bytes()
    second = register(registry, source)
    assert second["reused"] and second["key"] == first["key"]
    assert source.read_bytes() == before
    assert (node / "manifest.json").read_bytes() == manifest_before
    assert {p.name for p in node.iterdir()} == {"reference.json", "manifest.json"}
    assert not list(registry.store.root.rglob("*.h5ad"))
    assert registry.resolve(first["key"]) == first["reference"]
    assert registry.inventory() == [{"key": first["key"], **first["reference"]}]


def test_changed_source_creates_new_identity_and_old_reference_fails(tmp_path, source):
    registry = InputRegistry(tmp_path / "store")
    original = register(registry, source)
    source.write_bytes(b"changed dataset fixture")
    with pytest.raises(IntegrityError, match="changed"):
        registry.resolve(original["key"])
    changed = register(registry, source)
    assert changed["key"] != original["key"]
    assert not changed["reused"]
    assert registry.resolve(changed["key"])["path"] == str(source)
    source.unlink()
    with pytest.raises(IntegrityError, match="source"):
        registry.resolve(changed["key"])


def test_declaration_changes_create_new_nodes_without_mutating_earlier_metadata(tmp_path, source):
    registry = InputRegistry(tmp_path / "store")
    provenance = {"source": "fixture", "evidence_role": "test", "review": {"status": "pending"}}
    first = registry.register_file(source, kind="h5ad", provenance=provenance)
    provenance["review"]["status"] = "accepted_with_limits"
    second = registry.register_file(source, kind="h5ad", provenance=provenance)
    assert second["key"] != first["key"]
    assert registry.resolve(first["key"])["provenance"]["review"]["status"] == "pending"
    assert (
        registry.resolve(second["key"])["provenance"]["review"]["status"] == "accepted_with_limits"
    )


def test_parent_lineage_is_verified_transitively_and_pins_through_runs(tmp_path, source):
    registry = InputRegistry(tmp_path / "store")
    raw = register(registry, source)
    reviewed = tmp_path / "review.json"
    reviewed.write_text('{"review": "accepted_with_limits"}')
    review = register(registry, reviewed, parents={"raw_counts": raw["key"]})
    labels = tmp_path / "labels.csv"
    labels.write_text("cell,label\nc1,unknown\n")
    identities = register(registry, labels, parents={"review": review["key"]})
    record_dir = registry.store.root / "runs" / "fixture"
    record_dir.mkdir(parents=True)
    (record_dir / "run.json").write_text(
        json.dumps({"run_id": "fixture", "nodes": {"identity": identities}})
    )
    inventory = ArtifactStore(registry.store.root).inventory()
    assert all(row["referenced_by"] == ["fixture"] for row in inventory)
    assert registry.resolve(identities["key"])["parents"] == {"review": review["key"]}
    source.write_bytes(b"changed upstream data")
    with pytest.raises(IntegrityError, match="changed"):
        registry.resolve(identities["key"])


def test_computation_nodes_cannot_impersonate_registered_file_parents(tmp_path, source):
    registry = InputRegistry(tmp_path / "store")

    def produce(path):
        (path / "data.csv").write_text("value\n1\n")

    computation = registry.store.materialize("computation", {}, {}, produce)
    with pytest.raises(IntegrityError, match="Not a registered input reference"):
        register(registry, source, parents={"upstream": computation["key"]})
    assert registry.inventory() == []


@pytest.mark.parametrize(
    "kwargs",
    [
        {"kind": ""},
        {"kind": "  "},
        {"provenance": {}},
        {"provenance": {"source": "fixture", "evidence_role": ""}},
        {"provenance": {"source": "fixture", "evidence_role": "test", "bad": float("nan")}},
        {"parents": {"raw": "../outside"}},
        {"parents": {"": "0" * 64}},
        {"parents": []},
    ],
)
def test_invalid_declarations_never_create_store(tmp_path, source, kwargs):
    registry = InputRegistry(tmp_path / "store")
    arguments = {
        "kind": "h5ad",
        "provenance": {"source": "fixture", "evidence_role": "test"},
        **kwargs,
    }
    with pytest.raises(ValueError):
        registry.register_file(source, **arguments)
    assert not registry.store.root.exists()


def test_relative_paths_directories_and_unregistered_parents_are_rejected(tmp_path, source):
    registry = InputRegistry(tmp_path / "store")
    for bad in [source.name, source.parent]:
        with pytest.raises(ValueError):
            register(registry, bad)
    with pytest.raises(IntegrityError):
        register(registry, source, parents={"missing": "0" * 64})
    assert not registry.store.root.exists()


def test_read_only_lookup_does_not_create_store(tmp_path):
    registry = InputRegistry(tmp_path / "missing_store")
    assert registry.inventory() == []
    for key in ["../outside", "0" * 64, "A" * 64, None]:
        with pytest.raises(ValueError):
            registry.resolve(key)
    assert not registry.store.root.exists()


def test_changed_metadata_and_symlink_escape_are_rejected(tmp_path, source):
    registry = InputRegistry(tmp_path / "store")
    item = register(registry, source)
    node = registry.store.root / item["path"]
    reference = node / "reference.json"
    reference.write_text("{}")
    with pytest.raises(IntegrityError):
        registry.resolve(item["key"])
    outside = tmp_path / "outside"
    node.rename(outside)
    node.symlink_to(outside, target_is_directory=True)
    with pytest.raises(IntegrityError, match="symlink"):
        registry.resolve(item["key"])
    with pytest.raises(IntegrityError, match="symlink"):
        register(registry, source)


def test_symlinked_objects_directory_is_never_followed(tmp_path, source):
    registry = InputRegistry(tmp_path / "store")
    registry.store.root.mkdir()
    outside = tmp_path / "outside"
    outside.mkdir()
    (registry.store.root / "objects").symlink_to(outside, target_is_directory=True)
    with pytest.raises(IntegrityError, match="symlink"):
        register(registry, source)
    assert not list(outside.iterdir())


def test_source_mutation_during_registration_is_not_published(tmp_path, source, monkeypatch):
    registry = InputRegistry(tmp_path / "store")
    original = inputs.file_record
    calls = 0

    def change_after_hash(path):
        nonlocal calls
        result = original(path)
        if path == source:
            calls += 1
            if calls == 1:
                source.write_bytes(b"source changed during registration")
        return result

    monkeypatch.setattr(inputs, "file_record", change_after_hash)
    with pytest.raises(IntegrityError, match="changed"):
        register(registry, source)
    assert not list(registry.store.root.glob("objects/*"))
