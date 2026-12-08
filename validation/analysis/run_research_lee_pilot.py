"""Replay the research vertical slice on the existing frozen Lee CRC Q1 input.

No new preprocessing, patient selection, score discovery or biological validation.
Tests current table parity, exact reuse, selective recomputation and preservation.
"""

import argparse
import json
from copy import deepcopy
from pathlib import Path

import pandas as pd

from scLucid.research.runner import run_research
from scLucid.research.store import ArtifactStore, file_record, write_json


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=Path("validation_outputs/initial_preview_20261005/step4/lee_reuse"))
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    source = args.source.resolve()
    if args.output.exists():
        raise ValueError("Choose a new pilot output directory; historical runs are preserved")
    legacy = json.loads((source / "q1_spec.json").read_text())
    historical = json.loads((source / "q1_results/run.json").read_text())
    path = Path(legacy["input_path"])
    if not path.is_absolute():
        path = source / path
    legacy["input_path"] = str(path.resolve())
    input_record = file_record(path)
    assert input_record == {k: historical["input"][k] for k in ["sha256", "bytes"]}
    for filename in ["population_features.csv", "abundance_state_effects.csv",
                     "sensitivity_full.csv", "sensitivity_omissions.csv", "sensitivity_summary.csv"]:
        expected = next(v for v in historical["outputs"] if Path(v["path"]).name == filename)
        assert file_record(source / "q1_results" / filename) == {k: expected[k] for k in ["sha256", "bytes"]}
    limits = legacy["provenance"]["design_limitations"]
    def review(evidence):
        return {"status": "accepted_with_limits", "evidence": evidence, "limitations": limits}
    spec = {
        "schema_version": "research-v0.1", "catalog_version": "rq-v2-draft",
        "research": {"entry": "R-custom", "question": legacy["question"],
                     "intended_use": "descriptive_association", "tasks": ["Q03", "Q06"],
                     "requires_malignancy": False,
                     "alternatives": ["Tissue sampling and captured population composition",
                                      "NK/subtype composition within author-labeled T cells"],
                     "unanswered": ["Treatment response", "Verified malignant-cell-specific changes",
                                    "Cytotoxic function or causation", "Independent scientific validation"]},
        "reviews": {
            "identity": review("Reuse author major-lineage labels per frozen_design.json; no malignant identity claim"),
            "design": review("Frozen exact one normal/one tumor specimen per patient; 10 pairs; no treatment comparison"),
            "reference": {**review("Same CRC cohort paired adjacent-normal comparator; not healthy tissue; organ/platform provenance remains limited to local author metadata"), "required": True},
            "feature_origin": {"status": "external_fixed", "evidence": legacy["provenance"]["score_definitions"]},
        },
        "analysis": legacy,
        "declaration_sources": {name: {"path": str(source / name), **file_record(source / name)}
                                for name in ["q1_spec.json", "frozen_design.json", "verification.json"]},
    }
    args.output.mkdir(parents=True)
    write_json(args.output / "research_spec.json", spec)
    store_root = args.output / "store"
    first = run_research(spec, store_root)
    saved_run = file_record(store_root / "runs" / first["run_id"] / "run.json")
    comparison = store_root / first["nodes"]["comparison"]["path"]
    pairs = [(store_root / first["nodes"]["features"]["path"] / "population_features.csv", "population_features.csv"),
             (comparison / "joint_effects.csv", "abundance_state_effects.csv")]
    pairs += [(store_root / first["nodes"]["sensitivity"]["path"] / f"{name}.csv", f"sensitivity_{name}.csv")
              for name in ["full", "omissions", "summary"]]
    for actual, old in pairs:
        pd.testing.assert_frame_equal(pd.read_csv(actual), pd.read_csv(source / "q1_results" / old),
                                      check_dtype=False, rtol=1e-10, atol=1e-12)
    second = run_research(spec, store_root)
    assert all(v["reused"] for v in second["nodes"].values())
    changed = deepcopy(spec)
    changed["analysis"]["design"]["min_samples_per_condition"] += 1
    write_json(args.output / "research_spec_sensitivity.json", changed)
    third = run_research(changed, store_root)
    assert third["nodes"]["features"]["reused"]
    assert not third["nodes"]["comparison"]["reused"]
    assert not third["nodes"]["sensitivity"]["reused"]
    assert file_record(store_root / "runs" / first["run_id"] / "run.json") == saved_run
    assert file_record(path) == input_record
    assert not list(store_root.rglob("*.h5ad"))
    inventory = ArtifactStore(store_root).inventory()
    assert not any(item["cleanup_candidate"] for item in inventory)
    write_json(args.output / "inventory.json", inventory)
    verification = {"status": "PASS", "scope": "real-data orchestration and numerical replay only",
                    "scientific_validation": "NOT_EVALUATED", "input": {"path": str(path), **input_record},
                    "cells": first["input"]["cells"], "samples": first["input"]["samples"],
                    "biological_units": first["input"]["biological_units"],
                    "runs": [r["run_id"] for r in [first, second, third]],
                    "checks": ["frozen input/output integrity", "five legacy tables numeric parity",
                               "exact three-node reuse", "design change reuses features only",
                               "historical run and input preserved", "no H5AD duplication", "run-pinned cleanup preview"],
                    "unique_node_disk_bytes": sum(item["disk_bytes"] for item in inventory),
                    "pilot_source": file_record(__file__), "limitations": limits}
    write_json(args.output / "verification.json", verification)
    print(json.dumps(verification, indent=2))


if __name__ == "__main__":
    main()
