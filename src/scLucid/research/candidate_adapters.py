"""Bounded offline marker candidates; applying reviewed identities is separate."""

from __future__ import annotations

import hashlib
import json
import math
from copy import deepcopy
from pathlib import Path

import pandas as pd

_COMMON = {
    "cluster_key",
    "sample_col",
    "species",
    "layer",
    "use_raw",
    "expression_provenance",
    "method",
    "min_overlap",
    "min_confidence",
    "min_score_margin",
    "min_marker_coverage",
    "min_detection",
    "min_auc",
    "marker_summary",
}
_CONSENSUS = {"min_support_fraction", "negative_penalty"}
_THRESHOLDS = {
    "min_confidence",
    "min_score_margin",
    "min_marker_coverage",
    "min_detection",
    "min_auc",
}


def _text(value, name):
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"Declare nonempty {name}")


def _validate_config(parameters):
    config = parameters.get("config")
    if not isinstance(config, dict):
        raise ValueError("marker_candidates config must be an object")
    method = config.get("method")
    if method not in ("auroc_detection", "auroc_consensus"):
        raise ValueError("method must be auroc_detection or auroc_consensus")
    required = _COMMON | (_CONSENSUS if method == "auroc_consensus" else set())
    if set(config) != required:
        raise ValueError(
            f"marker_candidates config requires exactly {sorted(required)}; "
            f"missing={sorted(required - config.keys())}, unknown={sorted(config.keys() - required)}"
        )
    for name in ("cluster_key", "species", "expression_provenance"):
        _text(config[name], name)
    for name in ("layer", "sample_col"):
        if config[name] is not None:
            _text(config[name], name)
    if type(config["use_raw"]) is not bool:
        raise ValueError("use_raw must be explicitly boolean")
    if config["layer"] is not None and config["use_raw"]:
        raise ValueError("Choose either layer or use_raw=True, not both")
    if type(config["min_overlap"]) is not int or config["min_overlap"] < 1:
        raise ValueError("min_overlap must be a positive integer")
    for name in _THRESHOLDS | (_CONSENSUS if method == "auroc_consensus" else set()):
        value = config[name]
        if type(value) not in (int, float) or not math.isfinite(value) or not 0 <= value <= 1:
            raise ValueError(f"{name} must be finite and between 0 and 1")
    if config["marker_summary"] not in ("max", "mean"):
        raise ValueError("marker_summary must be max or mean")


def _validate_resource(resource, species):
    fields = {"resource_id", "version", "species", "case_sensitive", "candidates"}
    if not isinstance(resource, dict) or set(resource) != fields:
        raise ValueError(f"Marker resource requires exactly {sorted(fields)}")
    for name in ("resource_id", "version", "species"):
        _text(resource[name], f"resource.{name}")
    if resource["species"] != species:
        raise ValueError("Marker resource species must match the declared expression species")
    if type(resource["case_sensitive"]) is not bool:
        raise ValueError("resource.case_sensitive must be boolean")
    candidates = resource["candidates"]
    if not isinstance(candidates, list) or not candidates:
        raise ValueError("resource.candidates must be a nonempty list")
    fold = (lambda value: value) if resource["case_sensitive"] else str.upper
    labels, gene_spellings = set(), {}
    for entry in candidates:
        if not isinstance(entry, dict) or set(entry) != {"label", "positive", "negative"}:
            raise ValueError("Each candidate requires exactly label, positive and negative")
        _text(entry["label"], "candidate.label")
        if entry["label"] != entry["label"].strip() or fold(entry["label"]) in labels:
            raise ValueError("Candidate labels must be unique without surrounding whitespace")
        labels.add(fold(entry["label"]))
        roles = {}
        for role in ("positive", "negative"):
            genes = entry[role]
            if not isinstance(genes, list) or (role == "positive" and not genes):
                raise ValueError(
                    "Candidate positive must be a nonempty list; negative must be a list"
                )
            normalized = []
            for gene in genes:
                _text(gene, f"candidate.{role} gene")
                if gene != gene.strip():
                    raise ValueError("Marker genes cannot contain surrounding whitespace")
                key = fold(gene)
                if key in gene_spellings and gene_spellings[key] != gene:
                    raise ValueError("Marker gene spellings conflict after case folding")
                gene_spellings[key] = gene
                normalized.append(key)
            if len(set(normalized)) != len(normalized):
                raise ValueError(f"Candidate {role} contains duplicate genes after case folding")
            roles[role] = set(normalized)
        if roles["positive"] & roles["negative"]:
            raise ValueError("A candidate cannot declare the same positive and negative marker")


def _coverage(resource, feature_ids):
    fold = (lambda value: value) if resource["case_sensitive"] else str.upper
    normalized = [fold(gene) for gene in feature_ids]
    if len(set(normalized)) != len(normalized):
        raise ValueError("Ambiguous feature IDs under case-insensitive marker matching")
    lookup = dict(zip(normalized, feature_ids))
    rows = []
    for candidate in resource["candidates"]:
        for role in ("positive", "negative"):
            for gene in candidate[role]:
                present = fold(gene) in lookup
                rows.append(
                    {
                        "candidate_label": candidate["label"],
                        "role": role,
                        "gene": gene,
                        "matched_gene": lookup.get(fold(gene), ""),
                        "present": present,
                        "status": "present" if present else "missing_gene",
                    }
                )
    return pd.DataFrame(rows)


def _marker_candidates(data, resource, *, config, _output_root):
    """Score explicit log1p expression with the owning native marker functions.

    The caller's expression provenance is retained as a declaration, not verified
    by finite/nonnegative numerical checks. Candidates and sample summaries are
    descriptive evidence for review, never reviewed identities or unit-level tests.
    """
    from ..analysis.annotation.evidence import run_marker_annotation_evidence
    from ..analysis.annotation.expression import (
        resolve_annotation_expression,
        validate_annotation_cluster_ids,
    )
    from ..utils.manager import Manager

    _validate_config({"config": config})
    _validate_resource(resource, config["species"])
    working = resolve_annotation_expression(data, layer=config["layer"], use_raw=config["use_raw"])
    if not working.obs.columns.is_unique:
        raise ValueError("Candidate evidence requires unique observation columns")
    for key in (config["cluster_key"], config["sample_col"]):
        if key is not None:
            validate_annotation_cluster_ids(working, key)
    coverage = _coverage(resource, working.var_names.tolist())
    payload = {
        "metadata": {key: resource[key] for key in ("resource_id", "version", "species")},
        "types": [
            {
                "name": entry["label"],
                "markers": entry["positive"],
                "negative_markers": entry["negative"],
            }
            for entry in resource["candidates"]
        ],
    }
    marker_path = Path(_output_root) / "_marker_resource.json"
    with marker_path.open("x", encoding="utf-8") as stream:
        json.dump(payload, stream, sort_keys=True, ensure_ascii=False, allow_nan=False)
    manager = Manager(str(marker_path), case_sensitive=resource["case_sensitive"])
    key_added = "marker_candidates"
    native = {
        key: value
        for key, value in config.items()
        if key
        not in {
            "species",
            "expression_provenance",
            "layer",
            "use_raw",
        }
    }
    table = run_marker_annotation_evidence(
        working,
        marker_config=manager,
        layer=None,
        use_raw=False,
        key_added=key_added,
        **native,
    ).copy(deep=True)
    table["needs_review"] = True
    table["status"] = "review_required"
    saved = working.uns["sclucid"]["analysis"]["annotation"]
    resource_digest = hashlib.sha256(
        json.dumps(
            resource, sort_keys=True, ensure_ascii=False, separators=(",", ":"), allow_nan=False
        ).encode("utf-8")
    ).hexdigest()
    return {
        "table": table,
        "genes": saved[f"{key_added}_marker_table"].copy(deep=True),
        "candidates": saved[f"{key_added}_candidates"].copy(deep=True),
        "sample_markers": saved[f"{key_added}_sample_markers"].copy(deep=True),
        "coverage": coverage,
        "resource": deepcopy(resource),
        "audit": {
            "config": deepcopy(config),
            "resource_sha256": resource_digest,
            "resource_id": resource["resource_id"],
            "resource_version": resource["version"],
            "source": {
                "kind": (
                    "raw"
                    if config["use_raw"]
                    else ("layer" if config["layer"] is not None else "X")
                ),
                "layer": config["layer"],
                "use_raw": config["use_raw"],
                "species": config["species"],
                "gene_ids": working.var_names.tolist(),
                "n_cells": int(working.n_obs),
                "n_features": int(working.n_vars),
            },
            "expression_provenance": config["expression_provenance"],
            "expression_provenance_verified": False,
            "expression_semantics": "caller_supplied_nonnegative_log1p",
            "native_parameters": deepcopy(saved[f"{key_added}_params"]),
            "comparison": "cluster_versus_rest_in_supplied_cells",
            "inference_level": "descriptive_cell_level_marker_evidence",
            "status": "review_required",
            "scientific_validation": "NOT_EVALUATED",
            "claim_boundary": "Uncalibrated marker candidates require explicit identity review; "
            "no clinical classification, replicate-level inference or scientific validation.",
        },
    }


def candidate_adapters(builder):
    """Declare the offline marker candidate node without a cell-annotation output."""
    return {
        "marker_candidates": builder(
            ["Q01"],
            {"data": "h5ad", "resource": "json"},
            {
                "table": "table",
                "genes": "table",
                "candidates": "table",
                "sample_markers": "table",
                "coverage": "table",
                "resource": "json",
                "audit": "json",
            },
            _marker_candidates,
            [
                "Versioned offline marker candidates retain missing marker coverage and require review; "
                "scores are not probabilities and expression provenance is caller-declared."
            ],
            uses_workspace=True,
            parameter_validator=_validate_config,
        )
    }
