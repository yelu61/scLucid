"""Explicit, review-required Q02 candidates from the owning malignancy function."""

from __future__ import annotations

import hashlib
import json
import math
from copy import deepcopy
from pathlib import Path

import pandas as pd
from anndata import AnnData

_CONFIG = {
    "annotation_key",
    "cluster_key",
    "species",
    "cancer_type",
    "layer",
    "use_raw",
    "expression_provenance",
    "run_cnv",
    "cnv_layer",
    "cnv_score_key",
    "reference_labels",
    "cnv_provenance",
    "run_malignancy_score",
    "precomputed_signature_key",
    "signature_provenance",
    "threshold",
    "suspect_threshold",
}
_PROVENANCE = {"expression_provenance", "cnv_provenance", "signature_provenance"}
_CALL = "malignancy_call"
_SCORE = "malignancy_interpretation_score"


def _text(value, name):
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"Declare nonempty {name}")


def _validate_config(parameters):
    config = parameters.get("config")
    if not isinstance(config, dict) or set(config) != _CONFIG:
        raise ValueError(f"malignancy_candidates config requires exactly {sorted(_CONFIG)}")
    for name in ("annotation_key", "species", "expression_provenance"):
        _text(config[name], name)
    for name in (
        "cluster_key",
        "cancer_type",
        "layer",
        "cnv_layer",
        "cnv_score_key",
        "precomputed_signature_key",
    ):
        if config[name] is not None:
            _text(config[name], name)
    for name in ("use_raw", "run_cnv", "run_malignancy_score"):
        if type(config[name]) is not bool:
            raise ValueError(f"{name} must be explicitly boolean")
    if config["use_raw"] and config["layer"] is not None:
        raise ValueError("Choose either layer or use_raw=True, not both")
    for name in ("threshold", "suspect_threshold"):
        value = config[name]
        if type(value) not in (int, float) or not math.isfinite(value) or not 0 <= value <= 1:
            raise ValueError(f"{name} must be finite and between 0 and 1")
    if config["suspect_threshold"] > config["threshold"]:
        raise ValueError("suspect_threshold must not exceed threshold")
    for flag, score, provenance in (
        ("run_cnv", "cnv_score_key", "cnv_provenance"),
        ("run_malignancy_score", "precomputed_signature_key", "signature_provenance"),
    ):
        if config[flag] and config[score] is not None:
            raise ValueError(f"Choose generation via {flag} or explicit {score}, not both")
        if config[flag] and config["species"] != "human":
            raise ValueError(
                f"{flag} currently supports human generation only; declare an external score for other species"
            )
        if config[flag] or config[score] is not None:
            _text(config[provenance], provenance)
        elif config[provenance] is not None:
            raise ValueError(f"Disabled evidence requires {provenance}=None")
    references = config["reference_labels"]
    if config["run_cnv"]:
        if (
            not isinstance(references, list)
            or not references
            or any(not isinstance(value, str) or not value.strip() for value in references)
            or len(set(references)) != len(references)
        ):
            raise ValueError("Generated CNV requires explicit nonempty unique reference_labels")
    elif config["cnv_layer"] is not None or references is not None:
        raise ValueError("Without CNV generation, cnv_layer and reference_labels must be None")


def _validate_resource(resource, species):
    fields = {"resource_id", "version", "species", "case_sensitive", "evidence_role", "genes"}
    if not isinstance(resource, dict) or set(resource) != fields:
        raise ValueError(f"Tumor context resource requires exactly {sorted(fields)}")
    for name in ("resource_id", "version", "species"):
        _text(resource[name], f"resource.{name}")
    if resource["species"] != species:
        raise ValueError("Resource species must match the declared expression species")
    if resource["evidence_role"] != "tumor_marker_context":
        raise ValueError(
            "resource.evidence_role must be tumor_marker_context, not malignancy validation"
        )
    if type(resource["case_sensitive"]) is not bool:
        raise ValueError("resource.case_sensitive must be boolean")
    genes = resource["genes"]
    if not isinstance(genes, list) or not genes:
        raise ValueError("resource.genes must be a nonempty list")
    for gene in genes:
        _text(gene, "resource gene")
        if gene != gene.strip():
            raise ValueError("Resource genes cannot contain surrounding whitespace")
    normalized = genes if resource["case_sensitive"] else [gene.upper() for gene in genes]
    if len(set(normalized)) != len(normalized):
        raise ValueError("Resource genes must be unique under the declared case policy")


def _working_data(data):
    """Own metadata while sharing read-only matrices in their original gene domains."""
    if data.isbacked:
        raise ValueError("Malignancy candidates require in-memory expression matrices")
    if not data.obs.columns.is_unique or not data.var.columns.is_unique:
        raise ValueError("Candidate inputs require unique observation and feature columns")
    if (
        data.n_obs == 0
        or not data.obs_names.is_unique
        or any(pd.isna(value) or not str(value).strip() for value in data.obs_names)
        or not data.obs_names.astype(str).is_unique
    ):
        raise ValueError("Candidate inputs require nonempty unique cell identifiers")
    working = AnnData(X=data.X, obs=data.obs.copy(deep=True), var=data.var.copy(deep=True))
    for name, matrix in data.layers.items():
        working.layers[name] = matrix
    if data.raw is not None:
        working.raw = AnnData(
            X=data.raw.X, obs=data.obs.copy(deep=True), var=data.raw.var.copy(deep=True)
        )
    return working


def _cell_table(table):
    result = table.copy(deep=True)
    result.insert(0, "cell_id", table.index.to_numpy(copy=True))
    result = result.reset_index(drop=True)
    result["needs_review"] = True
    result["status"] = "review_required"
    return result


def _malignancy_candidates(data, resource, *, config, _output_root):
    """Run native heuristic interpretation without applying a reviewed identity."""
    from ..analysis.annotation.expression import (
        resolve_annotation_expression,
        validate_annotation_cluster_ids,
    )
    from ..tumor.malignancy.interpretation import run_malignancy_interpretation
    from ..utils.manager import Manager

    _validate_config({"config": config})
    _validate_resource(resource, config["species"])
    working = _working_data(data)
    for key in (config["annotation_key"], config["cluster_key"]):
        if key is not None:
            validate_annotation_cluster_ids(working, key)
    expression = resolve_annotation_expression(
        working, layer=config["layer"], use_raw=config["use_raw"]
    )
    if not resource["case_sensitive"] and expression.var_names.str.upper().has_duplicates:
        raise ValueError("Ambiguous feature IDs under case-insensitive tumor marker matching")
    payload = {
        "metadata": {
            name: resource[name] for name in ("resource_id", "version", "species", "evidence_role")
        },
        "types": [{"name": "tumor_marker_context", "markers": resource["genes"]}],
    }
    marker_path = Path(_output_root) / "_tumor_marker_resource.json"
    with marker_path.open("x", encoding="utf-8") as stream:
        json.dump(payload, stream, sort_keys=True, ensure_ascii=False, allow_nan=False)
    manager = Manager(str(marker_path), case_sensitive=resource["case_sensitive"])
    table = run_malignancy_interpretation(
        working,
        marker_manager=manager,
        key_added=_CALL,
        score_key=_SCORE,
        **{name: value for name, value in config.items() if name not in _PROVENANCE},
    ).copy(deep=True)
    table["needs_review"] = True
    table["status"] = "review_required"
    saved = working.uns["sclucid"]["analysis"]["malignancy"]
    columns = [
        _CALL,
        _SCORE,
        *[
            f"{_CALL}_{suffix}"
            for suffix in ("confidence", "basis", "evidence_complete", "needs_review")
        ],
    ]
    cells = _cell_table(working.obs[columns])
    evidence = _cell_table(saved["malignancy_interpretation_evidence"])
    sources = deepcopy(saved["malignancy_interpretation_sources"])
    summary = deepcopy(saved["malignancy_interpretation_summary"])
    summary.update(status="review_required", needs_review=True)
    resource_digest = hashlib.sha256(
        json.dumps(
            resource,
            sort_keys=True,
            ensure_ascii=False,
            separators=(",", ":"),
            allow_nan=False,
        ).encode("utf-8")
    ).hexdigest()
    return {
        "table": table,
        "cells": cells,
        "evidence": evidence,
        "sources": sources,
        "summary": summary,
        "resource": deepcopy(resource),
        "audit": {
            "config": deepcopy(config),
            "resource_sha256": resource_digest,
            "resource_id": resource["resource_id"],
            "resource_version": resource["version"],
            "resource_role": resource["evidence_role"],
            "source": {
                "kind": (
                    "raw"
                    if config["use_raw"]
                    else ("layer" if config["layer"] is not None else "X")
                ),
                "layer": config["layer"],
                "use_raw": config["use_raw"],
                "species": config["species"],
                "gene_ids": expression.var_names.tolist(),
                "n_cells": int(expression.n_obs),
                "n_features": int(expression.n_vars),
            },
            "provenance": {name: config[name] for name in sorted(_PROVENANCE)},
            "provenance_verified": False,
            "native_parameters": deepcopy(saved["malignancy_interpretation_params"]),
            "inference_level": "descriptive_cell_level_malignancy_candidates",
            "status": "review_required",
            "needs_review": True,
            "scientific_validation": "NOT_EVALUATED",
            "claim_boundary": "Tumor marker context and heuristic scores are reviewable evidence, "
            "not independently validated malignancy, calibrated probabilities or tumor purity.",
        },
    }


def malignancy_adapters(builder):
    """Declare Q02 candidate evidence with no reviewed cell-annotation output."""
    return {
        "malignancy_candidates": builder(
            ["Q02"],
            {"data": "h5ad", "resource": "json"},
            {
                "table": "table",
                "cells": "table",
                "evidence": "table",
                "sources": "json",
                "summary": "json",
                "resource": "json",
                "audit": "json",
            },
            _malignancy_candidates,
            [
                "Heuristic malignancy candidates retain missing requested evidence and require explicit review; "
                "generated CNV/signature evidence currently supports human inputs only."
            ],
            uses_workspace=True,
            parameter_validator=_validate_config,
        )
    }
