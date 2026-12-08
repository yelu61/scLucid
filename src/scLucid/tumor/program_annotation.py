"""Experimental frozen expression-program definitions and offline ORA (N4)."""

from __future__ import annotations

import hashlib
import importlib.metadata
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests

from ..utils._table_io import read_table
from .programs import _feature_divisors, _file_hash, _integer, _write_json, load_program_run
from .programs_joint import _save_tables

__all__ = ["freeze_program_reference", "load_program_reference", "annotate_programs"]


def _digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, allow_nan=False).encode()).hexdigest()


def _read_analysis(directory):
    root = Path(directory).resolve()
    record = json.loads((root / "analysis.json").read_text())
    if not record.get("tables") or not set(record["tables"].values()).issubset(record["artifacts"]):
        raise ValueError("Incomplete analysis table manifest")
    for name, digest in record["artifacts"].items():
        path = (root / name).resolve()
        if not path.is_relative_to(root) or not path.is_file() or _file_hash(path) != digest:
            raise ValueError(f"Missing or changed analysis artifact: {name}")
    return {
        **{k: read_table(root / p) for k, p in record["tables"].items()},
        "manifest": record,
    }


def _save(directory, tables, settings, parents):
    root = Path(directory).resolve()
    root.mkdir(parents=True, exist_ok=False)
    record = _save_tables(root, tables, settings, parents)
    record["source_sha256"] = _file_hash(__file__)
    record["schema_version"] = 1
    record["versions"] = {
        p: importlib.metadata.version(p) for p in ("numpy", "pandas", "scipy", "statsmodels")
    }
    _write_json(root / "analysis.json", record)
    return {**tables, "manifest": record}


def _discovery_patient_roles(values):
    """Retain known real units while flagging missing or pooled provenance."""
    if not isinstance(values, list) or not values:
        return [], False
    known = [
        value
        for value in values
        if isinstance(value, str) and value.strip() and value != "__pooled__"
    ]
    complete = len(known) == len(values) and len(set(known)) == len(known)
    return sorted(set(known)), complete


def freeze_program_reference(source_dir, *, output_dir, definition_note: str) -> dict:
    """Freeze a local N1, joint N2 root or N3 catalogue for annotation/projection.

    All projectable spectra become L1 relative count-space weights with unit
    gene scaling. Projection against this new dictionary estimates count-space
    exposures; its fractions differ from N1 scaled-count usage and gene scores.
    The complete dictionary (including private factors) defines these fractions.
    Source membership/status is preserved, never upgraded by projection.
    N3 coverage-unassigned programs remain in the catalogue but are not projected.
    No expression data or outcomes are used to choose new factors here.

    ``discovery_patient_ids`` retains declared discovery roles, including joint
    discovery patients later excluded from fitting. Actual fitted membership is
    kept separately. ``discovery_roles_recorded`` is false when complete real
    source identities cannot be recovered; a pooled engine identifier is not a
    patient. Recorded roles describe provenance, not independent validation.
    """
    if not isinstance(definition_note, str) or not definition_note.strip():
        raise ValueError("Describe the frozen definition and intended use")
    root = Path(source_dir).resolve()
    parents = {"source_dir": str(root)}
    cell_ids = []
    if (root / "manifest.json").exists() or (root / "fit" / "manifest.json").exists():
        joint = (root / "fit" / "manifest.json").exists()
        fit_root = root / "fit" if joint else root
        fit = load_program_run(fit_root)
        m = fit["manifest"]
        if m["status"] != "complete" or fit["spectra"].empty:
            raise ValueError("Cannot freeze a non-estimable fit without spectra")
        if m["scope"] == "joint_discovery" and not joint:
            raise ValueError("Supply the joint root to retain original patient/specimen provenance")
        cfg = m["config"]
        weights = fit["spectra"].mul(_feature_divisors(fit), axis=1)
        weights = weights.div(weights.sum(axis=1), axis=0)
        if joint:
            source = _read_analysis(root)
            if source["manifest"]["parents"]["fit_manifest_sha256"] != _file_hash(
                fit_root / "manifest.json"
            ):
                raise ValueError("Joint source does not match its embedded fit")
            units = (
                source["sampling"]
                .loc[source["sampling"].selected_for_fit, ["sample_id", "patient_id"]]
                .drop_duplicates()
            )
            declared, declared_complete = _discovery_patient_roles(
                source["manifest"]["settings"].get("discovery_patients")
            )
            fitted, fitted_complete = _discovery_patient_roles(
                units.patient_id.drop_duplicates().tolist()
            )
            discovery_patient_ids = sorted(set(declared) | set(fitted))
            discovery_roles_recorded = (
                declared_complete and fitted_complete and set(fitted).issubset(declared)
            )
            parents["joint_manifest_sha256"] = _file_hash(root / "analysis.json")
        else:
            units = pd.DataFrame([{"sample_id": cfg["sample_id"], "patient_id": cfg["patient_id"]}])
            discovery_patient_ids, discovery_roles_recorded = _discovery_patient_roles(
                [cfg.get("patient_id")]
            )
            discovery_roles_recorded = (
                discovery_roles_recorded and m["scope"] == "single_specimen_exploratory"
            )
        members = pd.DataFrame(
            [
                {
                    "program_id": p,
                    "source_program_id": p,
                    "run_hash": m["run_hash"],
                    **unit,
                    "status": "not_assessed",
                }
                for p in weights.index
                for unit in units.to_dict("records")
            ]
        )
        catalogue = pd.DataFrame(index=weights.index)
        catalogue["source_status"] = "not_assessed"
        catalogue["source_kind"] = "joint" if joint else "single_specimen"
        catalogue["projectable"] = True
        catalogue["fit_status"] = (
            "ok"
            if fit["diagnostics"].loc[fit["diagnostics"].selected, "status"].eq("ok").all()
            else "review"
        )
        cell_ids = m.get("cell_ids", [])
        parents["fit_manifest_sha256"] = _file_hash(fit_root / "manifest.json")
        species, assay = cfg["species"], cfg["assay"]
        originals = weights.rename_axis("program_id").stack().rename("weight").reset_index()
        originals.columns = ["program_id", "gene_id", "weight"]
    else:
        source = _read_analysis(root)
        required = {"membership", "candidates", "consensus_weights", "local_weights"}
        if not required.issubset(source):
            raise ValueError("Expected a local fit, joint root or N3 meta-program result")
        cfg = source["manifest"]["settings"]
        weights = source["consensus_weights"].copy()
        members = (
            source["membership"].reset_index().rename(columns={"program_id": "source_program_id"})
        )
        members["program_id"] = members.meta_program_id.fillna(members.source_program_id)
        catalogue = (
            members.groupby("program_id", sort=True).status.first().to_frame("source_status")
        )
        catalogue["source_kind"] = "meta_program"
        catalogue["projectable"] = catalogue.index.isin(weights.index)
        catalogue["fit_status"] = "review" if cfg["allow_review"] else "ok"
        originals = source["local_weights"].copy()
        species, assay = cfg["species"], cfg["assay"]
        parents["meta_manifest_sha256"] = _file_hash(root / "analysis.json")
        # Source IDs only; do not require access to training files at projection time.
        local_runs = source["manifest"]["parents"]["local_runs"]
        discovery_patient_ids = []
        discovery_roles_recorded = bool(local_runs)
        for item in local_runs:
            fit = load_program_run(item["path"])
            if _file_hash(Path(item["path"]) / "manifest.json") != item["manifest_sha256"]:
                raise ValueError("Changed local parent of meta-program source")
            cell_ids.extend(fit["manifest"].get("cell_ids", []))
            local_ids, complete = _discovery_patient_roles(
                [fit["manifest"]["config"].get("patient_id")]
            )
            discovery_patient_ids.extend(local_ids)
            discovery_roles_recorded = (
                discovery_roles_recorded
                and complete
                and fit["manifest"]["scope"] == "single_specimen_exploratory"
            )
        discovery_patient_ids = sorted(set(discovery_patient_ids))
    catalogue.index.name = "program_id"
    for field in ["patient_id", "sample_id"]:
        catalogue[f"source_{field}s"] = [
            json.dumps(sorted(set(members.loc[members.program_id == p, field])))
            for p in catalogue.index
        ]
    weights = weights.reindex(index=sorted(weights.index), columns=sorted(weights.columns))
    weights.index.name = "program_id"
    if not weights.empty and (
        not np.isfinite(weights.to_numpy()).all()
        or (weights < 0).any().any()
        or not np.allclose(weights.sum(axis=1), 1)
    ):
        raise ValueError("Invalid count-scale reference weights")
    identity = dict(
        species=species,
        assay=assay,
        discovery_patient_ids=discovery_patient_ids,
        discovery_roles_recorded=discovery_roles_recorded,
        parents=parents,
        catalogue=json.loads(catalogue.to_json(orient="split")),
        weights=json.loads(weights.to_json(orient="split", double_precision=15)),
    )
    definition_id = "REF_" + _digest(identity)
    catalogue["definition_id"] = definition_id
    return _save(
        output_dir,
        {
            "catalogue": catalogue,
            "spectra": weights,
            "membership": members,
            "local_weights": originals,
        },
        dict(
            kind="frozen_program_reference",
            definition_id=definition_id,
            species=species,
            assay=assay,
            definition_note=definition_note,
            cell_ids=sorted(set(cell_ids)),
            discovery_patient_ids=discovery_patient_ids,
            discovery_roles_recorded=discovery_roles_recorded,
            representation="L1 relative count-space; unit gene scaling",
            scope="frozen discovery dictionary; no validated recurrence or transport",
        ),
        parents,
    )


def load_program_reference(directory) -> dict:
    """Read a self-contained frozen reference after table integrity checks."""
    result = _read_analysis(directory)
    if (
        result["manifest"].get("schema_version") != 1
        or result["manifest"]["settings"].get("kind") != "frozen_program_reference"
    ):
        raise ValueError("Not a supported frozen program reference")
    if not {"catalogue", "spectra", "membership", "local_weights"}.issubset(result):
        raise ValueError("Incomplete frozen reference")
    return result


def annotate_programs(
    reference_dir,
    *,
    gene_sets: dict[str, list[str]],
    background: list[str],
    resource_name: str,
    resource_version: str,
    resource_species: str,
    output_dir,
    top_n: int = 50,
    min_set_size: int = 3,
    max_set_size: int = 500,
    fdr: float = 0.05,
    term_categories: dict[str, str] | None = None,
    analyst_labels: dict[str, str] | None = None,
    analyst_note: str | None = None,
) -> dict:
    """Offline ORA of positive top-weight genes; no fabricated DE statistics.

    Require the explicit complete reference gene universe as background. Resource
    terms are intersected with this universe before size filtering/testing. BH
    covers ALL estimable program × term tests in this call, including zero hits.
    Term membership, coverage, selected genes, p/q and separate analyst labels
    are saved. This is exploratory annotation conditional on the discovery genes,
    not evidence of condition effects, causal mechanisms or CNV causation.
    """
    ref = load_program_reference(reference_dir)
    cfg = ref["manifest"]["settings"]
    if resource_species != cfg["species"]:
        raise ValueError("Resource species does not match reference")
    for value in [resource_name, resource_version]:
        if not isinstance(value, str) or not value.strip():
            raise ValueError("Explicit resource name/version required")
    top_n = _integer(top_n, "top_n")
    min_set_size = _integer(min_set_size, "min_set_size")
    max_set_size = _integer(max_set_size, "max_set_size", min_set_size)
    if not 0 < fdr < 1:
        raise ValueError("fdr must be in (0, 1)")
    weights = ref["spectra"]
    if (
        not isinstance(background, list)
        or len(set(background)) != len(background)
        or set(background) != set(weights.columns)
    ):
        raise ValueError("Background must explicitly equal the complete reference gene universe")
    if not isinstance(gene_sets, dict) or not gene_sets:
        raise ValueError("Provide explicit nonempty offline gene sets")
    for term, genes in gene_sets.items():
        if (
            not isinstance(term, str)
            or not term.strip()
            or not isinstance(genes, list)
            or not genes
            or any(not isinstance(g, str) or not g.strip() for g in genes)
            or len(set(genes)) != len(genes)
        ):
            raise ValueError("Gene sets require nonempty term IDs and unique nonempty gene lists")
    categories = term_categories or {}
    if not set(categories).issubset(gene_sets) or any(
        c not in {"function", "cell_cycle", "stress", "lineage", "cnv_associated", "technical"}
        for c in categories.values()
    ):
        raise ValueError("Unknown term/category")
    labels = analyst_labels or {}
    if not set(labels).issubset(ref["catalogue"].index) or any(
        not isinstance(v, str) or not v.strip() for v in labels.values()
    ):
        raise ValueError("Analyst labels require known program IDs and nonempty text")
    if labels and (not isinstance(analyst_note, str) or not analyst_note.strip()):
        raise ValueError("Analyst labels require a separate source/rationale note")
    universe = set(background)
    queries = {
        p: list(
            row[row > 0].sort_index().sort_values(ascending=False, kind="stable").head(top_n).index
        )
        for p, row in weights.iterrows()
    }
    rows = []
    for p in ref["catalogue"].index:
        query = set(queries.get(p, []))
        for term, genes in sorted(gene_sets.items()):
            measured = set(genes) & universe
            estimable = bool(query) and min_set_size <= len(measured) <= max_set_size
            hits = sorted(query & measured)
            rows.append(
                dict(
                    program_id=p,
                    term=term,
                    category=categories.get(term, "function"),
                    n_background=len(universe),
                    n_query=len(query),
                    n_set=len(genes),
                    n_set_measured=len(measured),
                    gene_coverage=len(measured) / len(genes),
                    n_overlap=len(hits),
                    overlap_genes=json.dumps(hits),
                    p_value=(
                        float(hypergeom.sf(len(hits) - 1, len(universe), len(measured), len(query)))
                        if estimable
                        else np.nan
                    ),
                    status="ok" if estimable else "non_estimable",
                    reason=(
                        ""
                        if estimable
                        else ("no_projectable_program" if not query else "set_size_outside_bounds")
                    ),
                )
            )
    enrichment = pd.DataFrame(rows)
    valid = enrichment.status.eq("ok")
    enrichment["q_value"] = np.nan
    if valid.any():
        enrichment.loc[valid, "q_value"] = multipletests(
            enrichment.loc[valid, "p_value"], method="fdr_bh"
        )[1]
    annotations = ref["catalogue"].copy()
    annotations["reference_terms"] = [
        json.dumps(
            sorted(
                enrichment.loc[
                    (enrichment.program_id == p)
                    & (enrichment.q_value <= fdr)
                    & (enrichment.n_overlap > 0),
                    "term",
                ]
            )
        )
        for p in annotations.index
    ]
    annotations["annotation_status"] = np.where(
        annotations.reference_terms.ne("[]"), "reference_supported", "unannotated"
    )
    testable = set(enrichment.loc[valid, "program_id"])
    annotations.loc[~annotations.index.isin(testable), "annotation_status"] = "non_estimable"
    annotations.loc[~annotations.projectable, "annotation_status"] = "non_estimable"
    annotations["annotation_reason"] = [
        (
            "no_projectable_program"
            if not annotations.loc[p, "projectable"]
            else (
                "no_testable_gene_sets"
                if p not in testable
                else (
                    "no_supported_reference_terms"
                    if annotations.loc[p, "reference_terms"] == "[]"
                    else ""
                )
            )
        )
        for p in annotations.index
    ]
    annotations["analyst_label"] = pd.Series(labels, dtype=object).reindex(annotations.index)
    query_table = pd.DataFrame(
        [
            dict(program_id=p, gene_id=g, rank=i + 1, weight=float(weights.loc[p, g]))
            for p, genes in queries.items()
            for i, g in enumerate(genes)
        ],
        columns=["program_id", "gene_id", "rank", "weight"],
    )
    resource = pd.DataFrame(
        [
            dict(term=t, gene_id=g, in_background=g in universe)
            for t, genes in sorted(gene_sets.items())
            for g in sorted(genes)
        ]
    )
    return _save(
        output_dir,
        dict(
            annotations=annotations,
            enrichment=enrichment,
            query_genes=query_table,
            resource_genes=resource,
        ),
        dict(
            kind="program_annotation",
            definition_id=cfg["definition_id"],
            resource_name=resource_name,
            resource_version=resource_version,
            resource_species=resource_species,
            resource_sha256=_digest({t: sorted(g) for t, g in sorted(gene_sets.items())}),
            background=sorted(background),
            top_n=top_n,
            min_set_size=min_set_size,
            max_set_size=max_set_size,
            fdr=fdr,
            term_categories=categories,
            analyst_note=analyst_note,
            multiplicity_family="all estimable program x term tests in this call",
            method="hypergeometric upper-tail ORA; BH",
            ranking="positive relative count-space weights; gene-ID tie break",
        ),
        dict(reference_manifest_sha256=_file_hash(Path(reference_dir) / "analysis.json")),
    )
