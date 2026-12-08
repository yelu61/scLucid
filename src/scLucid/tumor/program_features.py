"""Specimen-level frozen-program features for existing Q1/Q2 inference (N4)."""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from ..analysis.scoring import summarize_sample_scores
from ..utils import _table_io
from .program_annotation import _digest, _read_analysis, _save, load_program_reference
from .programs import _file_hash, _integer, _write_json

__all__ = ["build_program_sample_features"]


def build_program_sample_features(
    projection_dir,
    *,
    reference_dir,
    output_dir,
    annotation_dir=None,
    sample_metadata: pd.DataFrame | None = None,
    min_cells: int = 20,
    min_valid_fraction: float = 0.8,
    active_threshold: float | None = None,
) -> dict:
    """Export complete specimen × frozen-program features without patient pooling.

    Only a hash-verified N4 reference projection is accepted. Source/private
    status and annotation are carried separately from numerical estimability.
    Means and optional fractions above a prespecified usage threshold use valid
    projected malignant cells, with selected/valid/input denominators saved.
    This is activity, not cell-type abundance or a gene-set score. Missing,
    out-of-scope and zero-count cells are not zeros. Insufficient counts/coverage
    or convergence-review fits retain NaN features and explicit reasons.

    ``sample_table`` is wide, one row per specimen including declared specimens
    with no cells. Q1 uses compare_sample_scores with patient_id as the explicit
    experimental unit (and genuine pairing when applicable). Q2 uses
    analyze_ecosystem_covariation with unit_col='patient_id' and the new explicit
    program_usage_fraction scale. Both retain their repeated-patient guards.
    A repeated-region/time-point patient is not automatically pooled here.
    ``feature_definition`` versions the entire basis and projection/summary
    rules; combining columns from independently fitted dictionaries is invalid.
    Query/reference assay identities and the declared transfer policy also enter
    the feature definition; equal numbers do not make distinct assays equivalent.
    """
    ref = load_program_reference(reference_dir)
    projection = _read_analysis(projection_dir)
    cfg = ref["manifest"]["settings"]
    pcfg = projection["manifest"]["settings"]
    ref_hash = _file_hash(Path(reference_dir) / "analysis.json")
    if (
        pcfg.get("reference_definition_id") != cfg["definition_id"]
        or projection["manifest"]["parents"].get("manifest_sha256") != ref_hash
    ):
        raise ValueError("Projection does not use this exact frozen reference")
    min_cells = _integer(min_cells, "min_cells")
    if not 0 < min_valid_fraction <= 1:
        raise ValueError("min_valid_fraction must be in (0, 1]")
    if active_threshold is not None and (
        not np.isfinite(active_threshold) or not 0 <= active_threshold <= 1
    ):
        raise ValueError("active_threshold must be in [0, 1]")
    audit = projection["cell_audit"].copy()
    if audit[["sample_id", "patient_id"]].isna().any().any() or not all(
        isinstance(x, str) and x.strip()
        for x in audit[["sample_id", "patient_id"]].to_numpy().ravel()
    ):
        raise ValueError("Complete sample/patient IDs required for the sample denominator")
    observed = audit[["sample_id", "patient_id"]].drop_duplicates()
    if observed.sample_id.duplicated().any():
        raise ValueError("A specimen maps to multiple patients")
    metadata = observed if sample_metadata is None else sample_metadata.copy()
    if (
        not metadata.columns.is_unique
        or not {"sample_id", "patient_id"}.issubset(metadata)
        or metadata.empty
        or metadata.isna().any().any()
    ):
        raise ValueError("Complete specimen metadata required")
    if metadata.sample_id.duplicated().any() or not all(
        isinstance(x, str) and x.strip()
        for x in metadata[["sample_id", "patient_id"]].to_numpy().ravel()
    ):
        raise ValueError("One metadata row per specimen with string IDs required")
    mapping = metadata.set_index("sample_id").patient_id
    if not set(observed.sample_id).issubset(mapping.index) or any(
        mapping.loc[row.sample_id] != row.patient_id for row in observed.itertuples()
    ):
        raise ValueError("Metadata conflicts with projection specimen/patient mapping")
    catalogue = ref["catalogue"].copy()
    parents = dict(
        reference_manifest_sha256=ref_hash,
        projection_manifest_sha256=_file_hash(Path(projection_dir) / "analysis.json"),
    )
    if annotation_dir is not None:
        annotation = _read_analysis(annotation_dir)
        if (
            annotation["manifest"]["settings"].get("kind") != "program_annotation"
            or annotation["manifest"]["parents"].get("reference_manifest_sha256") != ref_hash
        ):
            raise ValueError("Annotation uses a different reference")
        catalogue = annotation["annotations"].copy()
        parents["annotation_manifest_sha256"] = _file_hash(Path(annotation_dir) / "analysis.json")
    else:
        catalogue["annotation_status"] = "not_run"
        catalogue["reference_terms"] = "[]"
        catalogue["analyst_label"] = None
    # Projection's selected index includes zero-count and rejected cells.
    fractions = projection["usage_fraction"]
    valid_ids = audit.index[audit.status.eq("projected")]
    projected = fractions.reindex(valid_ids)
    if (
        not np.isfinite(projected.to_numpy()).all()
        or (projected < 0).any().any()
        or (projected > 1 + 1e-10).any().any()
    ):
        raise ValueError("Invalid projected usage fractions")
    eligible_obs = audit.loc[valid_ids, ["sample_id", "patient_id"]].join(projected)
    eligible_obs["population"] = "selected_malignant"
    keys = list(fractions.columns)
    if set(keys) & {"sample_id", "patient_id", "population", "n_cells", "eligible"}:
        raise ValueError("Program IDs conflict with aggregation columns")
    means = (
        summarize_sample_scores(
            ad.AnnData(obs=eligible_obs),
            keys,
            sample_col="sample_id",
            groupby="population",
            metadata_cols=["patient_id"],
            min_cells=min_cells,
        ).set_index("sample_id")
        if len(valid_ids)
        else pd.DataFrame(columns=keys)
    )
    rules = dict(
        definition_id=cfg["definition_id"],
        summary_source_sha256=_file_hash(__file__),
        table_io_source_sha256=_file_hash(_table_io.__file__),
        projection_source_sha256=projection["manifest"]["source_sha256"],
        species=cfg["species"],
        assay=cfg["assay"],
        reference_assay=pcfg.get("reference_assay", cfg["assay"]),
        query_assay=pcfg.get("query_assay", pcfg["assay"]),
        cross_assay_projection=pcfg.get("cross_assay_projection", pcfg["assay"] != cfg["assay"]),
        allow_assay_mismatch=pcfg.get("allow_assay_mismatch", False),
        assay_transfer_reason=pcfg.get("assay_transfer_reason"),
        malignant_key=pcfg["malignant_key"],
        malignant_labels=pcfg["malignant_labels"],
        layer=pcfg["layer"],
        representation=pcfg["representation"],
        measured_model_genes=pcfg["measured_model_genes"],
        min_gene_coverage=pcfg["min_gene_coverage"],
        min_spectrum_coverage=pcfg["min_spectrum_coverage"],
        max_relative_error=pcfg["max_relative_error"],
        projection_max_iter=pcfg["max_iter"],
        projection_tol=pcfg["tol"],
        min_cells=min_cells,
        min_valid_fraction=min_valid_fraction,
        active_threshold=active_threshold,
        comparison=">",
        units="mean frozen count-space usage fraction",
        denominator="valid projected selected malignant cells per specimen",
    )
    feature_definition = "FEATURE_" + _digest(rules)
    rows = []
    for sample in sorted(metadata.sample_id):
        block = audit.loc[audit.sample_id.eq(sample)]
        selected = block.index.intersection(fractions.index)
        valid = block.index.intersection(valid_ids)
        coverage = len(valid) / len(selected) if len(selected) else np.nan
        for program, definition in catalogue.iterrows():
            reason = (
                "source_program_unprojectable"
                if not definition.projectable
                else (
                    "no_selected_malignant_cells"
                    if not len(selected)
                    else (
                        "insufficient_valid_cells"
                        if len(valid) < min_cells
                        else (
                            "insufficient_valid_fraction"
                            if coverage < min_valid_fraction
                            else (
                                "convergence_review"
                                if pcfg["convergence_warnings"] or definition.fit_status != "ok"
                                else ""
                            )
                        )
                    )
                )
            )
            values = fractions.loc[valid, program] if program in keys else pd.Series(dtype=float)
            rows.append(
                dict(
                    sample_id=sample,
                    patient_id=mapping.loc[sample],
                    program_id=program,
                    definition_id=cfg["definition_id"],
                    feature_definition=feature_definition,
                    source_kind=definition.source_kind,
                    source_status=definition.source_status,
                    source_patient_ids=definition.source_patient_ids,
                    source_sample_ids=definition.source_sample_ids,
                    fit_status=definition.fit_status,
                    annotation_status=definition.annotation_status,
                    n_input=len(block),
                    n_selected=len(selected),
                    n_valid=len(valid) if definition.projectable else 0,
                    n_excluded=len(selected) - (len(valid) if definition.projectable else 0),
                    n_missing_label=int(block.status.eq("missing_label").sum()),
                    valid_fraction=(
                        coverage if definition.projectable else (0.0 if len(selected) else np.nan)
                    ),
                    gene_coverage=(
                        float(projection["coverage"].loc[program, "gene_coverage"])
                        if definition.projectable
                        else np.nan
                    ),
                    spectrum_coverage=(
                        float(projection["coverage"].loc[program, "spectrum_coverage"])
                        if definition.projectable
                        else np.nan
                    ),
                    mean_usage_fraction=float(means.loc[sample, program]) if not reason else np.nan,
                    within_sample_sd=(
                        float(values.std(ddof=1)) if not reason and len(values) > 1 else np.nan
                    ),
                    active_cell_fraction=(
                        float((values > active_threshold).mean())
                        if not reason and active_threshold is not None
                        else np.nan
                    ),
                    active_threshold=active_threshold,
                    denominator=rules["denominator"],
                    units=rules["units"],
                    status=(
                        "ok"
                        if not reason
                        else ("review" if reason == "convergence_review" else "non_estimable")
                    ),
                    reason=reason,
                )
            )
    features = pd.DataFrame(rows)
    feature_cols = [f"usage::{p}" for p in catalogue.index]
    reserved = {"feature_definition", "definition_id", *feature_cols}
    if set(metadata.columns) & reserved:
        raise ValueError("Metadata collides with feature definition/output columns")
    wide = features.pivot(index="sample_id", columns="program_id", values="mean_usage_fraction")
    wide = (
        wide.reindex(columns=catalogue.index).rename(columns=lambda p: f"usage::{p}").reset_index()
    )
    wide = metadata.merge(wide, on="sample_id", validate="one_to_one")
    wide["definition_id"], wide["feature_definition"] = cfg["definition_id"], feature_definition
    catalogue["feature_column"] = feature_cols
    catalogue["feature_definition"] = feature_definition
    result = _save(
        output_dir,
        dict(
            features=features,
            sample_table=wide,
            feature_definitions=catalogue,
            source_membership=ref["membership"],
            cell_audit=audit,
        ),
        dict(
            kind="program_sample_features",
            **rules,
            feature_definition=feature_definition,
            feature_cols=feature_cols,
            experimental_unit_col="patient_id",
            sample_col="sample_id",
            feature_scale="program_usage_fraction",
            inference="not_run; retain Q1/Q2 unit and pairing guards",
        ),
        parents,
    )
    result["manifest"]["source_sha256"] = _file_hash(__file__)
    _write_json(Path(output_dir).resolve() / "analysis.json", result["manifest"])
    return result
