"""Frozen-program discovery/measurement handoffs over existing tumor functions.

Directories are owned by the runtime; statistical choices and discovery roles
are explicit. Independent evaluation here means disjoint declared identifiers,
not independently established biological truth or validated model transport.
"""

from __future__ import annotations

import inspect
import json
import math
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

import pandas as pd

from .artifact_types import DIRECTORY_KINDS as DIRECTORY_KINDS
from .store import file_record, write_json


def _functions():
    from ..tumor.program_annotation import annotate_programs, freeze_program_reference
    from ..tumor.programs_joint import project_malignant_programs, run_joint_malignant_programs

    return dict(
        program_discovery=run_joint_malignant_programs,
        program_projection=project_malignant_programs,
        program_annotation=annotate_programs,
        program_freeze=freeze_program_reference,
    )


_REQUIRED = {
    "program_discovery": {
        "sample_key",
        "patient_key",
        "malignant_key",
        "discovery_patients",
        "cells_per_patient",
        "genes",
        "species",
        "assay",
        "selection_note",
        "counts_provenance",
        "ranks",
        "selected_rank",
        "rank_selection_reason",
        "layer",
        "method",
        "min_cells",
        "balanced",
        "random_state",
        "sampling_random_state",
        "n_restarts",
        "max_iter",
        "max_relative_error",
        "zero_variance_policy",
    },
    "program_projection": {
        "sample_key",
        "patient_key",
        "malignant_key",
        "species",
        "assay",
        "layer",
        "min_cells",
        "min_gene_coverage",
        "min_spectrum_coverage",
        "max_relative_error",
        "max_iter",
        "tol",
        "allow_assay_mismatch",
    },
    "program_annotation": {
        "resource_name",
        "resource_version",
        "resource_species",
        "top_n",
        "min_set_size",
        "max_set_size",
        "fdr",
    },
}


def validate_program_parameters(name, parameters):
    if name in _REQUIRED:
        config = parameters.get("config")
        reserved = {
            "adata",
            "source_dir",
            "model_dir",
            "reference_dir",
            "output_dir",
            "resume",
            "gene_sets",
            "background",
        }
        function = _functions()[name]
        allowed = set(inspect.signature(function).parameters) - reserved
        if (
            not isinstance(config, dict)
            or not _REQUIRED[name].issubset(config)
            or set(config) - allowed
        ):
            raise ValueError(
                f"{name} config must declare {_REQUIRED[name]} and cannot override runtime-owned inputs/outputs"
            )
        for key in {
            "sample_key",
            "patient_key",
            "malignant_key",
            "species",
            "assay",
            "layer",
            "selection_note",
            "counts_provenance",
            "rank_selection_reason",
            "resource_name",
            "resource_version",
            "resource_species",
        } & config.keys():
            if not isinstance(config[key], str) or not config[key].strip():
                raise ValueError(f"Declare nonempty {key}")
        for key in {"random_state", "sampling_random_state"} & config.keys():
            if type(config[key]) is not int or not 0 <= config[key] < 2**32:
                raise ValueError(f"{key} must be an explicit nonnegative integer < 2**32")
        if name == "program_discovery":
            if config["method"] not in {"nmf", "cnmf"}:
                raise ValueError("Select an explicit nmf or cnmf backend")
            if type(config["n_restarts"]) is not int or config["n_restarts"] < 1:
                raise ValueError("Declare an explicit positive integer n_restarts")
            if config["method"] == "nmf" and config["n_restarts"] != 1:
                raise ValueError("Plain NMF requires n_restarts=1")
            if config["method"] == "cnmf":
                if config["n_restarts"] < 4:
                    raise ValueError("cNMF requires at least four explicit restarts")
                density = config.get("density_threshold")
                if (
                    type(density) not in {int, float}
                    or not math.isfinite(density)
                    or not 0 < density <= 2
                ):
                    raise ValueError("cNMF requires an explicit finite density_threshold in (0, 2]")
                try:
                    installed = version("cnmf")
                except PackageNotFoundError as exc:
                    raise ValueError("cNMF requires scLucid[programs] with cnmf==1.7.1") from exc
                if installed != "1.7.1":
                    raise ValueError(f"cNMF requires cnmf==1.7.1; found {installed}")
    if "evaluation_role" in parameters and parameters["evaluation_role"] not in {
        "development",
        "independent_evaluation",
    }:
        raise ValueError("Declare development or independent_evaluation")


def _evaluation(reference, audit, role):
    from ..tumor.program_annotation import load_program_reference

    if role not in {"development", "independent_evaluation"}:
        raise ValueError("Declare the program evaluation role")
    frozen = load_program_reference(reference)
    settings = frozen["manifest"]["settings"]
    selected = audit.loc[~audit.status.isin(["not_selected", "missing_label"])]
    if selected[["sample_id", "patient_id"]].isna().any().any() or any(
        not isinstance(value, str) or not value.strip()
        for value in selected[["sample_id", "patient_id"]].to_numpy().ravel()
    ):
        raise ValueError(
            "Program evaluation requires complete declared patient and specimen identifiers"
        )
    members = frozen["membership"]
    patients = set(settings.get("discovery_patient_ids", [])) | set(members.patient_id)
    sample_overlap = sorted(set(selected.sample_id) & set(members.sample_id))
    unit_overlap = sorted(set(selected.patient_id) & patients)
    cell_overlap = sorted(set(selected.index) & set(settings["cell_ids"]))
    known = settings.get("discovery_roles_recorded") is True
    if role == "independent_evaluation":
        if not known or not patients:
            raise ValueError(
                "Independent evaluation requires complete recorded discovery roles; legacy fit-disjointness is insufficient"
            )
        if unit_overlap or sample_overlap or cell_overlap:
            raise ValueError("Independent evaluation has discovery patient/specimen/cell overlap")
    return {
        "definition_id": settings["definition_id"],
        "reference_manifest_sha256": file_record(Path(reference) / "analysis.json")["sha256"],
        "evaluation_role": role,
        "discovery_roles_recorded": known,
        "discovery_patient_ids": sorted(patients),
        "query_patient_ids": sorted(set(selected.patient_id)),
        "unit_overlap": unit_overlap,
        "sample_overlap": sample_overlap,
        "cell_overlap": cell_overlap,
        "independence_status": (
            "disjoint_declared_identifiers"
            if role == "independent_evaluation"
            else "development_only"
        ),
        "scientific_validation": "NOT_EVALUATED",
    }


def _program_discovery(data, *, config, _output_root):
    from ..tumor.programs_joint import run_joint_malignant_programs

    directory = _output_root / "model"
    result = run_joint_malignant_programs(data, output_dir=directory, **config)
    if result["fit"] is not None:
        # This embedded relationship is internal to the tree. A staging absolute
        # path would dangle after atomic publication; hashes remain authoritative.
        projection_path = directory / "projection" / "analysis.json"
        projection = json.loads(projection_path.read_text())
        projection["parents"]["model_dir"] = "../fit"
        projection["parents"]["model_path_base"] = "projection_directory"
        write_json(projection_path, projection)
        manifest_path = directory / "analysis.json"
        manifest = json.loads(manifest_path.read_text())
        manifest["parents"]["projection_manifest_sha256"] = file_record(projection_path)["sha256"]
        write_json(manifest_path, manifest)
    diagnostics = (
        result["fit"]["diagnostics"]
        if result["fit"] is not None
        else pd.DataFrame(columns=["status"])
    )
    return {
        "model": directory,
        "eligibility": result["eligibility"].reset_index(),
        "sampling": result["sampling"].reset_index(),
        "diagnostics": diagnostics.reset_index(drop=True),
    }


def _program_freeze(model, *, definition_note, _output_root):
    from ..tumor.program_annotation import freeze_program_reference

    result = freeze_program_reference(
        model, output_dir=_output_root / "reference", definition_note=definition_note
    )
    return {
        "reference": _output_root / "reference",
        "catalogue": result["catalogue"].reset_index(),
        "definition": result["manifest"]["settings"],
    }


def _program_projection(data, reference, *, config, evaluation_role, _output_root):
    from ..tumor.programs_joint import _population, project_malignant_programs

    # Reject role leakage before running a numerical projection, including when
    # cells were renamed or one discovery patient failed the original fit gate.
    _, _, _, audit = _population(
        data,
        config["sample_key"],
        config["patient_key"],
        config["malignant_key"],
        config.get("malignant_labels"),
        config["layer"],
    )
    evaluation = _evaluation(reference, audit, evaluation_role)
    result = project_malignant_programs(
        data, model_dir=reference, output_dir=_output_root / "projection", **config
    )
    evaluation.update(
        reference_assay=result["manifest"]["settings"]["reference_assay"],
        query_assay=result["manifest"]["settings"]["query_assay"],
        cross_assay_projection=result["manifest"]["settings"]["cross_assay_projection"],
    )
    return {
        "projection": _output_root / "projection",
        "coverage": result["coverage"].rename_axis("program_id").reset_index(),
        "cell_audit": result["cell_audit"].reset_index(),
        "summary": result["patient_summary"],
        "evaluation": evaluation,
    }


def _program_features(
    projection,
    reference,
    metadata,
    *,
    min_cells,
    min_valid_fraction,
    active_threshold,
    evaluation_role,
    _output_root,
):
    from ..tumor.program_annotation import _read_analysis
    from ..tumor.program_features import build_program_sample_features

    source = _read_analysis(projection)
    evaluation = _evaluation(reference, source["cell_audit"], evaluation_role)
    result = build_program_sample_features(
        projection,
        reference_dir=reference,
        sample_metadata=metadata,
        output_dir=_output_root / "features",
        min_cells=min_cells,
        min_valid_fraction=min_valid_fraction,
        active_threshold=active_threshold,
    )
    measurement = {**evaluation, **result["manifest"]["settings"]}
    # The complete basis/projection/summary rules are the actual measurement
    # identity. The review's free-text definition is only a human-readable note.
    result["sample_table"].attrs.update(measurement=measurement)
    return {
        "features": _output_root / "features",
        "table": result["sample_table"],
        "coverage": result["features"],
        "definitions": result["feature_definitions"].reset_index(),
        "measurement": measurement,
    }


def _program_comparison(
    features,
    reference,
    *,
    evaluation_role,
    condition_col,
    contrasts,
    method,
    min_samples_per_condition,
    pairing_col=None,
):
    from ..analysis.scoring import compare_sample_scores
    from ..tumor.program_annotation import _read_analysis, load_program_reference

    source = _read_analysis(features)
    settings = source["manifest"]["settings"]
    frozen = load_program_reference(reference)
    if settings.get("kind") != "program_sample_features" or (
        settings.get("definition_id") != frozen["manifest"]["settings"]["definition_id"]
        or source["manifest"]["parents"]["reference_manifest_sha256"]
        != file_record(Path(reference) / "analysis.json")["sha256"]
    ):
        raise ValueError("Program features do not use this exact frozen reference")
    evaluation = _evaluation(reference, source["cell_audit"], evaluation_role)
    result = compare_sample_scores(
        source["sample_table"],
        score_keys=settings["feature_cols"],
        sample_col="sample_id",
        experimental_unit_col="patient_id",
        condition_col=condition_col,
        contrasts=contrasts,
        method=method,
        min_samples_per_condition=min_samples_per_condition,
        pairing_col=pairing_col,
    )
    result["definition_id"] = settings["definition_id"]
    result["feature_definition"] = settings["feature_definition"]
    result["feature_scale"] = settings["feature_scale"]
    result["evaluation_role"] = evaluation_role
    result.attrs.update(evaluation=evaluation)
    return {"table": result, "measurement": {**evaluation, **settings}}


def _program_annotation(reference, collection, *, config, _output_root):
    from ..tumor.program_annotation import annotate_programs

    if not isinstance(collection, dict) or set(collection) != {"gene_sets", "background"}:
        raise ValueError(
            "Program annotation requires explicit gene_sets and complete reference background"
        )
    result = annotate_programs(
        reference, output_dir=_output_root / "annotation", **collection, **config
    )
    return {
        "annotation": _output_root / "annotation",
        "enrichment": result["enrichment"],
        "annotations": result["annotations"].reset_index(),
        "query_genes": result["query_genes"],
        "resource_genes": result["resource_genes"],
    }


def program_adapters(builder):
    descriptions = [
        (
            "program_discovery",
            ["Q05"],
            {"data": "h5ad"},
            {
                "model": "program_fit",
                "eligibility": "table",
                "sampling": "table",
                "diagnostics": "table",
            },
            _program_discovery,
            "Declared patient-balanced NMF/cNMF discovery; rank/genes explicit, recurrence not established.",
        ),
        (
            "program_freeze",
            ["Q05"],
            {"model": "program_fit"},
            {"reference": "program_reference", "catalogue": "table", "definition": "json"},
            _program_freeze,
            "Freeze from the published joint root; discovery identity is retained, not validated.",
        ),
        (
            "program_projection",
            ["Q06", "Q14"],
            {"data": "h5ad", "reference": "program_reference"},
            {
                "projection": "program_projection",
                "coverage": "table",
                "cell_audit": "table",
                "summary": "table",
                "evaluation": "json",
            },
            _program_projection,
            "Fixed count-space basis; explicit assay/coverage guards and declared discovery-unit disjointness.",
        ),
        (
            "program_features",
            ["Q06"],
            {
                "projection": "program_projection",
                "reference": "program_reference",
                "metadata": "table",
            },
            {
                "features": "program_features",
                "table": "table",
                "coverage": "table",
                "definitions": "table",
                "measurement": "json",
            },
            _program_features,
            "Specimen-level frozen usage fractions; low coverage remains missing, not zero.",
        ),
        (
            "program_comparison",
            ["Q06"],
            {"features": "program_features", "reference": "program_reference"},
            {"table": "table", "measurement": "json"},
            _program_comparison,
            "Biological unit is recorded patient_id; explicit Welch/paired t, joint finite-score BH per call.",
        ),
        (
            "program_annotation",
            ["Q07"],
            {"reference": "program_reference", "collection": "json"},
            {
                "annotation": "program_annotation",
                "enrichment": "table",
                "annotations": "table",
                "query_genes": "table",
                "resource_genes": "table",
            },
            _program_annotation,
            "Offline frozen-program ORA; explicit complete discovery universe, no condition-effect interpretation.",
        ),
    ]
    return {
        name: builder(
            questions,
            inputs,
            outputs,
            function,
            [limit],
            uses_workspace="_output_root" in inspect.signature(function).parameters,
            frozen_measurement="Q06" in questions,
            requires_malignancy=True,
            parameter_validator=lambda parameters, name=name: validate_program_parameters(
                name, parameters
            ),
        )
        for name, questions, inputs, outputs, function, limit in descriptions
    }
