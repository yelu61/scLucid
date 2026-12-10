"""Small explicit adapters; statistical computation stays in owning modules."""

from __future__ import annotations

import inspect
from dataclasses import dataclass
from typing import Callable

import pandas as pd


@dataclass(frozen=True)
class Adapter:
    """Declare questions, typed ports and explicitly required scientific parameters."""

    questions: tuple
    inputs: dict
    outputs: dict
    function: Callable
    required_parameters: tuple
    limitations: tuple
    obs_only: bool = False
    uses_workspace: bool = False
    frozen_measurement: bool = False
    requires_malignancy: bool = False
    parameter_validator: Callable | None = None
    obsm_parameters: tuple = ()
    distributions: tuple = ()
    environment_probe: Callable[[dict], dict] | None = None

    @property
    def annotation_target(self):
        ports = [name for name, kind in self.inputs.items() if kind == "h5ad"]
        return ports[0] if len(ports) == 1 else None

    @property
    def input_types(self):
        return {
            **self.inputs,
            **({"annotations": "cell_annotations"} if self.annotation_target else {}),
        }

    def validate(self, parameters):
        if not isinstance(parameters, dict):
            raise ValueError("parameters must be an object")
        parameters = dict(parameters)
        if "annotation_columns" in parameters:
            columns = parameters.pop("annotation_columns")
            if (
                not self.annotation_target
                or not isinstance(columns, list)
                or not columns
                or any(not isinstance(c, str) or not c.strip() or c == "cell_id" for c in columns)
                or len(set(columns)) != len(columns)
            ):
                raise ValueError("Declare unique nonempty annotation_columns for an H5AD task")
        missing = set(self.required_parameters) - parameters.keys()
        if missing:
            raise ValueError(f"Declare scientific parameters: {sorted(missing)}")
        if "_output_root" in parameters:
            raise ValueError("Output paths are owned by the artifact runtime")
        injected = {"_output_root": None} if self.uses_workspace else {}
        inspect.signature(self.function).bind(
            **dict.fromkeys(self.inputs), **injected, **parameters
        )
        if "random_state" in parameters and (
            type(parameters["random_state"]) is not int or parameters["random_state"] < 0
        ):
            raise ValueError(
                "Declare a nonnegative integer random_state for reproducible artifacts"
            )
        identifiers = {
            "sample_col",
            "population_col",
            "condition_col",
            "experimental_unit_col",
            "unit_col",
            "collection_id",
            "source_role",
            "reference_role",
            "feature_definition",
            "feature_scale",
            "layer",
            "denominator",
            "groupby",
        }
        for name in identifiers & parameters.keys():
            if parameters[name] is None and name not in self.required_parameters:
                continue
            if not isinstance(parameters[name], str) or not parameters[name].strip():
                raise ValueError(
                    f"Declare nonempty {name}; implicit design fallbacks are not allowed"
                )
        if self.parameter_validator is not None:
            self.parameter_validator(parameters)
        for name in self.obsm_parameters:
            if not self.obs_only or not self.annotation_target:
                raise ValueError("Selected obsm reads require one metadata-only H5AD input")
            key = parameters.get(name)
            if not isinstance(key, str) or not key.strip() or "/" in key or key in {".", ".."}:
                raise ValueError(f"Declare a nonempty single-component obsm selector: {name}")

    def describe(self):
        return {
            "question_ids": list(self.questions),
            "inputs": self.inputs,
            "optional_inputs": (
                {"annotations": "cell_annotations"} if self.annotation_target else {}
            ),
            "outputs": self.outputs,
            "required_parameters": list(self.required_parameters),
            "parameters": [
                name
                for name in inspect.signature(self.function).parameters
                if name not in self.inputs and name != "_output_root"
            ]
            + (["annotation_columns"] if self.annotation_target else []),
            "limitations": list(self.limitations),
            "data_access": {
                "obs_only": self.obs_only,
                "obsm_parameters": list(self.obsm_parameters),
            },
            "required_distributions": list(self.distributions),
            "requires_environment_probe": self.environment_probe is not None,
        }


def _population_features(
    data,
    *,
    sample_col,
    population_col,
    score_keys,
    metadata_cols,
    min_cells,
    pseudocount,
    denominator,
):
    from ..analysis.sample_features import build_population_features

    return {
        "table": build_population_features(
            data,
            sample_col=sample_col,
            population_col=population_col,
            score_keys=score_keys,
            metadata_cols=metadata_cols,
            min_cells=min_cells,
            pseudocount=pseudocount,
            denominator=denominator,
        )
    }


def _population_comparison(
    table,
    *,
    score_keys,
    sample_col,
    population_col,
    condition_col,
    contrasts,
    experimental_unit_col,
    method,
    min_samples_per_condition,
    pairing_col=None,
):
    from ..analysis.sample_features import compare_population_features

    effects = compare_population_features(
        table,
        score_keys=score_keys,
        sample_col=sample_col,
        population_col=population_col,
        condition_col=condition_col,
        contrasts=contrasts,
        experimental_unit_col=experimental_unit_col,
        method=method,
        min_samples_per_condition=min_samples_per_condition,
        pairing_col=pairing_col,
    )
    return {
        "table": effects,
        "abundance": effects.loc[effects.feature_type.eq("relative_abundance")].reset_index(
            drop=True
        ),
        "state": effects.loc[effects.feature_type.eq("within_population_state")].reset_index(
            drop=True
        ),
    }


def _sample_summary(data, *, score_keys, sample_col, groupby, metadata_cols, min_cells):
    from ..analysis.scoring import summarize_sample_scores

    result = summarize_sample_scores(
        data,
        score_keys,
        sample_col=sample_col,
        groupby=groupby,
        metadata_cols=metadata_cols,
        min_cells=min_cells,
    )
    # The primitive retains descriptive low-coverage means; this inference handoff masks them.
    result.loc[~result.eligible, score_keys] = float("nan")
    return {"table": result}


def _score_comparison(
    table,
    *,
    score_keys,
    sample_col,
    condition_col,
    contrasts,
    experimental_unit_col,
    method,
    min_samples_per_condition,
    groupby=None,
    pairing_col=None,
):
    from ..analysis.scoring import compare_sample_scores

    frame = table.copy()
    if "eligible" in frame:
        if not pd.api.types.is_bool_dtype(frame.eligible) or frame.eligible.isna().any():
            raise ValueError("eligible must be boolean; missing/ambiguous coverage is not approval")
        frame.loc[~frame.eligible, score_keys] = float("nan")
    return {
        "table": compare_sample_scores(
            frame,
            score_keys=score_keys,
            sample_col=sample_col,
            condition_col=condition_col,
            contrasts=contrasts,
            experimental_unit_col=experimental_unit_col,
            method=method,
            min_samples_per_condition=min_samples_per_condition,
            groupby=groupby,
            pairing_col=pairing_col,
        )
    }


def _covariation(
    table,
    *,
    unit_col,
    feature_cols,
    feature_definition,
    feature_scale,
    min_units,
    n_bootstrap,
    random_state,
    covariates=None,
    pairs=None,
):
    from ..tumor.microenvironment.covariation import analyze_ecosystem_covariation

    result = analyze_ecosystem_covariation(
        table,
        unit_col=unit_col,
        feature_cols=feature_cols,
        feature_definition=feature_definition,
        feature_scale=feature_scale,
        min_units=min_units,
        n_bootstrap=n_bootstrap,
        random_state=random_state,
        covariates=covariates,
        pairs=pairs,
    )
    return {
        "edges": result["edges"],
        "summary": {k: v for k, v in result.items() if not isinstance(v, pd.DataFrame)},
    }


def _ora(definition, *, collection_id, source_role, min_set_size=1, max_set_size=None):
    from ..analysis.evidence_tables import overrepresentation_table

    if not isinstance(definition, dict) or set(definition) != {"genes", "background", "gene_sets"}:
        raise ValueError("ORA definition requires genes, background and gene_sets")
    return {
        "table": overrepresentation_table(
            **definition,
            collection_id=collection_id,
            source_role=source_role,
            min_set_size=min_set_size,
            max_set_size=max_set_size,
        )
    }


def _target_coverage(
    data,
    *,
    targets,
    sample_col,
    population_col,
    experimental_unit_col,
    layer,
    expression_threshold,
    min_cells,
    reference_role,
):
    from ..analysis.evidence_tables import summarize_target_coverage

    return {
        "table": summarize_target_coverage(
            data,
            targets=targets,
            sample_col=sample_col,
            population_col=population_col,
            experimental_unit_col=experimental_unit_col,
            layer=layer,
            expression_threshold=expression_threshold,
            min_cells=min_cells,
            reference_role=reference_role,
        )
    }


def _pseudobulk(data, *, config):
    from ..analysis import PseudobulkDEConfig, run_pseudobulk_de

    validated = _validate_pseudobulk_config(config)
    result = run_pseudobulk_de(data, config=PseudobulkDEConfig(**validated))
    audit = data.uns["sclucid"]["analysis"]["de"][
        f"{validated.get('key_added', 'pseudobulk_de')}_design"
    ]
    return {"table": result, "design": audit}


def _pseudobulk_counts(counts, metadata, *, config):
    from ..analysis import PseudobulkDEConfig, run_pseudobulk_de_from_counts

    validated = _validate_pseudobulk_config(config, aggregated=True)
    return run_pseudobulk_de_from_counts(counts, metadata, config=PseudobulkDEConfig(**validated))


def _pseudobulk_environment(parameters):
    from ..analysis.differential_expression._r_runtime import pseudobulk_backend_environment

    config = parameters["config"]
    return pseudobulk_backend_environment(config["method"], rscript=config.get("rscript", "Rscript"))


def _validate_pseudobulk_config(config, *, aggregated=False):
    from ..analysis import PseudobulkDEConfig
    from ..analysis.config import _Q04_METHODS

    required = {
        "sample_col",
        "condition_key",
        "experimental_unit_col",
        "contrasts",
        "method",
        "layer",
        "use_raw",
        "min_cells_per_sample",
        "min_samples_per_condition",
        "fallback_to_cell_level",
    }
    if not isinstance(config, dict) or not required.issubset(config):
        raise ValueError(f"Pseudobulk config must declare {sorted(required)}")
    if set(config) - PseudobulkDEConfig.model_fields.keys():
        raise ValueError("Unknown pseudobulk config fields")
    if config["method"] not in _Q04_METHODS:
        raise ValueError(f"Scheduler requires an explicit Q04 method: {sorted(_Q04_METHODS)}")
    if config["fallback_to_cell_level"] is not False:
        raise ValueError("Pseudobulk scheduler disables cell-level fallback")
    if aggregated:
        from ..analysis.pseudobulk_counts import _validate_counts_config

        if config["use_raw"] is not False:
            raise ValueError("Preaggregated counts require use_raw=False")
        _validate_counts_config(PseudobulkDEConfig(**config))
    elif (
        not config["experimental_unit_col"] or not config["layer"] or config["use_raw"] is not False
    ):
        raise ValueError("Declare biological units and a named counts layer, with use_raw=False")
    return PseudobulkDEConfig(**config).model_dump()


def _adapter(
    questions,
    inputs,
    outputs,
    function,
    limitations,
    *,
    obs_only=False,
    uses_workspace=False,
    frozen_measurement=False,
    requires_malignancy=False,
    parameter_validator=None,
    obsm_parameters=(),
    distributions=(),
    environment_probe=None,
):
    required = tuple(
        name
        for name, parameter in inspect.signature(function).parameters.items()
        if name not in inputs
        and name != "_output_root"
        and parameter.default is inspect.Parameter.empty
    )
    return Adapter(
        tuple(questions),
        inputs,
        outputs,
        function,
        required,
        tuple(limitations),
        obs_only,
        uses_workspace,
        frozen_measurement,
        requires_malignancy,
        parameter_validator,
        tuple(obsm_parameters),
        tuple(distributions),
        environment_probe,
    )


ADAPTERS = {
    "population_features": _adapter(
        ["Q03", "Q06"],
        {"data": "h5ad"},
        {"table": "table"},
        _population_features,
        [
            "Fixed observed population universe and captured-cell denominator; precomputed scores only."
        ],
        obs_only=True,
    ),
    "population_comparison": _adapter(
        ["Q03", "Q06"],
        {"table": "table"},
        {"table": "table", "abundance": "table", "state": "table"},
        _population_comparison,
        ["Joint BH family across abundance and scores; Welch/paired t only, no interaction model."],
    ),
    "sample_summary": _adapter(
        ["Q06"],
        {"data": "h5ad"},
        {"table": "table"},
        _sample_summary,
        ["Fixed precomputed scores; low-coverage means are masked before inference."],
        obs_only=True,
    ),
    "score_comparison": _adapter(
        ["Q06"],
        {"table": "table"},
        {"table": "table"},
        _score_comparison,
        [
            "BH within this call; external tables must retain declared coverage and frozen feature provenance."
        ],
    ),
    "pseudobulk_de": _adapter(
        ["Q04"],
        {"data": "h5ad"},
        {"table": "table", "design": "json"},
        _pseudobulk,
        [
            "Explicit logCPM, PyDESeq2, edgeR QLF or limma voom model. "
            "A raw counts layer and independent-unit design are required."
        ],
        parameter_validator=lambda params: _validate_pseudobulk_config(params["config"]),
        environment_probe=_pseudobulk_environment,
    ),
    "pseudobulk_de_from_counts": _adapter(
        ["Q04"],
        {"counts": "table", "metadata": "table"},
        {"table": "table", "design": "json"},
        _pseudobulk_counts,
        [
            "One declared population; raw sample sums and actual n_cells coverage are required. "
            "Shares the five explicit Q04 models and disables cell-level fallback."
        ],
        parameter_validator=lambda params: _validate_pseudobulk_config(
            params["config"], aggregated=True
        ),
        environment_probe=_pseudobulk_environment,
    ),
    "covariation": _adapter(
        ["Q11"],
        {"table": "table"},
        {"edges": "table", "summary": "json"},
        _covariation,
        ["Unit-level association on a declared scale; no spatial/causal interpretation."],
    ),
    "overrepresentation": _adapter(
        ["Q07"],
        {"definition": "json"},
        {"table": "table"},
        _ora,
        ["Explicit-background offline ORA; inherits the source role, does not upgrade evidence."],
    ),
    "target_coverage": _adapter(
        ["Q15"],
        {"data": "h5ad"},
        {"table": "table"},
        _target_coverage,
        ["RNA-level sample/population coverage only; missing genes/references are not zero."],
    ),
}

from .candidate_adapters import candidate_adapters
from .clone_adapters import clone_adapters
from .composition_adapters import composition_adapters
from .de_adapters import de_adapters
from .identity_adapters import identity_adapters
from .liana_adapters import liana_adapters
from .malignancy_adapters import malignancy_adapters
from .outcome_adapters import outcome_adapters
from .prediction_adapters import prediction_adapters
from .program_adapters import program_adapters
from .regulator_adapters import regulator_adapters
from .spatial_adapters import spatial_adapters
from .trajectory_adapters import trajectory_adapters

ADAPTERS.update(program_adapters(_adapter))
ADAPTERS.update(composition_adapters(_adapter))
ADAPTERS.update(identity_adapters(_adapter))
ADAPTERS.update(de_adapters(_adapter))
ADAPTERS.update(candidate_adapters(_adapter))
ADAPTERS.update(clone_adapters(_adapter))
ADAPTERS.update(malignancy_adapters(_adapter))
ADAPTERS.update(spatial_adapters(_adapter))
ADAPTERS.update(outcome_adapters(_adapter))
ADAPTERS.update(trajectory_adapters(_adapter))
ADAPTERS.update(liana_adapters(_adapter))
ADAPTERS.update(regulator_adapters(_adapter))
ADAPTERS.update(prediction_adapters(_adapter))
