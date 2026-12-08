"""Fixed signed-network activity on sample/population mean log expression.

These functions do not discover regulatory networks, average cell activities,
or test patients. The installed decoupler 2.1.6 method contract is explicit:
ULM returns within-profile BH values; MLM returns unadjusted native t-test P.
"""

from __future__ import annotations

import hashlib
import importlib.metadata
import importlib.util
import json
from copy import deepcopy
from pathlib import Path

import numpy as np
import pandas as pd
from anndata import AnnData
from scipy import sparse

_PROFILE_SCHEMA = "regulator_profiles_v1"
_ACTIVITY_SCHEMA = "regulator_activity_v1"
_ESTIMAND = "activity_of_sample_population_mean_log1p_expression"
_RESOLUTION_FACTOR = 64
_T_RTOL = 1e-6
_T_ATOL = 1e-8
_PROFILE_PARAMETERS = {
    "sample_key",
    "unit_key",
    "groupby",
    "populations",
    "layer",
    "min_cells",
    "expression_provenance",
    "population_provenance",
}
_ACTIVITY_PARAMETERS = {"method", "min_targets", "resource_provenance"}
_OBS_COLUMNS = [
    "observation_id",
    "sample_id",
    "unit_id",
    "population_id",
    "n_cells",
    "total_cells",
    "eligible",
    "source_status",
    "source_reason",
]
_REGULATOR_COLUMNS = [
    "regulator_id",
    "score_column",
    "n_targets_prior",
    "n_targets_measured",
    "n_positive_targets_prior",
    "n_negative_targets_prior",
    "n_positive_targets_measured",
    "n_negative_targets_measured",
    "target_coverage",
    "eligible",
    "source_status",
    "source_reason",
]
_TABLE_COLUMNS = [
    "observation_id",
    "sample_id",
    "unit_id",
    "population_id",
    "regulator_id",
    "activity",
    "eligible",
    "source_status",
    "source_reason",
    "native_pvalue",
    "native_padj",
]


def _text(value):
    return isinstance(value, str) and bool(value.strip())


def _missing(value):
    return (
        value is None
        or value is pd.NA
        or (isinstance(value, (float, np.floating)) and np.isnan(value))
    )


def _canonical(value):
    if _missing(value):
        return ["missing"]
    if isinstance(value, (bool, np.bool_)):
        return ["bool", bool(value)]
    if isinstance(value, (int, np.integer)):
        return ["int", str(int(value))]
    if isinstance(value, (float, np.floating)):
        if not np.isfinite(value):
            raise ValueError("Infinite value in regulator content binding")
        return ["float", float(value).hex()]
    if isinstance(value, str):
        return ["str", value]
    if isinstance(value, dict):
        if any(not isinstance(k, str) for k in value):
            raise ValueError("Audit keys must be strings")
        return ["dict", [[k, _canonical(value[k])] for k in sorted(value)]]
    if isinstance(value, (list, tuple)):
        return ["list", [_canonical(x) for x in value]]
    raise ValueError(f"Unsupported bound content: {type(value).__name__}")


def _digest(value):
    return hashlib.sha256(
        json.dumps(_canonical(value), ensure_ascii=False, separators=(",", ":")).encode()
    ).hexdigest()


def _frame_digest(frame):
    if not isinstance(frame, pd.DataFrame) or not frame.columns.is_unique:
        raise ValueError("Bound output must be a DataFrame with unique columns")
    return _digest(
        {
            "columns": frame.columns.tolist(),
            "rows": [list(row) for row in frame.itertuples(index=False, name=None)],
        }
    )


def _provenance(value, keys, name):
    if (
        not isinstance(value, dict)
        or set(value) != set(keys)
        or any(not _text(x) for x in value.values())
    ):
        raise ValueError(f"{name} requires exactly nonempty strings: {sorted(keys)}")


def _positive_integer(value):
    return (
        isinstance(value, (int, np.integer))
        and not isinstance(value, (bool, np.bool_))
        and value >= 1
    )


def _validate_profile_parameters(parameters):
    """Validate planning parameters without reading expression or fitting models."""
    if not isinstance(parameters, dict) or set(parameters) != _PROFILE_PARAMETERS:
        raise ValueError(f"Profile parameters must be exactly {sorted(_PROFILE_PARAMETERS)}")
    selectors = [parameters[k] for k in ["sample_key", "unit_key", "groupby"]]
    if any(not _text(v) for v in selectors) or len(set(selectors)) != 3:
        raise ValueError("sample_key, unit_key and groupby must be distinct nonempty strings")
    if not _text(parameters["layer"]):
        raise ValueError("layer must explicitly name a nonempty expression layer")
    populations = parameters["populations"]
    if (
        not isinstance(populations, list)
        or not populations
        or any(not _text(x) for x in populations)
        or len(set(populations)) != len(populations)
    ):
        raise ValueError("populations must be a nonempty unique list of strings")
    if not _positive_integer(parameters["min_cells"]):
        raise ValueError("min_cells must be an integer >= 1")
    _provenance(
        parameters["expression_provenance"],
        ["definition", "normalization", "scale", "species", "gene_namespace"],
        "expression_provenance",
    )
    if parameters["expression_provenance"]["scale"] != "log1p":
        raise ValueError("expression_provenance.scale must explicitly be log1p")
    _provenance(
        parameters["population_provenance"],
        ["definition", "method", "version", "source", "origin"],
        "population_provenance",
    )
    if parameters["population_provenance"]["origin"] != "external_fixed":
        raise ValueError("Population origin must be external_fixed; no implicit discovery labels")


def _validate_activity_parameters(parameters):
    """Validate fixed-resource activity parameters without importing decoupler."""
    if not isinstance(parameters, dict) or set(parameters) != _ACTIVITY_PARAMETERS:
        raise ValueError(f"Activity parameters must be exactly {sorted(_ACTIVITY_PARAMETERS)}")
    if not isinstance(parameters["method"], str) or parameters["method"] not in {"ulm", "mlm"}:
        raise ValueError("method must be ulm or mlm")
    if not _positive_integer(parameters["min_targets"]):
        raise ValueError("min_targets must be an integer >= 1")
    _provenance(
        parameters["resource_provenance"],
        ["resource_id", "version", "source", "species", "gene_namespace"],
        "resource_provenance",
    )


def probe_regulator_environment(parameters):
    """Fingerprint the exact supported native implementation and dependencies."""
    try:
        version = importlib.metadata.version("decoupler")
        spec = importlib.util.find_spec("decoupler")
    except (ImportError, importlib.metadata.PackageNotFoundError) as exc:
        raise ImportError("Regulator activity requires installed decoupler 2.1.6") from exc
    if version != "2.1.6":
        raise ValueError(
            f"Unsupported decoupler version {version}; native statistical contract requires an audit before use (supported: 2.1.6)"
        )
    if spec is None or not spec.origin:
        raise ImportError("Could not locate installed decoupler source")
    root = Path(spec.origin).resolve().parent
    hashes = {
        str(path.relative_to(root)): hashlib.sha256(path.read_bytes()).hexdigest()
        for path in sorted(root.rglob("*.py"))
    }
    if not hashes:
        raise ValueError("Cannot fingerprint decoupler source tree")
    return {
        "versions": {
            package: importlib.metadata.version(package)
            for package in ["decoupler", "numpy", "scipy", "pandas", "anndata", "numba", "llvmlite"]
        },
        "source_tree_sha256": _digest(hashes),
        "source_files_sha256": hashes,
        "supported_native_contract": "decoupler_2.1.6_ulm_bh_mlm_unadjusted",
    }


def _ids(values, name, unique=False):
    vals = list(values)
    if any(not _text(x) for x in vals) or (unique and len(set(vals)) != len(vals)):
        raise ValueError(f"{name} must contain {'unique ' if unique else ''}nonempty string IDs")


def _matrix_copy(matrix):
    if getattr(matrix, "dtype", None) is None or matrix.dtype.kind not in "fiu":
        raise ValueError("Selected expression must have real numeric dtype, not boolean/object")
    if sparse.issparse(matrix):
        result = sparse.csr_matrix(matrix, dtype=np.float64, copy=True)
        result.sum_duplicates()
        result.eliminate_zeros()
        values = result.data
    else:
        result = np.array(matrix, dtype=np.float64, copy=True)
        values = result
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError("Selected log1p expression must be finite and nonnegative")
    return result


def _matrix_digest(matrix):
    h = hashlib.sha256()
    h.update(json.dumps(list(matrix.shape)).encode())
    arrays = [matrix.data, matrix.indices, matrix.indptr] if sparse.issparse(matrix) else [matrix]
    for arr in arrays:
        h.update(str(arr.dtype).encode())
        h.update(np.ascontiguousarray(arr).tobytes())
    return h.hexdigest()


def _observation_id(sample, population):
    return hashlib.sha256(
        json.dumps([sample, population], ensure_ascii=False, separators=(",", ":")).encode()
    ).hexdigest()


def _near_constant(values):
    scale = np.max(np.abs(values))
    return scale > 0 and np.ptp(values) / scale <= _RESOLUTION_FACTOR * np.finfo(float).eps


def prepare_regulator_profiles(
    data,
    samples,
    *,
    sample_key,
    unit_key,
    groupby,
    populations,
    layer,
    min_cells,
    expression_provenance,
    population_provenance,
):
    """Prepare complete, source-bound sample × population mean log1p profiles.

    Missing specimens have unknown counts; observed empty specimens have zero
    counts. Unknown/unrequested groups remain in total_cells. Measured genes,
    including all-zero genes and genes absent from a later network, are retained.
    """
    parameters = {
        key: value for key, value in locals().copy().items() if key in _PROFILE_PARAMETERS
    }
    _validate_profile_parameters(parameters)
    parameters["min_cells"] = int(min_cells)
    if not isinstance(data, AnnData) or data.isbacked:
        raise ValueError("data must be an in-memory AnnData")
    if (
        not isinstance(samples, pd.DataFrame)
        or not samples.columns.is_unique
        or set(samples) != {"sample_id", "unit_id", "status"}
    ):
        raise ValueError("samples must have exactly sample_id, unit_id, status")
    roster = samples[["sample_id", "unit_id", "status"]].copy(deep=True)
    _ids(roster.sample_id, "sample roster", unique=True)
    _ids(roster.unit_id, "unit roster")
    if not all(isinstance(x, str) and x in {"observed", "missing"} for x in roster.status):
        raise ValueError("Sample status must be observed or missing")
    if roster.empty:
        raise ValueError("samples roster must not be empty")
    _ids(data.obs_names, "cell IDs", unique=True)
    _ids(data.var_names, "gene IDs", unique=True)
    if data.n_vars == 0:
        raise ValueError("The selected expression requires measured genes")
    if not data.obs.columns.is_unique or not {sample_key, unit_key, groupby}.issubset(
        data.obs.columns
    ):
        raise ValueError("Declared metadata selectors must exist exactly once")
    if layer not in data.layers:
        raise ValueError(f"Declared expression layer is missing: {layer}")
    selected_obs = data.obs[[sample_key, unit_key, groupby]].copy(deep=True)
    _ids(selected_obs[sample_key], "cell sample IDs")
    _ids(selected_obs[unit_key], "cell unit IDs")
    if any(not _missing(x) and not _text(x) for x in selected_obs[groupby]):
        raise ValueError("Population labels must be nonempty strings or explicit missing")
    roster_map = roster.set_index("sample_id")
    if not set(selected_obs[sample_key]).issubset(set(roster.sample_id)):
        raise ValueError("Cells refer to samples absent from the declared roster")
    for sample, unit in selected_obs[[sample_key, unit_key]].itertuples(index=False, name=None):
        if roster_map.loc[sample, "unit_id"] != unit:
            raise ValueError("Each sample must map to exactly its declared unit")
        if roster_map.loc[sample, "status"] != "observed":
            raise ValueError("A missing sample cannot contain observed cells")
    matrix = _matrix_copy(data.layers[layer])
    columns = [f"gene_{i + 1:06d}" for i in range(data.n_vars)]
    genes = pd.DataFrame({"gene_id": data.var_names.tolist(), "column": columns})
    profile_rows, observation_rows = [], []
    for sample, unit, sample_status in roster.itertuples(index=False, name=None):
        sample_mask = selected_obs[sample_key].eq(sample).to_numpy()
        total = int(sample_mask.sum()) if sample_status == "observed" else None
        for population in populations:
            oid = _observation_id(sample, population)
            mask = sample_mask & selected_obs[groupby].eq(population).fillna(False).to_numpy(
                dtype=bool
            )
            n = int(mask.sum()) if sample_status == "observed" else None
            values = np.full(data.n_vars, np.nan)
            if n:
                values = np.asarray(matrix[mask].mean(axis=0)).reshape(-1)
                if not np.isfinite(values).all():
                    raise ValueError("Profile mean overflowed despite finite expression input")
            if sample_status == "missing":
                status, reason = "missing_sample", "Sample was declared missing"
            elif total == 0:
                status, reason = "empty_sample", "Observed sample contains no cells"
            elif n == 0:
                status, reason = "missing_population", "No cells from the requested population"
            elif n < min_cells:
                status, reason = (
                    "insufficient_cells",
                    f"Population has fewer than min_cells={min_cells} cells",
                )
            elif np.ptp(values) == 0:
                status, reason = (
                    "constant_profile",
                    "No variation across the complete measured gene universe",
                )
            elif _near_constant(values):
                status, reason = (
                    "near_constant_profile",
                    "Gene-wise range/max(abs(mean expression)) <= 64*float64 epsilon; not numerically resolved",
                )
            else:
                status, reason = "measured", None
            observation_rows.append(
                [oid, sample, unit, population, n, total, status == "measured", status, reason]
            )
            if status != "measured":
                values[:] = np.nan
            profile_rows.append([oid, *values.tolist()])
    profiles = pd.DataFrame(profile_rows, columns=["observation_id", *columns])
    observations = pd.DataFrame(observation_rows, columns=_OBS_COLUMNS)
    for key in ["n_cells", "total_cells"]:
        observations[key] = observations[key].astype("Int64")
    observations["eligible"] = observations.eligible.astype(bool)
    audit = {
        "schema_version": _PROFILE_SCHEMA,
        "parameters": deepcopy(parameters),
        "estimand": _ESTIMAND,
        "expression_source": {"layer": layer, "raw": False, "scale": "log1p"},
        "samples": roster.to_dict(orient="records"),
        "samples_sha256": _frame_digest(roster),
        "expression_sha256": _matrix_digest(matrix),
        "metadata_sha256": _digest(
            {
                "cell_ids": data.obs_names.tolist(),
                "gene_ids": data.var_names.tolist(),
                "selectors": [sample_key, unit_key, groupby],
                "rows": [list(x) for x in selected_obs.itertuples(index=False, name=None)],
            }
        ),
        "profiles_sha256": _frame_digest(profiles),
        "observations_sha256": _frame_digest(observations),
        "genes_sha256": _frame_digest(genes),
        "n_input_cells": data.n_obs,
        "n_measured_genes": data.n_vars,
        "aggregation": "arithmetic mean of the selected log1p values within sample and population; not log1p of pooled counts and not mean cell activities",
        "background": "all measured genes, including all-zero genes; no network-dependent gene filtering",
        "numeric_resolution": {
            "dtype": "float64",
            "near_constant_rule": "ptp/max(abs(profile)) <= 64*float64_epsilon; constant including all-zero is separately unavailable",
            "factor": _RESOLUTION_FACTOR,
            "ineligible_profile_values": "all_NA",
        },
        "claim_boundary": "descriptive fixed-network activity; no GRN discovery or patient significance",
        "provenance_validation": "caller declarations retained, not independently verified",
        "scientific_validation": "NOT_EVALUATED",
    }
    audit["profile_id"] = _digest(audit)
    return {"profiles": profiles, "observations": observations, "genes": genes, "audit": audit}


def _verify_profiles(profiles, observations, genes, audit):
    if not isinstance(audit, dict) or audit.get("schema_version") != _PROFILE_SCHEMA:
        raise ValueError("Expected a regulator profile audit binding")
    bound = deepcopy(audit)
    identity = bound.pop("profile_id", None)
    if identity != _digest(bound):
        raise ValueError("Regulator profile audit binding does not match its hash")
    for name, frame in [("profiles", profiles), ("observations", observations), ("genes", genes)]:
        if _frame_digest(frame) != audit.get(f"{name}_sha256"):
            raise ValueError(f"Regulator profile {name} content hash does not match binding")
    _validate_profile_parameters(audit["parameters"])
    if list(genes) != ["gene_id", "column"] or list(observations) != _OBS_COLUMNS:
        raise ValueError("Invalid bound profile table schema")
    _ids(genes.gene_id, "bound gene IDs", unique=True)
    _ids(genes.column, "bound gene columns", unique=True)
    _ids(observations.observation_id, "bound observation IDs", unique=True)
    if (
        list(profiles) != ["observation_id", *genes.column.tolist()]
        or profiles.observation_id.tolist() != observations.observation_id.tolist()
    ):
        raise ValueError("Bound profile observation or gene axes are not exactly aligned")
    if audit["estimand"] != _ESTIMAND:
        raise ValueError("Unsupported bound profile estimand")


def _resource(resource):
    if (
        not isinstance(resource, pd.DataFrame)
        or not resource.columns.is_unique
        or set(resource) != {"source", "target", "weight"}
        or resource.empty
    ):
        raise ValueError("resource requires exactly source, target, weight and at least one edge")
    resource = resource[["source", "target", "weight"]].copy(deep=True)
    _ids(resource.source, "regulator IDs")
    _ids(resource.target, "resource target IDs")
    if resource.duplicated(["source", "target"]).any():
        raise ValueError("Duplicate regulator-target resource pairs are not allowed")
    if any(
        not isinstance(v, (int, float, np.integer, np.floating))
        or isinstance(v, (bool, np.bool_))
        or not np.isfinite(v)
        or v == 0
        for v in resource.weight
    ):
        raise ValueError("Resource weights must be finite nonzero real signed numbers")
    return resource


def _qr_t_oracle(design, response):
    """Numerical validity check only; never used as the reported activity.

    Translation/positive scaling of each response preserves slope t statistics
    while avoiding subtraction of a large fitted intercept in the residuals.
    A single QR decomposition serves all response profiles for this design.
    """
    normalized = (response - response[:, :1]) / np.ptp(response, axis=1)[:, None]
    q, r = np.linalg.qr(design, mode="reduced")
    projected = q.T @ normalized.T
    coefficients = np.linalg.solve(r, projected)
    residual = normalized.T - q @ projected
    residual_norm = np.linalg.norm(residual, axis=0)
    unresolved = residual_norm <= (
        _RESOLUTION_FACTOR * np.finfo(float).eps * np.linalg.norm(normalized, axis=1)
    )
    inverse_r = np.linalg.solve(r, np.eye(r.shape[0]))
    coefficient_variance_factor = np.sum(inverse_r * inverse_r, axis=1)
    residual_variance = residual_norm**2 / (len(design) - design.shape[1])
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        tvalues = (
            coefficients / np.sqrt(coefficient_variance_factor[:, None] * residual_variance)
        ).T[:, 1:]
    return tvalues, unresolved


def run_regulator_activity(
    profiles, observations, genes, audit, resource, *, method, min_targets, resource_provenance
):
    """Run verified decoupler ULM/MLM while retaining every profile × regulator.

    Native P values concern the gene-wise fixed-network model. ULM's returned
    second table is within-profile BH over the modeled regulator family; MLM's
    table is unadjusted despite its native ``padj_mlm`` storage label. Neither
    is patient-level inference. Rank-deficient MLM designs are rejected.
    """
    parameters = {
        "method": method,
        "min_targets": min_targets,
        "resource_provenance": resource_provenance,
    }
    _validate_activity_parameters(parameters)
    parameters["min_targets"] = int(min_targets)
    _verify_profiles(profiles, observations, genes, audit)
    observations = observations.reset_index(drop=True).copy(deep=True)
    resource = _resource(resource)
    expression_provenance = audit["parameters"]["expression_provenance"]
    if any(
        resource_provenance[k] != expression_provenance[k] for k in ["species", "gene_namespace"]
    ):
        raise ValueError(
            "Resource species/gene_namespace must match the bound expression declaration"
        )
    backend = probe_regulator_environment(parameters)
    gene_ids, gene_columns = genes.gene_id.tolist(), genes.column.tolist()
    gene_position = {g: i for i, g in enumerate(gene_ids)}
    regulator_ids = sorted(resource.source.unique())
    adjacency = np.zeros((len(gene_ids), len(regulator_ids)), dtype=float)
    regulator_rows = []
    for j, regulator in enumerate(regulator_ids):
        prior = resource.loc[resource.source == regulator]
        measured = prior.loc[prior.target.isin(gene_ids)]
        for target, weight in measured[["target", "weight"]].itertuples(index=False, name=None):
            adjacency[gene_position[target], j] = float(weight)
        n_prior, n_measured = len(prior), len(measured)
        status, reason = "measured", None
        if n_measured < min_targets:
            status, reason = (
                "insufficient_targets",
                f"Measured targets {n_measured} < min_targets={min_targets}",
            )
        elif method == "ulm" and len(gene_ids) <= 2:
            status, reason = (
                "insufficient_degrees_of_freedom",
                "ULM requires more than two measured genes",
            )
        elif method == "ulm" and np.ptp(adjacency[:, j]) == 0:
            status, reason = (
                "constant_weights",
                "Regulator weights are constant across the measured gene universe",
            )
        regulator_rows.append(
            [
                regulator,
                "tf_" + hashlib.sha256(regulator.encode()).hexdigest(),
                n_prior,
                n_measured,
                int((prior.weight > 0).sum()),
                int((prior.weight < 0).sum()),
                int((measured.weight > 0).sum()),
                int((measured.weight < 0).sum()),
                n_measured / n_prior,
                status == "measured",
                status,
                reason,
            ]
        )
    regulators = pd.DataFrame(regulator_rows, columns=_REGULATOR_COLUMNS)
    eligible_regulators = regulators.loc[regulators.eligible, "regulator_id"].tolist()
    eligible_columns = [regulator_ids.index(x) for x in eligible_regulators]
    design = np.column_stack([np.ones(len(gene_ids)), adjacency[:, eligible_columns]])
    rank = int(np.linalg.matrix_rank(design))
    dof = len(gene_ids) - len(eligible_regulators) - 1 if method == "mlm" else len(gene_ids) - 2
    condition = float(np.linalg.cond(design)) if eligible_regulators else None
    if method == "mlm" and eligible_regulators and (dof <= 0 or rank != design.shape[1]):
        raise ValueError(
            f"MLM fixed-network design is non-estimable: rank={rank}/{design.shape[1]}, degrees_of_freedom={dof}; no regulators were silently dropped"
        )
    selected_obs = observations.loc[observations.eligible]
    selected_profiles = (
        profiles.set_index("observation_id").loc[selected_obs.observation_id, gene_columns].copy()
    )
    selected_profiles.columns = gene_ids
    native_scores, native_p = None, None
    unresolved_count = 0
    oracle = None
    if eligible_regulators and len(selected_profiles):
        response = selected_profiles.to_numpy(dtype=float)
        if not np.isfinite(response).all() or np.any(np.ptp(response, axis=1) == 0):
            raise ValueError("Eligible bound profiles must be finite and nonconstant")
        if method == "mlm":
            oracle, unresolved = _qr_t_oracle(design, response)
        else:
            checked = [
                _qr_t_oracle(np.column_stack([np.ones(len(gene_ids)), adjacency[:, j]]), response)
                for j in eligible_columns
            ]
            oracle = np.column_stack([result[0][:, 0] for result in checked])
            unresolved = np.logical_or.reduce([result[1] for result in checked])
        unresolved_count = int(unresolved.sum())
        unresolved_ids = selected_profiles.index[unresolved]
        affected = observations.observation_id.isin(unresolved_ids)
        observations.loc[affected, "eligible"] = False
        observations.loc[affected, "source_status"] = "non_estimable"
        observations.loc[affected, "source_reason"] = (
            "near_zero_model_residual_variance: one_or_more_ULM_models_have_unresolved_residual_variance; entire profile excluded to preserve the fixed BH family"
            if method == "ulm"
            else "near_zero_model_residual_variance: joint MLM residual is not numerically resolved"
        )
        selected_profiles = selected_profiles.loc[~unresolved]
        oracle = oracle[~unresolved]
        if not np.isfinite(oracle).all():
            raise ValueError(
                "Stable QR numerical validity check was not finite; activity is not estimable"
            )
    native_called = bool(eligible_regulators and len(selected_profiles))
    if native_called:
        import decoupler as dc

        native_network = resource.loc[resource.source.isin(eligible_regulators)].copy()
        native_scores, native_p = getattr(dc.mt, method)(
            selected_profiles,
            native_network,
            tmin=int(min_targets),
            raw=False,
            empty=False,
            bsize=250000,
            verbose=False,
            tval=True,
        )
        expected_rows = selected_profiles.index.tolist()
        if (
            native_scores.index.tolist() != expected_rows
            or set(native_scores.columns) != set(eligible_regulators)
            or native_p.index.tolist() != expected_rows
            or set(native_p.columns) != set(eligible_regulators)
        ):
            raise RuntimeError("Native decoupler returned an unexpected observation/regulator axis")
        actual = native_scores[eligible_regulators].to_numpy(dtype=float)
        finite = np.isfinite(actual)
        if not np.all(np.isclose(actual[finite], oracle[finite], rtol=_T_RTOL, atol=_T_ATOL)):
            raise ValueError(
                "Native decoupler numerical t statistics disagree with stable QR validity check (rtol=1e-6, atol=1e-8); candidate rejected without replacing native results"
            )
        if probe_regulator_environment(parameters) != backend:
            raise RuntimeError(
                "Native decoupler source or dependency fingerprint changed during execution"
            )
    rows = []
    sample_table = (
        observations[["observation_id", "sample_id", "unit_id", "population_id"]]
        .reset_index(drop=True)
        .copy()
    )
    for reg in regulators.itertuples(index=False):
        sample_table[reg.score_column] = np.nan
    for i, obs in enumerate(observations.itertuples(index=False)):
        for reg in regulators.itertuples(index=False):
            score, pvalue, padj = np.nan, np.nan, np.nan
            status, reason = obs.source_status, obs.source_reason
            if obs.eligible:
                status, reason = reg.source_status, reg.source_reason
                if reg.eligible:
                    score = float(native_scores.loc[obs.observation_id, reg.regulator_id])
                    p = float(native_p.loc[obs.observation_id, reg.regulator_id])
                    if not np.isfinite(score) or not np.isfinite(p) or not 0 <= p <= 1:
                        score = np.nan
                        status, reason = (
                            "nonfinite_native_result",
                            "Native score or probability was not finite/in range",
                        )
                    else:
                        if method == "ulm":
                            padj = p
                        else:
                            pvalue = p
                        sample_table.iloc[i, sample_table.columns.get_loc(reg.score_column)] = score
            eligible = status == "measured"
            rows.append(
                [
                    obs.observation_id,
                    obs.sample_id,
                    obs.unit_id,
                    obs.population_id,
                    reg.regulator_id,
                    score,
                    eligible,
                    status,
                    reason,
                    pvalue,
                    padj,
                ]
            )
    table = pd.DataFrame(rows, columns=_TABLE_COLUMNS)
    output_audit = {
        "schema_version": _ACTIVITY_SCHEMA,
        "parameters": deepcopy(parameters),
        "upstream_profile_id": audit["profile_id"],
        "profile_audit": deepcopy(audit),
        "estimand": _ESTIMAND,
        "method": f"decoupler_{method}",
        "backend": backend,
        "native_called": native_called,
        "native_parameters": {
            "tmin": int(min_targets),
            "raw": False,
            "empty": False,
            "bsize": 250000,
            "tval": True,
        },
        "design": {
            "n_measured_genes": len(gene_ids),
            "modeled_regulators": eligible_regulators,
            "n_modeled_regulators": len(eligible_regulators),
            "joint_design_rank": rank,
            "degrees_of_freedom": dof,
            "joint_design_condition_number": (
                condition if condition is None or np.isfinite(condition) else None
            ),
        },
        "native_probability": (
            "within_profile_BH_across_modeled_regulators"
            if method == "ulm"
            else "unadjusted_gene_model_two_sided_t"
        ),
        "native_numeric_limits": {
            "ulm": "BH output is rounded to float32; correlation t transform uses epsilon at perfect fit",
            "mlm": "native 2*(1-t.cdf) may return zero by cancellation at large t; not a calibrated patient P",
        },
        "numerical_validity": {
            "check": "stable_QR_t_agreement_only_no_score_replacement",
            "rtol": _T_RTOL,
            "atol": _T_ATOL,
            "oracle_response_transform": "subtract first feature and divide by positive gene-wise range; slope t is invariant",
            "unresolved_residual_rule": "norm(residual) <= 64*float64_epsilon*norm(transformed_response)",
            "n_unresolved_profiles": unresolved_count,
            "unresolved_scope": "entire profile; ULM keeps the fixed regulator BH family rather than deleting a model",
        },
        "resource_sha256": _frame_digest(resource),
        "table_sha256": _frame_digest(table),
        "observations_sha256": _frame_digest(observations),
        "sample_table_sha256": _frame_digest(sample_table),
        "regulators_sha256": _frame_digest(regulators),
        "source_identity_verified": "content hashes and installed-source fingerprint only; biological provenance declarations not independently verified",
        "claim_boundary": "fixed-network activity on sample/population mean log1p expression; not GRN discovery, TF expression, causal regulation or patient-level significance",
        "scientific_validation": "NOT_EVALUATED",
    }
    output_audit["activity_id"] = _digest(output_audit)
    return {
        "table": table,
        "sample_table": sample_table,
        "observations": observations.copy(deep=True),
        "regulators": regulators,
        "resource": resource,
        "audit": output_audit,
    }
