"""Sample-local LIANA computations with a complete declared coverage ledger.

The methods here are LIANA implementations, not standalone CellPhoneDB or R
CellChat. Expression-derived candidates and label permutations do not establish
signaling, patient-level differences, or independently validated biology.
"""

from __future__ import annotations

import hashlib
import importlib
import importlib.metadata
import json
import warnings
from copy import deepcopy
from numbers import Real
from pathlib import Path

import numpy as np
import pandas as pd
from anndata import AnnData
from scipy import sparse

_PARAMETERS = {
    "method",
    "sample_key",
    "unit_key",
    "groupby",
    "layer",
    "populations",
    "pairs",
    "expr_prop",
    "min_cells",
    "n_permutations",
    "random_state",
    "expression_provenance",
    "resource_provenance",
}
_METRICS = {
    "cellphonedb": ("lr_means", "cellphone_pvals"),
    "connectome": ("expr_prod", "scaled_weight"),
}
_NUMERIC_NATIVE = ["ligand_means", "receptor_means", "ligand_props", "receptor_props"]


def _text(value):
    return isinstance(value, str) and bool(value.strip())


def _integer(value, minimum):
    return (
        isinstance(value, (int, np.integer))
        and not isinstance(value, (bool, np.bool_))
        and value >= minimum
    )


def _json(value):
    return json.dumps(value, ensure_ascii=False, separators=(",", ":"), allow_nan=False)


def _hash_json(value):
    return hashlib.sha256(_json(value).encode()).hexdigest()


def _validate_parameters(parameters: dict) -> None:
    """Shared planning/direct validation with no backend invocation or defaults."""
    if not isinstance(parameters, dict) or set(parameters) != _PARAMETERS:
        raise ValueError(f"LIANA requires exactly these parameters: {sorted(_PARAMETERS)}")
    p = parameters
    if not isinstance(p["method"], str) or p["method"] not in _METRICS:
        raise ValueError("method must be cellphonedb or connectome")
    for key in ["sample_key", "unit_key", "groupby"]:
        if not _text(p[key]):
            raise ValueError(f"{key} must be a nonempty string")
    if p["layer"] is not None and not _text(p["layer"]):
        raise ValueError("layer must be explicitly None or a nonempty layer name")
    populations = p["populations"]
    if (
        not isinstance(populations, list)
        or not populations
        or any(not _text(x) for x in populations)
        or len(set(populations)) != len(populations)
    ):
        raise ValueError("populations must be a nonempty list of unique strings")
    pairs = p["pairs"]
    if not isinstance(pairs, list) or not pairs:
        raise ValueError("pairs must be a nonempty list of source/target declarations")
    seen = set()
    for pair in pairs:
        if (
            not isinstance(pair, dict)
            or set(pair) != {"source", "target"}
            or any(not _text(x) or x not in populations for x in pair.values())
        ):
            raise ValueError("Each pair must contain source and target from populations")
        key = (pair["source"], pair["target"])
        if key in seen:
            raise ValueError("pairs must be unique")
        seen.add(key)
    prop = p["expr_prop"]
    if (
        not isinstance(prop, Real)
        or isinstance(prop, (bool, np.bool_))
        or not np.isfinite(prop)
        or not 0 <= prop <= 1
    ):
        raise ValueError("expr_prop must be a finite real number in [0, 1]")
    for name, lower in [("min_cells", 2), ("random_state", 0), ("n_permutations", 0)]:
        if not _integer(p[name], lower):
            raise ValueError(f"{name} must be an integer >= {lower}")
    if p["method"] == "cellphonedb" and p["n_permutations"] < 1:
        raise ValueError("cellphonedb requires positive n_permutations")
    if p["method"] == "connectome" and p["n_permutations"] != 0:
        raise ValueError("connectome requires n_permutations=0: it does not permute")
    for name, keys in [
        (
            "expression_provenance",
            {"definition", "normalization", "scale", "species", "gene_namespace"},
        ),
        ("resource_provenance", {"resource_id", "version", "source", "species", "gene_namespace"}),
    ]:
        if (
            not isinstance(p[name], dict)
            or set(p[name]) != keys
            or any(not _text(x) for x in p[name].values())
        ):
            raise ValueError(f"{name} requires exactly nonempty strings: {sorted(keys)}")
    if p["expression_provenance"]["scale"] != "log1p":
        raise ValueError("expression_provenance scale must be log1p; no normalization is performed")
    for key in ["species", "gene_namespace"]:
        if p["expression_provenance"][key] != p["resource_provenance"][key]:
            raise ValueError(f"Expression/resource {key} declarations must agree")


def probe_liana_environment(parameters: dict) -> dict:
    """Import the installed backend and fingerprint its actual package source tree."""
    _validate_parameters(parameters)
    backend = importlib.import_module("liana")
    root = Path(backend.__file__).resolve().parent
    records = []
    for path in sorted(root.rglob("*")):
        if (
            path.is_file()
            and "__pycache__" not in path.parts
            and path.suffix not in {".pyc", ".pyo"}
        ):
            records.append(
                [path.relative_to(root).as_posix(), hashlib.sha256(path.read_bytes()).hexdigest()]
            )
    versions = {}
    for package in [
        "liana",
        "anndata",
        "scanpy",
        "numba",
        "llvmlite",
        "numpy",
        "scipy",
        "pandas",
        "joblib",
        "mudata",
    ]:
        versions[package] = importlib.metadata.version(package)
    return {
        "implementation": "liana",
        "source_root": str(root),
        "source_tree_sha256": _hash_json(records),
        "source_file_count": len(records),
        "versions": versions,
    }


def _frame(frame, columns, name):
    if (
        not isinstance(frame, pd.DataFrame)
        or not frame.columns.is_unique
        or set(frame.columns) != set(columns)
    ):
        raise ValueError(f"{name} requires exactly these columns: {columns}")
    result = frame.loc[:, columns].copy(deep=True)
    for column in columns:
        if any(not _text(x) for x in result[column]):
            raise ValueError(f"{name}.{column} must contain complete nonempty strings")
    return result


def _subunits(value):
    parts = value.split("_")
    if "&" in value or any(not _text(x) for x in parts) or len(set(parts)) != len(parts):
        raise ValueError(
            "Resource complexes use '_' between unique nonempty subunits; '&' is reserved"
        )
    return parts


def _matrix_identity(matrix):
    digest = hashlib.sha256()
    digest.update(_json(list(matrix.shape)).encode())
    digest.update(str(matrix.dtype).encode())
    if sparse.issparse(matrix):
        matrix = matrix.tocsr(copy=True)
        for values in [matrix.data, matrix.indices, matrix.indptr]:
            digest.update(np.ascontiguousarray(values).tobytes())
    else:
        digest.update(np.ascontiguousarray(matrix).tobytes())
    return digest.hexdigest()


def _prepare_expression(adata, layer):
    if layer is not None and layer not in adata.layers:
        raise ValueError(f"Requested expression layer is absent: {layer}")
    selected = adata.X if layer is None else adata.layers[layer]
    if selected is None or not hasattr(selected, "dtype") or selected.dtype.kind not in "iuf":
        raise ValueError("Selected expression must be finite nonnegative real numeric data")
    values = selected.data if sparse.issparse(selected) else np.asarray(selected)
    if np.any(~np.isfinite(values)) or np.any(values < 0):
        raise ValueError("Selected expression must be finite and nonnegative")
    # Own storage before canonicalization. Float64 prevents integer duplicate
    # summation overflow; LIANA itself computes from float32 in this contract.
    matrix = sparse.csr_matrix(
        selected, dtype=np.result_type(selected.dtype, np.float64), copy=True
    )
    matrix.sum_duplicates()
    matrix.eliminate_zeros()
    with np.errstate(over="ignore", under="ignore", invalid="ignore"):
        staged = matrix.astype(np.float32)
    if np.any(~np.isfinite(staged.data)) or np.any((matrix.data > 0) & (staged.data == 0)):
        raise ValueError(
            "Selected expression loses positive values or becomes nonfinite in native float32"
        )
    staged.sum_duplicates()
    staged.eliminate_zeros()
    staged.sort_indices()
    return staged, _matrix_identity(selected)


def _native_columns(method):
    numeric = list(_NUMERIC_NATIVE)
    if method == "connectome":
        numeric += ["ligand_zscores", "receptor_zscores"]
    return numeric + list(_METRICS[method])


def _check_native(frame, method, populations, resource, fractions, expr_prop):
    keys = ["source", "target", "ligand_complex", "receptor_complex"]
    required = keys + ["ligand", "receptor"] + _native_columns(method)
    if (
        not isinstance(frame, pd.DataFrame)
        or not frame.columns.is_unique
        or not set(required).issubset(frame.columns)
    ):
        raise ValueError("LIANA returned an invalid native table schema")
    if frame.duplicated(keys).any():
        raise ValueError("LIANA returned duplicate native interaction identities")
    known = set(resource.itertuples(index=False, name=None))
    for record in frame.to_dict("records"):
        if any(not _text(record[key]) for key in keys + ["ligand", "receptor"]):
            raise ValueError("LIANA returned an invalid native identity")
        source, target = record["source"], record["target"]
        ligand, receptor = record["ligand_complex"], record["receptor_complex"]
        if (
            source not in populations
            or target not in populations
            or (ligand, receptor) not in known
        ):
            raise ValueError("LIANA returned unknown native identities")
        if record["ligand"] not in _subunits(ligand) or record["receptor"] not in _subunits(
            receptor
        ):
            raise ValueError("LIANA returned a subunit outside its declared complex")
        props = [fractions[source][x] for x in _subunits(ligand)] + [
            fractions[target][x] for x in _subunits(receptor)
        ]
        if min(props) < expr_prop:
            raise ValueError(
                "LIANA returned an interaction below the declared expression threshold"
            )
        for column in _native_columns(method):
            value = record[column]
            if (
                not isinstance(value, Real)
                or isinstance(value, (bool, np.bool_))
                or not np.isfinite(value)
            ):
                raise ValueError(f"LIANA returned a nonfinite or nonnumeric {column}")
        for column in ["ligand_props", "receptor_props"] + (
            ["cellphone_pvals"] if method == "cellphonedb" else []
        ):
            if not 0 <= record[column] <= 1:
                raise ValueError(f"LIANA returned {column} outside [0, 1]")
        if record[_METRICS[method][0]] < 0:
            raise ValueError("LIANA returned a negative magnitude")
    return frame.copy(deep=True)


def run_liana_sample_interactions(
    adata,
    resource,
    samples,
    *,
    method,
    sample_key,
    unit_key,
    groupby,
    layer,
    populations,
    pairs,
    expr_prop,
    min_cells,
    n_permutations,
    random_state,
    expression_provenance,
    resource_provenance,
) -> dict:
    """Compute one named LIANA method independently for each declared sample.

    ``resource`` has exactly ligand/receptor strings, with underscores denoting
    all required complex subunits. ``samples`` is the complete sample_id/unit_id/
    status roster; status is observed or missing. All observed groups meeting
    min_cells form the sample-local background, even for unrequested pairs.
    Every roster × requested pair × resource row remains in ``table``; excluded
    or unavailable scores are NA. ``native`` preserves actual backend returns.

    CPDB P-values are unadjusted native label-permutation diagnostics, not patient
    inference. Connectome does not produce P-values. ``units`` counts evaluable
    specimens per independent unit without pooling values or replicating units.
    Inputs are never mutated. No normalization, resource download, comparison,
    multiple-testing correction or clinical inference is performed.
    """
    parameters = {k: v for k, v in locals().items() if k not in {"adata", "resource", "samples"}}
    _validate_parameters(parameters)
    if not isinstance(adata, AnnData):
        raise ValueError("adata must be an AnnData")
    for names, role in [(adata.obs_names, "cell"), (adata.var_names, "gene")]:
        if not names.is_unique or any(not _text(x) for x in names):
            raise ValueError(f"{role} IDs must be unique nonempty strings")
    if not adata.obs.columns.is_unique:
        raise ValueError("obs columns must be unique")
    for key in {sample_key, unit_key, groupby}:
        if key not in adata.obs or any(not _text(x) for x in adata.obs[key]):
            raise ValueError(f"obs.{key} must contain complete nonempty strings")
    resource = _frame(resource, ["ligand", "receptor"], "resource")
    if resource.empty or resource.duplicated().any():
        raise ValueError("resource must contain unique nonempty ligand/receptor pairs")
    subunits = {value: _subunits(value) for column in resource for value in resource[column]}
    roster = _frame(samples, ["sample_id", "unit_id", "status"], "samples")
    if (
        roster.empty
        or roster.sample_id.duplicated().any()
        or not set(roster.status).issubset({"observed", "missing"})
    ):
        raise ValueError("samples requires unique sample IDs and observed/missing status")
    roster_map = roster.set_index("sample_id").to_dict("index")
    if not set(adata.obs[groupby]).issubset(populations):
        raise ValueError("Every observed group must belong to populations")
    for sample, unit in adata.obs[[sample_key, unit_key]].itertuples(index=False, name=None):
        if sample not in roster_map or roster_map[sample]["unit_id"] != unit:
            raise ValueError("Observed sample/unit identities disagree with the declared roster")
        if roster_map[sample]["status"] == "missing":
            raise ValueError("A roster sample declared missing cannot contain observed cells")
    expression, expression_hash = _prepare_expression(adata, layer)
    environment = probe_liana_environment(parameters)
    backend = importlib.import_module("liana")
    native_params = dict(
        groupby=groupby,
        resource_name=None,
        expr_prop=float(expr_prop),
        min_cells=int(min_cells),
        use_raw=False,
        layer=None,
        groupby_pairs=None,
        spatial_key=None,
        spatial_kwargs=None,
        return_all_lrs=False,
        inplace=False,
        n_jobs=1,
        n_perms=int(n_permutations) if method == "cellphonedb" else None,
        seed=int(random_state),
        verbose=False,
    )
    genes = adata.var_names.tolist()
    gene_set = set(genes)
    resource_records = []
    for ligand, receptor in resource.itertuples(index=False, name=None):
        resource_records.append(
            {
                "ligand": ligand,
                "receptor": receptor,
                "ligand_subunits": _json(subunits[ligand]),
                "receptor_subunits": _json(subunits[receptor]),
                "ligand_missing_subunits": _json(
                    [x for x in subunits[ligand] if x not in gene_set]
                ),
                "receptor_missing_subunits": _json(
                    [x for x in subunits[receptor] if x not in gene_set]
                ),
                "all_subunits_measured": all(
                    x in gene_set for x in subunits[ligand] + subunits[receptor]
                ),
            }
        )
    rows, native_frames, sample_rows, warning_records = [], [], [], []
    for declared in roster.to_dict("records"):
        sample, unit = declared["sample_id"], declared["unit_id"]
        positions = np.flatnonzero(adata.obs[sample_key].to_numpy() == sample)
        x = expression[positions].copy()
        labels = adata.obs[groupby].iloc[positions].to_numpy()
        counts = {label: int(np.count_nonzero(labels == label)) for label in populations}
        eligible_groups = [label for label in populations if counts[label] >= min_cells]
        fractions = {
            label: dict(
                zip(
                    genes,
                    np.asarray(x[labels == label].getnnz(axis=0) / counts[label]).ravel(),
                    strict=True,
                )
            )
            for label in populations
            if counts[label]
        }
        expressed_genes = set(np.asarray(genes)[np.asarray(x.getnnz(axis=0)).ravel() > 0])
        usable_resource = resource[
            [
                all(gene in expressed_genes for gene in subunits[l] + subunits[r])
                for l, r in resource.itertuples(index=False, name=None)
            ]
        ].copy()
        sample_reason = (
            "missing_sample"
            if declared["status"] == "missing"
            else (
                "empty_sample"
                if not len(positions)
                else "insufficient_groups" if len(eligible_groups) < 2 else None
            )
        )
        sample_candidates = []
        for pair in pairs:
            source, target = pair["source"], pair["target"]
            for definition in resource_records:
                ligand, receptor = definition["ligand"], definition["receptor"]
                missing_l = [g for g in subunits[ligand] if g not in gene_set]
                missing_r = [g for g in subunits[receptor] if g not in gene_set]
                zero_l = [g for g in subunits[ligand] if g in gene_set and g not in expressed_genes]
                zero_r = [
                    g for g in subunits[receptor] if g in gene_set and g not in expressed_genes
                ]
                lf = (
                    min((fractions[source][g] for g in subunits[ligand]), default=np.nan)
                    if counts[source] and not missing_l
                    else np.nan
                )
                rf = (
                    min((fractions[target][g] for g in subunits[receptor]), default=np.nan)
                    if counts[target] and not missing_r
                    else np.nan
                )
                status = sample_reason or (
                    "missing_group"
                    if not counts[source] or not counts[target]
                    else (
                        "insufficient_cells"
                        if min(counts[source], counts[target]) < min_cells
                        else (
                            "missing_subunit"
                            if missing_l or missing_r
                            else (
                                "unexpressed_subunit"
                                if zero_l or zero_r
                                else (
                                    "low_expression"
                                    if min(lf, rf) < expr_prop
                                    else "backend_not_returned"
                                )
                            )
                        )
                    )
                )
                sample_candidates.append(
                    {
                        "observation_id": _hash_json([sample, source, target, ligand, receptor]),
                        "sample_id": sample,
                        "unit_id": unit,
                        "source": source,
                        "target": target,
                        "ligand": ligand,
                        "receptor": receptor,
                        "method": f"liana_{method}",
                        "score": np.nan,
                        "eligible": False,
                        "status": status,
                        "reason": status,
                        "n_source": counts[source],
                        "n_target": counts[target],
                        "n_cells_sample": len(positions),
                        "n_eligible_groups": len(eligible_groups),
                        "n_background_cells": sum(counts[g] for g in eligible_groups),
                        "ligand_min_fraction": float(lf),
                        "receptor_min_fraction": float(rf),
                        "ligand_missing_subunits": _json(missing_l),
                        "receptor_missing_subunits": _json(missing_r),
                        "ligand_unexpressed_subunits": _json(zero_l),
                        "receptor_unexpressed_subunits": _json(zero_r),
                        **dict.fromkeys(_native_columns(method), np.nan),
                    }
                )
        ready = any(row["status"] == "backend_not_returned" for row in sample_candidates)
        execution_status = "not_run"
        native_count = 0
        if ready:
            private_obs = adata.obs.iloc[positions][
                list(dict.fromkeys([sample_key, unit_key, groupby]))
            ].copy(deep=True)
            staged = AnnData(X=x, obs=private_obs, var=pd.DataFrame(index=adata.var_names.copy()))
            try:
                with warnings.catch_warnings(record=True) as captured:
                    warnings.simplefilter("always")
                    native = getattr(backend.mt, method)(
                        staged, resource=usable_resource.copy(deep=True), **native_params
                    )
            except Exception as error:
                raise RuntimeError(
                    f"LIANA {method} failed for sample {sample!r}: {error}"
                ) from error
            warning_records.extend(
                {
                    "sample_id": sample,
                    "category": item.category.__name__,
                    "message": str(item.message),
                }
                for item in captured
            )
            native = _check_native(
                native, method, eligible_groups, usable_resource, fractions, expr_prop
            )
            lookup = {
                (r["source"], r["target"], r["ligand_complex"], r["receptor_complex"]): r
                for r in native.to_dict("records")
            }
            for row in sample_candidates:
                key = (row["source"], row["target"], row["ligand"], row["receptor"])
                if key in lookup:
                    if row["status"] != "backend_not_returned":
                        raise ValueError(
                            "LIANA returned a candidate outside independently checked coverage"
                        )
                    row.update({name: lookup[key][name] for name in _native_columns(method)})
                    row.update(
                        score=lookup[key][_METRICS[method][0]],
                        eligible=True,
                        status="measured",
                        reason=None,
                    )
            native.insert(0, "method", f"liana_{method}")
            native.insert(0, "unit_id", unit)
            native.insert(0, "sample_id", sample)
            native_frames.append(native)
            native_count = len(native)
            execution_status = "completed"
        sample_rows.append(
            {
                **declared,
                "execution_status": execution_status,
                "reason": sample_reason or ("no_eligible_candidates" if not ready else None),
                "n_cells": len(positions),
                "n_eligible_groups": len(eligible_groups),
                "n_background_cells": sum(counts[g] for g in eligible_groups),
                "n_resource_declared": len(resource),
                "n_resource_native": len(usable_resource),
                "n_candidates_expected": len(sample_candidates),
                "n_candidates_evaluable": sum(row["eligible"] for row in sample_candidates),
                "n_native_rows": native_count,
                "n_permutations_performed": (
                    int(n_permutations) if ready and method == "cellphonedb" else 0
                ),
            }
        )
        rows.extend(sample_candidates)
    table = pd.DataFrame(rows)
    native_columns = [
        "sample_id",
        "unit_id",
        "method",
        "source",
        "target",
        "ligand_complex",
        "receptor_complex",
        "ligand",
        "receptor",
    ] + _native_columns(method)
    native_table = (
        pd.concat(native_frames, ignore_index=True)
        if native_frames
        else pd.DataFrame(columns=native_columns)
    )
    unit_rows = []
    for key, frame in table.groupby(
        ["unit_id", "source", "target", "ligand", "receptor"], sort=False
    ):
        unit_rows.append(
            {
                **dict(
                    zip(["unit_id", "source", "target", "ligand", "receptor"], key, strict=True)
                ),
                "method": f"liana_{method}",
                "n_samples_expected": len(frame),
                "n_samples_evaluable": int(frame.eligible.sum()),
                "n_samples_unavailable": int((~frame.eligible).sum()),
                "status": "evaluable" if frame.eligible.any() else "not_evaluable",
            }
        )
    if probe_liana_environment(parameters) != environment:
        raise RuntimeError("LIANA environment changed during execution")
    # Canonical JSON parameters own their nested values and exclude numpy scalars.
    clean_parameters = deepcopy(parameters)
    for name in ["min_cells", "n_permutations", "random_state"]:
        clean_parameters[name] = int(clean_parameters[name])
    clean_parameters["expr_prop"] = float(clean_parameters["expr_prop"])
    return {
        "table": table,
        "native": native_table,
        "samples": pd.DataFrame(sample_rows),
        "units": pd.DataFrame(unit_rows),
        "resource": pd.DataFrame(resource_records),
        "audit": {
            "method": f"liana_{method}",
            "parameters": clean_parameters,
            "native_parameters": native_params,
            "backend": environment,
            "expression_source": "X" if layer is None else f"layers/{layer}",
            "expression_sha256": expression_hash,
            "native_expression_dtype": "float32",
            "cell_gene_ids_sha256": _hash_json([adata.obs_names.tolist(), genes]),
            "obs_metadata_sha256": _hash_json(
                {
                    "roles": {"sample_key": sample_key, "unit_key": unit_key, "groupby": groupby},
                    "aligned_rows": [
                        [cell, sample, unit, group]
                        for cell, sample, unit, group in zip(
                            adata.obs_names,
                            adata.obs[sample_key],
                            adata.obs[unit_key],
                            adata.obs[groupby],
                            strict=True,
                        )
                    ],
                }
            ),
            "resource_sha256": _hash_json(resource.to_dict("records")),
            "samples_sha256": _hash_json(roster.to_dict("records")),
            "n_samples_expected": len(roster),
            "n_units_expected": roster.unit_id.nunique(),
            "n_candidates_expected": len(table),
            "n_candidates_evaluable": int(table.eligible.sum()),
            "warnings": warning_records,
            "scientific_validation": "NOT_EVALUATED",
            "independent_unit_inference": "not_performed",
            "valid_for_publication_inference": False,
            "expression_provenance_verified": False,
            "resource_provenance_verified": False,
            "rules": {
                "background": "All sample-local groups meeting min_cells; requested pairs do not filter background",
                "resource_prefilter": "Only complete measured and sample-expressed complexes reach native; full resource remains in ledger",
                "native_pairs": "All actual eligible native pairs retained, including pairs outside requested table",
                "complex_aggregation": "Native minimum mean subunits; CPDB permutations condition on the observed selected subunits",
                "native_p": "CPDB exceedance/n_perms without plus-one in installed 1.7.1; diagnostic only; no patient P or correction",
                "float32": "Private conversion and canonicalization; reject nonfinite or positive-to-zero conversion; original unchanged",
                "zero_threshold": "At expr_prop=0, a measured group-specific zero may have native score zero; sample-wide unexpressed subunits remain unavailable",
                "claim_boundary": "Expression/resource candidate evidence only; no communication truth, physical contact, causal or patient difference claim",
            },
        },
    }
