"""Isolated legacy CellPhoneDB CLI integration, not the v5 Python API.

Protocol: https://raw.githubusercontent.com/ventolab/CellphoneDB/v3.1.0/README.md
The legacy CLI supports h5ad, --counts-data, --database and --output-path. This
wrapper requires an existing local database; it never selects/downloads one.
Process/schema checks do not establish backend identity or biological validity.
"""

from __future__ import annotations

import csv
import hashlib
import json
import logging
import os
import shutil
import subprocess
import tempfile
from collections.abc import Mapping
from copy import deepcopy
from numbers import Integral
from pathlib import Path

import anndata
import numpy as np
import pandas as pd
from scipy import sparse

log = logging.getLogger(__name__)
_FILES = ("pvalues", "significant_means", "means", "deconvoluted")
_METADATA = (
    "id_cp_interaction",
    "interacting_pair",
    "partner_a",
    "partner_b",
    "gene_a",
    "gene_b",
    "secreted",
    "receptor_a",
    "receptor_b",
    "annotation_strategy",
    "is_integrin",
)
_DECONVOLUTED = (
    "gene_name",
    "uniprot",
    "is_complex",
    "protein_name",
    "complex_name",
    "id_cp_interaction",
)
_PROTOCOL_SOURCE = "https://raw.githubusercontent.com/ventolab/CellphoneDB/v3.1.0/README.md"


def _text(value, name):
    if not isinstance(value, str) or not value.strip() or any(c in value for c in "\t\r\n\x00"):
        raise ValueError(f"{name} must be a nonempty string without control delimiters")


def _integer(value, name):
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, Integral) or value < 1:
        raise ValueError(f"{name} must be a positive integer")


def _identifiers(values, name, *, unique=False, labels=False):
    result = list(values)
    for value in result:
        _text(value, name)
        if labels and ("|" in value or value.replace(".", "", 1).lstrip("+-").isdigit()):
            raise ValueError(f"{name} must be nonnumeric cell-type labels without '|'")
    if unique and len(set(result)) != len(result):
        raise ValueError(f"{name} must be unique")
    return result


def _hash(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _options(
    out_dir, iterations, threads, database, executable, expression_provenance, identifier_type
):
    _integer(iterations, "iterations")
    _integer(threads, "threads")
    _text(expression_provenance, "expression_provenance")
    if identifier_type not in ("ensembl", "gene_name", "hgnc_symbol"):
        raise ValueError("identifier_type must be ensembl, gene_name, or hgnc_symbol")
    if database is None or not isinstance(database, (str, os.PathLike)):
        raise ValueError("database must explicitly identify an existing local legacy database")
    database = Path(database).expanduser().resolve()
    if not database.is_file() or database.stat().st_size == 0:
        raise ValueError(
            "database must be a nonempty existing local file; version downloads are unsupported"
        )
    if not isinstance(out_dir, (str, os.PathLike)) or not str(out_dir).strip():
        raise ValueError("out_dir must be an explicit nonempty path")
    root = Path(out_dir).expanduser().resolve()
    if root.exists() and not root.is_dir():
        raise ValueError("out_dir must be a directory")
    executable = os.fspath(executable) if isinstance(executable, os.PathLike) else executable
    _text(executable, "executable")
    found = shutil.which(executable)
    if found is None:
        raise FileNotFoundError("Legacy CellPhoneDB executable was not found; no backend was run")
    return root, database, Path(found).resolve()


def _source(adata, groupby, layer, use_raw, copy):
    if not isinstance(adata, anndata.AnnData) or adata.n_obs == 0:
        raise ValueError("A nonempty AnnData is required")
    if type(copy) is not bool or type(use_raw) is not bool:
        raise ValueError("copy and use_raw must be literal booleans")
    if adata.isbacked or (adata.is_view and not copy):
        raise ValueError("Use an in-memory AnnData; views require copy=True")
    _text(groupby, "groupby")
    if not adata.obs.columns.is_unique or groupby not in adata.obs:
        raise ValueError("groupby must identify a unique obs column")
    _identifiers(adata.obs_names, "cell IDs", unique=True)
    labels = _identifiers(adata.obs[groupby], "cell-type labels", labels=True)
    if set(labels).intersection((*_DECONVOLUTED, "gene", "multidata_id")):
        raise ValueError("Cell-type labels must not collide with deconvoluted metadata columns")
    if "sclucid" in adata.uns and not isinstance(adata.uns["sclucid"], Mapping):
        raise ValueError("adata.uns['sclucid'] must be a mapping")
    if layer is not None:
        _text(layer, "layer")
        if use_raw:
            raise ValueError("layer and use_raw=True are mutually exclusive")
        if layer not in adata.layers:
            raise ValueError(f"Expression layer {layer!r} is missing")
        matrix, var, source = adata.layers[layer], adata.var, f"layers/{layer}"
    elif use_raw:
        if adata.raw is None:
            raise ValueError("use_raw=True requires adata.raw")
        matrix, var, source = adata.raw.X, adata.raw.var, "raw/X"
    else:
        matrix, var, source = adata.X, adata.var, "X"
    genes = _identifiers(var.index, "gene IDs", unique=True)
    if not genes or matrix is None:
        raise ValueError("Selected expression must contain genes and a matrix")
    values = matrix.data if sparse.issparse(matrix) else np.asarray(matrix)
    if (
        not np.issubdtype(values.dtype, np.number)
        or np.iscomplexobj(values)
        or not np.isfinite(values).all()
        or (values < 0).any()
    ):
        raise ValueError("Selected expression must be real, finite and nonnegative")
    if matrix.shape != (adata.n_obs, len(genes)):
        raise ValueError("Selected expression dimensions do not match cell/gene IDs")
    return matrix, genes, labels, source


def _numbers(series, name, *, allow_missing=False):
    if series.map(lambda value: isinstance(value, (bool, np.bool_))).any():
        raise ValueError(f"{name} must be numeric, not boolean")
    try:
        values = pd.to_numeric(
            series.mask(series.isin(["", "nan", "NaN"]), np.nan), errors="raise"
        ).to_numpy(dtype=float)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} must be numeric") from exc
    if (
        np.isinf(values).any()
        or (not allow_missing and np.isnan(values).any())
        or (values < 0).any()
    ):
        raise ValueError(
            f"{name} must be nonnegative finite values{' or missing' if allow_missing else ''}"
        )
    return values


def _validate_results(results, labels=None):
    if not isinstance(results, Mapping) or not set(_FILES).issubset(results):
        raise ValueError("All four legacy CellPhoneDB result tables are required")
    tables = {}
    for key in _FILES:
        table = results[key]
        if not isinstance(table, pd.DataFrame) or not table.columns.is_unique:
            raise ValueError(f"{key} must be a table with unique columns")
        required = _DECONVOLUTED if key == "deconvoluted" else _METADATA
        if not set(required).issubset(table):
            raise ValueError(f"{key} is missing required legacy metadata columns")
        tables[key] = table.copy(deep=True)
    pairs = [key for key in tables["means"] if "|" in key]
    if not pairs or any(
        len(pair.split("|")) != 2 or any(not name for name in pair.split("|")) for pair in pairs
    ):
        raise ValueError("CellPhoneDB means must contain named cell-type pair columns")
    if labels is None:
        labels = sorted({label for pair in pairs for label in pair.split("|")})
    expected = {f"{first}|{second}" for first in labels for second in labels}
    if set(pairs) != expected:
        raise ValueError("Output pair columns must cover exactly the input cell-type pairs")
    reference = tables["means"]
    for key in ("means", "pvalues", "significant_means"):
        table = tables[key]
        if {col for col in table if "|" in col} != set(pairs):
            raise ValueError(f"{key} cell-type pair columns disagree")
        _identifiers(table.id_cp_interaction, f"{key} interaction IDs", unique=True)
        _identifiers(table.interacting_pair, f"{key} interacting_pair")
        if set(table.id_cp_interaction) != set(reference.id_cp_interaction):
            raise ValueError(f"{key} interaction IDs disagree")
        aligned = table.set_index("id_cp_interaction").reindex(reference.id_cp_interaction)
        for column in _METADATA[1:]:
            if (
                not aligned[column]
                .reset_index(drop=True)
                .fillna("")
                .equals(reference[column].reset_index(drop=True).fillna(""))
            ):
                raise ValueError(f"{key} metadata disagrees: {column}")
        for pair in pairs:
            table[pair] = _numbers(
                table[pair], f"{key}/{pair}", allow_missing=key == "significant_means"
            )
            if key == "pvalues" and (table[pair] > 1).any():
                raise ValueError("pvalues must be between 0 and 1")
        if key == "significant_means":
            if "rank" not in table:
                raise ValueError("significant_means requires the backend rank column")
            table["rank"] = _numbers(table["rank"], "significant_means/rank")
            for pair in pairs:
                left = (
                    table.set_index("id_cp_interaction")[pair]
                    .reindex(reference.id_cp_interaction)
                    .to_numpy()
                )
                right = reference[pair].to_numpy(dtype=float)
                positive = np.isfinite(left) & (left > 0)
                if not np.array_equal(left[positive], right[positive]):
                    raise ValueError("significant_means values disagree with means")
    deconvoluted = tables["deconvoluted"]
    if set(deconvoluted.columns) != set(_DECONVOLUTED).union(labels):
        raise ValueError(
            "deconvoluted must contain exactly the legacy metadata and input cell-type columns"
        )
    if set(deconvoluted.id_cp_interaction) != set(reference.id_cp_interaction):
        raise ValueError("deconvoluted interaction IDs disagree with means")
    for label in labels:
        deconvoluted[label] = _numbers(deconvoluted[label], f"deconvoluted/{label}")
    return tables, pairs


def _output_record(path):
    if not path.is_file() or path.is_symlink():
        raise ValueError(f"Missing regular result file: {path.name}")
    return {"sha256": _hash(path), "bytes": path.stat().st_size}


def _load_results(directory, labels):
    results = {}
    records = {}
    for name in _FILES:
        path = directory / f"{name}.txt"
        records[path.name] = _output_record(path)
        with path.open(newline="") as stream:
            header = next(csv.reader(stream, delimiter="\t"), [])
        if not header or len(set(header)) != len(header):
            raise ValueError(f"Invalid or duplicate output columns in {name}.txt")
        results[name] = pd.read_csv(
            path, sep="\t", keep_default_na=False, dtype={"id_cp_interaction": str}
        )
    tables = _validate_results(results, labels)[0]
    for name, record in records.items():
        if _output_record(directory / name) != record:
            raise ValueError(f"Output changed while reading CellPhoneDB results: {name}")
    return tables, records


def run_cellphonedb(
    adata: anndata.AnnData,
    groupby: str,
    out_dir: str,
    iterations: int = 1000,
    threads: int = 4,
    copy: bool = False,
    *,
    layer=None,
    use_raw=False,
    identifier_type="ensembl",
    database=None,
    executable="cellphonedb",
    expression_provenance=None,
) -> anndata.AnnData:
    """Run the legacy CLI in a new child directory, committing only complete results.

    A local database and expression_provenance are mandatory. X is used by
    default; raw requires use_raw=True. Normalization and human gene-identifier
    compatibility remain caller responsibilities. Failed directories are retained
    for diagnosis; old inputs/results and caller uns remain unchanged on failure.
    copy=True returns an independent AnnData, otherwise success updates the input.
    """
    matrix, genes, labels, source = _source(adata, groupby, layer, use_raw, copy)
    root, database, executable = _options(
        out_dir, iterations, threads, database, executable, expression_provenance, identifier_type
    )
    database_sha256 = _hash(database)
    root.mkdir(parents=True, exist_ok=True)
    directory = Path(tempfile.mkdtemp(prefix="cpdb-run-", dir=root))
    meta_path, counts_path = directory / "meta.txt", directory / "counts.h5ad"
    pd.DataFrame({"Cell": list(adata.obs_names), "cell_type": labels}).to_csv(
        meta_path, sep="\t", index=False
    )
    staged = anndata.AnnData(
        X=matrix, obs=pd.DataFrame(index=adata.obs_names.copy()), var=pd.DataFrame(index=genes)
    )
    staged.write_h5ad(counts_path)
    argv = [
        str(executable),
        "method",
        "statistical_analysis",
        str(meta_path),
        str(counts_path),
        "--output-path",
        str(directory),
        "--iterations",
        str(iterations),
        "--threads",
        str(threads),
        "--counts-data",
        identifier_type,
        "--database",
        str(database),
    ]
    hashes = {
        "source_sha256": _hash(__file__),
        "database_sha256": database_sha256,
        "executable_sha256": _hash(executable),
        "counts_sha256": _hash(counts_path),
        "meta_sha256": _hash(meta_path),
    }
    audit = {
        "protocol": "legacy_cli_statistical_analysis",
        "protocol_source": _PROTOCOL_SOURCE,
        "backend_version": "unverified",
        "scientific_validation": "NOT_EVALUATED",
        "status": "running",
        "argv": argv,
        **hashes,
    }
    audit_path = directory / "run.json"
    audit_path.write_text(json.dumps(audit, indent=2), encoding="utf-8")
    try:
        completed = subprocess.run(argv, check=True, capture_output=True, text=True, cwd=directory)
        (directory / "stdout.log").write_text(completed.stdout or "", encoding="utf-8")
        (directory / "stderr.log").write_text(completed.stderr or "", encoding="utf-8")
        for path, key in (
            (database, "database_sha256"),
            (executable, "executable_sha256"),
            (counts_path, "counts_sha256"),
            (meta_path, "meta_sha256"),
        ):
            if _hash(path) != hashes[key]:
                raise ValueError(f"Input changed during CellPhoneDB execution: {path.name}")
        results, output_records = _load_results(directory, sorted(set(labels)))
        audit["outputs"] = output_records
        params = {
            "groupby": groupby,
            "iterations": int(iterations),
            "threads": int(threads),
            "out_dir": str(directory),
            "requested_out_dir": str(root),
            "expression_source": source,
            "use_raw": use_raw,
            "layer": layer or "",
            "identifier_type": identifier_type,
            "expression_provenance": expression_provenance,
            "expression_scale": "caller_not_verified",
            "database": str(database),
            "executable": str(executable),
            "cell_types": sorted(set(labels)),
        }
        target = adata.copy() if copy else adata
        audit["status"] = "completed_process_and_validated_outputs"
        updated = dict(target.uns)
        updated["sclucid"] = dict(target.uns.get("sclucid", {}))
        updated["sclucid"]["cellphonedb"] = {
            "results": results,
            "params": params,
            "audit": deepcopy(audit),
        }
        audit_path.write_text(json.dumps(audit, indent=2), encoding="utf-8")
        target.uns = updated
        log.info(
            "Loaded %s interaction rows across %s cell-type pairs; candidate evidence only",
            len(results["means"]),
            len(set(labels)) ** 2,
        )
        return target
    except Exception as exc:
        audit.update(status="failed", error=f"{type(exc).__name__}: {exc}")
        if isinstance(exc, subprocess.CalledProcessError):
            (directory / "stdout.log").write_text(exc.stdout or "", encoding="utf-8")
            (directory / "stderr.log").write_text(exc.stderr or "", encoding="utf-8")
        audit_path.write_text(json.dumps(audit, indent=2), encoding="utf-8")
        if isinstance(exc, subprocess.CalledProcessError):
            raise RuntimeError(f"CellPhoneDB failed; see {directory}: {exc.stderr}") from exc
        raise


class _BatchResults(dict):
    """Dictionary-compatible results with explicit failed/not-run diagnostics."""

    def __init__(self):
        super().__init__()
        self.statuses = {}


def _safe_ids(ids, count, root):
    if not isinstance(root, (str, os.PathLike)) or not str(root).strip():
        raise ValueError("out_dir must be an explicit nonempty path")
    if not isinstance(ids, list) or len(ids) != count:
        raise ValueError("sample_ids must contain exactly one identifier per input")
    _identifiers(ids, "sample_ids", unique=True)
    parent = Path(root).expanduser().resolve()
    for name in ids:
        if (
            name in {".", ".."}
            or "/" in name
            or "\\" in name
            or Path(name).is_absolute()
            or not (parent / name).resolve().is_relative_to(parent)
        ):
            raise ValueError("sample_ids must be safe single path components inside out_dir")


def run_cellphonedb_batch(
    adatas, groupby, out_dir, iterations=1000, threads=4, sample_ids=None, **kwargs
):
    """Run independent inputs; retain None and result.statuses for every failure."""
    if not isinstance(adatas, (list, tuple)):
        raise ValueError("adatas must be an explicit list or tuple")
    sample_ids = [f"sample{i+1}" for i in range(len(adatas))] if sample_ids is None else sample_ids
    _safe_ids(sample_ids, len(adatas), out_dir)
    results = _BatchResults()
    for adata, sid in zip(adatas, sample_ids):
        try:
            results[sid] = run_cellphonedb(
                adata, groupby, Path(out_dir) / sid, iterations, threads, **kwargs
            )
            results.statuses[sid] = {"status": "ok", "reason": ""}
        except Exception as exc:
            results[sid] = None
            results.statuses[sid] = {"status": "failed", "reason": str(exc)}
            log.error("CellPhoneDB failed for %s: %s", sid, exc)
    return results


def run_cellphonedb_by_group(
    adata, groupby, split_by, out_dir, iterations=1000, threads=4, min_cells=100, **kwargs
):
    """Run observed groups without pooling; missing split labels use the None key.

    Small/missing-label groups retain None with a not_run diagnostic. All group
    paths are checked before execution. The input is never modified; successful
    group results are independent subsets.
    """
    _integer(min_cells, "min_cells")
    if (
        not isinstance(adata, anndata.AnnData)
        or not adata.obs.columns.is_unique
        or split_by not in adata.obs
    ):
        raise ValueError("split_by must identify a unique obs column")
    groups = list(pd.unique(adata.obs[split_by].dropna()))
    _safe_ids(groups, len(groups), out_dir)
    results = _BatchResults()
    if adata.obs[split_by].isna().any():
        results[None] = None
        results.statuses[None] = {"status": "not_run", "reason": "missing_split_label"}
    for group in groups:
        mask = adata.obs[split_by].eq(group).fillna(False).to_numpy(dtype=bool)
        if mask.sum() < min_cells:
            results[group] = None
            results.statuses[group] = {"status": "not_run", "reason": "too_few_cells"}
            log.warning("CellPhoneDB group %s not run: too few cells (%s)", group, mask.sum())
            continue
        try:
            results[group] = run_cellphonedb(
                adata[mask].copy(), groupby, Path(out_dir) / group, iterations, threads, **kwargs
            )
            results.statuses[group] = {"status": "ok", "reason": ""}
        except Exception as exc:
            results[group] = None
            results.statuses[group] = {"status": "failed", "reason": str(exc)}
            log.error("CellPhoneDB failed for group %s: %s", group, exc)
    return results


def _json_default(value):
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    raise TypeError(f"Unsupported JSON value: {type(value).__name__}")


def summarize_cellphonedb(adata, save_dir=None, top_n=30):
    """Return pair-level candidates with metadata and raw p-values; never write to cwd.

    All interaction/pair rows are retained. Top rows rank positive backend
    significant means. Candidates do not establish physical or causal signaling.
    Explicit exports use a new child directory to preserve previous outputs.
    """
    _integer(top_n, "top_n")
    root = adata.uns.get("sclucid", {})
    if not isinstance(root, Mapping) or not isinstance(root.get("cellphonedb"), Mapping):
        raise ValueError("No complete CellPhoneDB results are available")
    db = root["cellphonedb"]
    params = deepcopy(db.get("params", {}))
    tables, pairs = _validate_results(db.get("results"), params.get("cell_types"))
    means = tables["means"]
    metadata = means[[column for column in means if column not in pairs]].copy()
    for key in ("pvalues", "significant_means"):
        extra = [col for col in tables[key] if col not in pairs and col not in metadata]
        if extra:
            metadata = metadata.merge(
                tables[key][["id_cp_interaction", *extra]],
                on="id_cp_interaction",
                validate="one_to_one",
            )
    candidates = means[["id_cp_interaction", *pairs]].melt(
        id_vars="id_cp_interaction", var_name="cell_pair", value_name="mean_expression"
    )
    candidates = candidates.merge(metadata, on="id_cp_interaction", validate="many_to_one")
    for key, value in (("pvalues", "pvalue"), ("significant_means", "significant_mean")):
        long = tables[key][["id_cp_interaction", *pairs]].melt(
            id_vars="id_cp_interaction", var_name="cell_pair", value_name=value
        )
        candidates = candidates.merge(
            long, on=["id_cp_interaction", "cell_pair"], validate="one_to_one"
        )
    candidates["cell_type_a"] = candidates.cell_pair.map(lambda pair: pair.split("|")[0])
    candidates["cell_type_b"] = candidates.cell_pair.map(lambda pair: pair.split("|")[1])
    candidates["backend_selected"] = candidates.significant_mean.fillna(0).gt(0)
    top = (
        candidates.loc[candidates.backend_selected]
        .sort_values(["significant_mean", "pvalue"], ascending=[False, True], kind="stable")
        .head(top_n)
        .copy()
    )
    result = {
        "candidates": candidates,
        "top_interactions": top,
        "params": params,
        "counts": {
            "interaction_rows": len(means),
            "cell_type_pairs": len(pairs),
            "positive_backend_selected_pairs": int(candidates.backend_selected.sum()),
        },
    }
    if save_dir is not None:
        if not isinstance(save_dir, (str, os.PathLike)) or not str(save_dir).strip():
            raise ValueError("save_dir must be an explicit nonempty directory")
        destination = Path(save_dir).expanduser().resolve()
        destination.mkdir(parents=True, exist_ok=True)
        directory = Path(tempfile.mkdtemp(prefix="cpdb-summary-", dir=destination))
        for name, table in {**tables, "candidates": candidates, "top_interactions": top}.items():
            table.to_csv(directory / f"{name}.csv", index=False)
        (directory / "parameters.json").write_text(
            json.dumps(params, indent=2, default=_json_default), encoding="utf-8"
        )
        result["export_dir"] = str(directory)
    return result
