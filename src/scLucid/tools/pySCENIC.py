"""
Gene regulatory network analysis using SCENIC.

This module provides a workflow to run pySCENIC for inferring regulons
(transcription factors and their target genes) and to analyze the resulting
regulon activity scores.
"""

import csv
import datetime
import hashlib
import json
import logging
import os
import shutil
import subprocess
from pathlib import Path
from typing import Dict, List, Optional

import anndata
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

log = logging.getLogger(__name__)


def _file_record(path):
    hasher = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            hasher.update(block)
    return {"path": str(path), "sha256": hasher.hexdigest(), "bytes": Path(path).stat().st_size}


def _write_record(path, record):
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
    temporary.replace(path)


def _resource_file(value, role):
    path = Path(value).expanduser().resolve()
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing or empty {role}: {path}")
    return path


def _execution_options(n_cpu, random_state, ranking_databases):
    if type(n_cpu) is not int or n_cpu < 1:
        raise ValueError("n_cpu must be a positive integer")
    if type(random_state) is not int or not 0 <= random_state < 2**32:
        raise ValueError("random_state must be a nonnegative integer below 2**32")
    if not isinstance(ranking_databases, (list, tuple)) or not ranking_databases:
        raise ValueError(
            "Explicit ranking_databases are required; motif annotations are not ranking databases"
        )


def _read_auc(path, cell_ids):
    with path.open(newline="") as stream:
        header = next(csv.reader(stream), [])
    if (
        len(header) < 2
        or len(set(header[1:])) != len(header[1:])
        or any(not name.strip() for name in header[1:])
    ):
        raise ValueError("AUCell output needs unique nonempty regulon columns")
    # Reading an index_col can infer all-numeric cell IDs even with dtype=str.
    # Parse ordinary columns first so identifiers such as "001" survive.
    raw = pd.read_csv(path, dtype=str, keep_default_na=False)
    table = raw.iloc[:, 1:].copy()
    table.columns = header[1:]
    table.index = raw.iloc[:, 0].to_numpy(dtype=str)
    if not table.index.is_unique or set(table.index) != set(cell_ids):
        raise ValueError("AUCell output cell identifiers differ from the input cells")
    table = table.loc[list(cell_ids)].apply(pd.to_numeric, errors="raise")
    values = table.to_numpy(dtype=float)
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError("AUCell output must contain finite nonnegative activity values")
    return values, list(table.columns)


def _read_motifs(path):
    # pySCENIC writes a two-row column header and TF/MotifID index. Keep textual
    # target/context expressions as evidence strings; never eval file contents.
    with path.open(newline="") as stream:
        reader = csv.reader(stream)
        headers = [next(reader, []) for _ in range(3)]
    columns = list(zip(headers[0][2:], headers[1][2:]))
    if (
        headers[2][:2] != ["TF", "MotifID"]
        or len(headers[0]) != len(headers[1])
        or len(set(columns)) != len(columns)
        or not {("Enrichment", "NES"), ("Enrichment", "TargetGenes")}.issubset(columns)
    ):
        raise ValueError("cisTarget output lacks the expected TF/MotifID motif evidence")
    table = pd.read_csv(
        path,
        skiprows=3,
        header=None,
        names=["TF", "MotifID", *[".".join(parts) for parts in columns]],
        dtype=str,
        keep_default_na=False,
    )
    if table.empty:
        raise ValueError("cisTarget output has no motif evidence rows")
    return table


def run_scenic(
    adata: anndata.AnnData,
    species: str,
    out_dir: str,
    scenic_db_dir: str,
    n_cpu: int = 8,
    *,
    ranking_databases: Optional[List[str]] = None,
    tf_names_file: Optional[str] = None,
    motif_annotations: Optional[str] = None,
    executable: str = "pyscenic",
    layer: Optional[str] = None,
    random_state: int = 0,
) -> anndata.AnnData:
    """Run GRN -> cisTarget -> AUCell with explicit, distinct resource roles.

    ``ranking_databases`` must explicitly name at least one cisTarget Feather
    (or legacy .db) ranking database; a motif annotation .tbl is not a ranking
    database. Species-specific TF-list and motif-annotation filenames retain
    their historical defaults under ``scenic_db_dir`` and can be overridden.
    Resource/genome/species compatibility is the caller's responsibility.

    The subprocess contract follows pySCENIC 0.12.1's CLI. It passes argv without
    a shell, supplies expression to the adjacency-based ctx step, writes Loom
    with Gene/CellID attributes, and aligns AUCell CSV rows to the original cells.
    ``layer=None`` uses X; otherwise the named layer is used. Input expression
    must be finite and nonnegative, but need not be raw counts.

    Use a new or empty output directory. Stage logs, exact commands, resource
    hashes and execution status are retained in ``scenic_run.json`` on failure.
    AnnData results are attached only after all outputs pass checks. The returned
    activity/network candidates do not establish causal regulation or scientific
    validation. Optional pySCENIC and Loom dependencies must already be installed.
    """
    if species not in {"hgnc", "mgi"}:
        raise ValueError("Species must be 'hgnc' (human) or 'mgi' (mouse)")
    _execution_options(n_cpu, random_state, ranking_databases)
    database_root = Path(scenic_db_dir).expanduser().resolve()
    tf_path = _resource_file(
        tf_names_file if tf_names_file is not None else database_root / f"allTFs_{species}.txt",
        "TF names",
    )
    annotations = _resource_file(
        (
            motif_annotations
            if motif_annotations is not None
            else database_root / f"motifs-v10nr_clust-nr.{species}-m0.001-o0.0.tbl"
        ),
        "motif annotations",
    )
    rankings = [_resource_file(path, "ranking database") for path in ranking_databases]
    if any(path.suffix.lower() not in {".feather", ".db"} for path in rankings):
        raise ValueError(
            "Ranking databases must be Feather or legacy .db files, not TF/annotation tables"
        )
    resources = [tf_path, annotations, *rankings]
    if len(set(resources)) != len(resources):
        raise ValueError("TF names, motif annotations and ranking databases must be distinct files")
    with annotations.open(newline="") as stream:
        annotation_columns = set(next(csv.reader(stream, delimiter="\t"), []))
    required_annotations = {
        "#motif_id",
        "gene_name",
        "motif_similarity_qvalue",
        "orthologous_identity",
        "description",
    }
    if not required_annotations.issubset(annotation_columns):
        raise ValueError("Motif annotations must contain motif2TF columns, not a TF-name list")
    tf_names = [line.strip() for line in tf_path.read_text().splitlines() if line.strip()]
    if not tf_names or any("\t" in name or "," in name for name in tf_names):
        raise ValueError("TF names must contain one gene identifier per line")
    resolved_executable = shutil.which(str(executable))
    if resolved_executable is None:
        raise FileNotFoundError(f"pySCENIC executable is unavailable: {executable}")
    if adata.isbacked or not adata.n_obs or not adata.n_vars:
        raise ValueError("SCENIC requires a nonempty in-memory AnnData")
    if not adata.obs_names.is_unique or not adata.var_names.is_unique:
        raise ValueError("SCENIC requires unique cell and gene identifiers")
    if "sclucid" in adata.uns and not isinstance(adata.uns["sclucid"], dict):
        raise ValueError("adata.uns['sclucid'] must be a result namespace dictionary")
    if any(not str(value).strip() for value in [*adata.obs_names, *adata.var_names]):
        raise ValueError("SCENIC requires nonempty cell and gene identifiers")
    if not set(tf_names).intersection(adata.var_names):
        raise ValueError("No supplied transcription factors are measured in this input")
    if layer is not None and (not isinstance(layer, str) or layer not in adata.layers):
        raise ValueError("The declared expression layer is missing")
    matrix = adata.X if layer is None else adata.layers[layer]
    values = matrix.data if sparse.issparse(matrix) else np.asarray(matrix)
    if (
        not np.issubdtype(values.dtype, np.number)
        or not np.isrealobj(values)
        or not np.isfinite(values).all()
        or (values < 0).any()
    ):
        raise ValueError("SCENIC expression must be finite nonnegative numeric values")
    root = Path(out_dir).expanduser().resolve()
    if root.exists() and (not root.is_dir() or any(root.iterdir())):
        raise FileExistsError(
            "SCENIC requires a new or empty output directory; existing evidence is preserved"
        )
    # Resolve optional dependency before creating output state.
    import loompy

    root.mkdir(parents=True, exist_ok=True)
    expression = root / "expression.loom"
    adj_file, regulons_file, auc_file = (
        root / "adj.tsv",
        root / "regulons.csv",
        root / "auc_matrix.csv",
    )
    params = {
        "species": species,
        "scenic_db_dir": str(database_root),
        "n_cpu": n_cpu,
        "out_dir": str(root),
        "run_time": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "expression_source": "X" if layer is None else f"layers/{layer}",
        "random_state": random_state,
        "executable": resolved_executable,
        "ranking_databases": list(map(str, rankings)),
        "tf_names_file": str(tf_path),
        "motif_annotations": str(annotations),
        "cli_contract": "pySCENIC-0.12.1",
    }
    record = {
        "status": "RUNNING",
        "scientific_validation": "NOT_EVALUATED",
        "params": params,
        "resources": [_file_record(path) for path in resources],
        "stages": [],
    }
    manifest_path = root / "scenic_run.json"
    _write_record(manifest_path, record)
    try:
        loompy.create(
            str(expression),
            matrix.T,
            row_attrs={"Gene": np.asarray(adata.var_names, dtype=str)},
            col_attrs={"CellID": np.asarray(adata.obs_names, dtype=str)},
        )
        record["expression"] = _file_record(expression)
        worker_args = ["--num_workers", str(n_cpu)]
        stages = [
            (
                "grn",
                [
                    resolved_executable,
                    "grn",
                    str(expression),
                    str(tf_path),
                    "-o",
                    str(adj_file),
                    *worker_args,
                    "--seed",
                    str(random_state),
                ],
                adj_file,
            ),
            (
                "ctx",
                [
                    resolved_executable,
                    "ctx",
                    str(adj_file),
                    *map(str, rankings),
                    "--annotations_fname",
                    str(annotations),
                    "--expression_mtx_fname",
                    str(expression),
                    "-o",
                    str(regulons_file),
                    *worker_args,
                ],
                regulons_file,
            ),
            (
                "aucell",
                [
                    resolved_executable,
                    "aucell",
                    str(expression),
                    str(regulons_file),
                    "-o",
                    str(auc_file),
                    *worker_args,
                    "--seed",
                    str(random_state),
                ],
                auc_file,
            ),
        ]
        for stage, argv, output in stages:
            step = {
                "stage": stage,
                "status": "RUNNING",
                "argv": argv,
                "stdout": f"{stage}.stdout.log",
                "stderr": f"{stage}.stderr.log",
            }
            record["stages"].append(step)
            _write_record(manifest_path, record)
            with (
                (root / step["stdout"]).open("w") as stdout,
                (root / step["stderr"]).open("w") as stderr,
            ):
                try:
                    subprocess.run(argv, shell=False, check=True, stdout=stdout, stderr=stderr)
                except subprocess.CalledProcessError as exc:
                    step["returncode"] = exc.returncode
                    raise RuntimeError(
                        f"pySCENIC {stage} failed; inspect {root / step['stderr']}"
                    ) from exc
            if not output.is_file() or output.stat().st_size == 0:
                raise RuntimeError(f"pySCENIC {stage} did not produce a nonempty output: {output}")
            step.update(status="COMPLETED", output=_file_record(output))
            _write_record(manifest_path, record)
        auc_matrix, regulon_names = _read_auc(auc_file, adata.obs_names)
        regulons = _read_motifs(regulons_file)
        if record["expression"] != _file_record(expression) or record["resources"] != [
            _file_record(path) for path in resources
        ]:
            raise RuntimeError(
                "SCENIC expression input or declared resources changed during execution"
            )
        record["status"] = "COMPLETED"
        _write_record(manifest_path, record)
    except Exception as exc:
        record["status"] = "FAILED"
        record["error"] = {"type": type(exc).__name__, "message": str(exc)}
        if record["stages"] and record["stages"][-1]["status"] == "RUNNING":
            record["stages"][-1]["status"] = "FAILED"
        _write_record(manifest_path, record)
        raise
    # The legacy convenience keys remain available, but only complete, checked
    # outputs are attached. Keep activating/repressing suffixes distinct.
    adata.obsm["SCENIC_AUC"] = auc_matrix
    adata.uns["SCENIC_regulons"] = regulons
    adata.uns["SCENIC_regulon_names"] = regulon_names
    adata.uns.setdefault("sclucid", {})["scenic"] = {
        "params": params,
        "regulons": regulons,
        "regulon_names": regulon_names,
        "auc_matrix": auc_matrix,
        "execution_status": "COMPLETED",
        "scientific_validation": "NOT_EVALUATED",
        "manifest": str(manifest_path),
    }
    log.info("pySCENIC workflow complete.")
    return adata


def run_scenic_batch(
    adatas: List[anndata.AnnData],
    species: str,
    out_dir: str,
    scenic_db_dir: str,
    n_cpu: int = 8,
    sample_ids: Optional[List[str]] = None,
    *,
    ranking_databases: Optional[List[str]] = None,
    tf_names_file: Optional[str] = None,
    motif_annotations: Optional[str] = None,
    executable: str = "pyscenic",
    layer: Optional[str] = None,
    random_state: int = 0,
) -> Dict[str, Optional[anndata.AnnData]]:
    """
    Batch run SCENIC for a list of AnnData objects.
    Returns dict[sample_id] = AnnData with SCENIC results or None if failed.
    """
    results = {}
    _execution_options(n_cpu, random_state, ranking_databases)
    if sample_ids is None:
        sample_ids = [f"sample{i+1}" for i in range(len(adatas))]
    if (
        len(sample_ids) != len(adatas)
        or len(set(sample_ids)) != len(sample_ids)
        or any(
            not isinstance(sid, str)
            or not sid.strip()
            or sid in {".", ".."}
            or "/" in sid
            or "\\" in sid
            for sid in sample_ids
        )
    ):
        raise ValueError("sample_ids must be unique safe directory names, one per input")
    for adata, sid in zip(adatas, sample_ids):
        sample_dir = os.path.join(out_dir, sid)
        try:
            results[sid] = run_scenic(
                adata,
                species=species,
                out_dir=sample_dir,
                scenic_db_dir=scenic_db_dir,
                n_cpu=n_cpu,
                ranking_databases=ranking_databases,
                tf_names_file=tf_names_file,
                motif_annotations=motif_annotations,
                executable=executable,
                layer=layer,
                random_state=random_state,
            )
            log.info(f"SCENIC completed for {sid}")
        except Exception as e:
            log.error(f"SCENIC failed for {sid}: {e}")
            results[sid] = None
    return results


def run_scenic_by_group(
    adata: anndata.AnnData,
    groupby: str,
    species: str,
    out_dir: str,
    scenic_db_dir: str,
    n_cpu: int = 8,
    min_cells: int = 100,
    *,
    ranking_databases: Optional[List[str]] = None,
    tf_names_file: Optional[str] = None,
    motif_annotations: Optional[str] = None,
    executable: str = "pyscenic",
    layer: Optional[str] = None,
    random_state: int = 0,
) -> Dict[str, Optional[anndata.AnnData]]:
    """
    Run SCENIC for each group (e.g., cluster/celltype) in AnnData.
    Returns dict[group] = AnnData with SCENIC results.
    """
    results = {}
    _execution_options(n_cpu, random_state, ranking_databases)
    groups = adata.obs[groupby].unique()
    if type(min_cells) is not int or min_cells < 1:
        raise ValueError("min_cells must be a positive integer")
    if adata.obs[groupby].isna().any() or any(
        not str(group).strip()
        or str(group) in {".", ".."}
        or "/" in str(group)
        or "\\" in str(group)
        for group in groups
    ):
        raise ValueError("Group labels must be nonempty safe directory names")
    if len(set(map(str, groups))) != len(groups):
        raise ValueError("Group labels must remain distinct as directory names")
    for group in groups:
        adata_sub = adata[adata.obs[groupby] == group].copy()
        if adata_sub.n_obs < min_cells:
            log.warning(f"Group {group} skipped (too few cells: {adata_sub.n_obs})")
            continue
        group_dir = os.path.join(out_dir, f"{group}")
        try:
            results[group] = run_scenic(
                adata_sub,
                species,
                group_dir,
                scenic_db_dir,
                n_cpu=n_cpu,
                ranking_databases=ranking_databases,
                tf_names_file=tf_names_file,
                motif_annotations=motif_annotations,
                executable=executable,
                layer=layer,
                random_state=random_state,
            )
            log.info(f"SCENIC completed for group {group}")
        except Exception as e:
            log.error(f"SCENIC failed for group {group}: {e}")
            results[group] = None
    return results


def analyze_scenic_results(
    adata: anndata.AnnData,
    groupby: str,
    n_top_regulons: int = 12,
    save_dir: Optional[str] = None,
):
    """
    Analyze and visualize SCENIC results. UMAP, clusters, top regulons.
    """
    if "SCENIC_AUC" not in adata.obsm:
        raise ValueError("SCENIC results not found. Please run `run_scenic` first.")

    log.info("Analyzing SCENIC results and generating visualizations")
    if save_dir:
        os.makedirs(save_dir, exist_ok=True)

    # --- 1. SCENIC-based UMAP and Clustering ---
    log.info("Computing SCENIC-based UMAP and Leiden clustering")
    sc.pp.neighbors(adata, use_rep="SCENIC_AUC", key_added="scenic_neighbors")
    sc.tl.umap(adata, neighbors_key="scenic_neighbors")
    sc.tl.leiden(adata, neighbors_key="scenic_neighbors", key_added="scenic_leiden")

    # --- 2. UMAP Visualization ---
    fig, axes = plt.subplots(1, 2, figsize=(16, 7))
    sc.pl.umap(adata, color=groupby, ax=axes[0], show=False, title=f"UMAP by {groupby}")
    sc.pl.umap(
        adata,
        color="scenic_leiden",
        ax=axes[1],
        show=False,
        title="UMAP by SCENIC clusters",
        legend_loc="on data",
    )

    if save_dir:
        plt.savefig(os.path.join(save_dir, "scenic_umap_clusters.png"))
        plt.close()
    else:
        plt.show()

    # --- 3. Plot Top Variable Regulons ---
    log.info(f"Plotting activity of top {n_top_regulons} variable regulons")
    regulon_names = adata.uns.get("SCENIC_regulon_names", [])
    auc_matrix = adata.obsm["SCENIC_AUC"]
    regulon_vars = np.var(auc_matrix, axis=0)
    top_regulon_idx = np.argsort(regulon_vars)[-n_top_regulons:]
    top_regulons = [regulon_names[i] for i in top_regulon_idx]

    save_path = os.path.join(save_dir, "top_regulons_activity.png") if save_dir else None
    sc.pl.umap(
        adata,
        color=top_regulons,
        title=top_regulons,
        save=save_path,
        show=not save_dir,
        cmap="viridis",
        ncols=4,
    )


def export_scenic_report(
    adata: anndata.AnnData,
    out_dir: str,
    top_n: int = 10,
    groupby: Optional[str] = None,
):
    """
    Auto-generate SCENIC analysis report: parameter summary, main figures, top regulons.
    """
    os.makedirs(out_dir, exist_ok=True)
    params = adata.uns.get("sclucid", {}).get("scenic", {}).get("params", {})
    with open(os.path.join(out_dir, "scenic_params.txt"), "w") as f:
        for k, v in params.items():
            f.write(f"{k}: {v}\n")
    regulons = adata.uns.get("sclucid", {}).get("scenic", {}).get("regulon_names", [])
    pd.Series(regulons[:top_n]).to_csv(os.path.join(out_dir, "top_regulons.csv"))
    # Optionally, export main figures if available
    # ... call analyze_scenic_results() with save_dir=out_dir ...
    log.info(f"SCENIC report exported to: {out_dir}")


# 可选：AI辅助调控因子功能注释（需有AI接口/LLM支持）
def ai_annotate_regulons(regulon_names, ai_model):
    """
    Use AI (e.g., GPT API) to annotate regulons.
    """
    comments = []
    for reg in regulon_names:
        prompt = (
            f"What is the main biological function of the transcription factor '{reg}' in mammals?"
        )
        result = ai_model.ask(prompt)
        comments.append({"regulon": reg, "annotation": result})
    return pd.DataFrame(comments)
