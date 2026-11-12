#!/usr/bin/env python3
"""Convert the official EH1532 RDS into counts and separate enrichment labels.

Requires R with SingleCellExperiment and Matrix, plus Python anndata/scipy.
The source file is downloaded separately; no package installation is performed.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import tempfile
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import io, sparse

SOURCE_URL = "https://mghp.osn.xsede.org/bir190004-bucket01/ExperimentHub/DuoClustering2018/data/sce_full/sce_full_Zhengmix8eq.rds"


def prepare(source: Path, output: Path, rscript: str) -> None:
    output.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as directory:
        temp = Path(directory)
        script = temp / "export.R"
        script.write_text('''suppressPackageStartupMessages(library(SingleCellExperiment))
suppressPackageStartupMessages(library(Matrix))
args = commandArgs(trailingOnly=TRUE)
x = readRDS(args[1])
writeMM(Matrix(assay(x, "counts"), sparse=TRUE), file.path(args[2], "counts.mtx"))
write.table(data.frame(source_cell_id=colnames(x), as.data.frame(colData(x))), file.path(args[2], "obs.tsv"), sep="\\t", row.names=FALSE, quote=FALSE)
write.table(data.frame(gene_id=rownames(x), symbol=rowData(x)$symbol), file.path(args[2], "var.tsv"), sep="\\t", row.names=FALSE, quote=FALSE)
''')
        subprocess.run([rscript, str(script), str(source.resolve()), str(temp)], check=True)
        counts = io.mmread(temp / "counts.mtx").T.tocsr()
        obs = pd.read_csv(temp / "obs.tsv", sep="\t", dtype={"source_cell_id": str, "phenoid": str})
        var = pd.read_csv(temp / "var.tsv", sep="\t", dtype=str)
    if counts.shape != (len(obs), len(var)) or obs.source_cell_id.duplicated().any():
        raise ValueError("Source dimensions/identifiers are inconsistent")
    if not np.isfinite(counts.data).all() or (counts.data < 0).any() or not np.allclose(counts.data, np.rint(counts.data)):
        raise ValueError("The selected assay is not nonnegative integer counts")
    if var.symbol.isna().any() or var.symbol.eq("").any():
        raise ValueError("Missing gene symbols need an explicit policy")
    # Sum counts for repeated gene symbols, preserving total molecules.
    codes, symbols = pd.factorize(var.symbol, sort=False)
    projection = sparse.csr_matrix((np.ones(len(var)), (np.arange(len(var)), codes)), shape=(len(var), len(symbols)))
    collapsed = (counts @ projection).astype(np.float32).tocsr()
    cell_ids = pd.Index([f"cell_{i:05d}" for i in range(len(obs))], name="cell_id")
    work = ad.AnnData(collapsed, obs=pd.DataFrame(index=cell_ids), var=pd.DataFrame(index=pd.Index(symbols, name="gene_symbol")))
    work.uns["counts_provenance"] = "EH1532 counts; duplicate symbols summed; no reference identity supplied to annotation"
    work.write_h5ad(output / "counts.h5ad", compression="gzip")
    truth = pd.DataFrame({"cell_id": cell_ids, "reference_label": obs.phenoid.values})
    truth.to_csv(output / "truth.tsv", sep="\t", index=False)
    obs.insert(0, "cell_id", cell_ids)
    obs.to_csv(output / "source_metadata.tsv", sep="\t", index=False)
    var.to_csv(output / "source_gene_ids.tsv", sep="\t", index=False)
    provenance = {
        "dataset": "Zhengmix8eq", "experimenthub_id": "EH1532", "source_url": SOURCE_URL,
        "source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
        "reference_kind": "enriched_library_identity_proxy", "single_cell_gold_standard": False,
        "donors": 1, "donor_id": "Donor A", "reference_column": "phenoid",
        "n_cells": work.n_obs, "source_n_genes": counts.shape[1], "n_symbols": work.n_vars,
        "duplicate_symbol_policy": "sum raw counts", "counts_sum": float(collapsed.sum()),
        "label_counts": truth.reference_label.value_counts().to_dict(),
        "manual_review": "NOT_RUN", "donor_generalization": "NOT_TESTABLE",
        "limitations": ["Enrichment impurities", "Class and library confounded", "Artificial mixture from one donor", "No per-cell independent phenotype", "Fine T enrichment categories overlap biologically"],
    }
    (output / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    print(json.dumps(provenance, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rds", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    prepare(args.rds, args.output_dir, args.rscript)
