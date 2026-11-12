#!/usr/bin/env python3
"""Prepare independent Kotliarov baseline counts and ADT-only phenotype proxies.

No RNA annotation prediction or author cell-type label enters sampling or gates.
The input is the authors' pre-normalization Seurat 2.3.4 object. Its RNA raw.data
contains additional droplets, so every modality is indexed by metadata cell ID.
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
from scipy import sparse
from scipy.io import mmread
from sklearn.mixture import GaussianMixture

EXPECTED_MD5 = "98230b5545d7590e4fbd0e7f71a53f10"
EXPECTED_BYTES = 499125113
PROTEINS = ["CD3_PROT", "CD4_PROT", "CD8_PROT", "CD19_PROT", "CD14_PROT", "CD56_PROT",
    "CD45RA_PROT", "CD45RO_PROT", "CD197_PROT"]
SOURCE_URL = "https://ndownloader.figshare.com/files/20706642"
PAPER_URL = "https://www.nature.com/articles/s41591-020-0769-8"
RECORD_URL = "https://api.figshare.com/v2/articles/11349761"

# Attribute access preserves the original Seurat 2 slots without upgrading an
# object whose raw.data includes more droplets than its metadata and ADT slots.
R_EXPORT = r'''
suppressPackageStartupMessages(library(Matrix))
suppressPackageStartupMessages(library(jsonlite))
suppressPackageStartupMessages(library(digest))
args <- commandArgs(trailingOnly=TRUE)
x <- readRDS(args[1]); out <- args[2]; nmax <- as.integer(args[3])
meta <- attr(x, "meta.data")
rna <- attr(x, "raw.data")
adt <- attr(attr(x, "assay")[["CITE"]], "raw.data")
stopifnot(is.data.frame(meta), inherits(rna,"sparseMatrix"), inherits(adt,"sparseMatrix"))
stopifnot(!anyDuplicated(rownames(meta)), !anyDuplicated(colnames(rna)), !anyDuplicated(colnames(adt)))
stopifnot(!anyDuplicated(rownames(rna)), !anyDuplicated(rownames(adt)))
stopifnot(all(rownames(meta) %in% colnames(rna)), all(rownames(meta) %in% colnames(adt)))
required <- c("sampleid", "timepoint", "batch", "tenx_lane", "sample", "hto_classification_global", "DMX_GLOBAL_BEST", "dmx_hto_match")
stopifnot(all(required %in% colnames(meta)))
stopifnot(!anyNA(meta[,required]), all(meta$timepoint=="d0"))
stopifnot(all(meta$hto_classification_global=="Singlet"), all(meta$DMX_GLOBAL_BEST=="SNG"), all(meta$dmx_hto_match==1))
stopifnot(all(nzchar(as.character(meta$sampleid))))
selected <- unlist(lapply(sort(unique(as.character(meta$sampleid))), function(donor) {
 ids <- rownames(meta)[as.character(meta$sampleid)==donor]
 hashes <- vapply(ids, function(id) digest(paste("42",donor,id,sep="|"),algo="sha256",serialize=FALSE), character(1))
 ids[order(hashes, ids)][seq_len(min(nmax,length(ids)))]
}), use.names=FALSE)
m <- meta[selected,,drop=FALSE]
m <- data.frame(source_cell_id=selected,m,check.names=FALSE)
write.table(m,file.path(out,"source_metadata.tsv"),sep="\t",quote=FALSE,row.names=FALSE,na="")
r <- rna[,selected,drop=FALSE]; p <- adt[,selected,drop=FALSE]
stopifnot(identical(colnames(r),colnames(p)), identical(colnames(r),selected))
stopifnot(all(is.finite(r@x)),all(r@x>=0),all(r@x==round(r@x)))
stopifnot(all(is.finite(p@x)),all(p@x>=0),all(p@x==round(p@x)))
writeMM(r,file.path(out,"rna.mtx"));writeMM(p,file.path(out,"adt.mtx"))
writeLines(rownames(r),file.path(out,"genes.txt"));writeLines(rownames(p),file.path(out,"proteins.txt"))
summary <- list(source_rna_shape=dim(rna),source_adt_shape=dim(adt),source_metadata_shape=dim(meta),
 metadata_columns=colnames(meta),source_donor_counts=as.list(table(as.character(meta$sampleid))),
 source_timepoints=unique(as.character(meta$timepoint)),source_batches=unique(as.character(meta$batch)),
 source_protein_names=rownames(adt),selected_rna_sum=sum(r),selected_adt_sum=sum(p),
 author_identity_available=FALSE,source_ident_levels=levels(attr(x,"ident")),
 r_version=R.version.string)
write_json(summary,file.path(out,"source_structure.json"),pretty=TRUE,auto_unbox=TRUE)
'''


def digest(path, algorithm="sha256"):
    result = hashlib.new(algorithm)
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            result.update(block)
    return result.hexdigest()


def protein_gates(counts, features, batches, cell_ids, donors):
    """Construct phenotype references from ADT alone, independently per assay batch.

    Thresholds are fixed before seeing annotation predictions. Fitting the GMMs
    to the external ADT data constructs a reference; this is not a held-out test
    of an ADT classifier, nor a calibrated cell-identity probability.
    """
    totals = np.asarray(counts.sum(axis=1)).ravel()
    if (totals <= 0).any():
        raise ValueError("Zero-total ADT profiles cannot be normalized")
    raw = counts[:, [features.get_loc(p) for p in PROTEINS]].toarray()
    values = np.log1p(raw / totals[:, None] * 10000)
    probabilities = {marker: np.full(len(cell_ids), np.nan) for marker in PROTEINS}
    diagnostics = {}
    for batch in sorted(set(batches)):
        mask = np.asarray(batches) == batch
        diagnostics[str(batch)] = {}
        for j, marker in enumerate(PROTEINS):
            train = values[mask, j, None]
            model = GaussianMixture(2, n_init=5, random_state=42).fit(train)
            hi = int(model.means_.argmax())
            means = model.means_.ravel()
            sd = np.sqrt(model.covariances_.ravel())
            separation = float(abs(means[1]-means[0]) / np.sqrt(np.mean(sd**2)))
            base = model.predict_proba(train)[:, hi] >= .5
            agreements = []
            for seed in range(10):
                rng = np.random.default_rng(42 + seed)
                boot = GaussianMixture(2, n_init=3, random_state=42 + seed).fit(train[rng.integers(0,len(train),len(train))])
                bhi = int(boot.means_.argmax())
                agreements.append(float(np.mean((boot.predict_proba(train)[:, bhi] >= .5) == base)))
            supported = bool(model.weights_.min() >= .05 and separation >= 1.5 and np.mean(agreements) >= .90)
            if supported:
                probabilities[marker][mask] = model.predict_proba(train)[:, hi]
            diagnostics[str(batch)][marker] = {"means": means.tolist(), "sd": sd.tolist(),
                "weights": model.weights_.tolist(), "positive_component": hi, "supported": supported,
                "separation_pooled_sd": separation, "bootstrap_assignment_agreement": agreements,
                "n_reference_fit_cells": int(mask.sum()),
                "unsupported_reasons": (["component_weight_below_0.05"] if model.weights_.min()<.05 else [])
                    + (["separation_below_1.5_sd"] if separation<1.5 else [])
                    + (["bootstrap_agreement_below_0.90"] if np.mean(agreements)<.90 else [])}
    positive = lambda p: probabilities[p] >= .9
    negative = lambda p: probabilities[p] <= .1
    t = positive("CD3_PROT") & negative("CD19_PROT") & negative("CD14_PROT")
    b = positive("CD19_PROT") & negative("CD3_PROT") & negative("CD14_PROT")
    mono = positive("CD14_PROT") & negative("CD3_PROT") & negative("CD19_PROT")
    nk = positive("CD56_PROT") & negative("CD3_PROT") & negative("CD19_PROT") & negative("CD14_PROT")
    cd4 = t & positive("CD4_PROT") & negative("CD8_PROT")
    cd8 = t & positive("CD8_PROT") & negative("CD4_PROT")
    naive = positive("CD45RA_PROT") & positive("CD197_PROT") & negative("CD45RO_PROT")
    memory = positive("CD45RO_PROT") & negative("CD45RA_PROT")
    reference = pd.DataFrame({"cell_id":cell_ids,"donor":donors,"reference_label":"",
        "reference_lineage":"","reference_family":"","reference_subtype":""})
    for mask, label in [(t,"T cells"),(b,"B cells"),(mono,"Monocytes"),(nk,"NK cells")]:
        reference.loc[mask,["reference_label","reference_lineage"]] = label
        if label != "T cells":
            reference.loc[mask,"reference_family"] = label
    for mask, label in [(cd4,"CD4+ T"),(cd8,"CD8+ T")]:
        reference.loc[mask,["reference_label","reference_family"]] = label
        for state, suffix in [(naive,"n"),(memory,"m")]:
            reference.loc[mask & state,["reference_label","reference_subtype"]] = label+suffix
    if np.any(t.astype(int)+b.astype(int)+mono.astype(int)+nk.astype(int)>1):
        raise ValueError("Conflicting lineage protein gates")
    posteriors = pd.DataFrame(probabilities,index=cell_ids)
    posteriors.index.name = "cell_id"
    return reference, posteriors, diagnostics


def prepare(source, out, *, per_donor=1000, rscript="Rscript", ontology=None):
    if per_donor < 1 or per_donor > 1000:
        raise ValueError("per_donor must be between 1 and 1000")
    if source.stat().st_size != EXPECTED_BYTES or digest(source,"md5") != EXPECTED_MD5:
        raise ValueError("Public source size/MD5 mismatch")
    if out.exists() and any(out.iterdir()):
        raise ValueError("Output must be empty; do not overwrite a frozen preparation")
    out.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="kotliarov-export-") as tmp:
        staging = Path(tmp)
        helper = staging / "extract.R"
        helper.write_text(R_EXPORT)
        subprocess.run([rscript,str(helper),str(source.resolve()),str(staging),str(per_donor)],check=True)
        metadata = pd.read_csv(staging/"source_metadata.tsv",sep="\t",dtype=str,keep_default_na=False)
        counts = sparse.csr_matrix(mmread(staging/"rna.mtx").T)
        proteins = sparse.csr_matrix(mmread(staging/"adt.mtx").T)
        genes = pd.Index((staging/"genes.txt").read_text().splitlines(),dtype=object)
        features = pd.Index((staging/"proteins.txt").read_text().splitlines(),dtype=object)
        structure = json.loads((staging/"source_structure.json").read_text())
    for matrix in [counts,proteins]:
        if not np.isfinite(matrix.data).all() or (matrix.data<0).any() or not np.equal(matrix.data,np.floor(matrix.data)).all():
            raise ValueError("Expected finite nonnegative integer raw counts")
    if not genes.is_unique or not features.is_unique or not metadata.source_cell_id.is_unique:
        raise ValueError("Duplicate source identifiers")
    if not (genes.str.len()>0).all() or not (features.str.len()>0).all():
        raise ValueError("Empty feature identifiers")
    if counts.shape != (len(metadata),len(genes)) or proteins.shape != (len(metadata),len(features)):
        raise ValueError("Exported modality dimensions do not agree")
    if not np.isclose(counts.sum(),structure["selected_rna_sum"]) or not np.isclose(proteins.sum(),structure["selected_adt_sum"]):
        raise ValueError("R/Python count sums changed")
    # Independently verify hash ordering exported by R, without looking at labels.
    for donor, group in metadata.groupby("sampleid",sort=False):
        ids = group.source_cell_id.tolist()
        if ids != sorted(ids,key=lambda c: (hashlib.sha256(f"42|{donor}|{c}".encode()).hexdigest(),c)):
            raise ValueError("R/Python sampling hash disagreement")
    cell_ids = [f"kotliarov_{i:05d}" for i in range(len(metadata))]
    clean = ad.AnnData(counts,obs=pd.DataFrame(index=cell_ids),var=pd.DataFrame(index=genes))
    clean.uns["counts_provenance"] = "Kotliarov 2020 pre-normalization Seurat2 raw.data; baseline deterministic hash sample; no reference labels in annotation input"
    clean.write_h5ad(out/"counts.h5ad",compression="gzip")
    metadata.insert(0,"cell_id",cell_ids)
    metadata.to_csv(out/"source_metadata.tsv",sep="\t",index=False)
    truth = pd.DataFrame({"cell_id":cell_ids,"donor":metadata.sampleid.values,"time":"d0",
        "sample_id":metadata["sample"].values,"split":"test","reference_label":"",
        "reference_lineage":"","reference_family":"","reference_subtype":""})
    reference,posteriors,diagnostics = protein_gates(proteins,features,metadata.batch.values,cell_ids,metadata.sampleid.values)
    if ontology is not None:
        definitions = json.loads(ontology.read_text())
        for column, level in [("reference_lineage","lineage"),("reference_family","family"),("reference_subtype","subtype")]:
            allowed = {entry.get(level,"") for entry in definitions.values()} | {""}
            if set(reference[column])-allowed:
                raise ValueError("Protein proxy label is absent from frozen ontology")
    for column in ["reference_label","reference_lineage","reference_family","reference_subtype"]:
        truth[column] = reference[column].values
    truth["reference_source"] = "independent_protein_phenotype_proxy"
    truth.to_csv(out/"truth.tsv",sep="\t",index=False)
    reference.to_csv(out/"protein_truth.tsv",sep="\t",index=False)
    posteriors.to_csv(out/"protein_posteriors.tsv",sep="\t")
    protein_object = ad.AnnData(proteins,obs=pd.DataFrame(index=cell_ids),var=pd.DataFrame(index=features))
    protein_object.write_h5ad(out/"protein_counts.h5ad",compression="gzip")
    (out/"protein_gate_diagnostics.json").write_text(json.dumps(diagnostics,indent=2)+"\n")
    coverage = reference.assign(n=1,lineage_gate=reference.reference_lineage.ne(""),t_gate=reference.reference_lineage.eq("T cells"),
        subtype_gate=reference.reference_subtype.ne(""),b_gate=reference.reference_lineage.eq("B cells"),
        mono_gate=reference.reference_lineage.eq("Monocytes"),nk_gate=reference.reference_lineage.eq("NK cells"),family_gate=reference.reference_family.ne(""),
        cd4_gate=reference.reference_family.eq("CD4+ T"),cd8_gate=reference.reference_family.eq("CD8+ T")).groupby("donor")[["n","lineage_gate","t_gate","family_gate","subtype_gate","b_gate","mono_gate","nk_gate","cd4_gate","cd8_gate"]].sum()
    coverage["t_gate_coverage"] = coverage.t_gate/coverage.n
    coverage["family_gate_coverage_all_cells"] = coverage.family_gate/coverage.n
    coverage.to_csv(out/"protein_gate_coverage.tsv",sep="\t")
    manifest = {"dataset":"Kotliarov 2020 baseline CITE-seq", "paper_url":PAPER_URL,"record_url":RECORD_URL,
        "source_url":SOURCE_URL,"source_file":str(source.resolve()),"source_md5":EXPECTED_MD5,
        "source_sha256":digest(source),"frozen_protocol_sha256":digest(source.parent/"protocol.json"),"license":"CC-BY-4.0 (Figshare article 11349761)",
        "source_structure":structure,"selected_shape":list(clean.shape),"selected_counts_sum":float(counts.sum()),
        "sampling":{"seed":42,"rule":"SHA256(42|donor|source_cell_id), ascending per donor","max_per_donor":per_donor,
            "baseline_only":True,"label_based_sampling":False},"preparation_source_sha256":digest(__file__),
        "ontology_sha256":digest(ontology) if ontology else None,
        "reference_kind":"independent_ADT_only_high_confidence_phenotype_proxy",
        "author_identity_reference":"NOT_AVAILABLE_IN_INPUT; truth.tsv uses protein phenotype proxies only",
        "protein_reference_construction":{"fit_scope":"external ADT only, separately within each batch; no RNA/prediction inputs",
            "normalization":"log1p(raw marker counts / total all 87 ADT counts * 10000)","markers":PROTEINS,
            "posterior_positive":0.9,"posterior_negative":0.1,"min_component_weight":0.05,"min_separation_sd":1.5,
            "bootstrap_replicates":10,"min_mean_bootstrap_agreement":0.9,
            "labels":"T=CD3+CD19-CD14-; B=CD19+CD3-CD14-; Mono=CD14+CD3-CD19-; NK=CD56+CD3-CD19-CD14-; T families require exclusive CD4/CD8; naive=CD45RA+CCR7+CD45RO-; memory=CD45RO+CD45RA-",
            "score_is_calibrated_probability":False,"subtypes":"Only exclusive CD4/CD8 T families with supported naive/memory gates; RA+CCR7- is never inferred naive"},
        "manual_review":"NOT_RUN","annotation_predictions_run":False}
    manifest["output_sha256"] = {p.name:digest(p) for p in sorted(out.iterdir()) if p.is_file()}
    (out/"preparation_manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")
    print(coverage.to_string())
    print(json.dumps({"shape":list(clean.shape),"supported_gates":{b:{m:v["supported"] for m,v in ds.items()} for b,ds in diagnostics.items()}},indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source",type=Path,required=True)
    parser.add_argument("--output-dir",type=Path,required=True)
    parser.add_argument("--per-donor",type=int,default=1000)
    parser.add_argument("--rscript",default="Rscript")
    parser.add_argument("--ontology",type=Path,default=Path("validation/fixtures/hao_annotation/ontology.json"))
    args = parser.parse_args()
    prepare(args.source,args.output_dir,per_donor=args.per_donor,rscript=args.rscript,ontology=args.ontology)
