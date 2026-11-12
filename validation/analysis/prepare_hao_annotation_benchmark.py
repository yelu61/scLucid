#!/usr/bin/env python3
"""Prepare a fixed baseline, donor-held-out Hao CITE-seq validation subset.

Author labels are multimodal silver references. Protein-only CD4/CD8 gates are
development-calibrated phenotype proxies, not manually certified truth.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.mixture import GaussianMixture

EXPECTED = {"rna": "a662a8d96be9aaa584aee1c33c37b8d2", "adt": "907f91cbf68cc5d1f8e3657b66d0c1b0"}
PROTEINS = ["CD3-1", "CD3-2", "CD4-1", "CD4-2", "CD8", "CD8a"]


def digest(path, algorithm="sha256"):
    h = hashlib.new(algorithm)
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def gate_proteins(counts, features, development, cell_ids, donors):
    """Fit only development proteins; the function cannot see RNA or author labels."""
    totals = np.asarray(counts.sum(axis=1)).ravel()
    if (totals <= 0).any():
        raise ValueError("Zero-total ADT profiles cannot be normalized")
    values = counts[:, [features.get_loc(p) for p in PROTEINS]]
    values = values.toarray() if sparse.issparse(values) else np.asarray(values)
    values = np.log1p(values / totals[:, None] * 10000)
    probabilities, diagnostics = {}, {}
    for j, marker in enumerate(PROTEINS):
        train = values[development, j, None]
        model = GaussianMixture(2, n_init=5, random_state=42).fit(train)
        hi = int(model.means_.argmax())
        means = model.means_.ravel()
        sd = np.sqrt(model.covariances_.ravel())
        separation = float(abs(means[1] - means[0]) / np.sqrt(np.mean(sd ** 2)))
        base = model.predict_proba(train)[:, hi] >= .5
        agreements = []
        for seed in range(10):
            rng = np.random.default_rng(42 + seed)
            boot = GaussianMixture(2, n_init=3, random_state=42 + seed).fit(train[rng.integers(0, len(train), len(train))])
            bhi = int(boot.means_.argmax())
            agreements.append(float(np.mean((boot.predict_proba(train)[:, bhi] >= .5) == base)))
        supported = bool(model.weights_.min() >= .05 and separation >= 1.5 and np.mean(agreements) >= .90)
        probabilities[marker] = model.predict_proba(values[:, j, None])[:, hi] if supported else np.full(len(values), np.nan)
        diagnostics[marker] = {"means": means.tolist(), "sd": sd.tolist(), "weights": model.weights_.tolist(),
            "separation_pooled_sd": separation, "bootstrap_assignment_agreement": agreements,
            "supported": supported, "positive_component": hi}
    positive = lambda markers: np.logical_and.reduce([probabilities[p] >= .9 for p in markers])
    negative = lambda markers: np.logical_and.reduce([probabilities[p] <= .1 for p in markers])
    t = positive(["CD3-1", "CD3-2"])
    cd4 = t & positive(["CD4-1", "CD4-2"]) & negative(["CD8", "CD8a"])
    cd8 = t & positive(["CD8", "CD8a"]) & negative(["CD4-1", "CD4-2"])
    truth = pd.DataFrame({"cell_id": cell_ids, "donor": donors, "reference_label": "",
        "reference_lineage": "", "reference_family": "", "reference_subtype": ""})
    truth.loc[t, "reference_lineage"] = "T cells"
    for mask, name in [(cd4, "CD4+ T"), (cd8, "CD8+ T")]:
        truth.loc[mask, ["reference_label", "reference_family"]] = name
    posterior = pd.DataFrame(probabilities, index=cell_ids)
    posterior.index.name = "cell_id"
    return truth, posterior, diagnostics


def prepare(rna_path, adt_path, fixtures, out):
    for name, path in [("rna", rna_path), ("adt", adt_path)]:
        if digest(path, "md5") != EXPECTED[name]:
            raise ValueError(f"{name}: public-file checksum mismatch")
    if out.exists() and any(out.iterdir()):
        raise ValueError("Preparation output must be empty")
    out.mkdir(parents=True, exist_ok=True)
    design = json.loads((fixtures / "design.json").read_text())
    ontology = json.loads((fixtures / "ontology.json").read_text())
    mapping = json.loads((fixtures / "author_mapping.json").read_text())
    protein = ad.read_h5ad(adt_path)
    rna = ad.read_h5ad(rna_path, backed="r")
    if not rna.obs_names.is_unique or not protein.obs_names.is_unique or not rna.obs_names.equals(protein.obs_names):
        raise ValueError("RNA/ADT cell identities and order must match exactly")
    if not rna.var_names.is_unique or rna.var_names.isna().any():
        raise ValueError("Unique nonempty source gene symbols are required")
    for column in ["donor", "time", "celltype.l2"]:
        if not rna.obs[column].astype(str).equals(protein.obs[column].astype(str)):
            raise ValueError(f"RNA/ADT metadata mismatch: {column}")
    donors = design["development_donors"] + design["test_donors"]
    selected = []
    for donor in donors:
        candidates = protein.obs.index[(protein.obs.donor.astype(str) == donor) & (protein.obs.time.astype(str) == "0")]
        if len(candidates) < design["n_per_donor"]:
            raise ValueError(f"Insufficient baseline cells for {donor}")
        ranked = sorted(candidates, key=lambda cell: hashlib.sha256(f"42|{donor}|{cell}".encode()).hexdigest())
        selected.extend(ranked[:design["n_per_donor"]])
    obs = protein.obs.loc[selected].copy()
    positions = rna.obs_names.get_indexer(selected)
    # Read source rows in increasing order for backed HDF5, then restore selection.
    order = np.argsort(positions)
    work = rna[positions[order]].to_memory()[np.argsort(order)].copy()
    counts = sparse.csr_matrix(work.X)
    if not np.isfinite(counts.data).all() or (counts.data < 0).any() or not np.allclose(counts.data, counts.data.round(), atol=1e-6, rtol=0):
        raise ValueError("RNA X is not finite nonnegative integer counts")
    cell_ids = [f"hao_{i:05d}" for i in range(len(selected))]
    # Portable object-string index, avoiding newer pandas nullable-string HDF5 encoding.
    clean = ad.AnnData(counts, obs=pd.DataFrame(index=cell_ids), var=pd.DataFrame(index=pd.Index(work.var_names.to_numpy(dtype=str), dtype=object)))
    clean.uns["counts_provenance"] = "UniVI Zenodo 22883697 RNA X raw counts; baseline hash sampling; no labels in annotation input"
    clean.write_h5ad(out / "counts.h5ad", compression="gzip")
    if set(obs["celltype.l2"].astype(str)) - set(mapping):
        raise ValueError("Unmapped author label requires predeclared mapping")
    canonical = obs["celltype.l2"].astype(str).map(mapping)
    truth = pd.DataFrame({"cell_id": cell_ids, "donor": obs.donor.astype(str).values,
        "time": obs.time.astype(str).values, "sample_id": obs["orig.ident"].astype(str).values,
        "split": ["development" if d in design["development_donors"] else "test" for d in obs.donor.astype(str)],
        "reference_label": canonical.values, "original_author_l2": obs["celltype.l2"].astype(str).values})
    for level in ["lineage", "family", "subtype"]:
        truth[f"reference_{level}"] = [ontology.get(name, {}).get(level, "") for name in canonical]
    truth.to_csv(out / "truth.tsv", sep="\t", index=False)
    raw_metadata = obs.copy()
    raw_metadata.insert(0, "source_cell_id", selected)
    raw_metadata.insert(0, "cell_id", cell_ids)
    raw_metadata.to_csv(out / "source_metadata.tsv", sep="\t", index=False)
    dev = truth.split.eq("development").to_numpy()
    protein_truth, posterior, diagnostics = gate_proteins(protein[selected].X, protein.var_names, dev, cell_ids, truth.donor.values)
    protein_truth.to_csv(out / "protein_truth.tsv", sep="\t", index=False)
    posterior.to_csv(out / "protein_posteriors.tsv", sep="\t")
    (out / "protein_gate_diagnostics.json").write_text(json.dumps(diagnostics, indent=2) + "\n")
    coverage = protein_truth.assign(n=1, t_gate=protein_truth.reference_lineage.ne(""), family_gate=protein_truth.reference_family.ne("")).groupby("donor")[["n", "t_gate", "family_gate"]].sum()
    coverage["t_gate_coverage"] = coverage.t_gate / coverage.n
    coverage["family_gate_coverage_all_cells"] = coverage.family_gate / coverage.n
    coverage.to_csv(out / "protein_gate_coverage.tsv", sep="\t")
    manifest = {"dataset": "Hao 2021 via UniVI Zenodo 22883697", "source_url": "https://zenodo.org/records/22883697",
        "license": "CC-BY-4.0 (Zenodo record)", "source_md5": EXPECTED, "source_shapes": {"rna": list(rna.shape), "adt": list(protein.shape)},
        "selected_shape": list(clean.shape), "selected_counts_sum": float(counts.sum()), "design": design,
        "preparation_source_sha256": digest(__file__),
        "configuration_sha256": {p.name: digest(p) for p in sorted(fixtures.glob("*")) if p.is_file()},
        "source_label_counts": {col: int(protein.obs[col].nunique()) for col in ["celltype.l1", "celltype.l2", "celltype.l3"]},
        "reference_kind": "multimodal_author_silver_and_development_calibrated_protein_proxy", "manual_review": "NOT_RUN",
        "protein_subtype_reference": "NOT_ASSESSED: missing CCR7; RA-only naive calls would confound TEMRA"}
    (out / "preparation_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(coverage.to_string())
    print(json.dumps({"shape": list(clean.shape), "supported_protein_gates": {k:v["supported"] for k,v in diagnostics.items()}}, indent=2))
    rna.file.close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rna", type=Path, required=True)
    parser.add_argument("--adt", type=Path, required=True)
    parser.add_argument("--fixtures", type=Path, default=Path("validation/fixtures/hao_annotation"))
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    prepare(args.rna, args.adt, args.fixtures, args.output_dir)
