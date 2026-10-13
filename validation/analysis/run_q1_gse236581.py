"""Apply the frozen GSE236581 Q1 design; execution evidence, not causal validation.

The composition family contains six contrasts. The single fixed T-lineage score
is a separate family. Existing output directories are never overwritten.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
from importlib.metadata import version
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.stats import t, ttest_rel

import scLucid as scl
from scLucid.analysis.proportion import composition_transform

POPULATIONS = ["B", "Epi", "ILC", "Mye", "Stromal", "T"]
SCORE = "cytolytic_2gene_log1p"
LIMITS = (
    "Development/application cohort, not independent validation. Author labels are reference "
    "annotations, not truth; Epi is not a malignant-cell call. Fractions describe captured cells, "
    "not absolute tissue abundance. Treatment, time, recovery and sampling are inseparable: "
    "all Pre samples are colonoscopy; 13 Post samples surgery and 2 colonoscopy. T-lineage "
    "score changes can reflect T-subtype mixture, RNA composition and capture; this adapted "
    "GZMA/PRF1 expression proxy is not the original bulk TPM CYT score or a killing assay."
)


def file_record(path):
    path = Path(path).resolve()
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return {"path": str(path), "bytes": path.stat().st_size, "sha256": digest.hexdigest()}


def select_cohort(metadata, candidates, design):
    """Validate specimen identities before creating an obs-only AnnData."""
    if (not metadata.index.is_unique or candidates.Ident.duplicated().any()
            or candidates.duplicated(["Patient", "treatment stage"]).any()):
        raise ValueError("Duplicate cell, sample or patient/stage identifiers")
    if (design["population_universe"] != POPULATIONS
            or set(candidates.Patient) != set(design["included_patient_ids"])
            or len(candidates) != design["n_samples"]
            or candidates.Patient.nunique() != design["n_patients"]
            or not candidates.Tissue.eq("Tumor").all()):
        raise ValueError("Sample candidates differ from the frozen cohort design")
    stages = candidates.groupby("Patient")["treatment stage"].agg(set)
    if not stages.map(lambda value: value == {"Pre", "Post"}).all():
        raise ValueError("Every selected patient requires one actual Pre and one Post sample")
    cells = metadata.loc[metadata.Ident.isin(candidates.Ident)].copy()
    sample_map = candidates.set_index("Ident")
    for column in ["Patient", "Tissue"]:
        if not cells[column].eq(cells.Ident.map(sample_map[column])).all():
            raise ValueError(f"Cell/sample {column} mismatch")
    counts = cells.groupby("Ident").size().reindex(sample_map.index, fill_value=0)
    if not np.array_equal(counts, sample_map.n_cells) or len(cells) != design["n_cells"]:
        raise ValueError("Selected cell counts disagree with frozen sample counts")
    if cells.MajorCellType.isna().any() or not cells.MajorCellType.isin(POPULATIONS).all():
        raise ValueError("Unknown/missing population outside the fixed universe")
    cells["condition"] = cells.Ident.map(sample_map["treatment stage"])
    return cells


def build_composition(cells, candidates, pseudocount=0.5):
    counts = scl.al.compute_celltype_proportion(
        ad.AnnData(obs=cells), "MajorCellType", "Ident", normalize=False,
    ).reindex(index=candidates.Ident, columns=POPULATIONS, fill_value=0)
    counts.index.name, counts.columns.name = "Ident", "MajorCellType"
    independent = np.zeros(counts.shape, dtype=np.int64)
    np.add.at(independent, (counts.index.get_indexer(cells.Ident),
                           counts.columns.get_indexer(cells.MajorCellType)), 1)
    np.testing.assert_array_equal(counts.to_numpy(), independent)
    clr = composition_transform(counts + pseudocount, pseudocount=0)
    logcounts = np.log(independent + pseudocount)
    np.testing.assert_allclose(clr, logcounts - logcounts.mean(axis=1, keepdims=True), atol=1e-12)
    frame = counts.stack().rename("n_cells").reset_index()
    frame["abundance_clr"] = clr.stack().to_numpy()
    frame["total_cells"] = frame.Ident.map(counts.sum(axis=1))
    frame["proportion"] = frame.n_cells / frame.total_cells
    frame["clr_pseudocount"] = pseudocount
    return frame.merge(candidates.rename(columns={"treatment stage": "condition"}),
                       on="Ident", validate="many_to_one", suffixes=("", "_source"))


def comparison_design(score):
    return dict(score_keys=[score], sample_col="Ident", groupby="MajorCellType",
                condition_col="condition", contrasts=[("Pre", "Post")],
                experimental_unit_col="Patient", pairing_col="Patient", method="paired_t",
                min_samples_per_condition=3)


def independent_verify(frame, effects, score):
    """Recompute EVERY effect/CI/p and the full BH family without package statistics."""
    records = []
    for row in effects.itertuples():
        block = frame.loc[frame.MajorCellType.eq(row.group)]
        pairs = block.pivot(index="Patient", columns="condition", values=score)
        pairs = pairs.replace([np.inf, -np.inf], np.nan).dropna(subset=["Pre", "Post"])
        delta = (pairs.Post - pairs.Pre).to_numpy(float)
        n = len(delta)
        difference = float(delta.mean()) if n else np.nan
        status, low, high, pvalue = "ok", np.nan, np.nan, np.nan
        if n < 3:
            status = "insufficient_pairs"
        else:
            variance = float(np.var(delta, ddof=1) / n)
            if not np.isfinite(variance) or variance <= 0:
                status = "degenerate_variance"
            else:
                margin = t.ppf(0.975, n - 1) * np.sqrt(variance)
                low, high = difference - margin, difference + margin
                pvalue = float(ttest_rel(pairs.Post, pairs.Pre).pvalue)
        if row.status != status or row.n_pairs != n:
            raise AssertionError(f"Status/pair-count disagreement for {row.group}")
        np.testing.assert_allclose([row.difference, row.ci_low, row.ci_high, row.p_value],
                                   [difference, low, high, pvalue], equal_nan=True,
                                   atol=1e-11, rtol=1e-9)
        records.append(dict(group=row.group, score=score, difference=difference,
                            ci_low=low, ci_high=high, p_value=pvalue, n_pairs=n, status=status))
    result = pd.DataFrame(records)
    result["q_value"] = np.nan
    valid = np.flatnonzero(np.isfinite(result.p_value))
    if len(valid):
        order = valid[np.argsort(result.p_value.to_numpy()[valid])]
        adjusted = result.p_value.to_numpy()[order] * len(order) / np.arange(1, len(order) + 1)
        result.loc[order, "q_value"] = np.minimum(1, np.minimum.accumulate(adjusted[::-1])[::-1])
    np.testing.assert_allclose(effects.q_value, result.q_value, equal_nan=True, atol=1e-11, rtol=1e-9)
    return result


def analyze(frame, score):
    options = comparison_design(score)
    effects = scl.al.compare_sample_scores(frame, **options)
    reference = independent_verify(frame, effects, score)
    loo = scl.al.leave_one_unit_out_scores(frame, omit_col="Patient", **options)
    for patient, block in loo["omissions"].groupby("omitted_unit", sort=False):
        independent_verify(frame.loc[frame.Patient.ne(patient)], block, score)
    return effects, reference, loo


def coverage_table(features):
    records = []
    for population in POPULATIONS:
        pairs = features.loc[features.MajorCellType.eq(population)].pivot(
            index="Patient", columns="condition", values="n_cells")
        for threshold in [20, 50]:
            for patient, row in pairs.iterrows():
                records.append(dict(Patient=patient, MajorCellType=population,
                                    min_cells=threshold, Pre_n_cells=int(row.Pre),
                                    Post_n_cells=int(row.Post),
                                    eligible_pair=bool(min(row.Pre, row.Post) >= threshold)))
    return pd.DataFrame(records)


def read_expression(path, manifest_path, sources, cells):
    manifest = json.loads(Path(manifest_path).read_text())
    if manifest.get("status") != "PASS" or not manifest.get("checks", {}).get("full_counts_validated"):
        raise ValueError("Expression input lacks complete counts validation")
    for key in ["cell_metadata", "study_design", "sample_candidates", "expression_spec"]:
        if manifest["sources"][key]["sha256"] != sources[key]["sha256"]:
            raise ValueError(f"Expression preparation source mismatch: {key}")
    if file_record(path)["sha256"] != manifest["outputs"]["cell_scores"]["sha256"]:
        raise ValueError("Expression score file does not match preparation manifest")
    scores = pd.read_csv(path, index_col=0)
    if not scores.index.is_unique or set(scores.index) != set(cells.index):
        raise ValueError("Expression barcodes differ from the complete selected cohort")
    scores = scores.reindex(cells.index)
    for column in ["Ident", "Patient", "Tissue", "MajorCellType", "condition"]:
        if not scores[column].eq(cells[column]).all():
            raise ValueError(f"Expression metadata mismatch: {column}")
    library = scores.full_gene_library_UMI.to_numpy(float)
    if not np.isfinite(library).all() or (library <= 0).any():
        raise ValueError("Positive finite full-gene libraries required")
    for gene in ["GZMA", "PRF1"]:
        counts = scores[f"{gene}_raw_UMI"].to_numpy(float)
        if not np.isfinite(counts).all() or (counts < 0).any() or not np.equal(counts, np.floor(counts)).all():
            raise ValueError("Expression component counts must be nonnegative integers")
        expected = np.log1p(counts / library * 10000)
        np.testing.assert_allclose(scores[f"{gene}_log1p"], expected, atol=1e-12, rtol=1e-11)
    selected = scores.MajorCellType.eq("T")
    expected_score = (scores.GZMA_log1p + scores.PRF1_log1p) / 2
    np.testing.assert_allclose(scores.loc[selected, SCORE], expected_score[selected], atol=1e-12)
    if not scores.loc[~selected, SCORE].isna().all():
        raise ValueError("Non-T populations must not receive this T-only state score")
    return scores


def save_analysis(root, stem, frame, effects, reference, loo):
    frame.to_csv(root / f"{stem}_sample_features.csv", index=False)
    effects.to_csv(root / f"{stem}_effects.csv", index=False)
    reference.to_csv(root / f"{stem}_independent_reference.csv", index=False)
    for name, table in loo.items():
        table.to_csv(root / f"{stem}_loo_{name}.csv", index=False)


def plot_results(root, composition, composition_effects, state, state_effects):
    """Quantitative grids: all paired samples and all estimates, without p-value selection."""
    import matplotlib as mpl
    import matplotlib.pyplot as plt

    style = {"font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
             "font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8,
             "xtick.labelsize": 7, "ytick.labelsize": 7, "pdf.fonttype": 42,
             "svg.fonttype": "none", "axes.spines.right": False, "axes.spines.top": False}
    with mpl.rc_context(style):
        fig, axes = plt.subplots(2, 3, figsize=(7.2, 4.8), layout="constrained")
        for ax, population in zip(axes.flat, POPULATIONS):
            pairs = composition.loc[composition.MajorCellType.eq(population)].pivot(
                index="Patient", columns="condition", values="proportion")
            for row in pairs.itertuples():
                ax.plot([0, 1], [row.Pre, row.Post], color="0.72", lw=0.65, zorder=1)
            ax.scatter(np.zeros(len(pairs)), pairs.Pre, color="#4C72B0", s=13, zorder=2)
            ax.scatter(np.ones(len(pairs)), pairs.Post, color="#B78653", s=13, zorder=2)
            ax.set(xticks=[0, 1], xticklabels=["Pre", "Post"], ylabel="Captured-cell fraction",
                   xlim=(-0.2, 1.2), title=f"{population} | n = {len(pairs)} pairs")
        fig.suptitle(f"Observed composition | {composition.Patient.nunique()} paired patients", fontsize=10)
        fig.savefig(root / "composition_pairs.pdf")
        fig.savefig(root / "composition_pairs.svg")
        fig.savefig(root / "composition_pairs.png", dpi=350)
        plt.close(fig)
        has_state = state is not None
        fig, axes = plt.subplots(1, 3 if has_state else 1, figsize=(7.2, 3.2),
                                 squeeze=False, layout="constrained")
        ax = axes[0, 0]
        for y, row in enumerate(composition_effects.itertuples()):
            ax.plot([row.ci_low, row.ci_high], [y, y], color="#4C72B0", lw=1.2)
            ax.scatter(row.difference, y, s=22, edgecolor="#4C72B0",
                       facecolor="#4C72B0" if row.status == "ok" else "white")
            if row.status != "ok":
                ax.annotate(row.status, (0.02, y), xycoords=("axes fraction", "data"), fontsize=6)
        ax.axvline(0, color="0.65", lw=0.7, ls="--")
        ax.set(yticks=range(len(composition_effects)), yticklabels=composition_effects.group,
               xlabel="Post − Pre\nNatural-log CLR difference", title="Composition | paired 95% CI")
        ax.invert_yaxis()
        if has_state:
            ax = axes[0, 1]
            observations = state.pivot(index="Patient", columns="condition", values=SCORE)
            pairs = observations.dropna()
            for row in pairs.itertuples():
                ax.plot([0, 1], [row.Pre, row.Post], color="0.72", lw=0.65)
            before, after = observations.Pre.dropna(), observations.Post.dropna()
            ax.scatter(np.zeros(len(before)), before, color="#4C72B0", s=13)
            ax.scatter(np.ones(len(after)), after, color="#B78653", s=13)
            ax.set(xticks=[0, 1], xticklabels=["Pre", "Post"], xlim=(-0.2, 1.2),
                   ylabel="T-lineage mean score",
                   title=f"GZMA/PRF1 proxy | {len(pairs)} pairs\nFinite samples: {len(before)} Pre, {len(after)} Post")
            row = state_effects.iloc[0]
            ax = axes[0, 2]
            ax.plot([row.ci_low, row.ci_high], [0, 0], color="#4C72B0", lw=1.2)
            ax.scatter(row.difference, 0, s=24, edgecolor="#4C72B0",
                       facecolor="#4C72B0" if row.status == "ok" else "white")
            ax.axvline(0, color="0.65", lw=0.7, ls="--")
            ax.set(yticks=[], ylim=(-1, 1), xlabel="Post − Pre\nMean-score difference",
                   title="T-lineage state | paired 95% CI")
            if row.status != "ok":
                ax.text(0.5, 0.7, row.status, ha="center", transform=ax.transAxes)
        fig.suptitle("Separate measurements and patient-level uncertainty", fontsize=10)
        fig.savefig(root / "separate_effects.pdf")
        fig.savefig(root / "separate_effects.svg")
        fig.savefig(root / "separate_effects.png", dpi=350)
        plt.close(fig)


def run(metadata_path, candidates_path, design_path, spec_path, output_dir,
        expression_input=None, expression_manifest=None):
    root = Path(output_dir)
    root.mkdir(parents=True, exist_ok=False)
    sources = {name: file_record(path) for name, path in {
        "cell_metadata": metadata_path, "sample_candidates": candidates_path,
        "study_design": design_path, "expression_spec": spec_path,
        "runner": Path(__file__),
    }.items()}
    design = json.loads(Path(design_path).read_text())
    spec = json.loads(Path(spec_path).read_text())
    if (spec["population"] != "T" or spec["score_key"] != SCORE
            or spec["genes"] != ["GZMA", "PRF1"] or spec["primary_min_cells"] != 20
            or spec["sensitivity_min_cells"] != 50 or spec["min_complete_pairs"] != 3):
        raise ValueError("This runner implements only the frozen T-lineage GZMA/PRF1 specification")
    (root / "study_design.json").write_text(json.dumps(design, indent=2) + "\n")
    (root / "expression_spec.json").write_text(json.dumps(spec, indent=2) + "\n")
    candidates = pd.read_csv(candidates_path, sep="\t", keep_default_na=False)
    metadata = pd.read_csv(metadata_path, sep=r"\s+", index_col=0, dtype=str,
                           keep_default_na=False)
    cells = select_cohort(metadata, candidates, design)
    candidates.to_csv(root / "sample_design.csv", index=False)
    composition = build_composition(cells, candidates)
    effects, reference, loo = analyze(composition, "abundance_clr")
    effects["multiplicity_family"] = "six populations, one paired CLR contrast; BH across finite tests"
    save_analysis(root, "composition", composition, effects, reference, loo)
    coverage = coverage_table(composition)
    coverage.to_csv(root / "state_coverage_pairs.csv", index=False)
    pd.concat([composition[["Ident", "Patient", "condition", "MajorCellType", "n_cells"]]
               .assign(min_cells=threshold, state_eligible=composition.n_cells.ge(threshold))
               for threshold in [20, 50]], ignore_index=True).to_csv(
                   root / "state_coverage_samples.csv", index=False)
    pc_tables = []
    for pseudocount in [0.1, 1.0]:
        alternative = build_composition(cells, candidates, pseudocount)
        alt_effects = scl.al.compare_sample_scores(alternative, **comparison_design("abundance_clr"))
        independent_verify(alternative, alt_effects, "abundance_clr")
        alt_effects["clr_pseudocount"] = pseudocount
        pc_tables.append(alt_effects)
        alternative.to_csv(root / f"composition_pseudocount_{pseudocount:g}_features.csv", index=False)
    pd.concat(pc_tables, ignore_index=True).to_csv(root / "composition_pseudocount_effects.csv", index=False)
    state, state_effects = None, None
    if bool(expression_input) != bool(expression_manifest):
        raise ValueError("Supply both expression input and its preparation manifest")
    if expression_input:
        sources["expression_input"] = file_record(expression_input)
        sources["expression_manifest"] = file_record(expression_manifest)
        scores = read_expression(expression_input, expression_manifest, sources, cells)
        t_cells = scores.loc[scores.MajorCellType.eq("T")].copy()
        measurements = [SCORE, "GZMA_log1p", "PRF1_log1p"]
        state = scl.al.summarize_sample_scores(
            ad.AnnData(obs=t_cells), measurements, sample_col="Ident", groupby="MajorCellType",
            metadata_cols=["Patient", "condition"], min_cells=20)
        # Restore every selected specimen even if a population is unobserved.
        state = composition.loc[composition.MajorCellType.eq("T"),
                                ["Ident", "Patient", "condition", "MajorCellType", "n_cells"]].merge(
            state[["Ident", *measurements]], on="Ident", how="left", validate="one_to_one")
        for sample, block in t_cells.groupby("Ident"):
            expected = np.column_stack([block[key].to_numpy(float) for key in measurements]).mean(axis=0)
            actual = state.loc[state.Ident.eq(sample), measurements].to_numpy(float)[0]
            np.testing.assert_allclose(actual, expected, atol=1e-12, rtol=1e-11)
        state["eligible"] = state.n_cells.ge(20)
        state.loc[~state.eligible, SCORE] = np.nan
        state_effects, state_reference, state_loo = analyze(state, SCORE)
        state_effects["multiplicity_family"] = "one prespecified T-lineage state contrast; separate from composition"
        save_analysis(root, "T_state", state, state_effects, state_reference, state_loo)
        strict = state.copy()
        strict["eligible"] = strict.n_cells.ge(50)
        strict.loc[~strict.eligible, SCORE] = np.nan
        strict_effects = scl.al.compare_sample_scores(strict, **comparison_design(SCORE))
        independent_verify(strict, strict_effects, SCORE)
        strict.to_csv(root / "T_state_coverage50_sample_features.csv", index=False)
        strict_effects.to_csv(root / "T_state_coverage50_effects.csv", index=False)
        state[["Ident", "Patient", "condition", "n_cells", "GZMA_log1p", "PRF1_log1p"]].to_csv(
            root / "T_state_components_descriptive.csv", index=False)
    plot_results(root, composition, effects, state, state_effects)
    (root / "figure_legends.txt").write_text(
        "Fig. 1 | Captured-cell composition and a fixed within-T expression proxy.\n"
        "composition_pairs: all selected patients, equal-weight paired specimens connected; "
        "fractions are descriptive and each sample denominator contains all six author labels.\n"
        "separate_effects: Post-minus-Pre estimates with two-sided paired-t 95% confidence intervals; "
        "composition uses count+0.5 natural-log CLR, with all 15 patients and one BH family of six "
        "populations. T state uses mean single-cell 0.5*(log1p(10000*GZMA/full-library UMI)+"
        "log1p(10000*PRF1/full-library UMI)), at least 20 T cells per specimen, complete patient "
        "pairs only; its one prespecified contrast forms a separate one-test family. Sample sizes "
        "and every pair are in source tables; non-estimable results remain recorded with their "
        "status and open markers. No selection/styling by significance. Component genes are "
        "descriptive, with no inferential selection. Coverage50, pseudocount and leave-one-patient-out "
        "analyses are sensitivity checks, not additional primary findings.\n" + LIMITS + "\n")
    implementations = {Path(function.__code__.co_filename).resolve() for function in [
        scl.al.compute_celltype_proportion, composition_transform,
        scl.al.compare_sample_scores, scl.al.leave_one_unit_out_scores,
    ]}
    verification = {
        "status": "PASS" if state is not None else "PARTIAL_WAITING_EXPRESSION",
        "scope": "Frozen cohort application, numeric agreement and sensitivity; not scientific superiority",
        "cells": len(cells), "samples": len(candidates), "patients": candidates.Patient.nunique(),
        "population_universe": POPULATIONS, "composition_rows": len(effects),
        "composition_status_counts": effects.status.value_counts().to_dict(),
        "state_rows": 0 if state_effects is None else len(state_effects),
        "state_status_counts": {} if state_effects is None else state_effects.status.value_counts().to_dict(),
        "numeric_verification": "all primary, every LOO, two pseudocount families and state coverage50; effect/CI/p/BH",
        "multiplicity": {"composition": "six-test family", "state": "separate one-test family"},
        "sources": sources, "implementation": [file_record(path) for path in sorted(implementations)],
        "software": {"python": platform.python_version(), **{
            name: version(name) for name in ["scLucid", "numpy", "pandas", "scipy", "anndata", "matplotlib"]}},
        "limitations": LIMITS, "scientific_performance": "NOT_EVALUATED",
        "outputs": [file_record(path) for path in sorted(root.iterdir()) if path.is_file()],
    }
    (root / "verification.json").write_text(json.dumps(verification, indent=2) + "\n")
    return verification


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cell-metadata", type=Path, required=True)
    parser.add_argument("--sample-candidates", type=Path, required=True)
    parser.add_argument("--study-design", type=Path, required=True)
    parser.add_argument("--expression-spec", type=Path, required=True)
    parser.add_argument("--expression-input", type=Path)
    parser.add_argument("--expression-manifest", type=Path)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    result = run(args.cell_metadata, args.sample_candidates, args.study_design,
                 args.expression_spec, args.output_dir, args.expression_input, args.expression_manifest)
    print(json.dumps({key: result[key] for key in ["status", "cells", "patients", "composition_rows", "state_rows"]}))


if __name__ == "__main__":
    main()
