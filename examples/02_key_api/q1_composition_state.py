"""Q1: separate captured-cell composition from within-population score changes.

Execute each # %% section, or run the same file with explicit project inputs::

    SCLUCID_Q1_SPEC=/path/q1_spec.json SCLUCID_Q1_OUT=/path/new_results \
        python examples/02_key_api/q1_composition_state.py

The JSON specification contains input_path, question, provenance, design and
features. See the Q1 section of docs/CLAIM_EVIDENCE_MAP.md for their meanings.
New specs should declare design_branch: {"id": "paired_two_condition", "version": 1}
or {"id": "independent_two_condition", "version": 1}, matching design.method.
Legacy specs map their explicitly declared method to the corresponding branch.
Scores must already be defined and computed in obs. No synthetic fallback,
automatic annotation, inferred pairing or new statistical model is used here.
"""

# %% Imports and file helpers
import hashlib
import json
import os
import platform
import tempfile
from copy import deepcopy
from importlib.metadata import version
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

import scLucid as scl


def file_record(path):
    path = Path(path).resolve()
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return {"path": str(path), "bytes": path.stat().st_size, "sha256": digest.hexdigest()}


def resolve_design_branch(spec):
    """Identify the supported execution contract, not certify study eligibility."""
    expected = {
        "welch": "independent_two_condition",
        "paired_t": "paired_two_condition",
    }[spec["design"]["method"]]
    if "design_branch" not in spec:
        return {"id": expected, "version": 1, "declaration": "legacy_method_mapping"}
    branch = spec["design_branch"]
    if (
        not isinstance(branch, dict)
        or set(branch) != {"id", "version"}
        or branch["id"] != expected
        or type(branch["version"]) is not int
        or branch["version"] != 1
    ):
        raise ValueError(
            f"design_branch must declare id={expected!r}, version=1 for the chosen method; "
            "group-change, adjusted and multi-visit branches are not supported by this entrypoint"
        )
    return {**branch, "declaration": "explicit"}


def validate_spec(spec):
    """Require a declared measurement and supported design; never infer them."""
    for key in ("question", "input_path"):
        if not isinstance(spec.get(key), str) or not spec[key].strip():
            raise ValueError(f"Declare {key} in the Q1 specification")
    provenance = spec["provenance"]
    for key in ("source", "assay", "annotation", "design_limitations", "evidence_role"):
        if not isinstance(provenance.get(key), str) or not provenance[key].strip():
            raise ValueError(f"Declare provenance.{key}; unknown provenance is not approval")
    design = spec["design"]
    required = {
        "score_keys", "sample_col", "population_col", "condition_col", "contrasts",
        "experimental_unit_col", "method", "min_samples_per_condition",
    }
    if not required.issubset(design) or set(design) - required - {"pairing_col"}:
        raise ValueError("Declare only the supported Q1 design fields; covariate models are unsupported")
    if design["method"] not in {"welch", "paired_t"}:
        raise ValueError("Explicitly choose welch or paired_t")
    if (design["method"] == "paired_t") != bool(design.get("pairing_col")):
        raise ValueError("paired_t requires the actual pairing column; Welch must not ignore pairing")
    resolve_design_branch(spec)
    definitions = provenance.get("score_definitions", {})
    if set(definitions) != set(design["score_keys"]) or any(
        not isinstance(value, str) or not value.strip() for value in definitions.values()
    ):
        raise ValueError("Define every score: feature/gene set, method, expression source and version")
    if set(spec["features"]) != {"min_cells", "pseudocount", "denominator"}:
        raise ValueError("Declare min_cells, pseudocount and the fixed denominator")


def require_current_spec():
    if loaded_spec != SPEC or design != loaded_spec["design"]:
        raise ValueError("Q1 specification changed; rerun input loading and all dependent sections")
    if file_record(SPEC_PATH) != specification_provenance:
        raise ValueError("Q1 specification file changed; reload the specification and input")


def table_signature(table):
    """Bind this example's tables to their values, labels and row order."""
    digest = hashlib.sha256()
    digest.update(json.dumps(list(table.columns)).encode())
    digest.update(pd.util.hash_pandas_object(table, index=True).to_numpy().tobytes())
    return digest.hexdigest()


def require_current_input():
    require_current_spec()
    if table_signature(adata.obs[input_columns]) != input_signature:
        raise ValueError("Q1 input observations changed; save the input and rerun from loading")


def require_current_features():
    require_current_input()
    if "features" not in stages or table_signature(features) != stages["features"]:
        raise ValueError("Q1 population features are missing or changed; rebuild and rerun dependent sections")


def require_current_results():
    require_current_features()
    if "effects" not in stages or table_signature(effects) != stages["effects"]:
        raise ValueError("Q1 effects are missing or changed; rerun the comparison section")
    if "sensitivity" not in stages or {
        key: table_signature(table) for key, table in sensitivity.items()
    } != stages["sensitivity"]:
        raise ValueError("Q1 sensitivity is missing or changed; rerun the sensitivity section")


# Plotting stays local to this example until reuse justifies a public API.

def plot_q1(features, effects, spec, out):
    """Export all Q1 populations, contrasts and scores without dropping failures.

    At most four populations and three scores per page. Each contrast generates
    paired sample_observations/effects PDF+PNG pages. n denotes finite plotted
    sample values / all declared sample rows, not cells. Lines join only complete
    pairs for method='paired_t'; missing values have no fabricated coordinates.
    Non-estimable effects retain their row/status and any descriptive estimate,
    displayed with an open marker. No p-value-based selection or styling occurs.
    Returns an index of page paths, populations, scores and coverage for provenance.
    """
    import textwrap
    from pathlib import Path

    import matplotlib as mpl
    import matplotlib.pyplot as plt

    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    sample = spec["sample_col"]
    population = spec["population_col"]
    condition = spec["condition_col"]
    unit = spec["experimental_unit_col"]
    pairing = spec.get("pairing_col")
    paired = spec["method"] == "paired_t"
    if paired != bool(pairing):
        raise ValueError("Pairing lines require the declared paired_t design and pairing_col")
    if features.duplicated([sample, population]).any():
        raise ValueError("Expected one feature row per sample/population")
    populations = list(pd.unique(features[population]))
    scores = ["abundance_clr", *spec["score_keys"]]
    if not populations or not scores:
        raise ValueError("No populations/scores to plot")
    records = []
    colors = ["#4C72B0", "#B78653"]
    def wrap(value, width=24):
        return textwrap.fill(str(value), width=width)
    style = {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 7,
        "axes.labelsize": 7,
        "axes.titlesize": 7,
        "xtick.labelsize": 6,
        "ytick.labelsize": 6,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.6,
    }
    with mpl.rc_context(style):
        for ci, (reference, target) in enumerate(spec["contrasts"], 1):
            contrast_title = f"{target} − {reference}"
            selected = features[features[condition].isin([reference, target])]
            for pi in range(0, len(populations), 4):
                page_populations = populations[pi : pi + 4]
                for si in range(0, len(scores), 3):
                    page_scores = scores[si : si + 3]
                    page = f"c{ci:02d}_p{pi // 4 + 1:02d}_s{si // 3 + 1:02d}"
                    observation_fig, axes = plt.subplots(
                        len(page_populations),
                        len(page_scores),
                        squeeze=False,
                        figsize=(7.2, 1.7 * len(page_populations) + 0.65),
                        layout="constrained",
                    )
                    coverage = []
                    for row_index, pop in enumerate(page_populations):
                        block = selected[selected[population].eq(pop)]
                        if block.duplicated([unit, condition]).any():
                            raise ValueError(
                                "Repeated units require an explicit analysis design before plotting"
                            )
                        for column_index, score in enumerate(page_scores):
                            ax = axes[row_index, column_index]
                            frame = block.copy()
                            frame[score] = pd.to_numeric(frame[score], errors="raise")
                            if score != "abundance_clr":
                                frame.loc[~frame["state_eligible"].astype(bool), score] = np.nan
                            finite = np.isfinite(frame[score])
                            pair_count = 0
                            if paired:
                                if frame.duplicated([pairing, condition]).any():
                                    raise ValueError(
                                        "A pair has duplicate observations in a condition"
                                    )
                                pairs = frame.loc[finite].pivot(
                                    index=pairing, columns=condition, values=score
                                )
                                if reference in pairs and target in pairs:
                                    complete = pairs[[reference, target]].dropna()
                                    pair_count = len(complete)
                                    for values in complete.to_numpy():
                                        ax.plot([0, 1], values, color="0.75", lw=0.6, zorder=1)
                            counts = []
                            for x, level in enumerate([reference, target]):
                                level_rows = frame[frame[condition].eq(level)].sort_values(sample)
                                values = level_rows[score].to_numpy(dtype=float)
                                values = values[np.isfinite(values)]
                                counts.append((len(values), len(level_rows)))
                                # All finite observations retained; deterministic offsets only separate marks.
                                jitter = (
                                    np.linspace(-0.08, 0.08, len(values))
                                    if not paired
                                    else np.zeros(len(values))
                                )
                                ax.scatter(
                                    x + jitter,
                                    values,
                                    s=12,
                                    color=colors[x],
                                    alpha=0.8,
                                    edgecolors="white",
                                    linewidths=0.3,
                                    zorder=2,
                                    rasterized=True,
                                )
                            coverage.append(
                                {
                                    "population": str(pop),
                                    "score": score,
                                    "reference_finite": counts[0][0],
                                    "reference_total": counts[0][1],
                                    "target_finite": counts[1][0],
                                    "target_total": counts[1][1],
                                    "complete_pairs_drawn": pair_count,
                                }
                            )
                            ax.set_xticks([0, 1], [wrap(reference, 16), wrap(target, 16)])
                            ax.set_xlim(-0.3, 1.3)
                            label = "CLR abundance" if score == "abundance_clr" else score
                            if row_index == 0:
                                ax.set_title(wrap(label), pad=18)
                            if column_index == 0:
                                ax.set_ylabel(wrap(pop, 18))
                            ntext = (
                                f"n={counts[0][0]}/{counts[0][1]}, {counts[1][0]}/{counts[1][1]}"
                            )
                            if paired:
                                ntext += f"; pairs={pair_count}"
                            ax.text(
                                0.5,
                                1.01,
                                ntext,
                                transform=ax.transAxes,
                                ha="center",
                                va="bottom",
                                fontsize=6,
                            )
                            if not finite.any():
                                ax.text(
                                    0.5,
                                    0.5,
                                    "No eligible finite values",
                                    transform=ax.transAxes,
                                    ha="center",
                                    va="center",
                                    fontsize=6,
                                )
                    observation_fig.suptitle(
                        wrap(f"Sample observations | {contrast_title}", 85), fontsize=9
                    )

                    effect_fig, effect_axes = plt.subplots(
                        1,
                        len(page_scores),
                        squeeze=False,
                        figsize=(7.2, max(2.5, 0.58 * len(page_populations) + 1.1)),
                        layout="constrained",
                    )
                    for column_index, score in enumerate(page_scores):
                        ax = effect_axes[0, column_index]
                        ax.axvline(0, color="0.55", ls="--", lw=0.7, zorder=0)
                        for y, pop in enumerate(page_populations):
                            matches = effects[
                                effects["group"].eq(pop)
                                & effects["score"].eq(score)
                                & effects["condition1"].eq(reference)
                                & effects["condition2"].eq(target)
                            ]
                            if len(matches) != 1:
                                raise ValueError(
                                    f"Expected one effect row for {pop}/{score}/{contrast_title}"
                                )
                            effect = matches.iloc[0]
                            value, low, high = (
                                effect["difference"],
                                effect["ci_low"],
                                effect["ci_high"],
                            )
                            ok = effect["status"] == "ok"
                            if np.isfinite(value):
                                ax.plot(
                                    value,
                                    y,
                                    marker="o",
                                    ms=4,
                                    color=colors[0],
                                    markerfacecolor=colors[0] if ok else "white",
                                    linestyle="none",
                                )
                            if ok and np.isfinite([value, low, high]).all():
                                if not low <= value <= high:
                                    raise ValueError(
                                        "Effect estimate lies outside the supplied interval"
                                    )
                                ax.hlines(y, low, high, color=colors[0], lw=1)
                            if not ok:
                                ax.text(
                                    1.01,
                                    y,
                                    wrap(effect["status"], 20),
                                    transform=ax.get_yaxis_transform(),
                                    va="center",
                                    ha="left",
                                    fontsize=6,
                                    color="0.35",
                                )
                        ax.set_yticks(
                            range(len(page_populations)), [wrap(p, 18) for p in page_populations]
                        )
                        ax.set_ylim(len(page_populations) - 0.5, -0.5)
                        ax.margins(x=0.15)
                        ax.set_title(wrap("CLR abundance" if score == "abundance_clr" else score))
                        ax.set_xlabel(
                            "Natural-log CLR difference"
                            if score == "abundance_clr"
                            else "Score mean difference"
                        )
                    effect_fig.suptitle(
                        wrap(f"Effects and 95% t intervals | {contrast_title}", 85), fontsize=9
                    )
                    page_paths = {}
                    for kind, figure in [
                        ("sample_observations", observation_fig),
                        ("effects", effect_fig),
                    ]:
                        stem = out / f"{kind}_{page}"
                        figure.savefig(stem.with_suffix(".pdf"), bbox_inches="tight")
                        figure.savefig(stem.with_suffix(".svg"), bbox_inches="tight")
                        figure.savefig(stem.with_suffix(".png"), dpi=300, bbox_inches="tight")
                        page_paths[kind] = {
                            suffix: str(stem.with_suffix(f".{suffix}"))
                            for suffix in ["pdf", "png", "svg"]
                        }
                        plt.close(figure)
                    records.append(
                        {
                            "contrast": [str(reference), str(target)],
                            "populations": [str(p) for p in page_populations],
                            "scores": page_scores,
                            "coverage": coverage,
                            "paths": page_paths,
                        }
                    )
    return records


# %% Explicit project specification (edit this path in an interactive session)
SPEC_PATH = Path(os.environ.get("SCLUCID_Q1_SPEC", "q1_spec.json")).expanduser().resolve()
SPEC = json.loads(SPEC_PATH.read_text())
validate_spec(SPEC)
design = SPEC["design"]
OUT = Path(os.environ.get("SCLUCID_Q1_OUT") or tempfile.mkdtemp(prefix="sclucid-q1-"))
OUT.mkdir(parents=True, exist_ok=True)
if any(OUT.iterdir()):
    raise ValueError("Use a new or empty output directory; previous successful results are preserved")

# %% Load the reviewed cells and inspect the sample/biological-unit map
stages = {}  # Loading again invalidates every previously computed/exported result.
validate_spec(SPEC)
loaded_spec = deepcopy(SPEC)
design = deepcopy(loaded_spec["design"])
specification_provenance = file_record(SPEC_PATH)
input_path = Path(loaded_spec["input_path"]).expanduser()
if not input_path.is_absolute():
    input_path = SPEC_PATH.parent / input_path
input_provenance = file_record(input_path)
adata = ad.read_h5ad(input_path)
if not adata.obs_names.is_unique:
    raise ValueError("Q1 input requires unique cell identifiers")
metadata_cols = list(dict.fromkeys([
    design["experimental_unit_col"], design["condition_col"],
    *([design["pairing_col"]] if design.get("pairing_col") else []),
]))
sample_columns = list(dict.fromkeys([design["sample_col"], *metadata_cols]))
input_columns = list(dict.fromkeys([
    *sample_columns, design["population_col"], *design["score_keys"],
]))
input_signature = table_signature(adata.obs[input_columns])
samples = adata.obs[sample_columns].drop_duplicates()
scl.utils.validate_sample_metadata(
    adata, samples, sample_col=design["sample_col"], metadata_cols=metadata_cols,
    require_all_samples=True,
)
print(samples.to_string(index=False))
print("Q1 execution branch:", resolve_design_branch(loaded_spec))
print("Interpretation limits:", SPEC["provenance"]["design_limitations"])

# %% Freeze the denominator before selecting any population for display
require_current_input()
stages.clear()  # Even a failed rebuild must not leave previous estimates exportable.
features = scl.al.build_population_features(
    adata, sample_col=design["sample_col"], population_col=design["population_col"],
    score_keys=design["score_keys"], metadata_cols=metadata_cols, **SPEC["features"],
)
stages["features"] = table_signature(features)

# %% Separate abundance and state; all finite tests share one BH family
require_current_features()
stages.pop("effects", None)
stages.pop("export", None)
effects = scl.al.compare_population_features(features, **design)
stages["effects"] = table_signature(effects)
print(effects[["group", "score", "difference", "ci_low", "ci_high", "q_value", "status"]])

# %% Omit whole biological units, retaining every omission and failed estimate
require_current_features()
stages.pop("sensitivity", None)
stages.pop("export", None)
sensitivity_design = dict(design)
sensitivity_design["groupby"] = sensitivity_design.pop("population_col")
sensitivity_design["score_keys"] = ["abundance_clr", *design["score_keys"]]
sensitivity = scl.al.leave_one_unit_out_scores(
    features, omit_col=design["experimental_unit_col"], **sensitivity_design,
)
stages["sensitivity"] = {key: table_signature(table) for key, table in sensitivity.items()}

# %% Export the exact source tables and specification, then draw their estimates
require_current_results()
if (OUT / "run.json").exists():
    raise ValueError("Completed Q1 results exist; select a new OUT before exporting another run")
stages.pop("export", None)
if file_record(input_path) != input_provenance:
    raise ValueError("Q1 input file changed; rerun from loading before exporting")
# Derive the sample map from the bound input, not an independently editable display table.
samples = adata.obs[sample_columns].drop_duplicates()
samples.to_csv(OUT / "sample_design.csv", index=False)
features.to_csv(OUT / "population_features.csv", index=False)
effects.to_csv(OUT / "abundance_state_effects.csv", index=False)
for name, table in sensitivity.items():
    table.to_csv(OUT / f"sensitivity_{name}.csv", index=False)
(OUT / "specification.json").write_text(json.dumps(loaded_spec, indent=2) + "\n")
(OUT / "figure_legends.txt").write_text(
    "Q1 sample observations and separate abundance/state estimates.\n"
    f"Question: {loaded_spec['question']}\n"
    f"Execution branch: {json.dumps(resolve_design_branch(loaded_spec))}\n"
    f"Source: {loaded_spec['provenance']['source']}\n"
    f"Role: {loaded_spec['provenance']['evidence_role']}\n"
    f"Independent unit: {design['experimental_unit_col']}. Points are sample/population means. "
    "n denotes finite samples / all samples; paired lines join only complete declared pairs.\n"
    "Effects are target minus reference with 95% t intervals. Open markers denote descriptive "
    "effects without an estimable interval; all failure statuses remain visible.\n"
    f"Test: {design['method']}. Paired estimates use complete pairs only; unmatched values "
    "remain in the sample plot. BH covers all finite tests across populations, scores and "
    "contrasts; p/q values and effective sample sizes are in abundance_state_effects.csv.\n"
    f"Abundance denominator: {loaded_spec['features']['denominator']}; counts pseudocount "
    f"{loaded_spec['features']['pseudocount']} before CLR. Fractions are captured-cell fractions.\n"
    f"State definitions: {json.dumps(loaded_spec['provenance']['score_definitions'])}\n"
    f"Limits: {loaded_spec['provenance']['design_limitations']}\n"
)
figure_pages = plot_q1(features, effects, design, OUT)
stages["export"] = {
    "directory": str(OUT.resolve()),
    "files": [file_record(path) for path in sorted(OUT.iterdir()) if path.is_file()],
    "figure_pages": deepcopy(figure_pages),
}

# %% Record execution separately from scientific validation
require_current_results()
if (OUT / "run.json").exists():
    raise ValueError("Completed Q1 run record is preserved; select a new OUT")
if "export" not in stages or stages["export"] != {
    "directory": str(OUT.resolve()),
    "files": [file_record(path) for path in sorted(OUT.iterdir()) if path.is_file()],
    "figure_pages": figure_pages,
}:
    raise ValueError("Q1 outputs are missing or changed; rerun the export section before recording completion")
samples = adata.obs[sample_columns].drop_duplicates()
run_record = {
    "task": "Q1", "execution_status": "COMPLETED",
    "design_branch": resolve_design_branch(loaded_spec),
    "scientific_performance": "NOT_EVALUATED",
    "question": SPEC["question"], "provenance": SPEC["provenance"],
    "input": input_provenance, "specification_source": specification_provenance,
    "source": file_record(__file__) if "__file__" in globals() else {
        "execution_mode": "interactive", "source_hash": "NOT_CAPTURED",
    },
    "implementation": [file_record(function.__code__.co_filename) for function in [
        scl.al.build_population_features, scl.al.compare_sample_scores,
    ]],
    "software": {"python": platform.python_version(), **{
        name: version(name) for name in ["anndata", "numpy", "pandas", "scipy", "statsmodels"]
    }},
    "cells": adata.n_obs, "samples": len(samples),
    "biological_units": int(samples[design["experimental_unit_col"]].nunique()),
    "population_universe": sorted(adata.obs[design["population_col"]].astype(str).unique()),
    "direction": "target minus reference",
    "multiplicity_family": "all finite p-values across populations, scores and contrasts in this run",
    "effect_status_counts": effects.status.value_counts().to_dict(),
    "figure_pages": figure_pages,
    "outputs": stages["export"]["files"],
}
(OUT / "run.json").write_text(json.dumps(run_record, indent=2) + "\n")
print("Q1 execution completed:", OUT)
