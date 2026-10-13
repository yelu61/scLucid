"""Cell-by-cell synthetic example: abundance/state, paired change, sensitivity, replication.

Run this file directly or execute each # %% section separately. This file includes
fixture-specific Q1/Q2 settings and assertions. For reviewed project data use
q1_composition_state.py with an explicit specification. Synthetic effects validate
the plumbing; these outputs do not establish biological accuracy.
"""

# %% Configuration and a synthetic paired cohort
import json
import os
import tempfile
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

import scLucid as scl

OUT = Path(
    os.environ.get("SCLUCID_RESEARCH_EXAMPLE_OUT", tempfile.mkdtemp(prefix="sclucid-research-"))
)
OUT.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(42)
rows = []
for patient in range(12):
    response = "NR" if patient < 6 else "R"
    baseline = rng.normal(0, 0.4)
    for visit in [0, 1]:
        sample = f"p{patient}_t{visit}"
        n_a = 10 + patient % 3 + (4 if response == "R" and visit == 1 else 0)
        for cell in range(40):
            rows.append(
                dict(
                    sample=sample,
                    patient=f"p{patient}",
                    time=visit,
                    condition=f"t{visit}",
                    response=response,
                    treatment="drug",
                    clone=f"clone{cell % 3}",
                    cell_type="A" if cell < n_a else "B",
                    program=baseline
                    + visit * ((patient % 6) / 10 + (1 if response == "R" else 0))
                    + rng.normal(0, 0.1),
                )
            )
obs = pd.DataFrame(rows)
obs.index = [f"cell{i}" for i in range(len(obs))]
adata = ad.AnnData(np.ones((len(obs), 2)), obs=obs)

# %% Build and inspect one sample × population table
features = scl.al.build_population_features(
    adata,
    sample_col="sample",
    population_col="cell_type",
    score_keys=["program"],
    metadata_cols=["patient", "condition", "response", "time"],
    min_cells=5,
    denominator="all retained A and B cells",
)
features.to_csv(OUT / "population_features.csv", index=False)

# %% Separate abundance and state effects in a paired before/after comparison
joint = scl.al.compare_population_features(
    features,
    score_keys=["program"],
    sample_col="sample",
    population_col="cell_type",
    condition_col="condition",
    contrasts=[("t0", "t1")],
    experimental_unit_col="patient",
    pairing_col="patient",
    method="paired_t",
)
joint.to_csv(OUT / "abundance_state_effects.csv", index=False)

# %% Patient influence: remove both visits together, keep all omission results
sensitivity = scl.al.leave_one_unit_out_scores(
    features,
    omit_col="patient",
    score_keys=["abundance_clr", "program"],
    sample_col="sample",
    groupby="cell_type",
    condition_col="condition",
    contrasts=[("t0", "t1")],
    experimental_unit_col="patient",
    pairing_col="patient",
    method="paired_t",
    min_samples_per_condition=3,
)
for name, table in sensitivity.items():
    table.to_csv(OUT / f"sensitivity_{name}.csv", index=False)

# %% Does within-patient change differ between response groups?
longitudinal = scl.al.compare_paired_changes(
    features,
    unit_col="patient",
    time_col="time",
    condition_col="response",
    baseline=0,
    followup=1,
    contrast=("NR", "R"),
    score_keys=["abundance_clr", "program"],
    groupby="cell_type",
)
for name, table in longitudinal.items():
    table.to_csv(OUT / f"longitudinal_{name}.csv", index=False)
clones = scl.tumor.analyze_treatment_response_trajectory(
    adata, time_key="time", patient_key="patient", sample_key="sample", clone_key="clone"
)
clones.to_csv(OUT / "sample_clone_summary.csv", index=False)

# %% Independent synthetic cohorts with shared covariates and candidate programs
cohorts = []
for prefix in ["discovery", "validation"]:
    site = np.repeat(["site1", "site2"], 30)
    common = rng.normal(size=60)
    drive = rng.normal(size=60)
    cohorts.append(
        pd.DataFrame(
            dict(
                patient=[f"{prefix}_{i}" for i in range(60)],
                site=site,
                inflammation=common,
                tumor_program=drive + common,
                macrophage_program=0.8 * drive + common + rng.normal(0, 0.3, 60),
                tcell_program=rng.normal(size=60),
            )
        )
    )
definition = "synthetic programs v1; fixed feature definitions and normalization"
discovery = scl.tumor.analyze_ecosystem_covariation(
    cohorts[0],
    unit_col="patient",
    feature_cols=["tumor_program", "macrophage_program", "tcell_program"],
    feature_definition=definition,
    feature_scale="program_score",
    covariates=["inflammation", "site"],
    n_bootstrap=100,
)
# Inspect all edges and freeze the pair list BEFORE looking at validation data.
validation = scl.tumor.validate_ecosystem_covariation(
    discovery, cohorts[1], feature_definition=definition
)
for cohort, result in [("discovery", discovery), ("validation", validation)]:
    result["features"].to_csv(OUT / f"{cohort}_features.csv", index=False)
    result["edges"].to_csv(OUT / f"{cohort}_edges.csv", index=False)
    (OUT / f"{cohort}_settings.json").write_text(json.dumps(result["settings"], indent=2))
validation["comparison"].to_csv(OUT / "external_replication.csv", index=False)

# %% Independent numeric checks (no threshold selection based on significance)
expected_counts = pd.crosstab(obs["sample"], obs["cell_type"])
np.testing.assert_array_equal(
    features.pivot(index="sample", columns="cell_type", values="n_cells"), expected_counts
)
expected_means = obs.groupby(["sample", "cell_type"]).program.mean()
np.testing.assert_allclose(
    features.set_index(["sample", "cell_type"]).program.sort_index(), expected_means.sort_index()
)
assert len(clones) == 24 and clones.n_clones.eq(3).all()
assert len(joint) == 4 and len(longitudinal["effects"]) == 4
assert len(sensitivity["omissions"]) == 48
assert set(discovery["features"].patient).isdisjoint(validation["features"].patient)
assert (
    validation["comparison"]
    .query("feature1 == 'tumor_program' and feature2 == 'macrophage_program'")
    .direction_reproduced.all()
)
(OUT / "verification.json").write_text(
    json.dumps(
        dict(
            synthetic_only=True,
            cells=len(obs),
            patients=12,
            paired_samples=24,
            joint_effect_rows=len(joint),
            omission_rows=len(sensitivity["omissions"]),
            external_edges=len(validation["comparison"]),
            checks=[
                "independent_counts",
                "independent_score_means",
                "patient_sample_clone_preservation",
                "separate_abundance_state_effects",
                "disjoint_validation_units",
            ],
        ),
        indent=2,
    )
)
print("PASS sample-level research example:", OUT)
