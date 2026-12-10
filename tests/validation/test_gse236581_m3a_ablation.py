"""Exercise the gate and the three analysis axes on local synthetic inputs."""

import json
import shutil
import sys

import numpy as np
import pandas as pd
import pytest

from scLucid.research import (
    InputRegistry,
    read_research_review,
    read_research_run,
    read_task_output,
)
from scLucid.research.store import file_record, write_json
from scLucid.utils._table_io import write_table
from validation.analysis import run_gse236581_m3a_ablation as ablation
from validation.analysis import run_paired_pseudobulk_de_benchmark as calibration


def test_no_go_prevents_development_access(tmp_path, monkeypatch):
    records = []
    for scenario in calibration.SCENARIOS:
        for n in calibration.DEFAULT_PATIENTS:
            for method in (*calibration.PAIRED, calibration.REFERENCE):
                ref = method == calibration.REFERENCE
                records.append(
                    {
                        "scenario": scenario,
                        "n_patients": n,
                        "scenario_id": f"{scenario}_n{n}",
                        "backend": method,
                        "role": calibration.INVALID if ref else "PAIRED",
                        "status": "estimated",
                        "empirical_fdr": 0.8 if ref else 0.08,
                        "n_planned": 30,
                        "n_evaluable": 30,
                        "mc_ci_low": 0.03,
                        "mc_ci_high": 0.15,
                    }
                )
    gate = calibration._gate(records)
    artifacts = {}
    for key, name in (
        ("replicates", "replicates.csv"),
        ("genes", "gene_results.csv.gz"),
        ("report", "report.md"),
    ):
        p = tmp_path / name
        p.write_text("Stub with checksum for gate unit test\n")
        artifacts[key] = file_record(p)["sha256"]
    src = tmp_path / "summary.json"
    summary = {
        "schema_version": "paired_pseudobulk_de_benchmark_v1",
        "data_role": "engineering_simulation",
        "scientific_validation": "NOT_EVALUATED",
        "status": "complete",
        "metrics": {"alpha": 0.05},
        "c1_gate": gate,
        "summary": records,
        "artifact_sha256": artifacts,
        "simulation": {"null_replicates": 30, "mixed_replicates": 30},
    }
    write_json(src, summary)
    target = tmp_path / "blocked"

    def open_cohort():
        pytest.fail("The NO_GO path reached the cohort")

    monkeypatch.setattr(ablation, "load_development_cohort", open_cohort)
    monkeypatch.setattr(sys, "argv", ["m3a", "--c1-summary", str(src), "--output-dir", str(target)])
    assert ablation.main() == 3
    assert {file.name for file in target.iterdir()} == {"preflight.json", "week3_go_nogo_memo.md"}
    assert json.loads((target / "preflight.json").read_text())["m3a_data_access"] == "BLOCKED"
    summary["c1_gate"]["status"] = "PASS"
    write_json(src, summary)
    with pytest.raises(ValueError, match="recomputation"):
        ablation.review_c1(src)


def test_gene_overlap_includes_effect_cut_and_undefined_denominators():
    a = pd.DataFrame(
        {"logfoldchanges": [0.5, -0.6, 0.499, 0.7], "pvals_adj": [0.05, 0.04, 0.04, 0.03]},
        index=["shared", "opposite", "below_effect", "omitted"],
    )
    b = pd.DataFrame(
        {"logfoldchanges": [0.6, 0.8, 0.6], "pvals_adj": [0.05, 0.04, 0.51]},
        index=["shared", "opposite", "below_effect"],
    )
    measured = ablation.pairwise(a, b)
    assert measured["jaccard"] == 1
    assert measured["native_deg_a"] == 3
    assert measured["same_sign_shared_deg"] == 1
    assert measured["retained_a_deg_same_sign"] == pytest.approx(1 / 3)
    assert ablation.pairwise(a.iloc[0:0], b.iloc[0:0])["jaccard"] is None


def _fixture(root):
    root.mkdir()
    rng = np.random.default_rng(46)
    genes = [f"gene_{i:03}" for i in range(100)]
    n_pairs = 6
    samples = [f"spec_{i}" for i in range(2 * n_pairs)]
    metadata = pd.DataFrame(
        {
            "Patient": np.repeat([f"p{i}" for i in range(n_pairs)], 2),
            "condition": ["Pre", "Post"] * n_pairs,
        },
        index=pd.Index(samples, name="Ident"),
    )
    base_rate = rng.lognormal(0.5, 0.55, len(genes))
    condition_effect = np.ones(len(genes))
    condition_effect[:10] = 4.5
    condition_effect[10:20] = 0.2
    layout = {
        "CD4": [25, 64, 66, 57, 65, 63, 80, 72, 58, 67, 61, 70],
        "CD8": [10, 54, 39, 46, 46, 47, 54, 50, 56, 62, 49, 44],
        "Treg": [4, 9, 0, 11, 26, 23, 29, 31, 9, 8, 9, 8],
    }
    obs = []

    def save(name, counts, n_cells):
        directory = root / name
        directory.mkdir()
        tbl = pd.DataFrame(counts, index=pd.Index(samples, name="specimen"), columns=genes)
        meta = metadata.assign(n_cells=n_cells, library_size=tbl.sum(axis=1).to_numpy())
        write_table(directory / "counts.json", tbl)
        write_table(directory / "metadata.json", meta.reset_index())
        manifest = directory / "verification.json"
        write_json(manifest, {"data_role": "engineering_simulation"})
        return ablation.Population(tbl, meta, directory, manifest)

    strata = {}
    for name, n_cells in layout.items():
        specimen_rate = np.tile(base_rate, (len(samples), 1))
        specimen_rate[1::2] *= condition_effect
        specimen_rate *= rng.lognormal(0, 0.18, specimen_rate.shape)
        cumulated = rng.poisson(specimen_rate * np.asarray(n_cells)[:, None])
        strata[name] = save(name, cumulated, n_cells)
        for specimen, n in zip(samples, n_cells, strict=True):
            obs.extend(
                (
                    specimen,
                    metadata.loc[specimen, "Patient"],
                    metadata.loc[specimen, "condition"],
                    name,
                    f"{name}_fine_{i % 2}",
                )
                for i in range(n)
            )
    all_t = save(
        "all_T",
        sum(p.counts.to_numpy() for p in strata.values()),
        np.sum(list(layout.values()), axis=0),
    )
    cells = pd.DataFrame(obs, columns=["Ident", "Patient", "condition", "coarse", "fine"])
    cells.index = pd.Index([f"cell_{i}" for i in range(len(cells))])
    collection = root / "synthetic_terms.json"
    write_json(
        collection,
        {
            "collection_id": "synthetic-fixed-v1",
            "gene_sets": {
                "Expected_up": genes[:10],
                "Expected_down": genes[10:20],
                "Other": genes[-20:],
            },
        },
    )
    audit = root / "partition.json"
    write_json(audit, {"data_role": "engineering_simulation"})
    return ablation.Cohort(
        all_t, strata, cells, collection, (all_t.manifest, audit), "engineering_simulation"
    )


def test_synthetic_full_workflow(tmp_path):
    pytest.importorskip("pydeseq2")
    rscript = shutil.which("Rscript")
    if rscript is None:
        pytest.skip("Four-backend integration requires Rscript")
    for method, signature in calibration._r_identities(rscript).items():
        if "error" in signature:
            pytest.skip(f"Four-backend integration requires {method}")
    case = _fixture(tmp_path / "synthetic_inputs")
    output = tmp_path / "engineering_simulation"
    output.mkdir()
    cfg = {m: calibration._config(m, rscript).model_dump(mode="json") for m in calibration.PAIRED}
    result = ablation.execute_ablation(case, cfg, output)
    assert result["data_role"] == "engineering_simulation"
    assert result["analysis_status"] == "REVIEW_REQUIRED"
    assert result["common_primary_finite_genes"] == 100
    assert len(result["bundles"]) == 4
    assert len(result["coverage_sensitivity"]) == 4
    for row in result["coverage_sensitivity"]:
        assert (row["pairs_20"], row["pairs_50"], row["lost_patients"]) == (6, 5, "p0")
    comp = pd.read_csv(output / "q03_coarse_features.csv")
    assert len(comp) == 36
    assert len(comp.loc[comp.n_cells.eq(0)]) == 1
    assert len(pd.read_csv(output / "backend_pairwise.csv")) == 6
    assert any(
        r["stage"] == "all_T_20" and r["significant_terms"] > 0 for r in result["hallmark_summary"]
    )
    de = pd.read_csv(output / "de_summary.csv")
    assert de.loc[de.branch.eq("Treg_20"), "status"].eq("not_estimable").all()
    assert de.loc[de.branch.eq("CD8_20"), "n_pairs"].eq(5).all()
    matched = pd.read_csv(output / "stratum_comparison.csv")
    assert matched.loc[matched.group.eq("CD8"), "all_T_branch"].eq("matched_all_T_1").all()
    assert result["mixture_decomposition"]["patient_ids"] == ["p2", "p3"]
    assert result["runs"]["all_T_50"]["edger_qlf"]["nodes"]["clr_coarse"]["reused"]
    record = read_research_review(output / "review_edger_qlf")
    assert len(record["figures"]) >= 2
    assert record["figures"][0]["evidence"]["row_positions"] == [0, 1, 2]
    store = output / "store"
    runs = {
        m: read_research_run(store, result["runs"]["all_T_20"][m]["run_id"])
        for m in calibration.PAIRED
    }
    models = {
        m: (
            read_task_output(store, run["run_id"], "de", "table"),
            read_task_output(store, run["run_id"], "de", "design"),
        )
        for m, run in runs.items()
    }
    finite = {m: ablation.finite_table(table) for m, (table, _) in models.items()}
    # Inject a synthetic method-specific missing test in the sensitivity input.
    finite["deseq2"] = finite["deseq2"].drop(index="gene_099")
    matched = output / "unequal_background_fixture"
    matched.mkdir()
    collection = (
        runs["edger_qlf"]["specification"]["inputs"]["collection"],
        "synthetic-fixed-v1",
    )
    ora = ablation.matched_ora(
        InputRegistry(store), case, matched, store, runs, finite, models, collection
    )
    assert len(ora) == 8
    assert {item["background_genes"] for item in ora} == {99}
    assert "gene_099" not in json.loads((matched / "joint_finite_background.json").read_text())
