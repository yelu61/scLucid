"""Frozen application contracts; synthetic cases are engineering checks only."""
import json

import numpy as np
import pandas as pd
import pytest

from validation.analysis import run_q1_gse236581 as runner


def cohort():
    rows, samples = [], []
    for patient in range(4):
        for visit, condition in enumerate(["Pre", "Post"]):
            sample = f"CRC{patient:02d}-{condition}"
            total = 0
            for population, label in enumerate(runner.POPULATIONS):
                count = 25 + population + patient + visit * (population + patient)
                if patient == 0 and visit == 0 and label == "T":
                    count = 3  # low state coverage; abundance must retain this sample
                for cell in range(count):
                    rows.append(dict(cell_id=f"{sample}_{label}_{cell}", Ident=sample,
                                     Patient=f"P{patient}", Tissue="Tumor", condition=condition,
                                     MajorCellType=label))
                total += count
            samples.append({"Ident": sample, "Patient": f"P{patient}", "Tissue": "Tumor",
                            "treatment stage": condition, "n_cells": total})
    cells = pd.DataFrame(rows).set_index("cell_id")
    candidates = pd.DataFrame(samples)
    design = dict(population_universe=runner.POPULATIONS,
                  included_patient_ids=sorted(candidates.Patient.unique()),
                  n_patients=4, n_samples=8, n_cells=len(cells))
    return cells, candidates, design


def test_full_abundance_grid_and_coverage_do_not_remove_low_state_pairs():
    cells, candidates, design = cohort()
    selected = runner.select_cohort(cells, candidates, design)
    frame = runner.build_composition(selected, candidates)
    effects, reference, loo = runner.analyze(frame, "abundance_clr")
    assert len(frame) == 48 and effects.n_pairs.eq(4).all()
    assert len(reference) == 6 and len(loo["omissions"]) == 24
    coverage = runner.coverage_table(frame)
    assert not coverage.query("Patient == 'P0' and MajorCellType == 'T'").eligible_pair.any()
    assert effects.loc[effects.group.eq("T"), "n_pairs"].item() == 4
    assert frame.groupby("Ident").proportion.sum().eq(1).all()


@pytest.mark.parametrize("problem", ["patient", "stage", "cell_count", "population"])
def test_source_identity_failures_are_not_silently_fixed(problem):
    cells, candidates, design = cohort()
    if problem == "patient":
        cells.iloc[0, cells.columns.get_loc("Patient")] = "wrong"
    elif problem == "stage":
        candidates.loc[0, "treatment stage"] = "Post"
    elif problem == "cell_count":
        candidates.loc[0, "n_cells"] += 1
    else:
        cells.iloc[0, cells.columns.get_loc("MajorCellType")] = "unknown"
    with pytest.raises(ValueError):
        runner.select_cohort(cells, candidates, design)


def test_state_missing_pairs_and_nonestimable_results_remain_recorded():
    cells, candidates, _ = cohort()
    frame = runner.build_composition(cells, candidates)
    state = frame.loc[frame.MajorCellType.eq("T")].copy()
    state[runner.SCORE] = [0.1, 0.3, 0.2, 0.5, 0.3, 0.8, 0.4, 0.8]
    state.loc[state.n_cells.lt(20), runner.SCORE] = np.nan
    effects, _, loo = runner.analyze(state, runner.SCORE)
    assert effects.n_pairs.item() == 3
    assert effects.n_unpaired_condition2.item() == 1
    assert effects.q_value.item() == effects.p_value.item()
    assert loo["omissions"].status.eq("insufficient_pairs").sum() == 3
    # The low-coverage descriptive mean is retained by the aggregator before inference masking.
    t_cells = cells.loc[cells.MajorCellType.eq("T")].copy()
    t_cells[runner.SCORE] = 1.25
    means = runner.scl.al.summarize_sample_scores(
        runner.ad.AnnData(obs=t_cells), [runner.SCORE], sample_col="Ident",
        groupby="MajorCellType", min_cells=20)
    low = means.loc[means.n_cells.lt(20)].iloc[0]
    assert not low.eligible and low[runner.SCORE] == 1.25


def test_independent_reference_detects_corrupt_effect_and_wrong_bh_family():
    cells, candidates, _ = cohort()
    frame = runner.build_composition(cells, candidates)
    effects, _, _ = runner.analyze(frame, "abundance_clr")
    altered = effects.copy()
    altered.loc[0, "difference"] += 0.1
    with pytest.raises(AssertionError):
        runner.independent_verify(frame, altered, "abundance_clr")
    altered = effects.copy()
    altered["q_value"] = 0.5
    with pytest.raises(AssertionError):
        runner.independent_verify(frame, altered, "abundance_clr")


def expression_fixture(tmp_path):
    cells, _, _ = cohort()
    values = cells.copy()
    values["full_gene_library_UMI"] = 1000
    for gene, count in [("GZMA", 2), ("PRF1", 5)]:
        values[f"{gene}_raw_UMI"] = count
        values[f"{gene}_log1p"] = np.log1p(count * 10)
    values[runner.SCORE] = np.where(values.MajorCellType.eq("T"),
                                   (values.GZMA_log1p + values.PRF1_log1p) / 2, np.nan)
    path = tmp_path / "scores.csv.gz"
    values.to_csv(path)
    sources = {key: {"sha256": key} for key in
               ["cell_metadata", "study_design", "sample_candidates", "expression_spec"]}
    manifest = dict(status="PASS", checks={"full_counts_validated": True}, sources=sources,
                    outputs={"cell_scores": runner.file_record(path)})
    manifest_path = tmp_path / "preparation.json"
    manifest_path.write_text(json.dumps(manifest))
    return cells, values, path, manifest_path, manifest, sources


def test_expression_requires_matched_manifest_and_independent_score_arithmetic(tmp_path):
    cells, values, path, manifest_path, manifest, sources = expression_fixture(tmp_path)
    actual = runner.read_expression(path, manifest_path, sources, cells)
    assert len(actual) == len(cells)
    values.loc[values.MajorCellType.eq("T"), runner.SCORE] += 0.1
    values.to_csv(path)
    with pytest.raises(ValueError, match="manifest"):
        runner.read_expression(path, manifest_path, sources, cells)
    manifest["outputs"]["cell_scores"] = runner.file_record(path)
    manifest_path.write_text(json.dumps(manifest))
    with pytest.raises(AssertionError):
        runner.read_expression(path, manifest_path, sources, cells)


def test_expression_does_not_accept_partial_count_validation(tmp_path):
    cells, _, path, manifest_path, manifest, sources = expression_fixture(tmp_path)
    manifest["checks"]["full_counts_validated"] = False
    manifest_path.write_text(json.dumps(manifest))
    with pytest.raises(ValueError, match="complete counts validation"):
        runner.read_expression(path, manifest_path, sources, cells)


def test_existing_output_is_preserved(tmp_path):
    marker = tmp_path / "keep.txt"
    marker.write_text("existing result")
    with pytest.raises(FileExistsError):
        runner.run(None, None, None, None, tmp_path)
    assert marker.read_text() == "existing result"


def test_plot_keeps_finite_unmatched_state_observations(tmp_path, monkeypatch):
    from matplotlib.figure import Figure

    cells, candidates, _ = cohort()
    composition = runner.build_composition(cells, candidates)
    effects, _, _ = runner.analyze(composition, "abundance_clr")
    state = composition.loc[composition.MajorCellType.eq("T")].copy()
    state[runner.SCORE] = np.arange(len(state), dtype=float) / 10
    state.loc[state.n_cells.lt(20), runner.SCORE] = np.nan
    state_effects, _, _ = runner.analyze(state, runner.SCORE)
    figures = []

    def inspect(figure, *args, **kwargs):
        if figure not in figures:
            figures.append(figure)

    monkeypatch.setattr(Figure, "savefig", inspect)
    runner.plot_results(tmp_path, composition, effects, state, state_effects)
    observed_axis = figures[1].axes[1]
    assert len(observed_axis.lines) == 3  # only three complete pairs connected
    assert [len(points.get_offsets()) for points in observed_axis.collections] == [3, 4]


def test_composition_only_execution_remains_partial(tmp_path, monkeypatch):
    cells, candidates, design = cohort()
    metadata = tmp_path / "cells.txt.gz"
    samples = tmp_path / "samples.tsv"
    design_path = tmp_path / "design.json"
    spec_path = tmp_path / "spec.json"
    cells.to_csv(metadata, sep=" ")
    candidates.to_csv(samples, sep="\t", index=False)
    design_path.write_text(json.dumps(design))
    spec_path.write_text(json.dumps(dict(population="T", score_key=runner.SCORE,
                                        genes=["GZMA", "PRF1"], primary_min_cells=20,
                                        sensitivity_min_cells=50, min_complete_pairs=3)))
    monkeypatch.setattr(runner, "plot_results", lambda *args: None)
    result = runner.run(metadata, samples, design_path, spec_path, tmp_path / "results")
    assert result["status"] == "PARTIAL_WAITING_EXPRESSION"
    assert result["state_rows"] == 0
    assert not (tmp_path / "results" / "T_state_effects.csv").exists()
