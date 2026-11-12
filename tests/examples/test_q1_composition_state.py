"""Run the actual Q1 example and guard interactive replay/provenance boundaries."""

import json
import runpy
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest

EXAMPLE = Path(__file__).resolve().parents[2] / "examples/02_key_api/q1_composition_state.py"


def section(title):
    return EXAMPLE.read_text().split(f"# %% {title}\n", 1)[1].split("# %%", 1)[0]


LOAD = "Load the reviewed cells and inspect the sample/biological-unit map"
BUILD = "Freeze the denominator before selecting any population for display"
COMPARE = "Separate abundance and state; all finite tests share one BH family"
SENSITIVITY = "Omit whole biological units, retaining every omission and failed estimate"
EXPORT = "Export the exact source tables and specification, then draw their estimates"
RECORD = "Record execution separately from scientific validation"


def interactive_project():
    """Use the real sections in one kernel, stopping before disk export/plotting."""
    namespace = {"__file__": str(EXAMPLE)}
    source = EXAMPLE.read_text().split(f"# %% {EXPORT}\n", 1)[0]
    exec(compile(source, str(EXAMPLE), "exec"), namespace)
    return namespace


@pytest.fixture
def project(tmp_path, monkeypatch):
    rows = []
    for donor in range(6):
        for visit in range(2):
            for cell in range(12 + donor):
                rows.append({
                    "sample": f"p{donor}_v{visit}", "donor": f"p{donor}",
                    "condition": "after" if visit else "before",
                    "population": "A" if cell < 4 + visit else "B",
                    "state": donor / 10 + visit * (donor + 1) / 5 + cell / 100,
                })
    obj = ad.AnnData(np.ones((len(rows), 1)), obs=pd.DataFrame(rows))
    obj.obs_names = [f"c{i}" for i in range(len(rows))]
    input_path = tmp_path / "input.h5ad"
    obj.write_h5ad(input_path)
    spec = {
        "input_path": "input.h5ad", "question": "Synthetic Q1 contract check",
        "provenance": {
            "source": "locally generated", "assay": "synthetic cell table",
            "annotation": "planted A/B", "design_limitations": "No biological validation",
            "evidence_role": "synthetic engineering test",
            "score_definitions": {"state": "prespecified deterministic fixture formula; v1"},
        },
        "design": {
            "sample_col": "sample", "population_col": "population",
            "condition_col": "condition", "experimental_unit_col": "donor",
            "pairing_col": "donor", "method": "paired_t", "contrasts": [["before", "after"]],
            "score_keys": ["state"], "min_samples_per_condition": 3,
        },
        "features": {"min_cells": 3, "pseudocount": 0.5, "denominator": "all A/B fixture cells"},
    }
    spec_path = tmp_path / "spec.json"
    spec_path.write_text(json.dumps(spec))
    output = tmp_path / "results"
    monkeypatch.setenv("SCLUCID_Q1_SPEC", str(spec_path))
    monkeypatch.setenv("SCLUCID_Q1_OUT", str(output))
    monkeypatch.setenv("MPLBACKEND", "Agg")
    return spec_path, output, obj


def test_real_entrypoint_outputs_and_replay_guards(project):
    spec_path, output, obj = project
    namespace = runpy.run_path(str(EXAMPLE))
    record = json.loads((output / "run.json").read_text())
    assert record["execution_status"] == "COMPLETED"
    assert record["scientific_performance"] == "NOT_EVALUATED"
    assert record["design_branch"] == {
        "id": "paired_two_condition", "version": 1,
        "declaration": "legacy_method_mapping",
    }
    assert record["biological_units"] == 6 and record["samples"] == 12
    assert record["figure_pages"] and (output / "figure_legends.txt").exists()
    table = pd.read_csv(output / "population_features.csv")
    expected = pd.crosstab(obj.obs["sample"].astype(str), obj.obs["population"].astype(str))
    actual = table.pivot(index="sample", columns="population", values="n_cells")
    pd.testing.assert_frame_equal(actual, expected)
    effects = pd.read_csv(output / "abundance_state_effects.csv")
    assert len(effects) == 4 and effects.status.eq("ok").all()
    original = (output / "run.json").read_bytes()
    export = section("Export the exact source tables and specification, then draw their estimates")
    with pytest.raises(ValueError, match="Completed Q1"):
        exec(export, namespace)
    assert (output / "run.json").read_bytes() == original
    namespace["SPEC"]["features"]["pseudocount"] = 1.0
    with pytest.raises(ValueError, match="specification changed"):
        exec(section("Separate abundance and state; all finite tests share one BH family"), namespace)
    with pytest.raises(ValueError, match="specification changed"):
        exec(export, namespace)
    assert json.loads((output / "specification.json").read_text()) == json.loads(spec_path.read_text())


@pytest.mark.parametrize("problem", ["score_provenance", "unsupported_model", "false_pairing"])
def test_bad_specs_fail_before_outputs(project, problem):
    path, output, _ = project
    spec = json.loads(path.read_text())
    if problem == "score_provenance":
        spec["provenance"]["score_definitions"] = {}
    elif problem == "unsupported_model":
        spec["design"]["covariates"] = ["batch"]
    else:
        spec["design"]["method"] = "welch"
    path.write_text(json.dumps(spec))
    with pytest.raises(ValueError):
        runpy.run_path(str(EXAMPLE))
    assert not output.exists()


@pytest.mark.parametrize("branch", [
    {"id": "between_group_paired_change", "version": 1},
    {"id": "paired_two_condition", "version": 2},
    {"id": "independent_two_condition", "version": 1},
    {"id": "paired_two_condition", "version": True},
    {"id": "paired_two_condition", "version": 1, "covariates": ["batch"]},
    None,
])
def test_unsupported_branch_fails_before_reading_input(project, branch):
    path, output, _ = project
    spec = json.loads(path.read_text())
    spec["design_branch"] = branch
    spec["input_path"] = "missing_input.h5ad"
    path.write_text(json.dumps(spec))
    with pytest.raises(ValueError, match="design_branch"):
        runpy.run_path(str(EXAMPLE))
    assert not output.exists()


@pytest.mark.parametrize("method,branch", [
    ("paired_t", "paired_two_condition"),
    ("welch", "independent_two_condition"),
])
def test_explicit_branch_preserves_estimates_and_is_exported(project, method, branch):
    path, output, obj = project
    spec = json.loads(path.read_text())
    spec["design"]["method"] = method
    if method == "welch":
        spec["design"].pop("pairing_col")
        # Give the independent-design control its own synthetic donor identities.
        obj.obs["donor"] = obj.obs["sample"].astype(str)
        obj.write_h5ad(path.parent / "input.h5ad")
    path.write_text(json.dumps(spec))
    legacy = interactive_project()
    spec["design_branch"] = {"id": branch, "version": 1}
    path.write_text(json.dumps(spec))
    explicit = interactive_project()
    pd.testing.assert_frame_equal(explicit["effects"], legacy["effects"])
    explicit["plot_q1"] = lambda *args: []
    exec(section(EXPORT), explicit)
    exec(section(RECORD), explicit)
    record = json.loads((output / "run.json").read_text())
    assert record["design_branch"] == {**spec["design_branch"], "declaration": "explicit"}
    assert json.loads((output / "specification.json").read_text()) == spec
    assert branch in (output / "figure_legends.txt").read_text()


def test_interactive_rebuild_cannot_export_previous_effects(project):
    _, output, _ = project
    namespace = interactive_project()
    old_effects = namespace["effects"].copy()
    namespace["SPEC"]["features"]["pseudocount"] = 1.0
    exec(section(LOAD), namespace)
    exec(section(BUILD), namespace)
    pd.testing.assert_frame_equal(namespace["effects"], old_effects)
    with pytest.raises(ValueError, match="effects are missing or changed"):
        exec(section(EXPORT), namespace)
    assert not list(output.iterdir())
    exec(section(COMPARE), namespace)
    with pytest.raises(ValueError, match="sensitivity is missing or changed"):
        exec(section(EXPORT), namespace)
    exec(section(SENSITIVITY), namespace)
    namespace["require_current_results"]()


@pytest.mark.parametrize("changed", ["observations", "features", "effects", "sensitivity"])
def test_interactive_changed_values_are_not_exported(project, changed):
    _, output, _ = project
    namespace = interactive_project()
    if changed == "observations":
        namespace["adata"].obs.loc["c0", "state"] += 5
    elif changed == "sensitivity":
        namespace["sensitivity"]["omissions"].loc[0, "difference"] += 5
    else:
        table = namespace[changed]
        column = "state" if changed == "features" else "difference"
        table.loc[0, column] += 5
    with pytest.raises(ValueError, match="changed"):
        exec(section(EXPORT), namespace)
    assert not list(output.iterdir())


def test_spec_file_replacement_is_not_recorded_as_executed_input(project):
    path, output, _ = project
    namespace = interactive_project()
    spec = json.loads(path.read_text())
    spec["question"] = "A different question not executed in this kernel"
    path.write_text(json.dumps(spec))
    with pytest.raises(ValueError, match="specification file changed"):
        exec(section(EXPORT), namespace)
    assert not list(output.iterdir())


def test_input_file_replacement_requires_reload(project):
    _, output, obj = project
    namespace = interactive_project()
    obj.obs.loc["c0", "state"] += 5
    obj.write_h5ad(namespace["input_path"])
    with pytest.raises(ValueError, match="input file changed"):
        exec(section(EXPORT), namespace)
    assert not list(output.iterdir())


def test_completion_requires_this_export_and_unchanged_output_files(project):
    _, output, _ = project
    namespace = interactive_project()
    with pytest.raises(ValueError, match="outputs are missing or changed"):
        exec(section(RECORD), namespace)
    # Plot export is exercised by the full-entrypoint test; isolate file binding here.
    namespace["plot_q1"] = lambda *args: []
    exec(section(EXPORT), namespace)
    results_path = output / "abundance_state_effects.csv"
    results_path.write_text(results_path.read_text() + "\n")
    with pytest.raises(ValueError, match="outputs are missing or changed"):
        exec(section(RECORD), namespace)
    assert not (output / "run.json").exists()
    exec(section(EXPORT), namespace)
    namespace["samples"] = namespace["samples"].iloc[:1]
    exec(section(RECORD), namespace)
    record = json.loads((output / "run.json").read_text())
    assert record["execution_status"] == "COMPLETED"
    assert record["samples"] == 12 and record["biological_units"] == 6


def test_new_output_directory_does_not_reuse_old_export(project, tmp_path):
    _, _, _ = project
    namespace = interactive_project()
    namespace["plot_q1"] = lambda *args: []
    exec(section(EXPORT), namespace)
    namespace["OUT"] = tmp_path / "another_run"
    namespace["OUT"].mkdir()
    with pytest.raises(ValueError, match="outputs are missing or changed"):
        exec(section(RECORD), namespace)
    assert not list(namespace["OUT"].iterdir())
