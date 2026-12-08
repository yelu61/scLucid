"""A real Q03-only DAG must run without fabricating state measurements."""

import json
from copy import deepcopy
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from scLucid.analysis.composition import build_composition_features, compare_composition_features
from scLucid.research import get_catalog, plan_research, read_task_output, run_research
from scLucid.research.adapters import _adapter
from scLucid.research.composition_adapters import composition_adapters


@pytest.fixture
def composition_study(tmp_path):
    rows = []
    for sample, n_a in enumerate([0, 2, 3, 5, 7, 8]):
        for cell in range(10):
            rows.append(
                dict(
                    sample=f"s{sample}",
                    patient=f"p{sample}",
                    condition="A" if sample < 3 else "B",
                    population="X" if cell < n_a else "Y",
                )
            )
    data = ad.AnnData(
        np.ones((len(rows), 2)),
        obs=pd.DataFrame(rows, index=[f"c{i}" for i in range(len(rows))]),
    )
    path = tmp_path / "cells.h5ad"
    data.write_h5ad(path)
    review = dict(
        status="accepted_with_limits",
        evidence="Synthetic sample/identity review",
        limitations=["Engineering fixture; scientific validation absent"],
    )
    spec = dict(
        schema_version="research-v0.2",
        catalog_version="rq-v2-draft",
        research=dict(
            entry="R02",
            question="Which captured-cell compositions differ across conditions?",
            intended_use="descriptive_association",
            alternatives=["Differential cell recovery"],
            unanswered=["Tissue abundance"],
            requires_malignancy=False,
        ),
        inputs=dict(
            cells=dict(
                path=str(path),
                kind="h5ad",
                provenance=dict(source="synthetic", evidence_role="engineering"),
            )
        ),
        tasks=[
            dict(
                id="features",
                adapter="composition_features",
                question_ids=["Q03"],
                inputs=dict(data=dict(input="cells")),
                parameters=dict(
                    sample_col="sample",
                    population_col="population",
                    metadata_cols=["patient", "condition"],
                    pseudocount=0.5,
                    denominator="all captured synthetic cells",
                ),
                review=deepcopy(review),
            ),
            dict(
                id="effects",
                adapter="composition_comparison",
                question_ids=["Q03"],
                inputs=dict(table=dict(task="features", output="table")),
                parameters=dict(
                    sample_col="sample",
                    population_col="population",
                    condition_col="condition",
                    contrasts=[["A", "B"]],
                    experimental_unit_col="patient",
                    method="welch",
                    min_samples_per_condition=3,
                ),
                review=deepcopy(review),
            ),
        ],
    )
    return spec, tmp_path / "store", data


def test_adapter_contract_is_q03_only_and_obs_only():
    adapters = composition_adapters(_adapter)
    assert adapters["composition_features"].obs_only
    for adapter in adapters.values():
        assert adapter.questions == ("Q03",)
        assert "score_keys" not in adapter.required_parameters
        assert adapter.outputs == {"table": "table"}
    catalog = get_catalog()
    assert "composition_features" in catalog["questions"]["Q03"]["adapters"]
    assert "composition_comparison" not in catalog["questions"]["Q06"]["adapters"]


def test_real_q03_dag_matches_functions_preserves_zeros_and_reuses_nodes(composition_study):
    spec, root, data = composition_study
    original = deepcopy(spec)
    source = Path(spec["inputs"]["cells"]["path"]).read_bytes()
    assert plan_research(spec, root)["eligible"]
    assert not root.exists()
    first = run_research(spec, root)
    assert spec == original
    assert first["execution_status"] == "COMPLETED"
    assert first["scientific_validation"] == "NOT_EVALUATED"
    expected_features = build_composition_features(data, **spec["tasks"][0]["parameters"])
    expected = compare_composition_features(expected_features, **spec["tasks"][1]["parameters"])
    features = read_task_output(root, first["run_id"], "features", "table")
    effects = read_task_output(root, first["run_id"], "effects", "table")
    pd.testing.assert_frame_equal(features, expected_features)
    pd.testing.assert_frame_equal(effects, expected)
    assert len(features) == 12 and features.n_cells.eq(0).sum() == 1
    assert effects.score.eq("abundance_clr").all()
    assert effects.n_units_condition1.eq(3).all()
    assert not any("state" in column for column in features.columns)
    assert all(task["question_ids"] == ["Q03"] for task in first["tasks"].values())
    second = run_research(spec, root)
    assert all(node["reused"] for node in second["nodes"].values())
    assert Path(spec["inputs"]["cells"]["path"]).read_bytes() == source
    assert not list(root.rglob("*.h5ad"))


@pytest.mark.parametrize(
    "fault", ["score", "q06", "unit", "denominator", "pseudocount", "metadata"]
)
def test_q03_plan_requires_explicit_contract_without_q06_relabeling(composition_study, fault):
    spec, root, _ = composition_study
    if fault == "score":
        spec["tasks"][0]["parameters"]["score_keys"] = ["invented"]
    elif fault == "q06":
        spec["tasks"][0]["question_ids"].append("Q06")
    elif fault == "unit":
        spec["tasks"][1]["parameters"]["experimental_unit_col"] = None
    else:
        key = "metadata_cols" if fault == "metadata" else fault
        del spec["tasks"][0]["parameters"][key]
    assert not plan_research(spec, root)["eligible"]
    assert not root.exists()


def test_repeated_units_fail_runtime_with_completed_features_retained(composition_study):
    spec, root, data = composition_study
    data.obs.loc[data.obs["sample"].eq("s1"), "patient"] = "p0"
    data.write_h5ad(spec["inputs"]["cells"]["path"])
    with pytest.raises(ValueError, match="Repeated experimental units"):
        run_research(spec, root)
    record = json.loads(next(root.glob("runs/*/run.json")).read_text())
    assert record["execution_status"] == "FAILED"
    assert "features" in record["nodes"]
    assert record["tasks"]["effects"]["status"] == "FAILED"
