"""The Python construction surface must preserve the existing v0.2 contract."""

import json
import runpy
from copy import deepcopy
from pathlib import Path

import pandas as pd
import pytest

from scLucid.research import (
    ResearchSpecBuilder,
    build_r04_paired_spec,
    plan_method_competition,
    plan_research,
    read_task_output,
    run_research,
)
from scLucid.utils._table_io import write_table

EXAMPLES = Path(__file__).resolve().parents[2] / "examples/02_key_api"


def _assert_equivalent(manual, built, store):
    assert built == json.loads(json.dumps(built, allow_nan=False)) == manual
    plan = plan_research(manual, store)
    assert plan["eligible"] and plan_research(built, store) == plan
    assert not store.exists()
    first, second = run_research(manual, store), run_research(built, store)
    assert first["run_id"] != second["run_id"]
    assert first["eligibility"] == second["eligibility"] == plan
    assert first["scientific_validation"] == second["scientific_validation"] == "NOT_EVALUATED"
    assert first["nodes"].keys() == second["nodes"].keys() == set(plan["order"])
    for name, node in first["nodes"].items():
        assert not node["reused"]
        assert second["nodes"][name] == {**node, "reused": True}
        assert first["tasks"][name]["outputs"] == second["tasks"][name]["outputs"]
    return second


def test_original_expression_example_reuses_every_node(tmp_path):
    example = runpy.run_path(str(EXAMPLES / "research_expression.py"))
    cells, collection = tmp_path / "cells.h5ad", tmp_path / "sets.json"
    example["synthetic_data"]().write_h5ad(cells)
    collection.write_text(
        json.dumps({"collection_id": "synthetic-axes-v1", "gene_sets": {"axis": ["G0", "G1"]}})
    )
    manual = example["specification"](cells, collection)
    de, ora = manual["tasks"]
    builder = (
        ResearchSpecBuilder(**manual["research"])
        .add_input("cells", **manual["inputs"]["cells"])
        .add_input("collection", **manual["inputs"]["collection"])
        .add_task(
            "de",
            "pseudobulk_de",
            inputs={"data": "cells"},
            parameters=de["parameters"],
            review=de["review"],
        )
        .add_task(
            "enrichment",
            "de_enrichment",
            inputs={"table": "de.table", "design": "de.design", "collection": "collection"},
            parameters=ora["parameters"],
            review=ora["review"],
        )
    )
    _assert_equivalent(manual, builder.build(), tmp_path / "store")


def test_unchanged_candidate_workflow_in_competition(tmp_path):
    example = runpy.run_path(str(EXAMPLES / "research_method_competition.py"))
    spec = example["prepare_inputs"](tmp_path / "demo")["initial"]
    store = tmp_path / "store"
    plan = plan_method_competition(spec, store)
    assert plan["eligible"]
    for candidate in spec["candidates"]:
        workflow = candidate["workflow"]
        if workflow is None:
            continue
        (task,) = workflow["tasks"]
        builder = ResearchSpecBuilder(**workflow["research"])
        builder.add_input("cells", **workflow["inputs"]["cells"])
        builder.add_task(
            "summary",
            "sample_summary",
            inputs=task["inputs"],
            parameters=task["parameters"],
            review=task["review"],
        )
        candidate["workflow"] = builder.build()
        assert candidate["workflow"] == workflow
    assert plan_method_competition(spec, store) == plan
    assert not store.exists()


@pytest.fixture
def paired(tmp_path):
    # Construction is also exercised before any of these paths exist.
    reviews = {
        name: dict(
            status="accepted_with_limits",
            evidence=f"Synthetic review of {name}",
            limitations=["Engineering fixture only"],
        )
        for name in (
            "composition",
            "composition_effects",
            "state",
            "state_effects",
            "de",
            "enrichment",
        )
    }
    for name in ("state", "state_effects"):
        reviews[name]["measurement"] = dict(
            definition="fixed_score v1, synthetic obs",
            origin="external_fixed",
            evaluation_role="development",
        )
    return dict(
        question="Which paired changes are observed?",
        intended_use="descriptive_association",
        alternatives=["Sampling variation"],
        unanswered=["Response × Time", "Causality"],
        requires_malignancy=False,
        inputs={
            name: dict(
                path=str(tmp_path / filename),
                kind=kind,
                provenance=dict(source="Synthetic v1", evidence_role="engineering"),
            )
            for name, filename, kind in [
                ("cells", "cells.h5ad", "h5ad"),
                ("collection", "sets.json", "json"),
            ]
        },
        reviews=reviews,
        sample_col="sample",
        experimental_unit_col="patient",
        condition_col="condition",
        contrasts=[["before", "after"]],
        min_samples_per_condition=3,
        population_col="population",
        denominator="All synthetic cells",
        pseudocount=0.5,
        score_keys=["fixed_score"],
        score_min_cells=2,
        de_config=dict(
            method="linear_model_logcpm",
            layer="counts",
            min_cells_per_sample=2,
            min_counts=0,
            robust_cov_type="nonrobust",
            pseudocount=0.5,
        ),
        enrichment=dict(
            group="all",
            collection_id="axes-v1",
            direction="both",
            q_column="pvals_adj",
            q_threshold=0.05,
            min_abs_effect=0.5,
            min_set_size=1,
            max_set_size=50,
        ),
    )


@pytest.mark.parametrize("aggregated", [False, True])
@pytest.mark.parametrize("scores", [False, True])
def test_r04_matches_explicit_paired_graph_and_cache(paired, tmp_path, aggregated, scores):
    data = runpy.run_path(str(EXAMPLES / "research_workflow.py"))["synthetic_data"]()
    data.write_h5ad(tmp_path / "cells.h5ad")
    (tmp_path / "sets.json").write_text(
        json.dumps({"collection_id": "axes-v1", "gene_sets": {"axis": ["GENE_A", "GENE_B"]}})
    )
    if aggregated:
        counts = (
            pd.DataFrame(data.layers["counts"], columns=data.var_names)
            .groupby(data.obs["sample"].to_numpy())
            .sum()
        )
        metadata = (
            data.obs.groupby("sample", observed=True)
            .agg(
                patient=("patient", "first"),
                condition=("condition", "first"),
                n_cells=("patient", "size"),
            )
            .reset_index()
        )
        for name, table in [("counts", counts), ("metadata", metadata)]:
            path = tmp_path / f"{name}.json"
            write_table(path, table)
            paired["inputs"][name] = dict(
                path=str(path),
                kind="table",
                provenance=dict(source="Raw sums", evidence_role="test"),
            )
        paired["de_config"]["layer"] = None
    reviews = paired["reviews"]
    if not scores:
        for key in ("score_keys", "score_min_cells"):
            del paired[key]
        for key in ("state", "state_effects"):
            del reviews[key]

    # Independent, expanded v0.2 declarations with the original port and parameter names.
    research = {
        key: paired[key]
        for key in ("question", "intended_use", "alternatives", "unanswered", "requires_malignancy")
    }
    comparison = dict(
        sample_col="sample",
        condition_col="condition",
        experimental_unit_col="patient",
        pairing_col="patient",
        method="paired_t",
        contrasts=[["before", "after"]],
        min_samples_per_condition=3,
    )
    tasks = [
        dict(
            id="composition",
            adapter="composition_features",
            question_ids=["Q03"],
            inputs={"data": {"input": "cells"}},
            review=reviews["composition"],
            parameters=dict(
                sample_col="sample",
                population_col="population",
                metadata_cols=["patient", "condition"],
                pseudocount=0.5,
                denominator="All synthetic cells",
            ),
        ),
        dict(
            id="composition_effects",
            adapter="composition_comparison",
            question_ids=["Q03"],
            inputs={"table": {"task": "composition", "output": "table"}},
            parameters=dict(comparison, population_col="population"),
            review=reviews["composition_effects"],
        ),
    ]
    if scores:
        tasks += [
            dict(
                id="state",
                adapter="sample_summary",
                question_ids=["Q06"],
                inputs={"data": {"input": "cells"}},
                review=reviews["state"],
                parameters=dict(
                    sample_col="sample",
                    groupby="population",
                    metadata_cols=["patient", "condition"],
                    score_keys=["fixed_score"],
                    min_cells=2,
                ),
            ),
            dict(
                id="state_effects",
                adapter="score_comparison",
                question_ids=["Q06"],
                inputs={"table": {"task": "state", "output": "table"}},
                parameters=dict(comparison, groupby="population", score_keys=["fixed_score"]),
                review=reviews["state_effects"],
            ),
        ]
    config = dict(
        paired["de_config"],
        sample_col="sample",
        condition_key="condition",
        experimental_unit_col="patient",
        block_col="patient",
        contrasts=[["before", "after"]],
        min_samples_per_condition=3,
        use_raw=False,
        fallback_to_cell_level=False,
    )
    tasks += [
        dict(
            id="de",
            adapter="pseudobulk_de_from_counts" if aggregated else "pseudobulk_de",
            question_ids=["Q04"],
            review=reviews["de"],
            parameters={"config": config},
            inputs={"counts": {"input": "counts"}, "metadata": {"input": "metadata"}}
            if aggregated
            else {"data": {"input": "cells"}},
        ),
        dict(
            id="enrichment",
            adapter="de_enrichment",
            question_ids=["Q07"],
            inputs={
                "table": {"task": "de", "output": "table"},
                "design": {"task": "de", "output": "design"},
                "collection": {"input": "collection"},
            },
            parameters=dict(paired["enrichment"], condition1="before", condition2="after"),
            review=reviews["enrichment"],
        ),
    ]
    manual = dict(
        schema_version="research-v0.2",
        catalog_version="rq-v2-draft",
        research=dict(research, entry="R04"),
        inputs=paired["inputs"],
        tasks=tasks,
    )
    store = tmp_path / "store"
    run = _assert_equivalent(manual, build_r04_paired_spec(**paired), store)
    definition = read_task_output(store, run["run_id"], "enrichment", "definition")
    assert set(definition["background"]) == set(data.var_names)


@pytest.mark.parametrize(
    "field",
    [
        "question",
        "intended_use",
        "alternatives",
        "unanswered",
        "requires_malignancy",
        "sample_col",
        "experimental_unit_col",
        "condition_col",
        "contrasts",
        "population_col",
        "min_samples_per_condition",
        "pseudocount",
        "denominator",
        "score_min_cells",
        "reviews",
        "inputs",
        "de_config",
        "enrichment",
    ],
)
def test_no_scientific_defaults(paired, field):
    del paired[field]
    with pytest.raises(ValueError, match=field):
        build_r04_paired_spec(**paired)


@pytest.mark.parametrize(
    "task",
    [
        "composition",
        "composition_effects",
        "state",
        "state_effects",
        "de",
        "enrichment",
    ],
)
@pytest.mark.parametrize("field", [None, "status", "evidence", "limitations"])
def test_no_synthesized_or_borrowed_review(paired, task, field):
    if field is None:
        del paired["reviews"][task]
    else:
        del paired["reviews"][task][field]
    with pytest.raises(ValueError, match=task):
        build_r04_paired_spec(**paired)


@pytest.mark.parametrize("task", ["state", "state_effects"])
@pytest.mark.parametrize("field", [None, "definition", "origin", "evaluation_role"])
def test_q06_each_review_needs_explicit_measurement(paired, task, field):
    review = paired["reviews"][task]
    if field is None:
        del review["measurement"]
    else:
        del review["measurement"][field]
    with pytest.raises(ValueError, match="measurement"):
        build_r04_paired_spec(**paired)


@pytest.mark.parametrize(
    "field, value",
    [
        ("status", "pending"),
        ("evidence", "  "),
        ("limitations", []),
        ("limitations", [""]),
    ],
)
def test_reject_invalid_review(paired, field, value):
    paired["reviews"]["de"][field] = value
    with pytest.raises(ValueError, match="review"):
        build_r04_paired_spec(**paired)


def test_measurement_and_design_cannot_drift(paired):
    paired["reviews"]["state_effects"]["measurement"]["definition"] = "Changed"
    with pytest.raises(ValueError, match="measurement"):
        build_r04_paired_spec(**paired)


@pytest.mark.parametrize("field", ["definition", "origin", "evaluation_role"])
def test_empty_q06_measurement_is_not_a_declaration(paired, field):
    for name in ("state", "state_effects"):
        paired["reviews"][name]["measurement"][field] = "  "
    with pytest.raises(ValueError, match="measurement"):
        build_r04_paired_spec(**paired)


def test_no_implicit_malignancy_review(paired):
    paired["requires_malignancy"] = True
    with pytest.raises(ValueError, match="malignancy"):
        build_r04_paired_spec(**paired)


@pytest.mark.parametrize(
    "field", ["sample_col", "condition_col", "experimental_unit_col", "contrasts"]
)
@pytest.mark.parametrize("task_index", [1, 3, 4])
def test_generic_task_cannot_infer_missing_design(paired, task_index, field):
    spec = build_r04_paired_spec(**paired)
    task = spec["tasks"][task_index]
    params = task["parameters"]
    if "config" in params:
        del params["config"]["condition_key" if field == "condition_col" else field]
    else:
        del params[field]
    with pytest.raises(ValueError, match="parameters"):
        ResearchSpecBuilder(**spec["research"]).add_task(
            task["id"],
            task["adapter"],
            inputs=task["inputs"],
            parameters=params,
            review=task["review"],
        )


def test_invalid_independent_transfer_is_still_blocked_by_the_planner(paired, tmp_path):
    for name in ("state", "state_effects"):
        paired["reviews"][name]["measurement"].update(
            origin="frozen_discovery", evaluation_role="independent_evaluation"
        )
    for source in paired["inputs"].values():
        Path(source["path"]).write_bytes(b"plan hashes inputs only")
    spec = build_r04_paired_spec(**paired)
    store = tmp_path / "store"
    plan = plan_research(spec, store)
    assert not plan["eligible"] and not store.exists()
    assert {check["subject"] for check in plan["checks"] if check["status"] == "BLOCKED"} == {
        "state",
        "state_effects",
    }
    with pytest.raises(ValueError, match="Eligibility blocked"):
        run_research(spec, store)
    assert not store.exists()


@pytest.mark.parametrize(
    "change",
    [
        {"contrasts": []},
        {"contrasts": [["before", "before"]]},
        {"contrasts": [[" ", "after"]]},
        {"alternatives": []},
        {"question": "   "},
        {"condition_col": ""},
        {"score_keys": []},
        {"pseudocount": float("nan")},
    ],
)
def test_reject_empty_design(paired, change):
    with pytest.raises(ValueError):
        build_r04_paired_spec(**{**paired, **change})


@pytest.mark.parametrize(
    "change",
    [
        {"block_col": "specimen"},
        {"method": "welch_logcpm"},
        {"fallback_to_cell_level": True},
        {"contrasts": [["after", "before"]]},
        {"condition_key": "other"},
    ],
)
def test_no_paired_design_override(paired, change):
    paired["de_config"].update(change)
    with pytest.raises(ValueError):
        build_r04_paired_spec(**paired)


def test_no_silent_count_or_contrast_choice(paired):
    paired["inputs"]["counts"] = {"reference": "a" * 64}
    with pytest.raises(ValueError, match="metadata"):
        build_r04_paired_spec(**paired)
    del paired["inputs"]["counts"]
    paired["contrasts"].append(["before", "late"])
    with pytest.raises(ValueError, match="condition"):
        build_r04_paired_spec(**paired)
    paired["enrichment"].update(condition1="before", condition2="late")
    assert build_r04_paired_spec(**paired)["tasks"][-1]["parameters"]["condition2"] == "late"
    paired["enrichment"]["condition1"] = "after"
    with pytest.raises(ValueError, match="contrast"):
        build_r04_paired_spec(**paired)


def test_snapshot_owns_declarations_without_resolving_inputs(paired, tmp_path):
    paired["inputs"]["cells"] = {"reference": "b" * 64}
    initial = deepcopy(paired)
    spec = build_r04_paired_spec(**paired)
    assert paired == initial
    assert spec["inputs"] == paired["inputs"] and not list(tmp_path.iterdir())
    assert not plan_research(spec)["eligible"]
    b = ResearchSpecBuilder(**spec["research"])
    b.add_input("cells", reference="b" * 64)
    task = spec["tasks"][0]
    with pytest.raises(ValueError, match="review"):
        b.add_task(
            "c", "composition_features", inputs=task["inputs"], parameters=task["parameters"]
        )
    with pytest.raises(ValueError):
        b.build()
    b.add_task(
        "c",
        "composition_features",
        inputs=task["inputs"],
        parameters=task["parameters"],
        review=task["review"],
    )
    snapshot = b.build()
    task["review"]["evidence"] = "changed"
    b.build()["tasks"][0]["review"]["limitations"].clear()
    assert b.build() == snapshot
    with pytest.raises(ValueError):
        b.add_input("cells", reference="a" * 64)
    with pytest.raises(ValueError):
        b.add_task(
            "c",
            "composition_features",
            inputs=task["inputs"],
            parameters=task["parameters"],
            review=task["review"],
        )
