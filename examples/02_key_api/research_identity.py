"""Run a source-bound Q01 identity → Q02 malignancy review → Q03 composition DAG.

From a checkout with the scLucid dependencies available::

    PYTHONPATH=src python examples/02_key_api/research_identity.py \
        --output-dir /tmp/sclucid-identity-demo

The output directory must not exist. Six synthetic patients and invented counts
demonstrate explicit review application, uncertain labels, sample-level CLR
comparisons, immutable inputs, cache reuse and a new review-file revision.
Reviews are supplied fixtures, not automated classification or biological
validation. An identity label does not establish malignancy.
"""

from __future__ import annotations

import argparse
import json
from copy import deepcopy
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from scLucid.research import plan_research, read_task_output, revise_research, run_research


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def synthetic_inputs(output):
    """Plant variable counts, absent populations and explicit uncertain decisions."""
    counts_by_sample = [(0, 8, 4), (3, 7, 2), (4, 8, 0), (7, 3, 2), (8, 4, 0), (9, 2, 1)]
    rows, identities, malignancies = [], [], []
    labels = ["Epithelial_like", "Immune_like", "Unresolved"]
    statuses = ["malignant", "non_malignant", "uncertain"]
    for patient, counts in enumerate(counts_by_sample):
        sample = f"sample_{patient}"
        for cluster, count in enumerate(counts):
            if count == 0:
                continue
            for cell in range(count):
                rows.append(
                    dict(
                        cell_id=f"patient_{patient}_cluster_{cluster}_cell_{cell}",
                        sample=sample,
                        patient=f"patient_{patient}",
                        condition="A" if patient < 3 else "B",
                        cluster=str(cluster),
                    )
                )
            identities.append(
                dict(
                    sample=sample,
                    cluster=str(cluster),
                    label=labels[cluster],
                    status="uncertain" if cluster == 2 else "accepted",
                    evidence_note="Synthetic identity review v1; no experimental validation",
                )
            )
            malignancies.append(
                dict(
                    sample=sample,
                    cluster=str(cluster),
                    status=statuses[cluster],
                    evidence_note="Synthetic independent malignancy review v1; status is planted",
                )
            )
    obs = pd.DataFrame(rows).set_index("cell_id").rename_axis(None)
    rng = np.random.default_rng(41)
    matrix = sparse.csr_matrix(rng.poisson(2.0, size=(len(obs), 4)))
    data = ad.AnnData(matrix, obs=obs, var=pd.DataFrame(index=[f"toy_gene_{i}" for i in range(4)]))
    data.layers["counts"] = data.X.copy()
    data.write_h5ad(output / "cells.h5ad")
    pd.DataFrame(identities).to_json(
        output / "identity_review_v1.json", orient="table", index=False
    )
    pd.DataFrame(malignancies).to_json(
        output / "malignancy_review_v1.json", orient="table", index=False
    )


def research_specification(output):
    """Keep all annotations explicit and bind each handoff to the original H5AD."""
    review = {
        "status": "accepted_with_limits",
        "evidence": "Supplied synthetic review tables and six independent planted patient IDs",
        "limitations": ["Engineering demonstration only; supplied labels are not validated truth"],
    }

    def task(name, adapter, question, inputs, parameters):
        return dict(
            id=name,
            adapter=adapter,
            question_ids=[question],
            inputs=inputs,
            parameters=parameters,
            review=deepcopy(review),
        )

    identity_columns = ["identity", "identity_status", "identity_evidence"]
    inputs = {}
    for name, filename, kind in [
        ("cells", "cells.h5ad", "h5ad"),
        ("identity_review", "identity_review_v1.json", "table"),
        ("malignancy_review", "malignancy_review_v1.json", "table"),
    ]:
        inputs[name] = dict(
            path=str(output / filename),
            kind=kind,
            provenance=dict(
                source=f"research_identity.py synthetic fixture: {filename}",
                evidence_role="synthetic engineering demonstration",
            ),
        )
    return dict(
        schema_version="research-v0.2",
        catalog_version="rq-v2-draft",
        research=dict(
            entry="R-custom",
            question="How does a revised explicit malignancy review affect captured-cell composition?",
            intended_use="descriptive_association",
            alternatives=["Review uncertainty", "Differential cell recovery"],
            unanswered=["True malignancy", "Absolute tissue abundance", "Biological effects"],
            requires_malignancy=False,
        ),
        inputs=inputs,
        tasks=[
            task(
                "identity",
                "identity_review",
                "Q01",
                {"data": {"input": "cells"}, "review": {"input": "identity_review"}},
                dict(sample_key="sample", cluster_key="cluster", key_added="identity"),
            ),
            task(
                "malignancy",
                "malignancy_review",
                "Q02",
                {
                    "data": {"input": "cells"},
                    "review": {"input": "malignancy_review"},
                    "annotations": {"task": "identity", "output": "annotations"},
                },
                dict(
                    sample_key="sample",
                    cluster_key="cluster",
                    key_added="malignancy_status",
                    annotation_columns=identity_columns,
                ),
            ),
            task(
                "features",
                "composition_features",
                "Q03",
                {
                    "data": {"input": "cells"},
                    "annotations": {"task": "malignancy", "output": "annotations"},
                },
                dict(
                    sample_col="sample",
                    population_col="malignancy_status",
                    metadata_cols=["patient", "condition"],
                    pseudocount=0.5,
                    denominator="all captured synthetic cells, including uncertain reviews",
                    annotation_columns=[
                        *identity_columns,
                        "malignancy_status",
                        "malignancy_status_evidence",
                    ],
                ),
            ),
            task(
                "effects",
                "composition_comparison",
                "Q03",
                {"table": {"task": "features", "output": "table"}},
                dict(
                    sample_col="sample",
                    population_col="malignancy_status",
                    condition_col="condition",
                    contrasts=[["A", "B"]],
                    experimental_unit_col="patient",
                    method="welch",
                    min_samples_per_condition=3,
                ),
            ),
        ],
    )


def verified_outputs(store, run):
    assert run["execution_status"] == "COMPLETED"
    assert run["scientific_validation"] == "NOT_EVALUATED"
    return {
        name: {port: read_task_output(store, run["run_id"], name, port) for port in task["outputs"]}
        for name, task in run["tasks"].items()
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    requested = args.output_dir.expanduser()
    if requested.exists() or requested.is_symlink():
        parser.error("--output-dir must not already exist; choose a new directory")
    output = requested.resolve()
    output.mkdir(parents=True, exist_ok=False)
    synthetic_inputs(output)
    spec = research_specification(output)
    original_bytes = {
        Path(item["path"]): Path(item["path"]).read_bytes() for item in spec["inputs"].values()
    }
    write_json(output / "research_spec.json", spec)
    store = output / "store"
    plan = plan_research(spec, store)
    write_json(output / "plan.json", plan)
    if not plan["eligible"]:
        raise RuntimeError(f"Example plan blocked: {plan['checks']}")
    first = run_research(spec, store)
    repeated = run_research(spec, store)
    baseline, cached = verified_outputs(store, first), verified_outputs(store, repeated)
    assert all(node["reused"] for node in repeated["nodes"].values())
    pd.testing.assert_frame_equal(baseline["effects"]["table"], cached["effects"]["table"])

    # This synthetic added-evidence scenario is fixed in the example, not chosen
    # from p-values. Write a new review file; retain the original review verbatim.
    updated_review = pd.read_json(output / "malignancy_review_v1.json", orient="table")
    selected = updated_review["sample"].eq("sample_1") & updated_review.cluster.eq("2")
    assert selected.sum() == 1 and updated_review.loc[selected, "status"].eq("uncertain").all()
    updated_review.loc[selected, "status"] = "malignant"
    updated_review.loc[selected, "evidence_note"] = (
        "Prespecified synthetic additional experiment v2 resolves this planted group; not real evidence"
    )
    revised_path = output / "malignancy_review_v2.json"
    updated_review.to_json(revised_path, orient="table", index=False)
    changed_spec = deepcopy(spec)
    changed_spec["inputs"]["malignancy_review"]["path"] = str(revised_path)
    changed_spec["inputs"]["malignancy_review"]["provenance"][
        "source"
    ] = "Synthetic additional-evidence review v2"
    changed_spec["tasks"][1]["review"][
        "evidence"
    ] = "Explicit synthetic added-evidence decision in malignancy_review_v2.json"
    revised_spec = revise_research(
        store,
        first["run_id"],
        changed_spec,
        rationale="A prespecified synthetic additional experiment resolves sample_1 cluster_2",
        decisions=[
            "Change only that supplied uncertain malignancy decision to malignant",
            "Retain all other uncertainty and both original and revised estimates",
            "Keep identity labels, original H5AD, independent units and composition rules fixed",
        ],
    )
    write_json(output / "revised_research_spec.json", revised_spec)
    revised = run_research(revised_spec, store)
    changed = verified_outputs(store, revised)
    expected_reuse = dict(identity=True, malignancy=False, features=False, effects=False)
    assert {name: node["reused"] for name, node in revised["nodes"].items()} == expected_reuse
    assert revised["parent_run"]["run_id"] == first["run_id"]
    pd.testing.assert_frame_equal(
        baseline["identity"]["annotations"], changed["identity"]["annotations"]
    )
    for outputs in [baseline, cached, changed]:
        annotations = outputs["malignancy"]["annotations"]
        assert annotations.identity_status.eq("uncertain").any()
        assert annotations.malignancy_status.eq("uncertain").any()
        features, effects = outputs["features"]["table"], outputs["effects"]["table"]
        assert len(features) == 6 * 3 and features.n_cells.eq(0).any()
        assert features.groupby("sample", observed=True).total_cells.first().eq(12).all()
        assert set(features.malignancy_status.astype(str)) == {
            "malignant",
            "non_malignant",
            "uncertain",
        }
        assert effects.n_units_condition1.eq(3).all() and effects.n_units_condition2.eq(3).all()
        assert effects.score.eq("abundance_clr").all() and effects.status.eq("ok").all()
    before = baseline["features"]["table"].set_index(["sample", "malignancy_status"])
    after = changed["features"]["table"].set_index(["sample", "malignancy_status"])
    assert (
        after.loc[("sample_1", "malignant"), "n_cells"]
        == before.loc[("sample_1", "malignant"), "n_cells"] + 2
    )
    assert after.loc[("sample_1", "uncertain"), "n_cells"] == 0
    assert all(path.read_bytes() == content for path, content in original_bytes.items())
    assert not list(store.rglob("*.h5ad"))

    summary = {
        "scope": "Synthetic engineering demonstration; no automatic classification or biological validation",
        "scientific_validation": "NOT_EVALUATED",
        "n_independent_patients": 6,
        "specification": str(output / "research_spec.json"),
        "revision_specification": str(output / "revised_research_spec.json"),
        "original_sources_unchanged": True,
        "h5ad_copies_in_store": 0,
        "runs": {
            name: {
                "run_id": run["run_id"],
                "report": str(store / "runs" / run["run_id"] / "report.md"),
                "reused": {key: node["reused"] for key, node in run["nodes"].items()},
                "malignancy_counts": outputs["malignancy"]["audit"]["status_counts"],
                "zero_combinations": int(outputs["features"]["table"].n_cells.eq(0).sum()),
                "comparison_status_counts": outputs["effects"]["table"]
                .status.value_counts()
                .to_dict(),
                "scientific_validation": run["scientific_validation"],
            }
            for name, run, outputs in [
                ("baseline", first, baseline),
                ("repeat", repeated, cached),
                ("review_revision", revised, changed),
            ]
        },
    }
    write_json(output / "demo_summary.json", summary)
    print(json.dumps(summary, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
