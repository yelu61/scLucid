"""Experimental R-custom -> eligibility -> Q03/Q06 -> shared table functions.

The draft IDs are versioned aliases of the legacy Q1 evidence views. They share
one comparison/multiplicity family; no independent new statistical task is implied.
Only reviewed, precomputed obs scores and string metadata are supported here.
"""

from __future__ import annotations

import json
import platform
import uuid
from copy import deepcopy
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path

import pandas as pd

from ..analysis.sample_features import (
    build_population_features,
    compare_population_features,
    leave_one_unit_out_scores,
)
from ..utils import validate_sample_metadata
from .contracts import resolve_design_branch, validate_spec
from .store import ArtifactStore, IntegrityError, digest, file_record, write_json

SCHEMA = "research-v0.1"
CATALOG = "rq-v2-draft"
FAMILY = "all finite population x feature x contrast tests in the joint legacy-Q1 comparison"


def _columns(design):
    metadata = list(
        dict.fromkeys(
            [
                design["experimental_unit_col"],
                design["condition_col"],
                *([design["pairing_col"]] if design.get("pairing_col") else []),
            ]
        )
    )
    labels = list(dict.fromkeys([design["sample_col"], design["population_col"], *metadata]))
    return metadata, labels


def _load_observations(path):
    """Do not load/copy expression matrices when the task consumes only obs."""
    from ._h5ad import read_metadata

    return read_metadata(path)


def _implementation(extra_distributions=()):
    # Conservative source closure: changes anywhere in the installed package
    # invalidate cache rather than silently omitting an indirect helper dependency.
    package = Path(__file__).resolve().parents[1]
    source = {
        str(p.relative_to(package)): file_record(p)["sha256"]
        for p in sorted(package.rglob("*"))
        if p.is_file() and p.suffix in {".py", ".R", ".r"}
    }
    software = {
        name: version(name)
        for name in sorted(
            {"anndata", "h5py", "numpy", "pandas", "scipy", "statsmodels", *extra_distributions}
        )
    }
    software["python"] = platform.python_version()
    if "cnmf" in extra_distributions:
        from cnmf import cnmf

        software["cnmf_source_sha256"] = file_record(cnmf.__file__)["sha256"]
    return {"source_digest": digest(source), "source_files": source, "software": software}


def plan_research(spec, store_root=None):
    """Return review declarations, machine checks and unsupported scope separately.

    Scientific reviews are supplied evidence declarations, not machine approval.
    This pilot never infers pairing, annotates cells or discovers score definitions.
    """
    if isinstance(spec, dict) and spec.get("schema_version") == "research-v0.2":
        from .workflow import plan_workflow

        return plan_workflow(spec, store_root)
    spec = deepcopy(spec)
    checks = []

    def check(domain, name, ok, detail):
        checks.append(
            {
                "domain": domain,
                "name": name,
                "status": "PASS" if ok else "BLOCKED",
                "detail": detail,
            }
        )

    check(
        "implementation",
        "schema",
        spec.get("schema_version") == SCHEMA and spec.get("catalog_version") == CATALOG,
        f"Requires {SCHEMA}, {CATALOG}",
    )
    research = spec.get("research", {})
    tasks = research.get("tasks", [])
    check(
        "implementation",
        "tasks",
        research.get("entry") == "R-custom"
        and isinstance(tasks, list)
        and set(tasks) == {"Q03", "Q06"}
        and len(tasks) == 2,
        "Pilot supports only R-custom with the coupled Q03/Q06 legacy-Q1 evidence views",
    )
    check(
        "implementation",
        "malignancy",
        research.get("requires_malignancy") is False,
        "Malignancy-specific routing is not implemented; author epithelial labels are insufficient",
    )
    check(
        "scientific_design",
        "research_contract",
        bool(research.get("question"))
        and research.get("intended_use") == "descriptive_association"
        and bool(research.get("alternatives"))
        and bool(research.get("unanswered")),
        "Declare question, descriptive_association use, alternatives and unanswered questions",
    )
    reviews = spec.get("reviews", {})
    for name in ["identity", "design", "reference"]:
        review = reviews.get(name, {})
        ok = review.get("status") in {"accepted", "accepted_with_limits"}
        if name == "reference" and review.get("required") is False:
            ok = review.get("status") == "not_applicable"
        elif name == "reference" and review.get("required") is not True:
            ok = False
        check(
            "scientific_design",
            name,
            ok and bool(review.get("evidence")) and bool(review.get("limitations")),
            {"declaration": review, "verification": "DECLARED_NOT_INDEPENDENTLY_VERIFIED"},
        )
    origin = reviews.get("feature_origin", {})
    check(
        "scientific_design",
        "feature_origin",
        origin.get("status") == "external_fixed" and bool(origin.get("evidence")),
        "Pilot accepts declared external fixed features only; same-data discovery needs a separate branch",
    )
    analysis = spec.get("analysis", {})
    try:
        validate_spec(analysis)
    except (KeyError, TypeError, ValueError) as exc:
        check("implementation", "analysis_contract", False, str(exc))
        return {
            "schema_version": SCHEMA,
            "catalog_version": CATALOG,
            "eligible": False,
            "checks": checks,
            "tasks": tasks,
            "nodes": [],
            "scientific_review": "DECLARED_NOT_INDEPENDENTLY_VERIFIED",
        }
    try:
        path = Path(analysis["input_path"]).expanduser()
        if not path.is_absolute():
            raise ValueError("analysis.input_path must be absolute")
        metadata, labels = _columns(analysis["design"])
        source = file_record(path)
        obj = _load_observations(path)
        design = analysis["design"]
        if not obj.obs_names.is_unique:
            raise ValueError("Cell identifiers must be unique")
        for column in labels:
            if not obj.obs[column].map(lambda v: isinstance(v, str) and bool(v.strip())).all():
                raise ValueError(f"Pilot requires complete string metadata: {column}")
        obj.obs[design["score_keys"]].apply(pd.to_numeric, errors="raise")
        samples = obj.obs[[design["sample_col"], *metadata]].drop_duplicates()
        validate_sample_metadata(
            obj,
            samples,
            sample_col=design["sample_col"],
            metadata_cols=metadata,
            require_all_samples=True,
        )
        unit, condition = design["experimental_unit_col"], design["condition_col"]
        if samples.duplicated([unit, condition]).any():
            raise ValueError(
                "Multiple specimens per unit/condition need an unsupported repeated-measures branch"
            )
        if design["method"] == "welch" and samples[unit].duplicated().any():
            raise ValueError("Units cross conditions; declare a paired design")
        if design.get("pairing_col"):
            pair = design["pairing_col"]
            if (
                samples.groupby(pair, observed=True)[unit].nunique().gt(1).any()
                or samples.groupby(unit, observed=True)[pair].nunique().gt(1).any()
            ):
                raise ValueError("Pairing IDs must map one-to-one to biological units")
        observed = set(samples[condition])
        if not design["contrasts"] or any(
            len(c) != 2 or c[0] == c[1] or not set(c).issubset(observed)
            for c in design["contrasts"]
        ):
            raise ValueError("Declare distinct observed reference/target conditions")
        if file_record(path) != source:
            raise ValueError("Input changed during eligibility inspection")
        check(
            "input",
            "observations",
            True,
            {
                "path": str(path),
                **source,
                "cells": obj.n_obs,
                "samples": len(samples),
                "biological_units": int(samples[design["experimental_unit_col"]].nunique()),
            },
        )
    except (KeyError, TypeError, ValueError, OSError) as exc:
        check("input", "observations", False, str(exc))
    return {
        "schema_version": SCHEMA,
        "catalog_version": CATALOG,
        "eligible": all(c["status"] != "BLOCKED" for c in checks),
        "checks": checks,
        "scientific_review": "DECLARED_NOT_INDEPENDENTLY_VERIFIED",
        "tasks": tasks,
        "nodes": [
            {
                "id": "features",
                "function": "analysis.build_population_features",
                "parents": ["input"],
            },
            {
                "id": "comparison",
                "function": "analysis.compare_population_features",
                "parents": ["features"],
            },
            {
                "id": "sensitivity",
                "function": "analysis.leave_one_unit_out_scores",
                "parents": ["features"],
            },
        ],
        "multiplicity_family": FAMILY,
    }


def run_research(spec, store_root, *, return_failed=False):
    """Run a supported plan, or reuse intact nodes; always emit a new research record.

    Failure preserves diagnostics and completed nodes. Historical runs are never
    rebound to new outputs. Changed parameters create new dependent node keys.
    For v0.2 only, ``return_failed=True`` returns the exact sealed failure record
    after an execution failure. Planning failures still raise without a run.
    """
    if type(return_failed) is not bool:
        raise ValueError("return_failed must be an explicit boolean")
    if isinstance(spec, dict) and spec.get("schema_version") == "research-v0.2":
        from .workflow import run_workflow

        return run_workflow(spec, store_root, return_failed=return_failed)
    if return_failed:
        raise ValueError("return_failed is supported only for research-v0.2")
    spec = deepcopy(spec)
    plan = plan_research(spec)
    if not plan["eligible"]:
        raise ValueError(f"Eligibility blocked: {json.dumps(plan['checks'])}")
    implementation = _implementation()
    analysis = spec["analysis"]
    design = analysis["design"]
    source = next(c["detail"] for c in plan["checks"] if c["name"] == "observations")
    expected_input = {key: source[key] for key in ["sha256", "bytes"]}
    obj = _load_observations(source["path"])
    if file_record(source["path"]) != expected_input:
        raise IntegrityError("Input changed after eligibility")
    store = ArtifactStore(store_root)
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ-") + uuid.uuid4().hex[:12]
    directory = store.root / "runs" / run_id
    directory.mkdir(parents=True)
    record = {
        "schema_version": SCHEMA,
        "catalog_version": CATALOG,
        "legacy_task_id": "Q1",
        "run_id": run_id,
        "execution_status": "RUNNING",
        "scientific_validation": "NOT_EVALUATED",
        "specification": spec,
        "eligibility": plan,
        "input": source,
        "implementation": implementation,
        "design_branch": resolve_design_branch(analysis),
        "nodes": {},
        "tasks": {},
        "multiplicity_family": FAMILY,
    }
    write_json(directory / "run.json", record)
    metadata, labels = _columns(design)
    environment = {
        "source_digest": implementation["source_digest"],
        "software": implementation["software"],
    }

    def bind(name, parameters, parents, producer):
        node = store.materialize(
            name, {**parameters, "implementation": environment}, parents, producer
        )
        record["nodes"][name] = node
        write_json(directory / "run.json", record)
        return store.root / node["path"]

    try:
        build_params = {key: design[key] for key in ["sample_col", "population_col", "score_keys"]}
        build_params.update(metadata_cols=metadata, **analysis["features"])

        def build(path):
            features = build_population_features(obj, **build_params)
            features.to_csv(path / "population_features.csv", index=False)
            obj.obs[[design["sample_col"], *metadata]].drop_duplicates().to_csv(
                path / "sample_design.csv", index=False
            )

        feature_path = bind(
            "features",
            {
                "build": build_params,
                "score_definitions": analysis["provenance"]["score_definitions"],
            },
            {"input": source["sha256"]},
            build,
        )
        features = pd.read_csv(
            feature_path / "population_features.csv",
            dtype=dict.fromkeys(labels, str),
            float_precision="round_trip",
            keep_default_na=False,
            na_values=[""],
        )
        parents = {"features": record["nodes"]["features"]["key"]}

        def compare(path):
            effects = compare_population_features(features, **design)
            effects.to_csv(path / "joint_effects.csv", index=False)
            for task, kind in [("Q03", "relative_abundance"), ("Q06", "within_population_state")]:
                effects.loc[effects.feature_type.eq(kind)].to_csv(path / f"{task}.csv", index=False)

        comparison_path = bind("comparison", {"design": design}, parents, compare)

        def sensitivity(path):
            kwargs = dict(design)
            kwargs["groupby"] = kwargs.pop("population_col")
            kwargs["score_keys"] = ["abundance_clr", *design["score_keys"]]
            tables = leave_one_unit_out_scores(
                features, omit_col=design["experimental_unit_col"], **kwargs
            )
            for name, table in tables.items():
                table.to_csv(path / f"{name}.csv", index=False)

        bind("sensitivity", {"design": design}, parents, sensitivity)
        effects = pd.read_csv(
            comparison_path / "joint_effects.csv",
            float_precision="round_trip",
            keep_default_na=False,
            na_values={
                key: [""] for key in ["difference", "ci_low", "ci_high", "n_pairs", "q_value"]
            },
        )
        for task in spec["research"]["tasks"]:
            record["tasks"][task] = {
                "artifact": str((comparison_path / f"{task}.csv").relative_to(store.root)),
                "node_key": record["nodes"]["comparison"]["key"],
                "dependencies": {name: node["key"] for name, node in record["nodes"].items()},
                "multiplicity_family": FAMILY,
            }
        if file_record(source["path"]) != expected_input or _implementation() != implementation:
            raise IntegrityError("Input or implementation changed during execution")
        record["effect_status_counts"] = effects.status.value_counts().to_dict()
        record["execution_status"] = "COMPLETED"
        lines = [
            f"# {spec['research']['question']}",
            "",
            "Execution: COMPLETED. Scientific validation: NOT_EVALUATED.",
            "",
            f"Input: {source['cells']} cells, {source['samples']} samples, {source['biological_units']} biological units.",
            f"Design: {design['method']}; unit: {design['experimental_unit_col']}; target minus reference.",
            f"Multiplicity: {FAMILY}.",
            "",
            "## Evidence outputs",
            "",
        ]
        for task, binding in record["tasks"].items():
            lines.append(
                f"- {task}: [{task}.csv](../../{binding['artifact']}); node `{binding['node_key']}`."
            )
        lines += [
            "- [Complete run specification, eligibility and provenance](run.json)",
            f"- [Sample/population features](../../{record['nodes']['features']['path']}/population_features.csv)",
            f"- [Whole-unit omission sensitivity](../../{record['nodes']['sensitivity']['path']}/summary.csv)",
        ]
        lines += [
            "",
            f"Estimate statuses: {json.dumps(record['effect_status_counts'])}.",
            "",
            "These tables describe captured-cell composition and fixed within-population scores; no automatic mechanism or clinical conclusion is assigned.",
            "",
            "## Interpretation limits",
            "",
            analysis["provenance"]["design_limitations"],
            "",
            "## Alternative explanations",
            "",
            *[f"- {v}" for v in spec["research"]["alternatives"]],
            "",
            "## Unanswered",
            "",
            *[f"- {v}" for v in spec["research"]["unanswered"]],
        ]
        lines += [
            "",
            "## Descriptive evidence (all estimates, including non-estimable rows)",
            "",
            "| Population | Feature | Target - reference | 95% CI | Pairs | Joint BH q | Status |",
            "| --- | --- | --- | --- | --- | --- | --- |",
        ]

        def display(value):
            if pd.isna(value):
                return "NA"
            if isinstance(value, (float, int)):
                return f"{value:.5g}"
            return str(value).replace("|", "\\|")

        for row in effects.itertuples():
            values = [
                row.group,
                row.score,
                row.difference,
                f"{display(row.ci_low)} to {display(row.ci_high)}",
                row.n_pairs,
                row.q_value,
                row.status,
            ]
            lines.append("| " + " | ".join(display(v) for v in values) + " |")
        lines += [
            "",
            "CLR differences are relative-composition changes, not absolute cell-count changes.",
            "Score differences are measured expression proxies, not demonstrated functional activity.",
        ]
        (directory / "report.md").write_text("\n".join(lines) + "\n")
        record["report"] = file_record(directory / "report.md")
        write_json(directory / "run.json", record)
    except Exception as exc:
        record["execution_status"] = "FAILED"
        record["error"] = {"type": type(exc).__name__, "message": str(exc)}
        write_json(directory / "run.json", record)
        raise
    return record
