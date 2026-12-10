"""Construct research-v0.2 declarations without resolving inputs or running a plan."""

from __future__ import annotations

from copy import deepcopy
from pathlib import PurePath

from .adapters import ADAPTERS, _validate_pseudobulk_config
from .catalog import CATALOG_VERSION, get_catalog
from .competition import _strict_json
from .inputs import _declarations, _key
from .workflow import _ID, SCHEMA, _check_fields, _text, _texts


def _review(adapter, review, requires_malignancy):
    """Require the caller's declarations before adding anything to the builder."""
    _check_fields(review, {"status", "evidence", "limitations"}, {"measurement", "malignancy"})
    accepted = ("accepted", "accepted_with_limits")
    if (
        review["status"] not in accepted
        or not _text(review["evidence"])
        or not _texts(review["limitations"])
    ):
        raise ValueError("Declare review status, evidence and nonempty limitations")
    if {"Q06", "Q17"}.intersection(adapter.questions):
        measurement = review.get("measurement")
        if (
            not isinstance(measurement, dict)
            or set(measurement) != {"definition", "origin", "evaluation_role"}
            or not _text(measurement["definition"])
            or measurement["origin"] not in ("external_fixed", "frozen_discovery")
            or measurement["evaluation_role"] not in ("development", "independent_evaluation")
        ):
            raise ValueError("Declare measurement with definition, origin and evaluation_role")
    if requires_malignancy or adapter.requires_malignancy:
        evidence = review.get("malignancy")
        if (
            not isinstance(evidence, dict)
            or evidence.get("status") not in accepted
            or not _text(evidence.get("evidence"))
        ):
            raise ValueError("Declare malignancy status and evidence")


def _binding(source):
    """Expand named inputs and task.output selectors without looking up artifacts."""
    if isinstance(source, str):
        task, dot, output = source.partition(".")
        source = {"task": task, "output": output} if dot else {"input": source}
    if (
        not isinstance(source, dict)
        or set(source) not in ({"input"}, {"task", "output"})
        or not all(_text(value) for value in source.values())
    ):
        raise ValueError("Use a named input or a task.output binding")
    return source


def _check_contrasts(contrasts):
    if (
        not isinstance(contrasts, list)
        or not contrasts
        or any(not _texts(pair) or len(pair) != 2 or pair[0] == pair[1] for pair in contrasts)
        or len(set(map(tuple, contrasts))) != len(contrasts)
    ):
        raise ValueError("Declare contrasts as unique [reference, target] pairs")


def _parameters(name, parameters):
    """Check required parameters without invoking environment-dependent validators."""
    adapter = ADAPTERS[name]
    if name in ("pseudobulk_de", "pseudobulk_de_from_counts"):
        _check_fields(parameters, {"config"}, adapter.describe()["parameters"])
        config = parameters["config"]
        # Validate the original declaration. A model dump would add optional
        # defaults and change the identity of a manually declared computation.
        _validate_pseudobulk_config(config, aggregated=name == "pseudobulk_de_from_counts")
        _check_contrasts(config["contrasts"])
        for key in ("sample_col", "experimental_unit_col", "condition_key"):
            if not _text(config[key]):
                raise ValueError(f"Declare a nonempty {key}")
    elif adapter.parameter_validator is None or name == "de_enrichment":
        adapter.validate(parameters)
    else:
        # Some optional methods inspect installed distributions during planning.
        _check_fields(parameters, adapter.required_parameters, adapter.describe()["parameters"])
    if name in ("composition_comparison", "score_comparison", "population_comparison"):
        _check_contrasts(parameters["contrasts"])


class ResearchSpecBuilder:
    """Compose a JSON workflow from explicit research, input and task declarations.

    Required arguments use None as a missing-value marker to raise ValueError
    at the call site. Supply design fields in the consuming adapter's parameters.
    Only plan_research resolves files, checks lineage and decides eligibility.
    """

    def __init__(
        self,
        *,
        entry=None,
        question=None,
        intended_use=None,
        alternatives=None,
        unanswered=None,
        requires_malignancy=None,
    ):
        if not _text(entry) or entry not in get_catalog()["research_entries"]:
            raise ValueError("Declare a catalog entry or R-custom")
        if not _text(question):
            raise ValueError("Declare a nonempty question")
        if intended_use not in ("exploratory", "descriptive_association"):
            raise ValueError("Declare intended_use as exploratory or descriptive_association")
        if not _texts(alternatives) or not _texts(unanswered):
            raise ValueError("Declare nonempty lists of alternatives and unanswered questions")
        if type(requires_malignancy) is not bool:
            raise ValueError("Declare requires_malignancy as a boolean")
        self._research = _strict_json(
            dict(
                entry=entry,
                question=question,
                intended_use=intended_use,
                alternatives=alternatives,
                unanswered=unanswered,
                requires_malignancy=requires_malignancy,
            )
        )
        self._inputs = {}
        self._tasks = {}

    def add_input(self, name=None, **declaration) -> ResearchSpecBuilder:
        """Declare path, kind and provenance (optional parents), or a reference key."""
        if not _text(name) or not _ID.fullmatch(name) or name in self._inputs:
            raise ValueError("Declare a unique simple input name")
        if set(declaration) == {"reference"}:
            _key(declaration["reference"])
        else:
            _check_fields(declaration, {"path", "kind", "provenance"}, {"parents"})
            path = declaration["path"]
            if isinstance(path, PurePath):
                declaration["path"] = str(path)
            if not _text(declaration["path"]) or not PurePath(declaration["path"]).is_absolute():
                raise ValueError("Declare an absolute input path")
            _declarations(
                declaration["kind"], declaration["provenance"], declaration.get("parents")
            )
        self._inputs[name] = _strict_json(declaration)
        return self

    def add_task(
        self,
        task_id=None,
        adapter=None,
        *,
        inputs=None,
        parameters=None,
        review=None,
    ) -> ResearchSpecBuilder:
        """Bind an adapter to named inputs or task.output selectors and a caller review."""
        if not _text(task_id) or not _ID.fullmatch(task_id) or task_id in self._tasks:
            raise ValueError("Declare a unique simple task_id")
        if not _text(adapter) or adapter not in ADAPTERS:
            raise ValueError(f"Unknown adapter: {adapter!r}")
        contract = ADAPTERS[adapter]
        try:
            _review(contract, review, self._research["requires_malignancy"])
        except ValueError as exc:
            raise ValueError(f"{task_id}.review: {exc}") from exc
        _check_fields(inputs, contract.inputs, contract.input_types)
        bindings = {port: _binding(source) for port, source in inputs.items()}
        task = _strict_json(
            dict(
                id=task_id,
                adapter=adapter,
                question_ids=list(contract.questions),
                inputs=bindings,
                parameters=parameters,
                review=review,
            )
        )
        try:
            _parameters(adapter, task["parameters"])
        except (KeyError, TypeError, ValueError) as exc:
            raise ValueError(f"{task_id}.parameters: {exc}") from exc
        self._tasks[task_id] = task
        return self

    def build(self) -> dict:
        """Return an independent v0.2 dictionary, preserving declaration order."""
        if not self._inputs or not self._tasks:
            raise ValueError("Declare inputs and tasks before build()")
        for task in self._tasks.values():
            for source in task["inputs"].values():
                if "input" in source:
                    if source["input"] not in self._inputs:
                        raise ValueError(f"Unknown input for {task['id']}")
                    continue
                parent = self._tasks.get(source["task"])
                if not parent or source["output"] not in ADAPTERS[parent["adapter"]].outputs:
                    raise ValueError(f"Unknown task output for {task['id']}")
                if (
                    "Q06" in parent["question_ids"]
                    and "Q06" in task["question_ids"]
                    and parent["review"]["measurement"] != task["review"]["measurement"]
                ):
                    raise ValueError("Q06 handoff changed the measurement declaration")
        return deepcopy(
            dict(
                schema_version=SCHEMA,
                catalog_version=CATALOG_VERSION,
                research=self._research,
                inputs=self._inputs,
                tasks=list(self._tasks.values()),
            )
        )


def build_r04_paired_spec(
    *,
    question=None,
    intended_use=None,
    alternatives=None,
    unanswered=None,
    requires_malignancy=None,
    inputs=None,
    reviews=None,
    sample_col=None,
    experimental_unit_col=None,
    condition_col=None,
    contrasts=None,
    min_samples_per_condition=None,
    population_col=None,
    denominator=None,
    pseudocount=None,
    score_keys=None,
    score_min_cells=None,
    de_config=None,
    enrichment=None,
) -> dict:
    """Build paired Q03, optional Q06, Q04 and contrast-bound Q07 for R04.

    Supply cells and collection input declarations. Adding both counts and
    metadata selects preaggregated Q04. The experimental unit is the explicit
    pairing and blocking column. Both comparisons use paired_t. Supply reviews
    by task ID (composition, composition_effects, de, enrichment and, when
    scoring, state and state_effects with matching measurement declarations).
    """
    builder = ResearchSpecBuilder(
        entry="R04",
        question=question,
        intended_use=intended_use,
        alternatives=alternatives,
        unanswered=unanswered,
        requires_malignancy=requires_malignancy,
    )
    if not isinstance(inputs, dict) or set(inputs) not in (
        {"cells", "collection"},
        {"cells", "collection", "counts", "metadata"},
    ):
        raise ValueError("Declare inputs cells and collection, optionally both counts and metadata")
    for name, declaration in inputs.items():
        if not isinstance(declaration, dict):
            raise ValueError(f"Declare input {name}")
        builder.add_input(name, **declaration)

    with_scores = score_keys is not None or score_min_cells is not None
    expected = {"composition", "composition_effects", "de", "enrichment"}
    if with_scores:
        expected.update(("state", "state_effects"))
        if not _texts(score_keys) or type(score_min_cells) is not int or score_min_cells < 1:
            raise ValueError("Declare score_keys and positive score_min_cells together")
    if not isinstance(reviews, dict):
        raise ValueError(f"Declare reviews for {sorted(expected)}")
    if set(reviews) != expected:
        raise ValueError(
            f"Missing reviews {sorted(expected - reviews.keys())}, "
            f"unexpected reviews {list(reviews.keys() - expected)}"
        )
    columns = (sample_col, condition_col, experimental_unit_col, population_col)
    if not all(map(_text, columns)) or len(set(columns)) != len(columns):
        raise ValueError(
            "Declare distinct sample_col, condition_col, experimental_unit_col and population_col"
        )
    _check_contrasts(contrasts)
    if type(min_samples_per_condition) is not int or min_samples_per_condition < 2:
        raise ValueError("Declare min_samples_per_condition of at least 2")
    if type(pseudocount) not in (int, float) or not pseudocount > 0:
        raise ValueError("Declare a positive composition pseudocount")
    if not isinstance(de_config, dict) or de_config.get("method") == "welch_logcpm":
        raise ValueError("Declare de_config with a paired model")
    if not isinstance(enrichment, dict):
        raise ValueError("Declare enrichment selection and collection parameters")
    selection = dict(enrichment)
    if len(contrasts) == 1 and not {"condition1", "condition2"}.intersection(selection):
        selection["condition1"], selection["condition2"] = contrasts[0]
    if [selection.get("condition1"), selection.get("condition2")] not in contrasts:
        raise ValueError("Enrichment condition1 and condition2 must select a declared contrast")

    shared = dict(
        sample_col=sample_col,
        experimental_unit_col=experimental_unit_col,
        contrasts=contrasts,
        min_samples_per_condition=min_samples_per_condition,
    )
    comparison = dict(
        shared, condition_col=condition_col, pairing_col=experimental_unit_col, method="paired_t"
    )
    summary = dict(sample_col=sample_col, metadata_cols=[experimental_unit_col, condition_col])
    config = dict(
        shared,
        condition_key=condition_col,
        block_col=experimental_unit_col,
        use_raw=False,
        fallback_to_cell_level=False,
    )
    for key in config.keys() & de_config.keys():
        if type(config[key]) is not type(de_config[key]) or config[key] != de_config[key]:
            raise ValueError(f"de_config.{key} conflicts with the paired design")
    config.update(de_config)

    def add(name, adapter, bindings, parameters):
        builder.add_task(
            name, adapter, inputs=bindings, parameters=parameters, review=reviews[name]
        )

    add(
        "composition",
        "composition_features",
        {"data": "cells"},
        dict(
            summary, population_col=population_col, pseudocount=pseudocount, denominator=denominator
        ),
    )
    add(
        "composition_effects",
        "composition_comparison",
        {"table": "composition.table"},
        dict(comparison, population_col=population_col),
    )
    if with_scores:
        scores = dict(groupby=population_col, score_keys=score_keys)
        add(
            "state",
            "sample_summary",
            {"data": "cells"},
            dict(summary, **scores, min_cells=score_min_cells),
        )
        add(
            "state_effects",
            "score_comparison",
            {"table": "state.table"},
            dict(comparison, **scores),
        )
    if "counts" in inputs:
        add(
            "de",
            "pseudobulk_de_from_counts",
            {"counts": "counts", "metadata": "metadata"},
            {"config": config},
        )
    else:
        add("de", "pseudobulk_de", {"data": "cells"}, {"config": config})
    add(
        "enrichment",
        "de_enrichment",
        {"table": "de.table", "design": "de.design", "collection": "collection"},
        selection,
    )
    return builder.build()
