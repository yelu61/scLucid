"""Bound frozen prediction and independent binary evaluation without outcome inputs."""


def _one_producer(task, tasks, ports, adapter):
    parents = set()
    for port, output in ports.items():
        binding = task["inputs"][port]
        if (
            not isinstance(binding, dict)
            or set(binding) != {"task", "output"}
            or binding["output"] != output
        ):
            raise ValueError(f"Q18 requires exact ports of one {adapter} producer")
        parents.add(binding["task"])
    if len(parents) != 1 or tasks.get(next(iter(parents)), {}).get("adapter") != adapter:
        raise ValueError(f"Q18 requires one {adapter} producer")
    return next(iter(parents))


def _input_names(task_id, tasks):
    """Collect every external input feeding a predictor, including transitive tasks."""
    pending, seen, names = [task_id], set(), set()
    while pending:
        current = pending.pop()
        if current in seen:
            continue  # The general DAG validator separately rejects cycles.
        seen.add(current)
        for binding in tasks[current]["inputs"].values():
            if set(binding) == {"input"}:
                names.add(binding["input"])
            elif set(binding) == {"task", "output"}:
                pending.append(binding["task"])
    return names


def _content_closure(source, store_root):
    """Include real registered input ancestry, not merely supplied source labels."""
    from .inputs import InputRegistry

    records, seen, hashes = [source], set(), set()
    while records:
        current = records.pop()
        hashes.add(current["sha256"])
        hashes.update(entry["sha256"] for entry in current.get("files", {}).values())
        keys = list(current.get("parents", {}).values())
        if current.get("reference_key"):
            keys.append(current["reference_key"])
        for key in keys:
            if key in seen:
                continue
            if store_root is None:
                raise ValueError("A store is required to inspect registered outcome ancestry")
            seen.add(key)
            records.append(InputRegistry(store_root).resolve(key))
    return hashes


def validate_prediction_bindings(task, tasks, sources, store_root):
    """Bind exact producers and keep evaluation truth outside prediction ancestry."""
    name = task["adapter"]
    if name == "frozen_logistic_prediction":
        _one_producer(
            task, tasks, {"predictors": "predictors", "audit": "audit"}, "prediction_features"
        )
    elif name == "binary_prediction_evaluation":
        parent = _one_producer(
            task,
            tasks,
            {"predictions": "predictions", "model": "model", "prediction_audit": "audit"},
            "frozen_logistic_prediction",
        )
        binding = task["inputs"]["outcomes"]
        if not isinstance(binding, dict) or set(binding) != {"input"}:
            raise ValueError("Q18 outcomes require an explicit external outcome input")
        outcome_hashes = _content_closure(sources[binding["input"]], store_root)
        for source_name in _input_names(parent, tasks):
            if outcome_hashes & _content_closure(sources[source_name], store_root):
                raise ValueError(
                    "Evaluation outcomes or shared outcome ancestry cannot feed a frozen predictor"
                )


def _validate_features(parameters):
    from ..analysis.prediction import _validate_feature_parameters

    _validate_feature_parameters(parameters)


def _validate_evaluation(parameters):
    from ..analysis.prediction_evaluation import _validate_evaluation_parameters

    _validate_evaluation_parameters(parameters["evaluation_plan"])


def _features(
    table,
    roster,
    *,
    sample_key,
    unit_key,
    population_key,
    feature_specs,
    index_definition,
    measurement,
):
    from ..analysis.prediction import prepare_prediction_features

    return prepare_prediction_features(
        table,
        roster,
        sample_key=sample_key,
        unit_key=unit_key,
        population_key=population_key,
        feature_specs=feature_specs,
        index_definition=index_definition,
        measurement=measurement,
    )


def _prediction(predictors, audit, model):
    from ..analysis.prediction import predict_frozen_logistic

    return predict_frozen_logistic(predictors, audit, model)


def _evaluation(predictions, model, prediction_audit, outcomes, *, evaluation_plan):
    from ..analysis.prediction_evaluation import evaluate_frozen_binary

    return evaluate_frozen_binary(
        predictions, model, prediction_audit, outcomes, evaluation_plan=evaluation_plan
    )


def prediction_adapters(builder):
    return {
        "prediction_features": builder(
            ["Q18"],
            {"table": "table", "roster": "table"},
            {"predictors": "table", "selection": "table", "coverage": "table", "audit": "json"},
            _features,
            [
                "Explicit index specimen and fixed measurements; complete independent-unit roster without outcome columns or imputation.",
                "Measurement provenance and timing remain declarations; external-fixed features only in this branch.",
            ],
            parameter_validator=_validate_features,
        ),
        "frozen_logistic_prediction": builder(
            ["Q18"],
            {"predictors": "table", "audit": "json", "model": "json"},
            {"predictions": "table", "model": "json", "audit": "json"},
            _prediction,
            [
                "Frozen coefficients, centering/scaling and baseline incidence; no model development or outcome input.",
                "Known development-unit overlap is rejected; unknown roles prevent independent evaluation, not declaration-only prediction.",
            ],
            distributions=("scipy",),
        ),
        "binary_prediction_evaluation": builder(
            ["Q18"],
            {
                "predictions": "table",
                "model": "json",
                "prediction_audit": "json",
                "outcomes": "table",
            },
            {
                "metrics": "table",
                "thresholds": "table",
                "calibration": "table",
                "participants": "table",
                "bootstrap": "table",
                "audit": "json",
            },
            _evaluation,
            [
                "Fixed binary predictions evaluated on disjoint declared independent units; no fitting, threshold selection or recalibration.",
                "Complete coverage, fixed-bin calibration and paired iid-unit bootstrap are not proof of identity completeness, clinical utility or biological validity.",
            ],
            parameter_validator=_validate_evaluation,
            distributions=("scikit-learn",),
        ),
    }
