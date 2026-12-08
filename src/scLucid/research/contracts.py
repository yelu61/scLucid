"""Shared legacy Q1 design contract; no scientific eligibility certification."""


def resolve_design_branch(spec):
    """Identify the supported execution contract, not certify study eligibility."""
    expected = {
        "welch": "independent_two_condition",
        "paired_t": "paired_two_condition",
    }[spec["design"]["method"]]
    if "design_branch" not in spec:
        return {"id": expected, "version": 1, "declaration": "legacy_method_mapping"}
    branch = spec["design_branch"]
    if (
        not isinstance(branch, dict)
        or set(branch) != {"id", "version"}
        or branch["id"] != expected
        or type(branch["version"]) is not int
        or branch["version"] != 1
    ):
        raise ValueError(
            f"design_branch must declare id={expected!r}, version=1 for the chosen method; "
            "group-change, adjusted and multi-visit branches are not supported by this entrypoint"
        )
    return {**branch, "declaration": "explicit"}


def validate_spec(spec):
    """Require a declared measurement and supported design; never infer them."""
    for key in ("question", "input_path"):
        if not isinstance(spec.get(key), str) or not spec[key].strip():
            raise ValueError(f"Declare {key} in the Q1 specification")
    provenance = spec["provenance"]
    for key in ("source", "assay", "annotation", "design_limitations", "evidence_role"):
        if not isinstance(provenance.get(key), str) or not provenance[key].strip():
            raise ValueError(f"Declare provenance.{key}; unknown provenance is not approval")
    design = spec["design"]
    required = {
        "score_keys",
        "sample_col",
        "population_col",
        "condition_col",
        "contrasts",
        "experimental_unit_col",
        "method",
        "min_samples_per_condition",
    }
    if not required.issubset(design) or set(design) - required - {"pairing_col"}:
        raise ValueError(
            "Declare only the supported Q1 design fields; covariate models are unsupported"
        )
    if design["method"] not in {"welch", "paired_t"}:
        raise ValueError("Explicitly choose welch or paired_t")
    if (design["method"] == "paired_t") != bool(design.get("pairing_col")):
        raise ValueError(
            "paired_t requires the actual pairing column; Welch must not ignore pairing"
        )
    resolve_design_branch(spec)
    definitions = provenance.get("score_definitions", {})
    if set(definitions) != set(design["score_keys"]) or any(
        not isinstance(value, str) or not value.strip() for value in definitions.values()
    ):
        raise ValueError(
            "Define every score: feature/gene set, method, expression source and version"
        )
    if set(spec["features"]) != {"min_cells", "pseudocount", "denominator"}:
        raise ValueError("Declare min_cells, pseudocount and the fixed denominator")
