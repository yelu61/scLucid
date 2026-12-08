"""Explicit Q04 pseudobulk evidence selection into Q07 offline enrichment."""

from __future__ import annotations


def _validate_parameters(parameters):
    from ..analysis.de_gene_sets import _selection_rules
    from ..analysis.evidence_tables import _positive_integer, _text

    _selection_rules(
        **{
            key: parameters[key]
            for key in [
                "group",
                "condition1",
                "condition2",
                "q_column",
                "q_threshold",
                "min_abs_effect",
                "direction",
            ]
        }
    )
    _text(parameters["collection_id"], "collection_id")
    minimum = _positive_integer(parameters["min_set_size"], "min_set_size")
    if parameters["max_set_size"] is not None:
        maximum = _positive_integer(parameters["max_set_size"], "max_set_size")
        if maximum < minimum:
            raise ValueError("max_set_size must be at least min_set_size")


def _de_enrichment(
    table,
    design,
    collection,
    *,
    group,
    condition1,
    condition2,
    q_column,
    q_threshold,
    min_abs_effect,
    direction,
    collection_id,
    min_set_size,
    max_set_size,
):
    from ..analysis.de_gene_sets import overrepresent_de_genes, select_de_gene_set

    selected = select_de_gene_set(
        table,
        design=design,
        group=group,
        condition1=condition1,
        condition2=condition2,
        q_column=q_column,
        q_threshold=q_threshold,
        min_abs_effect=min_abs_effect,
        direction=direction,
    )
    result = overrepresent_de_genes(
        selected,
        collection=collection,
        collection_id=collection_id,
        min_set_size=min_set_size,
        max_set_size=max_set_size,
    )
    return {**result, "selection": selected["selection"]}


def de_adapters(builder):
    return {
        "de_enrichment": builder(
            ["Q07"],
            {"table": "table", "design": "json", "collection": "json"},
            {"table": "table", "selection": "table", "definition": "json", "audit": "json"},
            _de_enrichment,
            [
                "Prespecified adjusted-P/effect selection uses only this contrast's finite tested genes; "
                "ORA inherits source inference and review limits. Empty selections are non-estimable, "
                "not evidence of absent biology; no automatic threshold relaxation."
            ],
            parameter_validator=_validate_parameters,
        )
    }
