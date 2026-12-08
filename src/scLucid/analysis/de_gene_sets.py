"""Explicit pseudobulk DE selection and offline ORA without evidence promotion."""

from __future__ import annotations

from collections.abc import Mapping
from copy import deepcopy
from numbers import Real

import numpy as np
import pandas as pd

from .evidence_tables import _gene_ids, _positive_integer, _text, overrepresentation_table

__all__ = ["select_de_gene_set", "overrepresent_de_genes"]

_Q_COLUMNS = {"pvals_adj", "padj", "padj_within_group", "padj_global_by"}
_ORA_COLUMNS = [
    "term",
    "overlap_size",
    "query_size",
    "set_size",
    "background_size",
    "query_missing_size",
    "set_missing_size",
    "overlap_genes",
    "p_value",
    "q_value",
    "background_sha256",
    "query_sha256",
    "collection_id",
    "source_role",
    "multiplicity_family",
]


def _threshold(value, name, maximum=None):
    if (
        isinstance(value, bool)
        or not isinstance(value, Real)
        or not np.isfinite(value)
        or value < 0
        or (maximum is not None and value > maximum)
    ):
        raise ValueError(
            f"{name} must be finite nonnegative numeric"
            + (f" <= {maximum}" if maximum is not None else "")
        )
    return float(value)


def _selection_rules(
    group, condition1, condition2, q_column, q_threshold, min_abs_effect, direction
):
    for name, value in [("group", group), ("condition1", condition1), ("condition2", condition2)]:
        _text(value, name)
    if condition1 == condition2:
        raise ValueError("Declare two different conditions")
    if not isinstance(q_column, str) or q_column not in _Q_COLUMNS:
        raise ValueError(f"q_column must select a recorded adjusted-P column: {sorted(_Q_COLUMNS)}")
    if not isinstance(direction, str) or direction not in {"up", "down", "both"}:
        raise ValueError("direction must be up, down or both")
    return _threshold(q_threshold, "q_threshold", 1), _threshold(min_abs_effect, "min_abs_effect")


def _contrast_design(design, group, condition1, condition2):
    if not isinstance(design, Mapping) or not {
        "sample_col",
        "condition_key",
        "experimental_unit_col",
        "contrasts",
    }.issubset(design):
        raise ValueError("An explicit pseudobulk design audit is required")
    for name in ["sample_col", "condition_key", "experimental_unit_col"]:
        _text(design[name], f"design.{name}")
    contrasts = design["contrasts"]
    if isinstance(contrasts, Mapping):
        contrasts = list(contrasts.values())
    if not isinstance(contrasts, list) or any(not isinstance(item, Mapping) for item in contrasts):
        raise ValueError("Design contrasts must be recorded audit objects")
    matched = [
        item
        for item in contrasts
        if (item.get("group"), item.get("condition1"), item.get("condition2"))
        == (group, condition1, condition2)
    ]
    if len(matched) != 1:
        raise ValueError("Select exactly one recorded design group and directional contrast")
    result = deepcopy(dict(matched[0]))
    if result.get("contrast") != f"{condition2}_vs_{condition1}" or result.get("status") not in {
        "READY",
        "REVIEW",
        "BLOCKED",
    }:
        raise ValueError("Missing or inconsistent source contrast/status in design audit")
    if (
        result.get("experimental_unit_col", design["experimental_unit_col"])
        != design["experimental_unit_col"]
    ):
        raise ValueError("Contrast and parent design disagree on the experimental unit")
    return result


def select_de_gene_set(
    table: pd.DataFrame,
    *,
    design: dict,
    group: str,
    condition1: str,
    condition2: str,
    q_column: str,
    q_threshold: float,
    min_abs_effect: float,
    direction: str,
) -> dict:
    """Select one complete pseudobulk contrast with explicit adjusted-P/effect rules.

    Effects use the owning DE API's ``logfoldchanges = condition2 - condition1``.
    ``q_column`` selects a recorded adjusted-P column, never raw P values; it
    does not imply that Bonferroni-adjusted values are FDR estimates. Thresholds
    are inclusive, with strictly positive/negative effects for up/down.

    Background is every distinct gene in this contrast with finite raw P,
    selected adjusted P and effect, before significance/direction filtering.
    Count-filtered genes, failed tests, other groups and other contrasts cannot
    enter that universe. The source audit's row count protects against passing
    a significance-filtered table as the full tested universe.
    NaN test/effect values retain non-estimable rows. Infinite raw P, selected
    adjusted P or effect values are rejected explicitly before selection; they
    are invalid input, not evidence of an empty biological gene set.

    Scope, methods and recorded units are checked against ``design``. These
    checks do not independently establish the origin of externally supplied
    table/design pairs; workflow artifact bindings retain their content lineage.
    Original source inference and warnings are retained, including review and
    exploratory results. A blocked owner result may be a zero-column table.
    Inputs are not changed and thresholds are never relaxed.
    """
    q_threshold, min_abs_effect = _selection_rules(
        group, condition1, condition2, q_column, q_threshold, min_abs_effect, direction
    )
    source = _contrast_design(design, group, condition1, condition2)
    if not isinstance(table, pd.DataFrame) or not table.columns.is_unique:
        raise ValueError("Supply a DE table with unique columns")
    scope = ["group", "condition1", "condition2"]
    if table.empty:
        block = table.copy()
    elif not set(scope).issubset(table):
        raise ValueError("DE table is missing explicit group/condition scope")
    else:
        block = table.loc[
            table.group.eq(group)
            & table.condition1.eq(condition1)
            & table.condition2.eq(condition2)
        ].copy()
    audit = dict(
        schema_version="de-gene-selection-v1",
        group=group,
        condition1=condition1,
        condition2=condition2,
        contrast=f"{condition2}_vs_{condition1}",
        effect_direction=f"{condition2} - {condition1}",
        q_column=q_column,
        q_threshold=q_threshold,
        effect_column="logfoldchanges",
        min_abs_effect=min_abs_effect,
        direction=direction,
        universe_rule="finite raw P, selected adjusted P and effect in this complete contrast",
        source_design=source,
        source_design_status=source["status"],
        source_sample_col=design["sample_col"],
        source_condition_key=design["condition_key"],
        experimental_unit_col=design["experimental_unit_col"],
        source_binding="scope_checked; external origin is not independently verified",
        n_source_genes=len(block),
        n_tested_genes=0,
        n_selected_genes=0,
        inference_level="not_available",
        claim_level="not_available",
        source_claim_levels=[],
        valid_for_publication_inference=False,
        pseudoreplication_warning=False,
        scientific_validation="NOT_EVALUATED",
    )
    if source["status"] == "BLOCKED":
        if not block.empty:
            raise ValueError("Blocked design conflicts with nonempty DE rows")
        audit.update(status="non_estimable", reason="source_non_estimable")
        return {"genes": [], "background": [], "selection": block, "audit": audit}
    expected_count = source.get("n_tested_genes")
    if type(expected_count) is not int or expected_count < 0 or expected_count != len(block):
        raise ValueError("DE rows do not match design n_tested_genes; supply the full contrast")
    if block.empty:
        audit.update(status="non_estimable", reason="no_tested_genes")
        return {"genes": [], "background": [], "selection": block, "audit": audit}
    required = {
        "names",
        "groupby",
        "contrast",
        "direction",
        "logfoldchanges",
        "pvals",
        q_column,
        "method",
        "experimental_unit_col",
        "n_experimental_units_condition1",
        "n_experimental_units_condition2",
        "inference_level",
        "claim_level",
        "valid_for_publication_inference",
        "pseudoreplication_warning",
    }
    if not required.issubset(block):
        raise ValueError(f"DE table is missing source columns: {sorted(required - set(block))}")
    _gene_ids(block.names, "DE names", unique=True)
    for column, expected in {
        "groupby": source.get("groupby"),
        "contrast": audit["contrast"],
        "direction": audit["effect_direction"],
        "experimental_unit_col": design["experimental_unit_col"],
    }.items():
        if expected is None or not block[column].eq(expected).all():
            raise ValueError(f"DE rows and design disagree on {column}")
    units = source.get("experimental_units_per_condition", {})
    for index, condition in enumerate([condition1, condition2], 1):
        expected = units.get(condition)
        if (
            type(expected) is not int
            or expected < 0
            or not block[f"n_experimental_units_condition{index}"].eq(expected).all()
        ):
            raise ValueError("DE rows and design disagree on independent-unit counts")
    methods = source.get("method_used")
    if not isinstance(methods, list) or set(block.method) != set(methods):
        raise ValueError("DE methods do not match the design audit")
    for column in ["inference_level", "claim_level", "method"]:
        if block[column].isna().any() or any(
            not isinstance(value, str) or not value.strip() for value in block[column]
        ):
            raise ValueError(f"Complete source {column} required")
    if block.inference_level.nunique() != 1:
        raise ValueError("One contrast cannot silently mix source inference levels")
    for column in ["valid_for_publication_inference", "pseudoreplication_warning"]:
        if not pd.api.types.is_bool_dtype(block[column]) or block[column].isna().any():
            raise ValueError(f"Complete boolean source {column} required")
    numeric = {}
    for column in ["pvals", q_column, "logfoldchanges"]:
        if pd.api.types.is_bool_dtype(block[column]):
            raise ValueError(f"Source {column} must be numeric, not boolean")
        try:
            numeric[column] = pd.to_numeric(block[column], errors="raise").to_numpy(
                dtype=float, na_value=np.nan
            )
        except (TypeError, ValueError) as exc:
            raise ValueError(f"Source {column} must contain numeric test values") from exc
        if np.isinf(numeric[column]).any():
            raise ValueError(
                f"Source {column} contains infinite values; expected finite values or NaN"
            )
    for column in ["pvals", q_column]:
        values = numeric[column]
        if (np.isfinite(values) & ((values < 0) | (values > 1))).any():
            raise ValueError(f"Source {column} has probability values outside [0, 1]")
    tested = np.logical_and.reduce([np.isfinite(values) for values in numeric.values()])
    effect = numeric["logfoldchanges"]
    sign = (
        effect > 0
        if direction == "up"
        else effect < 0 if direction == "down" else np.ones(len(block), dtype=bool)
    )
    selected = (
        tested & (numeric[q_column] <= q_threshold) & (np.abs(effect) >= min_abs_effect) & sign
    )
    block["tested"] = tested
    block["selected"] = selected
    block["status"] = np.where(tested, "ok", "non_estimable")
    block["selection_reason"] = np.select(
        [~tested, numeric[q_column] > q_threshold, np.abs(effect) < min_abs_effect, ~sign],
        [
            "nonfinite_test_or_effect",
            "adjusted_p_above_threshold",
            "effect_below_threshold",
            "opposite_direction",
        ],
        default="selected",
    )
    genes = sorted(block.loc[selected, "names"].tolist())
    background = sorted(block.loc[tested, "names"].tolist())
    claims = sorted(block.claim_level.unique().tolist())
    audit.update(
        status="ok" if genes else "empty_selection" if background else "non_estimable",
        reason=(
            ""
            if genes
            else "no_genes_meet_prespecified_rules" if background else "no_finite_tested_genes"
        ),
        n_tested_genes=len(background),
        n_selected_genes=len(genes),
        excluded_nonfinite_genes=sorted(block.loc[~tested, "names"].tolist()),
        inference_level=block.inference_level.iloc[0],
        source_claim_levels=claims,
        claim_level=claims[0] if len(claims) == 1 else "review_required_condition_inference",
        valid_for_publication_inference=bool(block.valid_for_publication_inference.all()),
        pseudoreplication_warning=bool(block.pseudoreplication_warning.any()),
    )
    return {"genes": genes, "background": background, "selection": block, "audit": audit}


def overrepresent_de_genes(
    selection: dict,
    *,
    collection: dict,
    collection_id: str,
    min_set_size: int,
    max_set_size: int | None,
) -> dict:
    """Annotate an explicit DE selection while retaining its source evidence level.

    ``collection`` contains exactly ``collection_id`` and ``gene_sets``; the ID
    must match the separately declared versioned collection. No selected genes
    or no finite tested universe returns empty annotation with non-estimable
    audit status, without hypergeometric tests or threshold changes. Nonempty
    selections use the existing ORA implementation and its complete eligible-set
    BH family. Source inference labels/flags are propagated, never upgraded.
    """
    _text(collection_id, "collection_id")
    if (
        not isinstance(collection, Mapping)
        or set(collection) != {"collection_id", "gene_sets"}
        or collection["collection_id"] != collection_id
    ):
        raise ValueError(
            "Declare a versioned collection whose collection_id matches the parameters"
        )
    gene_sets = collection["gene_sets"]
    if not isinstance(gene_sets, Mapping) or not gene_sets:
        raise ValueError("collection gene_sets must be a nonempty mapping")
    normalized = {}
    for term, genes in gene_sets.items():
        _text(term, "gene-set name")
        normalized[term] = _gene_ids(genes, f"gene_sets[{term!r}]", empty=True)
    min_set_size = _positive_integer(min_set_size, "min_set_size")
    if max_set_size is not None:
        max_set_size = _positive_integer(max_set_size, "max_set_size")
        if max_set_size < min_set_size:
            raise ValueError("max_set_size must be at least min_set_size")
    if not isinstance(selection, Mapping) or not {"genes", "background", "audit"}.issubset(
        selection
    ):
        raise ValueError("Supply a recorded DE gene selection")
    audit = deepcopy(selection["audit"])
    if audit.get("schema_version") != "de-gene-selection-v1":
        raise ValueError("Not a supported DE gene selection audit")
    genes = _gene_ids(selection["genes"], "selected genes", empty=True, unique=True)
    background = _gene_ids(selection["background"], "tested background", empty=True, unique=True)
    if (
        not set(genes).issubset(background)
        or len(genes) != audit["n_selected_genes"]
        or len(background) != audit["n_tested_genes"]
    ):
        raise ValueError("Selected genes/background conflict with the recorded audit")
    definition = {"genes": genes, "background": background, "gene_sets": normalized}
    source_role = f"pseudobulk DE; inference_level={audit['inference_level']}; source_design_status={audit['source_design_status']}"
    audit.update(
        collection_id=collection_id,
        min_set_size=min_set_size,
        max_set_size=max_set_size,
        selection_status=audit["status"],
        evidence_scope="conditional gene-set representation; no independent validation",
    )
    if genes and background:
        table = overrepresentation_table(
            **definition,
            collection_id=collection_id,
            source_role=source_role,
            min_set_size=min_set_size,
            max_set_size=max_set_size,
        )
        audit.update(
            status="ok" if len(table) else "non_estimable",
            reason="" if len(table) else "no_eligible_gene_sets",
        )
    else:
        table = pd.DataFrame(columns=_ORA_COLUMNS)
        audit.update(
            status="non_estimable",
            reason="empty_selection" if background else "source_non_estimable",
        )
    for field in [
        "inference_level",
        "claim_level",
        "valid_for_publication_inference",
        "pseudoreplication_warning",
        "source_design_status",
    ]:
        table[field] = audit[field]
    table["status"], table["reason"] = audit["status"], audit["reason"]
    table["scientific_validation"] = "NOT_EVALUATED"
    table.attrs["de_selection"] = audit
    return {"table": table, "definition": definition, "audit": audit}
