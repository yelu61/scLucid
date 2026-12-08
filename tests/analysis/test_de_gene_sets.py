"""DE-to-ORA selection keeps its tested universe and source evidence boundaries."""

from copy import deepcopy

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from scLucid.analysis.de_gene_sets import overrepresent_de_genes, select_de_gene_set


def source_result():
    table = pd.DataFrame(
        {
            "names": list("ABCDEF"),
            "group": "all",
            "groupby": "all",
            "condition1": "control",
            "condition2": "treatment",
            "contrast": "treatment_vs_control",
            "direction": "treatment - control",
            "logfoldchanges": [2.0, -2.0, 1.0, 0.5, 3.0, np.nan],
            "pvals": [0.001, 0.002, 0.2, 0.03, np.nan, 0.01],
            "pvals_adj": [0.01, 0.02, 0.3, 0.04, np.nan, 0.02],
            "method": "welch_logcpm_n3plus",
            "experimental_unit_col": "patient",
            "n_experimental_units_condition1": 4,
            "n_experimental_units_condition2": 4,
            "inference_level": "sample_level",
            "claim_level": "review_required_condition_inference",
            "valid_for_publication_inference": [True] * 4 + [False] * 2,
            "pseudoreplication_warning": False,
        }
    )
    design = {
        "sample_col": "sample",
        "condition_key": "condition",
        "experimental_unit_col": "patient",
        "contrasts": {
            "0": {
                "group": "all",
                "groupby": "all",
                "condition1": "control",
                "condition2": "treatment",
                "contrast": "treatment_vs_control",
                "status": "REVIEW",
                "reason": "Two non-estimable genes",
                "experimental_unit_col": "patient",
                "experimental_units_per_condition": {"control": 4, "treatment": 4},
                "method_used": ["welch_logcpm_n3plus"],
                "n_tested_genes": len(table),
            }
        },
    }
    return table, design


def selection_parameters(**overrides):
    return {
        "group": "all",
        "condition1": "control",
        "condition2": "treatment",
        "q_column": "pvals_adj",
        "q_threshold": 0.05,
        "min_abs_effect": 1.0,
        "direction": "up",
        **overrides,
    }


def collection():
    return {"collection_id": "fixture-v1", "gene_sets": {"hit": ["A", "C"], "none": ["B", "D"]}}


def enrich(selection, **overrides):
    return overrepresent_de_genes(
        selection,
        collection=collection(),
        collection_id="fixture-v1",
        min_set_size=1,
        max_set_size=None,
        **overrides,
    )


def test_selection_uses_all_finite_tested_genes_before_significance_and_direction():
    table, design = source_result()
    original, original_design = table.copy(deep=True), deepcopy(design)
    selected = select_de_gene_set(table, design=design, **selection_parameters())
    assert selected["genes"] == ["A"]
    assert selected["background"] == list("ABCD")
    assert selected["audit"]["n_source_genes"] == 6
    assert selected["audit"]["n_tested_genes"] == 4
    assert selected["audit"]["n_selected_genes"] == 1
    assert selected["selection"].set_index("names").loc["E", "status"] == "non_estimable"
    pd.testing.assert_frame_equal(table, original)
    assert design == original_design

    result = enrich(selected)
    annotation = result["table"].set_index("term")
    assert set(result["definition"]) == {"genes", "background", "gene_sets"}
    assert annotation.loc["hit", "p_value"] == 0.5
    assert annotation.loc["none", "p_value"] == 1
    assert annotation.q_value.eq(1).all()
    assert annotation.inference_level.eq("sample_level").all()
    assert not annotation.valid_for_publication_inference.any()
    assert annotation.source_design_status.eq("REVIEW").all()
    assert result["audit"]["scientific_validation"] == "NOT_EVALUATED"


@pytest.mark.parametrize("direction,expected", [("down", ["B"]), ("both", ["A", "B"])])
def test_selection_direction_is_explicit(direction, expected):
    table, design = source_result()
    result = select_de_gene_set(table, design=design, **selection_parameters(direction=direction))
    assert result["genes"] == expected
    assert result["background"] == list("ABCD")


def test_other_groups_and_contrasts_do_not_enter_the_tested_universe():
    table, design = source_result()
    other_group = table.assign(group="other", names=lambda frame: "other_" + frame.names)
    reverse = table.assign(
        condition1="treatment",
        condition2="control",
        contrast="control_vs_treatment",
        direction="control - treatment",
        names=lambda frame: "reverse_" + frame.names,
    )
    result = select_de_gene_set(
        pd.concat([other_group, reverse, table], ignore_index=True),
        design=design,
        **selection_parameters(),
    )
    assert result["genes"] == ["A"]
    assert result["background"] == list("ABCD")


def test_explicit_adjusted_p_column_cannot_silently_revert_to_within_group_values():
    table, design = source_result()
    table["padj_global_by"] = [0.2, 0.2, 0.7, 0.5, np.nan, np.nan]
    result = select_de_gene_set(
        table, design=design, **selection_parameters(q_column="padj_global_by")
    )
    assert result["genes"] == []
    assert result["audit"]["status"] == "empty_selection"
    assert result["audit"]["q_column"] == "padj_global_by"


def test_empty_selection_is_reported_without_hypergeometric_testing(monkeypatch):
    table, design = source_result()
    selected = select_de_gene_set(table, design=design, **selection_parameters(min_abs_effect=99))

    def unexpected_test(*args, **kwargs):
        raise AssertionError("Empty selection must not run hypergeometric testing")

    monkeypatch.setattr("scLucid.analysis.evidence_tables.hypergeom.sf", unexpected_test)
    result = enrich(selected)
    assert result["table"].empty
    assert result["definition"]["genes"] == []
    assert result["definition"]["background"] == list("ABCD")
    assert result["audit"]["status"] == "non_estimable"
    assert result["audit"]["reason"] == "empty_selection"
    assert result["audit"]["min_abs_effect"] == 99


def test_no_finite_tested_genes_does_not_become_a_zero_effect_result():
    table, design = source_result()
    table["pvals"] = table["pvals_adj"] = np.nan
    selected = select_de_gene_set(table, design=design, **selection_parameters())
    assert selected["audit"]["reason"] == "no_finite_tested_genes"
    result = enrich(selected)
    assert result["definition"]["background"] == []
    assert result["table"].empty
    assert result["audit"]["status"] == "non_estimable"


@pytest.mark.parametrize("column", ["logfoldchanges", "pvals", "pvals_adj", "padj_global_by"])
@pytest.mark.parametrize("value", [np.inf, -np.inf], ids=["positive_inf", "negative_inf"])
def test_selection_rejects_infinite_test_or_effect_values(column, value):
    table, design = source_result()
    q_column = "padj_global_by" if column == "padj_global_by" else "pvals_adj"
    table[q_column] = table.pvals_adj.copy()
    table.loc[0, column] = value
    original = table.copy(deep=True)

    with pytest.raises(ValueError, match=f"Source {column} contains infinite values"):
        select_de_gene_set(table, design=design, **selection_parameters(q_column=q_column))

    pd.testing.assert_frame_equal(table, original)


@pytest.mark.parametrize("column", ["logfoldchanges", "pvals", "pvals_adj", "padj_global_by"])
def test_nan_test_or_effect_remains_non_estimable_and_can_be_saved(tmp_path, column):
    from scLucid.utils._table_io import read_table, write_table

    table, design = source_result()
    q_column = "padj_global_by" if column == "padj_global_by" else "pvals_adj"
    table[q_column] = table.pvals_adj.copy()
    table.loc[0, column] = np.nan
    selected = select_de_gene_set(table, design=design, **selection_parameters(q_column=q_column))
    assert selected["selection"].set_index("names").loc["A", "status"] == "non_estimable"
    assert "A" not in selected["background"]
    assert selected["genes"] == []
    assert selected["audit"]["status"] == "empty_selection"

    path = tmp_path / "selection.json"
    write_table(path, selected["selection"])
    pd.testing.assert_frame_equal(read_table(path), selected["selection"], check_exact=True)


def test_blocked_design_accepts_owner_zero_column_empty_result(monkeypatch):
    _, design = source_result()
    audit = design["contrasts"]["0"]
    audit.update(status="BLOCKED", reason="Insufficient independent units")
    del audit["n_tested_genes"]
    del audit["method_used"]
    selected = select_de_gene_set(pd.DataFrame(), design=design, **selection_parameters())
    assert selected["genes"] == selected["background"] == []
    assert selected["audit"]["status"] == "non_estimable"
    assert selected["audit"]["source_design"]["reason"] == audit["reason"]
    assert enrich(selected)["audit"]["reason"] == "source_non_estimable"


def test_exploratory_source_inference_is_preserved_in_annotation():
    table, design = source_result()
    table["inference_level"] = "exploratory_cell_level"
    table["claim_level"] = "exploratory_hypothesis_generation"
    table["valid_for_publication_inference"] = False
    table["pseudoreplication_warning"] = True
    result = enrich(select_de_gene_set(table, design=design, **selection_parameters()))
    assert result["table"].inference_level.eq("exploratory_cell_level").all()
    assert result["table"].claim_level.eq("exploratory_hypothesis_generation").all()
    assert result["table"].pseudoreplication_warning.all()
    assert not result["table"].valid_for_publication_inference.any()


@pytest.mark.parametrize("fault", ["design", "scope", "q_column", "duplicate", "count", "unit"])
def test_selection_rejects_missing_or_conflicting_source_contract(fault):
    table, design = source_result()
    parameters = selection_parameters()
    if fault == "design":
        design = {}
    elif fault == "scope":
        parameters["condition2"] = "other"
    elif fault == "q_column":
        parameters["q_column"] = "pvals"
    elif fault == "duplicate":
        table.loc[1, "names"] = "A"
    elif fault == "count":
        table = table.iloc[:2]
    elif fault == "unit":
        table.loc[0, "n_experimental_units_condition1"] = 40
    with pytest.raises(ValueError):
        select_de_gene_set(table, design=design, **parameters)


def test_real_pseudobulk_output_supports_the_selection_contract():
    from scLucid.analysis import PseudobulkDEConfig, run_pseudobulk_de

    rng = np.random.default_rng(67)
    obs = pd.DataFrame(
        [
            {
                "sample": f"s{i}",
                "patient": f"p{i}",
                "condition": "control" if i < 4 else "treatment",
            }
            for i in range(8)
            for _ in range(6)
        ],
        index=[f"c{i}" for i in range(48)],
    )
    counts = rng.poisson(20, size=(48, 5)).astype(float)
    counts[24:, 0] += 20
    data = ad.AnnData(counts, obs=obs, var=pd.DataFrame(index=[f"G{i}" for i in range(5)]))
    data.layers["counts"] = counts.copy()
    table = run_pseudobulk_de(
        data,
        config=PseudobulkDEConfig(
            sample_col="sample",
            condition_key="condition",
            experimental_unit_col="patient",
            contrasts=[("control", "treatment")],
            layer="counts",
            use_raw=False,
            method="welch_logcpm",
            min_counts=0,
            min_cells_per_sample=2,
            min_samples_per_condition=3,
            fallback_to_cell_level=False,
        ),
    )
    design = data.uns["sclucid"]["analysis"]["de"]["pseudobulk_de_design"]
    selected = select_de_gene_set(table, design=design, **selection_parameters(min_abs_effect=0.5))
    assert selected["genes"] == ["G0"]
    assert selected["background"] == [f"G{i}" for i in range(5)]
    assert selected["audit"]["inference_level"] == "sample_level"
