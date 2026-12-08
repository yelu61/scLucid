"""The DE adapter keeps collection identity and empty-selection diagnostics."""

import pytest

from scLucid.research.adapters import _adapter
from scLucid.research.de_adapters import de_adapters
from tests.analysis.test_de_gene_sets import collection, selection_parameters, source_result


def parameters(**overrides):
    return {
        **selection_parameters(),
        "collection_id": "fixture-v1",
        "min_set_size": 1,
        "max_set_size": None,
        **overrides,
    }


def test_de_enrichment_adapter_uses_actual_definition_and_source_audit():
    adapter = de_adapters(_adapter)["de_enrichment"]
    assert adapter.inputs == {"table": "table", "design": "json", "collection": "json"}
    assert adapter.questions == ("Q07",)
    options = parameters()
    adapter.validate(options)
    table, design = source_result()
    result = adapter.function(table, design, collection(), **options)
    assert set(result) == set(adapter.outputs)
    assert result["definition"]["genes"] == ["A"]
    assert result["definition"]["background"] == list("ABCD")
    assert result["table"].inference_level.eq("sample_level").all()
    assert result["audit"]["source_design_status"] == "REVIEW"


def test_adapter_empty_selection_is_a_result_and_collection_id_is_bound():
    adapter = de_adapters(_adapter)["de_enrichment"]
    table, design = source_result()
    result = adapter.function(table, design, collection(), **parameters(min_abs_effect=99))
    assert result["table"].empty
    assert result["audit"]["reason"] == "empty_selection"
    with pytest.raises(ValueError, match="collection"):
        adapter.function(table, design, collection(), **parameters(collection_id="other-version"))


def test_adapter_requires_every_scientific_selection_parameter():
    adapter = de_adapters(_adapter)["de_enrichment"]
    for key in parameters():
        missing = parameters()
        del missing[key]
        with pytest.raises(ValueError, match="Declare scientific parameters"):
            adapter.validate(missing)


@pytest.mark.parametrize(
    "override",
    [
        {"q_column": "pvals"},
        {"q_threshold": 1.1},
        {"min_abs_effect": -1},
        {"direction": "automatic"},
        {"min_set_size": True},
        {"max_set_size": 0},
    ],
)
def test_adapter_rejects_ambiguous_selection_rules_before_execution(override):
    with pytest.raises(ValueError):
        de_adapters(_adapter)["de_enrichment"].validate(parameters(**override))
