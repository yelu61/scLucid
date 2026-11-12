"""Proportion configuration must survive direct and workflow handoffs."""

import pytest

import scLucid.analysis as analysis
from scLucid.analysis.config import AnalysisWorkflowConfig
from scLucid.analysis.config import ProportionConfig as WorkflowProportionConfig
from scLucid.analysis.proportion.config import ProportionConfig

KEYS = dict(celltype_col="cell_type", sample_col="sample", condition_col="condition")


@pytest.mark.parametrize("config_type", [ProportionConfig, WorkflowProportionConfig])
def test_proportion_configuration_preserves_reporting_fields(config_type):
    options = dict(
        correction_scope="per_test",
        analysis_level="sample",
        sample_plot_style="stacked",
        sample_palette={"p1": "blue"},
        celltype_order=["T", "B"],
        condition_order=["pre", "post"],
        timepoint_order=["baseline", "followup"],
        volcano_effect_col="mean_diff",
        effect_size_threshold=0.25,
        figsize=(10, 5),
        export_format="csv",
    )
    config = config_type(**KEYS, **options)
    restored = config_type.model_validate_json(config.model_dump_json())
    for key, value in options.items():
        assert restored.model_dump()[key] == value


def test_direct_configuration_is_accepted_by_analysis_workflow():
    direct = ProportionConfig(**KEYS, plot_types=[], auto_configure=False)
    workflow = AnalysisWorkflowConfig(proportion=direct)
    assert workflow.proportion.model_dump() == direct.model_dump()


def test_existing_plot_profiles_and_export_route_are_preserved():
    direct = ProportionConfig(**KEYS)
    workflow = WorkflowProportionConfig(**KEYS)
    assert analysis.ProportionConfig is ProportionConfig
    assert direct.plot_types == ["counts", "bar", "bar_composition", "box", "diff"]
    assert workflow.plot_types == [
        "counts", "bar", "bar_composition", "box", "alluvial", "diff"
    ]
    direct.plot_types.clear()
    assert ProportionConfig(**KEYS).plot_types


def test_analysis_exports_have_no_duplicate_names():
    assert len(analysis.__all__) == len(set(analysis.__all__))
