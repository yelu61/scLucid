"""Tests for the analysis workflow."""

from unittest.mock import patch

import numpy as np
import pytest
import scanpy as sc

from scLucid.analysis.config import (
    AnalysisWorkflowConfig,
    AnnotationConfig,
    ClusteringConfig,
    ProportionConfig,
)
from scLucid.analysis.workflow import (
    WorkflowError,
    _resolve_analysis_steps,
    compare_clustering_resolutions,
    run_custom_analysis,
    run_pseudobulk_first_analysis,
    run_standard_analysis,
)


def test_skip_steps_filters_configured_defaults_without_enabling_optional_steps():
    """An empty/partial skip list must not activate opt-in analysis stages."""
    config = AnalysisWorkflowConfig(
        annotation=None,
        characterize=False,
        run_clustering_review=False,
        run_proportion=False,
        pseudobulk_first=False,
        run_malignancy_interpretation=False,
    )

    assert _resolve_analysis_steps(None, [], config) == ["clustering", "markers"]
    assert _resolve_analysis_steps(None, ["markers"], config) == ["clustering"]


def _make_preprocessed_adata(n_obs=200, n_vars=500):
    """Create minimal preprocessed AnnData suitable for analysis."""
    import anndata

    counts = np.random.poisson(5, size=(n_obs, n_vars)).astype(np.float32)
    adata = anndata.AnnData(X=counts)
    adata.obs_names = [f"cell_{i}" for i in range(n_obs)]
    adata.var_names = [f"gene_{i}" for i in range(n_vars)]
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=50, flavor="seurat")
    adata.layers["normalized"] = adata.X.copy()
    sc.pp.scale(adata)
    sc.tl.pca(adata, svd_solver="arpack")
    sc.pp.neighbors(adata)
    adata.raw = adata
    return adata


def test_run_standard_analysis_passes_annotation_config():
    """Verify that a Pydantic AnnotationConfig object is passed through to run_annotation."""
    adata = _make_preprocessed_adata()
    custom_annotation = AnnotationConfig(
        cluster_key="leiden_clusters",
        key_added="my_cell_type",
        run_scoring=False,
        final_method="celltypist",
        celltypist_model="Immune_All_Low.pkl",
        expression_layer="normalized",
    )
    workflow_config = AnalysisWorkflowConfig(
        clustering=ClusteringConfig(key_added="leiden_clusters"),
        annotation=custom_annotation,
    )

    with patch("scLucid.analysis.workflow.run_annotation") as mock_run_annotation:
        mock_run_annotation.return_value = adata
        _ = run_standard_analysis(adata, config=workflow_config)

        assert mock_run_annotation.called, "run_annotation was not called"
        _, kwargs = mock_run_annotation.call_args
        passed_config = kwargs.get("config")
        assert isinstance(
            passed_config, AnnotationConfig
        ), f"Expected AnnotationConfig, got {type(passed_config)}"
        assert passed_config.key_added == "my_cell_type"
        assert passed_config.run_scoring is False
        assert passed_config.final_method == "celltypist"


def test_run_standard_analysis_passes_dict_annotation_config():
    """Verify that a dict-based annotation config is converted and passed through."""
    adata = _make_preprocessed_adata()
    workflow_config = AnalysisWorkflowConfig(
        clustering=ClusteringConfig(key_added="leiden_clusters"),
        annotation={
            "key_added": "dict_cell_type",
            "run_scoring": False,
            "final_method": "celltypist",
            "expression_layer": "normalized",
        },
    )

    with patch("scLucid.analysis.workflow.run_annotation") as mock_run_annotation:
        mock_run_annotation.return_value = adata
        _ = run_standard_analysis(adata, config=workflow_config)

        assert mock_run_annotation.called
        _, kwargs = mock_run_annotation.call_args
        passed_config = kwargs.get("config")
        assert isinstance(passed_config, AnnotationConfig)
        assert passed_config.key_added == "dict_cell_type"


def test_run_standard_analysis_marker_step_requires_existing_cluster_key():
    """Marker-only runs should fail clearly when no cluster labels exist."""
    adata = _make_preprocessed_adata()
    workflow_config = AnalysisWorkflowConfig(
        clustering=ClusteringConfig(key_added="missing_clusters"),
        annotation=None,
        characterize=False,
    )

    with pytest.raises(WorkflowError, match="requires clustering results"):
        run_standard_analysis(
            adata,
            config=workflow_config,
            steps=["markers"],
            show_progress=False,
        )


class TestRunStandardAnalysisErrorHandling:
    """Test error recovery and resume behavior."""

    def test_error_recovery_requires_save_dir(self):
        """ValueError when error_recovery=True and on_error='save' without recovery_save_dir."""
        adata = _make_preprocessed_adata()
        with pytest.raises(ValueError, match="recovery_save_dir"):
            run_standard_analysis(
                adata,
                error_recovery=True,
                on_error="save",
            )

    def test_on_error_raise_propagates(self):
        """Default on_error='raise' propagates exceptions."""
        adata = _make_preprocessed_adata()
        with patch("scLucid.analysis.workflow.cluster_cells") as mock_cluster:
            mock_cluster.side_effect = RuntimeError("cluster fail")
            with pytest.raises(WorkflowError, match="cluster fail"):
                run_standard_analysis(adata)

    def test_workflow_stores_config(self):
        """Executed config stored in adata.uns."""
        adata = _make_preprocessed_adata()
        config = AnalysisWorkflowConfig.quick(run_annotation=False)
        result = run_standard_analysis(adata, config=config)
        assert "sclucid" in result.uns
        assert "workflow_config" in result.uns["sclucid"]["analysis"]
        assert "steps_executed" in result.uns["sclucid"]["analysis"]


class TestRunCustomAnalysis:
    """Test run_custom_analysis entry point."""

    def test_runs_clustering_step(self):
        """Custom analysis with clustering step only."""
        adata = _make_preprocessed_adata()
        result = run_custom_analysis(
            adata,
            steps=["clustering"],
            step_configs={"clustering": {"method": "leiden", "resolution": 0.8}},
        )
        assert "leiden_clusters" in result.obs.columns

    def test_runs_resolution_step(self):
        """Custom analysis with resolution search step."""
        adata = _make_preprocessed_adata()
        result = run_custom_analysis(
            adata,
            steps=["resolution"],
        )
        # Resolution search stores results in uns
        assert "sclucid" in result.uns

    def test_unknown_step_raises(self):
        """Unknown custom steps should fail clearly instead of being silently skipped."""
        adata = _make_preprocessed_adata()
        with pytest.raises(ValueError, match="Invalid step names"):
            run_custom_analysis(adata, steps=["unknown_step"])

    def test_scoring_step_requires_gene_sets(self):
        """Scoring step warns and skips if no gene_sets provided."""
        adata = _make_preprocessed_adata()
        result = run_custom_analysis(adata, steps=["scoring"])
        assert isinstance(result, type(adata))

    def test_markers_step_prefers_leiden_clusters_default(self):
        """Marker workflow defaults to the repository's cluster key."""
        adata = _make_preprocessed_adata()
        adata.obs["leiden_clusters"] = np.where(np.arange(adata.n_obs) % 2 == 0, "0", "1").astype(
            object
        )
        adata.obs["leiden_clusters"] = adata.obs["leiden_clusters"].astype("category")

        with patch("scLucid.analysis.workflow.find_markers") as mock_find_markers:
            mock_find_markers.return_value = {"0": []}
            run_custom_analysis(adata, steps=["markers"])

            passed_config = mock_find_markers.call_args.args[1]
            assert passed_config.groupby == "leiden_clusters"

    def test_characterization_step_passes_save_dir_and_cluster_key(self, tmp_path):
        """Characterization workflow forwards save_dir and uses leiden_clusters by default."""
        adata = _make_preprocessed_adata()
        adata.obs["leiden_clusters"] = np.where(np.arange(adata.n_obs) % 2 == 0, "0", "1").astype(
            object
        )
        adata.obs["leiden_clusters"] = adata.obs["leiden_clusters"].astype("category")

        with patch("scLucid.analysis.workflow.characterize_clusters") as mock_characterize:
            mock_characterize.return_value = adata
            run_custom_analysis(
                adata,
                steps=["characterization"],
                save_dir=tmp_path,
            )

            kwargs = mock_characterize.call_args.kwargs
            assert kwargs["groupby"] == "leiden_clusters"
            assert kwargs["save_path"] == tmp_path


class TestCompareClusteringResolutions:
    """Test compare_clustering_resolutions utility."""

    def test_returns_dataframe(self):
        """Returns a DataFrame with expected columns."""
        adata = _make_preprocessed_adata(n_obs=100)
        df = compare_clustering_resolutions(
            adata,
            resolutions=[0.4, 0.8, 1.2],
            show_progress=False,
        )
        assert len(df) == 3
        assert "resolution" in df.columns
        assert "n_clusters" in df.columns

    def test_custom_metrics(self):
        """Only requested metrics are computed."""
        adata = _make_preprocessed_adata(n_obs=100)
        df = compare_clustering_resolutions(
            adata,
            resolutions=[0.5, 1.0],
            metrics=["n_clusters"],
            show_progress=False,
        )
        assert "n_clusters" in df.columns
        assert "silhouette" not in df.columns

    def test_saves_to_file(self, tmp_path):
        """Results saved when save_path provided."""
        adata = _make_preprocessed_adata(n_obs=100)
        out = tmp_path / "resolutions.csv"
        compare_clustering_resolutions(
            adata,
            resolutions=[0.5],
            save_path=out,
            show_progress=False,
        )
        assert out.exists()


class TestWorkflowKwargs:
    """Test kwargs override behavior in workflow functions."""

    def test_kwargs_override_config_values(self):
        """run_standard_analysis kwargs override top-level config fields."""
        adata = _make_preprocessed_adata()
        config = AnalysisWorkflowConfig.quick(run_annotation=False)
        # Override save_dir via kwargs (top-level field)
        with patch("scLucid.analysis.workflow.cluster_cells") as mock_cluster:
            patched = adata.copy()
            patched.obs["leiden_clusters"] = "0"
            mock_cluster.return_value = patched
            result = run_standard_analysis(adata, config=config, save_dir="./override")
            assert result.uns["sclucid"]["analysis"]["workflow_config"]["save_dir"] == "./override"


class TestAnalysisStepResults:
    """Verify structured step results are recorded by run_standard_analysis."""

    def test_step_results_stored_in_adata(self):
        """run_standard_analysis writes step_results to adata.uns."""
        adata = _make_preprocessed_adata()
        config = AnalysisWorkflowConfig.quick(run_annotation=False, characterize=False)
        result = run_standard_analysis(adata, config=config, show_progress=False)
        assert "step_results" in result.uns["sclucid"]["analysis"]
        step_results = result.uns["sclucid"]["analysis"]["step_results"]
        assert isinstance(step_results, dict)
        assert len(step_results) >= 1
        names = {r["name"] for r in step_results.values()}
        assert "clustering" in names

    def test_step_results_summary_in_review_summary(self):
        """The review summary contains a step_results section."""
        adata = _make_preprocessed_adata()
        config = AnalysisWorkflowConfig.quick(run_annotation=False, characterize=False)
        result = run_standard_analysis(adata, config=config, show_progress=False)
        review = result.uns["sclucid"]["analysis"]["review_summary"]
        data = review.get("data", review)
        assert "step_results" in data

    def test_deprecated_malignancy_interpretation_emits_warning(self):
        """Using run_malignancy_interpretation in analysis workflow emits FutureWarning."""
        adata = _make_preprocessed_adata()
        adata.obs["cell_type_auto"] = ["T_cell"] * adata.n_obs
        config = AnalysisWorkflowConfig(
            clustering=ClusteringConfig(key_added="leiden_clusters"),
            annotation=AnnotationConfig(key_added="cell_type_auto"),
            run_malignancy_interpretation=True,
            malignancy_expression_layer="normalized",
            characterize=False,
        )
        with pytest.warns(FutureWarning, match="deprecated"):
            run_standard_analysis(adata, config=config, steps=["malignancy_interpretation"], show_progress=False)

    def test_post_analysis_hooks_are_executed(self):
        """post_analysis_hooks in config are called after the main workflow."""
        adata = _make_preprocessed_adata()
        hook_calls = []

        def my_hook(adata, config):
            hook_calls.append("called")
            adata.obs["hook_marker"] = 1
            return adata

        config = AnalysisWorkflowConfig.quick(
            run_annotation=False,
            characterize=False,
            post_analysis_hooks=[my_hook],
        )
        result = run_standard_analysis(adata, config=config, show_progress=False)
        assert hook_calls == ["called"]
        assert "hook_marker" in result.obs.columns

    def test_workflow_config_with_hook_round_trips_to_h5ad(self, tmp_path):
        """Workflow config storage should remain HDF5-safe when hooks are present."""
        adata = _make_preprocessed_adata(n_obs=80, n_vars=120)

        def my_hook(adata, config):
            return adata

        config = AnalysisWorkflowConfig.quick(
            run_annotation=False,
            characterize=False,
            post_analysis_hooks=[my_hook],
        )
        result = run_standard_analysis(adata, config=config, show_progress=False)
        out = tmp_path / "analysis_with_hook.h5ad"
        result.write_h5ad(out)
        assert out.exists()


def _make_pb_adata(n_obs=120, n_vars=50, conditions=None, samples=None, random_seed=0):
    """Create a minimal preprocessed AnnData with sample/condition/cell_type columns."""
    import anndata
    rng = np.random.default_rng(random_seed)
    counts = rng.poisson(5, size=(n_obs, n_vars)).astype(np.float32)
    adata = anndata.AnnData(X=counts)
    adata.obs_names = [f"cell_{i}" for i in range(n_obs)]
    adata.var_names = [f"gene_{i}" for i in range(n_vars)]
    adata.layers["counts"] = counts.copy()

    if conditions is None:
        conditions = ["A", "B"]
    if samples is None:
        samples = ["S1", "S2"]
    adata.obs["condition"] = np.tile(conditions, n_obs // len(conditions) + 1)[:n_obs]
    adata.obs["sample"] = np.tile(samples, n_obs // len(samples) + 1)[:n_obs]
    # Ensure each sample belongs to a single condition.
    sample_to_condition = dict(zip(adata.obs["sample"], adata.obs["condition"]))
    adata.obs["condition"] = adata.obs["sample"].map(sample_to_condition)

    adata.obs["cell_type"] = rng.choice(["Type_A", "Type_B"], size=n_obs)

    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=20, flavor="seurat")
    sc.pp.scale(adata)
    sc.tl.pca(adata, svd_solver="arpack")
    sc.pp.neighbors(adata)
    adata.raw = adata
    return adata


class TestPseudobulkFirstAnalysis:
    """Tests for the pseudobulk-first workflow."""

    def test_pseudobulk_first_runs_and_stores_sample_level_results(self):
        """The workflow should produce sample-level pseudobulk DE per cell type."""
        adata = _make_pb_adata(
            conditions=["A", "B"], samples=["S1", "S2", "S3", "S4"]
        )
        # Map samples to conditions explicitly for two samples per condition.
        adata.obs["condition"] = adata.obs["sample"].map(
            {"S1": "A", "S2": "A", "S3": "B", "S4": "B"}
        )
        config = AnalysisWorkflowConfig(
            annotation=None,
            characterize=False,
            run_clustering_review=False,
        )
        result = run_pseudobulk_first_analysis(
            adata,
            condition_col="condition",
            sample_col="sample",
            layer="counts",
            method="welch_logcpm",
            config=config,
            show_progress=False,
        )
        pb = result.uns["sclucid"]["analysis"]["pseudobulk_first"]
        assert pb["inference_level"] == "sample_level"
        assert "per_cell_type_results" in pb
        assert "contrasts" in pb
        assert isinstance(pb["valid_for_publication_inference"], bool)
        # With two samples per condition results should be publication-ready.
        assert pb["valid_for_publication_inference"] is True
        assert "pseudobulk_first_review_summary" in result.uns["sclucid"]["analysis"]

    def test_pseudobulk_first_warns_and_flags_under_replicated_design(self):
        """Under-replicated designs should warn and set valid_for_publication_inference=False."""
        adata = _make_pb_adata(conditions=["A", "B"], samples=["S1", "S2"])
        adata.obs["condition"] = adata.obs["sample"].map({"S1": "A", "S2": "B"})
        config = AnalysisWorkflowConfig(
            annotation=None,
            characterize=False,
            run_clustering_review=False,
        )
        with pytest.warns(UserWarning, match="descriptive only"):
            result = run_pseudobulk_first_analysis(
                adata,
                condition_col="condition",
                sample_col="sample",
                method="auto",
                config=config,
                show_progress=False,
            )
        pb = result.uns["sclucid"]["analysis"]["pseudobulk_first"]
        assert pb["valid_for_publication_inference"] is False

    def test_run_standard_analysis_routes_pseudobulk_first(self):
        """run_standard_analysis should route to pseudobulk-first when configured."""
        adata = _make_pb_adata(
            conditions=["A", "B"], samples=["S1", "S2", "S3", "S4"]
        )
        adata.obs["condition"] = adata.obs["sample"].map(
            {"S1": "A", "S2": "A", "S3": "B", "S4": "B"}
        )
        config = AnalysisWorkflowConfig(
            annotation=None,
            characterize=False,
            run_clustering_review=False,
            pseudobulk_first=True,
        )
        result = run_standard_analysis(
            adata,
            config=config,
            condition_col="condition",
            sample_col="sample",
            method="welch_logcpm",
            show_progress=False,
        )
        assert "pseudobulk_first" in result.uns["sclucid"]["analysis"]
        steps = result.uns["sclucid"]["analysis"]["steps_executed"]
        assert "pseudobulk_first" in steps

    def test_run_standard_analysis_records_proportion_evidence(self):
        """Proportion analysis should become a reviewable workflow step."""
        adata = _make_pb_adata(
            conditions=["A", "B"], samples=["S1", "S2", "S3", "S4"]
        )
        adata.obs["condition"] = adata.obs["sample"].map(
            {"S1": "A", "S2": "A", "S3": "B", "S4": "B"}
        )
        config = AnalysisWorkflowConfig(
            annotation=None,
            characterize=False,
            run_clustering_review=False,
            run_proportion=True,
            proportion=ProportionConfig(
                celltype_col="cell_type",
                sample_col="sample",
                condition_col="condition",
                plot_types=[],
            ),
            proportion_method="pseudobulk",
        )
        result = run_standard_analysis(
            adata,
            config=config,
            steps=["proportion"],
            show_progress=False,
        )
        assert "proportion" in result.uns["sclucid"]
        review = result.uns["sclucid"]["analysis"]["review_summary"]["data"]
        assert review["proportion"]["decision"] == "sample_level_celltype_composition_review"
        assert review["proportion"]["sample_col"] == "sample"

    def test_proportion_defaults_follow_project_context(self, monkeypatch):
        """Non-standard design columns must replace legacy hard-coded fallbacks."""
        from scLucid.utils.context import ProjectContext

        adata = _make_pb_adata(
            conditions=["pre", "post"], samples=["S1", "S2", "S3", "S4"]
        )
        adata.obs["cohort"] = adata.obs["sample"].map(
            {"S1": "pre", "S2": "pre", "S3": "post", "S4": "post"}
        )
        adata.obs["orig.ident"] = adata.obs.pop("sample")
        adata.obs["patient"] = adata.obs["orig.ident"].map(
            {"S1": "P1", "S2": "P2", "S3": "P1", "S4": "P2"}
        )
        seen = {}

        def fake_proportion(input_adata, *, config, **kwargs):
            seen["config"] = config
            input_adata.uns.setdefault("sclucid", {})["proportion"] = {
                "method": "pseudobulk",
                "stat_df": None,
            }
            return input_adata

        monkeypatch.setattr(
            "scLucid.analysis.workflow.analyze_celltype_proportion", fake_proportion
        )
        config = AnalysisWorkflowConfig(
            annotation=None,
            characterize=False,
            run_clustering_review=False,
            run_proportion=True,
            proportion_method="pseudobulk",
        )
        result = run_standard_analysis(
            adata,
            config=config,
            context=ProjectContext(
                sample_key="orig.ident",
                condition_key="cohort",
                experimental_unit_key="patient",
            ),
            steps=["proportion"],
            show_progress=False,
        )

        assert seen["config"].sample_col == "orig.ident"
        assert seen["config"].condition_col == "cohort"
        assert seen["config"].celltype_col == "cell_type"
        assert seen["config"].pairing_col == "patient"
        assert seen["config"].experimental_unit_col == "patient"
        review = result.uns["sclucid"]["analysis"]["review_summary"]["data"]
        assert review["proportion"]["sample_col"] == "orig.ident"

    def test_pseudobulk_defaults_propagate_context_design_roles(self, monkeypatch):
        """Context roles reach pseudobulk without auto-applying batch adjustment."""
        from scLucid.utils.context import ProjectContext

        adata = _make_pb_adata(
            conditions=["pre", "post"], samples=["S1", "S2", "S3", "S4"]
        )
        adata.obs["orig.ident"] = adata.obs.pop("sample")
        adata.obs["cohort"] = adata.obs["orig.ident"].map(
            {"S1": "pre", "S2": "pre", "S3": "post", "S4": "post"}
        )
        adata.obs["patient"] = adata.obs["orig.ident"].map(
            {"S1": "P1", "S2": "P2", "S3": "P1", "S4": "P2"}
        )
        adata.obs["batch"] = adata.obs["orig.ident"].map(
            {"S1": "B1", "S2": "B2", "S3": "B1", "S4": "B2"}
        )
        seen = {}

        def fake_pseudobulk(input_adata, condition_col, sample_col, cell_types, config, **kwargs):
            seen.update(
                {
                    "condition_col": condition_col,
                    "sample_col": sample_col,
                    **kwargs,
                }
            )
            input_adata.uns.setdefault("sclucid", {}).setdefault("analysis", {})[
                "pseudobulk_first"
            ] = {"per_cell_type_results": {}}
            return input_adata, {
                "under_replicated": False,
                "warning_message": "",
                "valid_for_publication_inference": False,
            }

        monkeypatch.setattr("scLucid.analysis.workflow._run_pseudobulk_first_de", fake_pseudobulk)
        config = AnalysisWorkflowConfig(
            annotation=None,
            characterize=False,
            run_clustering_review=False,
            pseudobulk_first=True,
        )
        run_standard_analysis(
            adata,
            config=config,
            context=ProjectContext(
                sample_key="orig.ident",
                condition_key="cohort",
                experimental_unit_key="patient",
                paired_key="patient",
                batch_key="batch",
            ),
            steps=["pseudobulk_first"],
            show_progress=False,
        )

        assert seen["sample_col"] == "orig.ident"
        assert seen["condition_col"] == "cohort"
        assert seen["experimental_unit_col"] == "patient"
        assert seen["block_col"] == "patient"
        assert seen["design_covariates"] == []
