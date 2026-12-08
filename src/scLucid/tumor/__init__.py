"""
scLucid Tumor Module - Comprehensive toolkit for cancer single-cell analysis

This module provides specialized tools for tumor research, including:
- Copy number variation (CNV) analysis
- Tumor microenvironment characterization
- Malignant cell identification
- Tumor evolution tracking
- Therapy response prediction
- Tumor heterogeneity quantification

Example:
    >>> from scLucid.tumor import cnv, microenvironment, malignancy
    >>>
    >>> # CNV analysis
    >>> adata = cnv.infer_cnv(adata, reference_cells='immune')
    >>>
    >>> # Identify malignant cells
    >>> adata = malignancy.score_malignancy(adata)
    >>>
    >>> # Deconvolve TME
    >>> proportions = microenvironment.deconvolve_tme(adata)
"""

__version__ = "0.1.0"
__author__ = "scLucid"

from .clone_states import compare_clone_states, summarize_clone_states

# CNV Analysis
from .cnv import find_tumor, run_cnv_analysis
from .cnv.clone_analysis import (
    CloneAnalyzer,
    calculate_clonal_diversity,
    infer_clonal_phylogeny,
)
from .cnv.clone_analysis import (
    identify_clones as identify_clones_from_cnv,
)
from .cnv.cnv_signature import (
    CNVSigExtractor,
    assign_cnv_signature,
    extract_cnv_signatures,
)
from .cnv.infercnv import (
    calculate_cnv_score,
    find_tumor_cells,
    identify_clones,
    infer_cnv,
)
from .evolution.metastasis import (
    analyze_dissemination,
    compare_primary_vs_metastasis,
    predict_metastasis_risk,
)

# Tumor Evolution
from .evolution.phylogeny import (
    build_phylogenetic_tree,
    root_tree,
)
from .evolution.trajectory import (
    align_progression_trajectories,
    analyze_tumor_progression,
    identify_transition_states,
)

# Tumor Heterogeneity
from .heterogeneity.diversity import (
    calculate_diversity_indices,
    calculate_malignant_ith_scores,
    calculate_transcriptional_diversity,
    estimate_intratumoral_heterogeneity,
)
from .heterogeneity.regional import (
    analyze_regional_heterogeneity,
    calculate_regional_expression_differences,
    identify_spatial_patterns,
)
from .heterogeneity.temporal import (
    analyze_treatment_response_trajectory,
    detect_clonal_sweep,
    track_temporal_dynamics,
)
from .malignancy.classification import (
    classify_malignant_cells,
    score_malignancy_potential,
)
from .malignancy.interpretation import apply_malignancy_review, run_malignancy_interpretation

# Malignancy Analysis
from .malignancy.scoring import (
    calculate_proliferation_index,
    estimate_metastatic_potential,
    score_malignancy,
)
from .malignancy.stemness import (
    calculate_stemness_score,
    compare_stemness_between_groups,
    identify_cancer_stem_cells,
)

# Tumor Microenvironment
from .microenvironment.deconvolution import (
    analyze_immune_infiltration,
    deconvolve_tme,
    estimate_stromal_content,
)
from .microenvironment.ecosystem import (
    analyze_ecosystem_composition,
    calculate_tumor_microenvironment_score,
    compare_ecosystems,
)
from .microenvironment.interaction import (
    analyze_cell_interactions,
    find_dominant_interactions,
    score_immune_interactions,
)
from .steps import (
    CNVInferenceStep,
    MalignancyInterpretationStep,
    MalignancyScoringStep,
    TherapyPredictionStep,
    TMEDeconvolutionStep,
)
from .therapy.prediction import (
    evaluate_biomarker,
    predict_therapy_response,
    score_therapy_signatures,
    stratify_patients,
)

# Therapy Response
from .therapy.resistance import (
    compare_resistance_between_groups,
    identify_resistance_mechanisms,
    score_drug_resistance,
)
from .therapy.target import (
    discover_therapeutic_targets,
    prioritize_druggable_genes,
    suggest_targeted_therapies,
)
from .trace import (
    TUMOR_MODULE_MATURITY_SCHEMA_VERSION,
    TUMOR_REVIEW_SUMMARY_REQUIRED_KEYS,
    TUMOR_TRACE_SCHEMA_VERSION,
    enrich_tumor_review_summary,
    get_tumor_module_contract,
    validate_tumor_module_completeness,
    validate_tumor_review_summary,
)
from .utils.databases import (
    get_drug_targets,
    query_cancer_gene_census,
)

# Utilities
from .utils.markers import (
    get_immune_markers,
    get_stromal_markers,
    get_tumor_markers,
)
from .utils.signatures import (
    calculate_signature_scores,
    load_hallmark_signatures,
)

__all__ = [
    "summarize_clone_states",
    "compare_clone_states",
    # CNV
    "infer_cnv",
    "find_tumor_cells",
    "identify_clones",
    "calculate_cnv_score",
    "infer_clonal_phylogeny",
    "calculate_clonal_diversity",
    "identify_clones_from_cnv",
    "CloneAnalyzer",
    "extract_cnv_signatures",
    "assign_cnv_signature",
    "CNVSigExtractor",
    "run_cnv_analysis",
    "find_tumor",
    # Microenvironment
    "deconvolve_tme",
    "estimate_stromal_content",
    "analyze_immune_infiltration",
    "analyze_cell_interactions",
    "find_dominant_interactions",
    "score_immune_interactions",
    "analyze_ecosystem_composition",
    "calculate_tumor_microenvironment_score",
    "compare_ecosystems",
    # Malignancy
    "score_malignancy",
    "calculate_proliferation_index",
    "estimate_metastatic_potential",
    "classify_malignant_cells",
    "score_malignancy_potential",
    "run_malignancy_interpretation",
    "apply_malignancy_review",
    "CNVInferenceStep",
    "MalignancyInterpretationStep",
    "MalignancyScoringStep",
    "TMEDeconvolutionStep",
    "TherapyPredictionStep",
    "TUMOR_MODULE_MATURITY_SCHEMA_VERSION",
    "TUMOR_REVIEW_SUMMARY_REQUIRED_KEYS",
    "TUMOR_TRACE_SCHEMA_VERSION",
    "enrich_tumor_review_summary",
    "get_tumor_module_contract",
    "validate_tumor_module_completeness",
    "validate_tumor_review_summary",
    "calculate_stemness_score",
    "identify_cancer_stem_cells",
    "compare_stemness_between_groups",
    # Evolution
    "build_phylogenetic_tree",
    "root_tree",
    "analyze_tumor_progression",
    "identify_transition_states",
    "align_progression_trajectories",
    "predict_metastasis_risk",
    "analyze_dissemination",
    "compare_primary_vs_metastasis",
    # Therapy
    "identify_resistance_mechanisms",
    "score_drug_resistance",
    "compare_resistance_between_groups",
    "predict_therapy_response",
    "score_therapy_signatures",
    "stratify_patients",
    "evaluate_biomarker",
    "discover_therapeutic_targets",
    "prioritize_druggable_genes",
    "suggest_targeted_therapies",
    # Heterogeneity
    "calculate_diversity_indices",
    "estimate_intratumoral_heterogeneity",
    "calculate_malignant_ith_scores",
    "calculate_transcriptional_diversity",
    "analyze_regional_heterogeneity",
    "identify_spatial_patterns",
    "calculate_regional_expression_differences",
    "track_temporal_dynamics",
    "analyze_treatment_response_trajectory",
    "detect_clonal_sweep",
    # Utils
    "get_tumor_markers",
    "get_immune_markers",
    "get_stromal_markers",
    "load_hallmark_signatures",
    "calculate_signature_scores",
    "query_cancer_gene_census",
    "get_drug_targets",
]

from .microenvironment.covariation import (
    analyze_ecosystem_covariation,
    validate_ecosystem_covariation,
)

__all__ += ["analyze_ecosystem_covariation", "validate_ecosystem_covariation"]
