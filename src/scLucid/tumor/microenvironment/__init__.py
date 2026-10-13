"""
Tumor Microenvironment (TME) analysis module.

Provides tools for:
- TME cell type deconvolution
- Cell-cell interaction analysis
- Ecosystem characterization
- Immune infiltration assessment
"""

from .deconvolution import (
    TMEProfiler,
    analyze_immune_infiltration,
    deconvolve_tme,
    estimate_stromal_content,
)
from .ecosystem import (
    EcosystemAnalyzer,
    analyze_ecosystem_composition,
    calculate_tumor_microenvironment_score,
    compare_ecosystems,
)
from .interaction import (
    InteractionAnalyzer,
    analyze_cell_interactions,
    find_dominant_interactions,
    score_immune_interactions,
)

__all__ = [
    "deconvolve_tme",
    "estimate_stromal_content",
    "analyze_immune_infiltration",
    "TMEProfiler",
    "InteractionAnalyzer",
    "analyze_cell_interactions",
    "find_dominant_interactions",
    "score_immune_interactions",
    "EcosystemAnalyzer",
    "analyze_ecosystem_composition",
    "calculate_tumor_microenvironment_score",
    "compare_ecosystems",
]

from .covariation import analyze_ecosystem_covariation, validate_ecosystem_covariation
__all__ += ["analyze_ecosystem_covariation", "validate_ecosystem_covariation"]
