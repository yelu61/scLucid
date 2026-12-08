"""
Exploratory therapy-associated expression evidence.

Provides tools for:
- Descriptive resistance-associated signature expression
- Therapy-associated signature differences
- Candidate target-expression evidence
- Cell-expression quantile descriptions under a legacy stratification alias

These functions do not implement perturbation or clinical response prediction.
"""

from .prediction import (
    ResponsePredictor,
    predict_therapy_response,
    score_therapy_signatures,
    stratify_patients,
)
from .resistance import (
    ResistanceAnalyzer,
    identify_resistance_mechanisms,
    score_drug_resistance,
)
from .target import (
    TargetDiscovery,
    discover_therapeutic_targets,
    prioritize_druggable_genes,
)

__all__ = [
    "identify_resistance_mechanisms",
    "score_drug_resistance",
    "ResistanceAnalyzer",
    "predict_therapy_response",
    "score_therapy_signatures",
    "stratify_patients",
    "ResponsePredictor",
    "discover_therapeutic_targets",
    "prioritize_druggable_genes",
    "TargetDiscovery",
]
