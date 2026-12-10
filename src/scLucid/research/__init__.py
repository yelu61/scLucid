"""Question catalog, bounded execution, evidence feedback and local data lineage.

Inspect ``get_catalog()`` for exact supported branches. Engineering execution
does not imply scientific validation or approval of a research conclusion.
"""

from .builder import ResearchSpecBuilder, build_r04_paired_spec
from .catalog import get_catalog
from .competition import plan_method_competition, read_method_competition, run_method_candidates
from .competition_evaluation import evaluate_method_candidates, read_method_evaluation
from .competition_metrics import evaluate_numeric_candidates
from .feedback import read_research_run, read_task_output, revise_research
from .inputs import InputRegistry
from .review import export_research_review, read_research_review
from .runner import plan_research, run_research
from .store import ArtifactStore, IntegrityError

__all__ = [
    "ArtifactStore",
    "InputRegistry",
    "IntegrityError",
    "ResearchSpecBuilder",
    "build_r04_paired_spec",
    "get_catalog",
    "export_research_review",
    "read_research_review",
    "plan_method_competition",
    "run_method_candidates",
    "read_method_competition",
    "evaluate_method_candidates",
    "read_method_evaluation",
    "evaluate_numeric_candidates",
    "plan_research",
    "read_research_run",
    "read_task_output",
    "revise_research",
    "run_research",
]
