"""Versioned question meaning, component ownership and executable capability map.

Component availability, scheduler support and scientific validation are separate.
The legacy Q1–Q9 identifiers are never interpreted as the draft Q01–Q18 IDs.
"""

from copy import deepcopy

CATALOG_VERSION = "rq-v2-draft"

_ENTRIES = [
    ("R01", "图谱、身份与恶性界定", ["Q01", "Q02"]),
    ("R02", "肿瘤与微环境异质性", ["Q03", "Q04", "Q05", "Q06", "Q07", "Q11"]),
    ("R03", "发生、进展与转移", ["Q03", "Q04", "Q05", "Q06", "Q07", "Q10", "Q14"]),
    (
        "R04",
        "治疗响应、残留与复发",
        ["Q03", "Q04", "Q05", "Q06", "Q07", "Q08", "Q09", "Q10", "Q13"],
    ),
    ("R05", "状态可塑性与调控", ["Q04", "Q05", "Q06", "Q07", "Q08", "Q09", "Q10"]),
    ("R06", "生态组织与互作", ["Q03", "Q06", "Q11", "Q12", "Q13"]),
    ("R07", "靶点、干预与实验优先级", ["Q02", "Q04", "Q06", "Q08", "Q13", "Q15", "Q16"]),
    ("R08", "临床测量与患者分层", ["Q14", "Q17", "Q18"]),
    ("R-custom", "自定义研究问题", []),
]

# Exact public components are discovery aids, not arbitrary dynamically executed imports.
_QUESTIONS = [
    (
        "Q01",
        "What identities or states distinguish these cells?",
        [
            "analysis.run_annotation_evidence",
            "analysis.run_marker_annotation_evidence",
            "analysis.build_annotation_consensus",
            "analysis.apply_final_annotation",
            "analysis.apply_annotation_review",
        ],
        "Marker/reference evidence requires review; cell identity does not establish malignancy.",
    ),
    (
        "Q02",
        "Which cells have evidence of malignancy?",
        ["tumor.run_malignancy_interpretation", "tumor.apply_malignancy_review"],
        "Heuristic evidence retains unresolved labels; no malignancy from epithelial labels or negative CNV alone.",
    ),
    (
        "Q03",
        "Do captured population abundances differ under the declared design?",
        [
            "analysis.build_population_features",
            "analysis.compare_population_features",
            "analysis.build_composition_features",
            "analysis.compare_composition_features",
        ],
        "Fixed captured-cell denominator; CLR differences are not absolute tissue abundance.",
    ),
    (
        "Q04",
        "Which genes differ within a defined population across conditions?",
        ["analysis.run_pseudobulk_de", "analysis.run_pseudobulk_de_from_counts"],
        "Declare raw counts and independent units. Paired models support linear-model logCPM, "
        "PyDESeq2, edgeR QLF and limma voom. Welch logCPM requires independent groups.",
    ),
    (
        "Q05",
        "Which expression programs recur and how stable are their definitions?",
        [
            "tumor.programs.run_malignant_programs",
            "tumor.programs_joint.run_joint_malignant_programs",
            "tumor.program_annotation.freeze_program_reference",
        ],
        "Discovery and frozen measurement are separate; discovery-cohort reuse is not independent evaluation.",
    ),
    (
        "Q06",
        "How do predefined features vary or differ across samples/conditions?",
        [
            "analysis.summarize_sample_scores",
            "analysis.compare_sample_scores",
            "tumor.program_features.build_program_sample_features",
        ],
        "Declare frozen definitions and expression source; usage fractions and gene-set scores have different scales.",
    ),
    (
        "Q07",
        "Which functions are represented in this gene set or ranking?",
        [
            "analysis.evidence_tables.overrepresentation_table",
            "analysis.run_enrichment",
            "tumor.program_annotation.annotate_programs",
            "analysis.select_de_gene_set",
            "analysis.overrepresent_de_genes",
        ],
        "Interpretation inherits source evidence level; explicit tested universe and collection version are required.",
    ),
    (
        "Q08",
        "Which regulators/networks are associated with a defined state?",
        [
            "tools.prepare_regulator_profiles",
            "tools.run_regulator_activity",
            "tools.pySCENIC.run_scenic",
        ],
        "Real decoupler ULM/MLM estimates fixed-prior activity on sample/population mean log-expression with complete coverage and gene-model P semantics. This is not de novo network discovery or causal regulation; pySCENIC external execution remains unevaluated.",
    ),
    (
        "Q09",
        "What continuous state structure is supported?",
        [
            "tools.run_monocle3_trajectory",
            "tools.run_slingshot_trajectory",
            "tools.pyMonocle3.learn_graph",
            "tools.pyMonocle3.order_cells",
            "tools.pyMonocle3.graph_test",
        ],
        "Real R Monocle3 and Slingshot retain explicit inputs, roots, NA and model artifacts; the independent Python MST prototype stays separate. Method-specific priors, geometry and agreement do not establish elapsed time, lineage, trajectory existence or patient-level inference.",
    ),
    (
        "Q10",
        "How are measured clones/lineages related to states?",
        [
            "tumor.summarize_clone_states",
            "tumor.compare_clone_states",
            "tumor.identify_clones_from_cnv",
            "tumor.infer_clonal_phylogeny",
            "tumor.build_phylogenetic_tree",
            "tumor.detect_clonal_sweep",
        ],
        "Measured clone/state summaries and explicit within-unit sample contrasts retain unknown assignments, full rosters and unit-local clone identities. Descriptive association/distribution differences do not establish ancestry, selection or causal state transitions; RNA-CNV proxies remain a separate component path.",
    ),
    (
        "Q11",
        "Which sample-level cellular features co-vary?",
        ["tumor.analyze_ecosystem_covariation", "tumor.validate_ecosystem_covariation"],
        "One row per independent unit; association does not establish contact or signaling.",
    ),
    (
        "Q12",
        "Which spatial neighborhoods/organizations are supported?",
        [
            "tools.spatial.build_spatial_neighbors",
            "tools.spatial.compute_spatial_autocorr",
            "tools.spatial.summarize_spatial_organization",
        ],
        "Within-section feature autocorrelation and independent-unit support; no pooled patient/condition test or causal spatial interaction claim.",
    ),
    (
        "Q13",
        "Which ligand–receptor interactions are plausible or differ?",
        [
            "tools.run_liana_sample_interactions",
            "tools.cellphonedb.run_cellphonedb",
            "tumor.analyze_cell_interactions",
        ],
        "Per-sample LIANA CellPhoneDB/Connectome candidates retain explicit resource coverage and unit support; native within-sample scores/P-values do not establish communication or patient-level contrasts. Legacy pooled scores and Python prototypes remain distinct from this backend.",
    ),
    (
        "Q14",
        "Can a frozen measurement transfer across cohorts/platforms/systems?",
        ["tumor.programs_joint.project_malignant_programs"],
        "Frozen-basis projection has assay/coverage guards but does not establish clinical transport.",
    ),
    (
        "Q15",
        "Where is a candidate target covered and what normal-tissue evidence exists?",
        ["analysis.evidence_tables.summarize_target_coverage"],
        "RNA coverage is not surface protein, accessibility, dependency, efficacy or safety; missing normal references remain missing.",
    ),
    (
        "Q16",
        "What perturbation response does an applicable model predict?",
        [],
        "No public perturbation scheduler adapter is implemented. The separate Kang/scGen development pilot does not establish applicability or validation; signature scoring is not a substitute.",
    ),
    (
        "Q17",
        "Is a defined feature associated with a clinical outcome?",
        [
            "analysis.prepare_outcome_cohort",
            "analysis.analyze_outcomes",
            "tools.bulk.correlate_abundance_with_clinical",
        ],
        "Prespecified patient-level baseline association with explicit covariates and coverage; not prediction performance, causal effects or clinical utility.",
    ),
    (
        "Q18",
        "How well does a frozen predictor perform for its intended use?",
        [
            "analysis.prepare_prediction_features",
            "analysis.predict_frozen_logistic",
            "analysis.evaluate_frozen_binary",
        ],
        "Frozen logistic binary prediction with disjoint declared development units, full evaluation coverage, fixed decisions/calibration bins and paired iid-unit bootstrap. No refitting, automatic winner or clinical validation; continuous/survival predictor evaluation remains unimplemented.",
    ),
]


def get_catalog():
    """Return an independent JSON-ready capability catalog without loading data."""
    from .adapters import ADAPTERS

    questions = {}
    for qid, question, functions, limit in _QUESTIONS:
        adapters = [name for name, adapter in ADAPTERS.items() if qid in adapter.questions]
        questions[qid] = {
            "question": question,
            "functions": [f"scLucid.{name}" for name in functions],
            "adapters": adapters,
            "execution_support": (
                "bounded_adapters"
                if adapters
                else "components_only" if functions else "not_implemented"
            ),
            "limitations": [limit],
            "scientific_validation": "NOT_EVALUATED",
        }
    return deepcopy(
        {
            "catalog_version": CATALOG_VERSION,
            "research_entries": {
                rid: {"title": title, "candidate_questions": qs} for rid, title, qs in _ENTRIES
            },
            "questions": questions,
            "adapters": {name: adapter.describe() for name, adapter in ADAPTERS.items()},
        }
    )
