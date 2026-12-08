"""
Descriptive expression evidence for declared candidate targets.

Static drug-target associations and expression do not establish treatment
efficacy, clinical eligibility, causal dependency or combination synergy.
"""

import logging
from typing import Dict, List, Optional

import numpy as np
import pandas as pd
from anndata import AnnData

from ._evidence import evidence_attrs, gene_score, validate_expression

log = logging.getLogger(__name__)

# Druggable gene categories
DRUGGABLE_CATEGORIES = {
    "kinase": {
        "description": "Protein kinases",
        "genes": [
            "EGFR",
            "ERBB2",
            "ERBB3",
            "ERBB4",
            "MET",
            "ROS1",
            "ALK",
            "RET",
            "BRAF",
            "RAF1",
            "MAPK1",
            "MAPK3",
            "MAP2K1",
            "MAP2K2",
            "PIK3CA",
            "PIK3CB",
            "PIK3CD",
            "PIK3CG",
            "MTOR",
            "AKT1",
            "AKT2",
            "AKT3",
            "SRC",
            "LCK",
            "FYN",
            "YES1",
            "ABL1",
            "ABL2",
            "KIT",
            "PDGFRA",
            "PDGFRB",
            "FLT1",
            "FLT3",
            "FLT4",
            "KDR",
            "CSF1R",
            "CSF3R",
            "JAK1",
            "JAK2",
            "JAK3",
            "TYK2",
            "STAT1",
            "STAT3",
            "STAT5A",
            "STAT5B",
        ],
    },
    "receptor": {
        "description": "Cell surface receptors",
        "genes": [
            "EGFR",
            "ERBB2",
            "ERBB3",
            "ERBB4",
            "MET",
            "IGF1R",
            "INSR",
            "FGFR1",
            "FGFR2",
            "FGFR3",
            "FGFR4",
            "PDGFRA",
            "PDGFRB",
            "VEGFA",
            "VEGFB",
            "VEGFC",
            "VEGFD",
            "KDR",
            "FLT1",
            "FLT4",
            "TNFRSF1A",
            "TNFRSF1B",
            "FAS",
            "TNFRSF10A",
            "TNFRSF10B",
            "CD40",
            "CD27",
            "TNFRSF4",
            "TNFRSF9",
            "TNFRSF18",
            "CCR1",
            "CCR2",
            "CCR4",
            "CCR5",
            "CXCR4",
            "CXCR2",
            "CXCR3",
        ],
    },
    "immune_checkpoint": {
        "description": "Immune checkpoint molecules",
        "genes": [
            "CD274",
            "PDCD1",
            "CTLA4",
            "CD28",
            "CD80",
            "CD86",
            "LAG3",
            "HAVCR2",
            "TIGIT",
            "SIGLEC15",
            "VTCN1",
            "ICOS",
            "ICOSLG",
            "TNFSF4",
            "TNFRSF4",
            "TNFSF9",
            "TNFRSF9",
            "TNFSF18",
            "TNFRSF18",
            "CD40",
            "CD40LG",
            "CD47",
            "SIRPA",
            "SIRPB1",
            "NECTIN2",
            "CD96",
        ],
    },
    "epigenetic": {
        "description": "Epigenetic regulators",
        "genes": [
            "DNMT1",
            "DNMT3A",
            "DNMT3B",
            "DNMT3L",
            "HDAC1",
            "HDAC2",
            "HDAC3",
            "HDAC6",
            "HDAC8",
            "SIRT1",
            "SIRT2",
            "SIRT3",
            "EZH2",
            "EED",
            "SUZ12",
            "KDM1A",
            "KDM4A",
            "KDM4B",
            "KDM5A",
            "KDM5B",
            "KDM5C",
            "KDM6A",
            "KDM6B",
            "BRD2",
            "BRD3",
            "BRD4",
            "BRDT",
            "IDH1",
            "IDH2",
            "TET1",
            "TET2",
            "TET3",
        ],
    },
    "dna_repair": {
        "description": "DNA repair enzymes",
        "genes": [
            "PARP1",
            "PARP2",
            "PARP3",
            "BRCA1",
            "BRCA2",
            "RAD51",
            "RAD51C",
            "RAD51D",
            "RAD54L",
            "ATM",
            "ATR",
            "CHEK1",
            "CHEK2",
            "TP53",
            "MDM2",
            "MDM4",
            "ERCC1",
            "ERCC2",
            "ERCC3",
            "ERCC4",
            "ERCC5",
            "XPF",
            "XPG",
            "MLH1",
            "MSH2",
            "MSH6",
            "PMS2",
            "MLH3",
        ],
    },
    "metabolism": {
        "description": "Metabolic enzymes",
        "genes": [
            "IDH1",
            "IDH2",
            "FH",
            "SDHA",
            "SDHB",
            "SDHC",
            "SDHD",
            "LDHA",
            "LDHB",
            "PKM",
            "HK1",
            "HK2",
            "HK3",
            "PFKFB3",
            "PFKL",
            "GLS",
            "GLS2",
            "GLUL",
            "ASNS",
            "ACLY",
            "ACC1",
            "FASN",
            "SCD",
            "ACACA",
            "NAMPT",
            "NNMT",
            "IDO1",
            "IDO2",
            "TDO2",
        ],
    },
}

# Known drug-target interactions
DRUG_TARGETS = {
    # Targeted therapies
    "trastuzumab": {"targets": ["ERBB2"], "category": "mAb", "indications": ["breast", "gastric"]},
    "pertuzumab": {"targets": ["ERBB2"], "category": "mAb", "indications": ["breast"]},
    "ado-trastuzumab": {"targets": ["ERBB2"], "category": "ADC", "indications": ["breast"]},
    "lapatinib": {"targets": ["EGFR", "ERBB2"], "category": "TKI", "indications": ["breast"]},
    "neratinib": {
        "targets": ["EGFR", "ERBB2", "ERBB4"],
        "category": "TKI",
        "indications": ["breast"],
    },
    "gefitinib": {"targets": ["EGFR"], "category": "TKI", "indications": ["lung"]},
    "erlotinib": {"targets": ["EGFR"], "category": "TKI", "indications": ["lung", "pancreatic"]},
    "afatinib": {"targets": ["EGFR", "ERBB2", "ERBB4"], "category": "TKI", "indications": ["lung"]},
    "osimertinib": {"targets": ["EGFR"], "category": "TKI", "indications": ["lung"]},
    "crizotinib": {"targets": ["ALK", "ROS1", "MET"], "category": "TKI", "indications": ["lung"]},
    "alectinib": {"targets": ["ALK"], "category": "TKI", "indications": ["lung"]},
    "brigatinib": {"targets": ["ALK", "ROS1"], "category": "TKI", "indications": ["lung"]},
    "lorlatinib": {"targets": ["ALK", "ROS1"], "category": "TKI", "indications": ["lung"]},
    "vemurafenib": {"targets": ["BRAF"], "category": "TKI", "indications": ["melanoma"]},
    "dabrafenib": {"targets": ["BRAF"], "category": "TKI", "indications": ["melanoma", "lung"]},
    "trametinib": {
        "targets": ["MAP2K1", "MAP2K2"],
        "category": "TKI",
        "indications": ["melanoma", "lung"],
    },
    "imatinib": {
        "targets": ["ABL1", "KIT", "PDGFRA"],
        "category": "TKI",
        "indications": ["CML", "GIST"],
    },
    "dasatinib": {"targets": ["ABL1", "SRC"], "category": "TKI", "indications": ["CML", "ALL"]},
    "nilotinib": {"targets": ["ABL1"], "category": "TKI", "indications": ["CML"]},
    "ponatinib": {
        "targets": ["ABL1", "FGFR", "FLT3"],
        "category": "TKI",
        "indications": ["CML", "ALL"],
    },
    "sunitinib": {
        "targets": ["KIT", "PDGFRA", "PDGFRB", "VEGFR", "FLT3"],
        "category": "TKI",
        "indications": ["GIST", "RCC"],
    },
    "sorafenib": {
        "targets": ["RAF", "VEGFR", "PDGFR", "KIT", "FLT3"],
        "category": "TKI",
        "indications": ["HCC", "RCC", "thyroid"],
    },
    "lenvatinib": {
        "targets": ["VEGFR", "FGFR", "PDGFR", "KIT", "RET"],
        "category": "TKI",
        "indications": ["thyroid", "HCC", "RCC"],
    },
    "regorafenib": {
        "targets": ["KIT", "PDGFR", "VEGFR", "RAF"],
        "category": "TKI",
        "indications": ["CRC", "GIST", "HCC"],
    },
    "cabozantinib": {
        "targets": ["MET", "VEGFR", "RET", "KIT", "FLT3"],
        "category": "TKI",
        "indications": ["thyroid", "RCC", "HCC"],
    },
    "vandetanib": {
        "targets": ["RET", "VEGFR", "EGFR"],
        "category": "TKI",
        "indications": ["thyroid"],
    },
    "selpercatinib": {"targets": ["RET"], "category": "TKI", "indications": ["thyroid", "lung"]},
    "pralsetinib": {"targets": ["RET"], "category": "TKI", "indications": ["thyroid", "lung"]},
    "larotrectinib": {
        "targets": ["NTRK1", "NTRK2", "NTRK3"],
        "category": "TKI",
        "indications": ["solid_tumors"],
    },
    "entrectinib": {
        "targets": ["NTRK1", "NTRK2", "NTRK3", "ROS1", "ALK"],
        "category": "TKI",
        "indications": ["solid_tumors", "lung"],
    },
    "alpelisib": {"targets": ["PIK3CA"], "category": "TKI", "indications": ["breast"]},
    "copanlisib": {"targets": ["PIK3CA"], "category": "TKI", "indications": ["lymphoma"]},
    "idelalisib": {"targets": ["PIK3CD"], "category": "TKI", "indications": ["lymphoma", "CLL"]},
    "everolimus": {
        "targets": ["MTOR"],
        "category": "TKI",
        "indications": ["RCC", "breast", "pNET"],
    },
    "temsirolimus": {"targets": ["MTOR"], "category": "TKI", "indications": ["RCC"]},
    "ruxolitinib": {
        "targets": ["JAK1", "JAK2"],
        "category": "TKI",
        "indications": ["myelofibrosis"],
    },
    "fedratinib": {"targets": ["JAK2"], "category": "TKI", "indications": ["myelofibrosis"]},
    "pacritinib": {"targets": ["JAK2"], "category": "TKI", "indications": ["myelofibrosis"]},
    # Immunotherapies
    "pembrolizumab": {"targets": ["PDCD1"], "category": "mAb", "indications": ["multiple"]},
    "nivolumab": {"targets": ["PDCD1"], "category": "mAb", "indications": ["multiple"]},
    "atezolizumab": {"targets": ["CD274"], "category": "mAb", "indications": ["multiple"]},
    "avelumab": {"targets": ["CD274"], "category": "mAb", "indications": ["MCC", "RCC", "UC"]},
    "durvalumab": {"targets": ["CD274"], "category": "mAb", "indications": ["lung", "SCLC"]},
    "cemiplimab": {"targets": ["PDCD1"], "category": "mAb", "indications": ["CSCC", "BCC"]},
    "dostarlimab": {"targets": ["PDCD1"], "category": "mAb", "indications": ["dMMR"]},
    "ipilimumab": {"targets": ["CTLA4"], "category": "mAb", "indications": ["melanoma"]},
    "tremelimumab": {"targets": ["CTLA4"], "category": "mAb", "indications": ["HCC"]},
    # PARP inhibitors
    "olaparib": {
        "targets": ["PARP1", "PARP2"],
        "category": "PARPi",
        "indications": ["ovarian", "breast", "pancreatic", "prostate"],
    },
    "rucaparib": {
        "targets": ["PARP1", "PARP2"],
        "category": "PARPi",
        "indications": ["ovarian", "prostate"],
    },
    "niraparib": {"targets": ["PARP1", "PARP2"], "category": "PARPi", "indications": ["ovarian"]},
    "talazoparib": {
        "targets": ["PARP1", "PARP2"],
        "category": "PARPi",
        "indications": ["breast", "prostate"],
    },
}


class TargetDiscovery:
    """
    Discover and prioritize therapeutic targets.

    Parameters
    ----------
    druggable_categories : dict
        Dictionary of druggable gene categories

    Attributes:
    ----------
    targets_ : pd.DataFrame
        Prioritized targets
    """

    def __init__(
        self,
        druggable_categories: Optional[Dict] = None,
    ):
        self.druggable_categories = (
            DRUGGABLE_CATEGORIES if druggable_categories is None else druggable_categories
        )
        self.targets_: Optional[pd.DataFrame] = None

    def discover_targets(
        self,
        adata: AnnData,
        groupby: Optional[str] = None,
        malignant_key: str = "is_malignant",
        min_expression: float = 0.1,
    ) -> pd.DataFrame:
        """
        Describe candidate expression with complete gene and comparator coverage.

        Missing genes/comparator cells and zero reference means do not create
        numeric specificity. ``fold_change`` is a legacy label for a ratio of
        input-scale means; ``priority_score`` is an unvalidated ranking heuristic.

        Parameters
        ----------
        adata : AnnData
            Expression data
        groupby : str, optional
            Column to group cells
        malignant_key : str
            Column indicating malignant cells
        min_expression : float
            Minimum expression threshold

        Returns:
        -------
        pd.DataFrame
            Discovered targets with scores
        """
        validate_expression(adata)
        if groupby is not None:
            raise NotImplementedError(
                "Grouped target evidence is not implemented; split the explicitly declared groups before calling"
            )
        if (
            not isinstance(min_expression, (int, float, np.integer, np.floating))
            or isinstance(min_expression, (bool, np.bool_))
            or not np.isfinite(min_expression)
            or min_expression < 0
        ):
            raise ValueError("min_expression must be finite and nonnegative")
        all_druggable = sorted(
            {g for info in self.druggable_categories.values() for g in info["genes"]}
        )
        malignant = None
        if malignant_key in adata.obs:
            values = adata.obs[malignant_key].tolist()
            if any(not isinstance(v, (bool, np.bool_)) for v in values):
                raise ValueError(
                    "Malignant mask must contain explicit nonmissing boolean decisions"
                )
            malignant = np.asarray(values, dtype=bool)
        n_malignant = int(malignant.sum()) if malignant is not None else np.nan
        n_normal = int((~malignant).sum()) if malignant is not None else np.nan
        columns = [
            "gene",
            "category",
            "n_cells",
            "measured",
            "n_malignant",
            "n_normal",
            "malignant_mean",
            "normal_mean",
            "mean_expression",
            "pct_expressed_malignant",
            "pct_expressed",
            "fold_change",
            "priority_score",
            "eligible",
            "source_status",
            "source_reason",
        ]
        rows = []
        for gene in all_druggable:
            expr, coverage = gene_score(adata, [gene])
            measured = bool(coverage["n_measured"])
            row = dict.fromkeys(columns, np.nan)
            row.update(
                gene=gene,
                category=self._get_gene_category(gene),
                n_cells=int(adata.n_obs),
                measured=measured,
                n_malignant=n_malignant,
                n_normal=n_normal,
                eligible=False,
                source_status="missing_gene",
                source_reason="Requested target gene is not measured",
            )
            if measured and adata.n_obs:
                row.update(
                    mean_expression=float(expr.mean()),
                    pct_expressed=float(np.mean(expr > min_expression)),
                )
                if malignant is None:
                    row.update(
                        source_status="missing_comparison",
                        source_reason="No explicit malignant comparison mask",
                    )
                else:
                    if n_malignant:
                        row.update(
                            malignant_mean=float(expr[malignant].mean()),
                            pct_expressed_malignant=float(
                                np.mean(expr[malignant] > min_expression)
                            ),
                        )
                    if n_normal:
                        row["normal_mean"] = float(expr[~malignant].mean())
                    if not n_malignant or not n_normal:
                        row.update(
                            source_status="missing_comparison",
                            source_reason="Both malignant and nonmalignant cells are required; absent comparison is not zero",
                        )
                    elif row["normal_mean"] == 0:
                        row.update(
                            source_status="zero_reference_mean",
                            source_reason="Observed nonmalignant mean is zero; expression ratio is undefined",
                        )
                    else:
                        ratio = row["malignant_mean"] / row["normal_mean"]
                        if np.isfinite(ratio):
                            row.update(
                                fold_change=ratio,
                                priority_score=float(
                                    np.log1p(ratio) * row["pct_expressed_malignant"]
                                ),
                                eligible=True,
                                source_status="measured",
                                source_reason=None,
                            )
                        else:
                            row.update(
                                source_status="numeric_out_of_range",
                                source_reason="Expression ratio is not representable",
                            )
            elif measured:
                row.update(source_status="empty_input", source_reason="No observed cells")
            rows.append(row)
        result = (
            pd.DataFrame(rows, columns=columns)
            .sort_values("priority_score", ascending=False, kind="stable", na_position="last")
            .reset_index(drop=True)
        )
        result.attrs.update(
            evidence_attrs(
                "Expression target candidates and a descriptive ranking heuristic; not therapeutic efficacy, safety or treatment recommendations"
            )
        )
        result.attrs.update(
            coverage={
                "n_requested": len(all_druggable),
                "n_measured": sum(g in adata.var_names for g in all_druggable),
                "requested_genes": all_druggable,
                "missing_genes": [g for g in all_druggable if g not in adata.var_names],
            },
            fold_change_semantics="Legacy column name for ratio of input-scale expression means, not a fitted differential-expression fold change",
            priority_score_definition="log1p(input-scale mean ratio) * fraction of malignant cells above min_expression",
            min_expression=float(min_expression),
        )
        self.targets_ = result
        return result

    def _get_gene_category(self, gene: str) -> List[str]:
        """Get category for a gene."""
        categories = []
        for category, info in self.druggable_categories.items():
            if gene in info["genes"]:
                categories.append(category)
        return ",".join(categories) if categories else "unknown"

    def prioritize_druggable_genes(
        self,
        adata: AnnData,
        n_top: int = 50,
        category_filter: Optional[str] = None,
    ) -> pd.DataFrame:
        """
        Prioritize druggable genes by expression and specificity.

        Parameters
        ----------
        adata : AnnData
            Expression data
        n_top : int
            Number of top genes to return
        category_filter : str, optional
            Filter by category

        Returns:
        -------
        pd.DataFrame
            Prioritized genes
        """
        self.discover_targets(adata)

        targets = self.targets_.copy()

        if category_filter:
            targets = targets[targets["category"].str.contains(category_filter, na=False)]

        return targets.head(n_top)

    def find_drug_combinations(
        self,
        adata: AnnData,
        resistance_genes: List[str],
        n_drugs: int = 3,
    ) -> pd.DataFrame:
        """
        Unsupported: no model of drug combinations or synergy is implemented.

        Parameters
        ----------
        adata : AnnData
            Expression data
        resistance_genes : list
            Genes conferring resistance
        n_drugs : int
            Number of drugs in combination

        Returns:
        -------
        pd.DataFrame
            Suggested drug combinations
        """
        raise NotImplementedError(
            "Drug combination prediction is not implemented; single-drug target overlap does not establish a combination, synergy or ability to overcome resistance"
        )


def discover_therapeutic_targets(
    adata: AnnData,
    malignant_key: str = "is_malignant",
    n_top: int = 50,
    key_added: str = "targets",
) -> pd.DataFrame:
    """
    Discover therapeutic targets in tumor cells.

    Parameters
    ----------
    adata : AnnData
        Expression data
    malignant_key : str
        Column indicating malignant cells
    n_top : int
        Number of top targets to return
    key_added : str
        Key for storing results

    Returns:
    -------
    pd.DataFrame
        Top therapeutic targets
    """
    discoverer = TargetDiscovery()
    targets = discoverer.discover_targets(adata, malignant_key=malignant_key)

    top_targets = targets.head(n_top)

    log.info(f"Discovered {len(top_targets)} therapeutic targets")

    return top_targets


def prioritize_druggable_genes(
    adata: AnnData,
    category: Optional[str] = None,
    n_top: int = 50,
) -> pd.DataFrame:
    """
    Prioritize druggable genes by expression.

    Parameters
    ----------
    adata : AnnData
        Expression data
    category : str, optional
        Filter by category ("kinase", "receptor", "immune_checkpoint", etc.)
    n_top : int
        Number of top genes

    Returns:
    -------
    pd.DataFrame
        Prioritized genes
    """
    discoverer = TargetDiscovery()
    prioritized = discoverer.prioritize_druggable_genes(
        adata, n_top=n_top, category_filter=category
    )

    return prioritized


def suggest_targeted_therapies(
    adata: AnnData,
    groupby: Optional[str] = None,
    indication: Optional[str] = None,
) -> pd.DataFrame:
    """
    Return descriptive target-expression matches to a legacy drug lookup.

    Missing target genes remain NA with coverage. This is not a treatment
    recommendation, and indication strings are unverified legacy annotations.

    Parameters
    ----------
    adata : AnnData
        Expression data
    groupby : str, optional
        Column to group cells
    indication : str, optional
        Cancer type indication

    Returns:
    -------
    pd.DataFrame
        Suggested therapies
    """
    validate_expression(adata)
    if groupby is not None:
        raise NotImplementedError("Grouped target expression summaries are not implemented")
    suggestions = []

    for drug_name, drug_info in DRUG_TARGETS.items():
        # Filter by indication if specified
        if indication and indication not in drug_info["indications"]:
            continue

        # Check target expression
        targets = drug_info["targets"]
        expr, coverage = gene_score(adata, targets)
        eligible = bool(coverage["n_measured"] and adata.n_obs)

        suggestions.append(
            {
                "drug": drug_name,
                "targets": ",".join(targets),
                "category": drug_info["category"],
                "indications": ",".join(drug_info["indications"]),
                "mean_target_expression": float(np.mean(expr)) if eligible else np.nan,
                "pct_cells_with_expression": float(np.mean(expr > 0.1)) if eligible else np.nan,
                "n_targets_prior": coverage["n_requested"],
                "n_targets_measured": coverage["n_measured"],
                "missing_targets": ",".join(coverage["missing_genes"]),
                "n_cells": int(adata.n_obs),
                "eligible": eligible,
                "source_status": (
                    "measured"
                    if eligible
                    else "missing_genes" if not coverage["n_measured"] else "empty_input"
                ),
            }
        )

    suggestions_df = pd.DataFrame(
        suggestions,
        columns=[
            "drug",
            "targets",
            "category",
            "indications",
            "mean_target_expression",
            "pct_cells_with_expression",
            "n_targets_prior",
            "n_targets_measured",
            "missing_targets",
            "n_cells",
            "eligible",
            "source_status",
        ],
    )

    if len(suggestions_df) > 0:
        suggestions_df = suggestions_df.sort_values("mean_target_expression", ascending=False)

    suggestions_df.attrs.update(
        evidence_attrs(
            "Expression of targets in a static drug-target lookup; not drug response, clinical eligibility or a treatment recommendation"
        )
    )
    suggestions_df.attrs["resource_validation"] = (
        "Legacy built-in associations; not an independently verified clinical resource"
    )
    return suggestions_df
