"""
Cell-cell interaction analysis in tumor microenvironment.

This module provides tools for analyzing interactions between
tumor cells and microenvironment components.
"""

import logging
from copy import deepcopy
from numbers import Integral, Real
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from anndata import AnnData
from scipy import sparse

log = logging.getLogger(__name__)

_SCORE_COLUMNS = [
    "category",
    "ligand",
    "receptor",
    "sender",
    "receiver",
    "interaction_score",
    "ligand_expression",
    "receptor_expression",
]


def _validate_interaction_inputs(adata, sender_key, receiver_key, method):
    if method not in {"product", "mean"}:
        raise ValueError(f"Unknown interaction scoring method: {method!r}")
    if (
        not isinstance(adata, AnnData)
        or not adata.obs_names.is_unique
        or not adata.var_names.is_unique
    ):
        raise ValueError("Interaction scoring requires unique cell and gene identifiers")
    for key in (sender_key, receiver_key):
        if not isinstance(key, str) or key not in adata.obs:
            raise ValueError(f"Missing cell-label column: {key!r}")
        values = adata.obs[key]
        if values.isna().any() or any(
            isinstance(value, (bool, np.bool_))
            or not isinstance(value, (str, Real))
            or (isinstance(value, str) and not value.strip())
            or (isinstance(value, Real) and not np.isfinite(value))
            for value in values
        ):
            raise ValueError("Sender and receiver labels must be complete nonempty scalar IDs")
    if adata.X is None:
        raise ValueError("Interaction scoring requires explicit expression in X")
    values = adata.X.data if sparse.issparse(adata.X) else np.asarray(adata.X)
    if (
        not np.issubdtype(values.dtype, np.number)
        or np.iscomplexobj(values)
        or not np.isfinite(values).all()
        or (values < 0).any()
    ):
        raise ValueError("Interaction scoring requires finite nonnegative real expression in X")


# Ligand-receptor pairs relevant to tumor microenvironment
TME_INTERACTION_PAIRS = {
    "immune_checkpoints": [
        ("CD274", "PDCD1"),  # PD-L1 / PD-1
        ("CD80", "CTLA4"),
        ("CD86", "CTLA4"),
        ("LAG3", "HLA-DRB1"),
        ("TIGIT", "PVR"),
        ("HAVCR2", "LGALS9"),  # TIM-3 / Galectin-9
    ],
    "cytokines": [
        ("IL1B", "IL1R1"),
        ("IL6", "IL6R"),
        ("IL10", "IL10RA"),
        ("TGFB1", "TGFBR1"),
        ("IFNG", "IFNGR1"),
        ("TNF", "TNFRSF1A"),
        ("CSF1", "CSF1R"),
        ("CCL2", "CCR2"),
        ("CXCL10", "CXCR3"),
        ("CXCL12", "CXCR4"),
    ],
    "growth_factors": [
        ("VEGFA", "KDR"),
        ("VEGFA", "FLT1"),
        ("EGF", "EGFR"),
        ("HGF", "MET"),
        ("IGF1", "IGF1R"),
        ("PDGFA", "PDGFRA"),
        ("FGF2", "FGFR1"),
    ],
    "tumor_microenvironment": [
        ("CD47", "SIRPA"),  # Don't eat me signal
        ("SELP", "SELPLG"),  # Adhesion
        ("ICAM1", "ITGAL"),
        ("VCAM1", "ITGA4"),
    ],
}


class InteractionAnalyzer:
    """
    Analyze cell-cell interactions in tumor microenvironment.

    Parameters
    ----------
    lr_pairs : dict
        Dictionary of ligand-receptor pairs by category

    Attributes:
    ----------
    interaction_scores_ : pd.DataFrame
        Interaction scores between cell types
    """

    def __init__(
        self,
        lr_pairs: Optional[Dict[str, List[Tuple[str, str]]]] = None,
    ):
        pairs = TME_INTERACTION_PAIRS if lr_pairs is None else lr_pairs
        if not isinstance(pairs, dict):
            raise ValueError("lr_pairs must map categories to explicit ligand/receptor pairs")
        for category, entries in pairs.items():
            if (
                not isinstance(category, str)
                or not category.strip()
                or not isinstance(entries, list)
            ):
                raise ValueError("Each interaction category requires a nonempty name and pair list")
            seen = set()
            for pair in entries:
                if (
                    not isinstance(pair, (tuple, list))
                    or len(pair) != 2
                    or any(not isinstance(gene, str) or not gene.strip() for gene in pair)
                    or tuple(pair) in seen
                ):
                    raise ValueError(
                        "Ligand/receptor pairs must be unique nonempty gene-name pairs"
                    )
                seen.add(tuple(pair))
        self.lr_pairs = deepcopy(pairs)
        self.interaction_scores_: Optional[pd.DataFrame] = None

    def analyze_interactions(
        self,
        adata: AnnData,
        sender_key: str,
        receiver_key: str,
        method: str = "product",
    ) -> pd.DataFrame:
        """
        Describe pooled expression support for supplied sender/receptor pairs.

        Scores pool cells in this input. They do not estimate independent-patient
        support, physical contact or signaling. Resource coverage and the exact
        aggregation scope remain in result attrs, including for an empty result.

        Parameters
        ----------
        adata : AnnData
            Expression data
        sender_key : str
            Column indicating sender cell types
        receiver_key : str
            Column indicating receiver cell types
        method : str
            Scoring method ("product", "mean")

        Returns:
        -------
        pd.DataFrame
            Interaction scores
        """
        _validate_interaction_inputs(adata, sender_key, receiver_key, method)
        results, missing_pairs = [], []
        measured_pairs = 0

        sender_types = adata.obs[sender_key].unique()
        receiver_types = adata.obs[receiver_key].unique()

        for category, pairs in self.lr_pairs.items():
            for ligand, receptor in pairs:
                # Check if genes exist
                if ligand not in adata.var_names or receptor not in adata.var_names:
                    missing_pairs.append(
                        {
                            "category": category,
                            "ligand": ligand,
                            "receptor": receptor,
                            "missing_genes": sorted(
                                {gene for gene in (ligand, receptor) if gene not in adata.var_names}
                            ),
                        }
                    )
                    continue
                measured_pairs += 1

                # Get expression
                ligand_expr = adata[:, ligand].X
                receptor_expr = adata[:, receptor].X

                if hasattr(ligand_expr, "toarray"):
                    ligand_expr = ligand_expr.toarray().flatten()
                if hasattr(receptor_expr, "toarray"):
                    receptor_expr = receptor_expr.toarray().flatten()

                # Calculate for each sender-receiver pair
                for sender in sender_types:
                    for receiver in receiver_types:
                        sender_mask = adata.obs[sender_key] == sender
                        receiver_mask = adata.obs[receiver_key] == receiver

                        if sender_mask.sum() == 0 or receiver_mask.sum() == 0:
                            continue

                        ligand_mean = ligand_expr[sender_mask].mean()
                        receptor_mean = receptor_expr[receiver_mask].mean()

                        if method == "product":
                            score = ligand_mean * receptor_mean
                        elif method == "mean":
                            score = (ligand_mean + receptor_mean) / 2
                        else:
                            raise ValueError(f"Unknown method: {method}")

                        results.append(
                            {
                                "category": category,
                                "ligand": ligand,
                                "receptor": receptor,
                                "sender": sender,
                                "receiver": receiver,
                                "interaction_score": score,
                                "ligand_expression": ligand_mean,
                                "receptor_expression": receptor_mean,
                            }
                        )

        result = pd.DataFrame(results, columns=_SCORE_COLUMNS)
        result.attrs = {
            "expression_source": "X",
            "method": method,
            "aggregation": "pooled_cell_groups",
            "independent_unit_support": "not_assessed",
            "n_cells": adata.n_obs,
            "requested_lr_pairs": sum(len(pairs) for pairs in self.lr_pairs.values()),
            "measured_lr_pairs": measured_pairs,
            "missing_lr_pairs": missing_pairs,
            "scientific_validation": "NOT_EVALUATED",
            "claim_boundary": "Descriptive pooled expression support; not patient-level inference, contact or confirmed communication.",
        }
        self.interaction_scores_ = result
        return self.interaction_scores_

    def find_significant_interactions(
        self,
        adata: AnnData,
        n_permutations: int = 100,
        pvalue_threshold: float = 0.05,
    ) -> pd.DataFrame:
        """Unavailable until a valid null model and multiple-testing procedure exist.

        Descriptive scores remain available through ``analyze_interactions``.
        This method previously returned random placeholder p-values; those
        results must not be used for inference.
        """
        raise NotImplementedError(
            "Interaction significance is unavailable: the former implementation "
            "returned placeholder p-values. Use descriptive interaction scores "
            "or an independently validated communication backend."
        )


def analyze_cell_interactions(
    adata: AnnData,
    sender_key: str = "cell_type",
    receiver_key: str = "cell_type",
    key_added: str = "interactions",
) -> pd.DataFrame:
    """
    Analyze cell-cell interactions in tumor microenvironment.

    Parameters
    ----------
    adata : AnnData
        Expression data
    sender_key : str
        Column indicating sender cell types
    receiver_key : str
        Column indicating receiver cell types
    key_added : str
        Key for storing results

    Returns:
    -------
    pd.DataFrame
        Interaction scores
    """
    analyzer = InteractionAnalyzer()
    scores = analyzer.analyze_interactions(adata, sender_key, receiver_key)

    log.info(f"Analyzed {len(scores)} potential interactions")

    return scores


def find_dominant_interactions(
    adata: AnnData,
    groupby: str = "cell_type",
    top_n: int = 10,
) -> pd.DataFrame:
    """
    Find dominant interactions for each cell type.

    Parameters
    ----------
    adata : AnnData
        Expression data
    groupby : str
        Column indicating cell types
    top_n : int
        Number of top interactions

    Returns:
    -------
    pd.DataFrame
        Top interactions per cell type
    """
    if isinstance(top_n, (bool, np.bool_)) or not isinstance(top_n, Integral) or top_n < 1:
        raise ValueError("top_n must be a positive integer")
    analyzer = InteractionAnalyzer()
    scores = analyzer.analyze_interactions(adata, groupby, groupby)
    if scores.empty:
        return scores.copy()

    # Group by sender and get top interactions
    top_interactions = []
    for sender in scores["sender"].unique():
        sender_scores = scores[scores["sender"] == sender]
        top = sender_scores.nlargest(top_n, "interaction_score")
        top_interactions.append(top)

    result = pd.concat(top_interactions, ignore_index=True)
    result.attrs = deepcopy(scores.attrs)
    return result


def score_immune_interactions(
    adata: AnnData,
    tumor_key: str = "is_malignant",
    immune_key: str = "cell_type",
) -> pd.DataFrame:
    """
    Score tumor-immune interactions.

    Parameters
    ----------
    adata : AnnData
        Expression data
    tumor_key : str
        Column indicating tumor cells
    immune_key : str
        Column indicating immune cell types

    Returns:
    -------
    pd.DataFrame
        Tumor-immune interaction scores
    """
    results = []

    # Check if keys exist
    if tumor_key not in adata.obs.columns:
        log.warning(f"Tumor key {tumor_key} not found")
        return pd.DataFrame()

    if immune_key not in adata.obs.columns:
        log.warning(f"Immune key {immune_key} not found")
        return pd.DataFrame()

    # Get immune checkpoint pairs
    checkpoint_pairs = TME_INTERACTION_PAIRS.get("immune_checkpoints", [])

    for ligand, receptor in checkpoint_pairs:
        if ligand not in adata.var_names or receptor not in adata.var_names:
            continue

        # Get expression
        ligand_expr = adata[:, ligand].X
        receptor_expr = adata[:, receptor].X

        if hasattr(ligand_expr, "toarray"):
            ligand_expr = ligand_expr.toarray().flatten()
        if hasattr(receptor_expr, "toarray"):
            receptor_expr = receptor_expr.toarray().flatten()

        # Tumor expression of ligand
        tumor_mask = adata.obs[tumor_key]
        tumor_ligand = ligand_expr[tumor_mask].mean()

        # Immune expression of receptor
        for immune_type in adata.obs[immune_key].unique():
            immune_mask = adata.obs[immune_key] == immune_type
            immune_receptor = receptor_expr[immune_mask].mean()

            score = tumor_ligand * immune_receptor

            results.append(
                {
                    "checkpoint_pair": f"{ligand}-{receptor}",
                    "ligand": ligand,
                    "receptor": receptor,
                    "immune_type": immune_type,
                    "interaction_score": score,
                    "ligand_expression_tumor": tumor_ligand,
                    "receptor_expression_immune": immune_receptor,
                }
            )

    return pd.DataFrame(results)
