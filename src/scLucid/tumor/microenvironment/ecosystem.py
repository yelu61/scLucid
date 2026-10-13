"""
Tumor ecosystem analysis.

This module provides tools for analyzing the tumor ecosystem
as a whole, including cellular composition and spatial organization.
"""

import logging
from typing import List, Optional

import numpy as np
import pandas as pd
from anndata import AnnData

log = logging.getLogger(__name__)


class EcosystemAnalyzer:
    """
    Analyze tumor ecosystem composition and properties.

    Parameters
    ----------
    cell_type_key : str
        Column containing cell type annotations

    Attributes:
    ----------
    composition_ : pd.DataFrame
        Cellular composition of ecosystem
    """

    def __init__(
        self,
        cell_type_key: str = "cell_type",
    ):
        self.cell_type_key = cell_type_key
        self.composition_: Optional[pd.DataFrame] = None

    def analyze_ecosystem_composition(
        self,
        adata: AnnData,
        groupby: Optional[str] = None,
    ) -> pd.DataFrame:
        """
        Analyze cellular composition of tumor ecosystem.

        Parameters
        ----------
        adata : AnnData
            Expression data
        groupby : str, optional
            Column to group by (e.g., sample, patient)

        Returns:
        -------
        pd.DataFrame
            Ecosystem composition
        """
        if adata.n_obs == 0:
            raise ValueError("Ecosystem composition requires observed cells")
        columns = [self.cell_type_key] + ([groupby] if groupby else [])
        if (
            adata.obs[columns].isna().any().any()
            or adata.obs[columns].astype(str).apply(lambda col: col.str.strip().eq("")).any().any()
        ):
            raise ValueError("Ecosystem labels must be complete and nonempty")
        if groupby == self.cell_type_key:
            raise ValueError("Sample grouping must differ from cell type")
        if groupby is None:
            counts = adata.obs[self.cell_type_key].value_counts()
            counts = counts[counts > 0]
            count_table = pd.DataFrame([counts], index=pd.Index(["all"], name="group"))
        else:
            from ...analysis.proportion.stats import compute_celltype_proportion

            count_table = compute_celltype_proportion(
                adata, celltype_col=self.cell_type_key, sample_col=groupby, normalize=False
            )
        composition = count_table.div(count_table.sum(axis=1), axis=0)
        composition.columns = [f"{column}_freq" for column in composition.columns]
        composition["total_cells"] = count_table.sum(axis=1)
        composition.index.name = "group"
        self.composition_ = composition.reset_index()
        self.composition_.attrs["denominator"] = (
            "all cells in the supplied object within each group"
        )
        return self.composition_

    def calculate_ecosystem_diversity(
        self,
        adata: AnnData,
        groupby: Optional[str] = None,
    ) -> pd.DataFrame:
        """
        Calculate diversity metrics for tumor ecosystem.

        Parameters
        ----------
        adata : AnnData
            Expression data
        groupby : str, optional
            Column to group by

        Returns:
        -------
        pd.DataFrame
            Diversity metrics
        """
        results = []

        if groupby is None:
            groups = [("all", adata)]
        else:
            groups = [(g, adata[adata.obs[groupby] == g]) for g in adata.obs[groupby].unique()]

        for group_name, group_adata in groups:
            composition = group_adata.obs[self.cell_type_key].value_counts(normalize=True)
            composition = composition[composition > 0]
            proportions = composition.values

            # Shannon diversity
            shannon = -np.sum(proportions * np.log(proportions + 1e-10))

            # Simpson diversity
            simpson = 1 - np.sum(proportions**2)

            # Richness
            richness = len(proportions)

            results.append(
                {
                    "group": group_name,
                    "shannon_diversity": shannon,
                    "simpson_diversity": simpson,
                    "richness": richness,
                    "evenness": shannon / np.log(richness) if richness > 1 else 0,
                    "dominant_type": composition.index[0],
                    "dominant_freq": proportions[0],
                }
            )

        return pd.DataFrame(results)

    def identify_ecosystem_subtypes(
        self,
        adata: AnnData,
        n_clusters: int = 3,
        *,
        sample_key: Optional[str] = None,
        patient_key: Optional[str] = None,
        random_state: int = 42,
    ) -> pd.Series:
        """Exploratory KMeans of sample compositions, not validated ecotypes.

        ``sample_key`` is required. When patients have repeated samples, use a
        prespecified sample selection/aggregation first; this method refuses to
        overweight repeated patients when ``patient_key`` is supplied.
        """
        from sklearn.cluster import KMeans

        if sample_key is None:
            raise ValueError("sample_key is required for ecosystem subtypes")
        composition = self.analyze_ecosystem_composition(adata, groupby=sample_key)
        if patient_key:
            metadata = adata.obs[[sample_key, patient_key]].drop_duplicates()
            if (
                metadata.isna().any().any()
                or metadata.astype(str).apply(lambda col: col.str.strip().eq("")).any().any()
            ):
                raise ValueError("Sample/patient metadata must be complete")
            if metadata[sample_key].duplicated().any() or metadata[patient_key].duplicated().any():
                raise ValueError("Provide one sample per patient before ecosystem clustering")
        X = composition.filter(like="_freq").to_numpy()
        if not isinstance(n_clusters, int) or not 2 <= n_clusters < len(X):
            raise ValueError("n_clusters must be at least 2 and less than the number of samples")
        if len(np.unique(X, axis=0)) < n_clusters:
            raise ValueError("Too few distinct sample compositions for requested clusters")
        labels = KMeans(n_clusters=n_clusters, random_state=random_state, n_init=10).fit_predict(X)
        result = pd.Series(labels, index=composition["group"], name="ecosystem_subtype")
        result.attrs.update(
            evidence_level="exploratory",
            sample_key=sample_key,
            claim_boundary="Composition clusters; stability and external validation required",
        )
        return result


def analyze_ecosystem_composition(
    adata: AnnData,
    cell_type_key: str = "cell_type",
    groupby: Optional[str] = None,
) -> pd.DataFrame:
    """
    Analyze tumor ecosystem composition.

    Parameters
    ----------
    adata : AnnData
        Expression data
    cell_type_key : str
        Column with cell types
    groupby : str, optional
        Column to group by

    Returns:
    -------
    pd.DataFrame
        Ecosystem composition
    """
    analyzer = EcosystemAnalyzer(cell_type_key=cell_type_key)
    return analyzer.analyze_ecosystem_composition(adata, groupby)


def calculate_tumor_microenvironment_score(
    adata: AnnData,
    cell_type_key: str = "cell_type",
    immune_types: Optional[List[str]] = None,
    stromal_types: Optional[List[str]] = None,
) -> pd.DataFrame:
    """
    Calculate tumor microenvironment scores.

    Parameters
    ----------
    adata : AnnData
        Expression data
    cell_type_key : str
        Column with cell types
    immune_types : list, optional
        List of immune cell types
    stromal_types : list, optional
        List of stromal cell types

    Returns:
    -------
    pd.DataFrame
        TME scores
    """
    if immune_types is None:
        immune_types = ["T cell", "B cell", "NK cell", "Macrophage", "Monocyte", "DC"]

    if stromal_types is None:
        stromal_types = ["Fibroblast", "Endothelial", "Pericyte"]

    composition = adata.obs[cell_type_key].value_counts(normalize=True)

    # Calculate scores
    immune_score = sum(composition.get(ct, 0) for ct in immune_types)
    stromal_score = sum(composition.get(ct, 0) for ct in stromal_types)

    # Calculate ratios
    tumor_score = 1 - immune_score - stromal_score
    immune_to_tumor = immune_score / (tumor_score + 1e-6)

    return pd.DataFrame(
        [
            {
                "immune_score": immune_score,
                "stromal_score": stromal_score,
                "tumor_score": tumor_score,
                "immune_to_tumor_ratio": immune_to_tumor,
                "stromal_to_tumor_ratio": stromal_score / (tumor_score + 1e-6),
            }
        ]
    )


def compare_ecosystems(
    adata1: AnnData,
    adata2: AnnData,
    cell_type_key: str = "cell_type",
) -> pd.DataFrame:
    """
    Compare two tumor ecosystems.

    Parameters
    ----------
    adata1 : AnnData
        First ecosystem
    adata2 : AnnData
        Second ecosystem
    cell_type_key : str
        Column with cell types

    Returns:
    -------
    pd.DataFrame
        Comparison results
    """
    comp1 = adata1.obs[cell_type_key].value_counts(normalize=True)
    comp2 = adata2.obs[cell_type_key].value_counts(normalize=True)

    # Get all cell types
    all_types = set(comp1.index) | set(comp2.index)

    results = []
    for cell_type in all_types:
        results.append(
            {
                "cell_type": cell_type,
                "freq_ecosystem1": comp1.get(cell_type, 0),
                "freq_ecosystem2": comp2.get(cell_type, 0),
                "difference": comp2.get(cell_type, 0) - comp1.get(cell_type, 0),
            }
        )

    return pd.DataFrame(results).sort_values("difference", ascending=False)
