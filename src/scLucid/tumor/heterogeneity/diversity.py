"""
Tumor diversity indices and heterogeneity quantification.

This module provides tools for calculating various diversity indices
to quantify intratumoral heterogeneity.
"""

import logging
from typing import Dict, List, Optional

import numpy as np
import pandas as pd
from anndata import AnnData
from scipy.spatial.distance import pdist

log = logging.getLogger(__name__)


def shannon_diversity_index(proportions: np.ndarray) -> float:
    """
    Calculate Shannon diversity index.

    H' = -sum(p_i * log(p_i))

    Parameters
    ----------
    proportions : np.ndarray
        Proportion of each clone/type

    Returns:
    -------
    float
        Shannon diversity index
    """
    proportions = proportions[proportions > 0]  # Remove zeros
    if len(proportions) == 0:
        return 0.0
    return -np.sum(proportions * np.log(proportions))


def simpson_diversity_index(proportions: np.ndarray) -> float:
    """
    Calculate Simpson's diversity index.

    D = 1 - sum(p_i^2)

    Parameters
    ----------
    proportions : np.ndarray
        Proportion of each clone/type

    Returns:
    -------
    float
        Simpson's diversity index
    """
    return 1 - np.sum(proportions**2)


def inverse_simpson_index(proportions: np.ndarray) -> float:
    """
    Calculate inverse Simpson's index.

    1/D = 1 / sum(p_i^2)

    Parameters
    ----------
    proportions : np.ndarray
        Proportion of each clone/type

    Returns:
    -------
    float
        Inverse Simpson's index
    """
    proportions = proportions[proportions > 0]
    if len(proportions) == 0:
        return 0.0
    return 1 / np.sum(proportions**2)


def gini_simpson_index(proportions: np.ndarray) -> float:
    """
    Calculate Gini-Simpson index.

    GS = 1 - sum(p_i^2)

    Parameters
    ----------
    proportions : np.ndarray
        Proportion of each clone/type

    Returns:
    -------
    float
        Gini-Simpson index
    """
    return 1 - np.sum(proportions**2)


def berger_parker_index(proportions: np.ndarray) -> float:
    """
    Calculate Berger-Parker dominance index.

    D = max(p_i)

    Parameters
    ----------
    proportions : np.ndarray
        Proportion of each clone/type

    Returns:
    -------
    float
        Berger-Parker index
    """
    return np.max(proportions)


def fisher_alpha(counts: np.ndarray) -> float:
    """
    Estimate Fisher's alpha diversity.

    Uses the relationship S = alpha * ln(1 + N/alpha)
    where S is species richness and N is total individuals.

    Parameters
    ----------
    counts : np.ndarray
        Count of each clone/type

    Returns:
    -------
    float
        Fisher's alpha
    """
    from scipy.optimize import fsolve

    S = np.sum(counts > 0)
    N = np.sum(counts)

    if S <= 1 or N <= 1:
        return 0.0

    def equation(alpha):
        return alpha * np.log(1 + N / alpha) - S

    try:
        alpha = fsolve(equation, S)[0]
        return max(0, alpha)
    except:
        return 0.0


class DiversityAnalyzer:
    """
    Analyze diversity and heterogeneity in tumor samples.

    Parameters
    ----------
    metrics : list
        List of diversity metrics to calculate

    Attributes:
    ----------
    diversity_scores_ : pd.DataFrame
        Diversity scores per sample
    """

    def __init__(
        self,
        metrics: Optional[List[str]] = None,
    ):
        self.metrics = metrics or [
            "shannon",
            "simpson",
            "inverse_simpson",
            "gini_simpson",
            "berger_parker",
            "fisher_alpha",
        ]
        self.diversity_scores_: Optional[pd.DataFrame] = None

    def calculate_diversity_indices(
        self,
        adata: AnnData,
        groupby: str,
        sample_key: Optional[str] = None,
    ) -> pd.DataFrame:
        """
        Calculate diversity indices for tumor samples.

        Parameters
        ----------
        adata : AnnData
            Expression data
        groupby : str
            Column defining groups (e.g., clones, cell types)
        sample_key : str, optional
            Column defining samples

        Returns:
        -------
        pd.DataFrame
            Diversity indices
        """
        results = []

        if sample_key is None:
            # Single sample analysis
            proportions = self._get_proportions(adata, groupby)
            result = self._calculate_metrics(proportions)
            result["sample"] = "all"
            results.append(result)
        else:
            # Multi-sample analysis
            for sample in adata.obs[sample_key].unique():
                mask = adata.obs[sample_key] == sample
                sample_adata = adata[mask]
                proportions = self._get_proportions(sample_adata, groupby)
                result = self._calculate_metrics(proportions)
                result["sample"] = sample
                results.append(result)

        self.diversity_scores_ = pd.DataFrame(results)
        return self.diversity_scores_

    def _get_proportions(
        self,
        adata: AnnData,
        groupby: str,
    ) -> np.ndarray:
        """Get proportions of each group."""
        counts = adata.obs[groupby].value_counts()
        proportions = counts.values / counts.sum()
        return proportions

    def _calculate_metrics(self, proportions: np.ndarray) -> Dict:
        """Calculate all diversity metrics."""
        result = {}
        counts = (proportions * 1000).astype(int)  # Approximate counts

        if "shannon" in self.metrics:
            result["shannon"] = shannon_diversity_index(proportions)
        if "simpson" in self.metrics:
            result["simpson"] = simpson_diversity_index(proportions)
        if "inverse_simpson" in self.metrics:
            result["inverse_simpson"] = inverse_simpson_index(proportions)
        if "gini_simpson" in self.metrics:
            result["gini_simpson"] = gini_simpson_index(proportions)
        if "berger_parker" in self.metrics:
            result["berger_parker"] = berger_parker_index(proportions)
        if "fisher_alpha" in self.metrics:
            result["fisher_alpha"] = fisher_alpha(counts)

        result["richness"] = np.sum(proportions > 0)
        result["evenness"] = result.get("shannon", 0) / np.log(result["richness"] + 1e-6)

        return result

    def estimate_intratumoral_heterogeneity(
        self,
        adata: AnnData,
        clone_key: str = "clone_id",
        sample_key: Optional[str] = None,
    ) -> pd.DataFrame:
        """
        Estimate intratumoral heterogeneity using multiple metrics.

        Parameters
        ----------
        adata : AnnData
            Expression data
        clone_key : str
            Column containing clone IDs
        sample_key : str, optional
            Column containing sample IDs

        Returns:
        -------
        pd.DataFrame
            Heterogeneity estimates
        """
        results = []

        samples = [None] if sample_key is None else adata.obs[sample_key].unique()

        for sample in samples:
            if sample is None:
                sample_adata = adata
            else:
                mask = adata.obs[sample_key] == sample
                sample_adata = adata[mask]

            # Clonal diversity
            clone_proportions = self._get_proportions(sample_adata, clone_key)

            # Calculate ITH metrics
            result = {
                "sample": sample or "all",
                "n_clones": len(clone_proportions),
                "clonal_diversity_shannon": shannon_diversity_index(clone_proportions),
                "clonal_diversity_simpson": simpson_diversity_index(clone_proportions),
                "dominant_clone_freq": np.max(clone_proportions),
                "purity": 1 - simpson_diversity_index(clone_proportions),
            }

            results.append(result)

        return pd.DataFrame(results)


def calculate_diversity_indices(
    adata: AnnData,
    groupby: str,
    metrics: Optional[List[str]] = None,
    sample_key: Optional[str] = None,
) -> pd.DataFrame:
    """
    Calculate diversity indices for tumor samples.

    Parameters
    ----------
    adata : AnnData
        Expression data
    groupby : str
        Column defining groups
    metrics : list, optional
        List of metrics to calculate
    sample_key : str, optional
        Column defining samples

    Returns:
    -------
    pd.DataFrame
        Diversity indices
    """
    analyzer = DiversityAnalyzer(metrics=metrics)
    return analyzer.calculate_diversity_indices(adata, groupby, sample_key)


def estimate_intratumoral_heterogeneity(
    adata: AnnData,
    clone_key: str = "clone_id",
    sample_key: Optional[str] = None,
) -> pd.DataFrame:
    """
    Estimate intratumoral heterogeneity.

    Parameters
    ----------
    adata : AnnData
        Expression data
    clone_key : str
        Column containing clone IDs
    sample_key : str, optional
        Column containing sample IDs

    Returns:
    -------
    pd.DataFrame
        Heterogeneity estimates
    """
    analyzer = DiversityAnalyzer()
    return analyzer.estimate_intratumoral_heterogeneity(adata, clone_key, sample_key)


def calculate_transcriptional_diversity(
    adata: AnnData,
    sample_key: Optional[str] = None,
    n_pcs: int = 20,
) -> pd.DataFrame:
    """
    Calculate transcriptional diversity within samples.

    Uses PCA variance and cell-to-cell distance distribution.

    Parameters
    ----------
    adata : AnnData
        Expression data
    sample_key : str, optional
        Column defining samples
    n_pcs : int
        Number of principal components

    Returns:
    -------
    pd.DataFrame
        Transcriptional diversity metrics
    """
    results = []

    # Ensure PCA exists
    if "X_pca" not in adata.obsm:
        from scanpy.preprocessing import pca

        pca(adata, n_comps=n_pcs)

    samples = [None] if sample_key is None else adata.obs[sample_key].unique()

    for sample in samples:
        if sample is None:
            sample_adata = adata
        else:
            mask = adata.obs[sample_key] == sample
            sample_adata = adata[mask]

        if sample_adata.n_obs < 10:
            continue

        # Get PCA coordinates
        X = sample_adata.obsm["X_pca"][:, :n_pcs]

        # Calculate pairwise distances
        distances = pdist(X, metric="euclidean")

        result = {
            "sample": sample or "all",
            "n_cells": sample_adata.n_obs,
            "mean_pairwise_distance": np.mean(distances),
            "std_pairwise_distance": np.std(distances),
            "median_pairwise_distance": np.median(distances),
            "max_pairwise_distance": np.max(distances),
        }

        results.append(result)

    return pd.DataFrame(results)


def calculate_malignant_ith_scores(
    adata: AnnData,
    *,
    sample_key: str,
    malignant_key: str,
    malignant_labels: Optional[List[str]] = None,
    use_rep: str = "X_pca",
    n_pcs: int = 30,
    outlier_sd: float = 3.0,
    min_cells: int = 30,
) -> pd.DataFrame:
    """
    Per-sample ITH score: mean distance of malignant cells to their centroid.

    Implements the intratumor heterogeneity score of Ma et al. 2019
    (Cancer Cell 36:418-430, liver cancer), also used by Wu et al. 2021
    (Nat Commun 12:2540, NSCLC) and Ge et al. 2023 (Clin Transl Med 13:e1490,
    gastric adenocarcinoma): for each sample, take malignant cells in a
    principal-component representation (default the first 30 PCs), compute
    each cell's Euclidean distance to the sample centroid, exclude cells
    beyond mean +/- ``outlier_sd`` standard deviations, and average the
    remaining distances.

    Parameters
    ----------
    adata : AnnData
        Expression data with an embedding in ``obsm[use_rep]``.
    sample_key : str
        ``obs`` column defining independent samples (e.g. patient-level
        tumor samples). Required; pooling samples is not supported.
    malignant_key : str
        ``obs`` column identifying malignant cells. Boolean masks are used
        directly; otherwise pass ``malignant_labels`` listing the values
        treated as malignant. All other cells are excluded.
    malignant_labels : list of str, optional
        Values of ``malignant_key`` considered malignant. Required when
        ``malignant_key`` is not boolean.
    use_rep : str
        ``obsm`` key with the representation. Must exist already; this
        function never recomputes PCA, because the score is only comparable
        across samples that share one consistently computed representation.
    n_pcs : int
        Number of leading components used (30 in the original publication).
    outlier_sd : float
        Cells farther than mean +/- ``outlier_sd`` * SD of the centroid
        distances are excluded before averaging.
    min_cells : int
        Minimum malignant cells required; samples below the threshold are
        retained with a NaN score and an explicit non-estimable reason.

    Returns:
    -------
    pd.DataFrame
        One row per observed sample with ``ith_score``, cell counts,
        excluded-outlier count, distance distribution summaries, the
        representation used, and a ``status`` column. Non-estimable samples
        are kept as rows; never drop them silently.

    Notes
    -----
    Interpretation boundary: this is within-sample transcriptional
    dispersion of cells already classified as malignant. It inherits every
    upstream choice (malignant calling, normalization, PCA/integration).
    Scores are comparable across samples within one consistently processed
    dataset; cross-dataset comparison and prognostic or therapy-response
    claims require independent validation.
    """
    if sample_key not in adata.obs.columns:
        raise KeyError(f"sample_key '{sample_key}' not found in adata.obs")
    if malignant_key not in adata.obs.columns:
        raise KeyError(f"malignant_key '{malignant_key}' not found in adata.obs")
    if use_rep not in adata.obsm:
        raise KeyError(
            f"Representation '{use_rep}' missing from adata.obsm. Compute it "
            "explicitly upstream; ITH scores are not recomputed on a silent "
            "per-call PCA because comparability requires one shared, "
            "consistently built representation."
        )
    n_available = adata.obsm[use_rep].shape[1]
    if n_pcs > n_available:
        raise ValueError(
            f"n_pcs={n_pcs} exceeds the {n_available} dimensions of "
            f"adata.obsm['{use_rep}']"
        )

    malignant_col = adata.obs[malignant_key]
    if malignant_col.dtype == bool:
        malignant_mask = malignant_col.to_numpy()
    else:
        if not malignant_labels:
            raise ValueError(
                f"malignant_key '{malignant_key}' is not boolean; pass "
                "malignant_labels listing the values treated as malignant"
            )
        malignant_mask = malignant_col.isin(list(malignant_labels)).to_numpy()

    sample_col = adata.obs[sample_key]
    na_mask = sample_col.isna().to_numpy() | pd.isna(malignant_col).to_numpy()
    n_excluded_na = int(na_mask.sum())
    if n_excluded_na:
        log.warning(
            "calculate_malignant_ith_scores: excluded %d cells with missing "
            "sample or malignant labels",
            n_excluded_na,
        )

    samples = pd.unique(sample_col[~sample_col.isna()])
    results = []
    for sample in samples:
        in_sample = (sample_col == sample).to_numpy()
        mask = in_sample & malignant_mask & ~na_mask
        n_malignant = int(mask.sum())

        base = {
            "sample": sample,
            "n_malignant_cells": n_malignant,
            "use_rep": use_rep,
            "n_pcs": n_pcs,
        }
        if n_malignant < min_cells:
            results.append(
                {
                    **base,
                    "n_used": n_malignant,
                    "n_outliers_excluded": 0,
                    "ith_score": np.nan,
                    "distance_mean": np.nan,
                    "distance_sd": np.nan,
                    "distance_median": np.nan,
                    "status": (
                        f"non_estimable: {n_malignant} malignant cells "
                        f"< min_cells={min_cells}"
                    ),
                }
            )
            continue

        X = np.asarray(adata.obsm[use_rep][mask, :n_pcs], dtype=float)
        finite = np.isfinite(X).all(axis=1)
        n_nonfinite = int((~finite).sum())
        if n_nonfinite:
            log.warning(
                "calculate_malignant_ith_scores: excluded %d cells with "
                "non-finite coordinates in sample %r",
                n_nonfinite,
                sample,
            )
            X = X[finite]

        centroid = X.mean(axis=0)
        distances = np.linalg.norm(X - centroid, axis=1)
        mean_d = float(distances.mean())
        sd_d = float(distances.std(ddof=1)) if len(distances) > 1 else 0.0
        keep = np.abs(distances - mean_d) <= outlier_sd * sd_d
        n_outliers = int((~keep).sum())

        results.append(
            {
                **base,
                "n_used": int(keep.sum()),
                "n_outliers_excluded": n_outliers,
                "ith_score": float(distances[keep].mean()),
                "distance_mean": mean_d,
                "distance_sd": sd_d,
                "distance_median": float(np.median(distances)),
                "status": "ok",
            }
        )

    result = pd.DataFrame(results)
    result.attrs["method"] = (
        "Ma2019_centroid_distance: mean Euclidean distance of malignant "
        "cells to the sample centroid in PC space, outliers beyond "
        f"mean +/- {outlier_sd} SD excluded"
    )
    result.attrs["references"] = [
        "Ma 2019 Cancer Cell 36:418-430 (doi:10.1016/j.ccell.2019.08.007)",
        "Wu 2021 Nat Commun 12:2540 (doi:10.1038/s41467-021-22801-0)",
        "Ge 2023 Clin Transl Med 13:e1490 (doi:10.1002/ctm2.1490)",
    ]
    result.attrs["n_cells_excluded_na"] = n_excluded_na
    return result
