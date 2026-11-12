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
from scipy.sparse import issparse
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
    outlier_method: str = "ma2019",
) -> pd.DataFrame:
    """
    Per-sample ITH score: mean distance of malignant cells to their centroid.

    Uses the centroid-distance definition of Ma et al. 2019
    (doi:10.1016/j.ccell.2019.08.007). The default outlier rule excludes a
    cell only when ALL first three PC coordinates lie outside their
    sample-specific mean +/- ``outlier_sd`` SD intervals. It is not a
    threshold on the distance distribution. Wu 2021 uses a different
    correlation-IQR metric; Ge 2023 is not a verified algorithm reference.

    Parameters
    ----------
    adata : AnnData
        Expression data with an embedding in ``obsm[use_rep]``.
    sample_key : str
        ``obs`` column defining specimens. Multiple specimens from one
        patient are not independent biological replicates.
    malignant_key : str
        ``obs`` column identifying malignant cells. Boolean masks are used
        directly; otherwise pass ``malignant_labels`` listing the values
        treated as malignant. Nullable booleans are supported. Missing
        labels are counted separately from known non-malignant cells.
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
        Positive finite SD multiplier (3.0 for the published rule).
        Sample SD (ddof=1) is an explicit implementation convention.
    min_cells : int
        Minimum cells required both after non-finite coordinate exclusion
        and after outlier exclusion; integer >= 2. This is an operational
        threshold, not a validated guarantee of score precision.
    outlier_method : str
        ``"ma2019"`` (default) requires at least three PCs and uses the
        all-first-three-PC rule; ``"none"`` disables trimming for sensitivity
        analysis. ``"distance_sd"`` explicitly reproduces the old radial
        trimming rule, which is NOT the Ma rule. No iterative trimming or
        centroid refitting is performed: all distances use the centroid of
        all finite malignant cells before trimming. This centroid convention
        is documented here, not claimed as verified author-code parity.

    Returns:
    -------
    pd.DataFrame
        One row per observed sample with ``ith_score``, cell counts,
        excluded-outlier count, distance distribution summaries, the
        representation used, and a ``status`` column. ``ith_score_unfiltered``
        and distance summaries use all finite malignant cells before trimming.
        ``n_used`` counts retained cells even when below ``min_cells``.
        Non-estimable samples are kept as rows; never drop them silently.
        ``attrs`` records parameters, missing metadata counts, and excluded
        cell identifiers. Save it separately when exporting to CSV.

    Notes:
    -----
    Interpretation boundary: this is within-sample transcriptional
    dispersion of cells already classified as malignant. It inherits every
    upstream choice (malignant calling, normalization, PCA/integration).
    A shared representation is necessary but not sufficient for comparability;
    this function cannot verify its provenance or remove technical confounding.
    Non-PC embeddings change the estimand and are not Ma-method replication.
    Review sensitivity to PC count, sampling, QC, and malignant-cell selection.
    Cross-dataset comparison and prognostic or therapy-response claims require
    independent validation. The input AnnData is never modified.
    """
    for name, value, minimum in [("n_pcs", n_pcs, 1), ("min_cells", min_cells, 2)]:
        if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)):
            raise ValueError(f"{name} must be an integer >= {minimum}")
        if value < minimum:
            raise ValueError(f"{name} must be an integer >= {minimum}")
    if (
        isinstance(outlier_sd, (bool, np.bool_))
        or not isinstance(outlier_sd, (int, float, np.integer, np.floating))
        or not np.isfinite(outlier_sd)
        or outlier_sd <= 0
    ):
        raise ValueError("outlier_sd must be a positive finite number")
    if outlier_method not in ("ma2019", "distance_sd", "none"):
        raise ValueError("outlier_method must be 'ma2019', 'distance_sd', or 'none'")
    if outlier_method == "ma2019" and n_pcs < 3:
        raise ValueError("The ma2019 outlier rule requires n_pcs >= 3")
    if sample_key == malignant_key:
        raise ValueError("sample_key and malignant_key must be distinct")
    if not adata.obs_names.is_unique or not adata.obs.columns.is_unique:
        raise ValueError("Unique cell identifiers and obs column names are required")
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
    rep = adata.obsm[use_rep]
    if isinstance(rep, pd.DataFrame):
        rep = rep.to_numpy()
    elif issparse(rep):
        rep = rep.tocsr()
    else:
        rep = np.asarray(rep)
    if rep.ndim != 2 or rep.shape[0] != adata.n_obs or rep.dtype.kind not in "fiu":
        raise ValueError("Representation must be a two-dimensional real numeric cell matrix")
    n_available = rep.shape[1]
    if n_pcs > n_available:
        raise ValueError(
            f"n_pcs={n_pcs} exceeds the {n_available} dimensions of "
            f"adata.obsm['{use_rep}']"
        )

    malignant_col = adata.obs[malignant_key]
    if malignant_labels is not None:
        if isinstance(malignant_labels, (str, bytes)) or not pd.api.types.is_list_like(
            malignant_labels
        ):
            raise ValueError("malignant_labels must be a nonempty sequence of labels")
        malignant_labels = list(malignant_labels)
        if not malignant_labels or np.asarray(pd.isna(malignant_labels)).any():
            raise ValueError("malignant_labels must be nonempty and contain no missing values")
        malignant_mask = malignant_col.isin(malignant_labels).to_numpy(dtype=bool)
    elif pd.api.types.is_bool_dtype(malignant_col.dtype):
        malignant_mask = malignant_col.eq(True).fillna(False).to_numpy(dtype=bool)
    else:
        raise ValueError(
            f"malignant_key '{malignant_key}' is not boolean; pass "
            "malignant_labels listing the values treated as malignant"
        )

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
    outlier_cell_ids = []
    nonfinite_cell_ids = []
    for sample in samples:
        in_sample = (sample_col == sample).fillna(False).to_numpy(dtype=bool)
        mask = in_sample & malignant_mask & ~na_mask
        n_malignant = int(mask.sum())

        X = rep[mask, :n_pcs]
        X = np.asarray(X.toarray() if issparse(X) else X, dtype=float)
        cell_ids = adata.obs_names[mask]
        finite = np.isfinite(X).all(axis=1)
        n_nonfinite = int((~finite).sum())
        nonfinite_cell_ids.extend(cell_ids[~finite].tolist())
        X = X[finite]
        cell_ids = cell_ids[finite]
        n_finite = len(X)
        row = {
            "sample": sample,
            "n_sample_cells": int(in_sample.sum()),
            "n_missing_malignant_labels": int((in_sample & malignant_col.isna()).sum()),
            "n_malignant_cells": n_malignant,
            "n_nonfinite_excluded": n_nonfinite,
            "n_finite_cells": n_finite,
            "n_used": n_finite,
            "n_outliers_excluded": 0,
            "ith_score": np.nan,
            "ith_score_unfiltered": np.nan,
            "distance_mean": np.nan,
            "distance_sd": np.nan,
            "distance_median": np.nan,
            "use_rep": use_rep,
            "n_pcs": n_pcs,
            "outlier_method": outlier_method,
            "status": "ok",
        }
        if n_nonfinite:
            log.warning(
                "calculate_malignant_ith_scores: excluded %d cells with "
                "non-finite coordinates in sample %r",
                n_nonfinite,
                sample,
            )
        if n_finite < min_cells:
            row["status"] = (
                f"non_estimable: {n_finite} finite malignant cells < min_cells={min_cells}"
            )
            results.append(row)
            continue

        with np.errstate(over="ignore", invalid="ignore"):
            centroid = X.mean(axis=0)
            distances = np.linalg.norm(X - centroid, axis=1)
            pc_sd = X[:, :3].std(axis=0, ddof=1)
            mean_d = float(distances.mean())
            sd_d = float(distances.std(ddof=1))
        if (
            not np.isfinite(distances).all()
            or not np.isfinite(pc_sd).all()
            or not np.isfinite([mean_d, sd_d]).all()
        ):
            raise ValueError(f"Numerical overflow in representation for sample {sample!r}")
        if outlier_method == "ma2019":
            keep = ~np.all(np.abs(X[:, :3] - centroid[:3]) > outlier_sd * pc_sd, axis=1)
        elif outlier_method == "distance_sd":
            keep = np.abs(distances - mean_d) <= outlier_sd * sd_d
        else:
            keep = np.ones(n_finite, dtype=bool)
        n_outliers = int((~keep).sum())
        outlier_cell_ids.extend(cell_ids[~keep].tolist())
        row.update({
            "n_used": int(keep.sum()),
            "n_outliers_excluded": n_outliers,
            "ith_score_unfiltered": mean_d,
            "distance_mean": mean_d,
            "distance_sd": sd_d,
            "distance_median": float(np.median(distances)),
        })
        if row["n_used"] < min_cells:
            row["status"] = (
                f"non_estimable: {row['n_used']} cells after outlier exclusion "
                f"< min_cells={min_cells}"
            )
        else:
            row["ith_score"] = float(distances[keep].mean())
        results.append(row)

    columns = [
        "sample", "n_sample_cells", "n_missing_malignant_labels", "n_malignant_cells",
        "n_nonfinite_excluded", "n_finite_cells", "n_used", "n_outliers_excluded",
        "ith_score", "ith_score_unfiltered", "distance_mean", "distance_sd",
        "distance_median", "use_rep", "n_pcs", "outlier_method", "status",
    ]
    result = pd.DataFrame(results, columns=columns)
    result.attrs["method"] = f"pca_centroid_distance; outlier_method={outlier_method}"
    result.attrs["method_version"] = "2"
    result.attrs["parameters"] = {
        "sample_key": sample_key, "malignant_key": malignant_key,
        "malignant_labels": malignant_labels, "use_rep": use_rep,
        "n_pcs": int(n_pcs), "outlier_method": outlier_method,
        "outlier_sd": float(outlier_sd), "min_cells": int(min_cells),
        "sd_ddof": 1, "centroid_policy": "all_finite_malignant_cells_before_trimming",
    }
    result.attrs["references"] = [
        "Ma 2019 Cancer Cell 36:418-430 (doi:10.1016/j.ccell.2019.08.007)",
    ]
    result.attrs["n_cells_excluded_na"] = n_excluded_na
    result.attrs["n_missing_sample"] = int(sample_col.isna().sum())
    result.attrs["n_missing_malignant_label"] = int(malignant_col.isna().sum())
    result.attrs["outlier_cell_ids"] = outlier_cell_ids
    result.attrs["nonfinite_cell_ids"] = nonfinite_cell_ids
    result.attrs["claim_boundary"] = (
        "Descriptive within-specimen malignant-cell transcriptional dispersion; "
        "not genetic diversity or a validated prognostic/predictive biomarker. "
        "Shared representation provenance and comparability require upstream review."
    )
    return result
