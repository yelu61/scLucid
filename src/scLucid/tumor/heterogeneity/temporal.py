"""
Temporal dynamics and longitudinal heterogeneity analysis.

This module provides tools for tracking tumor heterogeneity
dynamics over time and treatment response.
"""

import logging
from numbers import Integral, Real
from typing import Optional

import numpy as np
import pandas as pd
from anndata import AnnData

log = logging.getLogger(__name__)


class TemporalAnalyzer:
    """
    Analyze temporal dynamics of tumor heterogeneity.

    Parameters
    ----------
    time_key : str
        Column containing time points

    Attributes:
    ----------
    dynamics_ : pd.DataFrame
        Temporal dynamics metrics
    """

    def __init__(
        self,
        time_key: str = "time_point",
    ):
        self.time_key = time_key
        self.dynamics_: Optional[pd.DataFrame] = None

    def track_temporal_dynamics(
        self,
        adata: AnnData,
        clone_key: str = "clone_id",
        patient_key: Optional[str] = None,
    ) -> pd.DataFrame:
        """
        Track clone dynamics over time.

        Parameters
        ----------
        adata : AnnData
            Expression data with multiple time points
        clone_key : str
            Column containing clone IDs
        patient_key : str, optional
            Column containing patient IDs

        Returns:
        -------
        pd.DataFrame
            Temporal dynamics metrics
        """
        results = []

        if patient_key is None:
            patients = ["patient_1"]
        else:
            patients = adata.obs[patient_key].unique()

        for patient in patients:
            if patient_key:
                patient_mask = adata.obs[patient_key] == patient
                patient_adata = adata[patient_mask]
            else:
                patient_adata = adata

            time_points = sorted(patient_adata.obs[self.time_key].unique())

            for time_point in time_points:
                mask = patient_adata.obs[self.time_key] == time_point
                time_adata = patient_adata[mask]

                # Calculate clonal composition
                clone_counts = time_adata.obs[clone_key].value_counts()
                clone_props = clone_counts / clone_counts.sum()

                # Calculate diversity
                shannon = -np.sum(clone_props * np.log(clone_props + 1e-10))
                simpson = 1 - np.sum(clone_props**2)

                result = {
                    "patient": patient,
                    "time_point": time_point,
                    "n_cells": time_adata.n_obs,
                    "n_clones": len(clone_counts),
                    "shannon_diversity": shannon,
                    "simpson_diversity": simpson,
                    "dominant_clone": clone_counts.index[0],
                    "dominant_clone_freq": clone_props.iloc[0],
                }

                # Add clone frequencies
                for clone, freq in clone_props.items():
                    result[f"clone_{clone}_freq"] = freq

                results.append(result)

        self.dynamics_ = pd.DataFrame(results)
        return self.dynamics_

    def analyze_treatment_response_trajectory(
        self,
        adata: AnnData,
        treatment_key: str = "treatment",
        response_key: str = "response",
        clone_key: str = "clone_id",
        *,
        patient_key: Optional[str] = None,
        sample_key: Optional[str] = None,
    ) -> pd.DataFrame:
        """Summarize each actual patient/sample/time observation separately.

        Both identifiers are required. This is descriptive clonal diversity,
        not a model of response or a reconstruction of lineage/causal dynamics.
        """
        if patient_key is None or sample_key is None:
            raise ValueError(
                "patient_key and sample_key are required; pooled time points are invalid"
            )
        keys = [patient_key, sample_key, self.time_key, treatment_key, response_key, clone_key]
        if len(keys) != len(set(keys)):
            raise ValueError(
                "Patient, sample, time, treatment, response and clone keys must differ"
            )
        frame = adata.obs[keys]
        if (
            frame.empty
            or frame.isna().any().any()
            or frame.astype(str).apply(lambda col: col.str.strip().eq("")).any().any()
        ):
            raise ValueError("Complete nonempty patient/sample/time and clone metadata required")
        for col in [patient_key, self.time_key, treatment_key, response_key]:
            if frame.groupby(sample_key, observed=True)[col].nunique().gt(1).any():
                raise ValueError(f"Metadata '{col}' is inconsistent within sample '{sample_key}'")
        rows = []
        for sample, block in frame.groupby(sample_key, observed=True, sort=False):
            counts = block[clone_key].value_counts()
            counts = counts[counts > 0]
            proportions = counts / counts.sum()
            rows.append(
                {
                    "patient": block[patient_key].iloc[0],
                    "sample": sample,
                    "time_point": block[self.time_key].iloc[0],
                    "treatment": block[treatment_key].iloc[0],
                    "response": block[response_key].iloc[0],
                    "n_cells": len(block),
                    "n_clones": len(counts),
                    "shannon_diversity": float(-(proportions * np.log(proportions)).sum()),
                }
            )
        result = pd.DataFrame(rows)
        result.attrs.update(
            patient_key=patient_key,
            sample_key=sample_key,
            claim_boundary="Sample-level observed clone summaries; not response prediction or lineage direction",
        )
        return result

    def calculate_clone_turnover(
        self,
        adata: AnnData,
        clone_key: str = "clone_id",
        patient_key: Optional[str] = None,
    ) -> pd.DataFrame:
        """
        Calculate clone turnover between time points.

        Parameters
        ----------
        adata : AnnData
            Expression data with multiple time points
        clone_key : str
            Column containing clone IDs
        patient_key : str, optional
            Column containing patient IDs

        Returns:
        -------
        pd.DataFrame
            Clone turnover metrics
        """
        results = []

        if patient_key is None:
            patients = ["patient_1"]
        else:
            patients = adata.obs[patient_key].unique()

        for patient in patients:
            if patient_key:
                patient_mask = adata.obs[patient_key] == patient
                patient_adata = adata[patient_mask]
            else:
                patient_adata = adata

            time_points = sorted(patient_adata.obs[self.time_key].unique())

            for i in range(len(time_points) - 1):
                t1, t2 = time_points[i], time_points[i + 1]

                mask1 = patient_adata.obs[self.time_key] == t1
                mask2 = patient_adata.obs[self.time_key] == t2

                clones1 = set(patient_adata[mask1].obs[clone_key].unique())
                clones2 = set(patient_adata[mask2].obs[clone_key].unique())

                # Calculate turnover metrics
                shared = len(clones1 & clones2)
                lost = len(clones1 - clones2)
                gained = len(clones2 - clones1)

                jaccard = shared / len(clones1 | clones2) if len(clones1 | clones2) > 0 else 0

                results.append(
                    {
                        "patient": patient,
                        "time_from": t1,
                        "time_to": t2,
                        "shared_clones": shared,
                        "lost_clones": lost,
                        "gained_clones": gained,
                        "jaccard_index": jaccard,
                        "turnover_rate": (lost + gained) / len(clones1) if len(clones1) > 0 else 0,
                    }
                )

        return pd.DataFrame(results)


def track_temporal_dynamics(
    adata: AnnData,
    time_key: str = "time_point",
    clone_key: str = "clone_id",
    patient_key: Optional[str] = None,
) -> pd.DataFrame:
    """
    Track clone dynamics over time.

    Parameters
    ----------
    adata : AnnData
        Expression data with multiple time points
    time_key : str
        Column containing time points
    clone_key : str
        Column containing clone IDs
    patient_key : str, optional
        Column containing patient IDs

    Returns:
    -------
    pd.DataFrame
        Temporal dynamics metrics
    """
    analyzer = TemporalAnalyzer(time_key=time_key)
    return analyzer.track_temporal_dynamics(adata, clone_key, patient_key)


def analyze_treatment_response_trajectory(
    adata: AnnData,
    time_key: str = "time_point",
    treatment_key: str = "treatment",
    response_key: str = "response",
    clone_key: str = "clone_id",
    *,
    patient_key: Optional[str] = None,
    sample_key: Optional[str] = None,
) -> pd.DataFrame:
    """Sample-level descriptive clone summaries; explicit patient/sample IDs required."""
    return TemporalAnalyzer(time_key=time_key).analyze_treatment_response_trajectory(
        adata,
        treatment_key,
        response_key,
        clone_key,
        patient_key=patient_key,
        sample_key=sample_key,
    )


def detect_clonal_sweep(
    adata: AnnData,
    time_key: str = "time_point",
    clone_key: str = "clone_id",
    frequency_threshold: float = 0.5,
    *,
    experimental_unit_col: Optional[str] = None,
    time_order: Optional[list] = None,
) -> pd.DataFrame:
    """Return unit-local clone-frequency trajectories and descriptive sweep flags.

    ``experimental_unit_col`` is required: pooling patients is unsupported.
    Clone IDs are local to each unit. ``time_order`` declares the complete visit
    schedule; when omitted, only numeric times can use the sorted observed union.
    Thus entirely unobserved planned visits require an explicit schedule. Cells
    within each unit/time form the denominator; callers must ensure that pooling
    any specimens in that observation matches their sampling design.

    All unit/clone/time combinations are retained. A clone absent from an
    observed visit has frequency zero; an absent visit has missing frequency and
    counts. Incomplete schedules and single-time observations have no sweep call.
    For complete schedules, the descriptive flag requires initial frequency
    below 0.2 and final frequency above both ``frequency_threshold`` and initial.
    Zero baseline has no finite fold change; no pseudocount is added.

    These are relative sampled-cell frequencies from supplied clone labels,
    not independently verified lineage, absolute expansion or selective fitness.
    The input is never changed. No patient-level statistical test is performed.
    """
    if not isinstance(experimental_unit_col, str) or not experimental_unit_col.strip():
        raise ValueError("experimental_unit_col is required; pooled clonal sweeps are unsupported")
    keys = [experimental_unit_col, time_key, clone_key]
    if len(set(keys)) != 3 or any(not isinstance(key, str) or not key.strip() for key in keys):
        raise ValueError("Unit, time and clone keys must be distinct nonempty column names")
    if (
        isinstance(frequency_threshold, (bool, np.bool_))
        or not isinstance(frequency_threshold, Real)
        or not np.isfinite(frequency_threshold)
        or not 0 <= frequency_threshold <= 1
    ):
        raise ValueError("frequency_threshold must be finite in [0, 1]")
    if not isinstance(adata, AnnData) or not adata.n_obs or not adata.obs.columns.is_unique:
        raise ValueError("A nonempty AnnData with unique observation columns is required")
    if not adata.obs_names.is_unique:
        raise ValueError("Cell identifiers must be unique")
    absent = set(keys) - set(adata.obs)
    if absent:
        raise ValueError(f"Missing clone trajectory columns: {sorted(absent)}")
    units = _sweep_labels(adata.obs[experimental_unit_col], "experimental unit")
    observed_times, numeric_time = _sweep_times(adata.obs[time_key])
    if time_order is None:
        if not numeric_time:
            raise ValueError("String time labels require explicit time_order")
        times = sorted(set(observed_times))
        order_origin = "sorted_observed_numeric_union"
    else:
        if not isinstance(time_order, (list, tuple)) or not time_order:
            raise ValueError("time_order must be a nonempty explicit sequence")
        times, numeric_order = _sweep_times(time_order)
        if numeric_order != numeric_time or len(set(times)) != len(times):
            raise ValueError("time_order must contain unique values of the observed time type")
        if set(observed_times) - set(times):
            raise ValueError("time_order omits observed time labels")
        order_origin = "explicit_schedule"
    frame = pd.DataFrame(
        {"unit": units, "time_point": observed_times, "clone": adata.obs[clone_key].to_numpy()}
    )
    rows = []
    for unit, block in frame.groupby("unit", sort=False):
        block = block.copy()
        block["clone"] = _sweep_labels(block["clone"], f"clone in unit {unit}")
        clones = block["clone"].unique()
        visits = {time: block.loc[block.time_point.eq(time)] for time in times}
        complete = len(times) >= 2 and all(len(visit) for visit in visits.values())
        reason = (
            ""
            if complete
            else ("insufficient_timepoints" if len(times) < 2 else "missing_timepoints")
        )
        for clone in clones:
            frequency = [
                float(visit.clone.eq(clone).mean()) if len(visit) else np.nan
                for visit in visits.values()
            ]
            initial, final = frequency[0], frequency[-1]
            is_sweep = (
                bool(initial < 0.2 and final > frequency_threshold and final > initial)
                if complete
                else pd.NA
            )
            fold_change = final / initial if complete and initial > 0 else np.nan
            for time, value in zip(times, frequency):
                visit = visits[time]
                observed = len(visit) > 0
                rows.append(
                    {
                        "unit": unit,
                        "clone": clone,
                        "time_point": time,
                        "n_cells": len(visit) if observed else pd.NA,
                        "n_clone_cells": int(visit.clone.eq(clone).sum()) if observed else pd.NA,
                        "frequency": value,
                        "time_observed": observed,
                        "initial_freq": initial,
                        "final_freq": final,
                        "fold_change": fold_change,
                        "is_sweep": is_sweep,
                        "comparison_status": "ok" if complete else "non_estimable",
                        "reason": reason,
                    }
                )
    result = pd.DataFrame(rows)
    for column in ["n_cells", "n_clone_cells"]:
        result[column] = result[column].astype("Int64")
    result["is_sweep"] = result["is_sweep"].astype("boolean")
    result.attrs.update(
        schema_version="unit_clone_frequency_trajectory_v1",
        experimental_unit_col=experimental_unit_col,
        time_key=time_key,
        clone_key=clone_key,
        time_order=times,
        time_order_origin=order_origin,
        frequency_threshold=float(frequency_threshold),
        initial_frequency_threshold=0.2,
        denominator="all cells with complete declared clone labels within each unit/time",
        missing_visit_policy="missing_frequency_and_counts_no_zero_imputation",
        clone_namespace="experimental_unit",
        inference_level="descriptive_clone_frequency_change",
        scientific_validation="NOT_EVALUATED",
        clone_provenance_verified=False,
        claim_boundary="Observed relative clone frequencies; not verified lineage, absolute clonal expansion, selection or causal treatment response",
    )
    return result


def _sweep_labels(values, name):
    labels, seen = [], {}
    for value in values:
        if (
            not isinstance(value, (str, Real))
            or isinstance(value, (bool, np.bool_))
            or pd.isna(value)
            or not str(value).strip()
            or (not isinstance(value, str) and not np.isfinite(value))
        ):
            raise ValueError(
                f"{name} identifiers must be complete nonempty strings or finite numbers"
            )
        label = str(value)
        typed = ("text" if isinstance(value, str) else "number", value)
        if label in seen and seen[label] != typed:
            raise ValueError(f"{name} identifiers collide after stringification")
        seen[label] = typed
        labels.append(label)
    return labels


def _sweep_times(values):
    values = list(values)
    numeric = all(
        isinstance(value, Real) and not isinstance(value, (bool, np.bool_)) and np.isfinite(value)
        for value in values
    )
    if numeric:
        return [
            int(value) if isinstance(value, Integral) else float(value) for value in values
        ], True
    if values and all(isinstance(value, str) and value.strip() for value in values):
        return values, False
    raise ValueError("Times must be complete finite numbers or nonempty string labels")
