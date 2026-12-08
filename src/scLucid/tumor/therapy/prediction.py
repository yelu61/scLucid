"""Exploratory therapy-associated expression and cell-level descriptions.

Legacy prediction/stratification names do not establish clinical response,
patient groups, perturbation prediction or independent validation.
"""

import logging
import warnings
from typing import Dict, Optional

import numpy as np
import pandas as pd
from anndata import AnnData
from sklearn.ensemble import RandomForestClassifier
from sklearn.preprocessing import StandardScaler

from ._evidence import evidence_attrs, gene_score, validate_expression

log = logging.getLogger(__name__)

# Therapy response signatures
RESPONSE_SIGNATURES = {
    "chemotherapy_sensitive": [
        "BCL2L11",
        "BAD",
        "BAK1",
        "BAX",
        "CASP8",
        "FAS",
        "TNFRSF10A",
        "CHEK1",
        "CHEK2",
        "TP53",
        "ATM",
        "ATR",
    ],
    "chemotherapy_resistant": [
        "ABCB1",
        "ABCC1",
        "ABCC2",
        "ABCG2",
        "GSTP1",
        "MGMT",
        "BCL2",
        "BCL2L1",
        "MCL1",
        "BIRC5",
        "XIAP",
    ],
    "immunotherapy_responsive": [
        "CD8A",
        "CD8B",
        "GZMA",
        "GZMB",
        "PRF1",
        "IFNG",
        "CXCL9",
        "CXCL10",
        "CXCL11",
        "TBX21",
        "EOMES",
        "PDCD1",
        "CTLA4",
        "LAG3",
        "HAVCR2",
        "TIGIT",
    ],
    "immunotherapy_nonresponsive": [
        "FOXP3",
        "IL10",
        "TGFB1",
        "VEGFA",
        "ARG1",
        "IDO1",
        "PDL1",
        "PDL2",
        "SIGLEC15",
        "VTCN1",
    ],
    "targeted_therapy_sensitive": [
        "EGFR",
        "ERBB2",
        "BRAF",
        "ALK",
        "ROS1",
        "RET",
        "KIT",
        "PDGFRA",
        "MET",
        "NTRK1",
        "NTRK2",
        "NTRK3",
    ],
    "targeted_therapy_resistant": [
        "NRAS",
        "KRAS",
        "PIK3CA",
        "PTEN",
        "MTOR",
        "AKT1",
        "EGFR_T790M",
        "EGFR_C797S",
        "BRAF_V600E",
    ],
}

# Drug response biomarkers
DRUG_BIOMARKERS = {
    "trastuzumab": {
        "predictive": {"ERBB2_amplification": "positive", "PIK3CA_mutation": "negative"},
        "genes": ["ERBB2", "PIK3CA", "PTEN", "HER3"],
    },
    "imatinib": {
        "predictive": {"BCR_ABL_fusion": "positive", "ABL_mutation": "negative"},
        "genes": ["BCR", "ABL1", "SRC", "LYN"],
    },
    "gefitinib": {
        "predictive": {"EGFR_mutation": "positive", "KRAS_mutation": "negative"},
        "genes": ["EGFR", "KRAS", "MET", "HER2"],
    },
    "vemurafenib": {
        "predictive": {"BRAF_V600E": "positive", "NRAS_mutation": "negative"},
        "genes": ["BRAF", "NRAS", "MAPK1", "MAPK3"],
    },
    "pembrolizumab": {
        "predictive": {"PDL1_expression": "high", "TMB": "high", "MSI": "positive"},
        "genes": ["CD274", "PDCD1", "CTLA4", "IFNG"],
    },
    "nivolumab": {
        "predictive": {"PDL1_expression": "high", "TMB": "high"},
        "genes": ["CD274", "PDCD1", "LAG3", "IDO1"],
    },
    "olaparib": {
        "predictive": {
            "BRCA1_mutation": "positive",
            "BRCA2_mutation": "positive",
            "HRD": "positive",
        },
        "genes": ["BRCA1", "BRCA2", "RAD51", "PARP1"],
    },
}


class ResponsePredictor:
    """
    Score expression signatures; ML fit outputs are training diagnostics only.

    Parameters
    ----------
    method : str
        Prediction method ("signature", "ml", "hybrid")
    signatures : dict
        Response signatures

    Attributes:
    ----------
    predictions_ : pd.DataFrame
        Response predictions per cell
    """

    def __init__(
        self,
        method: str = "signature",
        signatures: Optional[Dict] = None,
    ):
        if method not in {"signature", "ml", "hybrid"}:
            raise ValueError(f"Unknown therapy scoring method: {method!r}")
        self.method = method
        self.signatures = RESPONSE_SIGNATURES if signatures is None else signatures
        self.predictions_: Optional[pd.DataFrame] = None
        self.model_: Optional[object] = None

    def fit(
        self, adata: AnnData, response_labels: Optional[pd.Series] = None
    ) -> "ResponsePredictor":
        """
        Fit response predictor.

        Parameters
        ----------
        adata : AnnData
            Expression data
        response_labels : pd.Series, optional
            Known response labels for ML training

        Returns:
        -------
        ResponsePredictor
            Fitted predictor
        """
        if self.method == "signature":
            self._fit_signature(adata)
        elif self.method == "ml":
            if response_labels is None:
                raise ValueError("ML method requires response_labels")
            self._fit_ml(adata, response_labels)
        elif self.method == "hybrid":
            self._fit_hybrid(adata, response_labels)

        return self

    def _fit_signature(self, adata: AnnData):
        """Fit using signature-based approach."""
        validate_expression(adata)
        scores, coverage = {}, {}

        for signature_name, genes in self.signatures.items():
            scores[signature_name], coverage[signature_name] = gene_score(adata, genes)

        self.predictions_ = pd.DataFrame(scores, index=adata.obs_names)
        self.predictions_.attrs.update(
            evidence_attrs(
                "Expression signature means; not calibrated therapy response predictions"
            )
        )
        self.predictions_.attrs["signature_coverage"] = coverage

    def _fit_ml(self, adata: AnnData, response_labels: pd.Series):
        """Fit using machine learning."""
        # Prepare features
        X = adata.X
        if hasattr(X, "toarray"):
            X = X.toarray()

        y = response_labels.loc[adata.obs_names]

        # Scale features
        scaler = StandardScaler()
        X_scaled = scaler.fit_transform(X)

        # Train model
        model = RandomForestClassifier(n_estimators=100, random_state=42)
        model.fit(X_scaled, y)

        self.model_ = model
        self.scaler_ = scaler

        # Get predictions
        probs = model.predict_proba(X_scaled)
        self.predictions_ = pd.DataFrame(
            probs, columns=[f"prob_{c}" for c in model.classes_], index=adata.obs_names
        )
        self.predictions_.attrs.update(
            evaluation_role="training_diagnostics",
            scientific_validation="NOT_EVALUATED",
            claim_boundary="In-sample classifier outputs; not held-out therapy response evidence",
        )

    def _fit_hybrid(self, adata: AnnData, response_labels: Optional[pd.Series] = None):
        """No combined signature/model estimator has been implemented."""
        raise NotImplementedError(
            "Hybrid therapy prediction is not implemented; independent signature and training outputs must not be overwritten or represented as a combined model"
        )

    def predict_therapy_response(
        self,
        adata: AnnData,
        therapy_type: str = "chemotherapy",
    ) -> pd.DataFrame:
        """Return exploratory scores, never calibrated probabilities or response labels.

        Recompute on the supplied object; cached scores may describe other cells.
        ML/hybrid prediction needs a validated held-out prediction path.
        """
        if self.method != "signature":
            raise NotImplementedError(
                "ML/hybrid therapy prediction requires a validated held-out prediction "
                "path; training-set predictions are not therapy response evidence."
            )
        signature_pairs = {
            "chemotherapy": ("chemotherapy_sensitive", "chemotherapy_resistant"),
            "immunotherapy": ("immunotherapy_responsive", "immunotherapy_nonresponsive"),
            "targeted": ("targeted_therapy_sensitive", "targeted_therapy_resistant"),
        }
        if therapy_type not in signature_pairs:
            raise ValueError(f"Unknown therapy_type: {therapy_type!r}")
        validate_expression(adata)
        positive, negative = signature_pairs[therapy_type]
        coverage = {
            name: len(set(self.signatures.get(name, [])) & set(adata.var_names))
            for name in (positive, negative)
        }
        if not all(coverage.values()):
            raise ValueError(
                "Both therapy signatures need overlapping genes; missing evidence is not zero"
            )
        self._fit_signature(adata)
        predictions = pd.DataFrame(index=adata.obs_names)
        predictions["response_score"] = self.predictions_[positive] - self.predictions_[negative]
        predictions.attrs.update(
            {
                "evidence_level": "exploratory",
                "claim_boundary": "Expression signature difference; not a calibrated probability or clinical response prediction",
                "therapy_type": therapy_type,
                "signature_gene_counts": coverage,
            }
        )
        return predictions

    def stratify_patients(
        self,
        adata: AnnData,
        n_strata: int = 3,
        by: str = "resistance",
    ) -> pd.Series:
        """
        Return cell-level quantile bins from freshly computed signature means.

        No patient aggregation or response prediction is performed. Every
        selected signature must be measured; missing evidence or unresolved
        quantile ties gives NA rather than a substitute score or arbitrary bin.

        Parameters
        ----------
        adata : AnnData
            Expression data
        n_strata : int
            Number of strata (2 or 3)
        by : str
            Stratification basis ("resistance", "sensitivity")

        Returns:
        -------
        pd.Series
            Stratum assignments
        """
        if self.method != "signature":
            raise NotImplementedError(
                "Cell descriptive stratification only supports signature expression, not fitted response predictions"
            )
        if (
            not isinstance(n_strata, (int, np.integer))
            or isinstance(n_strata, (bool, np.bool_))
            or n_strata < 2
        ):
            raise ValueError("n_strata must be an integer >= 2")
        if by not in {"resistance", "sensitivity"}:
            raise ValueError("by must explicitly be resistance or sensitivity")
        self._fit_signature(adata)

        # Calculate composite score
        if by == "resistance":
            score_cols = [
                c for c in self.predictions_.columns if c.endswith(("_resistant", "_nonresponsive"))
            ]
        else:
            score_cols = [
                c for c in self.predictions_.columns if c.endswith(("_sensitive", "_responsive"))
            ]

        composite = (
            self.predictions_[score_cols].mean(axis=1, skipna=False)
            if score_cols
            else pd.Series(np.nan, index=adata.obs_names)
        )

        # Stratify
        if n_strata == 2:
            labels = ["low", "high"]
        elif n_strata == 3:
            labels = ["low", "intermediate", "high"]
        else:
            labels = [f"stratum_{i}" for i in range(n_strata)]

        strata = pd.Series(
            pd.Categorical([None] * adata.n_obs, categories=labels, ordered=True),
            index=adata.obs_names,
            name="cell_expression_stratum",
        )
        finite = composite.notna()
        status = "missing_genes" if score_cols else "missing_signature_definition"
        if finite.any():
            if composite[finite].nunique() < n_strata:
                status = "insufficient_unique_scores"
            else:
                try:
                    strata.loc[finite] = pd.qcut(
                        composite[finite], q=n_strata, labels=labels
                    ).astype(object)
                    status = "measured"
                except ValueError:
                    status = "insufficient_unique_scores"
        strata.attrs.update(
            evidence_attrs(
                "Cell-level expression quantile bins, not patient strata or therapy response groups"
            )
        )
        strata.attrs.update(
            source_status=status,
            by=by,
            n_strata=int(n_strata),
            signature_columns=score_cols,
            signature_coverage=self.predictions_.attrs["signature_coverage"],
            n_cells=int(adata.n_obs),
            n_assigned=int(strata.notna().sum()),
        )
        return strata


def score_therapy_signatures(
    adata: AnnData,
    therapy_type: str = "chemotherapy",
    key_added: str = "therapy_response",
    *,
    layer: Optional[str] = None,
) -> pd.DataFrame:
    """Score exploratory therapy-associated expression on nonnegative normalized data.

    Provide a normalized/log1p layer, never scaled or batch-corrected expression.
    No binary response, calibrated probability, or patient prediction is produced.
    """
    source = adata
    if layer is not None:
        if layer not in adata.layers:
            raise KeyError(f"Layer {layer!r} is missing")
        source = AnnData(X=adata.layers[layer], obs=adata.obs.copy(), var=adata.var.copy())
    predictions = ResponsePredictor().predict_therapy_response(source, therapy_type)
    adata.obs[f"{key_added}_response_score"] = predictions["response_score"]
    # A rerun must not retain the former unsupported binary response call.
    legacy = f"{key_added}_predicted_response"
    if legacy in adata.obs:
        del adata.obs[legacy]
    metadata = dict(predictions.attrs)
    metadata["expression_source"] = f"layers/{layer}" if layer is not None else "X"
    adata.uns.setdefault("sclucid", {}).setdefault("tumor", {}).setdefault(
        "therapy_signature_scores", {}
    )[key_added] = metadata
    log.info("Scored exploratory %s signatures for %s cells", therapy_type, len(predictions))
    return predictions


def predict_therapy_response(
    adata: AnnData,
    therapy_type: str = "chemotherapy",
    method: str = "signature",
    key_added: str = "therapy_response",
) -> pd.DataFrame:
    """Deprecated scoring alias; no binary response predictions are returned."""
    warnings.warn(
        "predict_therapy_response returns exploratory signature scores only; "
        "use score_therapy_signatures. No clinical response labels are produced.",
        FutureWarning,
        stacklevel=2,
    )
    if method != "signature":
        raise NotImplementedError("Only exploratory signature scoring is available")
    return score_therapy_signatures(adata, therapy_type, key_added)


def stratify_patients(
    adata: AnnData,
    n_strata: int = 3,
    by: str = "resistance",
    key_added: str = "stratum",
) -> pd.Series:
    """
    Legacy alias that stores descriptive cell-expression quantile bins.

    This does not aggregate independent patients or predict response. Missing
    evidence/ties remain categorical NA and the returned attributes retain the
    cell-level interpretation and coverage.

    Parameters
    ----------
    adata : AnnData
        Expression data
    n_strata : int
        Number of strata
    by : str
        Stratification basis
    key_added : str
        Key for storing results

    Returns:
    -------
    pd.Series
        Stratum assignments
    """
    predictor = ResponsePredictor()
    strata = predictor.stratify_patients(adata, n_strata=n_strata, by=by)

    adata.obs[key_added] = strata

    return strata


def evaluate_biomarker(
    adata: AnnData,
    drug: str,
    expression_threshold: float = 0.5,
) -> pd.DataFrame:
    """
    Evaluate biomarker expression for a specific drug.

    Parameters
    ----------
    adata : AnnData
        Expression data
    drug : str
        Drug name
    expression_threshold : float
        Threshold for positive expression

    Returns:
    -------
    pd.DataFrame
        Biomarker evaluation results
    """
    validate_expression(adata)
    if (
        not isinstance(expression_threshold, (int, float, np.integer, np.floating))
        or isinstance(expression_threshold, (bool, np.bool_))
        or not np.isfinite(expression_threshold)
        or expression_threshold < 0
    ):
        raise ValueError("expression_threshold must be finite and nonnegative")
    if drug not in DRUG_BIOMARKERS:
        log.warning(f"No biomarkers defined for {drug}")
        result = pd.DataFrame(
            {"biomarker_score": np.full(adata.n_obs, np.nan)}, index=adata.obs_names
        )
        result.attrs.update(
            evidence_attrs(
                "Expression evidence only; no mutation, amplification, TMB, MSI or clinical biomarker status was measured"
            )
        )
        result.attrs.update(
            coverage={
                "requested_genes": [],
                "measured_genes": [],
                "missing_genes": [],
                "n_requested": 0,
                "n_measured": 0,
            },
            source_status="unknown_drug",
        )
        return result

    biomarkers = DRUG_BIOMARKERS[drug]
    genes = biomarkers["genes"]

    results = pd.DataFrame(index=adata.obs_names)

    for gene in genes:
        expr, coverage = gene_score(adata, [gene])
        results[f"{gene}_expression"] = expr
        results[f"{gene}_positive"] = (
            pd.array(expr > expression_threshold, dtype="boolean")
            if coverage["n_measured"]
            else pd.array([pd.NA] * adata.n_obs, dtype="boolean")
        )

    # Calculate composite biomarker score
    results["biomarker_score"], coverage = gene_score(adata, genes)
    results.attrs.update(
        evidence_attrs(
            "Expression evidence only; no mutation, amplification, TMB, MSI or clinical biomarker status was measured"
        )
    )
    results.attrs.update(
        coverage=coverage, source_status="measured" if coverage["n_measured"] else "missing_genes"
    )
    return results
