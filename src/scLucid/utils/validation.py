"""
Validation utilities for scLucid.

This module provides comprehensive validation functions for:
- AnnData object structure and contents
- Configuration objects
- Analysis results
- Layer consistency
"""

import hashlib
import json
import logging
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from anndata import AnnData, read_h5ad

from .contracts import ContractError, StageName, validate_stage_contract
from .helpers import _matrix_fingerprint, assess_matrix_semantics

log = logging.getLogger(__name__)


class ValidationError(Exception):
    """Exception raised for validation errors."""

    def __init__(self, message: str, field: Optional[str] = None):
        super().__init__(message)
        self.field = field


def validate_adata(
    adata: AnnData,
    required_layers: Optional[List[str]] = None,
    required_obs: Optional[List[str]] = None,
    required_var: Optional[List[str]] = None,
    required_obsm: Optional[List[str]] = None,
    required_uns: Optional[List[str]] = None,
    check_counts: bool = False,
    check_normalized: bool = False,
    raise_on_error: bool = True,
) -> Dict[str, Any]:
    """
    Validate AnnData object structure and contents.

    Args:
        adata: AnnData object to validate
        required_layers: List of required layer names
        required_obs: List of required obs column names
        required_var: List of required var column names
        required_obsm: List of required obsm key names
        required_uns: List of required uns key names
        check_counts: Whether to verify raw counts exist
        check_normalized: Whether to verify normalized data exists
        raise_on_error: If True, raise ValidationError on failure. If False, return dict with results.

    Returns:
        Dictionary with validation results:
        {
            "valid": bool,
            "errors": List[str],
            "warnings": List[str],
            "layer_info": Dict,
            "shape": Tuple[int, int]
        }

    Examples:
        >>> # Validate QC input
        >>> validate_adata(adata, required_layers=["counts"])

        >>> # Validate preprocessing input
        >>> validate_adata(
        ...     adata,
        ...     required_layers=["counts"],
        ...     check_counts=True
        ... )

        >>> # Validate analysis input
        >>> validate_adata(
        ...     adata,
        ...     required_obsm=["X_pca"],
        ...     required_obs=["leiden"]
        ... )
    """
    errors = []
    warnings = []
    layer_info = {}

    # Check basic structure
    if adata is None:
        errors.append("AnnData object is None")
        return _make_result(False, errors, warnings, layer_info, (0, 0))

    # Check dimensions
    if adata.n_obs == 0:
        errors.append("AnnData has 0 cells (n_obs=0)")
    if adata.n_vars == 0:
        errors.append("AnnData has 0 genes (n_vars=0)")

    # Check required layers
    if required_layers:
        for layer in required_layers:
            if layer not in adata.layers:
                errors.append(f"Required layer '{layer}' not found")
            else:
                layer_data = adata.layers[layer]
                layer_info[layer] = {
                    "shape": layer_data.shape,
                    "dtype": str(layer_data.dtype),
                    "sparse": hasattr(layer_data, "nnz"),
                }

    # Check required obs columns
    if required_obs:
        for col in required_obs:
            if col not in adata.obs.columns:
                errors.append(f"Required obs column '{col}' not found")

    # Check required var columns
    if required_var:
        for col in required_var:
            if col not in adata.var.columns:
                errors.append(f"Required var column '{col}' not found")

    # Check required obsm keys
    if required_obsm:
        for key in required_obsm:
            if key not in adata.obsm:
                errors.append(f"Required obsm key '{key}' not found")
            else:
                obsm_data = adata.obsm[key]
                if obsm_data.shape[0] != adata.n_obs:
                    errors.append(
                        f"obsm['{key}'] has wrong shape: {obsm_data.shape[0]} rows, "
                        f"expected {adata.n_obs}"
                    )

    # Check required uns keys
    if required_uns:
        for key in required_uns:
            if key not in adata.uns:
                errors.append(f"Required uns key '{key}' not found")

    # Check counts layer
    if check_counts:
        if "counts" not in adata.layers:
            x_result = assess_matrix_semantics(adata.X, semantics="raw_counts")
            if not x_result["is_count_like"]:
                errors.append("No counts data found. Expected 'counts' layer or integer X matrix")
        else:
            counts_result = assess_matrix_semantics(
                adata.layers["counts"], semantics="raw_counts"
            )
            if not counts_result["is_count_like"]:
                warnings.append(
                    "'counts' layer may not contain raw counts (contains non-integer values)"
                )

    # Check normalized layer
    if check_normalized:
        # AnnData always exposes a `.raw` attribute (it may be None), so a
        # plain hasattr check is not informative. Detect either a populated
        # raw slot or a normalized layer.
        has_normalized_layer = "normalized" in adata.layers
        has_raw = getattr(adata, "raw", None) is not None
        if not has_normalized_layer and not has_raw:
            warnings.append(
                "No normalized data found. Expected 'normalized' layer or .raw attribute"
            )

    # Additional sanity checks
    if adata.obs_names.duplicated().any():
        n_dup = adata.obs_names.duplicated().sum()
        errors.append(f"Found {n_dup} duplicate cell names in obs_names")

    if adata.var_names.duplicated().any():
        n_dup = adata.var_names.duplicated().sum()
        errors.append(f"Found {n_dup} duplicate gene names in var_names")

    result = _make_result(
        valid=len(errors) == 0,
        errors=errors,
        warnings=warnings,
        layer_info=layer_info,
        shape=(adata.n_obs, adata.n_vars),
    )

    if raise_on_error and errors:
        raise ValidationError(f"Validation failed: {'; '.join(errors)}")

    return result


def validate_config(
    config: Any,
    required_fields: Optional[List[str]] = None,
    field_types: Optional[Dict[str, type]] = None,
    raise_on_error: bool = True,
) -> Dict[str, Any]:
    """
    Validate configuration object.

    Args:
        config: Configuration object to validate
        required_fields: List of required field names
        field_types: Dict mapping field names to expected types
        raise_on_error: If True, raise ValidationError on failure

    Returns:
        Dictionary with validation results

    Examples:
        >>> validate_config(
        ...     config,
        ...     required_fields=["method", "n_top_genes"],
        ...     field_types={"n_top_genes": int}
        ... )
    """
    errors = []

    if config is None:
        errors.append("Config is None")
        result = {"valid": False, "errors": errors, "warnings": []}
        if raise_on_error:
            raise ValidationError("Config is None")
        return result

    # Check required fields
    if required_fields:
        for field in required_fields:
            if not hasattr(config, field):
                errors.append(f"Required field '{field}' not found in config")
            elif getattr(config, field) is None:
                errors.append(f"Required field '{field}' is None")

    # Check field types
    if field_types:
        for field, expected_type in field_types.items():
            if hasattr(config, field):
                value = getattr(config, field)
                if value is not None and not isinstance(value, expected_type):
                    errors.append(
                        f"Field '{field}' has wrong type: {type(value).__name__}, "
                        f"expected {expected_type.__name__}"
                    )

    result = {"valid": len(errors) == 0, "errors": errors, "warnings": []}

    if raise_on_error and errors:
        raise ValidationError(f"Config validation failed: {'; '.join(errors)}")

    return result


def validate_analysis_results(
    adata: AnnData,
    analysis_type: str,
    raise_on_error: bool = True,
) -> Dict[str, Any]:
    """
    Validate that required analysis results exist in AnnData.

    Args:
        adata: AnnData object
        analysis_type: Type of analysis ("qc", "preprocess", "clustering", "annotation")
        raise_on_error: If True, raise ValidationError on failure

    Returns:
        Dictionary with validation results

    Examples:
        >>> # Validate QC was run
        >>> validate_analysis_results(adata, "qc")

        >>> # Validate preprocessing was run
        >>> validate_analysis_results(adata, "preprocess")

        >>> # Validate clustering was run
        >>> validate_analysis_results(adata, "clustering")
    """
    errors = []
    warnings = []

    if "sclucid" not in adata.uns:
        errors.append("No sclucid results found. Run analysis first.")
        result = {"valid": False, "errors": errors, "warnings": warnings}
        if raise_on_error:
            raise ValidationError("No sclucid results found")
        return result

    sclucid_data = adata.uns["sclucid"]

    if analysis_type == "qc":
        if "qc" not in sclucid_data:
            errors.append("QC results not found")
        else:
            required_qc_cols = ["n_genes_by_counts", "total_counts", "pct_counts_mt"]
            missing_cols = [c for c in required_qc_cols if c not in adata.obs.columns]
            if missing_cols:
                errors.append(f"Missing QC metric columns: {missing_cols}")

    elif analysis_type == "preprocess":
        if "preprocess" not in sclucid_data:
            errors.append("Preprocessing results not found")
        else:
            if "normalized" not in adata.layers:
                errors.append("'normalized' layer not found")
            if "X_pca" not in adata.obsm:
                errors.append("PCA results (obsm['X_pca']) not found")

    elif analysis_type == "clustering":
        if "leiden" not in adata.obs.columns and "louvain" not in adata.obs.columns:
            errors.append("Clustering results not found (no 'leiden' or 'louvain' in obs)")

    elif analysis_type == "annotation":
        if "cell_type" not in adata.obs.columns:
            errors.append("Cell type annotations not found (no 'cell_type' in obs)")

    elif analysis_type == "markers":
        if "rank_genes_groups" not in adata.uns:
            errors.append("Marker gene results not found (uns['rank_genes_groups'])")

    else:
        warnings.append(f"Unknown analysis type: {analysis_type}")

    result = {"valid": len(errors) == 0, "errors": errors, "warnings": warnings}

    if raise_on_error and errors:
        raise ValidationError(f"Analysis validation failed: {'; '.join(errors)}")

    return result


def check_layer_consistency(adata: AnnData, layers: Optional[List[str]] = None) -> Dict[str, Any]:
    """
    Check consistency between different layers.

    Args:
        adata: AnnData object
        layers: List of layers to check. If None, checks all layers.

    Returns:
        Dictionary with consistency check results

    Examples:
        >>> check_layer_consistency(adata, ["counts", "normalized", "scaled"])
    """
    if layers is None:
        layers = list(adata.layers.keys())

    errors = []
    warnings = []
    shapes = {}

    base_shape = (adata.n_obs, adata.n_vars)

    for layer in layers:
        if layer not in adata.layers:
            errors.append(f"Layer '{layer}' not found")
            continue

        layer_data = adata.layers[layer]
        layer_shape = layer_data.shape
        shapes[layer] = layer_shape

        if layer_shape != base_shape:
            errors.append(
                f"Layer '{layer}' has inconsistent shape: {layer_shape}, expected {base_shape}"
            )

    # Check for all-NaN or all-zero layers
    for layer in layers:
        if layer not in adata.layers:
            continue
        layer_data = adata.layers[layer]

        if hasattr(layer_data, "nnz"):  # sparse
            if layer_data.nnz == 0:
                warnings.append(f"Layer '{layer}' is all zeros (sparse)")
        else:  # dense
            if np.all(layer_data == 0):
                warnings.append(f"Layer '{layer}' is all zeros")
            elif np.all(np.isnan(layer_data)):
                errors.append(f"Layer '{layer}' is all NaN")

    return {
        "consistent": len(errors) == 0,
        "errors": errors,
        "warnings": warnings,
        "shapes": shapes,
        "expected_shape": base_shape,
    }


# ============================================================================
# Internal helper functions
# ============================================================================


def _make_result(
    valid: bool, errors: List[str], warnings: List[str], layer_info: Dict, shape: tuple
) -> Dict[str, Any]:
    """Create standardized validation result dict."""
    return {
        "valid": valid,
        "errors": errors,
        "warnings": warnings,
        "layer_info": layer_info,
        "shape": shape,
    }


# ============================================================================
# Convenience validation functions
# ============================================================================


def assert_qc_ready(adata: AnnData) -> None:
    """Assert that adata is ready for QC (has raw counts)."""
    validate_adata(adata, check_counts=True, raise_on_error=True)
    try:
        validate_stage_contract(adata, "qc", when="input", raise_on_error=True)
    except ContractError as exc:
        raise ValidationError(str(exc)) from exc


def assert_preprocessing_ready(adata: AnnData) -> None:
    """Assert that adata has completed QC and is ready for preprocessing."""
    try:
        validate_stage_contract(adata, "preprocess", when="input", raise_on_error=True)
    except ContractError as exc:
        raise ValidationError(str(exc)) from exc


def assert_analysis_ready(adata: AnnData) -> None:
    """Assert that adata is ready for analysis (clustering, annotation)."""
    try:
        validate_stage_contract(adata, "analysis", when="input", raise_on_error=True)
    except ContractError as exc:
        raise ValidationError(str(exc)) from exc


def validate_workflow_contract(
    adata: AnnData,
    stage: StageName,
    *,
    when: str,
    raise_on_error: bool = True,
) -> Dict[str, Any]:
    """Validate one workflow stage against the canonical scLucid contract."""
    result = validate_stage_contract(
        adata,
        stage,
        when=when,  # type: ignore[arg-type]
        raise_on_error=False,
    )
    if raise_on_error and not result.valid:
        raise ValidationError(str(ContractError(result)))
    return result.to_dict()


__all__ = [
    "ValidationError",
    "validate_adata",
    "validate_config",
    "validate_analysis_results",
    "check_layer_consistency",
    "assert_qc_ready",
    "assert_preprocessing_ready",
    "assert_analysis_ready",
    "validate_workflow_contract",
    "validate_preprocessed_handoff",
    "record_preprocessed_handoff",
    "require_notebook_handoff",
]


def validate_preprocessed_handoff(
    adata: AnnData,
    *,
    required_layers: Tuple[str, ...] = ("counts", "normalized_full"),
    embedding_key: Optional[str] = "X_umap",
    analysis_rep: Optional[str] = None,
    raise_on_error: bool = True,
    expected_config: Optional[Dict[str, Any]] = None,
    require_review: bool = False,
) -> Dict[str, Any]:
    """Structural checks before handing a preprocessed object to downstream steps.

    Verifies the representation contract rather than biological correctness:

    - ``required_layers`` are present;
    - ``embedding_key`` exists in ``obsm``, has shape ``(n_obs, 2)``, and is finite;
    - when ``analysis_rep`` is given, the neighbors graph was built on that
      representation and the graph matrices exist with consistent shapes.
    - ``require_review=True`` additionally checks the saved counts, declared
      metadata, expression, graph and parameter binding from the graph stage.

    Returns a report dict; raises ``ValidationError`` on failure when
    ``raise_on_error`` is true.
    """
    errors: List[str] = []

    missing_layers = [layer for layer in required_layers if layer not in adata.layers]
    if missing_layers:
        errors.append(f"Missing layers: {missing_layers}")

    if embedding_key is not None:
        embedding = adata.obsm.get(embedding_key)
        if embedding is None:
            errors.append(f"{embedding_key} is missing from .obsm; run the final graph/UMAP step.")
        else:
            if embedding.shape != (adata.n_obs, 2):
                errors.append(
                    f"{embedding_key} shape {embedding.shape} != ({adata.n_obs}, 2)."
                )
            elif not np.isfinite(np.asarray(embedding)).all():
                errors.append(f"{embedding_key} contains non-finite values.")

    graph_info: Dict[str, Any] = {}
    if analysis_rep is not None:
        graph_info = dict(adata.uns.get("neighbors", {}))
        graph_params = graph_info.get("params", {})
        if graph_params.get("use_rep") != analysis_rep:
            errors.append(
                f"Graph use_rep={graph_params.get('use_rep')} differs from "
                f"analysis_rep={analysis_rep}; rerun the final graph step."
            )
        for key in ("connectivities_key", "distances_key"):
            graph_key = graph_info.get(key, key[: -len("_key")])
            matrix = adata.obsp.get(graph_key)
            if matrix is None or matrix.shape != (adata.n_obs, adata.n_obs):
                errors.append(f"Missing or inconsistent graph matrix: {graph_key}")

    if require_review:
        recorded = adata.uns.get("preprocess_review", {})
        if not recorded or recorded.get("schema_version") != 1:
            errors.append("Missing preprocessing binding; rerun preprocessing from cleaned counts.")
        else:
            if expected_config is not None and dict(recorded.get("config", {})) != expected_config:
                errors.append(
                    "Preprocessing parameters changed; rerun from the cleaned-counts load cell."
                )
            if not errors:
                try:
                    actual = _preprocessed_signature(adata, dict(recorded["config"]))
                    if actual != recorded.get("signature"):
                        errors.append(
                            "Preprocessing counts, metadata or representation changed; review is stale."
                        )
                except (KeyError, TypeError, ValueError) as exc:
                    errors.append(f"Preprocessing binding cannot be verified: {exc}")
                run_id = adata.uns.get("notebook_project", {}).get("preprocess_run_id")
                if run_id != recorded.get("signature"):
                    errors.append(
                        "Preprocessing identity differs from its reviewed representation."
                    )

    report = {
        "valid": not errors,
        "errors": errors,
        "required_layers": list(required_layers),
        "embedding_key": embedding_key,
        "analysis_rep": analysis_rep,
        "graph_params": graph_info.get("params", {}) if analysis_rep is not None else {},
        "shape": tuple(adata.shape),
    }
    if errors and raise_on_error:
        raise ValidationError("Preprocessed handoff validation failed: " + "; ".join(errors))
    return report


def _preprocessed_signature(adata: AnnData, config: Dict[str, Any]) -> str:
    """Bind one completed notebook stage, including its graph and expression spaces."""
    from .manual_review import require_qc_review

    qc_review = require_qc_review(adata)
    rep = config["analysis_rep"]
    neighbors = adata.uns["neighbors"]
    graph_keys = [neighbors.get(k, k[:-4]) for k in ("connectivities_key", "distances_key")]
    payload = {
        "config": config,
        "qc_review_hash": qc_review["review_hash"],
        "normalized_full": _matrix_fingerprint(adata.layers["normalized_full"]),
        "discovery_features": list(adata.var_names[adata.var["discovery_feature"].to_numpy(bool)]),
        "representations": {
            key: _matrix_fingerprint(adata.obsm[key]) for key in sorted({"X_pca", rep, "X_umap"})
        },
        "graphs": {key: _matrix_fingerprint(adata.obsp[key]) for key in graph_keys},
        "neighbors_params": dict(neighbors.get("params", {})),
    }

    def json_value(value):
        if isinstance(value, np.generic):
            return value.item()
        if isinstance(value, np.ndarray):
            return value.tolist()
        return str(value)

    serialized = json.dumps(payload, sort_keys=True, default=json_value).encode()
    return hashlib.sha256(serialized).hexdigest()


def record_preprocessed_handoff(adata: AnnData, *, config: Dict[str, Any]) -> Dict[str, Any]:
    """Record the completed graph stage; this is provenance, not biological approval.

    Call immediately after building the final graph. Save/read boundaries use
    ``validate_preprocessed_handoff(require_review=True)`` to detect later changes.
    Re-saving an unchanged result preserves its identity and downstream work.
    """
    validate_preprocessed_handoff(adata, analysis_rep=config["analysis_rep"])
    record = {
        "schema_version": 1,
        "config": dict(config),
        "signature": _preprocessed_signature(adata, config),
    }
    adata.uns["preprocess_review"] = record
    adata.uns.setdefault("notebook_project", {})["preprocess_run_id"] = record["signature"]
    return record


def _annotation_evidence_stage_state(adata: AnnData, stage: str, config: Dict[str, Any]) -> dict:
    """Fingerprint Step2 inputs and its actual source evidence at review boundaries."""
    import pandas as pd

    def frame_digest(frame):
        values = pd.util.hash_pandas_object(frame.astype(str), index=True).to_numpy().tobytes()
        return hashlib.sha256(str(list(frame.columns)).encode() + values).hexdigest()

    def canonical(value):
        if isinstance(value, pd.DataFrame):
            return {"dataframe": frame_digest(value)}
        if isinstance(value, dict):
            return {str(k): canonical(v) for k, v in value.items()}
        if isinstance(value, (list, tuple, np.ndarray)):
            return [canonical(v) for v in value]
        if isinstance(value, np.generic):
            return value.item()
        return value

    def digest(value):
        return hashlib.sha256(json.dumps(canonical(value), sort_keys=True, default=str).encode()).hexdigest()

    columns = [config["sample_key"], config["cluster_key"]]
    if stage == "marker" and config["enabled"] and config["reference_enabled"]:
        columns += ["celltypist_predicted_labels", "celltypist_conf_score"]
    inputs = dict(config=config, cells=frame_digest(adata.obs[columns]),
                  features=list(adata.var_names),
                  species=adata.uns.get("notebook_project", {}).get("species"),
                  expression=_matrix_fingerprint(adata.layers[config["layer"]]))
    namespace = adata.uns.get("sclucid", {}).get("analysis", {}).get("annotation", {})
    if stage == "celltypist":
        outputs = {
            "predictions": adata.obs[[c for c in adata.obs if c.startswith("celltypist_")]],
            "params": {k: namespace[k] for k in ("celltypist_results", "out_of_reference_warning")
                       if k in namespace},
        }
    else:
        outputs = {k: v for k, v in namespace.items()
                   if k.startswith(("hierarchical_marker", "marker_annotation_evidence", "annotation_review_table"))}
    return dict(config_json=json.dumps(config, sort_keys=True),
                input_signature=digest(inputs), output_signature=digest(outputs))


def _require_annotation_evidence_binding(adata: AnnData) -> None:
    """Check new Step2 evidence records while accepting legacy reviewed checkpoints."""
    review = adata.uns.get("annotation_review", {})
    if "evidence_signature" not in review:
        return
    records = adata.uns.get("annotation_evidence_run", {})
    signature = hashlib.sha256(
        json.dumps(records, sort_keys=True, default=str).encode()
    ).hexdigest()
    if set(records) != {"celltypist", "marker"} or signature != review["evidence_signature"]:
        raise ValueError("Annotation evidence changed after review; return to Step2.")
    for stage, record in records.items():
        try:
            actual = _annotation_evidence_stage_state(adata, stage, json.loads(record["config_json"]))
        except (KeyError, TypeError, ValueError) as exc:
            raise ValueError(f"Annotation {stage} evidence cannot be verified; return to Step2.") from exc
        if record != actual:
            raise ValueError(f"Annotation {stage} evidence changed after review; return to Step2.")


def require_notebook_handoff(
    adata: AnnData, *, data_dir, manifest_sha256: str, require_annotation: bool = False,
    require_current_annotation: bool = False,
) -> None:
    """Validate the current saved Step1→Step2→downstream notebook handoff.

    Checks the latest successful pre-filter input and QC decision, not just the
    file names. Old files remain recoverable, but cannot silently become current.
    Whole-matrix fingerprints are limited to stage load/save boundaries.
    Downstream exports can additionally require the current saved Step2 annotation;
    Step2 itself leaves this off because it is creating that checkpoint.
    """
    from .manual_review import require_qc_review

    data_dir = Path(data_dir)
    if require_current_annotation and not require_annotation:
        raise ValueError("Current annotation checking requires require_annotation=True.")
    if adata.uns.get("notebook_project", {}).get("manifest_sha256") != manifest_sha256:
        raise ValueError("Manifest changed; checkpoint is stale. Rebuild the upstream checkpoint.")
    qc_input = read_h5ad(data_dir / "Step1-qc_input.h5ad")
    cleaned = read_h5ad(data_dir / "Step1-sce_cleaned.h5ad")
    require_qc_review(adata, current_input=qc_input, current_cleaned=cleaned)
    del qc_input, cleaned
    upstream = read_h5ad(data_dir / "Step1-sce_preprocessed.h5ad") if require_annotation else adata
    rep = upstream.uns.get("notebook_project", {}).get("analysis_rep")
    validate_preprocessed_handoff(upstream, analysis_rep=rep, require_review=True)
    actual_id = adata.uns["notebook_project"].get("preprocess_run_id")
    upstream_id = upstream.uns["notebook_project"].get("preprocess_run_id")
    if actual_id != upstream_id:
        raise ValueError(
            "Step1 was rerun; Step2 is stale. Rebuild/review Step2 before downstream analysis."
        )
    if require_annotation:
        validate_preprocessed_handoff(adata, analysis_rep=rep, require_review=True)
        review = adata.uns.get("annotation_review", {})
        columns = list(review.get("signature_columns", []))
        if not columns or not set(columns).issubset(adata.obs):
            raise ValueError("Annotation review missing or stale; return to Step2.")
        import pandas as pd

        assignments = adata.obs[columns].astype(str).sort_index()
        values = pd.util.hash_pandas_object(assignments, index=True).to_numpy().tobytes()
        signature = hashlib.sha256(values).hexdigest()
        if not review.get("reviewed", False) or review.get("signature") != signature:
            raise ValueError("Annotation review missing or stale; return to Step2.")
        _require_annotation_evidence_binding(adata)
        if require_current_annotation:
            current = read_h5ad(data_dir / "Step2-sce_annotated.h5ad")
            validate_preprocessed_handoff(current, analysis_rep=rep, require_review=True)
            current_review = current.uns.get("annotation_review", {})
            _require_annotation_evidence_binding(current)
            current_columns = list(current_review.get("signature_columns", []))
            if (
                not current_columns
                or not set(current_columns).issubset(current.obs)
                or not current_review.get("reviewed", False)
            ):
                raise ValueError("Current Step2 annotation review missing or stale.")
            current_assignments = current.obs[current_columns].astype(str).sort_index()
            current_values = pd.util.hash_pandas_object(
                current_assignments, index=True
            ).to_numpy().tobytes()
            current_signature = hashlib.sha256(current_values).hexdigest()
            if (
                current_review.get("signature") != current_signature
                or current_signature != signature
                or current_columns != columns
                or current_review.get("evidence_signature") != review.get("evidence_signature")
                or current.uns.get("notebook_project", {}).get("preprocess_run_id") != actual_id
            ):
                raise ValueError(
                    "Step2 annotation changed; downstream results are stale. "
                    "Reload the current annotation and rerun the analysis."
                )
