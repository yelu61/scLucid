"""Owned data structures for the native MST trajectory prototype."""

from copy import deepcopy
from dataclasses import dataclass, field
from numbers import Real
from typing import Any, Dict, Optional, Union

import numpy as np
import pandas as pd
import scipy.sparse as sp
from anndata import AnnData


def _validate_ids(index, name):
    if not isinstance(index, pd.Index) or not index.is_unique:
        raise ValueError(f"{name} identifiers must be unique")
    seen = {}
    for value in index:
        if (
            not isinstance(value, (str, Real))
            or isinstance(value, (bool, np.bool_))
            or pd.isna(value)
            or (not isinstance(value, str) and not np.isfinite(value))
            or not str(value).strip()
        ):
            raise ValueError(f"{name} identifiers must be complete nonempty scalar IDs")
        label = str(value)
        original = ("string" if isinstance(value, str) else "numeric", value)
        if label in seen and seen[label] != original:
            raise ValueError(f"{name} identifiers collide after string conversion")
        seen[label] = original


def _copy_metadata(frame, memo=None):
    """Own pandas metadata, including mutable object cells and nested attrs."""
    memo = {} if memo is None else memo
    copied = frame.copy(deep=True)
    memo[id(frame)] = copied
    # pandas deep=True copies the object array, not the objects it contains.
    # Keep extension/numeric dtypes intact and recurse only through object cells.
    for position, dtype in enumerate(frame.dtypes):
        if pd.api.types.is_object_dtype(dtype):
            copied.isetitem(
                position,
                pd.Series(
                    [deepcopy(value, memo) for value in frame.iloc[:, position]],
                    index=frame.index,
                    dtype=object,
                ),
            )
    copied.attrs = deepcopy(frame.attrs, memo)
    return copied


def _align_metadata(frame, index, name):
    _validate_ids(index, name)
    if frame is None:
        return pd.DataFrame(index=index.copy())
    if not isinstance(frame, pd.DataFrame) or not frame.columns.is_unique:
        raise ValueError(f"{name} metadata requires a DataFrame with unique columns")
    _validate_ids(frame.index, name)
    if len(frame) != len(index) or set(frame.index) != set(index):
        raise ValueError(f"{name} metadata IDs must exactly match the expression axis")
    return _copy_metadata(frame.loc[index])


@dataclass
class CellDataSet:
    """
    Owned gene-by-cell data for the native MST prototype, not R Monocle3.

    A CellDataSet stores single-cell expression data along with
    metadata about cells and genes, dimensionality reduction results,
    cluster assignments, and trajectory graph information.

    Parameters
    ----------
    expression_data : np.ndarray or sp.spmatrix
        Gene expression matrix (genes x cells)
    cell_metadata : pd.DataFrame
        Cell-level metadata (cell x attributes)
    gene_metadata : pd.DataFrame
        Gene-level metadata (gene x attributes)
    reducedDims : dict, optional
        Dictionary of dimensionality reduction results
    clusters : pd.Series, optional
        Cluster assignments for each cell
    partitions : pd.Series, optional
        Partition assignments for trajectory analysis
    principal_graph : dict, optional
        Principal graph for trajectory inference
    """

    expression_data: Union[np.ndarray, sp.spmatrix]
    cell_metadata: pd.DataFrame
    gene_metadata: pd.DataFrame
    # Preserve the public legacy attribute spelling.
    reducedDims: Dict[str, np.ndarray] = field(default_factory=dict)  # noqa: N815
    clusters: Optional[pd.Series] = None
    partitions: Optional[pd.Series] = None
    principal_graph: Optional[Dict] = None
    preprocessing_params: Dict[str, Any] = field(default_factory=dict)

    def __post_init__(self):
        """Own matrix/metadata and validate identity without rewriting supplied IDs."""
        if not hasattr(self.expression_data, "shape") or len(self.expression_data.shape) != 2:
            raise ValueError("expression_data must be a two-dimensional gene-by-cell matrix")
        n_genes, n_cells = self.expression_data.shape
        if n_genes < 1 or n_cells < 1:
            raise ValueError("expression_data must contain genes and cells")
        if not isinstance(self.cell_metadata, pd.DataFrame) or len(self.cell_metadata) != n_cells:
            raise ValueError(f"Cell metadata must have {n_cells} rows matching expression cells")
        if not isinstance(self.gene_metadata, pd.DataFrame) or len(self.gene_metadata) != n_genes:
            raise ValueError(f"Gene metadata must have {n_genes} rows matching expression genes")
        frame = self.expression_data if isinstance(self.expression_data, pd.DataFrame) else None
        self.cell_metadata = _align_metadata(
            self.cell_metadata,
            frame.columns if frame is not None else self.cell_metadata.index,
            "Cell",
        )
        self.gene_metadata = _align_metadata(
            self.gene_metadata,
            frame.index if frame is not None else self.gene_metadata.index,
            "Gene",
        )
        matrix = frame.to_numpy(copy=True) if frame is not None else self.expression_data.copy()
        if (
            not (isinstance(matrix, np.ndarray) or sp.issparse(matrix))
            or matrix.dtype.kind not in "iuf"
        ):
            raise ValueError("expression_data must have a real numeric dtype")
        self.expression_data = matrix
        for attribute in (
            "reducedDims",
            "clusters",
            "partitions",
            "principal_graph",
            "preprocessing_params",
        ):
            setattr(self, attribute, deepcopy(getattr(self, attribute)))

    @property
    def n_cells(self) -> int:
        """Number of cells in the dataset"""
        return self.expression_data.shape[1]

    @property
    def n_genes(self) -> int:
        """Number of genes in the dataset"""
        return self.expression_data.shape[0]

    def __repr__(self) -> str:
        return (
            f"CellDataSet({self.n_cells} cells x {self.n_genes} genes, "
            f"{len(self.reducedDims)} reductions, "
            f"clusters={'yes' if self.clusters is not None else 'no'}, "
            f"graph={'yes' if self.principal_graph is not None else 'no'})"
        )

    def copy(self) -> "CellDataSet":
        """Create a deep copy of the CellDataSet"""
        memo = {}
        _copy_metadata(self.cell_metadata, memo)
        _copy_metadata(self.gene_metadata, memo)
        return deepcopy(self, memo)

    def save(self, filepath: str):
        """Save CellDataSet to file"""
        import pickle

        with open(filepath, "wb") as f:
            pickle.dump(self, f)

    @staticmethod
    def load(filepath: str) -> "CellDataSet":
        """Load CellDataSet from file"""
        import pickle

        with open(filepath, "rb") as f:
            return pickle.load(f)


def new_cell_data_set(
    expression_data: Union[np.ndarray, sp.spmatrix, pd.DataFrame],
    cell_metadata: Optional[pd.DataFrame] = None,
    gene_metadata: Optional[pd.DataFrame] = None,
) -> CellDataSet:
    """
    Create a new CellDataSet from expression data

    Parameters
    ----------
    expression_data : array-like
        Expression matrix. If DataFrame, index=genes, columns=cells.
        If numpy array or sparse matrix, shape is (genes, cells).
    cell_metadata : pd.DataFrame, optional
        Cell metadata. If None, creates default metadata.
    gene_metadata : pd.DataFrame, optional
        Gene metadata. If None, creates default metadata.

    Returns:
    -------
    CellDataSet
        New CellDataSet object
    """
    # DataFrame axes carry identities; metadata is reordered, never relabelled.
    if isinstance(expression_data, pd.DataFrame):
        gene_names = expression_data.index
        cell_names = expression_data.columns
        cell_metadata = _align_metadata(cell_metadata, cell_names, "Cell")
        gene_metadata = _align_metadata(gene_metadata, gene_names, "Gene")
    else:
        if not hasattr(expression_data, "shape") or len(expression_data.shape) != 2:
            raise ValueError("expression_data must be a gene-by-cell matrix")
        n_genes, n_cells = expression_data.shape
        if cell_metadata is None:
            cell_metadata = pd.DataFrame(index=[f"cell_{i}" for i in range(n_cells)])
        if gene_metadata is None:
            gene_metadata = pd.DataFrame(index=[f"gene_{i}" for i in range(n_genes)])

    return CellDataSet(
        expression_data=expression_data,
        cell_metadata=cell_metadata,
        gene_metadata=gene_metadata,
    )


def create_cds_from_scanpy(
    adata: AnnData,
    layer: Optional[str] = None,
) -> CellDataSet:
    """
    Create CellDataSet from Scanpy AnnData

    Parameters
    ----------
    adata : AnnData
        Scanpy AnnData object
    layer : str, optional
        Layer to use. If None, uses .X

    Returns:
    -------
    CellDataSet
        New CellDataSet object
    """
    if layer is not None:
        expr = adata.layers[layer].T
    else:
        expr = adata.X.T

    return CellDataSet(
        expression_data=expr,
        cell_metadata=adata.obs.copy(),
        gene_metadata=adata.var.copy(),
    )


def export_to_scanpy(cds: CellDataSet) -> AnnData:
    """
    Export CellDataSet to Scanpy AnnData

    Parameters
    ----------
    cds : CellDataSet
        CellDataSet to export

    Returns:
    -------
    AnnData
        Scanpy AnnData object
    """
    cells = _align_metadata(cds.cell_metadata, cds.cell_metadata.index, "Cell")
    genes = _align_metadata(cds.gene_metadata, cds.gene_metadata.index, "Gene")
    # Align while the original ID types are intact. AnnData stringifies numeric
    # indices on construction, so subsequent Series assignment would lose labels.
    for field_name, labels in (
        ("monocle_clusters", cds.clusters),
        ("monocle_partitions", cds.partitions),
    ):
        if labels is not None:
            if not isinstance(labels, pd.Series):
                raise ValueError(f"{field_name} must be an indexed Series")
            aligned = _align_metadata(labels.to_frame(field_name), cells.index, field_name)
            cells[field_name] = aligned[field_name]
    adata = AnnData(
        X=cds.expression_data.T.copy(),
        obs=cells,
        var=genes,
    )

    # Add dimensionality reductions
    for key, value in cds.reducedDims.items():
        if isinstance(value, pd.DataFrame):
            value = _align_metadata(value, cds.cell_metadata.index, "Reduction").to_numpy(copy=True)
        else:
            value = value.copy()
        adata.obsm[f"X_{key}"] = value

    return adata
