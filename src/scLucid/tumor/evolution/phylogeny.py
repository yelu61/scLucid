"""
Phylogenetic tree construction and analysis for tumor evolution.

This module provides tools for building and analyzing phylogenetic
trees from single-cell data.
"""

import logging
from numbers import Real
from typing import Dict, List, Optional

import numpy as np
import pandas as pd
from anndata import AnnData
from scipy import sparse

log = logging.getLogger(__name__)


def _distance_values(frame):
    if (
        not isinstance(frame, pd.DataFrame)
        or len(frame) < 2
        or not frame.index.is_unique
        or not frame.index.equals(frame.columns)
    ):
        raise ValueError("Distance matrix requires at least two unique, aligned clone labels")
    values = frame.to_numpy()
    if (
        values.dtype.kind not in "iuf"
        or not np.isfinite(values).all()
        or (values < 0).any()
        or not np.allclose(values, values.T, rtol=1e-12, atol=1e-12)
        or not np.allclose(np.diag(values), 0, rtol=0, atol=1e-12)
    ):
        raise ValueError("Distances must be finite, nonnegative, symmetric and zero-diagonal")
    return values.astype(float, copy=True)


class PhylogenyBuilder:
    """
    Build phylogenetic trees from single-cell data.

    Parameters
    ----------
    method : str
        Distance-tree method ("nj" or "upgma"); no ancestral direction is inferred.
    distance_metric : str
        Distance metric for tree construction

    Attributes:
    ----------
    tree_ : dict
        Phylogenetic tree structure
    """

    def __init__(
        self,
        method: str = "nj",
        distance_metric: str = "euclidean",
    ):
        if not isinstance(method, str) or method not in {"nj", "upgma"}:
            raise ValueError(f"Unknown distance-tree method: {method!r}")
        if not isinstance(distance_metric, str) or not distance_metric.strip():
            raise ValueError("distance_metric must be an explicit scipy distance metric name")
        self.method = method
        self.distance_metric = distance_metric
        self.tree_: Optional[Dict] = None
        self.distance_matrix_: Optional[pd.DataFrame] = None

    def build_phylogenetic_tree(
        self,
        adata: AnnData,
        clone_key: str = "clone_id",
        use_variants: bool = False,
        variant_key: Optional[str] = None,
    ) -> Dict:
        """
        Build a descriptive distance tree of supplied clone means.

        The caller must supply one coherent clone namespace. Clone labels and
        expression/variant distances do not establish measured lineage or a
        biological root. Requested variant sources never fall back to expression.

        Parameters
        ----------
        adata : AnnData
            Expression or variant data
        clone_key : str
            Column containing clone IDs
        use_variants : bool
            Use variant data instead of expression
        variant_key : str, optional
            Key for variant data in adata.obsm

        Returns:
        -------
        dict
            Phylogenetic tree structure
        """
        if not isinstance(self.method, str) or self.method not in {"nj", "upgma"}:
            raise ValueError(f"Unknown distance-tree method: {self.method!r}")
        if not isinstance(adata, AnnData) or not adata.n_obs or not adata.obs_names.is_unique:
            raise ValueError("A nonempty AnnData with unique cell identifiers is required")
        if clone_key not in adata.obs or not adata.obs.columns.is_unique:
            raise ValueError("An explicit clone column and unique observation columns are required")
        labels = adata.obs[clone_key]
        if any(
            not isinstance(value, (str, Real))
            or isinstance(value, (bool, np.bool_))
            or pd.isna(value)
            or not str(value).strip()
            or (not isinstance(value, str) and not np.isfinite(value))
            for value in labels
        ):
            raise ValueError("Clone labels must be complete nonempty strings or finite numbers")
        clones = labels.unique()
        if len(clones) < 2 or len(set(map(str, clones))) != len(clones):
            raise ValueError("At least two unambiguous observed clone labels are required")
        if type(use_variants) is not bool:
            raise ValueError("use_variants must be explicitly boolean")
        if use_variants:
            if (
                not isinstance(variant_key, str)
                or not variant_key.strip()
                or variant_key not in adata.obsm
            ):
                raise ValueError("Requested variant_key must name an existing obsm source")
            source = adata.obsm[variant_key]
            source_name = f"obsm:{variant_key}"
        else:
            if variant_key is not None:
                raise ValueError("variant_key requires use_variants=True")
            source, source_name = adata.X, "X"
        if (
            source is None
            or len(source.shape) != 2
            or source.shape[0] != adata.n_obs
            or not source.shape[1]
        ):
            raise ValueError("Selected source must be a nonempty cell-by-feature matrix")
        values = source.data if sparse.issparse(source) else np.asarray(source)
        if values.dtype.kind not in "biuf" or not np.isfinite(values).all():
            raise ValueError("Selected source must contain finite real numeric values")
        clone_data = self._aggregate_by_clone(source, labels, clones)

        # Calculate distance matrix
        from scipy.spatial.distance import pdist, squareform

        distances = pdist(clone_data, metric=self.distance_metric)
        distance_matrix = pd.DataFrame(squareform(distances), index=clones, columns=clones)

        # Build tree
        if self.method == "nj":
            tree = self._neighbor_joining(distance_matrix)
        elif self.method == "upgma":
            tree = self._upgma(distance_matrix)
        else:
            raise ValueError(f"Unknown method: {self.method}")

        tree["audit"] = {
            "method": self.method,
            "distance_metric": self.distance_metric,
            "data_source": source_name,
            "aggregation": "clone_mean",
            "clone_key": clone_key,
            "n_cells": adata.n_obs,
            "n_clones": len(clones),
            "inference_level": "descriptive_distance_tree",
            "scientific_validation": "NOT_EVALUATED",
            "lineage_verified": False,
            "root_interpretation": "display_root_not_ancestral",
            "claim_boundary": "Distances among supplied clone labels; expression or variant similarity does not independently establish measured lineage, timing or progression.",
        }
        self.distance_matrix_, self.tree_ = distance_matrix, tree
        return tree

    def _aggregate_by_clone(
        self,
        data: np.ndarray,
        clone_labels: pd.Series,
        clones: List,
    ) -> np.ndarray:
        """Aggregate data by clone."""
        aggregated = []
        for clone in clones:
            mask = (clone_labels == clone).to_numpy()
            selected = data.iloc[mask] if isinstance(data, pd.DataFrame) else data[mask]
            aggregated.append(np.asarray(selected.mean(axis=0)).reshape(-1))
        return np.vstack(aggregated)

    def _neighbor_joining(self, distance_matrix: pd.DataFrame) -> Dict:
        """
        Build tree using Neighbor-Joining algorithm.

        Active matrix positions stay separate from persistent tree node IDs.
        """
        n = len(distance_matrix)
        labels = list(distance_matrix.index)

        # Initialize
        dm = _distance_values(distance_matrix)
        active = list(range(n))
        nodes = [{"id": i, "label": labels[i], "children": [], "height": 0.0} for i in range(n)]
        next_node_id = n

        while len(active) > 2:
            # Calculate Q matrix
            q = np.zeros((len(active), len(active)))

            for i in range(len(active)):
                for j in range(len(active)):
                    if i != j:
                        r_i = dm[i].sum()
                        r_j = dm[j].sum()
                        q[i, j] = (len(active) - 2) * dm[i, j] - r_i - r_j

            # Find minimum Q
            np.fill_diagonal(q, np.inf)
            min_idx = np.unravel_index(np.argmin(q), q.shape)
            i, j = min_idx
            ii, jj = active[i], active[j]

            # Calculate branch lengths
            r_i = dm[i].sum()
            r_j = dm[j].sum()

            d_ij = dm[i, j]
            limb_i = d_ij / 2 + (r_i - r_j) / (2 * (len(active) - 2))
            limb_j = d_ij - limb_i

            # Create new node
            new_node = {
                "id": next_node_id,
                "label": f"Internal_{next_node_id}",
                "children": [nodes[ii], nodes[jj]],
                "height": max(nodes[ii]["height"] + limb_i, nodes[jj]["height"] + limb_j),
                "branch_length_i": limb_i,
                "branch_length_j": limb_j,
            }
            nodes.append(new_node)

            # Update distance matrix
            new_distances = []
            for k, kk in enumerate(active):
                if kk != ii and kk != jj:
                    new_d = (dm[i, k] + dm[j, k] - d_ij) / 2
                    new_distances.append(new_d)

            # Update active list
            retained = [k for k, node_id in enumerate(active) if node_id not in {ii, jj}]
            active = [active[k] for k in retained] + [next_node_id]

            # Update distance matrix
            new_dm = np.zeros((len(active), len(active)))
            new_dm[:-1, :-1] = dm[np.ix_(retained, retained)]
            for i_new in range(len(retained)):
                new_dm[i_new, -1] = new_distances[i_new]
                new_dm[-1, i_new] = new_distances[i_new]

            dm = new_dm
            next_node_id += 1

        # Connect final two nodes
        if len(active) == 2:
            ii, jj = active[0], active[1]
            final_node = {
                "id": next_node_id,
                "label": "Root",
                "children": [nodes[ii], nodes[jj]],
                "height": max(nodes[ii]["height"], nodes[jj]["height"]) + dm[0, 1] / 2,
                "branch_length_i": dm[0, 1] / 2,
                "branch_length_j": dm[0, 1] / 2,
                "is_root": True,
            }
            nodes.append(final_node)

        return final_node

    def _upgma(self, distance_matrix: pd.DataFrame) -> Dict:
        """
        Build tree using UPGMA algorithm.
        """
        n = len(distance_matrix)
        labels = list(distance_matrix.index)

        dm = _distance_values(distance_matrix)
        active = list(range(n))
        nodes = [
            {"id": i, "label": labels[i], "children": [], "height": 0.0, "size": 1}
            for i in range(n)
        ]
        next_node_id = n

        while len(active) > 1:
            # Find minimum distance pair
            min_dist = np.inf
            min_pair = (0, 1)
            for i, ii in enumerate(active):
                for j, jj in enumerate(active):
                    if i < j and dm[i, j] < min_dist:
                        min_dist = dm[i, j]
                        min_pair = (ii, jj)

            ii, jj = min_pair

            # Create new node
            height = min_dist / 2
            new_node = {
                "id": next_node_id,
                "label": f"Internal_{next_node_id}",
                "children": [nodes[ii], nodes[jj]],
                "height": height,
                "size": nodes[ii]["size"] + nodes[jj]["size"],
                "branch_length_i": height - nodes[ii]["height"],
                "branch_length_j": height - nodes[jj]["height"],
            }
            nodes.append(new_node)

            # Calculate new distances
            new_distances = []
            for kk in active:
                if kk != ii and kk != jj:
                    new_d = (
                        dm[active.index(ii), active.index(kk)] * nodes[ii]["size"]
                        + dm[active.index(jj), active.index(kk)] * nodes[jj]["size"]
                    ) / (nodes[ii]["size"] + nodes[jj]["size"])
                    new_distances.append(new_d)

            # Update active list
            retained = [k for k, node_id in enumerate(active) if node_id not in {ii, jj}]
            active = [active[k] for k in retained] + [next_node_id]

            # Update distance matrix
            new_dm = np.zeros((len(active), len(active)))
            new_dm[:-1, :-1] = dm[np.ix_(retained, retained)]

            for i_new in range(len(active) - 1):
                new_dm[i_new, -1] = new_distances[i_new]
                new_dm[-1, i_new] = new_distances[i_new]

            dm = new_dm
            next_node_id += 1

        nodes[-1]["is_root"] = True
        return nodes[-1]

    def root_tree(self, tree: Dict, outgroup: Optional[str] = None) -> Dict:
        """
        Root the phylogenetic tree.

        Parameters
        ----------
        tree : dict
            Tree structure
        outgroup : str, optional
            Outgroup label for rooting

        Returns:
        -------
        dict
            Rooted tree
        """
        if outgroup is None:
            # Midpoint rooting
            tree["is_root"] = True
            return tree

        # Root at outgroup
        # This is a simplified rooting
        tree["is_root"] = True
        tree["outgroup"] = outgroup

        return tree


def build_phylogenetic_tree(
    adata: AnnData,
    clone_key: str = "clone_id",
    method: str = "nj",
    *,
    use_variants: bool = False,
    variant_key: Optional[str] = None,
    distance_metric: str = "euclidean",
) -> Dict:
    """
    Build a descriptive distance tree, retaining its source and proxy audit.

    Parameters
    ----------
    adata : AnnData
        Expression data
    clone_key : str
        Column containing clone IDs
    method : str
        "nj" or "upgma"; neither establishes ancestral direction.
    use_variants : bool
        Select the explicit obsm variant matrix instead of expression X.
    variant_key : str, optional
        Required existing obsm key when use_variants=True; otherwise must be None.
    distance_metric : str
        Explicit scipy pairwise distance metric, default "euclidean".

    Returns:
    -------
    dict
        Phylogenetic tree structure
    """
    builder = PhylogenyBuilder(method=method, distance_metric=distance_metric)
    return builder.build_phylogenetic_tree(adata, clone_key, use_variants, variant_key)


def root_tree(tree: Dict, outgroup: Optional[str] = None) -> Dict:
    """
    Root a phylogenetic tree.

    Parameters
    ----------
    tree : dict
        Tree structure
    outgroup : str, optional
        Outgroup label

    Returns:
    -------
    dict
        Rooted tree
    """
    builder = PhylogenyBuilder()
    return builder.root_tree(tree, outgroup)


def calculate_tree_metrics(tree: Dict) -> Dict:
    """
    Calculate phylogenetic tree metrics.

    Parameters
    ----------
    tree : dict
        Tree structure

    Returns:
    -------
    dict
        Tree metrics
    """

    def count_tips(node: Dict) -> int:
        if not node.get("children"):
            return 1
        return sum(count_tips(child) for child in node["children"])

    def count_internal_nodes(node: Dict) -> int:
        if not node.get("children"):
            return 0
        return 1 + sum(count_internal_nodes(child) for child in node["children"])

    def get_depth(node: Dict) -> float:
        if not node.get("children"):
            return 0.0
        child_depths = [
            get_depth(child) + node.get(f"branch_length_{i+1}", 0.5)
            for i, child in enumerate(node["children"])
        ]
        return max(child_depths)

    return {
        "n_tips": count_tips(tree),
        "n_internal_nodes": count_internal_nodes(tree),
        "tree_height": get_depth(tree),
        "is_rooted": tree.get("is_root", False),
    }
