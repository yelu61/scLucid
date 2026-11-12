"""
Cell type marker manager for single-cell RNA-seq analysis.

This module provides a robust system for managing and querying hierarchical
cell type markers, enabling flexible and reproducible cell type annotation.
The marker system supports species-specific, tissue-specific, and cell state-specific
markers, allowing for customizable annotation strategies.
"""

from __future__ import annotations

import json
import logging
import re
from collections import Counter
from collections.abc import Sequence
from dataclasses import dataclass, field
from importlib import resources
from pathlib import Path
from typing import Any, Dict, Iterable, List, Literal, Optional, Set, Tuple, Union

import tomllib
from anndata import AnnData
from rich.console import Console
from rich.panel import Panel
from rich.style import Style
from rich.text import Text
from rich.tree import Tree

# from ..utils.resource_loader import load_toml, get_resource_path

# Configure logging
log = logging.getLogger(__name__)

# Define allowed marker file formats
MARKER_FORMATS = ["toml", "json"]

# Define known species for validation
KNOWN_SPECIES = [
    "human",
    "mouse",
]

_CELL_DEF_KEYS = {
    "name",
    "color",
    "markers",
    "negative_markers",
    "minor",
    "metadata",
}

_MARKER_VIEWS = {
    "artifact_annotation",
    "artifact_qc",
    "compartment_annotation",
    "doublet_detection",
    "global_annotation",
    "lineage_annotation",
    "plotting",
    "qc_artifact",
    "state_annotation",
    "subtype_annotation",
    "program_scoring",
    "tumor_interpretation",
}

_MARKER_SYMBOL_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")

_REQUIRED_MARKER_METADATA = {
    "kind",
    "granularity",
    "scope",
    "review_status",
    "use_for_global_annotation",
    "use_for_state_annotation",
    "use_for_malignancy_interpretation",
}

_VALID_REVIEW_STATUS = {"scaffold", "needs_review", "reviewed", "conflict", "deprecated"}


def _get_marker_path(name_or_path: str) -> Path:
    """
    Finds a marker file, searching for built-in resources first, then local paths.

    This function first checks if the file exists as a built-in resource within
    the package, then checks if it's a valid path to a local file.

    Args:
        name_or_path: Either a marker name (e.g., "registry_human") or a path to a marker file

    Returns:
        Path object pointing to the marker file

    Raises:
        FileNotFoundError: If the marker file cannot be found
    """
    # Honor explicit local paths before importing package resources. This keeps
    # custom marker files usable even when optional package dependencies are not
    # importable in a lightweight environment.
    path = Path(name_or_path)
    if path.is_file():
        log.debug(f"Found local file: {path}")
        return path

    # Try first with .toml extension
    full_resource_name = f"marker_{name_or_path}.toml"
    log.debug(f"Looking for built-in resource: {full_resource_name}")

    dev_resource_path = Path(__file__).parent.parent / "resources" / full_resource_name
    if dev_resource_path.is_file():
        log.debug(f"Found development resource: {dev_resource_path}")
        return dev_resource_path

    try:
        resource_path = resources.files("scLucid").joinpath(f"resources/{full_resource_name}")
        if resource_path.is_file():
            log.debug(f"Found built-in resource: {resource_path}")
            return resource_path
    except (ModuleNotFoundError, FileNotFoundError):
        log.debug(f"Built-in resource not found: {full_resource_name}")

    # Next, try with .json extension
    full_resource_name = f"marker_{name_or_path}.json"
    log.debug(f"Looking for built-in resource: {full_resource_name}")

    dev_resource_path = Path(__file__).parent.parent / "resources" / full_resource_name
    if dev_resource_path.is_file():
        log.debug(f"Found development resource: {dev_resource_path}")
        return dev_resource_path

    try:
        resource_path = resources.files("scLucid").joinpath(f"resources/{full_resource_name}")
        if resource_path.is_file():
            log.debug(f"Found built-in resource: {resource_path}")
            return resource_path
    except (ModuleNotFoundError, FileNotFoundError):
        log.debug(f"Built-in resource not found: {full_resource_name}")

    # Try adding extensions if no extension is present
    if "." not in name_or_path:
        for ext in MARKER_FORMATS:
            test_path = Path(f"{name_or_path}.{ext}")
            if test_path.is_file():
                log.debug(f"Found local file with added extension: {test_path}")
                return test_path

    # If we get here, we couldn't find the file
    error_msg = (
        f"Marker configuration '{name_or_path}' could not be found as a local file "
        f"or as a built-in resource (expected filename: 'marker_{name_or_path}.toml' or "
        f"'marker_{name_or_path}.json')."
    )
    log.error(error_msg)
    raise FileNotFoundError(error_msg)


def _load_marker_file(file_path: Path) -> dict:
    """
    Loads a marker file in either TOML or JSON format.

    Args:
        file_path: Path to the marker file

    Returns:
        Dictionary containing the marker data

    Raises:
        ValueError: If the file format is not supported
    """
    suffix = file_path.suffix.lower()

    if suffix == ".toml":
        log.debug(f"Loading TOML file: {file_path}")
        with open(file_path, "rb") as f:
            return tomllib.load(f)
    elif suffix == ".json":
        log.debug(f"Loading JSON file: {file_path}")
        with open(file_path, encoding="utf-8") as f:
            return json.load(f)
    else:
        error_msg = f"Unsupported marker file format: {suffix}. Supported formats: {MARKER_FORMATS}"
        log.error(error_msg)
        raise ValueError(error_msg)


@dataclass
class CellType:
    """
    Data class representing a cell type with its markers and metadata.

    Attributes:
        name: The name of the cell type
        color: Optional color for visualization (hex code or named color)
        markers: List of marker gene names associated with this cell type
        level: Whether this is a major or minor cell type in the hierarchy
        parent: Reference to the parent cell type (if any)
        minor: List of child cell types (subtypes)
        metadata: Additional metadata about this cell type
    """

    name: str
    color: Optional[str]
    markers: List[str]
    level: Literal["major", "minor"]
    negative_markers: List[str] = field(default_factory=list)
    parent: Optional[CellType] = None
    minor: List[CellType] = field(default_factory=list)
    metadata: Dict[str, object] = field(default_factory=dict)

    def __post_init__(self) -> None:
        """Post-initialization processing."""
        # Handle empty color strings
        if self.color == "":
            self.color = None

        # Ensure markers list is unique
        if self.markers:
            self.markers = list(dict.fromkeys(self.markers))
        if self.negative_markers:
            self.negative_markers = list(dict.fromkeys(self.negative_markers))

    def to_dict(self) -> dict:
        """
        Converts this CellType object back to a dictionary.

        Returns:
            Dictionary representation of the cell type
        """
        d = {
            "name": self.name,
            "color": self.color,
            "markers": self.markers,
            "negative_markers": self.negative_markers,
        }

        # Add metadata if present
        if self.metadata:
            d["metadata"] = self.metadata

        # Recursively convert children to dictionaries as well
        if self.minor:
            d["minor"] = [m.to_dict() for m in self.minor]

        return d

    def add_markers(self, new_markers: List[str]) -> None:
        """
        Adds new markers to this cell type, ensuring uniqueness.

        Args:
            new_markers: List of marker gene names to add
        """
        if not new_markers:
            return

        # Add only markers that aren't already in the list
        existing = set(self.markers)
        self.markers.extend([m for m in new_markers if m not in existing])

    def add_negative_markers(self, new_markers: List[str]) -> None:
        """
        Adds negative markers to this cell type, ensuring uniqueness.

        Args:
            new_markers: List of marker gene names expected to be absent
        """
        if not new_markers:
            return

        existing = set(self.negative_markers)
        self.negative_markers.extend([m for m in new_markers if m not in existing])

    def copy_shallow(self) -> CellType:
        """Return a shallow copy of the cell type without parent/children links."""
        return CellType(
            name=self.name,
            color=self.color,
            markers=list(self.markers),
            level=self.level,
            negative_markers=list(self.negative_markers),
            parent=None,
            minor=[],
            metadata=dict(self.metadata),
        )

    def get_all_markers(self, include_subtypes: bool = False) -> List[str]:
        """
        Gets all markers for this cell type, optionally including subtypes.

        Args:
            include_subtypes: Whether to include markers from all subtypes

        Returns:
            List of unique marker genes
        """
        markers = set(self.markers)

        if include_subtypes and self.minor:
            for subtype in self.minor:
                markers.update(subtype.get_all_markers(include_subtypes=True))

        return list(markers)

    def get_hierarchy_path(self) -> str:
        """
        Gets the full hierarchical path of this cell type.

        Returns:
            String representation of the path (e.g., "Immune cells/T cells/CD8+ T cells")
        """
        parts = []
        current = self

        # Walk up the hierarchy
        while current:
            parts.append(current.name)
            current = current.parent

        # Reverse to get top-down path and join with slashes
        return "/".join(reversed(parts))


class Manager:
    """
    Manages hierarchical cell type markers for single-cell RNA-seq analysis.

    This class provides functionality to load, manage, and query cell type marker
    genes from configuration files. It supports hierarchical organization of cell types
    and enables flexible annotation strategies.
    """

    def __init__(
        self, config: str, root_key: Optional[str] = None, case_sensitive: bool = False
    ) -> None:
        """
        Initializes the marker manager from a configuration file.

        Args:
            config: Path to marker configuration file or name of built-in marker set
            root_key: If provided, only load this top-level key from the configuration
            case_sensitive: Whether gene names should be case-sensitive

        Raises:
            FileNotFoundError: If the marker file cannot be found
            KeyError: If root_key is provided but not found in the configuration
        """
        log.info(f"Initializing marker manager from '{config}'")

        self.CELLS: Dict[str, CellType] = {}
        self.CLUSTERS: Dict[str, List[CellType]] = {}
        self.metadata: Dict[str, object] = {}
        self.case_sensitive = case_sensitive
        self._source_file = config

        try:
            config_file_path = _get_marker_path(config)
            data = _load_marker_file(config_file_path)

            data_to_parse = data
            if root_key:
                if root_key not in data:
                    error_msg = f"root_key '{root_key}' not found in {config_file_path}"
                    log.error(error_msg)
                    raise KeyError(error_msg)
                log.info(f"Loading only '{root_key}' from configuration")
                data_to_parse = {root_key: data[root_key]}
                if isinstance(data.get("metadata"), dict):
                    data_to_parse["metadata"] = data["metadata"]

            self._parse_level(data_to_parse)

            log.info(
                f"Loaded {len(self.CELLS)} cell types in {len(self.CLUSTERS)} major categories"
            )

        except Exception as e:
            log.error(f"Error initializing marker manager: {str(e)}")
            raise

    def _process_marker_list(self, markers: Iterable[Any]) -> List[str]:
        """Normalize marker lists according to the manager case policy."""
        processed = [str(m) for m in markers if isinstance(m, str) and m]
        if not self.case_sensitive:
            processed = [m.upper() for m in processed]
        return list(dict.fromkeys(processed))

    def _extract_cell_metadata(self, cell_def: dict) -> Dict[str, object]:
        """Collect explicit metadata plus extra marker definition fields."""
        metadata = dict(cell_def.get("metadata", {}) or {})
        for key, value in cell_def.items():
            if key not in _CELL_DEF_KEYS:
                metadata[key] = value
        return metadata

    @staticmethod
    def _infer_child_metadata(
        parent_metadata: Dict[str, object],
        child_metadata: Dict[str, object],
    ) -> Dict[str, object]:
        """Infer missing routing metadata for nested marker definitions."""
        metadata = dict(parent_metadata)
        metadata.update(child_metadata)
        for non_inherited_key in {"doublet_lineage", "alias_of"}:
            if non_inherited_key in parent_metadata and non_inherited_key not in child_metadata:
                metadata.pop(non_inherited_key, None)

        parent_kind = str(parent_metadata.get("kind", "")).lower()
        parent_granularity = str(parent_metadata.get("granularity", "")).lower()
        child_has_kind = "kind" in child_metadata
        child_has_granularity = "granularity" in child_metadata
        kind = str(child_metadata.get("kind", metadata.get("kind", ""))).lower()
        inferred_context_granularity = False

        if parent_kind == "tissue_context" and parent_granularity == "tissue":
            if "kind" not in child_metadata:
                metadata["kind"] = "cell_type"
            if "granularity" not in child_metadata:
                metadata["granularity"] = "tissue_subtype"
                inferred_context_granularity = True
            metadata.setdefault("marker_role", "positive")
            metadata["use_for_global_annotation"] = child_metadata.get(
                "use_for_global_annotation", True
            )
            metadata.setdefault("use_for_state_annotation", False)
            metadata.setdefault("use_for_malignancy_interpretation", False)
            kind = str(metadata.get("kind", "")).lower()

        if parent_kind == "cancer_context" and parent_granularity == "tumor_type_hint":
            if "kind" not in child_metadata:
                metadata["kind"] = "cancer_context"
            if "granularity" not in child_metadata:
                metadata["granularity"] = "cancer_subtype"
                inferred_context_granularity = True
            metadata.setdefault("marker_role", "evidence")
            metadata["use_for_global_annotation"] = child_metadata.get(
                "use_for_global_annotation", False
            )
            metadata.setdefault("use_for_state_annotation", False)
            metadata["use_for_malignancy_interpretation"] = child_metadata.get(
                "use_for_malignancy_interpretation", True
            )
            kind = str(metadata.get("kind", "")).lower()

        if not child_has_kind:
            if parent_kind in {"cell_type", "cell_type_collection"}:
                metadata["kind"] = "cell_type"
            elif parent_kind in {"state", "state_collection"}:
                metadata["kind"] = "state"
            elif parent_kind in {"artifact", "artifact_collection"}:
                metadata["kind"] = "artifact"
            elif parent_kind in {"functional_program", "program_collection"}:
                metadata["kind"] = "functional_program"
            elif parent_kind in {"cancer_context", "tumor_evidence", "tumor_collection"}:
                metadata["kind"] = parent_kind

        if not child_has_granularity and not inferred_context_granularity:
            if metadata.get("kind") == "cell_type":
                parent_compartment = str(parent_metadata.get("compartment", "")).lower()
                if child_metadata.get("doublet_lineage") is True:
                    metadata["granularity"] = "lineage"
                elif parent_granularity == "compartment" and parent_compartment == "epithelial":
                    metadata["granularity"] = "subtype"
                elif parent_granularity == "compartment":
                    metadata["granularity"] = "lineage"
                elif parent_granularity == "lineage":
                    metadata["granularity"] = "subtype"
                else:
                    metadata["granularity"] = "subtype"
            elif metadata.get("kind") == "state":
                metadata["granularity"] = "state"
            elif metadata.get("kind") == "artifact":
                metadata["granularity"] = "artifact"
            elif metadata.get("kind") == "functional_program":
                metadata["granularity"] = "program"

        kind = str(metadata.get("kind", "")).lower()
        if kind in {
            "state",
            "artifact",
            "functional_program",
            "state_collection",
            "artifact_collection",
            "program_collection",
        }:
            metadata.setdefault("use_for_global_annotation", False)
            metadata.setdefault(
                "use_for_state_annotation",
                kind in {"state", "functional_program", "state_collection", "program_collection"},
            )
            metadata.setdefault("use_for_malignancy_interpretation", False)
        elif kind in {"tumor_evidence", "cancer_context", "cancer_state"}:
            metadata.setdefault("scope", "tumor_context")
            metadata.setdefault("use_for_global_annotation", False)
            metadata.setdefault("use_for_state_annotation", kind == "cancer_state")
            metadata.setdefault("use_for_malignancy_interpretation", True)
        elif kind == "cell_type":
            metadata.setdefault("use_for_global_annotation", True)
            metadata.setdefault("use_for_state_annotation", False)
            metadata.setdefault("use_for_malignancy_interpretation", False)

        return metadata

    def _parse_level(self, level_data: dict, parent_obj: Optional[CellType] = None) -> None:
        """
        Recursively parses a level of the marker hierarchy.

        Args:
            level_data: Dictionary containing cell type definitions
            parent_obj: Parent CellType object (if any)
        """
        for major_name, definitions in level_data.items():
            log.debug(f"Parsing level: {major_name}")

            if parent_obj is None and major_name in {"metadata", "_metadata"}:
                if isinstance(definitions, dict):
                    self.metadata.update(definitions)
                continue

            if not isinstance(definitions, list):
                log.warning(
                    f"Skipping top-level key '{major_name}' because it is not a list of definitions"
                )
                continue

            if parent_obj is None:
                self.CLUSTERS[major_name] = []

            for cell_def in definitions:
                # Validate required fields
                if "name" not in cell_def:
                    log.warning(
                        f"Skipping cell type definition without 'name' field in {major_name}"
                    )
                    continue

                cell_name = cell_def["name"]
                log.debug(f"Processing cell type: {cell_name}")

                # Create or update the cell type object
                if cell_name in self.CELLS:
                    # Update existing cell type
                    cell_obj = self.CELLS[cell_name]

                    # Update color if provided
                    if "color" in cell_def and cell_def["color"]:
                        cell_obj.color = cell_def["color"]

                    cell_obj.add_markers(self._process_marker_list(cell_def.get("markers", [])))
                    cell_obj.add_negative_markers(
                        self._process_marker_list(cell_def.get("negative_markers", []))
                    )

                    inherited_metadata = self._infer_child_metadata(
                        dict(parent_obj.metadata) if parent_obj else {},
                        self._extract_cell_metadata(cell_def),
                    )
                    cell_obj.metadata.update(inherited_metadata)

                    log.debug(f"Updated existing cell type: {cell_name}")

                else:
                    # Create new cell type
                    markers = self._process_marker_list(cell_def.get("markers", []))
                    negative_markers = self._process_marker_list(
                        cell_def.get("negative_markers", [])
                    )

                    inherited_metadata = self._infer_child_metadata(
                        dict(parent_obj.metadata) if parent_obj else {},
                        self._extract_cell_metadata(cell_def),
                    )

                    cell_obj = CellType(
                        name=cell_name,
                        color=cell_def.get("color"),
                        markers=markers,
                        level="minor" if parent_obj else "major",
                        negative_markers=negative_markers,
                        parent=parent_obj,
                        metadata=inherited_metadata,
                    )
                    self.CELLS[cell_name] = cell_obj
                    log.debug(f"Created new cell type: {cell_name} with {len(markers)} markers")

                # Establish parent-child relationship
                if parent_obj:
                    # Check if this cell is already a child (avoid duplicates)
                    if cell_obj not in parent_obj.minor:
                        parent_obj.minor.append(cell_obj)
                else:
                    # Add to top-level cluster if not already there
                    if cell_obj not in self.CLUSTERS[major_name]:
                        self.CLUSTERS[major_name].append(cell_obj)

                # Recurse if there are further subtypes
                if "minor" in cell_def:
                    self._parse_level({cell_name: cell_def["minor"]}, parent_obj=cell_obj)

    def __getitem__(self, key: str) -> CellType:
        """
        Allows dictionary-style access to cell types.

        Args:
            key: Name of the cell type to retrieve

        Returns:
            CellType object

        Raises:
            KeyError: If the cell type is not found
        """
        if key not in self.CELLS:
            raise KeyError(f"Cell type '{key}' not found in manager.")
        return self.CELLS[key]

    def __contains__(self, key: str) -> bool:
        """
        Checks if a cell type is in the manager.

        Args:
            key: Name of the cell type to check

        Returns:
            True if the cell type exists, False otherwise
        """
        return key in self.CELLS

    def __len__(self) -> int:
        """
        Gets the number of cell types in the manager.

        Returns:
            Number of cell types
        """
        return len(self.CELLS)

    def intersect_with(self, adata: AnnData) -> Tuple[int, int]:
        """
        Filters all marker lists to include only genes present in the AnnData object.

        Args:
            adata: AnnData object containing gene expression data

        Returns:
            Tuple of (total markers before filtering, total markers after filtering)
        """
        log.info(f"Intersecting markers with AnnData object containing {adata.n_vars} genes")

        genes_in_data = {g.upper() for g in adata.var_names}

        total_before = 0
        total_after = 0

        for cell_type, cell in self.CELLS.items():
            n_before = len(cell.markers)
            total_before += n_before

            cell.markers = [m for m in cell.markers if m.upper() in genes_in_data]

            n_after = len(cell.markers)
            total_after += n_after

            if n_before > 0 and n_after == 0:
                log.warning(f"Cell type '{cell_type}' has no markers left after intersection")
            elif n_before > n_after:
                log.debug(
                    f"Cell type '{cell_type}': {n_after}/{n_before} markers remain after intersection"
                )

        retention = total_after / total_before * 100 if total_before > 0 else 0
        log.info(
            f"Marker intersection: {total_after}/{total_before} markers retained ({retention:.1f}%)"
        )

        return total_before, total_after

    def query(
        self,
        info: Literal["color", "markers", "metadata"],
        key: Union[str, Sequence[str]],
    ) -> dict:
        """
        Queries for information for one or more cell types.

        Args:
            info: Type of information to retrieve ('color', 'markers', or 'metadata')
            key: Cell type name(s) to query

        Returns:
            Dictionary mapping cell type names to requested information

        Raises:
            KeyError: If any requested cell type is not found
            ValueError: If info type is not recognized
        """
        if info not in ["color", "markers", "metadata"]:
            raise ValueError(
                f"Invalid info type: {info}. Must be 'color', 'markers', or 'metadata'"
            )

        keys_to_query = [key] if isinstance(key, str) else key

        missing = [k for k in keys_to_query if k not in self.CELLS]
        if missing:
            raise KeyError(f"Cell types not found: {', '.join(missing)}")

        return {k: getattr(self.CELLS[k], info) for k in keys_to_query}

    def show_tree(self, max_markers: int = 5) -> None:
        """
        Displays the entire cell type hierarchy as a rich tree.

        Args:
            max_markers: Maximum number of markers to display per cell type
        """
        console = Console()
        tree = Tree("🔖 [bold cyan]Cell Type Hierarchy[/bold cyan]", guide_style="cyan")

        def add_to_tree(parent_node: Tree, cell_obj: CellType):
            """Helper function to recursively build the rich tree."""
            # Format markers (limit to max_markers)
            if cell_obj.markers:
                marker_text = ", ".join(cell_obj.markers[:max_markers])
                if len(cell_obj.markers) > max_markers:
                    marker_text += f"... (+{len(cell_obj.markers) - max_markers} more)"
            else:
                marker_text = "[italic]No markers[/italic]"

            # Create panel content with markers
            panel_content = Text(marker_text, justify="left")

            # Add metadata if available
            if cell_obj.metadata:
                meta_text = ", ".join(f"{k}: {v}" for k, v in cell_obj.metadata.items())
                panel_content.append("\n[dim]" + meta_text + "[/dim]")

            # Create panel with cell type information
            node_panel = Panel(
                panel_content,
                title=f"[bold]{cell_obj.name}[/bold] ({len(cell_obj.markers)} markers)",
                title_align="left",
                border_style=Style(color=cell_obj.color or "white"),
                width=70,
            )

            # Add to tree and process children
            child_node = parent_node.add(node_panel)
            for minor_obj in cell_obj.minor:
                add_to_tree(child_node, minor_obj)

        # Process each major category
        for major_name, cell_objects in self.CLUSTERS.items():
            major_node = tree.add(f"[bold magenta]{major_name}[/bold magenta]")
            for cell_obj in cell_objects:
                add_to_tree(major_node, cell_obj)

        console.print(tree)

        # Print summary
        total_markers = sum(len(cell.markers) for cell in self.CELLS.values())
        console.print(
            f"[bold]Summary:[/bold] {len(self.CELLS)} cell types with {total_markers} markers "
            f"across {len(self.CLUSTERS)} major categories."
        )

    def merge_from(self, other_manager: Manager) -> None:
        """
        Merges all definitions from another Manager instance into this one.

        Args:
            other_manager: Another Manager instance to merge from
        """
        log.info(f"Merging markers from another manager with {len(other_manager.CELLS)} cell types")

        for major_name, cell_list in other_manager.CLUSTERS.items():
            self._parse_level({major_name: [cell.to_dict() for cell in cell_list]})

        log.info(f"After merging: {len(self.CELLS)} cell types in {len(self.CLUSTERS)} categories")

    def save(self, output_path: str, format: Literal["toml", "json"] = "toml") -> None:
        """
        Saves the current marker configuration to a file.

        Args:
            output_path: Path where the configuration will be saved
            format: File format ('toml' or 'json')

        Raises:
            ValueError: If the format is not supported
        """
        if format not in MARKER_FORMATS:
            raise ValueError(f"Unsupported format: {format}. Supported formats: {MARKER_FORMATS}")

        # Convert to dictionary format
        output_data = {}
        for major_name, cell_list in self.CLUSTERS.items():
            output_data[major_name] = [cell.to_dict() for cell in cell_list]

        # Save to file
        output_file = Path(output_path)
        if not output_file.parent.exists():
            output_file.parent.mkdir(parents=True)

        if format == "toml":
            # Since Python's standard library doesn't include a TOML writer,
            # we use JSON as a fallback and inform the user
            log.warning(
                "TOML writing is not supported in the standard library. Using JSON format instead."
            )
            with open(output_file, "w", encoding="utf-8") as f:
                json.dump(output_data, f, indent=2)
        elif format == "json":
            with open(output_file, "w", encoding="utf-8") as f:
                json.dump(output_data, f, indent=2)

        log.info(f"Saved marker configuration to {output_file}")

    def get_markers_by_level(
        self, level: Literal["major", "minor", "all"] = "all"
    ) -> Dict[str, List[str]]:
        """
        Gets all markers organized by cell type level.

        Args:
            level: Which level of cell types to include ('major', 'minor', or 'all')

        Returns:
            Dictionary mapping cell type names to marker lists
        """
        markers = {}

        for name, cell in self.CELLS.items():
            if level == "all" or cell.level == level:
                markers[name] = cell.markers

        return markers

    def get_all_markers(self) -> List[str]:
        """
        Gets a deduplicated list of all marker genes across all cell types.

        Returns:
            List of unique marker genes
        """
        all_markers = set()
        for cell in self.CELLS.values():
            all_markers.update(cell.markers)

        return list(all_markers)

    def filter_markers(self, min_genes_per_type: int = 3) -> Set[str]:
        """
        Filters out cell types with too few markers and returns the removed cell types.

        Args:
            min_genes_per_type: Minimum number of marker genes required for a cell type

        Returns:
            Set of cell type names that were removed due to insufficient markers
        """
        removed = set()

        for name, cell in list(self.CELLS.items()):
            if len(cell.markers) < min_genes_per_type:
                log.warning(f"Removing cell type '{name}' with only {len(cell.markers)} markers")

                # Remove from parent's minor list if applicable
                if cell.parent:
                    if cell in cell.parent.minor:
                        cell.parent.minor.remove(cell)

                # Remove from clusters list
                for cluster_name, cell_list in self.CLUSTERS.items():
                    if cell in cell_list:
                        cell_list.remove(cell)

                # Remove from CELLS dictionary
                del self.CELLS[name]
                removed.add(name)

        log.info(
            f"Filtered out {len(removed)} cell types with fewer than {min_genes_per_type} markers"
        )
        return removed

    def add_cell_type(
        self,
        name: str,
        markers: List[str],
        parent: Optional[str] = None,
        color: Optional[str] = None,
        metadata: Optional[Dict[str, object]] = None,
        negative_markers: Optional[List[str]] = None,
    ) -> CellType:
        """
        Adds a new cell type to the manager.

        Args:
            name: Name of the cell type
            markers: List of marker genes
            parent: Name of the parent cell type (if any)
            color: Color for visualization
            metadata: Additional metadata
            negative_markers: Markers expected to be absent

        Returns:
            The newly created CellType object

        Raises:
            KeyError: If the parent cell type is specified but not found
        """
        # Check if cell type already exists
        if name in self.CELLS:
            log.warning(f"Cell type '{name}' already exists, updating instead of creating new")
            cell_obj = self.CELLS[name]
            cell_obj.add_markers(self._process_marker_list(markers))
            cell_obj.add_negative_markers(self._process_marker_list(negative_markers or []))
            if color:
                cell_obj.color = color
            if metadata:
                cell_obj.metadata.update(metadata or {})
            return cell_obj

        # Process markers for case sensitivity
        markers = self._process_marker_list(markers)
        negative_markers = self._process_marker_list(negative_markers or [])

        # Create new cell type
        parent_obj = None
        if parent:
            if parent not in self.CELLS:
                raise KeyError(f"Parent cell type '{parent}' not found")
            parent_obj = self.CELLS[parent]

        # Determine level based on parent
        level = "minor" if parent_obj else "major"

        # Create cell type
        cell_obj = CellType(
            name=name,
            color=color,
            markers=markers,
            level=level,
            negative_markers=negative_markers,
            parent=parent_obj,
            metadata=metadata or {},
        )

        # Add to manager
        self.CELLS[name] = cell_obj

        # Add to parent if applicable
        if parent_obj:
            parent_obj.minor.append(cell_obj)
        else:
            # If no parent, add to "User-Added" cluster
            cluster_name = "User-Added"
            if cluster_name not in self.CLUSTERS:
                self.CLUSTERS[cluster_name] = []
            self.CLUSTERS[cluster_name].append(cell_obj)

        log.info(f"Added new cell type: {name} with {len(markers)} markers")
        return cell_obj

    def get_doublet_lineage_markers(self) -> Dict[str, List[str]]:
        """
        Gets a clean set of mutually exclusive lineages for doublet detection.

        This method scans the entire hierarchy and selects only the cell types
        explicitly tagged with `metadata = { doublet_lineage = true }`.

        Returns:
            Dictionary mapping cell type names to their marker lists.
        """
        lineage_markers = {}
        for name, cell in self.CELLS.items():
            if cell.metadata.get("doublet_lineage") is True:
                if cell.markers:  # Only include if it has markers
                    lineage_markers[name] = cell.markers

        # Fix for mouse genes: convert uppercase genes to title case if species is mouse
        if hasattr(self, "_source_file") and "mouse" in self._source_file.lower():
            for lineage, genes in lineage_markers.items():
                lineage_markers[lineage] = [g.title() if g.isupper() else g for g in genes]

        log.info(f"Extracted {len(lineage_markers)} dedicated lineages for doublet detection.")
        return lineage_markers

    def get_marker_table(self, *, include_negative: bool = True) -> List[Dict[str, object]]:
        """Return a flat, review-friendly marker table for all loaded entries."""
        rows: List[Dict[str, object]] = []
        for name, cell in self.CELLS.items():
            rows.append(
                {
                    "name": name,
                    "markers": list(cell.markers),
                    "negative_markers": list(cell.negative_markers) if include_negative else [],
                    "parent": cell.parent.name if cell.parent else None,
                    "level": cell.level,
                    "path": cell.get_hierarchy_path(),
                    **dict(cell.metadata),
                }
            )
        return rows

    def audit_summary(self, *, include_views: bool = True) -> Dict[str, object]:
        """Summarize loaded marker content by routing metadata and optional views."""
        by_kind = Counter(str(cell.metadata.get("kind", "missing")) for cell in self.CELLS.values())
        by_granularity = Counter(
            str(cell.metadata.get("granularity", "missing")) for cell in self.CELLS.values()
        )
        by_review_status = Counter(
            str(cell.metadata.get("review_status", "missing")) for cell in self.CELLS.values()
        )
        summary: Dict[str, object] = {
            "n_entries": len(self.CELLS),
            "n_marker_genes": len(self.get_all_markers()),
            "by_kind": dict(sorted(by_kind.items())),
            "by_granularity": dict(sorted(by_granularity.items())),
            "by_review_status": dict(sorted(by_review_status.items())),
        }
        if include_views:
            summary["views"] = {
                view: len(self.get_view(view).CELLS)
                for view in sorted(_MARKER_VIEWS)
            }
        return summary

    def validate_resource_contract(
        self,
        *,
        known_source_ids: Optional[Set[str]] = None,
    ) -> List[Dict[str, object]]:
        """
        Validate normalized marker entries against the scLucid resource contract.

        The check runs after Manager metadata inheritance/defaulting, so it tests
        what downstream callers actually consume rather than only raw TOML fields.
        """
        issues: List[Dict[str, object]] = []

        def _add_issue(name: str, issue: str, severity: str, detail: object = None) -> None:
            issues.append(
                {
                    "entry": name,
                    "issue": issue,
                    "severity": severity,
                    "detail": detail,
                }
            )

        for name, cell in self.CELLS.items():
            missing = sorted(_REQUIRED_MARKER_METADATA.difference(cell.metadata))
            if missing:
                _add_issue(name, "missing_metadata", "error", missing)

            review_status = cell.metadata.get("review_status")
            if review_status is not None and str(review_status) not in _VALID_REVIEW_STATUS:
                _add_issue(name, "invalid_review_status", "error", review_status)

            for field_name, genes in {
                "markers": cell.markers,
                "negative_markers": cell.negative_markers,
            }.items():
                invalid_genes = [
                    gene
                    for gene in genes
                    if gene != gene.strip() or not _MARKER_SYMBOL_RE.match(gene)
                ]
                if invalid_genes:
                    _add_issue(
                        name,
                        f"invalid_{field_name}",
                        "error",
                        invalid_genes,
                    )

            source_ids = cell.metadata.get("source_ids", [])
            if isinstance(source_ids, str):
                source_ids = [source_ids]
            if known_source_ids is not None:
                unknown = [source_id for source_id in source_ids if source_id not in known_source_ids]
                if unknown:
                    _add_issue(name, "unknown_source_ids", "error", unknown)

            if (
                cell.metadata.get("review_status") in {"conflict", "deprecated"}
                and cell.metadata.get("use_for_global_annotation") is True
            ):
                _add_issue(
                    name,
                    "non_default_entry_in_global_annotation",
                    "error",
                    cell.metadata.get("review_status"),
                )

        return issues

    def select_cells(self, names: Sequence[str], include_children: bool = True) -> Manager:
        """
        Build a new manager containing only selected cell types.

        Parameters
        ----------
        names : sequence of str
            Cell type names to select from this manager.
        include_children : bool
            Whether to recursively include all descendants for the selected entries.
        """
        selected = Manager.__new__(Manager)
        selected.CELLS = {}
        selected.CLUSTERS = {}
        selected.metadata = dict(getattr(self, "metadata", {}))
        selected.case_sensitive = self.case_sensitive
        selected._source_file = getattr(self, "_source_file", "selected")

        def clone_tree(cell: CellType, parent: Optional[CellType] = None) -> CellType:
            cloned = cell.copy_shallow()
            cloned.level = "minor" if parent is not None else "major"
            cloned.parent = parent
            cloned.minor = []
            selected.CELLS[cloned.name] = cloned
            for child in cell.minor:
                if include_children:
                    child_clone = clone_tree(child, parent=cloned)
                    cloned.minor.append(child_clone)
            return cloned

        for name in names:
            if name not in self.CELLS:
                continue
            original = self.CELLS[name]
            top_clone = clone_tree(original, parent=None)
            selected.CLUSTERS.setdefault(name, []).append(top_clone)

        return selected

    def select_by_metadata(
        self,
        *,
        include_children: bool = True,
        exclude: Optional[Dict[str, object]] = None,
        **criteria: object,
    ) -> Manager:
        """
        Build a new manager containing cells whose metadata matches all criteria.

        Criteria values can be scalars or iterables. When a cell metadata value is
        itself a list, any overlap with the requested value is treated as a match.
        Exclude criteria use the same matching rules and remove matching cells.
        """

        def _as_values(value: object) -> Set[str]:
            if isinstance(value, (list, tuple, set)):
                return {str(v).lower() for v in value}
            return {str(value).lower()}

        def _matches(cell: CellType) -> bool:
            for key, expected in criteria.items():
                actual = cell.metadata.get(key)
                if actual is None:
                    return False
                expected_values = _as_values(expected)
                actual_values = _as_values(actual)
                if not expected_values.intersection(actual_values):
                    return False
            return True

        def _excluded(cell: CellType) -> bool:
            if not exclude:
                return False
            for key, expected in exclude.items():
                actual = cell.metadata.get(key)
                if actual is None:
                    continue
                if _as_values(expected).intersection(_as_values(actual)):
                    return True
            return False

        return self.select_cells(
            [
                name
                for name, cell in self.CELLS.items()
                if _matches(cell) and not _excluded(cell)
            ],
            include_children=include_children,
        )

    def exclude_by_metadata(
        self,
        *,
        include_children: bool = True,
        **criteria: object,
    ) -> Manager:
        """Build a manager excluding cells whose metadata matches any criterion."""
        def _as_values(value: object) -> Set[str]:
            if isinstance(value, (list, tuple, set)):
                return {str(v).lower() for v in value}
            return {str(value).lower()}

        def _matches_any(cell: CellType) -> bool:
            for key, expected in criteria.items():
                actual = cell.metadata.get(key)
                if actual is None:
                    continue
                if _as_values(expected).intersection(_as_values(actual)):
                    return True
            return False

        return self.select_cells(
            [name for name, cell in self.CELLS.items() if not _matches_any(cell)],
            include_children=include_children,
        )

    def to_gene_sets(self, *, level: Literal["major", "minor", "all"] = "all") -> Dict[str, List[str]]:
        """Return marker lists in the simple {name: genes} format used by scoring."""
        return {
            name: list(cell.markers)
            for name, cell in self.CELLS.items()
            if (level == "all" or cell.level == level) and cell.markers
        }

    def get_view(self, view: str) -> Manager:
        """
        Return a marker-manager view for a specific workflow use case.

        Supported views are:
        - ``compartment_annotation``: broad compartment labels only
        - ``lineage_annotation``: compartment and lineage labels
        - ``subtype_annotation``: cell-type subtypes, including tissue-specific cells
        - ``global_annotation``: lineage/subtype labels, excluding state/program/tumor evidence
        - ``state_annotation``: lineage-aware cell and cancer states
        - ``program_scoring``: reusable functional programs and gene-set managers
        - ``tumor_interpretation``: cancer and malignancy-interpretation evidence
        - ``qc_artifact`` / ``artifact_annotation``: QC/artifact signatures
        - ``doublet_detection``: broad mutually exclusive doublet-lineage markers
        - ``plotting``: compact curated display markers across marker layers
        """
        if view not in _MARKER_VIEWS:
            raise ValueError(f"Unknown marker manager view '{view}'. Available: {sorted(_MARKER_VIEWS)}")

        selected: List[str] = []
        for name, cell in self.CELLS.items():
            kind = str(cell.metadata.get("kind", "")).lower()
            granularity = str(cell.metadata.get("granularity", "")).lower()
            category = str(cell.metadata.get("category", "")).lower()

            if view == "global_annotation":
                include_global = cell.metadata.get("use_for_global_annotation", True)
                if kind == "tissue_context" and cell.level == "minor" and cell.markers:
                    selected.append(name)
                    continue
                if kind in {
                    "state",
                    "functional_program",
                    "artifact",
                    "tumor_evidence",
                    "cancer_context",
                    "cancer_state",
                    "tissue_context",
                    "program_collection",
                    "state_collection",
                    "artifact_collection",
                    "cancer_hallmark",
                    "geneset",
                }:
                    continue
                if include_global is False:
                    continue
                selected.append(name)
            elif view == "compartment_annotation":
                if kind == "cell_type" and granularity == "compartment":
                    selected.append(name)
            elif view == "lineage_annotation":
                if kind == "cell_type" and granularity in {"compartment", "lineage"}:
                    selected.append(name)
            elif view == "subtype_annotation":
                if kind == "tissue_context" and cell.level == "minor" and cell.markers:
                    selected.append(name)
                elif (
                    kind == "cell_type"
                    and granularity in {"subtype", "tissue_subtype"}
                    and cell.metadata.get("use_for_global_annotation", True) is not False
                    and str(cell.metadata.get("scope", "")).lower() != "tumor_context"
                ):
                    selected.append(name)
            elif view == "state_annotation":
                if kind in {"state", "cancer_state"}:
                    selected.append(name)
            elif view == "program_scoring":
                if kind in {"functional_program", "geneset", "cancer_hallmark"}:
                    selected.append(name)
            elif view == "tumor_interpretation":
                if kind.endswith("_collection"):
                    continue
                if (
                    kind
                    in {
                        "tumor_evidence",
                        "cancer",
                        "cancer_context",
                        "cancer_state",
                        "cancer_hallmark",
                        "functional_program",
                    }
                    or cell.metadata.get("use_for_malignancy_interpretation") is True
                ):
                    selected.append(name)
            elif view in {"qc_artifact", "artifact_qc", "artifact_annotation"}:
                if kind == "artifact" or (
                    category in {"artifact_qc", "quality", "qc"}
                    and not kind.endswith("_collection")
                ):
                    selected.append(name)
            elif view == "doublet_detection":
                if cell.metadata.get("doublet_lineage") is True and cell.markers:
                    selected.append(name)
            elif view == "plotting":
                if not cell.markers or kind.endswith("_collection"):
                    continue
                if cell.metadata.get("use_for_plotting") is False:
                    continue
                if cell.metadata.get("marker_role") == "negative_control":
                    continue
                if kind in {
                    "cell_type",
                    "state",
                    "artifact",
                    "functional_program",
                    "tumor_evidence",
                    "cancer_context",
                    "cancer_state",
                    "tissue_context",
                }:
                    selected.append(name)

        return self.select_cells(selected, include_children=False)


# =============================================================================
# Gene-set resources as Manager instances
# =============================================================================


def load_marker_aliases() -> Dict[str, Dict[str, object]]:
    """Load canonical label and display gene aliases from the alias resource."""
    try:
        path = _get_marker_path("aliases")
    except FileNotFoundError:
        path = Path(__file__).parent.parent / "resources" / "marker_aliases.toml"
        if not path.is_file():
            raise

    data = _load_marker_file(path)
    label_to_canonical: Dict[str, str] = {}
    canonical_to_aliases: Dict[str, List[str]] = {}
    for item in data.get("label_aliases", []):
        canonical = str(item.get("canonical", "")).strip()
        aliases = [str(alias).strip() for alias in item.get("aliases", []) if str(alias).strip()]
        if not canonical:
            continue
        canonical_to_aliases[canonical] = aliases
        label_to_canonical[canonical.lower()] = canonical
        for alias in aliases:
            label_to_canonical[alias.lower()] = canonical

    gene_display_aliases = {
        str(item.get("symbol", "")).strip(): [
            str(alias).strip()
            for alias in item.get("display_aliases", [])
            if str(alias).strip()
        ]
        for item in data.get("gene_aliases", [])
        if str(item.get("symbol", "")).strip()
    }

    return {
        "metadata": data.get("metadata", {}),
        "label_to_canonical": label_to_canonical,
        "canonical_to_aliases": canonical_to_aliases,
        "gene_display_aliases": gene_display_aliases,
    }


def canonicalize_marker_label(label: str) -> str:
    """Map a paper/user marker label alias to the registry canonical label."""
    aliases = load_marker_aliases()
    return str(aliases["label_to_canonical"].get(label.strip().lower(), label))


def get_marker_aliases(label: str) -> List[str]:
    """Return known aliases for a canonical marker label."""
    aliases = load_marker_aliases()
    canonical = canonicalize_marker_label(label)
    return list(aliases["canonical_to_aliases"].get(canonical, []))


def get_gene_display_aliases(symbol: str) -> List[str]:
    """Return display-only aliases for a gene symbol without using them as markers."""
    aliases = load_marker_aliases()
    return list(aliases["gene_display_aliases"].get(symbol.strip(), []))


def _extract_genesets(data: dict) -> Dict[str, List[str]]:
    """Extract gene lists from supported JSON gene-set resource shapes."""
    genesets: Dict[str, List[str]] = {}
    for key, value in data.items():
        if str(key).startswith("_"):
            continue
        if isinstance(value, list):
            genesets[str(key)] = [g for g in value if isinstance(g, str)]
        elif isinstance(value, dict) and "genes" in value:
            genesets[str(key)] = [g for g in value["genes"] if isinstance(g, str)]
    return genesets


def _extract_geneset_metadata(data: dict) -> Dict[str, Dict[str, object]]:
    """Extract per-gene-set metadata from supported JSON gene-set resource shapes."""
    metadata: Dict[str, Dict[str, object]] = {}
    default_entry_metadata = (
        dict(data.get("_default_entry_metadata", {}))
        if isinstance(data.get("_default_entry_metadata"), dict)
        else {}
    )
    categories = data.get("_categories", {}) if isinstance(data.get("_categories"), dict) else {}
    for category_name, signatures in categories.items():
        if not isinstance(signatures, list):
            continue
        for signature in signatures:
            metadata.setdefault(str(signature), dict(default_entry_metadata))["category"] = str(category_name)

    for key, value in data.items():
        if str(key).startswith("_") or not isinstance(value, dict):
            continue
        metadata.setdefault(str(key), dict(default_entry_metadata))
        entry_meta = {
            meta_key: meta_value
            for meta_key, meta_value in value.items()
            if meta_key not in {"genes", "metadata"}
        }
        nested_meta = value.get("metadata")
        if isinstance(nested_meta, dict):
            entry_meta.update(nested_meta)
        if entry_meta:
            metadata.setdefault(str(key), {}).update(entry_meta)
    return metadata


def _extract_functional_programs_from_registry(data: dict) -> Dict[str, List[str]]:
    """Extract functional programs from a unified marker registry TOML tree."""
    genesets: Dict[str, List[str]] = {}

    def _walk(node: Any) -> None:
        if isinstance(node, dict):
            for key, value in node.items():
                if key in {"metadata", "_metadata"}:
                    continue
                _walk(value)
        elif isinstance(node, list):
            for item in node:
                if not isinstance(item, dict):
                    continue
                metadata = item.get("metadata", {}) or {}
                if metadata.get("kind") == "functional_program":
                    name = str(item.get("name", ""))
                    genes = [g for g in item.get("markers", []) if isinstance(g, str)]
                    if name and genes:
                        genesets[name] = genes
                _walk(item.get("minor", []))

    _walk(data)
    return genesets


def _load_gene_set_payload(
    species: str,
    name: str,
) -> Tuple[Dict[str, List[str]], Dict[str, Dict[str, object]]]:
    """Load a JSON/registry gene-set payload with per-signature metadata."""
    species = species.lower()
    if name == "functional_signatures":
        registry_path = _get_marker_path(f"registry_{species}")
        registry_data = _load_marker_file(registry_path)
        genesets = _extract_functional_programs_from_registry(registry_data)
        if genesets:
            return genesets, {}

    file_patterns = [
        f"marker_{name}.json",
        f"genesets_{name}.json",
        f"{name}_genes.json",
        f"{name}.json",
    ]

    for pattern in file_patterns:
        dev_resource_path = Path(__file__).parent.parent / "resources" / pattern
        if dev_resource_path.is_file():
            with open(dev_resource_path, encoding="utf-8") as f:
                data = json.load(f)
            payload = data.get(species, data) if isinstance(data, dict) else data
            if not isinstance(payload, dict):
                return {}, {}
            return _extract_genesets(payload), _extract_geneset_metadata(payload)

    for pattern in file_patterns:
        try:
            resource_path = resources.files("scLucid").joinpath(f"resources/{pattern}")
            if not resource_path.is_file():
                continue
            with open(resource_path, encoding="utf-8") as f:
                data = json.load(f)
            payload = data.get(species, data) if isinstance(data, dict) else data
            if not isinstance(payload, dict):
                return {}, {}
            return _extract_genesets(payload), _extract_geneset_metadata(payload)
        except (ImportError, ModuleNotFoundError, FileNotFoundError):
            continue

    raise FileNotFoundError(f"Gene-set resource '{name}' not found in resources")


def load_gene_sets(
    species: str = "human",
    name: str = "functional_signatures",
) -> Dict[str, List[str]]:
    """Load a built-in gene-set resource as a simple ``{signature: genes}`` mapping."""
    genesets, _ = _load_gene_set_payload(species=species, name=name)
    return genesets


def load_gene_set_manager(
    species: str = "human",
    name: str = "functional_signatures",
    *,
    case_sensitive: bool = True,
    kind: str = "functional_program",
    category: Optional[str] = None,
    resolve_aliases: bool = False,
) -> Manager:
    """Load a gene-set JSON resource into the unified marker ``Manager``.

    By default, preserve published gene symbols. With ``resolve_aliases=True``,
    apply only the resource's explicit ``symbol_aliases`` mapping, then
    deduplicate using the manager case policy. The original and resolved lists
    and applied mapping are retained in each affected entry's
    ``symbol_resolution`` metadata. This does not rename expression features;
    use it only when the expression matrix uses the target symbols.
    """
    species = species.lower()
    genesets, geneset_metadata = _load_gene_set_payload(species=species, name=name)

    mgr = Manager.__new__(Manager)
    mgr.CELLS = {}
    mgr.CLUSTERS = {}
    mgr.metadata = {"source": name, "species": species, "kind": kind}
    mgr.case_sensitive = case_sensitive
    mgr._source_file = name
    cluster = "Functional programs" if kind == "functional_program" else name
    mgr.CLUSTERS[cluster] = []

    for sig_name, genes in genesets.items():
        sig_metadata = dict(geneset_metadata.get(sig_name, {}))
        sig_category = category or sig_metadata.pop("category", None)
        metadata: Dict[str, object] = {
            "kind": kind,
            "granularity": "program",
            "source": name,
            "scope": "all",
            "review_status": "needs_review",
            "use_for_global_annotation": False,
            "use_for_state_annotation": kind == "functional_program",
            "use_for_malignancy_interpretation": name
            in {"cancer_hallmarks", "cancer_signatures"},
        }
        if sig_category:
            metadata["category"] = sig_category
        metadata.update(sig_metadata)
        original_genes = list(genes)
        aliases = sig_metadata.get("symbol_aliases", {}) if resolve_aliases else {}
        if aliases:
            genes = [aliases.get(gene, gene) for gene in genes]
        markers = mgr._process_marker_list(genes)
        if aliases:
            metadata["symbol_resolution"] = {
                "original_genes": original_genes,
                "resolved_genes": markers.copy(),
                "applied_aliases": {
                    gene: aliases[gene] for gene in original_genes if gene in aliases
                },
                "case_sensitive": case_sensitive,
            }
        cell = CellType(
            name=sig_name,
            color=None,
            markers=markers,
            level="major",
            metadata=metadata,
        )
        mgr.CELLS[sig_name] = cell
        mgr.CLUSTERS[cluster].append(cell)
    return mgr


def _get_cancer_markers(species: str = "human") -> Dict[str, Dict[str, List[str]]]:
    """
    Load cancer-type specific markers from resources.

    Args:
        species: Species identifier

    Returns:
        Dictionary mapping cancer types to marker information
    """
    try:
        data = _load_marker_file(_get_marker_path(f"tumor_{species}"))

        cancer_markers = {}
        for category, definitions in data.items():
            if category in {"metadata", "_metadata"} or not isinstance(definitions, list):
                continue
            for cancer_def in definitions:
                name = cancer_def.get("name", "")
                cancer_markers[name] = {
                    "markers": cancer_def.get("markers", []),
                    "color": cancer_def.get("color"),
                    "description": cancer_def.get("description", ""),
                }
                # Add subtypes if present
                if "minor" in cancer_def:
                    for subtype in cancer_def["minor"]:
                        subtype_name = subtype.get("name", "")
                        cancer_markers[f"{name}_{subtype_name}"] = {
                            "markers": subtype.get("markers", []),
                            "color": subtype.get("color"),
                            "description": subtype.get("description", ""),
                        }

        return cancer_markers
    except (ModuleNotFoundError, FileNotFoundError) as e:
        log.warning(f"Could not load cancer markers: {e}")
        return {}


def get_marker_manager(
    species: str,
    tissue: Optional[str] = None,
    states: Optional[List[str]] = None,
    cancer_type: Optional[str] = None,
    case_sensitive: bool = True,
    view: Optional[str] = None,
    include_functional: bool = False,
    gene_sets: Optional[List[str]] = None,
) -> Manager:
    """
    Factory function to build a Manager by combining base, tissue, state, and cancer markers.

    This function creates a comprehensive marker manager by layering tissue-specific,
        state/program markers, tissue markers, and tumor-context markers on top of the
        unified registry for a species.

    Args:
        species: The species ('human', 'mouse', etc.)
        tissue: The tissue name, corresponding to a top-level key in marker_tissue_*.
        states: A list of cell states or programs available in marker_registry_*.
        cancer_type: Cancer type name, corresponding to a top-level key in marker_tumor_*.
        case_sensitive: Whether gene names should be case-sensitive
        view: Optional workflow-specific view to return
        include_functional: Include functional programs from marker_registry_*.
        gene_sets: Additional genesets_* JSON resources to merge as marker entries

    Returns:
        A fully configured and combined Manager instance

    Raises:
        ValueError: If the species is not recognized
    """
    # Validate species
    species = species.lower()
    if species not in KNOWN_SPECIES:
        log.warning(f"Species '{species}' not in known list: {KNOWN_SPECIES}")

    log.info(
        f"Building marker manager for species: {species}, tissue: {tissue}, "
        f"states: {states}, view: {view}"
    )

    try:
        mgr = Manager(f"registry_{species}", case_sensitive=case_sensitive)
        log.info(f"Loaded unified marker registry for {species}")

        # Add tissue-specific markers if specified
        if tissue:
            try:
                mgr_tissue = Manager(
                    f"tissue_{species}",
                    root_key=tissue,
                    case_sensitive=case_sensitive,
                )
                mgr.merge_from(mgr_tissue)
                log.info(f"Merged tissue-specific markers for '{tissue}'")
            except (FileNotFoundError, KeyError) as e:
                log.warning(f"Could not load tissue-specific markers for '{tissue}': {str(e)}")

        # Add cell state markers if specified
        if states:
            try:
                mgr_states_all = Manager(f"registry_{species}", case_sensitive=case_sensitive)
                requested_state_names = [canonicalize_marker_label(state_name) for state_name in states]
                found_states = [
                    state_name
                    for state_name in requested_state_names
                    if state_name in mgr_states_all.CELLS
                ]
                missing_states = [
                    state_name
                    for state_name in requested_state_names
                    if state_name not in mgr_states_all.CELLS
                ]

                for state_name in missing_states:
                    log.warning(f"State/program '{state_name}' not found in marker registry")

                if found_states:
                    temp_mgr = mgr_states_all.select_cells(found_states, include_children=True)
                    mgr.merge_from(temp_mgr)
                    for state_name in found_states:
                        log.info(f"Merged cell state markers for '{state_name}'")

                if not found_states and states:
                    log.warning(f"None of the requested states {states} were found")

            except FileNotFoundError as e:
                log.warning(f"Could not load cell state markers: {str(e)}")

        # Add tumor-context markers when a cancer type or tumor interpretation
        # view is requested. Cancer-type hints are selected by entry name instead
        # of root key so marker_tumor_* can keep stable semantic sections such as
        # epithelial_support, malignancy_program, and tumor_type_hint.
        if cancer_type or view == "tumor_interpretation":
            try:
                mgr_cancer_all = Manager(f"tumor_{species}", case_sensitive=case_sensitive)
                if cancer_type:
                    selected_names = []
                    selected_names.extend(
                        name
                        for name, cell in mgr_cancer_all.CELLS.items()
                        if cell.metadata.get("granularity")
                        in {
                            "epithelial_support",
                            "reference_anchor",
                            "program",
                            "state",
                            "evidence",
                        }
                    )
                    if cancer_type in mgr_cancer_all.CELLS:
                        selected_names.append(cancer_type)
                    else:
                        matched = [
                            name
                            for name in mgr_cancer_all.CELLS
                            if name.lower() == cancer_type.lower()
                        ]
                        selected_names.extend(matched)
                    if not any(name.lower() == cancer_type.lower() for name in selected_names):
                        log.warning(f"Cancer type '{cancer_type}' not found in tumor marker resource")
                    if selected_names:
                        mgr.merge_from(
                            mgr_cancer_all.select_cells(
                                list(dict.fromkeys(selected_names)),
                                include_children=True,
                            )
                        )
                        log.info(f"Merged tumor markers for '{cancer_type}'")
                else:
                    mgr.merge_from(mgr_cancer_all)
                    log.info("Merged all tumor interpretation markers")
            except FileNotFoundError as e:
                log.warning(f"Could not load cancer markers for '{cancer_type}': {str(e)}")

        registry_has_functional = any(
            cell.metadata.get("kind") == "functional_program" for cell in mgr.CELLS.values()
        )
        should_load_functional = (
            not registry_has_functional
            and (
                include_functional
                or view
                in {
                    "state_annotation",
                    "program_scoring",
                    "tumor_interpretation",
                }
            )
        )
        if should_load_functional:
            try:
                mgr.merge_from(
                    load_gene_set_manager(
                        species=species,
                        name="functional_signatures",
                        case_sensitive=case_sensitive,
                        kind="functional_program",
                    )
                )
                log.info("Merged functional signature programs")
            except FileNotFoundError as e:
                log.warning(f"Could not load functional signatures: {str(e)}")

        gene_set_names = list(gene_sets or [])
        if view == "program_scoring":
            gene_set_names.extend(["cancer_signatures", "cancer_hallmarks"])

        for gene_set_name in dict.fromkeys(gene_set_names):
            try:
                mgr.merge_from(
                    load_gene_set_manager(
                        species=species,
                        name=gene_set_name,
                        case_sensitive=case_sensitive,
                        kind="geneset",
                    )
                )
                log.info(f"Merged gene-set resource '{gene_set_name}'")
            except FileNotFoundError as e:
                log.warning(f"Could not load gene-set resource '{gene_set_name}': {str(e)}")

        if view:
            result = mgr.get_view(view)
            if view == "state_annotation" and include_functional:
                result.merge_from(mgr.get_view("program_scoring"))
        else:
            result = mgr.get_view("global_annotation")
            if states:
                selected_states = [
                    canonicalize_marker_label(state)
                    for state in states
                    if canonicalize_marker_label(state) in mgr.CELLS
                ]
                if selected_states:
                    result.merge_from(mgr.select_cells(selected_states, include_children=True))
            if include_functional:
                result.merge_from(mgr.get_view("program_scoring"))

        log.info(f"Manager built successfully with {len(result.CELLS)} cell types")
        return result

    except Exception as e:
        log.error(f"Error building marker manager: {str(e)}")
        raise
