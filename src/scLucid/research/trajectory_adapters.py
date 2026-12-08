"""Actual R trajectory methods with typed artifacts and external backend identity."""


def _monocle_environment(parameters):
    from ..tools.trajectory._runtime import trajectory_backend_environment
    from ..tools.trajectory.monocle3 import _PACKAGES

    return trajectory_backend_environment(rscript=parameters["rscript"], packages=_PACKAGES)


def _slingshot_environment(parameters):
    from ..tools.trajectory._runtime import trajectory_backend_environment

    return trajectory_backend_environment(
        rscript=parameters["rscript"], packages=("slingshot", "jsonlite", "igraph", "Matrix")
    )


def _common(parameters, provenance):
    for name in [*provenance, "rscript", "sample_key", "unit_key"]:
        if not isinstance(parameters[name], str) or not parameters[name].strip():
            raise ValueError(f"Declare nonempty {name}")
    if parameters["sample_key"] == parameters["unit_key"]:
        raise ValueError("sample_key and unit_key must be distinct")
    for name in ["random_state"]:
        if type(parameters[name]) is not int or not 0 <= parameters[name] <= 2**31 - 1:
            raise ValueError("random_state must be a nonnegative R integer seed")


def _ids(values, name, *, empty=False):
    if (
        not isinstance(values, list)
        or (not values and not empty)
        or any(not isinstance(v, str) or not v.strip() for v in values)
        or len(set(values)) != len(values)
    ):
        raise ValueError(f"Declare unique explicit {name}")


def _validate_monocle(parameters):
    from ..tools.trajectory.monocle3 import validate_monocle3_config

    _common(parameters, ["expression_provenance", "root_provenance", "population_provenance"])
    for name in ["genes", "root_cells"]:
        _ids(parameters[name], name)
    layer = parameters["expression_layer"]
    if layer is not None and (not isinstance(layer, str) or not layer.strip()):
        raise ValueError("expression_layer must be an explicit layer name or None for X")
    validate_monocle3_config(parameters["config"])


def _validate_slingshot(parameters):
    from ..tools.trajectory.slingshot import validate_slingshot_config

    _common(
        parameters,
        [
            "representation_provenance",
            "cluster_provenance",
            "root_provenance",
            "population_provenance",
        ],
    )
    for name in ["coordinate_columns", "root_region_cells"]:
        _ids(parameters[name], name)
    _ids(parameters["end_clusters"], "end_clusters", empty=True)
    for name in ["cell_id", "cluster_key", "start_cluster"]:
        if not isinstance(parameters[name], str) or not parameters[name].strip():
            raise ValueError(f"Declare nonempty {name}")
    fields = [parameters[n] for n in ["cell_id", "cluster_key", "sample_key", "unit_key"]]
    if len(set(fields)) != len(fields):
        raise ValueError("Identity/cluster/sample/unit columns must be distinct")
    validate_slingshot_config(parameters["config"])


def _monocle3(
    data,
    *,
    expression_layer,
    genes,
    root_cells,
    sample_key,
    unit_key,
    expression_provenance,
    root_provenance,
    population_provenance,
    config,
    random_state,
    rscript,
    _output_root,
    timeout=600,
):
    from ..tools.trajectory.monocle3 import run_monocle3_trajectory

    result = run_monocle3_trajectory(
        data,
        layer=expression_layer,
        genes=genes,
        root_cells=root_cells,
        sample_key=sample_key,
        unit_key=unit_key,
        expression_provenance=expression_provenance,
        root_provenance=root_provenance,
        population_provenance=population_provenance,
        config=config,
        random_state=random_state,
        rscript=rscript,
        timeout=timeout,
        output_dir=_output_root / "model",
    )
    return {
        "model": result["run_dir"],
        **{
            name: result[name]
            for name in (
                "cells",
                "embedding",
                "nodes",
                "edges",
                "projected_edges",
                "roots",
                "coverage",
                "audit",
            )
        },
    }


def _slingshot(
    embedding,
    metadata,
    *,
    cell_id,
    coordinate_columns,
    cluster_key,
    sample_key,
    unit_key,
    root_region_cells,
    start_cluster,
    end_clusters,
    representation_provenance,
    cluster_provenance,
    root_provenance,
    population_provenance,
    config,
    random_state,
    rscript,
    _output_root,
    timeout=600,
):
    from ..tools.trajectory.slingshot import run_slingshot_trajectory

    result = run_slingshot_trajectory(
        embedding,
        metadata,
        cell_id=cell_id,
        coordinate_columns=coordinate_columns,
        cluster_key=cluster_key,
        sample_key=sample_key,
        unit_key=unit_key,
        root_region_cells=root_region_cells,
        start_cluster=start_cluster,
        end_clusters=end_clusters,
        representation_provenance=representation_provenance,
        cluster_provenance=cluster_provenance,
        root_provenance=root_provenance,
        population_provenance=population_provenance,
        config=config,
        random_state=random_state,
        rscript=rscript,
        timeout=timeout,
        output_dir=_output_root / "model",
    )
    return {
        "model": result["run_dir"],
        **{
            name: result[name]
            for name in (
                "cells",
                "embedding",
                "cell_lineage",
                "lineage_paths",
                "curve_geometry",
                "mst_edges",
                "coverage",
                "audit",
            )
        },
    }


def trajectory_adapters(builder):
    limits = [
        "Exploratory geometry, not elapsed time, measured lineage, observed transition or patient-level inference.",
        "Successful execution and cross-method agreement do not establish trajectory existence or accuracy.",
    ]
    return {
        "monocle3_trajectory": builder(
            ["Q09"],
            {"data": "h5ad"},
            {
                "model": "trajectory_run",
                "cells": "table",
                "embedding": "table",
                "nodes": "table",
                "edges": "table",
                "projected_edges": "table",
                "coverage": "table",
                "roots": "json",
                "audit": "json",
            },
            _monocle3,
            [
                *limits,
                "Root cells map to principal nodes and effective cell anchors; unreachable cells remain missing.",
            ],
            uses_workspace=True,
            parameter_validator=_validate_monocle,
            environment_probe=_monocle_environment,
        ),
        "slingshot_trajectory": builder(
            ["Q09"],
            {"embedding": "table", "metadata": "table"},
            {
                "model": "trajectory_run",
                "cells": "table",
                "embedding": "table",
                "cell_lineage": "table",
                "lineage_paths": "table",
                "curve_geometry": "table",
                "mst_edges": "table",
                "coverage": "table",
                "audit": "json",
            },
            _slingshot,
            [
                *limits,
                "Cluster-level start constraints differ from Monocle3 roots; native convergence status is not exposed.",
            ],
            uses_workspace=True,
            parameter_validator=_validate_slingshot,
            environment_probe=_slingshot_environment,
        ),
    }
