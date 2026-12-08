"""Real small LIANA computations and strict sample/resource handoff contracts."""

from copy import deepcopy

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse


def inputs():
    values = np.ones((18, 7), dtype=float)
    values[:8, :4] = [8, 2, 1, 0.5]
    values[8:16, :4] = [1, 0.5, 7, 3]
    values[:, 4:6] = 0
    values[0, 4] = 2
    data = ad.AnnData(
        sparse.csr_matrix(values),
        obs=pd.DataFrame(
            {
                "sample": ["s1"] * 18,
                "patient": ["p1"] * 18,
                "type": ["A"] * 8 + ["B"] * 8 + ["Rare"] * 2,
            },
            index=[f"c{i}" for i in range(18)],
        ),
        var=pd.DataFrame(index=["L1", "L2", "R1", "R2", "Llow", "Zero", "House"]),
    )
    data.layers["selected"] = data.X.copy()
    data.raw = data.copy()
    data.obsm["spatial"] = np.arange(36).reshape(18, 2)
    data.uns["existing"] = {"nested": ["untouched"]}
    resource = pd.DataFrame(
        {
            "ligand": ["L1", "L1_L2", "Llow", "Zero", "L1_Missing"],
            "receptor": ["R1", "R1_R2", "R1", "R1", "R1"],
        }
    )
    samples = pd.DataFrame(
        {
            "sample_id": ["s1", "empty", "missing"],
            "unit_id": ["p1", "p1", "p2"],
            "status": ["observed", "observed", "missing"],
        }
    )
    return data, resource, samples


def options(method="cellphonedb", **changes):
    return (
        dict(
            method=method,
            sample_key="sample",
            unit_key="patient",
            groupby="type",
            layer="selected",
            populations=["A", "B", "Rare", "Absent"],
            pairs=[
                {"source": "A", "target": "B"},
                {"source": "A", "target": "Absent"},
                {"source": "Rare", "target": "B"},
            ],
            expr_prop=0.2,
            min_cells=5,
            n_permutations=9 if method == "cellphonedb" else 0,
            random_state=123,
            expression_provenance={
                "definition": "synthetic measured expression",
                "normalization": "fixed synthetic values",
                "scale": "log1p",
                "species": "synthetic",
                "gene_namespace": "synthetic",
            },
            resource_provenance={
                "resource_id": "fixed-fixture",
                "version": "1",
                "source": "declared synthetic complexes",
                "species": "synthetic",
                "gene_namespace": "synthetic",
            },
        )
        | changes
    )


def run(*args, **kwargs):
    from scLucid.tools.liana import run_liana_sample_interactions

    return run_liana_sample_interactions(*args, **kwargs)


@pytest.mark.parametrize(
    "method,expected_simple,expected_complex",
    [
        ("cellphonedb", 7.5, 2.5),
        ("connectome", 56.0, 6.0),
    ],
)
def test_real_methods_complete_denominator_complex_oracle_and_input_ownership(
    method, expected_simple, expected_complex
):
    data, resource, samples = inputs()
    before, resource_before, samples_before = data.copy(), resource.copy(), samples.copy()
    result = run(data, resource, samples, **options(method))
    assert set(result) == {"table", "native", "samples", "units", "resource", "audit"}
    table = result["table"]
    assert len(table) == 3 * 3 * 5
    assert table.observation_id.is_unique
    subset = table.query("sample_id == 's1' and source == 'A' and target == 'B'").set_index(
        "ligand"
    )
    assert subset.loc["L1", "score"] == expected_simple
    assert subset.loc["L1_L2", "score"] == expected_complex
    assert subset.loc["L1_L2", "eligible"]
    assert subset.loc["Llow", "status"] == "low_expression"
    assert subset.loc["Zero", "status"] == "unexpressed_subunit"
    assert subset.loc["L1_Missing", "status"] == "missing_subunit"
    assert subset.loc[["Llow", "Zero", "L1_Missing"], "score"].isna().all()
    assert set(table.query("sample_id == 'empty'").status) == {"empty_sample"}
    assert set(table.query("sample_id == 'missing'").status) == {"missing_sample"}
    assert set(table.query("sample_id == 's1' and target == 'Absent'").status) == {"missing_group"}
    assert set(table.query("sample_id == 's1' and source == 'Rare'").status) == {
        "insufficient_cells"
    }
    assert result["samples"].n_cells.tolist() == [18, 0, 0]
    assert len(result["units"]) == 2 * 3 * 5
    assert result["units"].query("unit_id == 'p1'").n_samples_expected.eq(2).all()
    assert result["units"].query("unit_id == 'p2'").n_samples_evaluable.eq(0).all()
    assert set(result["native"].source) == {"A", "B"}
    assert set(result["native"].target) == {"A", "B"}
    assert result["audit"]["scientific_validation"] == "NOT_EVALUATED"
    assert result["audit"]["native_parameters"]["return_all_lrs"] is False
    assert result["audit"]["native_parameters"]["spatial_key"] is None
    assert result["audit"]["native_parameters"]["groupby_pairs"] is None
    pd.testing.assert_frame_equal(data.obs, before.obs)
    pd.testing.assert_frame_equal(data.var, before.var)
    pd.testing.assert_frame_equal(resource, resource_before)
    pd.testing.assert_frame_equal(samples, samples_before)
    assert (data.X != before.X).nnz == 0
    assert (data.layers["selected"] != before.layers["selected"]).nnz == 0
    assert data.uns == before.uns
    np.testing.assert_array_equal(data.obsm["spatial"], before.obsm["spatial"])


def test_source_selection_and_observation_ids_are_shared_across_methods():
    data, resource, samples = inputs()
    data.X.data *= 2
    layer = run(data, resource, samples, **options())
    x = run(data, resource, samples, **options(layer=None))
    other = run(data, resource, samples, **options("connectome"))
    assert layer["table"].observation_id.tolist() == other["table"].observation_id.tolist()
    assert x["table"].score.iloc[0] == layer["table"].score.iloc[0] * 2
    assert layer["audit"]["expression_source"] == "layers/selected"
    assert x["audit"]["expression_source"] == "X"


def test_explicit_sparse_zeros_do_not_count_as_expressing_cells():
    data, resource, samples = inputs()
    dense = data.layers["selected"].toarray()
    rows, cols = np.indices(dense.shape)
    explicit = sparse.csr_matrix((dense.ravel(), (rows.ravel(), cols.ravel())), shape=dense.shape)
    data.layers["selected"] = explicit
    result = run(data, resource, samples, **options())
    low = (
        result["table"]
        .query("sample_id == 's1' and source == 'A' and target == 'B' and ligand == 'Llow'")
        .iloc[0]
    )
    assert low.ligand_min_fraction == 1 / 8
    assert low.status == "low_expression"
    assert data.layers["selected"].nnz == dense.size


def test_all_measured_genes_and_all_eligible_groups_are_native_background(monkeypatch):
    import liana as li

    data, resource, samples = inputs()
    data.obs.loc[data.obs.type == "Rare", "type"] = "B"
    data.obs.loc[data.obs_names[:5], "type"] = "C"
    captured = []
    original = li.mt.cellphonedb.__class__.__call__

    def spy(self, staged, **kwargs):
        captured.append((staged.copy(), deepcopy(kwargs)))
        return original(self, staged, **kwargs)

    monkeypatch.setattr(li.mt.cellphonedb.__class__, "__call__", spy)
    run(
        data,
        resource,
        samples,
        **options(populations=["A", "B", "C", "Rare", "Absent"], min_cells=2),
    )
    assert len(captured) == 1
    staged, kwargs = captured[0]
    assert staged.var_names.tolist() == data.var_names.tolist()
    assert set(staged.obs.type) == {"A", "B", "C"}
    assert kwargs["groupby_pairs"] is None
    assert kwargs["n_jobs"] == 1
    assert kwargs["inplace"] is False
    assert kwargs["use_raw"] is False


@pytest.mark.parametrize(
    "change",
    [
        {"method": "cellchat"},
        {"layer": "missing"},
        {"expr_prop": True},
        {"min_cells": 1},
        {"min_cells": 2.5},
        {"random_state": -1},
        {"n_permutations": 0},
        {"n_permutations": True},
        {"populations": ["A", "A"]},
        {"pairs": [{"source": "A", "target": "Unknown"}]},
    ],
)
def test_invalid_parameters_fail_without_mutation(change):
    data, resource, samples = inputs()
    before = data.copy()
    with pytest.raises((ValueError, KeyError)):
        run(data, resource, samples, **options(**change))
    pd.testing.assert_frame_equal(data.obs, before.obs)
    assert data.uns == before.uns


@pytest.mark.parametrize(
    "problem",
    [
        "unknown_sample",
        "wrong_unit",
        "missing_has_cells",
        "duplicate_sample",
        "numeric_group",
        "complex_empty",
        "complex_repeat",
        "resource_duplicate",
        "negative",
        "infinite",
    ],
)
def test_invalid_global_identity_or_expression_is_atomic(problem):
    data, resource, samples = inputs()
    if problem == "unknown_sample":
        data.obs.loc["c0", "sample"] = "unknown"
    elif problem == "wrong_unit":
        data.obs.loc["c0", "patient"] = "wrong"
    elif problem == "missing_has_cells":
        samples.loc[0, "status"] = "missing"
    elif problem == "duplicate_sample":
        samples.loc[1, "sample_id"] = "s1"
    elif problem == "numeric_group":
        data.obs.loc["c0", "type"] = 7
    elif problem == "complex_empty":
        resource.loc[0, "ligand"] = "L1__L2"
    elif problem == "complex_repeat":
        resource.loc[0, "ligand"] = "L1_L1"
    elif problem == "resource_duplicate":
        resource.loc[1] = resource.loc[0]
    elif problem == "negative":
        data.layers["selected"].data[0] = -1
    elif problem == "infinite":
        data.layers["selected"].data[0] = np.inf
    before = deepcopy(data.uns)
    with pytest.raises(ValueError):
        run(data, resource, samples, **options())
    assert data.uns == before


def test_no_possible_rows_and_one_group_are_expected_na_not_backend_failure(monkeypatch):
    import liana as li

    def forbidden(*args, **kwargs):
        raise AssertionError("No backend computation expected")

    monkeypatch.setattr(li.mt.cellphonedb.__class__, "__call__", forbidden)
    data, resource, samples = inputs()
    result = run(
        data,
        resource.assign(ligand=[f"Missing{i}" for i in range(len(resource))]),
        samples,
        **options(),
    )
    assert result["table"].score.isna().all()
    assert result["native"].empty
    data.obs["type"] = "A"
    result = run(data, resource, samples, **options())
    assert set(result["table"].query("sample_id == 's1'").status) == {"insufficient_groups"}


def test_backend_failure_and_invalid_returned_identity_fail_visibly(monkeypatch):
    import liana as li

    data, resource, samples = inputs()
    before = data.copy()

    def fail(*args, **kwargs):
        raise RuntimeError("native sentinel failure")

    monkeypatch.setattr(li.mt.cellphonedb.__class__, "__call__", fail)
    with pytest.raises(RuntimeError, match="native sentinel failure"):
        run(data, resource, samples, **options())
    pd.testing.assert_frame_equal(data.obs, before.obs)
    assert data.uns == before.uns


def test_environment_probe_pins_installed_source_and_versions():
    from scLucid.tools.liana import probe_liana_environment

    result = probe_liana_environment(options())
    assert len(result["source_tree_sha256"]) == 64
    assert result["versions"]["liana"]
    assert result["versions"]["scanpy"]
    assert result["versions"]["numba"]


def test_direct_audit_binds_aligned_group_assignments():
    data, resource, samples = inputs()
    first = run(data, resource, samples, **options("connectome"))
    data.obs["type"] = data.obs.type.replace({"A": "B", "B": "A"})
    second = run(data, resource, samples, **options("connectome"))
    assert first["table"].score.iloc[0] == 56
    assert second["table"].score.iloc[0] == 1
    assert first["audit"]["obs_metadata_sha256"] != second["audit"]["obs_metadata_sha256"]


@pytest.mark.parametrize("value", [1e-50, 1e40])
def test_native_float32_loss_rejected_and_original_preserved(value):
    data, resource, samples = inputs()
    data.layers["selected"].data[0] = value
    before = data.layers["selected"].copy()
    with pytest.raises(ValueError, match="float32"):
        run(data, resource, samples, **options())
    assert (data.layers["selected"] != before).nnz == 0


@pytest.mark.parametrize(
    "fault", ["unknown_group", "unknown_lr", "duplicate", "nan_score", "bad_p", "bool_score"]
)
def test_corrupt_native_outputs_are_rejected_without_partial_input_write(monkeypatch, fault):
    import liana as li

    data, resource, samples = inputs()
    original = li.mt.cellphonedb.__class__.__call__

    def corrupt(self, *args, **kwargs):
        frame = original(self, *args, **kwargs)
        if fault == "unknown_group":
            frame.iloc[0, frame.columns.get_loc("source")] = "unknown"
        elif fault == "unknown_lr":
            frame.iloc[0, frame.columns.get_loc("ligand_complex")] = "unknown"
        elif fault == "duplicate":
            frame = pd.concat([frame, frame.iloc[:1]], ignore_index=True)
        elif fault == "nan_score":
            frame.iloc[0, frame.columns.get_loc("lr_means")] = np.nan
        elif fault == "bad_p":
            frame.iloc[0, frame.columns.get_loc("cellphone_pvals")] = -0.1
        elif fault == "bool_score":
            frame["lr_means"] = frame.lr_means.astype(object)
            frame.iloc[0, frame.columns.get_loc("lr_means")] = True
        return frame

    monkeypatch.setattr(li.mt.cellphonedb.__class__, "__call__", corrupt)
    before = deepcopy(data.uns)
    with pytest.raises(ValueError, match="LIANA returned"):
        run(data, resource, samples, **options())
    assert data.uns == before


def test_unexplained_native_omission_is_na_with_reason(monkeypatch):
    import liana as li

    data, resource, samples = inputs()
    original = li.mt.cellphonedb.__class__.__call__

    def omit(self, *args, **kwargs):
        frame = original(self, *args, **kwargs)
        return frame[
            ~((frame.source == "A") & (frame.target == "B") & (frame.ligand_complex == "L1"))
        ]

    monkeypatch.setattr(li.mt.cellphonedb.__class__, "__call__", omit)
    result = run(data, resource, samples, **options())
    first = result["table"].iloc[0]
    assert first.status == "backend_not_returned"
    assert not first.eligible
    assert np.isnan(first.score)


def test_mostly_missing_resource_retains_all_rows_and_runs_measured_complex():
    data, resource, samples = inputs()
    resource = pd.concat(
        [
            resource,
            pd.DataFrame(
                {
                    "ligand": [f"Missing{i}" for i in range(500)],
                    "receptor": [f"Absent{i}" for i in range(500)],
                }
            ),
        ],
        ignore_index=True,
    )
    result = run(data, resource, samples, **options("connectome"))
    assert len(result["resource"]) == 505
    assert len(result["table"]) == 505 * 3 * 3
    assert result["table"].score.iloc[1] == 6
    assert result["samples"].n_resource_native.iloc[0] == 3


def test_all_output_tables_and_audit_roundtrip(tmp_path):
    import json

    from scLucid.utils._table_io import read_table, write_table

    data, resource, samples = inputs()
    result = run(data, resource, samples, **options("connectome"))
    for name, frame in result.items():
        if name == "audit":
            assert json.loads(json.dumps(frame, allow_nan=False)) == frame
        else:
            path = tmp_path / f"{name}.json"
            write_table(path, frame)
            # Table JSON widens plain float32 columns to float64; the exact
            # native numbers and all missing/identity fields must survive.
            pd.testing.assert_frame_equal(
                read_table(path), frame, check_dtype=False, check_exact=True
            )


def test_zero_threshold_retains_measured_group_specific_zero():
    data, resource, samples = inputs()
    selected = data.layers["selected"].tolil()
    selected[:8, 0] = 0
    data.layers["selected"] = selected.tocsr()
    result = run(data, resource, samples, **options(expr_prop=0))
    first = result["table"].iloc[0]
    assert first.status == "measured"
    assert first.ligand_min_fraction == 0
    assert first.score == 0


def test_native_p_matches_explicit_sample_label_permutation_oracle():
    data, resource, samples = inputs()
    result = run(data, resource, samples, **options(pairs=[{"source": "A", "target": "A"}]))
    x = data.layers["selected"][:16].astype(np.float32).toarray()
    rng = np.random.default_rng(123)
    truth = (x[:8, 0].mean() + x[:8, 2].mean()) / 2
    permuted = []
    for _ in range(9):
        matrix = x[rng.permutation(16)]
        permuted.append((matrix[:8, 0].mean() + matrix[:8, 2].mean()) / 2)
    first = result["table"].iloc[0]
    assert first.lr_means == truth
    assert first.cellphone_pvals == np.count_nonzero(np.asarray(permuted) >= truth) / 9
    assert result["samples"].n_permutations_performed.tolist() == [9, 0, 0]
    connectome = run(data, resource, samples, **options("connectome"))
    assert connectome["native"].scaled_weight.lt(0).any()
    assert "cellphone_pvals" not in connectome["table"]
    assert connectome["samples"].n_permutations_performed.eq(0).all()


def test_empty_input_retains_roster_and_schema():
    data, resource, samples = inputs()
    result = run(data[:0].copy(), resource, samples, **options())
    assert len(result["table"]) == 45
    assert result["table"].score.isna().all()
    assert result["native"].empty
    assert "cellphone_pvals" in result["native"]


def test_reserved_complex_separator_is_rejected():
    data, resource, samples = inputs()
    resource.loc[0, "ligand"] = "L1&L2"
    with pytest.raises(ValueError, match="reserved"):
        run(data, resource, samples, **options())
