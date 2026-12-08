"""Limited trajectory comparison keeps reference truth outside model inputs."""

import runpy
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

EXAMPLE = Path(__file__).resolve().parents[2] / "examples/02_key_api/research_trajectory.py"


@pytest.fixture(scope="module")
def example():
    return runpy.run_path(str(EXAMPLE))


@pytest.mark.parametrize("case", ["signal_counts", "null_counts"])
def test_synthetic_truth_is_separate_and_roots_and_row_shuffle_are_frozen(example, case, tmp_path):
    data, reference, roots = example["synthetic_inputs"](case)
    assert data.shape == (192, 100)
    assert list(data.obs) == ["sample_id", "unit_id"]
    assert not data.uns and not data.obsm and data.raw is None
    assert np.all(data.X.data >= 0) and np.all(data.X.data == np.floor(data.X.data))
    assert (data.layers["counts"] != data.X).nnz == 0
    assert list(data.obs_names) != reference.cell_id.tolist()
    assert roots == reference.cell_id.iloc[:1].tolist()
    assert set(data.obs_names) == set(reference.cell_id)
    if case == "signal_counts":
        assert reference.truth_order.is_monotonic_increasing
        assert (
            abs(
                reference.set_index("cell_id")
                .loc[data.obs_names, "truth_order"]
                .corr(pd.Series(np.arange(192), index=data.obs_names))
            )
            < 0.2
        )
    else:
        assert reference.truth_order.isna().all()
    again, second_ref, second_roots = example["synthetic_inputs"](case)
    pd.testing.assert_frame_equal(reference, second_ref)
    assert roots == second_roots and (again.X != data.X).nnz == 0
    spec = example["specification"](
        tmp_path, case, data, roots, "Rscript", example["monocle3_parameters"]()
    )
    assert set(spec["inputs"]) == {"data"}
    assert "reference" not in str(spec)


def test_comparison_keeps_all_lineages_denominators_and_signed_rank(example):
    reference = pd.DataFrame({"cell_id": list("abcde"), "truth_order": [0.0, 1, 2, 3, 4]})
    long = pd.DataFrame(
        {
            "cell_id": list("edcba") * 2,
            "lineage": ["reverse"] * 5 + ["partial"] * 5,
            "pseudotime": [0.0, 1, 2, 3, 4, np.nan, np.nan, 2, 1, 0],
        }
    )
    result = example["comparison_rows"](reference, "slingshot", {"cell_lineage": long}).set_index(
        "lineage"
    )
    assert result.index.tolist() == ["reverse", "partial"]
    assert result.n_total.tolist() == [5, 5]
    assert result.n_defined.tolist() == [5, 3] and result.n_missing.tolist() == [0, 2]
    assert result.n_paired.tolist() == [5, 3]
    assert result.loc["reverse", "spearman"] == pytest.approx(-1)
    assert result.loc["partial", "spearman"] == pytest.approx(1)
    assert not any(column == "pvalue" for column in result)


def test_null_and_failed_methods_have_no_invented_order_or_zero_denominator(example):
    reference = pd.DataFrame({"cell_id": list("abc"), "truth_order": [np.nan] * 3})
    result = example["comparison_rows"](
        reference,
        "monocle3",
        {"cells": pd.DataFrame({"cell_id": list("abc"), "pseudotime": [0.0, 2, np.nan]})},
    )
    assert result.n_total.iloc[0] == 3 and result.n_defined.iloc[0] == 2
    assert result.n_missing.iloc[0] == 1 and result.n_paired.iloc[0] == 0
    assert result.spearman.isna().all() and result.reason.eq("no_true_order_for_null").all()
    failed = example["comparison_rows"](reference, "slingshot", error="native singular matrix")
    assert failed.method_status.eq("failed").all() and failed.n_total.iloc[0] == 3
    assert failed[["n_defined", "n_missing", "n_paired", "spearman"]].isna().all().all()
    assert failed.reason.iloc[0] == "native singular matrix"


def test_comparison_cannot_drop_cells_before_reporting_na(example):
    reference = pd.DataFrame({"cell_id": list("abc"), "truth_order": [0.0, 1, 2]})
    with pytest.raises(ValueError, match="full reference"):
        example["comparison_rows"](
            reference,
            "monocle3",
            {"cells": pd.DataFrame({"cell_id": list("ab"), "pseudotime": [0.0, 1]})},
        )


def test_existing_output_is_rejected_before_backend_probe(example, tmp_path, monkeypatch):
    sentinel = tmp_path / "keep.txt"
    sentinel.write_text("retain")
    monkeypatch.setattr("sys.argv", [str(EXAMPLE), "--output-dir", str(tmp_path)])
    with pytest.raises(SystemExit) as error:
        example["main"]()
    assert error.value.code == 2 and sentinel.read_text() == "retain"
    assert list(tmp_path.iterdir()) == [sentinel]
