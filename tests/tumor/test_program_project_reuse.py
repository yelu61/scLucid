"""N5 source audit and discovery/held-out separation regression checks."""

import importlib.util

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from scLucid.tumor.programs_joint import run_joint_malignant_programs
from tests.tumor.test_programs_joint_meta import cohort
from validation.tumor.validate_program_project_reuse import (
    COMMON,
    SELECTION,
    discovery_design,
    qualify_obs,
    replay_joint_fit,
    verify_annotation,
)


def annotations():
    return pd.DataFrame(
        {
            "cell_id": [f"s{i}_barcode" for i in range(4)],
            "patient": ["p1", "p1", "p2", "p2"],
            "sample": ["t1", "n1", "t2", "t2"],
            "condition": ["tumor", "normal", "tumor", "tumor"],
            "cell_type": ["Epithelial cells"] * 3 + ["T cells"],
            "cell_subtype": ["CMS2", "CMS2", "Stem-like/TA", "CMS2"],
        },
        index=[str(i) for i in range(4)],
    )


def official(obs):
    out = obs.rename(
        columns={
            "cell_id": "Index",
            "patient": "Patient",
            "sample": "Sample",
            "condition": "Class",
            "cell_type": "Cell_type",
            "cell_subtype": "Cell_subtype",
        }
    ).copy()
    out["Class"] = out.Class.str.capitalize()
    return out


def test_selection_requires_tumor_epithelial_and_cms_preserves_uncertainty():
    obs = annotations()
    before = obs.copy(deep=True)
    result = qualify_obs(obs)
    assert result.engineering_selection.eq(SELECTION).tolist() == [True, False, False, False]
    assert result.malignancy_review_status.iloc[0] == "uncertain_no_orthogonal_validation"
    assert result.cell_subtype.tolist() == obs.cell_subtype.tolist()
    assert result.source_cell_id.tolist() == obs.cell_id.tolist()
    pd.testing.assert_frame_equal(obs, before)


def test_cross_project_numeric_indices_do_not_collide():
    obs = annotations()
    left, right = qualify_obs(obs, "study_a"), qualify_obs(obs, "study_b")
    assert not left.index.isin(right.index).any()
    assert not left.patient.isin(right.patient).any()
    assert not left["sample"].isin(right["sample"]).any()
    assert left.index[0] == "study_a::s0_barcode"


@pytest.mark.parametrize(
    "change, message",
    [
        ("missing", "Missing required"),
        ("duplicate", "Duplicate original"),
        ("mapping", "multiple patients"),
    ],
)
def test_invalid_source_identity_rejected(change, message):
    obs = annotations()
    if change == "missing":
        obs.loc["0", "cell_subtype"] = None
    elif change == "duplicate":
        obs.loc["1", "cell_id"] = obs.loc["0", "cell_id"]
    else:
        obs.loc["0", "sample"] = "t2"
    with pytest.raises(ValueError, match=message):
        qualify_obs(obs)


def test_official_annotation_alignment_and_mismatch():
    obs = annotations()
    source = official(obs).iloc[::-1]
    assert len(verify_annotation(obs, source)) == 6
    source.loc["0", "Cell_subtype"] = "CMS4"
    with pytest.raises(ValueError, match="Cell_subtype"):
        verify_annotation(obs, source)
    with pytest.raises(ValueError, match="cell IDs differ"):
        verify_annotation(obs, source.iloc[:-1])


def test_joint_replay_binds_training_counts_but_excludes_heldout(tmp_path):
    a = cohort()
    a.obs["engineering_selection"] = SELECTION
    options = dict(
        genes=list(a.var_names),
        ranks=[2],
        selected_rank=2,
        selection_note="engineering fixture",
        counts_provenance="fixed counts",
        rank_selection_reason="test",
        min_cells=20,
        max_iter=2000,
    )
    result = run_joint_malignant_programs(
        a,
        **COMMON,
        **options,
        discovery_patients=["p0", "p1"],
        cells_per_patient=50,
        output_dir=tmp_path / "joint",
        method="nmf",
    )
    values = a.layers["counts"].toarray()
    values[a.obs.patient.eq("p2")] *= 10
    a.layers["counts"] = sparse.csr_matrix(values)
    replayed = replay_joint_fit(a, tmp_path / "joint", options, "nmf")
    pd.testing.assert_frame_equal(replayed["spectra"], result["fit"]["spectra"])
    training_cell = result["fit"]["usage"].index[0]
    values[a.obs_names.get_loc(training_cell), 0] += 1
    a.layers["counts"] = sparse.csr_matrix(values)
    with pytest.raises(ValueError, match="different|fingerprint|changed"):
        replay_joint_fit(a, tmp_path / "joint", options, "nmf")


@pytest.mark.skipif(importlib.util.find_spec("cnmf") is None, reason="optional author cNMF backend")
def test_discovery_genes_and_training_ids_ignore_heldout_counts_and_row_order():
    rng = np.random.default_rng(25)
    x = rng.poisson(rng.gamma(2, 2, (36, 650)))
    obs = pd.DataFrame(
        {
            "patient": ["p1"] * 12 + ["p2"] * 12 + ["heldout"] * 12,
            "engineering_selection": SELECTION,
        },
        index=[f"c{i}" for i in range(36)],
    )
    a = ad.AnnData(
        sparse.csr_matrix(x), obs=obs, var=pd.DataFrame(index=[f"g{i}" for i in range(650)])
    )
    a.layers["counts"] = a.X.copy()
    genes, training = discovery_design(a, ["p1", "p2"], budget=10)
    changed = a.copy()
    values = x.copy()
    values[24:] = np.arange(650)[None, :] * 1000
    changed.layers["counts"] = sparse.csr_matrix(values)
    other_genes, other_training = discovery_design(changed[::-1].copy(), ["p2", "p1"], budget=10)
    assert genes == other_genes
    assert training == other_training
    assert len(training) == 20
    assert not set(training).intersection(a.obs_names[a.obs.patient.eq("heldout")])
    with pytest.raises(ValueError, match="budget"):
        discovery_design(a, ["p1", "p2"], budget=20)
