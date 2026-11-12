"""Patient-unit, frozen projection and known-geometry MP acceptance cases."""

import hashlib
import importlib.util
import json

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy.optimize import nnls

from scLucid.tumor import programs
from scLucid.tumor.meta_programs import _groups, derive_meta_programs
from scLucid.tumor.programs_joint import project_malignant_programs, run_joint_malignant_programs
from tests.tumor.test_programs import mixture, settings


def cohort():
    base, _, _ = mixture()
    parts = []
    for i, n in enumerate([120, 75, 90]):
        a = base[:n].copy()
        a.obs_names = [f"p{i}_{name}" for name in a.obs_names]
        a.obs["patient"] = f"p{i}"
        a.obs["sample"] = f"s{i}"
        parts.append(a)
    return ad.concat(parts)


def joint_kwargs(a, path, **kwargs):
    return dict(
        sample_key="sample",
        patient_key="patient",
        malignant_key="malignant",
        discovery_patients=["p0", "p1"],
        cells_per_patient=50,
        genes=list(a.var_names),
        species="synthetic",
        assay="synthetic counts",
        selection_note="known truth",
        counts_provenance="fixed mixture",
        ranks=[2, 3],
        selected_rank=3,
        rank_selection_reason="known rank",
        output_dir=path,
        method="nmf",
        max_iter=2000,
        **kwargs,
    )


def projection_kwargs(path, output):
    return dict(
        model_dir=path,
        output_dir=output,
        sample_key="sample",
        patient_key="patient",
        malignant_key="malignant",
        species="synthetic",
        assay="synthetic counts",
    )


def test_balance_holdout_and_row_order(tmp_path):
    a = cohort()
    out = run_joint_malignant_programs(a, **joint_kwargs(a, tmp_path / "a"))
    assert out["eligibility"].n_fit.to_dict() == {"p0": 50, "p1": 50, "p2": 0}
    assert len(out["fit"]["usage"]) == 100
    assert len(out["projection"]["usage"]) == a.n_obs
    assert out["fit"]["manifest"]["scope"] == "joint_discovery"
    assert out["patient_dominance"].recurrence_status.eq("not_assessed").all()
    # Change held-out expression drastically, preserving valid count semantics.
    a.layers["counts"] = a.layers["counts"].toarray()
    a.layers["counts"][a.obs.patient.eq("p2")] *= 31
    a = a[::-1].copy()
    rerun = run_joint_malignant_programs(a, **joint_kwargs(a, tmp_path / "b"))
    pd.testing.assert_frame_equal(out["fit"]["spectra"], rerun["fit"]["spectra"])
    pd.testing.assert_frame_equal(out["fit"]["feature_scaling"], rerun["fit"]["feature_scaling"])
    assert set(out["fit"]["usage"].index) == set(rerun["fit"]["usage"].index)


def test_unbalanced_and_low_coverage(tmp_path):
    a = cohort()
    out = run_joint_malignant_programs(a, **joint_kwargs(a, tmp_path / "all", balanced=False))
    assert out["eligibility"].n_fit.to_dict() == {"p0": 120, "p1": 75, "p2": 0}
    a.obs.loc[a.obs.patient.eq("p1"), "malignant"] = False
    low = run_joint_malignant_programs(a, **joint_kwargs(a, tmp_path / "low"))
    assert low["fit"] is None
    assert low["eligibility"].loc["p1", "status"] == "non_estimable"
    assert low["manifest"]["settings"]["status"] == "non_estimable"


def test_project_against_independent_nnls_and_freeze_basis(tmp_path):
    a, _, _ = mixture()
    # Single-category IDs must work after slicing a real AnnData cohort.
    for key in ["sample", "patient"]:
        a.obs[key] = a.obs[key].astype("category")
    fit = programs.run_malignant_programs(a, **settings(a, tmp_path / "fit"))
    before = programs._file_hash(tmp_path / "fit" / "manifest.json")
    projection = project_malignant_programs(
        a, **projection_kwargs(tmp_path / "fit", tmp_path / "p"), tol=1e-10
    )
    h = fit["spectra"].to_numpy()
    x = a.layers["counts"].toarray() / fit["feature_scaling"].count_sd_ddof1.to_numpy()
    expected = np.array([nnls(h.T, row)[0] for row in x])
    np.testing.assert_allclose(projection["usage"], expected, rtol=1e-5, atol=1e-7)
    assert programs._file_hash(tmp_path / "fit" / "manifest.json") == before
    np.testing.assert_allclose(projection["usage_fraction"].sum(axis=1), 1)
    assert projection["cell_audit"].is_training_cell.all()


def test_missing_genes_are_not_zero_and_zero_cells_kept(tmp_path):
    a, _, _ = mixture()
    programs.run_malignant_programs(a, **settings(a, tmp_path / "fit"))
    missing = a[:, 1:].copy()
    with pytest.raises(ValueError, match="coverage"):
        project_malignant_programs(
            missing, **projection_kwargs(tmp_path / "fit", tmp_path / "fail")
        )
    relaxed = project_malignant_programs(
        missing,
        **projection_kwargs(tmp_path / "fit", tmp_path / "relaxed"),
        min_gene_coverage=0.9,
        min_spectrum_coverage=0.8,
    )
    assert relaxed["coverage"].gene_coverage.iloc[0] == pytest.approx(29 / 30)
    a.layers["counts"] = a.layers["counts"].toarray()
    a.layers["counts"][0] = 0
    result = project_malignant_programs(a, **projection_kwargs(tmp_path / "fit", tmp_path / "zero"))
    assert result["usage"].loc["c0"].isna().all()
    assert result["cell_audit"].loc["c0", "status"] == "zero_library"


def test_projection_species_and_residual_flags(tmp_path):
    a, _, _ = mixture()
    programs.run_malignant_programs(a, **settings(a, tmp_path / "fit"))
    with pytest.raises(ValueError, match="Species/assay"):
        project_malignant_programs(
            a, **dict(projection_kwargs(tmp_path / "fit", tmp_path / "bad"), species="mouse")
        )
    a.layers["counts"] = np.random.default_rng(77).poisson(9, size=a.shape).astype(float)
    projected = project_malignant_programs(
        a, **projection_kwargs(tmp_path / "fit", tmp_path / "residual"), max_relative_error=0.01
    )
    assert projected["cell_audit"].status.eq("out_of_scope").all()
    assert projected["patient_summary"].status.eq("non_estimable").all()
    assert projected["usage"].notna().all().all()


def local_model(path, patient, sample, vectors, genes=None, scope="single_specimen_exploratory"):
    """Persist a declared mathematical basis, not a synthetic algorithm result."""
    path.mkdir()
    x = np.array(vectors, dtype=float)
    genes = genes or [f"g{i}" for i in range(x.shape[1])]
    ids = [f"{patient}:{sample}:P{i}" for i in range(len(x))]
    tables = {k: pd.DataFrame() for k in programs._TABLES}
    tables["spectra"] = pd.DataFrame(x / x.sum(axis=1)[:, None], index=ids, columns=genes)
    tables["feature_scaling"] = pd.DataFrame({"count_sd_ddof1": 1.0}, index=genes)
    tables["diagnostics"] = pd.DataFrame({"selected": [True], "status": ["ok"]})
    manifest = {
        "schema_version": 1,
        "status": "complete",
        "scope": scope,
        "run_hash": hashlib.sha256(f"{patient}:{sample}".encode()).hexdigest(),
        "config": {
            "species": "synthetic",
            "assay": "synthetic",
            "patient_id": patient,
            "sample_id": sample,
            "selected_rank": len(x),
            "method": "nmf",
        },
        "tables": {},
        "artifacts": {},
    }
    for key, table in tables.items():
        name = f"{key}.json"
        table.to_json(path / name, orient="table", double_precision=15)
        manifest["tables"][key] = name
        manifest["artifacts"][name] = programs._file_hash(path / name)
    (path / "manifest.json").write_text(json.dumps(manifest))
    return path


def test_shared_private_duplicate_regions_and_order(tmp_path):
    p1 = local_model(tmp_path / "p1", "p1", "s1", [[10, 9, 0, 0], [0, 0, 10, 0]])
    p2 = local_model(tmp_path / "p2", "p2", "s2", [[10, 9, 0, 0], [0, 0, 0, 10]])
    region = local_model(tmp_path / "p1r", "p1", "s1r", [[10, 9, 0, 0]])
    out = derive_meta_programs(
        [p1, p2, region, p1], output_dir=tmp_path / "mp", min_shared_genes=2, top_n=2
    )
    recurrent = out["candidates"].query("status == 'recurrent_candidate'")
    assert recurrent.n_patients.tolist() == [2]
    assert out["candidates"].status.eq("patient_private").sum() == 2
    assert len(out["membership"]) == 5
    assert out["manifest"]["settings"]["unique_runs"] == 3
    assert len(out["local_weights"]) == 20
    reordered = derive_meta_programs(
        [region, p2, p1], output_dir=tmp_path / "reverse", min_shared_genes=2, top_n=2
    )
    pd.testing.assert_frame_equal(out["membership"], reordered["membership"])
    pd.testing.assert_frame_equal(out["consensus_weights"], reordered["consensus_weights"])
    # Same patient appearing in two regions cannot establish recurrence alone.
    only_one = derive_meta_programs([p1, region], output_dir=tmp_path / "one", min_shared_genes=2)
    assert only_one["candidates"].status.eq("patient_private").all()


def test_complete_linkage_rejects_transitive_chain(tmp_path):
    paths = []
    for i, degrees in enumerate([0, 35, 70]):
        angle = np.deg2rad(degrees)
        paths.append(
            local_model(tmp_path / str(i), f"p{i}", f"s{i}", [[np.cos(angle), np.sin(angle)]])
        )
    out = derive_meta_programs(
        paths, output_dir=tmp_path / "mp", min_shared_genes=2, similarity_threshold=0.76
    )
    assert out["candidates"].n_patients.max() == 2
    assert len(out["candidates"]) == 2


def test_identical_programs_at_exact_similarity_threshold():
    labels = _groups(np.array([[1.0, 2.0], [1.0, 2.0], [2.0, 1.0]]), 1.0)
    assert labels[0] == labels[1]
    assert labels[0] != labels[2]


def test_duplicate_regions_do_not_weight_consensus_or_patient_support(tmp_path):
    angles = np.deg2rad([20, 25, 30])
    vectors = np.column_stack([np.cos(angles), np.sin(angles)])
    a = local_model(tmp_path / "a", "p1", "a", vectors)
    b = local_model(tmp_path / "b", "p2", "b", [vectors[1]])
    duplicate = local_model(tmp_path / "dup", "p1", "dup", [vectors[0]] * 5)
    before = derive_meta_programs(
        [a, b], output_dir=tmp_path / "before", min_shared_genes=2, min_patients=3
    )
    after = derive_meta_programs(
        [a, b, duplicate], output_dir=tmp_path / "after", min_shared_genes=2, min_patients=3
    )
    np.testing.assert_allclose(before["consensus_weights"], after["consensus_weights"])
    assert after["candidates"].n_patients.tolist() == [2]
    assert after["candidates"].status.tolist() == ["insufficient_patient_support"]


def test_missing_coverage_preserves_all_original_programs(tmp_path):
    a = local_model(tmp_path / "a", "a", "a", [[1, 2, 3]], genes=["x", "a", "b"])
    b = local_model(tmp_path / "b", "b", "b", [[1, 2, 3]], genes=["x", "c", "d"])
    out = derive_meta_programs([a, b], output_dir=tmp_path / "mp", min_shared_genes=2)
    assert len(out["membership"]) == 2
    assert out["membership"].status.eq("unassigned_insufficient_gene_coverage").all()
    assert out["candidates"].empty
    assert len(out["local_weights"]) == 6


def test_joint_fit_is_not_independent_evidence(tmp_path):
    path = local_model(tmp_path / "joint", "cohort", "cohort", [[1, 2]], scope="joint_discovery")
    with pytest.raises(ValueError, match="independent local"):
        derive_meta_programs([path], output_dir=tmp_path / "mp")


@pytest.mark.optional
@pytest.mark.skipif(importlib.util.find_spec("cnmf") is None, reason="optional cnmf==1.7.1")
def test_joint_cnmf_shared_engine(tmp_path):
    a = cohort()
    kwargs = dict(
        joint_kwargs(a, tmp_path / "joint"), method="cnmf", n_restarts=10, density_threshold=2.0
    )
    result = run_joint_malignant_programs(a, **kwargs)
    assert result["fit"]["diagnostics"].restarts_completed.tolist() == [10, 10]
    assert result["projection"]["usage"].shape == (285, 3)
    assert result["sampling"].selected_for_fit.sum() == 100
