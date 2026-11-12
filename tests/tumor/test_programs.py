"""N1 contracts, reference parity and persistence; no biological validity claim."""

import importlib.util
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse
from scipy.optimize import linear_sum_assignment
from sklearn.decomposition import NMF

from scLucid.tumor import programs


def mixture():
    """Frozen high-signal separable counts: three disjoint programs plus mixtures."""
    rng = np.random.default_rng(121)
    h = np.zeros((3, 30))
    for k in range(3):
        h[k, k * 10 : (k + 1) * 10] = np.arange(1, 11)
    w = np.zeros((120, 3))
    for k in range(3):
        w[k * 30 : (k + 1) * 30, k] = rng.integers(20, 50, 30)
    w[90:] = rng.integers(5, 35, (30, 3))
    a = ad.AnnData(
        sparse.csr_matrix(w @ h),
        obs=pd.DataFrame(
            {"sample": "s1", "patient": "p1", "malignant": True},
            index=[f"c{i}" for i in range(120)],
        ),
        var=pd.DataFrame(index=[f"g{i}" for i in range(30)]),
    )
    a.layers["counts"] = a.X.copy()
    return a, w, h


def settings(a, path, **overrides):
    return dict(
        sample_key="sample",
        sample_id="s1",
        patient_key="patient",
        malignant_key="malignant",
        species="synthetic",
        assay="synthetic counts",
        genes=list(a.var_names),
        ranks=[2, 3],
        selected_rank=3,
        selection_note="synthetic truth",
        counts_provenance="fixed synthetic integer mixture",
        rank_selection_reason="prespecified synthetic rank",
        output_dir=path,
        method="nmf",
        max_iter=2000,
        **overrides,
    )


def test_nmf_reference_recovery_roundtrip_and_input_unchanged(tmp_path):
    a, w, h = mixture()
    before = a.copy()
    out = programs.run_malignant_programs(a, **settings(a, tmp_path / "run"))
    sd = (w @ h).std(axis=0, ddof=1)
    model = NMF(
        n_components=3,
        init="random",
        random_state=42,
        solver="cd",
        tol=1e-4,
        max_iter=2000,
        beta_loss="frobenius",
    )
    reference_w = model.fit_transform(sparse.csr_matrix(w @ h / sd))
    mass = model.components_.sum(axis=1)
    np.testing.assert_allclose(out["usage"], reference_w * mass, rtol=1e-6, atol=1e-8)
    np.testing.assert_allclose(
        out["spectra"], model.components_ / mass[:, None], rtol=1e-6, atol=1e-8
    )
    fitted = out["usage"].to_numpy() @ out["spectra"].to_numpy()
    err = ((w @ h / sd - fitted) ** 2).sum()
    assert out["diagnostics"].query("selected").squared_error_scaled_counts.iloc[
        0
    ] == pytest.approx(err, abs=1e-8)
    assert out["spectra_tpm"].empty
    assert out["programs"].recurrence_status.eq("not_assessed").all()
    np.testing.assert_allclose(out["usage_fraction"].sum(axis=1), 1)
    reloaded = programs.load_program_run(tmp_path / "run")
    for key in programs._TABLES:
        pd.testing.assert_frame_equal(
            out[key],
            reloaded[key],
            check_dtype=False,
            check_index_type=False,
            check_column_type=False,
        )
    cached = programs.run_malignant_programs(a, **settings(a, tmp_path / "run", resume=True))
    assert cached["manifest"]["attempt"] == out["manifest"]["attempt"]
    assert (a.layers["counts"] != before.layers["counts"]).nnz == 0
    pd.testing.assert_frame_equal(a.obs, before.obs)


@pytest.mark.parametrize(
    "mutation,match",
    [
        (lambda a: a.layers.pop("counts"), "counts layer"),
        (lambda a: a.obs.__setitem__("patient", ["p1", "p2"] * 60), "one complete patient"),
        (lambda a: a.obs.__setitem__("malignant", "malignant"), "explicit unique malignant_labels"),
        (lambda a: setattr(a, "obs_names", ["duplicate"] * a.n_obs), "unique"),
        (lambda a: setattr(a, "var_names", ["duplicate"] * a.n_vars), "unique"),
        (lambda a: a.layers["counts"].data.__setitem__(0, -1), "nonnegative integer"),
        (lambda a: a.layers["counts"].data.__setitem__(0, np.nan), "nonnegative integer"),
        (lambda a: a.layers["counts"].data.__setitem__(0, 0.5), "nonnegative integer"),
    ],
)
def test_invalid_inputs_fail_closed(tmp_path, mutation, match):
    a, _, _ = mixture()
    kwargs = settings(a, tmp_path / "run")
    mutation(a)
    with pytest.raises(ValueError, match=match):
        programs.run_malignant_programs(a, **kwargs)


@pytest.mark.parametrize(
    "option,value,match",
    [
        ("selected_rank", 4, "include selected_rank"),
        ("ranks", [2, 2, 3], "unique"),
        ("ranks", [3, 30], "smaller than"),
        ("genes", ["g0", "absent"], "measured gene"),
        ("genes", ["g0"], "zero discovery-gene"),
        ("selection_note", "", "nonempty"),
        ("random_state", True, "integer"),
        ("n_restarts", 4, "Plain NMF"),
    ],
)
def test_invalid_settings(tmp_path, option, value, match):
    a, _, _ = mixture()
    kwargs = settings(a, tmp_path / "run")
    kwargs[option] = value
    with pytest.raises(ValueError, match=match):
        programs.run_malignant_programs(a, **kwargs)


def test_missing_labels_zero_counts_and_low_coverage(tmp_path):
    a, _, _ = mixture()
    a.obs["malignant"] = pd.array([True, pd.NA] + [False] * 118, dtype="boolean")
    counts = a.layers["counts"].tolil()
    counts[0, :] = 0
    a.layers["counts"] = counts.tocsr()
    out = programs.run_malignant_programs(a, **settings(a, tmp_path / "run"))
    row = out["eligibility"].iloc[0]
    assert (row.n_missing_label, row.n_zero_library, row.n_retained) == (1, 1, 0)
    assert row.status == "non_estimable"
    assert out["diagnostics"].squared_error_scaled_counts.isna().all()
    assert out["usage"].empty
    assert programs.load_program_run(tmp_path / "run")["manifest"]["status"] == "non_estimable"


def test_explicit_labels_zero_genes_and_sparse_dense_parity(tmp_path):
    a, _, _ = mixture()
    a.obs["malignant"] = "tumor"
    a.layers["counts"] = sparse.hstack(
        [a.layers["counts"][:, :-1], sparse.csr_matrix((120, 1))]
    ).tocsr()
    kwargs = settings(a, tmp_path / "sparse", malignant_labels=["tumor"])
    kwargs["genes"] = list(a.var_names[:-1])
    out = programs.run_malignant_programs(a, **kwargs)
    assert not out["gene_audit"].loc["g29", "measured_in_selected_cells"]
    a.layers["counts"] = a.layers["counts"].toarray()
    kwargs["output_dir"] = tmp_path / "dense"
    dense = programs.run_malignant_programs(a, **kwargs)
    np.testing.assert_allclose(out["spectra"], dense["spectra"], rtol=1e-6, atol=1e-8)


def test_constant_gene_rejected(tmp_path):
    a, _, _ = mixture()
    a.layers["counts"] = a.layers["counts"].toarray()
    a.layers["counts"][:, 0] = 1
    with pytest.raises(ValueError, match="positive count variance"):
        programs.run_malignant_programs(a, **settings(a, tmp_path / "run"))


def test_stale_and_tampered_results_rejected(tmp_path):
    a, _, _ = mixture()
    kwargs = settings(a, tmp_path / "run")
    out = programs.run_malignant_programs(a, **kwargs)
    with pytest.raises(FileExistsError):
        programs.run_malignant_programs(a, **kwargs)
    changed = dict(kwargs, resume=True, random_state=43)
    with pytest.raises(ValueError, match="Stale"):
        programs.run_malignant_programs(a, **changed)
    a.layers["counts"].data[0] += 1
    with pytest.raises(ValueError, match="Stale"):
        programs.run_malignant_programs(a, **dict(kwargs, resume=True))
    artifact = out["manifest"]["tables"]["usage"]
    (tmp_path / "run" / artifact).write_text("corrupt")
    with pytest.raises(ValueError, match="changed program artifact"):
        programs.load_program_run(tmp_path / "run")


def test_failed_attempt_retried_in_new_directory(tmp_path, monkeypatch):
    a, _, _ = mixture()
    original = NMF.fit_transform

    def fail(*args, **kwargs):
        raise RuntimeError("interrupted")

    monkeypatch.setattr(NMF, "fit_transform", fail)
    kwargs = settings(a, tmp_path / "run")
    with pytest.raises(RuntimeError, match="interrupted"):
        programs.run_malignant_programs(a, **kwargs)
    first = json.loads((tmp_path / "run" / "manifest.json").read_text())
    assert first["status"] == "failed"
    with pytest.raises(ValueError, match="Incomplete"):
        programs.load_program_run(tmp_path / "run")
    monkeypatch.setattr(NMF, "fit_transform", original)
    out = programs.run_malignant_programs(a, **dict(kwargs, resume=True))
    assert first["attempt"] != out["manifest"]["attempt"]
    assert (tmp_path / "run" / first["attempt"]).is_dir()


def test_missing_or_wrong_backend_never_falls_back(tmp_path, monkeypatch):
    a, _, _ = mixture()
    kwargs = dict(settings(a, tmp_path / "run"), method="cnmf")

    def missing(name):
        raise programs.importlib.metadata.PackageNotFoundError(name)

    monkeypatch.setattr(programs.importlib.metadata, "version", missing)
    with pytest.raises(ImportError, match="optional"):
        programs.run_malignant_programs(a, **kwargs)
    monkeypatch.setattr(programs.importlib.metadata, "version", lambda _: "0.0")
    with pytest.raises(ImportError, match="requires cnmf==1.7.1"):
        programs.run_malignant_programs(a, **kwargs)
    assert not (tmp_path / "run").exists()


@pytest.mark.optional
@pytest.mark.skipif(importlib.util.find_spec("cnmf") is None, reason="optional cnmf==1.7.1")
def test_cnmf_author_parity_and_controlled_recovery(tmp_path):
    from cnmf.cnmf import cNMF, load_df_from_npz

    a, true_w, true_h = mixture()
    kwargs = dict(
        settings(a, tmp_path / "adapter"),
        method="cnmf",
        n_restarts=10,
        density_threshold=2,
        ranks=[3],
    )
    out = programs.run_malignant_programs(a, **kwargs)
    attempt = Path(kwargs["output_dir"]) / out["manifest"]["attempt"]
    reference = cNMF(output_dir=str(tmp_path), name="reference")
    reference.prepare(
        str(attempt / "counts.h5ad"),
        components=[3],
        n_iter=10,
        seed=42,
        genes_file=str(attempt / "genes.txt"),
        max_NMF_iter=2000,
    )
    reference.factorize()
    reference.combine()
    reference.consensus(
        3,
        density_threshold=2.0,
        local_neighborhood_size=0.3,
        show_clustering=False,
        build_ref=False,
        refit_usage=False,
    )
    for key, backend_key in (
        ("usage", "consensus_usages"),
        ("spectra", "consensus_spectra"),
        ("spectra_tpm", "gene_spectra_tpm"),
        ("gene_scores", "gene_spectra_score"),
    ):
        expected = load_df_from_npz(reference.paths[backend_key] % (3, "2_0"))
        np.testing.assert_allclose(out[key], expected, rtol=1e-6, atol=1e-8)
    normalized_truth = true_h / (true_w @ true_h).std(axis=0, ddof=1)
    estimated = out["spectra"].to_numpy()
    cosine = (normalized_truth / np.linalg.norm(normalized_truth, axis=1)[:, None]) @ (
        estimated / np.linalg.norm(estimated, axis=1)[:, None]
    ).T
    rows, cols = linear_sum_assignment(-cosine)
    assert (cosine[rows, cols] >= 0.9).all()
    for row, col in zip(rows, cols):
        assert np.corrcoef(true_w[:, row], out["usage"].iloc[:, col])[0, 1] >= 0.9
    assert out["diagnostics"].restarts_completed.tolist() == [10]


@pytest.mark.optional
@pytest.mark.skipif(importlib.util.find_spec("cnmf") is None, reason="optional cnmf==1.7.1")
def test_partial_cnmf_grid_never_accepted(tmp_path, monkeypatch):
    from cnmf.cnmf import cNMF

    original = cNMF.factorize

    def incomplete(self):
        original(self)
        Path(self.paths["iter_spectra"] % (2, 0)).unlink()

    monkeypatch.setattr(cNMF, "factorize", incomplete)
    a, _, _ = mixture()
    kwargs = dict(settings(a, tmp_path / "run"), method="cnmf", n_restarts=4)
    with pytest.raises(FileNotFoundError):
        programs.run_malignant_programs(a, **kwargs)
    assert json.loads((tmp_path / "run" / "manifest.json").read_text())["status"] == "failed"


def test_missing_patient_and_new_configuration_cannot_bypass_lock(tmp_path):
    a, _, _ = mixture()
    kwargs = settings(a, tmp_path / "run")
    a.obs.loc["c0", "patient"] = None
    with pytest.raises(ValueError, match="complete patient"):
        programs.run_malignant_programs(a, **kwargs)
    a.obs.loc["c0", "patient"] = "p1"
    programs.run_malignant_programs(a, **kwargs)
    (tmp_path / "run" / ".lock").touch()
    with pytest.raises(RuntimeError, match="locked"):
        programs.run_malignant_programs(a, **dict(kwargs, resume=True))


def test_convergence_failure_is_visible(tmp_path):
    a, _, _ = mixture()
    kwargs = dict(settings(a, tmp_path / "run"), max_iter=1)
    out = programs.run_malignant_programs(a, **kwargs)
    assert out["diagnostics"].status.eq("review").all()
    assert out["diagnostics"].convergence_warnings.gt(0).all()


@pytest.mark.parametrize("case", ["homogeneous", "noise"])
def test_controls_do_not_gain_biological_labels(tmp_path, case):
    a, _, _ = mixture()
    if case == "homogeneous":
        a.layers["counts"] = np.full(a.shape, 4.0)
        with pytest.raises(ValueError, match="positive count variance"):
            programs.run_malignant_programs(a, **settings(a, tmp_path / "run"))
    else:
        a.layers["counts"] = np.random.default_rng(319).poisson(5, size=a.shape).astype(float)
        out = programs.run_malignant_programs(a, **settings(a, tmp_path / "run"))
        assert out["programs"].recurrence_status.eq("not_assessed").all()
        assert "clinical" in out["manifest"]["claim_boundary"]
