"""Explicit retention of measured all-zero genes, distinct from unmeasured genes."""

import importlib.util
import json

import numpy as np
import pytest
from scipy import sparse

from scLucid.tumor.meta_programs import derive_meta_programs
from scLucid.tumor.program_annotation import _read_analysis, freeze_program_reference
from scLucid.tumor.programs import run_malignant_programs
from scLucid.tumor.programs_joint import project_malignant_programs, run_joint_malignant_programs
from tests.tumor.test_programs import mixture, settings
from tests.tumor.test_programs_joint_meta import cohort, joint_kwargs, projection_kwargs


@pytest.mark.parametrize("method", ["nmf", "cnmf"])
def test_explicit_zero_retention_backend_and_projection(tmp_path, method):
    if method == "cnmf" and importlib.util.find_spec("cnmf") is None:
        pytest.skip("optional cNMF")
    a, _, _ = mixture()
    x = a.layers["counts"].toarray()
    x[:, -1] = 0
    a.layers["counts"] = sparse.csr_matrix(x)
    opts = dict(
        settings(a, tmp_path / "fit"),
        method=method,
        n_restarts=4 if method == "cnmf" else 1,
        zero_variance_policy="keep_unexpressed",
        density_threshold=2,
    )
    fit = run_malignant_programs(a, **opts)
    scaling = fit["feature_scaling"].loc["g29"]
    assert scaling.count_sd_ddof1 == 0 and scaling.scaling_divisor == 1
    assert scaling.status == "unexpressed_retained"
    assert list(fit["spectra"].columns) == list(a.var_names)
    assert fit["spectra"].g29.eq(0).all()
    assert np.isfinite(fit["usage"].to_numpy()).all()
    ref = freeze_program_reference(
        tmp_path / "fit", output_dir=tmp_path / "ref", definition_note="zero test"
    )
    assert set(ref["spectra"].columns) == set(a.var_names)
    assert ref["spectra"].g29.eq(0).all()
    meta = derive_meta_programs([tmp_path / "fit"], output_dir=tmp_path / "meta")
    assert meta["candidates"].status.eq("patient_private").all()
    assert meta["consensus_weights"].g29.eq(0).all()
    frozen_meta = freeze_program_reference(
        tmp_path / "meta", output_dir=tmp_path / "meta_ref", definition_note="private zero test"
    )
    assert frozen_meta["catalogue"].source_status.eq("patient_private").all()
    assert frozen_meta["spectra"].g29.eq(0).all()
    # Newly expressed measured gene cannot acquire an unsupported frozen weight.
    probe = a.copy()
    y = x.copy()
    y[:, -1] = 100
    probe.layers["counts"] = sparse.csr_matrix(y)
    for name in ["fit", "ref"]:
        project = project_malignant_programs(
            probe, **projection_kwargs(tmp_path / name, tmp_path / f"proj_{name}")
        )
        assert project["coverage"].gene_coverage.eq(1).all()
        assert project["cell_audit"].relative_reconstruction_error.gt(0).all()
        with pytest.raises(ValueError, match="coverage"):
            project_malignant_programs(
                probe[:, :-1].copy(),
                **projection_kwargs(tmp_path / name, tmp_path / f"missing_{name}"),
            )
    with pytest.raises(ValueError, match="different|fingerprint|changed"):
        run_malignant_programs(a, **dict(opts, zero_variance_policy="error", resume=True))


@pytest.mark.parametrize("constant,policy", [(0, "error"), (1, "keep_unexpressed")])
def test_default_and_constant_positive_fail_with_diagnostic(tmp_path, constant, policy):
    a, _, _ = mixture()
    x = a.layers["counts"].toarray()
    x[:, -1] = constant
    a.layers["counts"] = sparse.csr_matrix(x)
    with pytest.raises(ValueError, match="positive count variance"):
        run_malignant_programs(a, **settings(a, tmp_path / "fit", zero_variance_policy=policy))
    manifest = json.loads((tmp_path / "fit/manifest.json").read_text())
    assert manifest["status"] == "failed"
    audit = json.loads((tmp_path / "fit" / manifest["variance_audit"]["path"]).read_text())
    key = "unexpressed_genes" if constant == 0 else "constant_positive_genes"
    assert audit[key] == ["g29"]


def test_no_rank_padding_with_zero_columns(tmp_path):
    a, _, _ = mixture()
    x = a.layers["counts"].toarray()
    x[:, 2:] = 0
    a.layers["counts"] = sparse.csr_matrix(x)
    # First two genes are nonzero in all cells to reach the rank guard.
    x[:, :2] += 1
    a.layers["counts"] = sparse.csr_matrix(x)
    with pytest.raises(ValueError, match="variable discovery genes"):
        run_malignant_programs(
            a, **settings(a, tmp_path / "fit", zero_variance_policy="keep_unexpressed")
        )


def test_sampling_seed_independent_and_failed_parent_retained(tmp_path):
    a = cohort()
    first = run_joint_malignant_programs(
        a, **joint_kwargs(a, tmp_path / "a", sampling_random_state=51)
    )
    second = run_joint_malignant_programs(
        a, **joint_kwargs(a, tmp_path / "b", sampling_random_state=51, random_state=43)
    )
    assert first["fit"]["usage"].index.tolist() == second["fit"]["usage"].index.tolist()
    x = a.layers["counts"].toarray()
    x[:, -1] = 0
    a.layers["counts"] = sparse.csr_matrix(x)
    with pytest.raises(ValueError, match="positive count variance"):
        run_joint_malignant_programs(a, **joint_kwargs(a, tmp_path / "fail"))
    saved = _read_analysis(tmp_path / "fail")
    assert saved["manifest"]["settings"]["status"] == "failed"
    assert saved["sampling"].selected_for_fit.sum() == 100
    assert "fit_manifest_sha256" in saved["manifest"]["parents"]
