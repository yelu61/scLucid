"""The external CLI boundary must preserve resources, identities and failures."""

import json
import subprocess
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from scLucid.tools import pySCENIC as scenic


@pytest.fixture
def project(tmp_path):
    resources = tmp_path / "resources with spaces;literal"
    resources.mkdir()
    tf = resources / "allTFs_hgnc.txt"
    tf.write_text("TF1\nTF2\n")
    annotations = resources / "motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl"
    annotations.write_text(
        "#motif_id\tgene_name\tmotif_similarity_qvalue\torthologous_identity\tdescription\n"
        "motif1\tTF1\t0\t1\tdirect\n"
    )
    dbs = [resources / "hg38 ranking 1.feather", resources / "hg38 ranking $(literal).feather"]
    for path in dbs:
        path.write_bytes(b"ARROW1 fixture only")
    executable = tmp_path / "pyscenic executable"
    executable.write_text("#!/bin/sh\nexit 0\n")
    executable.chmod(0o700)
    obj = ad.AnnData(
        sparse.csr_matrix([[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]]),
        obs=pd.DataFrame(index=["001", "NA", "last"]),
        var=pd.DataFrame(index=["TF1", "TF2"]),
    )
    obj.layers["counts"] = obj.X * 2
    return obj, {
        "species": "hgnc",
        "out_dir": str(tmp_path / "output with spaces;literal"),
        "scenic_db_dir": str(resources),
        "ranking_databases": [str(path) for path in dbs],
        "executable": str(executable),
        "n_cpu": 2,
        "random_state": 19,
        "layer": "counts",
    }


def install_cli(monkeypatch, *, fail_stage=None, missing_stage=None, bad_cells=False):
    # Import the real optional Loom writer before patching the external CLI
    # boundary: its dependencies may use subprocess for platform discovery.
    pytest.importorskip("loompy")
    calls = []

    def run(argv, *, check, shell, stdout, stderr):
        assert isinstance(argv, list) and check and shell is False
        stage = argv[1]
        calls.append(argv)
        stdout.write(f"{stage} stdout\n")
        stderr.write(f"{stage} stderr\n")
        if stage == fail_stage:
            raise subprocess.CalledProcessError(7, argv)
        if stage == missing_stage:
            return subprocess.CompletedProcess(argv, 0)
        output = Path(argv[argv.index("-o") + 1])
        if stage == "grn":
            output.write_text("TF\ttarget\timportance\nTF1\tTF2\t1.5\n")
        elif stage == "ctx":
            columns = pd.MultiIndex.from_tuples(
                [("Enrichment", "NES"), ("Enrichment", "TargetGenes")]
            )
            frame = pd.DataFrame(
                [[4.0, "[('TF2', 1.5)]"]],
                index=pd.MultiIndex.from_tuples([("TF1", "motif1")], names=["TF", "MotifID"]),
                columns=columns,
            )
            frame.to_csv(output)
        elif stage == "aucell":
            pd.DataFrame(
                [[0.5, 0.6], [0.1, 0.2], [0.3, 0.4]],
                index=["last", "wrong" if bad_cells else "001", "NA"],
                columns=["TF1(+)", "TF1(-)"],
            ).to_csv(output)
        return subprocess.CompletedProcess(argv, 0)

    monkeypatch.setattr(scenic.subprocess, "run", run)
    return calls


def test_cli_uses_distinct_resources_and_cell_aligned_results(project, monkeypatch):
    obj, kwargs = project
    before = obj.X.copy()
    calls = install_cli(monkeypatch)
    result = scenic.run_scenic(obj, **kwargs)
    assert result is obj and len(calls) == 3
    grn, ctx, aucell = calls
    root = Path(kwargs["out_dir"])
    assert grn[3] == str(Path(kwargs["scenic_db_dir"]) / "allTFs_hgnc.txt")
    assert ctx[3:5] == kwargs["ranking_databases"]
    assert ctx[ctx.index("--annotations_fname") + 1].endswith(".tbl")
    assert ctx[ctx.index("--expression_mtx_fname") + 1] == grn[2]
    assert grn[grn.index("--seed") + 1] == aucell[aucell.index("--seed") + 1] == "19"
    import loompy

    with loompy.connect(grn[2], mode="r") as loom:
        assert loom.ra.Gene.tolist() == ["TF1", "TF2"]
        assert loom.ca.CellID.tolist() == ["001", "NA", "last"]
        np.testing.assert_array_equal(loom[:, :], obj.layers["counts"].toarray().T)
    np.testing.assert_array_equal(obj.X.toarray(), before.toarray())
    np.testing.assert_allclose(result.obsm["SCENIC_AUC"], [[0.1, 0.2], [0.3, 0.4], [0.5, 0.6]])
    assert result.uns["SCENIC_regulon_names"] == ["TF1(+)", "TF1(-)"]
    assert {"TF", "MotifID", "Enrichment.NES"}.issubset(result.uns["SCENIC_regulons"])
    record = json.loads((root / "scenic_run.json").read_text())
    assert record["status"] == "COMPLETED"
    assert record["scientific_validation"] == "NOT_EVALUATED"
    assert all(stage["status"] == "COMPLETED" for stage in record["stages"])
    assert result.uns["sclucid"]["scenic"]["params"]["expression_source"] == "layers/counts"


@pytest.mark.parametrize("stage", ["grn", "ctx", "aucell"])
def test_failed_cli_retains_diagnostics_without_attaching_partial_results(
    project, monkeypatch, stage
):
    obj, kwargs = project
    calls = install_cli(monkeypatch, fail_stage=stage)
    with pytest.raises(RuntimeError, match=stage):
        scenic.run_scenic(obj, **kwargs)
    assert "SCENIC_AUC" not in obj.obsm and "sclucid" not in obj.uns
    root = Path(kwargs["out_dir"])
    record = json.loads((root / "scenic_run.json").read_text())
    assert record["status"] == "FAILED"
    assert record["stages"][-1]["stage"] == stage
    assert record["stages"][-1]["status"] == "FAILED"
    assert (root / f"{stage}.stderr.log").read_text() == f"{stage} stderr\n"
    assert len(calls) == ["grn", "ctx", "aucell"].index(stage) + 1


@pytest.mark.parametrize("stage", ["grn", "ctx", "aucell"])
def test_zero_exit_without_output_is_not_success(project, monkeypatch, stage):
    obj, kwargs = project
    install_cli(monkeypatch, missing_stage=stage)
    with pytest.raises(RuntimeError, match="output"):
        scenic.run_scenic(obj, **kwargs)
    assert (
        json.loads((Path(kwargs["out_dir"]) / "scenic_run.json").read_text())["status"] == "FAILED"
    )
    assert "SCENIC_AUC" not in obj.obsm


def test_wrong_aucell_cells_never_silently_relabel_observations(project, monkeypatch):
    obj, kwargs = project
    install_cli(monkeypatch, bad_cells=True)
    with pytest.raises(ValueError, match="cell"):
        scenic.run_scenic(obj, **kwargs)
    assert "SCENIC_AUC" not in obj.obsm
    assert (
        json.loads((Path(kwargs["out_dir"]) / "scenic_run.json").read_text())["status"] == "FAILED"
    )


@pytest.mark.parametrize(
    "fault",
    [
        "missing_rankings",
        "wrong_ranking_role",
        "wrong_annotations",
        "workers",
        "seed",
        "executable",
        "duplicate_cells",
    ],
)
def test_invalid_contract_fails_before_output_creation(project, monkeypatch, fault):
    obj, kwargs = project
    calls = install_cli(monkeypatch)
    if fault == "missing_rankings":
        kwargs.pop("ranking_databases")
    elif fault == "wrong_ranking_role":
        kwargs["ranking_databases"] = [str(Path(kwargs["scenic_db_dir"]) / "allTFs_hgnc.txt")]
    elif fault == "wrong_annotations":
        kwargs["motif_annotations"] = str(Path(kwargs["scenic_db_dir"]) / "allTFs_hgnc.txt")
    elif fault == "workers":
        kwargs["n_cpu"] = True
    elif fault == "seed":
        kwargs["random_state"] = None
    elif fault == "executable":
        kwargs["executable"] = "/absent/pyscenic"
    else:
        obj.obs_names = ["a"] * obj.n_obs
    with pytest.raises((ValueError, FileNotFoundError)):
        scenic.run_scenic(obj, **kwargs)
    assert not calls and not Path(kwargs["out_dir"]).exists()


def test_existing_run_is_never_overwritten(project, monkeypatch):
    obj, kwargs = project
    calls = install_cli(monkeypatch)
    output = Path(kwargs["out_dir"])
    output.mkdir()
    marker = output / "prior.txt"
    marker.write_text("keep")
    with pytest.raises(FileExistsError):
        scenic.run_scenic(obj, **kwargs)
    assert marker.read_text() == "keep" and not calls


def test_batch_requires_one_safe_unique_id_per_input_and_forwards_resources(project, monkeypatch):
    obj, kwargs = project
    calls = []

    def run(adata, **options):
        calls.append(options)
        return adata

    monkeypatch.setattr(scenic, "run_scenic", run)
    with pytest.raises(ValueError, match="sample_ids"):
        scenic.run_scenic_batch([obj, obj], sample_ids=["one"], **kwargs)
    with pytest.raises(ValueError, match="sample_ids"):
        scenic.run_scenic_batch([obj], sample_ids=["../escape"], **kwargs)
    result = scenic.run_scenic_batch([obj], sample_ids=["sample one"], **kwargs)
    assert result["sample one"] is obj
    assert calls[0]["ranking_databases"] == kwargs["ranking_databases"]
    assert calls[0]["random_state"] == kwargs["random_state"]


def test_batch_rejects_missing_ranking_configuration_before_any_sample(project, monkeypatch):
    obj, kwargs = project
    kwargs.pop("ranking_databases")
    calls = install_cli(monkeypatch)
    with pytest.raises(ValueError, match="ranking_databases"):
        scenic.run_scenic_batch([obj], **kwargs)
    assert not calls and not Path(kwargs["out_dir"]).exists()


def test_malformed_result_namespace_is_rejected_before_external_work(project, monkeypatch):
    obj, kwargs = project
    obj.uns["sclucid"] = "invalid namespace"
    calls = install_cli(monkeypatch)
    with pytest.raises(ValueError, match="namespace"):
        scenic.run_scenic(obj, **kwargs)
    assert not calls and not Path(kwargs["out_dir"]).exists()
    assert "SCENIC_AUC" not in obj.obsm


@pytest.mark.parametrize(
    "content, message",
    [
        (",R,R\n001,0.1,0.2\n", "regulon"),
        (",R\n001,0.1\n001,0.2\n", "cell"),
        (",R\n001,inf\n", "finite"),
        (",R\n001,-0.1\n", "nonnegative"),
    ],
)
def test_auc_output_validation_retains_identifier_and_numeric_contract(tmp_path, content, message):
    path = tmp_path / "auc.csv"
    path.write_text(content)
    with pytest.raises(ValueError, match=message):
        scenic._read_auc(path, ["001"])


def test_numeric_only_cell_and_motif_identifiers_preserve_leading_zeroes(tmp_path):
    path = tmp_path / "auc.csv"
    path.write_text(",R\n001,0.2\n002,0.1\n")
    values, names = scenic._read_auc(path, ["002", "001"])
    np.testing.assert_allclose(values, [[0.1], [0.2]])
    assert names == ["R"]
    motif_path = tmp_path / "motifs.csv"
    pd.DataFrame(
        [[3.2, "[('G1', 1.0)]"]],
        columns=pd.MultiIndex.from_tuples([("Enrichment", "NES"), ("Enrichment", "TargetGenes")]),
        index=pd.MultiIndex.from_tuples([("001", "002")], names=["TF", "MotifID"]),
    ).to_csv(motif_path)
    table = scenic._read_motifs(motif_path)
    assert table.TF.tolist() == ["001"] and table.MotifID.tolist() == ["002"]
