"""Tests for the user-facing 10x / h5ad data readers."""

import anndata
import numpy as np
import pandas as pd
import pytest
from anndata import AnnData

import scLucid as scl
from scLucid.utils.contracts import SCLUCID_ROOT, LayerKeys, UnsKeys
from scLucid.utils.io import (
    _looks_like_counts,
    export_adata_subset,
    read_10x,
    read_h5ad,
    write_seurat_conversion_script,
)


def _make_counts_adata(n_cells=20, n_genes=50, seed=0):
    rng = np.random.default_rng(seed)
    X = rng.poisson(3, size=(n_cells, n_genes)).astype(np.int32)
    var = pd.DataFrame(index=[f"gene_{i}" for i in range(n_genes)])
    obs = pd.DataFrame(index=[f"cell_{i}" for i in range(n_cells)])
    return AnnData(X=X, obs=obs, var=var)


class TestLooksLikeCounts:
    def test_integer_matrix_is_counts(self):
        adata = _make_counts_adata()
        assert _looks_like_counts(adata.X) is True

    def test_float_log_normalized_matrix_is_not_counts(self):
        adata = _make_counts_adata()
        log_normalized = np.log1p(adata.X.astype(float) / adata.X.sum(axis=1, keepdims=True) * 1e4)
        assert _looks_like_counts(log_normalized) is False

    def test_negative_values_are_not_counts(self):
        matrix = np.random.randn(10, 5)
        assert _looks_like_counts(matrix) is False


class TestReadH5ad:
    def test_missing_file_raises(self, tmp_path):
        with pytest.raises(FileNotFoundError):
            read_h5ad(tmp_path / "nope.h5ad")

    def test_adds_counts_layer_for_integer_X(self, tmp_path):
        adata = _make_counts_adata()
        path = tmp_path / "raw.h5ad"
        adata.write_h5ad(path)

        loaded = read_h5ad(path)
        assert LayerKeys.COUNTS in loaded.layers
        np.testing.assert_array_equal(loaded.layers[LayerKeys.COUNTS], adata.X)

    def test_does_not_overwrite_existing_counts_layer(self, tmp_path):
        adata = _make_counts_adata()
        sentinel = adata.X.copy()
        adata.layers[LayerKeys.COUNTS] = sentinel
        path = tmp_path / "raw.h5ad"
        adata.write_h5ad(path)

        loaded = read_h5ad(path)
        # Loaded counts layer must be the one already on disk (not a freshly
        # copied X).
        np.testing.assert_array_equal(loaded.layers[LayerKeys.COUNTS], sentinel)

    def test_skips_counts_when_X_is_not_counts(self, tmp_path):
        adata = _make_counts_adata()
        adata.X = np.log1p(adata.X.astype(float))  # destroy integer-ness
        path = tmp_path / "lognorm.h5ad"
        adata.write_h5ad(path)

        loaded = read_h5ad(path)
        assert LayerKeys.COUNTS not in loaded.layers

    def test_ensure_counts_layer_false_disables_autofill(self, tmp_path):
        adata = _make_counts_adata()
        path = tmp_path / "raw.h5ad"
        adata.write_h5ad(path)

        loaded = read_h5ad(path, ensure_counts_layer=False)
        assert LayerKeys.COUNTS not in loaded.layers

    def test_metadata_stamped_on_obs(self, tmp_path):
        adata = _make_counts_adata()
        path = tmp_path / "raw.h5ad"
        adata.write_h5ad(path)

        loaded = read_h5ad(
            path,
            sample_id="patient1",
            species="human",
            tissue="pancreas",
            tissue_type="tumor_tissue",
            cancer_type="pancreatic_adenocarcinoma",
        )
        for column, value in {
            "sample_id": "patient1",
            "species": "human",
            "tissue": "pancreas",
            "tissue_type": "tumor_tissue",
            "cancer_type": "pancreatic_adenocarcinoma",
        }.items():
            assert column in loaded.obs.columns
            assert (loaded.obs[column] == value).all()

    def test_metadata_lifted_to_analysis_context(self, tmp_path):
        adata = _make_counts_adata()
        path = tmp_path / "raw.h5ad"
        adata.write_h5ad(path)

        loaded = read_h5ad(
            path, species="mouse", tissue_type="tumor_tissue", cancer_type="melanoma"
        )
        ctx = loaded.uns[SCLUCID_ROOT][UnsKeys.ANALYSIS_CONTEXT]
        assert ctx["species"] == "mouse"
        assert ctx["tissue_type"] == "tumor_tissue"
        assert ctx["cancer_type"] == "melanoma"


class TestRead10x:
    def test_missing_path_raises(self, tmp_path):
        with pytest.raises(FileNotFoundError):
            read_10x(tmp_path / "missing_dir")

    def test_unrecognized_file_raises(self, tmp_path):
        bad = tmp_path / "data.txt"
        bad.write_text("not 10x")
        with pytest.raises(ValueError, match="Cell Ranger"):
            read_10x(bad)

    @pytest.mark.optional
    def test_reads_cell_ranger_directory(self, tmp_path):
        """Smoke test that a synthetic Cell Ranger directory is loadable.

        Builds the minimal three-file layout (matrix.mtx, barcodes.tsv,
        features.tsv) Cell Ranger writes. If scanpy's 10x reader rejects
        the layout, skip rather than fail — formats vary across versions.
        """
        import gzip
        import shutil

        import scipy.io
        import scipy.sparse as sp

        cr_dir = tmp_path / "filtered_feature_bc_matrix"
        cr_dir.mkdir()

        # Genes × cells sparse matrix
        n_genes, n_cells = 30, 12
        rng = np.random.default_rng(0)
        matrix = sp.random(n_genes, n_cells, density=0.2, random_state=0)
        matrix.data = rng.integers(1, 5, size=matrix.nnz).astype(float)
        scipy.io.mmwrite(cr_dir / "matrix.mtx", matrix.tocoo())
        with (
            open(cr_dir / "matrix.mtx", "rb") as fh,
            gzip.open(cr_dir / "matrix.mtx.gz", "wb") as gz,
        ):
            shutil.copyfileobj(fh, gz)
        (cr_dir / "matrix.mtx").unlink()

        with gzip.open(cr_dir / "barcodes.tsv.gz", "wt") as fh:
            for i in range(n_cells):
                fh.write(f"BC{i:03d}-1\n")

        with gzip.open(cr_dir / "features.tsv.gz", "wt") as fh:
            for i in range(n_genes):
                fh.write(f"ENSG{i:05d}\tGene{i}\tGene Expression\n")

        try:
            adata = read_10x(cr_dir, cache=False, species="human")
        except Exception as exc:
            pytest.skip(f"scanpy.read_10x_mtx rejected the synthetic directory: {exc}")

        assert adata.n_obs == n_cells
        assert adata.n_vars == n_genes
        assert LayerKeys.COUNTS in adata.layers
        assert "species" in adata.obs.columns
        assert (adata.obs["species"] == "human").all()


class TestTopLevelAPI:
    def test_read_10x_top_level(self):
        assert hasattr(scl, "read_10x")
        assert hasattr(scl.utils, "read_10x")

    def test_read_h5ad_top_level(self):
        assert hasattr(scl, "read_h5ad")
        assert hasattr(scl.utils, "read_h5ad")

    def test_subset_export_top_level(self):
        assert hasattr(scl, "export_adata_subset")
        assert hasattr(scl.utils, "export_adata_subset")
        assert hasattr(scl, "write_seurat_conversion_script")
        assert hasattr(scl.utils, "write_seurat_conversion_script")


class TestSubsetExport:
    def test_export_adata_subset_writes_handoff_bundle(self, tmp_path):
        adata = _make_counts_adata(n_cells=6, n_genes=5)
        adata.obs["cell_type"] = ["T", "T", "B", "B", "T", "B"]
        adata.obs["condition"] = ["ctrl", "case", "ctrl", "case", "ctrl", "case"]
        adata.raw = adata.copy()

        result = export_adata_subset(
            adata,
            filters={"cell_type": "T"},
            output_dir=tmp_path,
            prefix="t_cells",
            obs_columns=["cell_type", "condition"],
            seurat_formats=("h5seurat", "rds", "rdata"),
        )

        subset = result["adata"]
        paths = result["paths"]
        manifest = result["manifest"]

        assert subset.n_obs == 3
        assert subset.raw is not None
        assert subset.raw.n_vars == adata.raw.n_vars
        assert paths["h5ad"].exists()
        assert paths["metadata"].exists()
        assert paths["manifest"].exists()
        assert paths["seurat_script"].exists()
        assert manifest["n_obs"] == 3
        assert manifest["filters"] == {"cell_type": "T"}
        assert manifest["r_conversion_executed"] is False
        manifest_on_disk = pd.read_json(paths["manifest"], typ="series")
        assert "manifest" in manifest_on_disk["artifacts"]

        metadata = pd.read_csv(paths["metadata"], index_col=0)
        assert list(metadata.columns) == ["cell_type", "condition"]
        assert set(metadata["cell_type"]) == {"T"}

        script = paths["seurat_script"].read_text()
        assert "Convert(h5ad_path, dest = 'h5seurat'" in script
        assert "saveRDS(seurat_obj, rds_path)" in script
        assert "save(seurat_obj, file = rdata_path)" in script

    def test_export_adata_subset_rejects_missing_metadata_column(self, tmp_path):
        adata = _make_counts_adata(n_cells=6, n_genes=5)

        with pytest.raises(KeyError, match="obs_columns"):
            export_adata_subset(
                adata,
                output_dir=tmp_path,
                prefix="bad",
                obs_columns=["missing"],
            )
        assert not (tmp_path / "bad.h5ad").exists()

    def test_write_seurat_conversion_script_validates_formats(self, tmp_path):
        h5ad = tmp_path / "input.h5ad"
        h5ad.write_text("placeholder")

        with pytest.raises(ValueError, match="Unsupported"):
            write_seurat_conversion_script(h5ad, formats=("loom",))


class TestRead10xMultiSampleMode:
    """Verify that the merged single+multi API still honors the legacy multi path."""

    def test_legacy_load_10x_data_alias_still_works(self):
        from scLucid.utils.io import load_10x_data, read_10x

        # The alias should resolve to a callable; the inner function is the
        # multi-sample dispatch inside read_10x.
        assert callable(load_10x_data)
        # Calling with no valid paths should not crash; returns empty AnnData.
        result = load_10x_data(samples=["S1"], path_dict={})
        assert hasattr(result, "obs")
        assert result.n_obs == 0
        assert callable(read_10x)

    def test_read_10x_rejects_conflicting_modes(self):
        """Passing both single-sample path and multi-sample samples must error."""
        with pytest.raises(ValueError, match="single-sample"):
            read_10x(path="/tmp/anything", samples=["S1"])

    def test_read_10x_rejects_missing_inputs(self):
        """Passing neither single nor multi-sample inputs must error."""
        with pytest.raises(ValueError, match="single-sample"):
            read_10x()

    def test_read_10x_multi_with_path_dict(self):
        """Multi-sample mode with explicit empty path_dict returns empty AnnData."""
        result = read_10x(samples=["s1"], path_dict={})
        assert result.n_obs == 0


class TestLoadSamplesFromManifest:
    def _write_sample(self, path, adata):
        adata = adata.copy()
        adata.layers["counts"] = adata.X.copy()
        adata.write(path)

    def _manifest(self, tmp_path, sample_ids):
        return pd.DataFrame(
            {
                "sample_id": sample_ids,
                "condition": ["ctrl", "tx"][: len(sample_ids)],
                "matrix_path": [f"{sid}.h5ad" for sid in sample_ids],
            }
        )

    def test_concatenates_with_metadata_and_counts(self, tmp_path):
        self._write_sample(tmp_path / "s1.h5ad", _make_counts_adata(20, 50, seed=1))
        self._write_sample(tmp_path / "s2.h5ad", _make_counts_adata(30, 50, seed=2))
        manifest = self._manifest(tmp_path, ["s1", "s2"])

        adata = scl.utils.load_samples_from_manifest(
            manifest,
            project_root=tmp_path,
            sample_col="sample_id",
            metadata_cols=["condition"],
        )

        assert adata.n_obs == 50
        assert set(adata.obs["condition"].unique()) == {"ctrl", "tx"}
        assert "counts" in adata.layers
        assert np.allclose(np.asarray(adata.layers["counts"].sum(axis=1)).ravel(),
                           np.asarray(adata.X.sum(axis=1)).ravel())

    def test_feature_universe_mismatch_raises(self, tmp_path):
        self._write_sample(tmp_path / "s1.h5ad", _make_counts_adata(20, 50, seed=1))
        other = _make_counts_adata(20, 50, seed=2)
        other.var.index = [f"other_{i}" for i in range(other.n_vars)]
        self._write_sample(tmp_path / "s2.h5ad", other)
        manifest = self._manifest(tmp_path, ["s1", "s2"])

        with pytest.raises(ValueError, match="Feature universe differs"):
            scl.utils.load_samples_from_manifest(
                manifest, project_root=tmp_path, sample_col="sample_id",
                metadata_cols=["condition"],
            )

    def test_missing_column_raises(self, tmp_path):
        manifest = pd.DataFrame({"sample_id": ["s1"], "matrix_path": ["s1.h5ad"]})
        with pytest.raises(ValueError, match="missing required columns"):
            scl.utils.load_samples_from_manifest(
                manifest, project_root=tmp_path, sample_col="sample_id",
                metadata_cols=["condition"],
            )

    def test_relative_path_requires_project_root(self):
        manifest = pd.DataFrame(
            {"sample_id": ["s1"], "condition": ["ctrl"], "matrix_path": ["s1.h5ad"]}
        )
        with pytest.raises(ValueError, match="project_root"):
            scl.utils.load_samples_from_manifest(
                manifest, sample_col="sample_id", metadata_cols=["condition"]
            )

    def test_named_barcode_index_survives_manifest_concat_and_h5ad_roundtrip(self, tmp_path):
        obj = _make_counts_adata(5, 10, seed=1)
        obj.obs.index.name = 'barcode'
        obj.obs['barcode'] = obj.obs_names.astype(str)
        original_ids = obj.obs_names.tolist()
        self._write_sample(tmp_path / 's1.h5ad', obj)
        loaded = scl.utils.load_samples_from_manifest(
            self._manifest(tmp_path, ['s1']), project_root=tmp_path,
            sample_col='sample_id', metadata_cols=['condition'],
        )
        path = tmp_path / 'merged.h5ad'
        scl.utils.write_h5ad_safe(loaded, path)
        restored = anndata.read_h5ad(path)
        assert restored.obs_names.tolist() == [f'{name}::s1' for name in original_ids]
        assert restored.obs['barcode'].astype(str).tolist() == original_ids
        np.testing.assert_array_equal(restored.layers['counts'], obj.X)
