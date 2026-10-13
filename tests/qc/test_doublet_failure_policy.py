"""Detection completion must not be confused with zero predicted doublets."""

import numpy as np
import pytest
from anndata import AnnData

from scLucid.qc import DoubletConfig, predict_doublets


def _adata(n=120):
    adata = AnnData(np.ones((n, 5)))
    adata.obs_names = [f"cell{i}" for i in range(n)]
    adata.obs["library"] = ["good"] * (n // 2) + ["bad"] * (n - n // 2)
    adata.obs["n_genes_by_counts"] = 5
    adata.obs["total_counts"] = 5
    return adata


def _config(policy="warn", **kwargs):
    return DoubletConfig(
        on_algorithm_failure=policy,
        use_heuristics=False,
        final_label_strategy="algorithm_label",
        expected_doublet_rate=0.1,
        plot_summary=False,
        plot_bar=False,
        plot_scatter=False,
        plot_upset=False,
        export_stats=False,
        show_plots=False,
        **kwargs,
    )


def _success(view):
    return np.linspace(0.0, 1.0, view.n_obs), np.zeros(view.n_obs, dtype=bool)


@pytest.mark.parametrize("policy", ["warn", "raise"])
def test_partial_backend_failure_records_status_and_invalidates_stale_calls(monkeypatch, policy):
    import scLucid.qc.doublet.ensemble as ensemble

    def backend(view, sample, config):
        return _success(view) if sample == "good" else (None, None)

    monkeypatch.setattr(ensemble, "_run_scrublet", backend)
    adata = _adata()
    adata.obs["predicted_doublet"] = True
    adata.obs["doublet_call_valid"] = True
    if policy == "raise":
        with pytest.raises(RuntimeError, match="bad.*backend returned no"):
            predict_doublets(adata, _config(policy), sample_key="library")
        assert not adata.obs["doublet_call_valid"].any()
    else:
        out = predict_doublets(adata, _config(policy), sample_key="library")
        assert out.obs.loc[out.obs.library == "good", "doublet_call_valid"].all()
        assert not out.obs.loc[out.obs.library == "bad", "doublet_call_valid"].any()
    assert not adata.obs["predicted_doublet"].any()
    assert adata.obs.loc[adata.obs.library == "bad", "scrublet_score"].isna().all()
    runs = adata.uns["sclucid"]["qc"]["doublet_params"]["algorithm_runs"]
    assert list(runs["status"]) == ["success", "failed"]
    assert list(runs["n_scored"]) == [60, 0]


@pytest.mark.parametrize("failure", ["length", "nan", "prediction", "exception"])
def test_invalid_backend_output_is_not_a_success(monkeypatch, failure):
    import scLucid.qc.doublet.ensemble as ensemble

    def backend(view, sample, config):
        if failure == "exception":
            raise RuntimeError("backend unavailable")
        scores, predicted = _success(view)
        if failure == "length":
            scores = scores[:-1]
        elif failure == "nan":
            scores[0] = np.nan
        else:
            predicted = predicted.astype(float)
            predicted[0] = np.nan
        return scores, predicted

    monkeypatch.setattr(ensemble, "_run_scrublet", backend)
    adata = _adata()
    with pytest.raises(RuntimeError, match="Doublet detection incomplete"):
        predict_doublets(adata, _config("raise"), sample_key="library")
    assert adata.obs["doublet_algorithm_status"].eq("failed").all()
    assert not adata.obs["doublet_call_valid"].any()


def test_small_captures_are_explicitly_incomplete_and_disabled_is_distinct(monkeypatch):
    import scLucid.qc.doublet.ensemble as ensemble

    def should_not_run(*args):
        raise AssertionError("Too-small or disabled captures must not run the algorithm")

    monkeypatch.setattr(ensemble, "_run_scrublet", should_not_run)
    adata = _adata(20)
    with pytest.raises(RuntimeError, match="fewer than 50"):
        predict_doublets(adata, _config("raise"), sample_key="library")
    assert adata.obs["doublet_algorithm_status"].eq("skipped_insufficient_cells").all()
    out = predict_doublets(adata, _config("raise", run_algorithm=False), sample_key="library")
    assert out.obs["doublet_algorithm_status"].eq("disabled").all()
    assert not out.obs["doublet_call_valid"].any()


def test_strict_mode_allows_successful_heuristic_only_run(monkeypatch):
    import pandas as pd

    import scLucid.qc.doublet.ensemble as ensemble

    adata = _adata(20)
    monkeypatch.setattr(
        ensemble,
        "_run_heuristic",
        lambda ad, cfg, **kw: (
            pd.Series(False, index=ad.obs_names),
            pd.DataFrame(index=ad.obs_names),
            pd.Series(0.0, index=ad.obs_names),
        ),
    )
    cfg = _config("raise", run_algorithm=False)
    cfg.use_heuristics = True
    out = predict_doublets(adata, cfg, sample_key="library")
    assert out.obs["doublet_algorithm_status"].eq("disabled").all()
    assert out.obs["doublet_call_valid"].all()


def test_failure_status_survives_h5ad_roundtrip(monkeypatch, tmp_path):
    import anndata as ad

    import scLucid.qc.doublet.ensemble as ensemble

    monkeypatch.setattr(ensemble, "_run_scrublet", lambda *args: (None, None))
    adata = _adata()
    with pytest.raises(RuntimeError):
        predict_doublets(adata, _config("raise"), sample_key="library")
    path = tmp_path / "failed_detection.h5ad"
    adata.write_h5ad(path)
    loaded = ad.read_h5ad(path)
    runs = loaded.uns["sclucid"]["qc"]["doublet_params"]["algorithm_runs"]
    assert runs["status"].eq("failed").all()
    assert runs["n_scored"].eq(0).all()
    assert not loaded.obs["doublet_call_valid"].any()
