"""Tests for enrichment analysis helpers."""

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData
from scipy.stats import hypergeom

from scLucid.analysis.config import EnrichmentConfig
from scLucid.analysis.differential_expression import enrichment
from scLucid.analysis.differential_expression.enrichment import run_enrichment


class _FakeEnrichResult:
    def __init__(self):
        self.results = pd.DataFrame(
            {
                "Term": ["Pathway"],
                "P-value": [0.01],
                "Adjusted P-value": [0.02],
                "Genes": ["GeneA;GeneB"],
            }
        )


def test_run_enrichment_partitions_pseudobulk_group_and_contrast(monkeypatch, tmp_path):
    adata = AnnData(X=np.ones((4, 3)))
    adata.var_names = ["GeneA", "GeneB", "GeneC"]
    marker_df = pd.DataFrame(
        {
            "names": ["GeneA", "GeneB", "GeneA", "GeneB", "GeneA", "GeneB", "GeneA", "GeneB"],
            "logfoldchanges": [2, 1, -1, -2, 1.5, 0.5, -0.5, -1.5],
            "scores": [4, 3, -3, -4, 2, 1, -1, -2],
            "group": ["T", "T", "T", "T", "B", "B", "B", "B"],
            "contrast": ["B_vs_A", "B_vs_A", "A_vs_B", "A_vs_B"] * 2,
        }
    )
    adata.uns["sclucid"] = {"analysis": {"de": {"pb_de": marker_df}}}
    gmt = tmp_path / "sets.gmt"
    gmt.write_text("Pathway\tna\tGeneA\tGeneB\n")

    calls = []

    def fake_enrich(gene_list, gene_sets, background, outdir, cutoff):
        calls.append(tuple(gene_list))
        return _FakeEnrichResult()

    monkeypatch.setattr(enrichment.gp, "enrich", fake_enrich)
    config = EnrichmentConfig(
        de_key="pb_de",
        mode="offline",
        method="ora",
        custom_gene_sets=str(gmt),
        min_genes_for_ora=1,
        n_top_genes_ora=2,
        cutoff_pval=1.0,
    )

    result = run_enrichment(adata, groupby="cell_type", config=config)

    assert set(result) == {"T|B_vs_A", "T|A_vs_B", "B|B_vs_A", "B|A_vs_B"}
    assert len(calls) == 4


@pytest.fixture
def threshold_enrichment_input(tmp_path):
    adata = AnnData(X=np.ones((2, 5)))
    adata.var_names = ["Up", "Down", "Small", "NotSig", "Missing"]
    de = pd.DataFrame(
        {
            "names": list(adata.var_names),
            "logfoldchanges": [2.0, -2.0, 0.1, 3.0, np.nan],
            "pvals_adj": [0.01, 0.02, 0.01, 0.3, np.nan],
            "scores": [4.0, -4.0, 0.5, 2.0, np.nan],
            "group": "T",
            "contrast": "tx_vs_ctrl",
        }
    )
    adata.uns["sclucid"] = {"analysis": {"de": {"pb_de": de}}}
    gmt = tmp_path / "sets.gmt"
    gmt.write_text("Pathway\tna\tUp\tDown\tUntested1\tUntested2\n")
    return adata, gmt


def _threshold_config(adata, gmt, **kwargs):
    return EnrichmentConfig(
        **{
            "de_key": "pb_de",
            "method": "ora",
            "mode": "offline",
            "custom_gene_sets": str(gmt),
            "background": list(adata.var_names),
            "ora_selection": "de_threshold",
            "ora_direction": "both",
            "min_abs_log2fc": 0.5,
            "min_genes_for_ora": 1,
            "strict_mode": True,
            "cutoff_pval": None,
            **kwargs,
        }
    )


def test_threshold_ora_uses_exact_background_and_signed_de_without_rank(
    threshold_enrichment_input, monkeypatch
):
    adata, gmt = threshold_enrichment_input
    de = adata.uns["sclucid"]["analysis"]["de"]["pb_de"]
    de.drop(columns="scores", inplace=True)
    original = de.copy(deep=True)
    background = [*adata.var_names, "OnlyBackground"]
    calls = []

    def fake_enrich(**kwargs):
        calls.append(kwargs)
        return _FakeEnrichResult()

    monkeypatch.setattr(enrichment.gp, "enrich", fake_enrich)
    result = run_enrichment(adata, config=_threshold_config(adata, gmt, background=background))

    assert [call["gene_list"] for call in calls] == [["Up"], ["Down"]]
    assert all(call["background"] == background for call in calls)
    assert set(result["T|tx_vs_ctrl"]["ora"]["ora_direction"]) == {"up", "down"}
    pd.testing.assert_frame_equal(de, original)


@pytest.mark.parametrize("background", [None, [], ["Up", "Up"], ["Up", ""]])
def test_strict_ora_requires_nonempty_unique_explicit_background(
    threshold_enrichment_input, background
):
    adata, gmt = threshold_enrichment_input
    with pytest.raises(ValueError, match="background"):
        run_enrichment(adata, config=_threshold_config(adata, gmt, background=background))


def test_strict_ora_rejects_selected_gene_outside_background(threshold_enrichment_input):
    adata, gmt = threshold_enrichment_input
    with pytest.raises(ValueError, match="outside the background"):
        run_enrichment(adata, config=_threshold_config(adata, gmt, background=["Down"]))


def test_threshold_ora_requires_adjusted_pvalues(threshold_enrichment_input):
    adata, gmt = threshold_enrichment_input
    adata.uns["sclucid"]["analysis"]["de"]["pb_de"].drop(columns="pvals_adj", inplace=True)
    with pytest.raises(KeyError, match="adjusted p-values"):
        run_enrichment(adata, config=_threshold_config(adata, gmt))


def test_ora_background_membership_matches_hypergeometric_probability(threshold_enrichment_input):
    adata, gmt = threshold_enrichment_input
    result = run_enrichment(
        adata,
        config=_threshold_config(
            adata,
            gmt,
            background=["Up", "Down", "Background1", "Background2"],
            ora_direction="up",
        ),
    )
    # The two untested GMT genes must not enter the pathway or universe size.
    row = result["T|tx_vs_ctrl"]["ora"].iloc[0]
    assert row["pval"] == pytest.approx(hypergeom.sf(0, 4, 2, 1))


@pytest.mark.parametrize("cutoff, expected_rows", [(None, 4), (0.05, 1)])
def test_all_results_preserve_q1_nan_and_export(
    threshold_enrichment_input, monkeypatch, tmp_path, cutoff, expected_rows
):
    adata, gmt = threshold_enrichment_input

    def fake_enrich(**kwargs):
        result = _FakeEnrichResult()
        result.results = pd.DataFrame(
            {
                "Term": ["Significant", "NotSignificant", "QOne", "Untestable"],
                "P-value": [0.01, 0.2, 1.0, np.nan],
                "Adjusted P-value": [0.02, 0.3, 1.0, np.nan],
            }
        )
        return result

    monkeypatch.setattr(enrichment.gp, "enrich", fake_enrich)
    result = run_enrichment(
        adata,
        config=_threshold_config(
            adata, gmt, ora_direction="up", cutoff_pval=cutoff, save_dir=str(tmp_path)
        ),
    )
    store = adata.uns["sclucid"]["analysis"]["de"]["enrichment"]
    assert len(result["T|tx_vs_ctrl"]["ora"]) == expected_rows
    full = store["results_all"]["T|tx_vs_ctrl"]["ora"]
    assert len(full) == 4
    assert full["pval_adj"].iloc[2] == 1.0
    assert pd.isna(full["pval_adj"].iloc[3])
    exported = list(tmp_path.glob("*_enrichment_all.csv"))
    assert len(exported) == 1
    assert len(pd.read_csv(exported[0])) == 4
    output = tmp_path / "result.h5ad"
    adata.write_h5ad(output)
    from anndata import read_h5ad

    loaded = read_h5ad(output)
    assert (
        len(
            loaded.uns["sclucid"]["analysis"]["de"]["enrichment"]["results_all"]["T|tx_vs_ctrl"][
                "ora"
            ]
        )
        == 4
    )


def test_gsea_uses_full_rank_independently_of_ora_selection(
    threshold_enrichment_input, monkeypatch
):
    adata, gmt = threshold_enrichment_input
    ranks = []

    def fake_prerank(**kwargs):
        ranks.append(kwargs["rnk"].copy())
        from types import SimpleNamespace

        return SimpleNamespace(
            res2d=pd.DataFrame({"Term": ["None", "Missing"], "FDR q-val": [1.0, np.nan]})
        )

    monkeypatch.setattr(enrichment.gp, "enrich", lambda **kwargs: _FakeEnrichResult())
    monkeypatch.setattr(enrichment.gp, "prerank", fake_prerank)
    result = run_enrichment(adata, config=_threshold_config(adata, gmt, method="both"))
    assert set(ranks[0].index) == {"Up", "Down", "Small", "NotSig"}
    assert ranks[0].loc["NotSig"] == 2.0
    assert len(result["T|tx_vs_ctrl"]["gsea"]) == 2
    assert result["T|tx_vs_ctrl"]["gsea"]["pval_adj"].isna().sum() == 1


def test_strict_enrichment_backend_failure_is_not_empty_success(
    threshold_enrichment_input, monkeypatch
):
    adata, gmt = threshold_enrichment_input

    def fail(**kwargs):
        raise RuntimeError("backend failed")

    monkeypatch.setattr(enrichment.gp, "enrich", fail)
    with pytest.raises(RuntimeError, match="ORA failed"):
        run_enrichment(adata, config=_threshold_config(adata, gmt))
    assert "enrichment" not in adata.uns["sclucid"]["analysis"]["de"]


def test_real_gsea_preserves_stable_ties_and_running_es(monkeypatch, tmp_path):
    genes = [f"Gene{i}" for i in range(40)]
    de = pd.DataFrame({"names": genes, "scores": np.repeat(np.arange(10, -10, -1), 2)})
    de = de.sample(frac=1, random_state=7)
    adata = AnnData(var=pd.DataFrame(index=genes))
    adata.uns["sclucid"] = {"analysis": {"de": {"de": de}}}
    members = genes[:18] + genes[-2:]
    gmt = tmp_path / "sets.gmt"
    gmt.write_text("Pathway\tna\t" + "\t".join(members) + "\n")
    actual_prerank = enrichment.gp.prerank
    rankings = []

    def capture(**kwargs):
        result = actual_prerank(**kwargs)
        rankings.append(result.ranking)
        return result

    monkeypatch.setattr(enrichment.gp, "prerank", capture)
    result = run_enrichment(
        adata,
        config=EnrichmentConfig(
            de_key="de",
            method="gsea",
            custom_gene_sets=str(gmt),
            gsea_permutations=100,
            gsea_processes=1,
            strict_mode=True,
            cutoff_pval=None,
        ),
    )
    expected = de.set_index("names").scores.sort_values(ascending=False, kind="mergesort")
    pd.testing.assert_series_equal(rankings[0], expected, check_names=False)
    hit = expected.index.isin(members)
    weights = expected.abs().to_numpy() * hit
    running = np.cumsum(weights / weights.sum() - (~hit) / (~hit).sum())
    es = running[np.argmax(np.abs(running))]
    assert result["all"]["gsea"].iloc[0]["ES"] == pytest.approx(es)


@pytest.mark.parametrize("empty_result", [[], pd.DataFrame()])
def test_strict_ora_accepts_empty_backend_results(
    threshold_enrichment_input, monkeypatch, empty_result
):
    from types import SimpleNamespace

    adata, gmt = threshold_enrichment_input
    monkeypatch.setattr(
        enrichment.gp, "enrich", lambda **kwargs: SimpleNamespace(results=empty_result)
    )
    result = run_enrichment(adata, config=_threshold_config(adata, gmt))
    assert result["T|tx_vs_ctrl"]["ora"].empty
    store = adata.uns["sclucid"]["analysis"]["de"]["enrichment"]
    assert store["results_all"]["T|tx_vs_ctrl"]["ora"].empty


def test_strict_offline_ora_no_gene_set_overlap_returns_empty(threshold_enrichment_input):
    adata, gmt = threshold_enrichment_input
    # These background genes overlap neither the selected Up nor Down gene.
    gmt.write_text("BackgroundOnly\tna\tSmall\tNotSig\n")
    result = run_enrichment(adata, config=_threshold_config(adata, gmt))
    assert result["T|tx_vs_ctrl"]["ora"].empty
