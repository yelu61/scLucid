"""Execute the four formal notebooks on synthetic data without editing their files.

Run with the analysis environment (including PyDESeq2). Explicit synthetic
configuration/reviewer fixtures are injected after top-level assignments using
ASTs; the original cell body and review checks still execute. Doublet detection,
integration and enrichment are intentionally not exercised. --annotation trains
and uses a local synthetic CellTypist model; --malignancy runs infercnvpy. These
are engineering checks, not biological validation. All artifacts use a new
temporary project directory.
"""

from __future__ import annotations

import argparse
import ast
import hashlib
import json
import os
import tempfile
from collections import Counter
from pathlib import Path

NOTEBOOK_NAMES = (
    "Step1-Data_preprosessing.ipynb",
    "Step2-Celltype_annotation.ipynb",
    "Step3-Composition_Pseudobulk_DE.ipynb",
    "Step4-Optional_Advanced_Analyses.ipynb",
)


def standard_notebooks(repo: Path | None = None) -> list[Path]:
    """Return only the supported notebook entry points, regardless of cwd."""
    repo = Path(repo) if repo is not None else Path(__file__).resolve().parents[1]
    directory = repo / "examples" / "03_notebooks"
    paths = [directory / name for name in NOTEBOOK_NAMES]
    missing = [str(path) for path in paths if not path.is_file()]
    if missing:
        raise FileNotFoundError(f"Missing formal notebook(s): {missing}")
    return paths


def _assigned_names(target: ast.expr) -> list[str]:
    if isinstance(target, ast.Name):
        return [target.id]
    if isinstance(target, (ast.Tuple, ast.List)):
        return [name for item in target.elts for name in _assigned_names(item)]
    return []


def compile_fixture_cell(source: str, filename: str, fixture_names: set[str]):
    """Inject declared fixtures at assignment sites, preserving original code.

    Only top-level assignments are eligible. Configuration nested inside a
    function/branch is not silently changed. The caller must verify each fixture
    was consumed exactly once across the notebook, so renamed settings fail.
    """
    tree = ast.parse(source, filename=filename)
    body = []
    consumed = Counter()
    for statement in tree.body:
        body.append(statement)
        targets = (
            statement.targets
            if isinstance(statement, ast.Assign)
            else [statement.target]
            if isinstance(statement, ast.AnnAssign)
            else []
        )
        for name in dict.fromkeys(name for target in targets for name in _assigned_names(target)):
            if name not in fixture_names:
                continue
            override = ast.Assign(
                targets=[ast.Name(id=name, ctx=ast.Store())],
                value=ast.Call(
                    func=ast.Name(id="_smoke_fixture", ctx=ast.Load()),
                    args=[
                        ast.Constant(name),
                        ast.Call(func=ast.Name(id="globals", ctx=ast.Load()), args=[], keywords=[]),
                    ],
                    keywords=[],
                ),
            )
            body.append(ast.copy_location(override, statement))
            consumed[name] += 1
    tree.body = body
    return compile(ast.fix_missing_locations(tree), filename, "exec"), consumed


def check_fixture_coverage(fixtures: dict, consumed: Counter) -> None:
    invalid = {name: consumed[name] for name in fixtures if consumed[name] != 1}
    if invalid:
        raise ValueError(f"Synthetic fixture assignment drift (expected once): {invalid}")


def tagged_code_cell(notebook: dict, tag: str) -> tuple[int, str]:
    matches = [
        (i, "".join(cell["source"]))
        for i, cell in enumerate(notebook["cells"])
        if cell["cell_type"] == "code" and tag in cell.get("metadata", {}).get("tags", [])
    ]
    if len(matches) != 1:
        raise ValueError(f"Expected exactly one code cell tagged {tag!r}; found {len(matches)}")
    return matches[0]


def _synthetic_celltype_map(scope):
    import numpy as np

    adata, cluster_key = scope["adata"], scope["CLUSTER_KEY"]
    result = {}
    for cluster in adata.obs[cluster_key].astype(str).unique():
        cells = adata[adata.obs[cluster_key].astype(str).eq(cluster)]
        a = np.asarray(cells[:, ["G0"]].layers["normalized_full"].mean()).item()
        b = np.asarray(cells[:, ["G25"]].layers["normalized_full"].mean()).item()
        result[cluster] = "population_A" if a > b else "population_B"
    if set(result.values()) != {"population_A", "population_B"}:
        raise AssertionError("Synthetic annotation failed to recover both planted populations")
    return result


def notebook_fixtures(root: Path, *, annotation: bool, malignancy: bool) -> dict[str, dict]:
    def malignancy_review(scope):
        import numpy as np

        decisions = scope["malignancy_table"].copy()
        decisions["status"] = np.where(
            decisions["cell_type"].eq("population_B"), "non_malignant", "uncertain"
        )
        decisions["evidence_note"] = (
            "Synthetic fixture decision based on planted labels; no biological validation."
        )
        path = root / "synthetic_malignancy_review.csv"
        decisions.to_csv(path, index=False)
        return str(path)

    fixtures = {
        NOTEBOOK_NAMES[0]: {
            "RUN_DOUBLET": False,
            "RUN_INTEGRATION": False,
            "HVG_N_TOP": 100,
            "N_PCS": 10,
            "N_NEIGHBORS": 10,
            "REVIEWED_HASH": lambda scope: scope["review_candidate"]["review_hash"],
            "REVIEWER": "synthetic-smoke-reviewer",
            "REVIEW_REASON": "Synthetic Poisson fixture with planted populations; retain QC-passing cells. Doublet detection intentionally not exercised; this approval tests the review mechanism only.",
        },
        NOTEBOOK_NAMES[1]: {
            "MANUAL_CELLTYPE_MAP": _synthetic_celltype_map,
            "MANUAL_LINEAGE_MAP": lambda scope: {
                str(k): "Synthetic_lineage"
                for k in scope["adata"].obs[scope["CLUSTER_KEY"]].unique()
            },
            "ANNOTATION_REVIEWED": True,
            "ANNOTATION_REVIEW_NOTE": "Synthetic fixture review: cluster labels follow planted G0 versus G25 expression; subtype/state remain Unknown. This checks annotation handoff, not biological identity.",
        },
        NOTEBOOK_NAMES[2]: {
            "CONTRASTS": [("control", "treated")],
            "RUN_INFERENCE": True,
            "MIN_CELLS": 3,
        },
        NOTEBOOK_NAMES[3]: {
            "RUN_MODULES": True,
            "MODULES": {"test_program": ["G0", "G1", "G2", "G3"]},
            "MIN_CELLS": 3,
            "RUN_SCORE_TESTS": True,
            "SCORE_CONTRASTS": [("control", "treated")],
            "CANDIDATE_GENES": ["G0", "G50"],
        },
    }
    if annotation:
        fixtures[NOTEBOOK_NAMES[1]].update(
            {
                "RUN_CELLTYPIST": True,
                "CELLTYPIST_MODEL": str(root / "synthetic_celltypist.pkl"),
                "RUN_MARKER_EVIDENCE": True,
                "ANNOTATION_MARKER_FILE": str(root / "synthetic_annotation_markers.toml"),
                "RUN_SPLIT": True,
                "SPLIT_FILTERS": lambda scope: {scope["CELLTYPE_KEY"]: ["population_A"]},
                "SUBSET_HVG_N_TOP": 100,
                "SUBSET_N_PCS": 10,
                "SUBSET_N_NEIGHBORS": 10,
            }
        )
    if malignancy:
        fixtures[NOTEBOOK_NAMES[1]].update(
            {
                "RUN_MALIGNANCY": True,
                "CNV_REFERENCE_LABELS": ["population_B"],
                "GENOMIC_COORDINATES": str(root / "coordinates.csv"),
                "CNV_MIN_REFERENCE_CELLS": 5,
                "CNV_WINDOW_SIZE": 20,
                "MALIGNANCY_REVIEW_PATH": malignancy_review,
                "MALIGNANCY_REVIEWED": True,
            }
        )
    return fixtures


def synthetic_gene_names() -> list[str]:
    """Keep planted G0:G59 features and supply real cycle/QC symbols."""
    resource = Path(__file__).resolve().parents[1] / "src/scLucid/resources/cell_cycle_genes.json"
    human = json.loads(resource.read_text())["human"]
    markers = list(
        dict.fromkeys([*human["s_genes"][:20], *human["g2m_genes"][:20], "MT-CO1", "RPLP0", "HBB"])
    )
    genes = [f"G{i}" for i in range(300 - len(markers))] + markers
    assert len(genes) == len(set(genes)) == 300
    return genes


def run_smoke(root: Path, *, annotation: bool = False, malignancy: bool = False) -> dict:
    import matplotlib

    matplotlib.use("Agg")
    import anndata as ad
    import matplotlib.pyplot as plt
    import numpy as np
    import pandas as pd
    from scipy import sparse

    rng = np.random.default_rng(42)
    rows = []
    gene_means = rng.gamma(3, 1, (1, 300))
    gene_names = synthetic_gene_names()
    for i in range(6):
        x = rng.poisson(gene_means * rng.uniform(0.7, 1.3, (60, 1))).astype(float)
        x[:30, :25] += rng.poisson(5, (30, 25))
        x[30:, 25:50] += rng.poisson(5, (30, 25))
        if i >= 3:
            x[:, 50:60] += rng.poisson(3, (60, 10))
        obj = ad.AnnData(sparse.csr_matrix(x))
        obj.var_names = gene_names
        obj.layers["counts"] = obj.X.copy()
        path = root / f"s{i}.h5ad"
        obj.write_h5ad(path)
        rows.append(
            dict(
                sample_id=f"s{i}",
                experimental_unit=f"d{i}",
                condition="control" if i < 3 else "treated",
                batch="b1",
                capture_id=f"cap{i}",
                matrix_path=str(path),
            )
        )
    pd.DataFrame(rows).to_csv(root / "sample_manifest.csv", index=False)
    pd.DataFrame(
        {
            "feature_id": gene_names,
            "chromosome": ["chr1"] * 150 + ["chr2"] * 150,
            "start": np.arange(300) * 1000,
            "end": np.arange(300) * 1000 + 900,
        }
    ).to_csv(root / "coordinates.csv", index=False)
    if annotation:
        import celltypist
        import scanpy as sc

        training = ad.concat([ad.read_h5ad(row["matrix_path"]) for row in rows], index_unique="::")
        sc.pp.normalize_total(training, target_sum=1e4)
        sc.pp.log1p(training)
        labels = np.tile(["population_A"] * 30 + ["population_B"] * 30, 6)
        model = celltypist.train(training, labels=labels, n_jobs=1, max_iter=100)
        model.write(str(root / "synthetic_celltypist.pkl"))
        (root / "synthetic_annotation_markers.toml").write_text(
            '[[identity]]\nname="population_A"\nmarkers=["G0"]\n'
            '[[identity]]\nname="population_B"\nmarkers=["G25"]\n'
        )

    fixtures_by_name = notebook_fixtures(root, annotation=annotation, malignancy=malignancy)
    paths = standard_notebooks()
    # Snapshot the exact formal sources for this run; do not read changing files mid-run.
    source_bytes = {path: path.read_bytes() for path in paths}
    documents = {path.name: json.loads(source_bytes[path]) for path in paths}
    namespaces, output_dirs = {}, {}
    report = {
        "status": "RUNNING",
        "validation_scope": "synthetic engineering checks only",
        "cells": [],
        "notebook_sources": {
            str(path): hashlib.sha256(source_bytes[path]).hexdigest() for path in paths
        },
        "requested_branches": {"malignancy": malignancy, "annotation": annotation},
        "malignancy_branch_executed": False,
        "celltypist_and_split_executed": False,
        "not_exercised": ["doublet_detection", "integration", "enrichment", "real_cohort_biology"],
    }
    try:
        for path in paths:
            fixtures = fixtures_by_name[path.name]
            consumed = Counter()

            def resolve_fixture(name, scope, _fixtures=fixtures):
                value = _fixtures[name]
                return value(scope) if callable(value) else value

            namespace = {"display": lambda *args, **kwargs: None, "_smoke_fixture": resolve_fixture}
            for index, cell in enumerate(documents[path.name]["cells"]):
                if cell["cell_type"] != "code":
                    continue
                source = "".join(cell["source"])
                compiled, used = compile_fixture_cell(source, f"{path}:cell{index}", set(fixtures))
                consumed.update(used)
                print("RUN", path.name, index, flush=True)
                record = {
                    "notebook": path.name,
                    "cell": index,
                    "tags": cell.get("metadata", {}).get("tags", []),
                    "fixture_names": sorted(used),
                    "status": "RUNNING",
                }
                report["cells"].append(record)
                exec(compiled, namespace)
                record["status"] = "PASS"
                plt.close("all")
                namespace["display"] = lambda *args, **kwargs: None
            check_fixture_coverage(fixtures, consumed)
            if annotation and path.name == NOTEBOOK_NAMES[1]:
                assert "celltypist_predicted_labels" in namespace["adata"].obs
                assert "annotation_evidence_run" in namespace["adata"].uns
                assert (namespace["RESULTS_DIR"] / "annotation_review_decisions.csv").is_file()
                assert namespace["sub"].n_obs < namespace["adata"].n_obs
                assert namespace["sub"].n_vars == namespace["adata"].n_vars
                assert "annotation_review" not in namespace["sub"].uns
                assert "annotation_evidence_run" not in namespace["sub"].uns
                assert "parent_annotation_evidence" in namespace["sub"].uns
                assert "subcluster" in namespace["sub"].obs
            if path.name == NOTEBOOK_NAMES[1]:
                report["malignancy_branch_executed"] = malignancy
                report["celltypist_and_split_executed"] = annotation
            namespaces[path.name] = namespace
            output_dirs[path.name] = namespace["RESULTS_DIR"]

        de = pd.read_csv(output_dirs[NOTEBOOK_NAMES[2]] / "pseudobulk_de.csv")
        assert len(de) > 0 and np.isfinite(de["pvals"]).any()
        score_tests = pd.read_csv(output_dirs[NOTEBOOK_NAMES[3]] / "score_tests.csv")
        assert len(score_tests) > 0 and np.isfinite(score_tests["p_value"]).any()
        annotated_path = root / "data/processed/Step2-sce_annotated.h5ad"
        annotated = ad.read_h5ad(annotated_path)
        assert annotated.n_vars == 300 and annotated.layers["counts"].shape == annotated.shape
        np.testing.assert_array_equal(annotated.var_names, gene_names)
        for row in rows:
            original = ad.read_h5ad(row["matrix_path"])
            observed_sample = annotated[annotated.obs["sample_id"].eq(row["sample_id"])]
            original_ids = [
                name.removesuffix("::" + row["sample_id"]) for name in observed_sample.obs_names
            ]
            expected_counts = original[original_ids, annotated.var_names].layers["counts"]
            np.testing.assert_array_equal(
                observed_sample.layers["counts"].toarray(), expected_counts.toarray()
            )
        expected = pd.crosstab(annotated.obs["sample_id"], annotated.obs["cell_type"])
        observed = pd.read_csv(output_dirs[NOTEBOOK_NAMES[2]] / "celltype_counts.csv", index_col=0)
        np.testing.assert_array_equal(observed.loc[expected.index, expected.columns], expected)
        scored = ad.read_h5ad(output_dirs[NOTEBOOK_NAMES[3]] / "Step4-scored.h5ad")
        expected_scores = (
            scored.obs.groupby(["sample_id", "cell_type"], observed=True)["test_program_score"]
            .mean()
            .sort_index()
        )
        observed_scores = (
            pd.read_csv(output_dirs[NOTEBOOK_NAMES[3]] / "sample_celltype_scores.csv")
            .set_index(["sample_id", "cell_type"])["test_program_score"]
            .sort_index()
        )
        np.testing.assert_allclose(observed_scores, expected_scores)
        # Execute the actual downstream load cell against a changed annotation;
        # restore the good checkpoint so saved successful artifacts remain usable.
        index, review_cell = tagged_code_cell(
            documents[NOTEBOOK_NAMES[2]], "sclucid:downstream-load"
        )
        changed = annotated.copy()
        changed.obs["cell_type"] = changed.obs["cell_type"].astype(str)
        changed.obs.loc[changed.obs_names[0], "cell_type"] = "changed"
        try:
            changed.write_h5ad(annotated_path)
            try:
                exec(
                    compile(review_cell, f"{NOTEBOOK_NAMES[2]}:cell{index}:stale-check", "exec"),
                    namespaces[NOTEBOOK_NAMES[2]],
                )
            except ValueError as exc:
                assert "stale" in str(exc).lower(), str(exc)
            else:
                raise AssertionError("Changed annotation was accepted")
        finally:
            annotated.write_h5ad(annotated_path)
        report.update(
            status="PASS",
            de_rows=len(de),
            finite_de_pvalues=int(np.isfinite(de["pvals"]).sum()),
            score_tests=len(score_tests),
            finite_score_pvalues=int(np.isfinite(score_tests["p_value"]).sum()),
            independent_checks=[
                "full_gene_counts",
                "composition_counts",
                "sample_score_means",
                "stale_annotation_rejected",
            ],
            output_dirs={key: str(value) for key, value in output_dirs.items()},
        )
    except Exception as exc:
        report.update(status="FAILED", error=f"{type(exc).__name__}: {exc}")
        raise
    finally:
        (root / "smoke_report.json").write_text(json.dumps(report, indent=2) + "\n")
        plt.close("all")
    return report


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--malignancy", action="store_true", help="Exercise infercnvpy and synthetic manual review"
    )
    parser.add_argument(
        "--annotation",
        action="store_true",
        help="Exercise local CellTypist, marker evidence, reviewed handoff and split/reclustering",
    )
    args = parser.parse_args(argv)
    root = Path(tempfile.mkdtemp(prefix="sclucid-notebook-smoke-"))
    print("Synthetic workspace:", root, flush=True)
    os.environ["SCLUCID_PROJECT_ROOT"] = str(root)
    os.environ["SCLUCID_RUNTIME_DIR"] = str(root / "runtime")
    os.environ["MPLCONFIGDIR"] = str(root / "runtime" / "matplotlib")
    report = run_smoke(root, annotation=args.annotation, malignancy=args.malignancy)
    print(
        "PASS", len(report["cells"]), "code cells; report:", root / "smoke_report.json", flush=True
    )


if __name__ == "__main__":
    main()
