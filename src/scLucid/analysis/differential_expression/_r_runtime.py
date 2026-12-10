"""Content-bound, single-threaded R bridge for the two Q04 count models."""

from __future__ import annotations

import logging
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from ...tools.trajectory._runtime import (
    _record,
    _thread_environment,
    trajectory_backend_environment,
)

_SCRIPT = Path(__file__).with_name("pseudobulk_de.R")
_PACKAGES = {
    "edger_qlf": ("edgeR", "limma", "statmod", "splines"),
    "limma_voom": ("edgeR", "limma", "statmod"),
}


def pseudobulk_backend_environment(method, *, rscript="Rscript"):
    """Re-read Rscript, R libraries, loaded package trees/DLLs and the DE script."""
    if method not in _PACKAGES:
        raise ValueError(f"Unknown R pseudobulk method: {method}")
    try:
        identity = trajectory_backend_environment(rscript=rscript, packages=_PACKAGES[method])
    except subprocess.CalledProcessError as exc:
        raise RuntimeError(f"{method} R environment probe failed: {exc.stderr}") from exc
    identity.update(method=method, script={"name": _SCRIPT.name, **_record(_SCRIPT)})
    return identity


def run_r_pseudobulk(counts, design, *, method, rscript, p_adjust_method):
    """Pass numeric matrices only. Patient, condition and gene labels stay in Python."""
    if not counts.index.equals(design.index):
        raise ValueError("Pseudobulk design rows must match the count specimens in order")
    identity = pseudobulk_backend_environment(method, rscript=rscript)
    adjustment = {"fdr_bh": "BH", "bonferroni": "bonferroni"}[p_adjust_method]
    with TemporaryDirectory(prefix="sclucid-q04-") as tmp:
        root = Path(tmp)
        np.savetxt(root / "counts.tsv", counts.to_numpy().T, delimiter="\t", fmt="%d")
        np.savetxt(root / "design.tsv", design.to_numpy(), delimiter="\t", fmt="%.17g")
        try:
            completed = subprocess.run(
                [identity["executable"], "--vanilla", str(_SCRIPT), method, adjustment],
                cwd=root,
                env=_thread_environment(),
                check=True,
                capture_output=True,
                text=True,
                timeout=600,
            )
        except subprocess.CalledProcessError as exc:
            raise RuntimeError(f"{method} failed in R: {exc.stderr.strip()}") from exc
        if completed.stderr:
            logging.getLogger(__name__).warning("%s: %s", method, completed.stderr.strip())
        result = pd.read_csv(root / "results.tsv", sep="\t", float_precision="round_trip")
    if pseudobulk_backend_environment(method, rscript=rscript) != identity:
        raise RuntimeError(f"{method} R environment or script changed during execution")
    if list(result) != ["row_id", "logfoldchanges", "scores", "pvals", "pvals_adj"] or not (
        np.array_equal(result.pop("row_id"), np.arange(1, counts.shape[1] + 1))
    ):
        raise ValueError(f"{method} returned an incomplete or misaligned gene table")
    result.index = counts.columns
    return result.astype(float)
