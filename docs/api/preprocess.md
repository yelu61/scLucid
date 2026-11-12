# Preprocess API

This page is generated at build time with `mkdocstrings`. The Markdown source is
intentionally small; the rendered documentation below is pulled from the current
Python objects and docstrings.

The new main path is `recommend_preprocess_policy()` followed by explicit
`apply_preprocess_policy()`. It preserves counts, full-gene normalized
expression, discovery representation, and optional integration representation
as distinct consumer contracts. `run_preprocessing()` remains available during
the compatibility window. Save the final object with
`save_run_evidence_h5ad(..., upstream={"qc": qc_delivery["bundle"]})` to retain
both preprocessing and QC evidence links; see
[Planning And Run Review API](decision.md#qcpreprocess-evidence-persistence).

::: scLucid.preprocess.policy
    options:
      show_root_heading: true

::: scLucid.preprocess
    options:
      show_submodules: false
