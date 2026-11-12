# Planning And Run Review API

The decision API is the product-facing layer above module-specific configs and
review summaries.

Recommended sequence:

```python
context = scl.ProjectContext(...)
plan = scl.plan_analysis(adata, context=context)
adata = scl.run_pipeline(adata, plan=plan)
review = scl.review_run(adata)
```

`ProjectContext` is the public alias of `AnalysisContext`; existing code using
`AnalysisContext` remains compatible.

## Project Context

::: scLucid.utils.context.AnalysisContext

## Analysis Plan

::: scLucid.decision.AnalysisPlan

## Decision Card

::: scLucid.decision.DecisionCard

## Run Review

::: scLucid.decision.RunReview

## Plan Analysis

::: scLucid.decision.plan_analysis

## Review Run

::: scLucid.decision.review_run

## QC/Preprocess Evidence Persistence

Use `save_run_evidence_h5ad()` after each explicit policy application. It writes
and verifies a sidecar bundle containing the complete `DecisionCard`, concrete
`QCPolicy` or `PreprocessPolicy`, and serializable `RunEvidence`; the AnnData
matrix remains in H5AD rather than being duplicated into JSON. Current bundles use
schema `1.1.0`; H5AD evidence links and delivery records use the `v2` schemas.
Each apply run stores a `sclucid_policy_output_v1` fingerprint covering cell/gene
identity, obs/var metadata, the count/main matrix, stage representations and raw.
Export and verification recompute that fingerprint, so changing or subsetting the
apply output cannot be hidden by refreshing only the H5AD file hash. Preprocess
export also binds the actual QC compact evidence and QC-output/PP-input lineage.
Counts-only inputs may leave `X` absent; the output fingerprint explicitly records
that absence while continuing to bind `layers["counts"]`. Compacting compares the
complete in-memory RunEvidence, DecisionCard and policy with the verified export;
unexported changes (including limitations) are retained. H5AD arrays are normalized
without lossy string conversion for this comparison; unverifiable values are retained
with a reason. These checks do not change
the persisted schema versions.

```python
qc_delivery = scl.save_run_evidence_h5ad(
    qc_result, "run/qc.h5ad", card=qc_review
)
pp_delivery = scl.save_run_evidence_h5ad(
    pp_result,
    "run/final.h5ad",
    card=pp_review,
    upstream={"qc": qc_delivery["bundle"]},
)
assert scl.verify_h5ad_run_evidence("run/final.h5ad")["status"] == "COMPLETE"
restored = scl.load_run_evidence_bundle("run/preprocess_evidence")
assert isinstance(restored.policy, scl.PreprocessPolicy)
```

Paths in H5AD and bundle manifests are relative. Move the H5AD, its
`.h5ad.evidence.json` delivery record, and referenced bundle directories
together. A missing or modified sidecar makes evidence verification return
`INCOMPLETE`, but does not prevent ordinary matrix inspection with
`read_h5ad()`. Loading a restored policy does not authorize reapplication to a
processed object; the original input fingerprint is still required.

Exports refuse to overwrite existing evidence. Unsupported values, unknown
schemas or fields, hash changes, missing `_COMPLETE.json`, and card/policy/run
ID or stage mismatches raise `EvidenceBundleError`. Older H5AD files containing
only `policy_run_evidence` are reported as `LEGACY_SUMMARY`, not promoted to
complete evidence.

::: scLucid.utils.evidence_bundle
