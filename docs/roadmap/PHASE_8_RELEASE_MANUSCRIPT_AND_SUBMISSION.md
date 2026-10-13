# Phase 8: Release and Manuscript Evidence

**Updated**: 2026-09-09.
**Role**: M3 comparative evaluation and M4 packaging; see [Roadmap](index.md).
**Status**: planned deliverables, not achieved publication readiness.

## Scope follows the supported claims

Choose the manuscript question and provisional evidence roles during M0.
Complete a narrow set of C1/C2 claims and separately measured C3 usability evidence
from the [claim map](../CLAIM_EVIDENCE_MAP.md). The first paper does not require
all eight topic phases, every optional adapter, three cancers, a fixed set of six
figures, or a novel biological mechanism.

Using standard methods can support a strong biological application. A software
paper must additionally demonstrate its own reusable methodological or practical
benefit against suitable alternatives. A high-impact visual style is not that
benefit. Journal choice follows the actual contribution and editorial scope;
no journal-tier rule or acceptance guarantee is specified here.

## Evidence package

- Defined research tasks, estimands, independent units and intended-use limits.
- Dataset accessions, access conditions, specimen/unit mappings and evidence roles.
- Discovery/tuning/test splits with reference/atlas overlap checks.
- Frozen protocols, realistic standard/expert comparators and component ablations.
- Applicable simulation and independent empirical results, including failures.
- Analyst-time/intervention and compute records if efficiency is claimed.
- Reproducible scripts, environment information, source tables and linked figures.
- Current module maturity, known limitations and unresolved validation gates.

Use the existing `validation/` layout and evidence registry conventions. Generated
outputs remain under `validation_outputs/`; do not move prior results to make a
new paper layout. Any newly registered protocol preserves earlier gate versions
and results.

## Figure and narrative roles

| Evidence role | What the reader must be able to check |
| --- | --- |
| Problem and comparison | Which tumor research quantity is being estimated, and when a workflow choice can distort it |
| Method and task design | What scLucid changes, its assumptions and admissible alternatives |
| Controlled and independent evaluation | Error/calibration or recovery, uncertainty, comparator fairness, ablations and failure limits |
| Tumor application | A meaningful biological comparison with sample-level evidence and independent replication where claimed |
| Practical utility | Reuse, analyst effort, reproducibility and compute at comparable result quality |

Figure numbers and the final paper title follow observed evidence. Negative
results or a narrower supported scope are acceptable. An application discovery
can strengthen the work but cannot substitute for method validation.

## Release checks

For the scope actually shipped, verify changed behavior, dependency handling,
serialization, compatibility, real-project examples and reproducible source data.
Public research-task APIs are promoted only after distinct project handoffs
establish reuse and the compatibility contract is tested.

QC/preprocess `CORE` still requires its existing full locked acceptance program.
A narrower experimental release must retain `REVIEW` labels and failed/missing
heads; manuscript scope selection does not silently waive release requirements.

The current [initial-preview checklist](index.md#initial-usable-preview) defines
that narrower delivery. Its completion does not establish M3/M4 completion,
independent scientific validation or publication readiness. Missing historical
artifacts must be recovered or regenerated before their results are claimed in
the delivered package; a saved index metric is not a substitute.

All manuscript claims must link to appropriate executed evidence. Record both
where the system helps and where it defers, fails or adds no measurable value.
Distinguish published-reference concordance from independent biological truth.

## Completion and external actions

The internal package is complete when the scoped checks, figures/source data,
reproducibility materials and evidence-supported draft are ready for review.
Release tags, public hosting, DOI deposits, preprints and journal submissions
are separate publication actions, performed when requested under the user's
existing authorization. This plan does not itself publish or submit anything.
