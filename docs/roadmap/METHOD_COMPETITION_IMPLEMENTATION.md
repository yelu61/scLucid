# Executable method competition increment

Date: 2026-12-02. Status: implemented with source-bound engineering verification. This extends the active
R/Q framework goal; the broader method/independent-benchmark contract remains in
[METHOD_COMPETITION_AND_BENCHMARK.md](METHOD_COMPETITION_AND_BENCHMARK.md).

## Decisions and acceptance

Use the existing shared ArtifactStore and complete research-v0.2 workflows.
Each candidate gets its own sealed research run; common nodes can reuse the
same cache and registered input ancestry. Do not create isolated stores that
lose cross-candidate reuse or silently flatten input ancestry. Add an opt-in
`return_failed=True` to the v0.2 runner so a driver obtains the exact sealed
failure record; default callers continue to receive the original exception.
Planning failures remain distinct because they precede a run record.

Public interfaces:

- `plan_method_competition(specification, store_root=None)` reads/validates only.
- `run_method_candidates(specification, store_root)` freezes the complete design
  and reference content before fitting, executes candidates independently and
  seals `competitions/<competition_id>/competition.json` plus receipt/report.
- `read_method_competition(store_root, competition_id)` verifies sealed history
  and every referenced task output, including outputs not selected for metrics.
- `evaluate_method_candidates(store_root, competition_id)` reads that frozen
  design/results, writes a separate immutable evaluation directory and returns
  its record. No analysis execution, refit, rescaling or automatic winner.
- `read_method_evaluation(store_root, competition_id, evaluation_id)` verifies
  evaluation, competition, selected source bindings and all evaluation outputs.
- `evaluate_numeric_candidates(...)` is the owning pure numeric evaluator.

The first executable schema is `method-competition-v0.1`. It deliberately
supports table-valued numeric targets. Categorical, survival, topology and
calibration benchmarks require their own estimands/evaluators; they are not
silently coerced into this numeric contract.

## Exact declaration schema

Top-level keys: `schema_version`, `question`, `reference`, `candidates`,
`evaluation`. All metadata is strict JSON; unknown fields fail.

- `question`: `research_entry`, `question`, `estimand`, `population`,
  `data_role` (`engineering_simulation`, `development`, `declared_independent_evaluation`),
  `limitations` (nonempty string list).
- `reference`: `path` (absolute round-trip table JSON), `provenance` (text),
  `contract` with `target_id`, `reference_kind` (`synthetic_order`, `external_fixed`,
  `unavailable`), `quantity_id`, `scale_id`, `value_unit`, `provenance`.
  The table has exactly `observation_id`, `sample_id`, `unit_id`,
  `reference_value`, `reference_status` (`available`/`unavailable`). IDs are
  nonempty strings; observation IDs unique, one sample belongs to one unit.
  The roster is nonempty even for unavailable truth. Raw missing truth stays NA.
- `candidates`: at least two records, unique simple `id`; at least one declared
  `role=baseline`. Each has `id`, `role` (`baseline`/`challenger`), `applicability`
  (`eligible`/`not_applicable`), nonempty `reason`, `workflow` (complete v0.2 or
  null only when not applicable), `outputs` (below, or null only when not applicable),
  `method` (below). Different configurations remain distinct declared candidates.
- `method`: `method_id`, `implementation_provenance`, `adoption_evidence`,
  `maintenance_evidence`, `representation_id`, `supervision_id`, `quantity_id`,
  `scale_id`, `value_unit`, `known_training_unit_ids` (unique string list).
  Provenance and unknown training exposure are declarations, not verified truth.
- `outputs`: `task`, `values_port`, `identities_port`, `observation_key`,
  `sample_key`, `unit_key`, `value_key`, `eligibility` (null or
  `{column, allowed_values}` with JSON scalar allowed values), `components`
  (null or `{column, inventory_port, inventory_column}`), `single_component_id`
  (nonempty string iff components is null, otherwise null). Every port is an
  actual table port from the SAME declared task. All native components are read
  from the inventory; no best-component filtering or pooling. The identity table
  maps observations to samples/units; conflicting mappings are rejected.
- `evaluation`: `metrics` (nonempty unique list of `{name,min_pairs}`), `mode`
  (`within_unit`/`across_units`), `comparability` (`matched`/`mixed_descriptive`).
  Metrics: `signed_spearman` (min_pairs >=3), `mae` or `rmse` (min_pairs >=1).
  Error metrics require matching quantity/scale/unit; no fitted transformation.
  Matched comparisons require equal representation and supervision declarations.
  Across-unit evaluation requires exactly one observation per unit and rejects
  repeated units; per-unit results require an explicit `within_unit` declaration.
  Selection is always `not_performed`.

## Execution, evidence and failure contract

The plan records candidate-specific eligibility; an unavailable/ineligible
candidate does not disappear or prevent other eligible candidates from running.
Invalid top-level schema/identities/reference/output bindings block the whole
declaration. Candidate workflow eligibility failures are retained as `BLOCKED`.
Explicit not-applicable candidates retain their supplied reason.

Before the first fit, freeze the complete specification, source/software
identity, resolved candidate input records and reference hash. Store an owned
exact reference snapshot for future evaluations; never expose it to candidate
analysis inputs. Recheck source/reference/all resolved inputs before and after
each candidate, and before sealing. Drift invalidates the competition and blocks
remaining candidates; no valid evaluation may follow. Use original frozen
references, not replanned new input bytes. Preserve registry/parent bindings.
Each successful or sealed failed run must match the candidate specification and
source identity. Ordinary method failures continue to the next candidate.
Every candidate task's external backend probe is also frozen before the first
fit, rechecked around candidate execution and matched to the sealed run's
`external_environments`. Completed runs require the exact task inventory;
failed runs may retain a consistent registered subset. A backend unavailable
during initial freeze blocks only that candidate; later identity drift invalidates
the competition. This detects a changed backend even if restored after its run.
Shared store mutation outside the declared serial execution model is unsupported.

Known training/evaluation-unit overlap and reference-byte identity in any
registered input ancestry block a declared independent evaluation. This cannot
detect undocumented past model exposure or hidden labels; retain
`DECLARED_NOT_INDEPENDENTLY_VERIFIED` and scientific `NOT_EVALUATED`.

Readers verify receipt/report, all competition files and the exact referenced
research run hashes, then every available task output using public readers.
Local input-reference manifests and their complete registered parent closure
are checked against frozen metadata, including when external inputs are gone.
History reading needs no current external input files or backend installation.
New histories bind run environments to `candidate_external_environments` without
probing current installations. Earlier histories lacking this field remain
readable, without claiming that their backend identities were frozen before fitting.
Evaluation binds the immutable competition and current evaluator implementation;
it never modifies the analysis run. Each evaluation has its own complete file
inventory/receipt. Candidate sources remain pinned by their research run records.

## Ownership and verification

| Surface | Owner | Required evidence |
| --- | --- | --- |
| `research/competition.py`, driver tests | driver implementer | all candidates retained; exact run identity; input drift; cache reuse; full artifact tamper checks; no external input needed for history |
| `research/competition_metrics.py`, numeric tests | numeric implementer | signed/tied-rank and error oracles; full unit denominators; NA/failed/null/component coverage; strict IDs/types; input immutability |
| `research/competition_evaluation.py`, exports, CLI, runner hook, examples | root | frozen-only evaluation; all components/identity mapping; no refit; failure+baseline+challenger example; CLI and save/readback |
| scoped review and design feedback | independent reviewer | source/role leakage, incomplete candidate ledger, unintended method selection |

Complete focused behavioral regressions and required repository gates, API
inventory, formatting and strict docs. Run a new synthetic comparison through
the public CLI/Python surface, including repeat reuse, failed and not-applicable
candidates, full reference denominators and independent numerical oracles.
No real research projects, dependency installs or publication are involved.

## Observed engineering verification

Evidence: `validation_outputs/work/method_competition_workflow_20261202/verification.json`
and its adjacent executable `verify_final.py`. The checked source digest is
`a8d3d410ecf9207dc6609a820072d6c7ac05e5d59a5c838102c1a3107f77c49f`.

- Related regression suite: **757 passed**, no skips; repository gates:
  **101 passed, 1 skipped**. Black/Ruff, whitespace, 1,202-symbol API inventory
  and strict documentation build passed. Warning details remain in logs.
- Public example: three predeclared competitions, nine research runs (including
  three intentionally failed runs), three immutable evaluations. All six task
  ports and 21 evaluation output files were read back; 18 metric/status checks
  matched independent NumPy/SciPy formulas or the declared minimum-pair rule.
- All eight units remain in each candidate denominator. Baseline coverage is
  8/8; the strict rule has 6/8 paired units. Failed/inapplicable support remains
  unknown, not zero. The metric-only revision makes strict MAE non-estimable at
  `min_pairs=7`; it does not recompute successful analysis nodes.
- Exact reevaluation reuses verified outputs. Initial/repeat/revision input
  hashes and 75 historical files are unchanged. Failed candidates are attempted
  once per explicitly new competition; no hidden retry or winner selection.
- Current readers also verified eight historical trajectory runs, 126 ports and
  14 native models without refitting; all 262 historical files remained unchanged.
  Those 2026-12-01 fits retain their original implementation identities.
- Regression protection covers mixed integer/float precision, nullable and
  subnormal JSON readback, nonzero error underflow, strict eligibility states,
  interrupted evaluation retry, source drift, and direct/ancestor reference
  tampering. Original external files can be removed and the store relocated
  without losing verified history.

The example is a coverage-policy comparison of one fixed-score summary function.
It does not compare distinct biological tools or establish their accuracy.
Scientific status stays `NOT_EVALUATED`; no uncertainty interval, automatic
selection, independent benchmark certification or Q-coverage expansion is claimed.
