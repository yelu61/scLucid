# Q16 Kang donor-held-out development pilot

Date: 2026-12-03. This is a project-side vertical cut, preceding a reusable
Q16 adapter. It does not change the 35-adapter catalog or scientific acceptance.

## Frozen question

For CD4 T cells in this experiment, can a model trained from scratch on seven
donors predict the eighth donor's expression response to the same IFN-beta
exposure, given that donor's untreated cells? Kang et al. used 100 U/mL IFN-beta
for six hours, with an untreated aliquot from each donor. This is a **known
stimulus / held-out donor** question, not unseen-drug, unseen-cell-type,
individual-cell fate or ADC response prediction.

Sources: [Kang et al.](https://doi.org/10.1038/nbt.4042),
[author manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC5784859/),
[scGen paper](https://doi.org/10.1038/s41592-019-0494-8),
[official prediction API](https://scgen.readthedocs.io/en/latest/api/reference/scgen.SCGEN.predict.html).

## Design fixed before response scoring

- Input is the previously registered `data/kang2018.pbmc.h5ad`, with SHA256
  `cda9f9237dfa7f68ea6cc8d78cc54c1a45cb6348d5380e51d3d3832f82893005`.
  Use the counts layer, captures 2.1/2.2, explicit demuxlet singlets, and the
  existing `CD4 T cells` annotation. Labels are inherited, not independently
  revalidated; the analysis is conditional on this population definition.
- Eight leave-one-donor-out folds. Both conditions of the evaluation donor are
  absent from model fitting, gene selection and response-vector estimation.
  Untreated cells from that donor are used only as prediction inputs. Its
  stimulated expression is used only after **all** fold predictions are sealed.
- Select 150 training cells per donor and condition by a fixed hash of seed and
  cell ID. This gives the same 2,100-cell, donor-balanced training set to all
  candidates in a fold. Keep all evaluation-donor cells. Sampling is independent
  of expression; the cell roster is frozen before expression is read.
- Normalize each cell by its full measured-gene library to 10,000, then natural
  log1p. Select 2,000 positive-variance genes using training cells only. Values
  passed to models are float32; group means and metrics use float64. Target:
  **mean log-normalized stimulated expression minus mean log-normalized control
  expression**, per donor/gene. This is not log fold change of pseudobulk counts.
- Primary panel: all 2,000 training-selected genes. Secondary panel: 100 genes
  with the largest absolute donor-averaged training response within that panel.
  No held-out DE ranking, response-informed hyperparameter choice or fitted
  transformation is allowed. Panels can differ between folds; methods within
  each fold use exactly the same panel.

## Candidates and runtime

1. No change: predicted response equals zero.
2. Training-donor mean response: equal weight for each of seven donor deltas.
3. scGen, trained from scratch for each fold: 128 hidden units, 20 latent
   dimensions, two layers, dropout 0.1, native KL weight 0.00005; 80 epochs,
   batch size 128, CPU, one thread, fixed seeds, all training cells used for
   fitting, no validation-driven early stopping or tuning. Native latent
   arithmetic is restricted to the declared single CD4 population. No pretrained
   weights or target-donor adaptation are used.

The official scGen source is pinned to commit
`d79e1f04233c30f9a4eb5b8d57718127909807d7` (package metadata 2.1.1).
It is an isolated local source snapshot; the main environment is unchanged.
Upstream LICENSE says GPL-3.0 while package metadata says MIT; retain the actual
license and do not vendor the source into the distributed scLucid package.

An actual synthetic probe found that native fitting works with scvi-tools
1.4.0.post1, but its latent reader expects `qzm/qzv`, whereas scGen returns
`qz_m/qz_v`. The local bridge adds aliases to the **same tensors**. It does not
replace encoder, decoder, loss, optimizer, sampling or response arithmetic.
Record this bridge as part of the candidate identity. Verify native encoder
and decoder arithmetic, and saved-model prediction replay, before reporting
the candidate as executed. This is an adapted author backend, not an unmodified
runtime or a new perturbation model.

## Evaluation and limits

Report response RMSE, MAE and signed Spearman per donor/panel, plus equal-donor
descriptive means. Constant-vector correlations are NA. A failed model retains
its complete planned denominator and failure reason; it is not silently removed.
Save exact cell/gene rosters, training summaries, predictions, checkpoints,
software/source identities, and hashes. Evaluation reads frozen predictions;
it cannot refit a model. Exact reruns verify and reuse sealed fold outputs.

Kang is a development dataset already used in scGen's original research and
earlier scLucid checks. Control and stimulation each have one capture, so their
effects are confounded with capture. Donors share captures and training folds
overlap; do not treat gene/cell counts as biological N, infer independent-run
confidence intervals, select a default winner, or claim external generalization.
One prespecified training seed is a bounded development check, not seed
robustness or convergence certification. Scientific validation remains
`NOT_EVALUATED`, including if a candidate outperforms both baselines.

## Execution

`validation/analysis/run_kang_q16_pilot.py` provides separate `prepare`, `fit`,
`evaluate` and `verify` stages. Preparation freezes the design and roster;
fitting seals each fold and then the complete prediction set; evaluation creates
separate response references and metrics. Never change a frozen protocol in
place. A revised protocol or code requires a new output directory.

## Observed development result

All eight folds completed 80 epochs. Every saved model reproduced its original
predictions exactly, and separate calls to the native encoder/decoder reproduced
the prediction arithmetic. The source input remains unchanged. All 5,071 control
and 4,991 stimulated CD4 cells contribute to their respective donor's held-out
measurement; each fit uses only the frozen 2,100 cells from the other seven donors.

Equal-donor descriptive means, with smaller RMSE/MAE indicating smaller response
error:

| Candidate | 2,000-gene RMSE | 2,000-gene MAE | 2,000-gene Spearman | Top-100 RMSE | Top-100 MAE | Top-100 Spearman |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| No change | 0.241148 | 0.111920 | NA | 0.965107 | 0.788430 | NA |
| Training-donor mean | 0.078648 | 0.058254 | 0.664462 | 0.137526 | 0.103086 | 0.935381 |
| Adapted scGen | 0.082365 | 0.056466 | 0.759785 | 0.155522 | 0.112614 | 0.934194 |

The frozen scGen configuration does **not** improve the primary mean RMSE over
the donor-mean baseline on either panel. It improves whole-panel MAE and signed
rank correlation; these endpoints should not be collapsed into a single winner.
This result does not show that scGen is generally inferior or optimal, and no
hyperparameters were revised after scoring. No-change Spearman is mathematically
undefined, not zero. All three candidates retain all eight donors.

The 20 focused tests include an actual native training/save/reload check,
full-library normalization oracles, equal-donor weighting, held-out-stimulation
invariance, deliberate backend failure, complete missing-prediction denominators,
and frozen-only evaluation/reuse/tamper checks. Lightweight repository gates
passed 101 tests with one pre-existing small-marker-fixture skip.

Evidence root: `validation_outputs/work/q16_kang_pilot_20261203/`:

- `run_v1/protocol.json` and receipt freeze settings, source, software and exact
  fold/cell rosters before fitting.
- `run_v1/fits/` retains gene panels, donor responses, native predictions,
  training histories, checkpoints and per-fold sealed receipts.
- `run_v1/evaluation/` retains separate observed responses, 144 donor/panel/metric
  rows, 18 summary rows and `report.md`.
- `verify_final.py`, `verification.json` and logs bind independent arithmetic,
  source-expression spot checks and exact reuse to the executed code and inputs.

Next work is an independent-data applicability audit and a second bounded reuse
case. Those results should determine whether a public Q16 adapter is warranted.
Broader cell types, repeated seeds, training convergence, novel perturbations and
ADC transport remain unassessed. Scientific validation remains `NOT_EVALUATED`.
