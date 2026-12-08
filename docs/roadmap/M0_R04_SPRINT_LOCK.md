# M0 Sprint Lock: R04 Treatment-Response Spine (2026-12-08)

**Date:** 2026-12-08  
**Sprint baseline:** tag `sprint-r04-baseline` (`852d1d0`)  
**Status:** `M0-Lock` complete for the bounded R04 single-spine sprint; `scientific_validation` across all 18 Q families remains `NOT_EVALUATED`.

This lock note operationalizes `M0–M4` into a single-spine 6-week sprint (`G0` → `M0-Lock` → `M1+M3a` → `M3b` → `M3c/M4-Prep`). It keeps existing [Claim–Evidence Map](../CLAIM_EVIDENCE_MAP.md) identifiers (`C1`, `C2`, `C3`, `M0`–`M4`) and does not claim independent scientific acceptance ahead of `M3b`.

---

## 1. Locked R04 Scope and Freeze List

### Primary executable spine
- **Research entry:** `R04` (治疗响应、残留与复发 — paired anti-PD-1 treatment response)
- **Task chain:**
  1. `Q03`: Unit-level captured population composition (`build_composition_features` → `compare_composition_features`, CLR with complete zero-cell roster)
  2. `Q06`: Predefined within-population fixed state score summary and paired comparison (`summarize_sample_scores` → `score_comparison`)
  3. `Q04`: Patient-level pseudobulk DE with multi-backend method competition (`run_pseudobulk_de_from_counts` / `run_pseudobulk_de`)
  4. `Q07`: Tested-universe-bound Hallmark over-representation analysis (`de_enrichment`)
  5. `R` review: Source-linked draft review export (`export_research_review`) and explicit revision ablations (`revise_research`)

### Active Freeze List (Non-Goals until M3b closes)
- **No horizontal Q expansion:** Do not add public adapters for Q16 or expand Q05/Q14, Q08, Q09, Q10, Q11, Q12, Q13, Q15, Q17, or Q18 during this sprint.
- **No legacy gate reopening:** Do not reopen the 83 historical QC/preprocess acceptance bindings or non-chain `API_TRIAGE.md` items (e.g., `T013`).
- **No raw-to-DAG coupling requirement for M3b:** Untouched validation uses audited public count matrices and metadata provenance; full `raw counts → QC/PP → InputRegistry → research DAG` integration stays out of scope for this 6-week sprint.
- **Strict blinding discipline:** Do not download, inspect, or tune on the untouched independent cohort expression counts until the `M3b` code/protocol freeze tag is committed.

---

## 2. Locked Claims, Comparators, and Go/No-Go Stopping Rules

### Candidate claims under test
1. **Primary claim (`C2` — Sensitivity & evidence-handoff discrimination):** Explicit coverage, DE-backend competition, and subpopulation-composition revisions within the R04 chain separate fragile/model-dependent findings from robust signals without relaxing thresholds or selecting the most significant branch.
2. **Foundational claim (`C1` — Statistical design & estimator validity):** Enforcing independent patient units, explicit denominators, and count-appropriate paired models controls cross-replicate empirical FDR in simulation and matches competent patient-level workflows.
3. **Supporting claim (`C3` — Practical reuse):** Recording configuration overhead, cached-node reuse, and analyst review checkpoints across Lee CRC, GSE236581, and the independent cohort.

### Locked Q04 DE comparators (all verified installed locally on 2026-12-08)

| Role | Backend | Local verified version | Notes |
| --- | --- | --- | --- |
| Lightweight OLS baseline | `linear_model_logcpm` | Python `3.11.14` (`statsmodels 0.14.6`, `scipy 1.16.3`) | Existing scLucid paired log2(CPM+0.5) OLS engine |
| Python NB-GLM comparator | Paired `pydeseq2` | `pydeseq2 0.5.3` | Extend to support `block_col` paired patient fixed effects in `run_pseudobulk_de_from_counts` |
| R quasi-likelihood NB comparator | R `edgeR-QLF` | R `4.6.1`, `edgeR 4.10.1` (`/usr/local/bin/Rscript`) | Content-fingerprinted subprocess bridge following `tools/trajectory/_runtime.py` |
| R precision-weighted linear comparator | R `limma-voom` | R `4.6.1`, `limma 3.68.4`, `statmod 1.5.2` | Content-fingerprinted subprocess bridge on identical count aggregates and gene universe |
| Invalid failure-mode baseline | Cell-level DE | — | Synthetic/null anti-pattern reference only; never treated as a competent competitor |
| Optional Q03 reference check | R `speckle::propeller` | R `4.6.1`, `speckle 1.12.0` | Optional sensitivity reference for paired composition if needed |

### Week 3 End Go/No-Go Gate (before touching independent cohort counts)
- **Statistical gate (`C1`):** Controlled synthetic null and mixed-alternative benchmarks must verify empirical FDR control for all competent paired backends (and confirm cell-level misapplication fails as expected). Any statistical failure blocks `M3b` until fixed.
- **Comparative increment gate (`C2`):** Development ablations on `GSE236581` (15 paired CRC patients; coverage revision `20→50`, multi-backend Q04 competition, and T-substate composition sensitivity) must demonstrate concrete, interpretable separation between fragile and robust findings.
- **Stop / Narrowing rule:** If development ablations show negligible diagnostic value over a single standard workflow, **halt the comparative `C2` methodology claim at Week 3** and narrow the manuscript scope to a reproducible evidence-organization software paper before running the independent cohort.

---

## 3. Untouched Independent Cohort Metadata Audit (`M0-Lock`)

**Blinding status:** `METADATA_ONLY_UNTOUCHED` (audited `2026-12-08`; local manifest: `validation_outputs/work/m0_independent_cohort_audit_20261208/independent_cohort_manifest.json`).  
Expression counts were **not** downloaded or inspected; only HTTP `HEAD` availability was verified.

### Primary candidate probe and fallback decision
- **Primary candidate probed:** Bassez et al. (*Nature Medicine* 2021) BioKey Cohort 1 (early breast cancer anti-PD-1).
  - `http://biokey.lambrechtslab.org` returned `HTTP/1.1 502 Bad Gateway`.
  - `https://lambrechtslab.sites.vib.be/en/single-cell` and `/en/data-access` returned `HTTP/2 403` behind Cloudflare.
- **Selected untouched cohort (`SELECTED_FALLBACK: GSE123813_BCC`):**
  - **Study:** Yost et al., *Nature Medicine* 2019 — site-matched pre- vs post-anti-PD-1 monotherapy tumor biopsies in basal cell carcinoma (BCC).
  - **Counts URL (HTTP `HEAD` only):** `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE123nnn/GSE123813/suppl/GSE123813_bcc_scRNA_counts.txt.gz` → `HTTP/2 200`, `Content-Length: 105,220,738` bytes, `Last-Modified: Fri, 12 Apr 2019 18:34:52 GMT` (not downloaded).
  - **Audited metadata files:**
    - `GSE123813_bcc_all_metadata.txt.gz`: `1,384,659` bytes, SHA-256 `8fad3be2c9777f9b56f7dcade4a54d1d71d6157e8a9f86711e6e75b509bd5235`, `53,030` cells (`7` columns: `cell.id`, `patient`, `treatment`, `sort`, `cluster`, `UMAP1`, `UMAP2`).
    - `GSE123813_bcc_tcell_metadata.txt.gz`: `844,303` bytes, SHA-256 `baf6e34744ba110f869cf348aa83525bd20fc6ca3c3b572f2255610cd16c981e`, `33,106` cells (`6` columns: `cell.id`, `patient`, `treatment`, `cluster`, `UMAP1`, `UMAP2`).

### Audited pairing, coverage, and denominator constraints
- **Patients and pairing:** `11` unique BCC patients (`su001`–`su010`, `su012`), `11/11` complete `pre`/`post` pairs (`22` paired specimens).
- **T-cell alignment:** All `33,106` rows in `tcell_metadata` match `all_metadata` 1-to-1 on `cell.id`, corresponding exactly to the 6 T-cell clusters in `all_metadata` (`CD8_mem_T_cells`, `CD4_T_cells`, `Tregs`, `CD8_act_T_cells`, `CD8_ex_T_cells`, `Tcell_prolif`).
- **T-cell coverage per specimen (`tcell_metadata`):** `min = 91`, `median = 1055.0`, `max = 4985`; **`11/11` complete pairs pass both `min_cells >= 20` and `min_cells >= 50`**.
- **T-cell substate universe (`9` clusters in `tcell_metadata`):** `Th17` (`8,210`), `CD8_mem` (`6,135`), `Naive` (`5,197`), `Tregs` (`4,530`), `CD8_act` (`3,888`), `Tfh` (`2,805`), `CD8_ex` (`1,264`), `CD8_eff` (`775`), `CD8_ex_act` (`302`).
- **Critical FACS sort-gate constraint discovered at audit:** `all_metadata` pools specimens with heterogeneous `sort` gates (`CD45+ CD3+`, `CD3-`, `CD45+ CD3-`, `CD45- CD3-`, and `NA`; e.g., `su009`, `su010`, and `su012` have `CD45+ CD3+` captures only). Therefore:
  - **Whole-TME `Q03` composition across `all_metadata` is confounded by sorting tube proportions and is explicitly excluded.**
  - **Prespecified `Q03` universe:** Within-T-cell substate composition across `tcell_metadata` (`9` T-cell substates, T-cell denominator, `11/11` paired patients).
  - **Prespecified `Q04` / `Q06` / `Q07` universe:** Pseudobulk DE across all T cells (`11` pairs) plus prespecified T-substate composition/stratum sensitivity, prespecified T-cell state scores, and Hallmark ORA.
- **Non-overlap audit:** Disjoint from `GSE236581` (CRC, Wu/Li 2024), `Lee GSE132465` (CRC tumor/normal), `Kang GSE96583` (PBMC IFN-β), and `Moncada GSE111672` (PDAC).

---

## 4. Six-Week Sprint Schedule and Exit Gates

| Stage | Target window | Core deliverables | Hard exit gate (DoD) |
| --- | --- | --- | --- |
| **G0** | Completed (`2026-12-08`) | `pyproject.toml` extras fix, 6 logical commits, `origin/master` merge, `sprint-r04-baseline` tag | `git status` clean, remote synced, `run_test_gates.sh` + `audit_public_api.py --check` + `mkdocs build --strict` green |
| **M0-Lock** | Completed (`2026-12-08`) | `M0_R04_SPRINT_LOCK.md` + `independent_cohort_manifest.json` (`GSE123813`, blinded metadata only) | Claims, comparators, Go/No-Go gate, and untouched cohort manifest locked without viewing independent counts |
| **M1+M3a** | Weeks 2–3 | 1. Add paired `pydeseq2` + R `edgeR-QLF` / `limma-voom` support to `run_pseudobulk_de_from_counts` & Q04;<br>2. Expand DE null/mixed-alternative benchmark;<br>3. Run `GSE236581` 3-axis sensitivity ablation (coverage, DE backend, T-substate) | Synthetic empirical FDR verified; Week 3 Go/No-Go decision recorded before touching `GSE123813` counts |
| **M3b** | Weeks 4–5 | Freeze protocol tag `m3b-r04-freeze-v1` → stream `GSE123813` counts → one-shot R04 run (`Q03` + `Q06` + `Q04` multi-backend + `Q07` + sensitivity + `R` review) → independent verification & `CLAIM_EVIDENCE_MAP.md` update | Complete immutable evidence bundle archived as observed (no post-hoc threshold tuning) |
| **M3c / M4-Prep** | Week 6 | Lightweight `C3` reuse accounting + final manuscript figure-to-evidence mapping + M4 release checklist | Ready for `M4` manuscript assembly and `v0.2.0` packaging without further scope creep |
