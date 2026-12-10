# scLucid

**A question-driven framework for tumor single-cell research.**

Start with a biological or clinical question, declare the study design, combine
compatible analysis tasks, and return reviewable evidence to the original question.
The current local development catalog is **rq-v2-draft: 8 R entries + R-custom,
18 Q families**. The [generated catalog](research_catalog.md) is synchronized to
the code and lists executable branches separately from scientific validation.
Historical Q1–Q9 and R01–R06 keep their original meanings; use the
[migration map](research_catalog.md#historical-identifiers) when reading old examples.

```mermaid
flowchart TD
    R[Research question] --> D[Design and data eligibility]
    D --> Q[Selected Q tasks]
    Q --> F[Functions and tool adapters]
    F --> E[Estimates, coverage and figures]
    E --> V[Answer, limits and next evidence]
    V -->|Explicit revision| D
    S[Input lineage and artifact store] --> F
    E --> S
```

R entries organize research contexts; Q tasks define bounded analytical
questions; module functions own computation. The scheduler manages dependencies,
provenance and reuse. Research review assesses the actual evidence and unresolved
alternatives. It does not infer scientific success from execution completion.

## Start here

- [Design freeze charter and R04 sprint scope](DESIGN_FREEZE.md)
- [Current R/Q/function catalog](research_catalog.md)
- [Research design and claim boundaries](CLAIM_EVIDENCE_MAP.md)
- [Executable task graphs and review exports](api/research.md)
- [Two real-data chains and remaining gaps](roadmap/CORE_RESEARCH_CHAINS.md)
- [Installation](user/installation.md) and [quickstart](user/quickstart.md)
- [Project context](user/project_context.md) and [reviewing results](user/reviewing_results.md)
- [Roadmap](roadmap/index.md)

## Current scope

QC and preprocessing retain their existing review and scientific acceptance
gates. The research layer composes bounded task branches with explicit input,
measurement and biological-unit declarations. Completed computations and real-data
replay do not establish independent biological validation, causality or clinical utility.

Q16 has a separate development pilot, with no public scheduler adapter. Unsupported
branches remain visible in the catalog and research review. Planned reasoning
contracts are documented separately from actual public APIs.

Read [implementation policy](CURRENT_IMPLEMENTATION_AND_DOCS_POLICY.md) for the
source-of-truth order: code/tests, maintained API guides, implementation snapshots,
plans, then historical audits. Published packages may differ from this development checkout.
