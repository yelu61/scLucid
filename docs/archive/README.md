# Documentation Archive

Everything under this directory is historical provenance, not a current user or
implementation contract.

- `marker_curation/` preserves the batch-level evidence used to build the live
  queues in `docs/marker_resources/`.
- `legacy_reviews_202609/` preserves September 2026 reliability, notebook alignment,
  and initial sample-task review notes/evidence superseded by `docs/DESIGN_FREEZE.md`,
  `docs/api/research.md`, and `docs/roadmap/`.
- `roadmap_phases/` preserves `PHASE_1`–`PHASE_8` topic playbooks archived during
  the 2026-12-10 cleanup in favor of `docs/DESIGN_FREEZE.md` and
  `docs/roadmap/M0_R04_SPRINT_LOCK.md`.

Superseded design notes, the retired Sphinx source (2026-11-12), and the legacy
root `.archive/` snapshot (2026-09 split notebooks and retired Dash web prototype,
removed from the active working tree on 2026-12-10) remain in Git history (`sprint-r04-baseline`).
Their maintained replacements are the design freeze charter, strategic plan,
claim–evidence map, roadmap, Markdown user guides and API pages. Marker curation,
legacy review, and phase records remain archived here.

When archived text conflicts with current behavior, use code and tests first,
then maintained API/user documentation, current implementation policy, and the
canonical roadmap. Do not edit archived material to describe new behavior;
update its maintained successor instead.
