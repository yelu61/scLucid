"""Export source-bound research review drafts without changing analytical runs."""

from __future__ import annotations

import json
import re
import shutil
import tempfile
from copy import deepcopy
from pathlib import Path

import numpy as np
import pandas as pd

from ..utils._table_io import write_table
from .feedback import read_research_run, read_task_output
from .store import IntegrityError, file_record, write_json

_ID = re.compile(r"[A-Za-z][A-Za-z0-9_-]*")
_ASSESSMENTS = {
    "observed_association",
    "no_association_detected",
    "conflicting_evidence",
    "not_estimable",
    "not_assessed",
}


def _text(value):
    return isinstance(value, str) and bool(value.strip())


def _select(table, where):
    if not isinstance(where, dict) or set(where) - set(table.columns):
        raise ValueError("Evidence selectors must name existing table columns")
    mask = pd.Series(True, index=table.index)
    for column, value in where.items():
        if not isinstance(value, (str, int, float, bool)) or (
            isinstance(value, float) and not np.isfinite(value)
        ):
            raise ValueError("Evidence selectors require finite scalar values")
        mask &= table[column].eq(value).fillna(False)
    positions = np.flatnonzero(mask.to_numpy())
    if not len(positions):
        raise ValueError("Evidence selector matches no rows; retain the question as not assessed")
    return table.iloc[positions].copy(), positions.tolist()


def _plot(frame, recipe, path):
    """Plot declared sample measurements or supplied effects; never recompute inference."""
    import matplotlib.pyplot as plt

    with plt.rc_context({"font.family": "DejaVu Sans", "svg.fonttype": "none", "pdf.fonttype": 42}):
        height = max(4.2, 0.23 * len(frame) + 1.1) if recipe["kind"] == "enrichment" else 4.2
        fig, ax = plt.subplots(figsize=(7.4, height))
        try:
            if recipe["kind"] == "paired":
                unit, condition, value = (
                    recipe[k] for k in ("unit_col", "condition_col", "value_col")
                )
                conditions = recipe["conditions"]
                if (
                    not isinstance(conditions, list)
                    or len(conditions) != 2
                    or len(set(conditions)) != 2
                    or not all(_text(c) for c in conditions)
                    or frame[[unit, condition]].isna().any().any()
                    or not frame[condition].isin(conditions).all()
                    or frame.duplicated([unit, condition]).any()
                ):
                    raise ValueError(
                        "Paired plots require one row per actual unit/condition and two declared conditions"
                    )
                values = pd.to_numeric(frame[value], errors="raise").to_numpy(float)
                if np.isinf(values).any():
                    raise ValueError("Infinite measurements are not plottable")
                if "eligible" in frame:
                    if (
                        not pd.api.types.is_bool_dtype(frame.eligible)
                        or frame.eligible.isna().any()
                    ):
                        raise ValueError("Figure coverage must be explicit boolean eligibility")
                    frame = frame.copy()
                    frame.loc[~frame.eligible, value] = np.nan
                pairs = frame.pivot(index=unit, columns=condition, values=value).reindex(
                    columns=conditions
                )
                for values in pairs.to_numpy(float):
                    ax.plot([0, 1], values, color="#89939D", alpha=0.55, linewidth=0.9)
                    ax.scatter([0, 1], values, c=["#0072B2", "#D55E00"], s=19, zorder=3)
                audit = {
                    "units": len(pairs),
                    "complete_pairs": int(pairs.notna().all(axis=1).sum()),
                    "missing_measurements": int(pairs.isna().sum().sum()),
                }
                ax.set_xticks([0, 1], conditions)
                ax.set_xlim(-0.2, 1.2)
                ax.set_ylabel(recipe["axis_label"])
                ax.set_xlabel(
                    f"{audit['complete_pairs']}/{audit['units']} complete pairs; missing values retained"
                )
            elif recipe["kind"] == "effects":
                label = recipe["label_col"]
                if frame[label].isna().any() or frame[label].duplicated().any():
                    raise ValueError(
                        "Effect labels must be unique; select one contrast and measurement scale"
                    )
                for column in ("score", "condition1", "condition2", "feature_type"):
                    if column in frame and frame[column].nunique(dropna=False) > 1:
                        raise ValueError(
                            "Do not pool different contrasts or measurement scales in one effect panel"
                        )
                numbers = frame[["difference", "ci_low", "ci_high"]].to_numpy(float)
                if np.isinf(numbers).any():
                    raise ValueError("Infinite effect estimates are not plottable")
                for y, (estimate, low, high) in enumerate(numbers):
                    if np.isfinite(low) and np.isfinite(high):
                        if not np.isfinite(estimate) or not low <= estimate <= high:
                            raise ValueError("Confidence interval does not contain its estimate")
                        ax.plot([low, high], [y, y], color="#0072B2", linewidth=1.8)
                    if np.isfinite(estimate):
                        ax.scatter([estimate], [y], c="#0072B2", s=28, zorder=3)
                labels = frame[label].astype(str).tolist()
                if "status" in frame:
                    labels = [
                        f"{label} [{status}]" if status != "ok" else label
                        for label, status in zip(labels, frame.status)
                    ]
                ax.set_yticks(range(len(frame)), labels)
                ax.invert_yaxis()
                ax.axvline(0, color="#999999", linestyle="--", linewidth=0.8)
                ax.set_xlabel(recipe["axis_label"])
                audit = {
                    "rows": len(frame),
                    "finite_estimates": int(np.isfinite(numbers[:, 0]).sum()),
                    "complete_intervals": int(np.isfinite(numbers).all(axis=1).sum()),
                }
            elif recipe["kind"] in {"volcano", "enrichment"}:
                for column in (
                    "group",
                    "condition1",
                    "condition2",
                    "collection_id",
                    "query_sha256",
                    "background_sha256",
                ):
                    if column in frame and frame[column].nunique(dropna=False) > 1:
                        raise ValueError(
                            "Select one contrast, population and enrichment family per panel"
                        )
                threshold = recipe["q_threshold"]
                if (
                    isinstance(threshold, bool)
                    or not isinstance(threshold, (int, float))
                    or not np.isfinite(threshold)
                    or not 0 < threshold <= 1
                ):
                    raise ValueError("Figure q_threshold must be in (0, 1]")
                q = pd.to_numeric(frame[recipe["q_col"]], errors="raise").to_numpy(float)
                if np.isinf(q).any() or ((q < 0) | (q > 1)).any():
                    raise ValueError("Adjusted P values must be in [0, 1] or missing")
                floor = np.finfo(float).tiny
                strength = -np.log10(np.maximum(q, floor))
                audit = {
                    "rows": len(frame),
                    "missing_adjusted_p": int(np.isnan(q).sum()),
                    "zero_adjusted_p": int((q == 0).sum()),
                    "display_p_floor": floor,
                }
                if recipe["kind"] == "volcano":
                    cutoff = recipe["min_abs_effect"]
                    if (
                        isinstance(cutoff, bool)
                        or not isinstance(cutoff, (int, float))
                        or not np.isfinite(cutoff)
                        or cutoff < 0
                    ):
                        raise ValueError("Figure min_abs_effect must be finite and nonnegative")
                    effects = pd.to_numeric(frame[recipe["effect_col"]], errors="raise").to_numpy(
                        float
                    )
                    if np.isinf(effects).any():
                        raise ValueError("Infinite effect estimates are not plottable")
                    finite = np.isfinite(q) & np.isfinite(effects)
                    selected = finite & (q <= threshold) & (np.abs(effects) >= cutoff)
                    up, down = selected & (effects > 0), selected & (effects < 0)
                    for mask, color, label in (
                        (finite & ~up & ~down, "#AAB0B6", "Outside declared selection"),
                        (down, "#0072B2", f"Down ({int(down.sum())})"),
                        (up, "#D55E00", f"Up ({int(up.sum())})"),
                    ):
                        ax.scatter(
                            effects[mask],
                            strength[mask],
                            s=8,
                            c=color,
                            alpha=0.65,
                            edgecolors="none",
                            label=label,
                        )
                    ax.axhline(-np.log10(threshold), color="#777777", linestyle="--", linewidth=0.7)
                    for x in (-cutoff, cutoff):
                        ax.axvline(x, color="#777777", linestyle="--", linewidth=0.7)
                    ax.set_xlabel(recipe["axis_label"])
                    ax.set_ylabel("−log10(adjusted P)")
                    ax.legend(frameon=False, fontsize=8)
                    audit.update(
                        finite_estimates=int(finite.sum()),
                        selected_up=int(up.sum()),
                        selected_down=int(down.sum()),
                    )
                else:
                    labels = frame[recipe["label_col"]]
                    if len(frame) > 100 or labels.isna().any() or labels.duplicated().any():
                        raise ValueError(
                            "Enrichment panels require at most 100 unique nonmissing terms"
                        )
                    order = np.argsort(q, kind="stable")
                    colors = np.where(q[order] <= threshold, "#0072B2", "#AAB0B6")
                    ax.scatter(strength[order], np.arange(len(frame)), s=22, c=colors)
                    ax.set_yticks(np.arange(len(frame)), labels.iloc[order].astype(str), fontsize=8)
                    ax.invert_yaxis()
                    ax.axvline(-np.log10(threshold), color="#777777", linestyle="--", linewidth=0.7)
                    ax.set_xlabel(recipe["axis_label"])
                    audit.update(
                        displayed_terms=len(frame), significant_terms=int((q <= threshold).sum())
                    )
            else:
                raise ValueError("Unknown figure kind")
            ax.set_title(recipe["title"], loc="left", fontsize=11)
            ax.spines[["top", "right"]].set_visible(False)
            fig.tight_layout()
            for suffix in ("svg", "pdf", "png"):
                fig.savefig(path.with_suffix(f".{suffix}"), dpi=180, bbox_inches="tight")
            return audit
        finally:
            plt.close(fig)


def export_research_review(store_root, run_id, output_dir, *, author, findings=(), figures=()):
    """Export an immutable draft with verified table-row references and optional figures.

    Findings are caller-supplied interpretations, never automatically certified.
    Every finding declares ``id``, ``question``, ``assessment``, ``answer``,
    ``evidence`` (task_id/output/where selectors), ``limitations`` and ``next_step``.
    Observed/conflicting evidence needs at least one verified table reference.
    Figures use explicit ``paired``, ``effects``, ``volcano`` or ``enrichment`` recipes; source tables, exact
    zero-based row positions and hashes accompany all exports. Analytical history
    and source expression matrices are not modified or copied. No-clobber output
    directories keep review drafts separate from sealed computational runs.
    """
    if not _text(author):
        raise ValueError("Declare the draft author; export does not imply researcher approval")
    # Reject non-JSON declarations and detach caller-owned data before any writes.
    findings, figures = deepcopy(list(findings)), deepcopy(list(figures))
    json.dumps([findings, figures], allow_nan=False)
    root = Path(store_root).expanduser().resolve()
    run = read_research_run(root, run_id)
    if run["schema_version"] != "research-v0.2":
        raise ValueError("Explicitly migrate legacy runs before exporting a v0.2 review")
    run_hash = file_record(root / "runs" / run_id / "run.json")
    requested = Path(output_dir).expanduser()
    if requested.exists() or requested.is_symlink():
        raise FileExistsError("Review output must not exist; choose a new directory")
    target = requested.resolve()
    target.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(tempfile.mkdtemp(prefix=f".{target.name}-", dir=target.parent))
    tables, bindings = {}, {}

    def evidence(reference):
        if not isinstance(reference, dict) or set(reference) != {"task_id", "output", "where"}:
            raise ValueError("Evidence requires task_id, output and an explicit where selector")
        tid, output = reference["task_id"], reference["output"]
        if any(not isinstance(v, str) or not _ID.fullmatch(v) for v in (tid, output)):
            raise ValueError("Invalid evidence task or output identifier")
        task = run["tasks"].get(tid)
        if not task or task["status"] != "COMPLETED" or output not in task["outputs"]:
            raise ValueError("Evidence must reference a completed task's actual output")
        key = (tid, output)
        if key not in tables:
            table = read_task_output(root, run_id, tid, output)
            if not isinstance(table, pd.DataFrame) or not table.columns.is_unique:
                raise ValueError("Review row references require a table with unique columns")
            tables[key] = table
            stem = f"{tid}/{output}"
            (staging / "tables" / tid).mkdir(parents=True, exist_ok=True)
            table.to_csv(staging / "tables" / f"{stem}.csv", index=False)
            write_table(staging / "tables" / f"{stem}.json", table)
            bindings[stem] = {
                "task_id": tid,
                "output": output,
                "question_ids": task["question_ids"],
                "source": task["outputs"][output],
                "rows": len(table),
                "csv": f"tables/{stem}.csv",
                "table_json": f"tables/{stem}.json",
            }
        selected, positions = _select(tables[key], reference["where"])
        return selected, {
            **reference,
            "row_positions": positions,
            "source_sha256": task["outputs"][output]["sha256"],
            "table": f"{tid}/{output}",
        }

    try:
        items, ids = [], set()
        for finding in findings:
            required = {
                "id",
                "question",
                "assessment",
                "answer",
                "evidence",
                "limitations",
                "next_step",
            }
            if not isinstance(finding, dict) or set(finding) != required:
                raise ValueError(f"Each finding requires {sorted(required)}")
            fid = finding["id"]
            if not isinstance(fid, str) or not _ID.fullmatch(fid) or fid in ids:
                raise ValueError("Finding IDs must be unique simple names")
            ids.add(fid)
            if (
                finding["assessment"] not in _ASSESSMENTS
                or not all(_text(finding[k]) for k in ("question", "answer", "next_step"))
                or not isinstance(finding["limitations"], list)
                or not finding["limitations"]
                or not all(_text(v) for v in finding["limitations"])
                or not isinstance(finding["evidence"], list)
            ):
                raise ValueError("Declare bounded assessment, answer, limitations and next step")
            if (
                finding["assessment"]
                in {"observed_association", "no_association_detected", "conflicting_evidence"}
                and not finding["evidence"]
            ):
                raise ValueError("An observed or conflicting finding needs actual table evidence")
            items.append({**finding, "evidence": [evidence(ref)[1] for ref in finding["evidence"]]})
        panels, ids = [], set()
        for recipe in figures:
            common = {"id", "kind", "title", "axis_label", "evidence", "caption"}
            extra = {
                "paired": {"unit_col", "condition_col", "value_col", "conditions"},
                "effects": {"label_col"},
                "volcano": {"effect_col", "q_col", "q_threshold", "min_abs_effect"},
                "enrichment": {"label_col", "q_col", "q_threshold"},
            }
            if (
                not isinstance(recipe, dict)
                or recipe.get("kind") not in extra
                or set(recipe) != common | extra[recipe["kind"]]
            ):
                raise ValueError("Declare all fields for the selected figure recipe")
            fid = recipe["id"]
            if not isinstance(fid, str) or not _ID.fullmatch(fid) or fid in ids:
                raise ValueError("Figure IDs must be unique simple names")
            ids.add(fid)
            if not all(_text(recipe[k]) for k in ("title", "axis_label", "caption")):
                raise ValueError(
                    "Figures need explicit titles, scale labels and interpretation captions"
                )
            frame, reference = evidence(recipe["evidence"])
            (staging / "figures").mkdir(exist_ok=True)
            audit = _plot(frame, recipe, staging / "figures" / fid)
            panels.append(
                {
                    **recipe,
                    "evidence": reference,
                    "coverage": audit,
                    "files": {
                        suffix: f"figures/{fid}.{suffix}" for suffix in ("svg", "pdf", "png")
                    },
                }
            )
        record = {
            "schema_version": "research-review-v0.1",
            "author": author,
            "research_status": "REVIEW_REQUIRED",
            "scientific_validation": "NOT_EVALUATED",
            "interpretation_status": "CALLER_SUPPLIED_DRAFT",
            "source_run": {"store_root": str(root), "run_id": run_id, **run_hash},
            "catalog_version": run["specification"]["catalog_version"],
            "research": run["specification"]["research"],
            "execution_status": run["execution_status"],
            "feedback": run["feedback"],
            "tables": bindings,
            "findings": items,
            "figures": panels,
        }
        write_json(staging / "review.json", record)
        write_json(staging / "research_spec.json", run["specification"])
        lines = [
            f"# {record['research']['question']}",
            "",
            f"Entry: {record['research']['entry']}; run: {run_id}; execution: {run['execution_status']}.",
            f"Draft author: {author}.",
            "",
            "**REVIEW_REQUIRED. Caller-supplied interpretation; scientific validation NOT_EVALUATED.**",
            "",
            "[Evidence bindings and exact row positions](review.json) · [Research specification](research_spec.json)",
            "",
            "## Answers to review",
            "",
        ]
        if not items:
            lines += [
                "No interpretation supplied. Completed tasks alone do not answer the research question.",
                "",
            ]
        for item in items:
            lines += [
                f"### {item['question']}",
                "",
                f"Assessment: {item['assessment']}.",
                "",
                item["answer"],
                "",
            ]
            for ref in item["evidence"]:
                binding = bindings[ref["table"]]
                lines.append(
                    f"- Evidence: [{ref['task_id']}/{ref['output']}]({binding['csv']}); "
                    f"selector `{json.dumps(ref['where'], ensure_ascii=False)}`; {len(ref['row_positions'])} rows."
                )
            lines += [
                "",
                *[f"- Limit: {v}" for v in item["limitations"]],
                "",
                f"Next step: {item['next_step']}",
                "",
            ]
        lines += ["## Figures and source data", ""]
        for panel in panels:
            lines += [
                f"### {panel['title']}",
                "",
                f"![{panel['title']}]({panel['files']['png']})",
                "",
                panel["caption"],
                "",
                f"Coverage: `{json.dumps(panel['coverage'])}`.",
                "",
                f"[SVG]({panel['files']['svg']}) · [PDF]({panel['files']['pdf']}) · "
                f"[Source table]({bindings[panel['evidence']['table']]['csv']})",
                "",
            ]
        lines += ["## Task coverage and feedback", ""]
        for task in record["feedback"]["evidence"]:
            lines.append(
                f"- {task['task_id']} ({', '.join(task['question_ids'])}): {task['status']}"
            )
            lines.extend(f"  - {limit}" for limit in task["limitations"])
        lines += [
            "",
            *[f"- {a['task_id']}: {a['action']}" for a in record["feedback"]["actions"]],
            "",
        ]
        for title, field in (
            ("Alternative explanations", "alternatives"),
            ("Unanswered", "unanswered"),
        ):
            lines += [f"## {title}", "", *[f"- {v}" for v in record["research"][field]], ""]
        lines += [
            "Use `revise_research` with explicit decisions to run a revised analysis. This export does not change or approve its source run.",
            "",
        ]
        (staging / "report.md").write_text("\n".join(lines), encoding="utf-8")
        # Check source objects again before publishing, including annotation/table schemas.
        for tid, output in tables:
            read_task_output(root, run_id, tid, output)
        read_research_run(root, run_id)
        if file_record(root / "runs" / run_id / "run.json") != run_hash:
            raise IntegrityError("Source run changed during review export")
        manifest = {
            str(p.relative_to(staging)): file_record(p)
            for p in sorted(staging.rglob("*"))
            if p.is_file()
        }
        write_json(
            staging / "manifest.json", {"schema_version": "research-review-v0.1", "files": manifest}
        )
        if target.exists() or target.is_symlink():
            raise FileExistsError("Review destination appeared during export")
        staging.rename(target)
        return record
    except BaseException:
        shutil.rmtree(staging)
        raise


def read_research_review(output_dir):
    """Verify a review bundle, its sealed source run and every referenced source table."""
    requested = Path(output_dir).expanduser()
    if requested.is_symlink():
        raise IntegrityError("Review bundle cannot be a symlink")
    root = requested.resolve()
    try:
        if any(p.is_symlink() for p in root.rglob("*")):
            raise IntegrityError("Review bundle cannot contain symlinks")
        receipt = json.loads((root / "manifest.json").read_text())
        actual = {
            str(p.relative_to(root)): file_record(p)
            for p in sorted(root.rglob("*"))
            if p.is_file() and p != root / "manifest.json"
        }
        if actual != receipt["files"]:
            raise IntegrityError("Review files changed after export")
        record = json.loads((root / "review.json").read_text())
        source = record["source_run"]
        run = read_research_run(source["store_root"], source["run_id"])
        if file_record(Path(source["store_root"]) / "runs" / source["run_id"] / "run.json") != {
            k: source[k] for k in ("sha256", "bytes")
        }:
            raise IntegrityError("Review source run binding changed")
        for binding in record["tables"].values():
            if run["tasks"][binding["task_id"]]["outputs"][binding["output"]] != binding["source"]:
                raise IntegrityError("Review source output binding changed")
            read_task_output(
                source["store_root"], source["run_id"], binding["task_id"], binding["output"]
            )
        return record
    except (OSError, KeyError, TypeError, ValueError) as exc:
        raise IntegrityError("Cannot verify research review bundle") from exc
