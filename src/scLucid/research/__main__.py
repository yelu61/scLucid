"""Local research CLI: python -m scLucid.research --help."""

import argparse
import json
from pathlib import Path

from . import (
    ArtifactStore,
    InputRegistry,
    evaluate_method_candidates,
    export_research_review,
    get_catalog,
    plan_method_competition,
    plan_research,
    read_method_competition,
    read_method_evaluation,
    read_research_review,
    read_research_run,
    revise_research,
    run_method_candidates,
    run_research,
)


def main(argv=None):
    """Inspect capabilities, validate/run a spec, or inspect immutable local data."""
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("catalog", help="Show all R/Q capabilities and exact supported adapters")
    for command in ["plan", "run"]:
        sub = commands.add_parser(command)
        sub.add_argument("spec", type=Path)
        sub.add_argument("--store", type=Path, required=command == "run")
    for command in ["inventory", "inputs"]:
        sub = commands.add_parser(command)
        sub.add_argument("--store", type=Path, required=True)
    show = commands.add_parser("show")
    show.add_argument("run_id")
    show.add_argument("--store", type=Path, required=True)
    review = commands.add_parser(
        "export-review", help="Export a source-bound research review draft"
    )
    review.add_argument("run_id")
    review.add_argument("--store", type=Path, required=True)
    review.add_argument("--output", type=Path, required=True)
    review.add_argument("--author", required=True)
    review.add_argument("--declarations", type=Path, help="JSON with findings and figures arrays")
    verify_review = commands.add_parser(
        "verify-review", help="Verify an exported draft and its source evidence"
    )
    verify_review.add_argument("output", type=Path)
    revision = commands.add_parser("revise", help="Emit a revised spec to stdout; does not run it")
    revision.add_argument("run_id")
    revision.add_argument("spec", type=Path)
    revision.add_argument("--store", type=Path, required=True)
    revision.add_argument("--rationale", required=True)
    revision.add_argument("--decision", action="append", required=True)
    for command in ("competition-plan", "competition-run"):
        sub = commands.add_parser(command)
        sub.add_argument("spec", type=Path)
        sub.add_argument("--store", type=Path, required=command == "competition-run")
    for command in ("competition-show", "competition-evaluate", "evaluation-show"):
        sub = commands.add_parser(command)
        sub.add_argument("competition_id")
        if command == "evaluation-show":
            sub.add_argument("evaluation_id")
        sub.add_argument("--store", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        if args.command == "catalog":
            result = get_catalog()
        elif args.command == "inventory":
            result = ArtifactStore(args.store).inventory()
        elif args.command == "inputs":
            result = InputRegistry(args.store).inventory()
        elif args.command == "show":
            result = read_research_run(args.store, args.run_id)
        elif args.command == "verify-review":
            result = read_research_review(args.output)
        elif args.command == "export-review":
            declarations = json.loads(args.declarations.read_text()) if args.declarations else {}
            if not isinstance(declarations, dict) or set(declarations) - {"findings", "figures"}:
                raise ValueError("Review declarations contain only findings and figures")
            result = export_research_review(
                args.store, args.run_id, args.output, author=args.author, **declarations
            )
        elif args.command == "competition-show":
            result = read_method_competition(args.store, args.competition_id)
        elif args.command == "competition-evaluate":
            evaluated = evaluate_method_candidates(args.store, args.competition_id)
            result = {**evaluated["record"], "reused": evaluated["reused"]}
        elif args.command == "evaluation-show":
            result = read_method_evaluation(args.store, args.competition_id, args.evaluation_id)[
                "record"
            ]
        else:
            specification = json.loads(args.spec.read_text())
            if args.command == "competition-plan":
                result = plan_method_competition(specification, args.store)
            elif args.command == "competition-run":
                result = run_method_candidates(specification, args.store)
            elif args.command == "revise":
                result = revise_research(
                    args.store,
                    args.run_id,
                    specification,
                    rationale=args.rationale,
                    decisions=args.decision,
                )
            elif args.command == "plan":
                result = plan_research(specification, args.store)
            else:
                result = run_research(specification, args.store)
        print(json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False))
        if args.command in {"plan", "competition-plan"} and not result["eligible"]:
            return 2
        if args.command == "competition-run" and (
            result["execution_status"] != "COMPLETED"
            or any(
                state["status"] in {"FAILED", "BLOCKED"} for state in result["candidates"].values()
            )
        ):
            return 1
        return 0
    except (ValueError, KeyError, TypeError, OSError) as exc:
        parser.exit(2, f"{type(exc).__name__}: {exc}\n")


if __name__ == "__main__":
    raise SystemExit(main())
