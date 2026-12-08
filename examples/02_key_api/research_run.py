"""Run the experimental research specification; no default data or guessed design.

python examples/02_key_api/research_run.py --spec research_spec.json --store project_runs --plan
python examples/02_key_api/research_run.py --spec research_spec.json --store project_runs
python examples/02_key_api/research_run.py --store project_runs --inventory
"""

import argparse
import json
from pathlib import Path

from scLucid.research.runner import plan_research, run_research
from scLucid.research.store import ArtifactStore


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spec", type=Path)
    parser.add_argument("--store", type=Path, required=True)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--plan", action="store_true")
    mode.add_argument("--inventory", action="store_true")
    args = parser.parse_args()
    if args.inventory:
        print(json.dumps(ArtifactStore(args.store).inventory(), indent=2))
        return
    if args.spec is None:
        parser.error("--spec is required unless --inventory is used")
    spec = json.loads(args.spec.read_text())
    if args.plan:
        result = plan_research(spec)
        print(json.dumps(result, indent=2))
        if not result["eligible"]:
            raise SystemExit(2)
    else:
        result = run_research(spec, args.store)
        print(args.store.resolve() / "runs" / result["run_id"] / "report.md")


if __name__ == "__main__":
    main()
