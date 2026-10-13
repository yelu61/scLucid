"""Inventory explicit notebook cells and optionally verify current scLucid APIs.

This does not execute notebook cells, import their project helpers, or certify
biological readiness. Defaults to the four formal examples/03_notebooks entry points.
"""

from __future__ import annotations

import argparse
import ast
import importlib
import inspect
import json
from collections import defaultdict
from pathlib import Path


def audit(paths, *, check_api=False):
    scl = importlib.import_module("scLucid") if check_api else None
    result = {"execution_status": "NOT_RUN", "notebooks": [], "duplicate_definitions": []}
    definitions = defaultdict(list)
    for path in paths:
        path = Path(path)
        notebook = json.loads(path.read_text())
        record = {
            "path": str(path),
            "cells": len(notebook["cells"]),
            "code_cells": 0,
            "api_calls": [],
            "definitions": [],
            "external_project_imports": [],
            "errors": [],
        }
        calls = set()
        for index, cell in enumerate(notebook["cells"]):
            if cell["cell_type"] != "code":
                continue
            record["code_cells"] += 1
            try:
                tree = ast.parse("".join(cell["source"]))
            except SyntaxError as exc:
                record["errors"].append({"cell": index, "error": str(exc)})
                continue
            for node in ast.walk(tree):
                if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
                    record["definitions"].append({"cell": index, "name": node.name})
                    definitions[ast.dump(node, include_attributes=False)].append(
                        {"path": str(path), "cell": index, "name": node.name}
                    )
                if isinstance(node, ast.ImportFrom) and (node.module or "").startswith("dsrct_"):
                    record["external_project_imports"].append(
                        {"cell": index, "module": node.module}
                    )
                if not isinstance(node, ast.Call):
                    continue
                name = ast.unparse(node.func)
                if not name.startswith("scl.") or "(" in name:
                    continue
                calls.add(name)
                if scl is None:
                    continue
                try:
                    obj = scl
                    for key in name.split(".")[1:]:
                        obj = getattr(obj, key)
                    signature = inspect.signature(obj)
                    fields = getattr(obj, "model_fields", None)
                    if fields is not None:
                        allowed = set(fields)
                    elif not any(p.kind == p.VAR_KEYWORD for p in signature.parameters.values()):
                        allowed = set(signature.parameters)
                    else:
                        continue  # forwarded kwargs require runtime-specific checks
                    unknown = [kw.arg for kw in node.keywords if kw.arg and kw.arg not in allowed]
                    if unknown:
                        raise ValueError(f"Unknown keyword(s): {unknown}")
                except (AttributeError, TypeError, ValueError) as exc:
                    record["errors"].append({"cell": index, "api": name, "error": str(exc)})
        record["api_calls"] = sorted(calls)
        result["notebooks"].append(record)
    result["duplicate_definitions"] = [items for items in definitions.values() if len(items) > 1]
    result["api_checked"] = check_api
    result["source"] = str(scl.__file__) if scl else None
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("notebooks", nargs="*", type=Path)
    parser.add_argument("--check-api", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.notebooks:
        paths = args.notebooks
    else:
        from smoke_standard_notebooks import standard_notebooks

        paths = standard_notebooks()
    if not paths:
        parser.error("No notebooks found")
    result = audit(paths, check_api=args.check_api)
    text = json.dumps(result, ensure_ascii=False, indent=2) + "\n"
    if args.output:
        args.output.write_text(text)
    else:
        print(text)
    return int(any(row["errors"] for row in result["notebooks"]))


if __name__ == "__main__":
    raise SystemExit(main())
