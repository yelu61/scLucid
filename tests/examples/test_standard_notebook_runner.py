"""Structural checks for the formal notebook runner; no scientific backends run."""

import importlib.util
from collections import Counter
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location(
    "notebook_smoke", REPO / "scripts/smoke_standard_notebooks.py"
)
runner = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(runner)


def test_formal_notebooks_resolve_independent_of_cwd(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    paths = runner.standard_notebooks()
    assert [p.name for p in paths] == list(runner.NOTEBOOK_NAMES)
    assert all(p.parent == REPO / "examples/03_notebooks" for p in paths)


def test_root_copies_do_not_satisfy_formal_entrypoint(tmp_path):
    for name in runner.NOTEBOOK_NAMES:
        (tmp_path / name).write_text("{}")
    with pytest.raises(FileNotFoundError, match="Missing formal notebook"):
        runner.standard_notebooks(tmp_path)


def test_injection_handles_layout_changes_and_preserves_original_checks():
    source = """A, B = (2000, 30)
REVIEW = ''
assert A == 100 and B == 30
assert REVIEW == 'reviewed'
def helper():
    A = 999
    return A
result = helper()
"""
    fixtures = {"A": 100, "REVIEW": "reviewed"}
    namespace = {"_smoke_fixture": lambda name, scope: fixtures[name]}
    compiled, consumed = runner.compile_fixture_cell(source, "synthetic-cell", set(fixtures))
    exec(compiled, namespace)
    runner.check_fixture_coverage(fixtures, consumed)
    assert namespace["result"] == 999
    assert consumed == Counter(A=1, REVIEW=1)


def test_dynamic_review_is_bound_to_candidate_created_in_same_cell():
    source = "candidate = {'hash': 'new-candidate'}\nREVIEWED_HASH = ''\nassert REVIEWED_HASH == candidate['hash']"
    namespace = {"_smoke_fixture": lambda name, scope: scope["candidate"]["hash"]}
    compiled, consumed = runner.compile_fixture_cell(source, "review-cell", {"REVIEWED_HASH"})
    exec(compiled, namespace)
    assert consumed["REVIEWED_HASH"] == 1


def test_formal_gate_failure_is_not_suppressed():
    source = "APPROVED = False\nif not APPROVED: raise ValueError('review required')"
    compiled, consumed = runner.compile_fixture_cell(source, "review-cell", set())
    with pytest.raises(ValueError, match="review required"):
        exec(compiled, {})
    assert not consumed


@pytest.mark.parametrize("consumed", [Counter(), Counter(A=2)])
def test_fixture_renaming_or_duplicate_assignment_fails(consumed):
    with pytest.raises(ValueError, match="assignment drift"):
        runner.check_fixture_coverage({"A": 1}, consumed)


def test_tag_selection_is_unique_and_ignores_position():
    cell = {
        "cell_type": "code",
        "metadata": {"tags": ["sclucid:downstream-load"]},
        "source": ["validate()"],
    }
    doc = {"cells": [{"cell_type": "markdown", "source": []}, cell]}
    assert runner.tagged_code_cell(doc, "sclucid:downstream-load") == (1, "validate()")
    doc["cells"].append(cell)
    with pytest.raises(ValueError, match="exactly one"):
        runner.tagged_code_cell(doc, "sclucid:downstream-load")


def test_actual_notebook_fixture_contracts_have_not_drifted(tmp_path):
    import json

    fixtures = runner.notebook_fixtures(tmp_path, annotation=True, malignancy=True)
    for path in runner.standard_notebooks():
        document = json.loads(path.read_text())
        consumed = Counter()
        for index, cell in enumerate(document["cells"]):
            if cell["cell_type"] == "code":
                _, found = runner.compile_fixture_cell(
                    "".join(cell["source"]), f"{path}:cell{index}", set(fixtures[path.name])
                )
                consumed.update(found)
        runner.check_fixture_coverage(fixtures[path.name], consumed)
        if path.name in runner.NOTEBOOK_NAMES[2:]:
            runner.tagged_code_cell(document, "sclucid:downstream-load")


def test_synthetic_features_cover_required_cycle_scoring_and_planted_effects():
    import json

    genes = set(runner.synthetic_gene_names())
    human = json.loads((REPO / "src/scLucid/resources/cell_cycle_genes.json").read_text())["human"]
    assert len(genes) == 300
    assert {"G0", "G25", "G50", "MT-CO1"} <= genes
    assert len(genes.intersection(human["s_genes"])) >= 20
    assert len(genes.intersection(human["g2m_genes"])) >= 20
