"""Program matching must handle permutations without hiding missing genes or bias."""

import numpy as np
import pandas as pd
import pytest

from tests.tumor.test_programs_joint_meta import cohort
from validation.tumor.summarize_program_stability import comparison_pairs
from validation.tumor.validate_program_stability import (
    case_grid,
    match_programs,
    sampled_input,
    training_ids,
)


def test_match_permutations_scales_full_genes_and_input_unchanged():
    x = pd.DataFrame(
        [[4.0, 2.0, 0.0, 0.0], [0.0, 0.0, 5.0, 1.0]], index=["a", "b"], columns=list("ABCD")
    )
    y = x.iloc[::-1].copy() * 3
    before = x.copy()
    result = match_programs(x, y, top_n=2).set_index("program_id")
    assert result.matched_program_id.to_dict() == {"a": "a", "b": "b"}
    np.testing.assert_allclose(result.cosine, 1)
    assert result.top_gene_jaccard.eq(1).all()
    pd.testing.assert_frame_equal(x, before)
    with pytest.raises(ValueError, match="identical"):
        match_programs(x, y.iloc[:, :-1])
    y.loc["b"] = 0
    with pytest.raises(ValueError, match="nondegenerate"):
        match_programs(x, y)


def test_forced_matching_reports_collision_and_low_similarity():
    x = pd.DataFrame([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], index=["a", "b"])
    y = pd.DataFrame([[1.0, 1.0, 0.0], [0.0, 0.0, 1.0]], index=["c", "d"])
    result = match_programs(x, y)
    assert result.collision.all()
    assert result.cosine.min() == 0
    assert result.cosine.max() < 0.85


def test_equal_total_comparator_and_reproducible_patient_sampling():
    a = cohort()
    a = a[a.obs.patient.isin(["p0", "p1"])].copy()
    case = dict(mode="pooled_equal_total", budget=50, sample_seed=42, patient=None)
    pooled = sampled_input(a, case)
    assert len(pooled) == 100
    assert set(pooled.obs_names) == set(sampled_input(a[::-1].copy(), case).obs_names)
    balanced = dict(case, mode="balanced")
    ids = training_ids(a, balanced)
    assert len(ids) == 100
    assert a.obs.loc[ids].patient.value_counts().to_dict() == {"p0": 50, "p1": 50}
    assert ids == training_ids(a[::-1].copy(), balanced)
    # Same-total pooled draw preserves author labels without redrawing for balance.
    pd.testing.assert_frame_equal(pooled.obs, a.obs.loc[pooled.obs_names])


def test_grid_separates_sampling_optimizer_and_local_paths():
    grid = pd.DataFrame(case_grid())
    assert len(grid) == 94
    assert grid.case_id.is_unique
    for method in ["nmf", "cnmf"]:
        main = grid.loc[grid.method.eq(method) & grid.budget.eq(250) & grid.fit_seed.eq(42)]
        assert len(main.loc[main["mode"].eq("balanced")]) == 10
        assert len(main.loc[main["mode"].eq("pooled_equal_total")]) == 10
    changed_optimizer = grid.loc[grid.fit_seed.ne(42)]
    assert changed_optimizer.sample_seed.eq(42).all()
    assert grid.loc[grid["mode"].str.startswith("local"), "patient"].notna().all()


def test_pairwise_design_has_no_self_pairs_or_crossed_effects():
    grid = pd.DataFrame(case_grid()).set_index("case_id", drop=False)
    pairs = comparison_pairs(grid)
    assert len(pairs) == 272
    assert len(set(pairs)) == len(pairs)
    grid["status"] = "failed"
    assert comparison_pairs(grid) == pairs  # Planned failure pairs stay in denominators.
    for effect, left, right in pairs:
        assert left != right
        a, b = grid.loc[left], grid.loc[right]
        assert a.method == b.method and a["mode"] == b["mode"] and a.budget == b.budget
        if effect == "sampling":
            assert a.fit_seed == b.fit_seed == 42
            assert a.sample_seed != b.sample_seed
        else:
            assert a.sample_seed == b.sample_seed == 42
            assert a.fit_seed != b.fit_seed
