"""Measured clone/state denominators, real SciPy oracles and sealed handoffs."""

import json
from copy import deepcopy

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData


def fixture():
    rows = []

    def add(sample, unit, clone, state, count, cs="accepted", ss="accepted"):
        rows.extend(
            dict(
                sample=sample,
                unit=unit,
                clone=clone,
                state=state,
                clone_status=cs,
                state_status=ss,
                clone_evidence="fixed barcode review",
                state_evidence="fixed state review",
            )
            for _ in range(count)
        )

    add("s1", "p1", "C1", "S1", 2)
    add("s1", "p1", "C1", None, 1, ss="uncertain")
    add("s1", "p1", "C2", "S2", 2)
    add("s1", "p1", None, "S1", 1, cs="uncertain")
    add("s1", "p1", "unresolved", "uncertain_label", 1, cs="uncertain", ss="uncertain")
    add("s2", "p1", "C1", "S2", 2)
    add("s2", "p1", "C2", "S1", 2)
    add("unknown", "p1", None, "S1", 2, cs="uncertain")
    for clone in ["C1", "C2"]:
        for state in ["S1", "S2"]:
            add("p2s", "p2", clone, state, 1)
    obj = AnnData(obs=pd.DataFrame(rows, index=[f"cell{i}" for i in range(len(rows))]))
    obj.uns["existing"] = {"nested": ["unchanged"]}
    samples = pd.DataFrame(
        {
            "sample_id": ["s1", "s2", "unknown", "empty", "missing", "p2s"],
            "unit_id": ["p1"] * 5 + ["p2"],
            "visit_id": ["v1", "v2", "v1", "v3", "v4", "v1"],
            "status": ["observed"] * 4 + ["missing", "observed"],
        }
    )
    inventory = pd.DataFrame(
        [(unit, clone) for unit in ["p1", "p2"] for clone in ["C1", "C2", "C0"]],
        columns=["unit_id", "clone_id"],
    )
    return obj, samples, inventory


def parameters(**changes):
    return (
        dict(
            sample_key="sample",
            unit_key="unit",
            clone_key="clone",
            clone_status_key="clone_status",
            clone_evidence_key="clone_evidence",
            state_key="state",
            state_status_key="state_status",
            state_evidence_key="state_evidence",
            states=["S1", "S2", "S0"],
            min_clone_cells=2,
            min_joint_cells=2,
            clone_provenance=dict(
                definition="fixed measured clones",
                method="barcode assay",
                version="1",
                source="synthetic fixture",
                evidence_type="lineage_barcode",
                namespace="unit_local",
                cross_sample_identity="fixed shared barcode map within each unit",
            ),
            state_provenance=dict(
                definition="fixed states",
                method="review",
                version="1",
                source="synthetic fixture",
                origin="external_fixed",
            ),
        )
        | changes
    )


def summarize(obj=None, samples=None, inventory=None, **changes):
    from scLucid.tumor.clone_states import summarize_clone_states

    if obj is None:
        obj, samples, inventory = fixture()
    return summarize_clone_states(obj, samples, inventory, **parameters(**changes))


def compare(result, contrasts=None):
    from scLucid.tumor.clone_states import compare_clone_states

    return compare_clone_states(
        result["table"],
        result["samples"],
        result["audit"],
        contrasts=contrasts or [dict(contrast_id="change", sample_from="s1", sample_to="s2")],
        contrast_provenance=dict(
            definition="prespecified specimen comparison",
            source="synthetic study plan",
            rationale="describe fixed endpoints",
        ),
    )


def test_complete_grid_unknown_denominators_local_clones_and_immutability():
    obj, samples, inventory = fixture()
    before = obj.obs.copy(deep=True)
    samples_before, inventory_before = samples.copy(), inventory.copy()
    old_uns = deepcopy(obj.uns)
    result = summarize(obj, samples, inventory)
    assert set(result) == {"table", "samples", "association", "cells", "clones", "audit"}
    assert len(result["table"]) == 6 * 3 * 3
    s1 = result["samples"].set_index("sample_id").loc["s1"]
    assert [s1.n_cells, s1.n_clone_accepted, s1.n_state_accepted, s1.n_joint_accepted] == [
        7,
        5,
        5,
        4,
    ]
    assert [s1.n_clone_uncertain, s1.n_state_uncertain, s1.n_both_uncertain] == [2, 2, 1]
    assert s1.sample_status == "observed" and s1.status == "partial"
    c1 = result["table"].query("sample_id == 's1' and clone_id == 'C1'").set_index("state_id")
    assert c1.loc["S1", "n_clone_cells"] == 3
    assert c1.loc["S1", "n_clone_joint_cells"] == 2
    assert c1.loc["S1", "n_clone_unknown_state"] == 1
    assert c1.loc["S1", "assigned_clone_fraction"] == 3 / 7
    assert c1.loc["S1", "clone_fraction_among_assigned"] == 3 / 5
    assert c1.state_given_clone.tolist() == [1, 0, 0]
    absent = result["table"].query("sample_id == 's1' and clone_id == 'C0'")
    assert absent.assigned_clone_fraction.eq(0).all() and absent.abundance_eligible.all()
    assert absent.state_given_clone.isna().all() and not absent.eligible.any()
    assert absent.status.eq("clone_not_observed").all()
    unknown = result["table"].query("sample_id == 'unknown'")
    assert (
        unknown.assigned_clone_fraction.isna().all() and unknown.status.eq("no_clone_calls").all()
    )
    assert not unknown.abundance_eligible.any()
    assert result["table"].query("sample_id == 'missing'").n_cells.isna().all()
    assert result["table"].query("sample_id == 'empty'").n_cells.eq(0).all()
    assert len(result["clones"]) == 6 and len(result["cells"]) == len(obj)
    assert result["cells"].joint_accepted.sum() == 12
    assert result["cells"].query("clone_status == 'uncertain'").clone_id.tolist() == [
        None,
        "unresolved",
        None,
        None,
    ]
    for key, value in result.items():
        if isinstance(value, pd.DataFrame):
            assert value.attrs["scientific_validation"] == "NOT_EVALUATED"
    pd.testing.assert_frame_equal(obj.obs, before)
    pd.testing.assert_frame_equal(samples, samples_before)
    pd.testing.assert_frame_equal(inventory, inventory_before)
    assert obj.uns == old_uns


def test_real_cramers_v_matches_independent_two_by_two_oracles():
    result = summarize()
    stats = result["association"].set_index("sample_id")
    assert stats.loc["s1", "cramers_v"] == 1
    assert stats.loc["p2s", "cramers_v"] == 0
    assert stats.loc["s1", "n_positive_clones"] == 2
    assert stats.loc["s1", "n_positive_states"] == 2
    assert stats.loc["s1", "n_joint_accepted"] == 4
    assert not stats.loc[["missing", "empty", "unknown"], "eligible"].any()
    assert not any("pval" in key.lower() for key in stats)
    # Independent phi coefficient: |ad-bc| / sqrt((a+b)(c+d)(a+c)(b+d)).
    from scipy.stats.contingency import association

    counts = np.array([[3, 1], [2, 4]])
    oracle = abs(3 * 4 - 1 * 2) / np.sqrt(4 * 6 * 5 * 5)
    assert association(counts, method="cramer", correction=False) == pytest.approx(oracle)


def test_real_comparison_preserves_full_state_vectors_abundance_and_js_distance():
    source = summarize()
    result = compare(source)
    assert set(result) == {"table", "clones", "contrasts", "audit"}
    assert len(result["table"]) == 9 and len(result["clones"]) == 3
    clones = result["clones"].set_index("clone_id")
    assert clones.loc["C1", "js_distance"] == 1
    assert clones.loc["C1", "delta_assigned_clone_fraction"] == 0.5 - 3 / 7
    assert clones.loc["C0", "delta_assigned_clone_fraction"] == 0
    assert clones.loc["C0", "abundance_eligible"]
    assert not clones.loc["C0", "eligible"] and pd.isna(clones.loc["C0", "js_distance"])
    c1 = result["table"].query("clone_id == 'C1'").set_index("state_id")
    assert c1.delta_state_given_clone.tolist() == [-1, 1, 0]
    assert c1.loc["S1", "n_clone_unknown_state_from"] == 1
    assert c1.loc["S1", "n_cells_from"] == 7
    assert c1.loc["S1", "n_cells_to"] == 4
    same = compare(
        source, [dict(contrast_id="same_distribution", sample_from="s1", sample_to="s2")]
    )
    assert same["clones"].set_index("clone_id").loc["C2", "js_distance"] == 1


def test_missing_endpoints_and_low_clone_coverage_are_na_without_abundance_loss():
    summary = summarize(min_clone_cells=3)
    result = compare(
        summary,
        [
            dict(contrast_id="missing", sample_from="s1", sample_to="missing"),
            dict(contrast_id="small", sample_from="s1", sample_to="s2"),
        ],
    )
    assert result["table"].delta_state_given_clone.isna().all()
    missing = result["clones"].query("contrast_id == 'missing'")
    assert missing.delta_assigned_clone_fraction.isna().all()
    small = result["clones"].query("contrast_id == 'small'")
    assert small.abundance_eligible.all() and small.delta_assigned_clone_fraction.notna().all()
    assert small.js_distance.isna().all()


def test_direct_handoff_survives_exact_public_table_and_json_roundtrip(tmp_path):
    from scLucid.utils._table_io import read_table, write_table

    source = summarize()
    original = compare(source)
    restored = {"audit": json.loads(json.dumps(source["audit"], allow_nan=False))}
    for name in ["table", "samples"]:
        path = tmp_path / f"{name}.json"
        write_table(path, source[name])
        restored[name] = read_table(path)
        pd.testing.assert_frame_equal(restored[name], source[name])
    actual = compare(restored)
    pd.testing.assert_frame_equal(actual["table"], original["table"])
    pd.testing.assert_frame_equal(actual["clones"], original["clones"])


@pytest.mark.parametrize(
    "target",
    ["count", "fraction", "unit", "roster", "audit_parameter", "audit_hash", "scientific_attrs"],
)
def test_mixed_or_tampered_handoff_fails(target):
    source = deepcopy(summarize())
    if target == "count":
        source["table"].loc[0, "n_clone_state"] += 1
    elif target == "fraction":
        source["table"].loc[0, "assigned_clone_fraction"] = np.nextafter(
            source["table"].loc[0, "assigned_clone_fraction"], 1
        )
    elif target == "unit":
        source["table"].loc[0, "unit_id"] = "p2"
    elif target == "roster":
        source["samples"].loc[0, "visit_id"] = "changed"
    elif target == "audit_parameter":
        source["audit"]["parameters"]["min_clone_cells"] += 1
    elif target == "audit_hash":
        source["audit"]["table_sha256"] = "0" * 64
    elif target == "scientific_attrs":
        source["table"].attrs["scientific_validation"] = "VALIDATED"
    with pytest.raises(ValueError):
        compare(source)


@pytest.mark.parametrize(
    "target",
    [
        "unknown_sample",
        "wrong_unit",
        "missing_has_cells",
        "duplicate_cells",
        "duplicate_inventory",
        "extra_unit",
        "missing_clone",
        "unknown_clone",
        "unknown_state",
        "invalid_status",
        "empty_evidence",
        "numeric_uncertain",
        "keys_collide",
        "proxy",
        "bool_threshold",
    ],
)
def test_strict_review_metadata_provenance_and_ids_are_atomic(target):
    obj, samples, inventory = fixture()
    changes = {}
    if target == "unknown_sample":
        obj.obs.loc["cell0", "sample"] = "foreign"
    elif target == "wrong_unit":
        obj.obs.loc["cell0", "unit"] = "p2"
    elif target == "missing_has_cells":
        samples.loc[0, "status"] = "missing"
    elif target == "duplicate_cells":
        obj.obs_names = ["x"] * len(obj)
    elif target == "duplicate_inventory":
        inventory.loc[1] = inventory.loc[0]
    elif target == "extra_unit":
        inventory.loc[len(inventory)] = ["p3", "C1"]
    elif target == "missing_clone":
        inventory = inventory[inventory.unit_id != "p2"]
    elif target == "unknown_clone":
        obj.obs.loc["cell0", "clone"] = "foreign"
    elif target == "unknown_state":
        obj.obs.loc["cell0", "state"] = "foreign"
    elif target == "invalid_status":
        obj.obs.loc["cell0", "state_status"] = "candidate"
    elif target == "empty_evidence":
        obj.obs.loc["cell0", "state_evidence"] = " "
    elif target == "numeric_uncertain":
        obj.obs.loc["cell2", "state"] = 1
    elif target == "keys_collide":
        changes["state_key"] = "clone"
    elif target == "proxy":
        changes["clone_provenance"] = parameters()["clone_provenance"] | {
            "evidence_type": "rna_cnv_proxy"
        }
    elif target == "bool_threshold":
        changes["min_joint_cells"] = True
    before = obj.obs.copy(deep=True)
    with pytest.raises(ValueError):
        summarize(obj, samples, inventory, **changes)
    pd.testing.assert_frame_equal(obj.obs, before)


def test_cross_unit_contrast_and_duplicate_directed_pairs_are_rejected():
    result = summarize()
    for contrasts in [
        [dict(contrast_id="wrong", sample_from="s1", sample_to="p2s")],
        [dict(contrast_id="same", sample_from="s1", sample_to="s1")],
        [
            dict(contrast_id="a", sample_from="s1", sample_to="s2"),
            dict(contrast_id="b", sample_from="s1", sample_to="s2"),
        ],
    ]:
        with pytest.raises(ValueError):
            compare(result, contrasts)


def test_all_missing_roster_empty_obs_and_declared_units_survive():
    obj, samples, inventory = fixture()
    obj = obj[:0].copy()
    samples["status"] = "missing"
    result = summarize(obj, samples, inventory)
    assert len(result["table"]) == 54
    assert result["table"].n_cells.isna().all()
    assert result["samples"].status.eq("missing").all()
    assert result["cells"].empty and len(result["clones"]) == 6
    assert result["association"].cramers_v.isna().all()
    assert compare(result)["clones"].js_distance.isna().all()
    with pytest.raises(ValueError, match="roster units"):
        summarize(obj, samples, inventory[inventory.unit_id == "p1"])


def test_selected_obs_column_named_cell_id_cannot_overwrite_actual_cell_identity():
    obj, samples, inventory = fixture()
    obj.obs.rename(columns={"sample": "cell_id"}, inplace=True)
    result = summarize(obj, samples, inventory, sample_key="cell_id")
    assert result["cells"].cell_id.tolist() == obj.obs_names.tolist()
    assert result["cells"].sample_id.tolist() == obj.obs.cell_id.tolist()
    assert result["audit"]["parameters"]["sample_key"] == "cell_id"


@pytest.mark.parametrize(
    "case,reason", [("all_unknown_states", "no_state_calls"), ("disjoint", "no_joint_calls")]
)
def test_no_joint_assignments_do_not_form_an_unknown_clone_or_state(case, reason):
    obj, samples, inventory = fixture()
    if case == "all_unknown_states":
        obj.obs["state_status"] = "uncertain"
    else:
        accepted_clone = obj.obs.clone_status.eq("accepted")
        obj.obs.loc[accepted_clone, "state_status"] = "uncertain"
        obj.obs.loc[~accepted_clone, "state_status"] = "accepted"
        obj.obs.loc[~accepted_clone, "state"] = "S1"
    result = summarize(obj, samples, inventory)
    row = result["samples"].query("sample_id == 's1'").iloc[0]
    assert row.n_cells == 7 and row.n_clone_accepted == 5 and row.n_joint_accepted == 0
    assert row.status == "unavailable" and row.reason == reason
    assert result["table"].query("sample_id == 's1'").state_given_clone.isna().all()
    assert result["table"].query("sample_id == 's1'").abundance_eligible.all()
    assert result["association"].query("sample_id == 's1'").cramers_v.isna().all()


@pytest.mark.parametrize(
    "case,reason",
    [
        ("one_clone", "insufficient_clones"),
        ("one_state", "insufficient_states"),
        ("few_joint", "insufficient_joint_cells"),
    ],
)
def test_association_degenerate_inputs_are_na(case, reason):
    obj, samples, inventory = fixture()
    changes = {}
    if case == "one_clone":
        obj.obs.loc[obj.obs.clone_status == "accepted", "clone"] = "C1"
    elif case == "one_state":
        obj.obs.loc[obj.obs.state_status == "accepted", "state"] = "S1"
    else:
        changes["min_joint_cells"] = 5
    result = summarize(obj, samples, inventory, **changes)
    row = result["association"].query("sample_id == 's1'").iloc[0]
    assert pd.isna(row.cramers_v) and not row.eligible and row.reason == reason


def test_summary_does_not_read_or_hash_expression(monkeypatch):
    obj, samples, inventory = fixture()

    def forbidden(_):
        raise AssertionError("Expression was accessed by an obs-only function")

    monkeypatch.setattr(AnnData, "X", property(forbidden))
    result = summarize(obj, samples, inventory)
    assert result["samples"].n_cells.sum() == 17


def test_nontrivial_association_and_js_match_independent_formulas():
    obj, samples, inventory = fixture()
    proto = obj.obs.iloc[0].to_dict()
    rows = []
    for clone, state, count in [("C1", "S1", 3), ("C1", "S2", 1), ("C2", "S1", 2), ("C2", "S2", 4)]:
        rows.extend(proto | {"clone": clone, "state": state} for _ in range(count))
    special = AnnData(obs=pd.DataFrame(rows, index=[f"new{i}" for i in range(10)]))
    result = summarize(special, samples, inventory)
    actual = result["association"].query("sample_id == 's1'").cramers_v.iloc[0]
    oracle = abs(3 * 4 - 1 * 2) / np.sqrt(4 * 6 * 5 * 5)
    assert actual == pytest.approx(oracle, abs=1e-15)
    mask = obj.obs["sample"].eq("s2") & obj.obs.clone.eq("C1")
    obj.obs.loc[mask, "state"] = ["S1", "S2"]
    samples.loc[samples.sample_id == "s2", "visit_id"] = "v1"
    source = summarize(obj, samples, inventory)
    distance = compare(source)["clones"].query("clone_id == 'C1'").js_distance.iloc[0]
    independent_js = np.sqrt((np.log2(4 / 3) + 0.5 * np.log2(2 / 3) + 0.5 * np.log2(2)) / 2)
    assert distance == pytest.approx(independent_js, abs=1e-15)
    assert (
        compare(source)["contrasts"].visit_from.iloc[0]
        == compare(source)["contrasts"].visit_to.iloc[0]
    )


def test_comparison_checks_complete_distributions_before_scipy_normalization(monkeypatch):
    import scLucid.tumor.clone_states as owner

    result = summarize()
    result["table"].loc[0, "state_given_clone"] = 0.5
    # Simulate a self-consistent but invalid upstream publisher, beyond merely
    # stale content hashes. The model must not let SciPy silently renormalize.
    result["audit"]["table_sha256"] = owner._frame_digest(result["table"])
    result["audit"]["summary_id"] = owner._digest(
        {key: value for key, value in result["audit"].items() if key != "summary_id"}
    )

    def forbidden(*args, **kwargs):
        raise AssertionError("Invalid distribution reached SciPy")

    monkeypatch.setattr(owner, "jensenshannon", forbidden)
    with pytest.raises(ValueError, match="sum to one"):
        compare(result)


def test_invalid_status_container_is_a_validation_error():
    obj, samples, inventory = fixture()
    obj.obs.at["cell0", "clone_status"] = ["accepted"]
    with pytest.raises(ValueError):
        summarize(obj, samples, inventory)


def test_comparison_owns_outputs_and_never_mutates_upstream():
    source = summarize()
    before = deepcopy(source)
    result = compare(source)
    result["table"].loc[0, "delta_state_given_clone"] = 99
    result["audit"]["upstream_parameters"]["states"].append("not_a_source_state")
    for name, value in source.items():
        if isinstance(value, pd.DataFrame):
            pd.testing.assert_frame_equal(value, before[name])
        else:
            assert value == before[name]
