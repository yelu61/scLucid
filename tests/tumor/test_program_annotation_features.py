"""N4 reference, ORA and sample-unit handoff regression checks."""

from math import comb

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from scLucid.analysis.scoring import compare_sample_scores
from scLucid.tumor.meta_programs import derive_meta_programs
from scLucid.tumor.microenvironment.covariation import analyze_ecosystem_covariation
from scLucid.tumor.program_annotation import (
    _read_analysis,
    annotate_programs,
    freeze_program_reference,
    load_program_reference,
)
from scLucid.tumor.program_features import build_program_sample_features
from scLucid.tumor.programs_joint import project_malignant_programs, run_joint_malignant_programs
from tests.tumor.test_programs_joint_meta import cohort, joint_kwargs, local_model


def reference(tmp_path, width=4):
    vectors = np.zeros((2, width))
    vectors[0, 0] = vectors[1, 1] = 1
    fit = local_model(tmp_path / "local", "origin", "original", vectors)
    freeze_program_reference(
        fit, output_dir=tmp_path / "ref", definition_note="fixed test dictionary"
    )
    return tmp_path / "ref"


def project_fixture(tmp_path):
    ref = reference(tmp_path)
    x = np.array(
        [
            [2, 8, 0, 0],
            [4, 6, 0, 0],
            [0, 0, 0, 0],
            [6, 4, 0, 0],
            [8, 2, 0, 0],
            [1, 2, 0, 0],
            [3, 4, 0, 0],
            [1, 1, 0, 0],
        ],
        float,
    )
    a = ad.AnnData(
        x,
        obs=pd.DataFrame(
            {
                "sample": ["s1"] * 3 + ["s2"] * 2 + ["s3"] * 2 + ["s4"],
                "patient": ["p1"] * 3 + ["p2"] * 2 + ["p3"] * 2 + ["p1"],
                "malignant": pd.array([True] * 5 + [False, False, pd.NA], dtype="boolean"),
            },
            index=[f"c{i}" for i in range(8)],
        ),
        var=pd.DataFrame(index=[f"g{i}" for i in range(4)]),
    )
    a.layers["counts"] = sparse.csr_matrix(x)
    project_malignant_programs(
        a,
        model_dir=ref,
        output_dir=tmp_path / "projection",
        sample_key="sample",
        patient_key="patient",
        malignant_key="malignant",
        species="synthetic",
        assay="synthetic",
    )
    return ref, a


def test_freeze_preserves_source_and_frozen_projection(tmp_path):
    ref, _ = project_fixture(tmp_path)
    frozen = load_program_reference(ref)
    assert frozen["catalogue"].source_kind.eq("single_specimen").all()
    assert frozen["catalogue"].source_status.eq("not_assessed").all()
    assert frozen["membership"].patient_id.eq("origin").all()
    projected = _read_analysis(tmp_path / "projection")
    np.testing.assert_allclose(projected["usage_fraction"].loc["c0"], [0.2, 0.8])
    assert (
        projected["manifest"]["settings"]["reference_definition_id"]
        == frozen["manifest"]["settings"]["definition_id"]
    )
    (ref / "spectra.json").write_text("{}")
    with pytest.raises(ValueError, match="changed"):
        load_program_reference(ref)


def test_joint_reference_retains_real_units(tmp_path):
    a = cohort()
    run_joint_malignant_programs(a, **joint_kwargs(a, tmp_path / "joint"))
    out = freeze_program_reference(
        tmp_path / "joint", output_dir=tmp_path / "ref", definition_note="joint test"
    )
    assert out["catalogue"].source_kind.eq("joint").all()
    assert set(out["membership"].patient_id) == {"p0", "p1"}
    assert "__pooled__" not in set(out["membership"].patient_id)
    np.testing.assert_allclose(out["spectra"].sum(axis=1), 1)
    with pytest.raises(ValueError, match="joint root"):
        freeze_program_reference(
            tmp_path / "joint/fit", output_dir=tmp_path / "bad", definition_note="bad"
        )


def test_meta_private_and_unassigned_sources(tmp_path):
    a = local_model(tmp_path / "a", "p1", "a", [[10, 9, 0, 0], [0, 0, 10, 0]])
    b = local_model(tmp_path / "b", "p2", "b", [[10, 9, 0, 0], [0, 0, 0, 10]])
    derive_meta_programs([a, b], output_dir=tmp_path / "meta", min_shared_genes=2)
    out = freeze_program_reference(
        tmp_path / "meta", output_dir=tmp_path / "ref", definition_note="meta"
    )
    assert out["catalogue"].source_status.value_counts().to_dict() == {
        "patient_private": 2,
        "recurrent_candidate": 1,
    }
    assert len(out["membership"]) == 4
    # No shared basis still keeps source rows, original weights and annotation status.
    derive_meta_programs([a, b], output_dir=tmp_path / "unassigned", min_shared_genes=10)
    unknown = freeze_program_reference(
        tmp_path / "unassigned", output_dir=tmp_path / "unknown", definition_note="unknown"
    )
    assert len(unknown["catalogue"]) == 4
    assert not unknown["catalogue"].projectable.any()
    assert len(unknown["local_weights"]) == 16
    annotated = annotate_programs(
        tmp_path / "unknown",
        gene_sets={"x": ["g0"]},
        background=[],
        resource_name="fixture",
        resource_version="1",
        resource_species="synthetic",
        output_dir=tmp_path / "ann",
    )
    assert annotated["annotations"].annotation_status.eq("non_estimable").all()
    assert annotated["enrichment"].p_value.isna().all()


def test_ora_hand_calculation_global_bh_and_no_de_fields(tmp_path):
    vectors = [[1, 1, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 1, 1, 0, 0, 0, 0, 0, 0]]
    fit = local_model(tmp_path / "fit", "p", "s", vectors)
    ref = freeze_program_reference(fit, output_dir=tmp_path / "ref", definition_note="ORA truth")
    p = ref["catalogue"].index[0]
    result = annotate_programs(
        tmp_path / "ref",
        gene_sets={"AB": ["g0", "g1"], "CD": ["g2", "g3"], "outside": ["z"]},
        background=[f"g{i}" for i in range(10)],
        resource_name="test",
        resource_version="v1",
        resource_species="synthetic",
        top_n=2,
        min_set_size=2,
        output_dir=tmp_path / "ann",
        analyst_labels={p: "manual alternative"},
        analyst_note="separate review",
        term_categories={"AB": "cell_cycle", "CD": "stress"},
    )
    table = result["enrichment"].set_index(["program_id", "term"])
    assert table.loc[(p, "AB"), "p_value"] == pytest.approx(1 / comb(10, 2))
    assert table.loc[(p, "AB"), "q_value"] == pytest.approx(2 / comb(10, 2))
    assert table.loc[(p, "CD"), "p_value"] == 1
    assert pd.isna(table.loc[(p, "outside"), "q_value"])
    assert result["annotations"].loc[p, "reference_terms"] == '["AB"]'
    assert result["annotations"].loc[p, "analyst_label"] == "manual alternative"
    assert not {"logfoldchanges", "scores", "pvals_adj"}.intersection(table.columns)
    restored = _read_analysis(tmp_path / "ann")
    pd.testing.assert_frame_equal(result["enrichment"], restored["enrichment"], check_dtype=False)


@pytest.mark.parametrize(
    "change,match",
    [
        ({"background": ["g0"]}, "Background"),
        ({"resource_species": "mouse"}, "species"),
        ({"gene_sets": {"dup": ["g0", "g0"]}}, "unique"),
    ],
)
def test_annotation_contract(tmp_path, change, match):
    ref = reference(tmp_path)
    kwargs = dict(
        gene_sets={"x": ["g0", "g1"]},
        background=["g0", "g1", "g2", "g3"],
        resource_name="test",
        resource_version="1",
        resource_species="synthetic",
        output_dir=tmp_path / "ann",
    )
    with pytest.raises(ValueError, match=match):
        annotate_programs(ref, **(kwargs | change))


def test_sample_means_denominators_and_nan_roundtrip(tmp_path):
    ref, a = project_fixture(tmp_path)
    metadata = (
        a.obs[["sample", "patient"]]
        .drop_duplicates()
        .rename(columns={"sample": "sample_id", "patient": "patient_id"})
    )
    metadata = pd.concat(
        [metadata, pd.DataFrame([{"sample_id": "empty", "patient_id": "p5"}])], ignore_index=True
    )
    result = build_program_sample_features(
        tmp_path / "projection",
        reference_dir=ref,
        output_dir=tmp_path / "features",
        sample_metadata=metadata,
        min_cells=2,
        min_valid_fraction=0.5,
        active_threshold=0.35,
    )
    table = result["features"].set_index(["sample_id", "program_id"])
    p = result["feature_definitions"].index[0]
    row = table.loc[("s1", p)]
    assert row.mean_usage_fraction == pytest.approx(0.3)
    assert row.active_cell_fraction == 0.5
    assert (row.n_input, row.n_selected, row.n_valid, row.n_excluded) == (3, 3, 2, 1)
    assert table.loc[("s3", p), "reason"] == "no_selected_malignant_cells"
    assert pd.isna(table.loc[("empty", p), "mean_usage_fraction"])
    assert table.loc[("s4", p), "n_missing_label"] == 1
    assert len(table) == 10
    assert result["sample_table"].shape[0] == 5
    csv = tmp_path / "features.csv"
    result["features"].to_csv(csv, index=False)
    roundtrip = pd.read_csv(csv, keep_default_na=False, na_values=[""])
    for name in [
        "source_status",
        "definition_id",
        "feature_definition",
        "units",
        "mean_usage_fraction",
    ]:
        pd.testing.assert_series_equal(result["features"][name], roundtrip[name], check_dtype=False)
    stricter = build_program_sample_features(
        tmp_path / "projection", reference_dir=ref, output_dir=tmp_path / "strict", min_cells=2
    )
    assert stricter["features"].query('sample_id == "s1"').status.eq("non_estimable").all()
    assert (
        stricter["manifest"]["settings"]["feature_definition"]
        != result["manifest"]["settings"]["feature_definition"]
    )


def test_reference_mismatch_and_annotation_handoff(tmp_path):
    ref, _ = project_fixture(tmp_path)
    annotated = annotate_programs(
        ref,
        gene_sets={"AB": ["g0", "g1"]},
        background=["g0", "g1", "g2", "g3"],
        resource_name="test",
        resource_version="1",
        resource_species="synthetic",
        output_dir=tmp_path / "ann",
    )
    out = build_program_sample_features(
        tmp_path / "projection",
        reference_dir=ref,
        output_dir=tmp_path / "features",
        annotation_dir=tmp_path / "ann",
    )
    pd.testing.assert_series_equal(
        out["feature_definitions"].annotation_status, annotated["annotations"].annotation_status
    )
    other = local_model(tmp_path / "other", "p", "s", [[1, 0, 0, 0]])
    freeze_program_reference(other, output_dir=tmp_path / "other_ref", definition_note="different")
    with pytest.raises(ValueError, match="exact frozen"):
        build_program_sample_features(
            tmp_path / "projection",
            reference_dir=tmp_path / "other_ref",
            output_dir=tmp_path / "bad",
        )


def test_q1_q2_keep_repeated_patient_guards(tmp_path):
    ref, _ = project_fixture(tmp_path)
    out = build_program_sample_features(
        tmp_path / "projection",
        reference_dir=ref,
        output_dir=tmp_path / "features",
        min_cells=2,
        min_valid_fraction=0.5,
    )
    frame = out["sample_table"].copy()
    frame["condition"] = "control"
    frame.loc[frame.patient_id.eq("p2"), "condition"] = "treated"
    cfg = out["manifest"]["settings"]
    with pytest.raises(ValueError, match="[Rr]epeat|[Dd]uplicate"):
        compare_sample_scores(
            frame,
            score_keys=cfg["feature_cols"],
            sample_col="sample_id",
            condition_col="condition",
            contrasts=[("control", "treated")],
            experimental_unit_col="patient_id",
        )
    with pytest.raises(ValueError, match="one observation"):
        analyze_ecosystem_covariation(
            frame,
            unit_col="patient_id",
            feature_cols=cfg["feature_cols"],
            feature_definition=cfg["feature_definition"],
            feature_scale=cfg["feature_scale"],
            n_bootstrap=0,
        )
    distinct = frame.drop_duplicates("patient_id")
    edges = analyze_ecosystem_covariation(
        distinct,
        unit_col="patient_id",
        feature_cols=cfg["feature_cols"],
        feature_definition=cfg["feature_definition"],
        feature_scale=cfg["feature_scale"],
        n_bootstrap=0,
    )
    assert edges["edges"].status.eq("not_estimable").all()
    assert edges["edges"].n_missing.eq(1).all()


def test_q1_q2_use_sample_rows_and_fraction_scale():
    # Known independent-patient feature table checks the receiving APIs, not biology.
    frame = pd.DataFrame(
        dict(
            sample_id=[f"s{i}" for i in range(6)],
            patient_id=[f"p{i}" for i in range(6)],
            condition=["A"] * 3 + ["B"] * 3,
            u=[0.1, 0.2, 0.3, 0.4, 0.5, 0.6],
            v=[0.8, 0.7, 0.6, 0.5, 0.4, 0.3],
        )
    )
    comparison = compare_sample_scores(
        frame,
        score_keys=["u", "v"],
        sample_col="sample_id",
        condition_col="condition",
        contrasts=[("A", "B")],
        experimental_unit_col="patient_id",
    )
    assert comparison.loc[comparison.score.eq("u"), "difference"].iloc[0] == pytest.approx(0.3)
    result = analyze_ecosystem_covariation(
        frame,
        unit_col="patient_id",
        feature_cols=["u", "v"],
        feature_definition="fixed_fixture",
        feature_scale="program_usage_fraction",
        n_bootstrap=0,
    )
    assert result["edges"].n_units.tolist() == [6]
    assert result["edges"].effect.tolist() == pytest.approx([-1])
    frame.loc[0, "u"] = 2
    with pytest.raises(ValueError, match="fractions"):
        analyze_ecosystem_covariation(
            frame,
            unit_col="patient_id",
            feature_cols=["u", "v"],
            feature_definition="fixed_fixture",
            feature_scale="program_usage_fraction",
            n_bootstrap=0,
        )


def test_convergence_review_never_becomes_ready_sample_feature(tmp_path):
    import json

    ref, _ = project_fixture(tmp_path)
    # Inject a recorded solver-review status into this controlled fixture.
    path = tmp_path / "projection" / "analysis.json"
    record = json.loads(path.read_text())
    record["settings"]["convergence_warnings"] = 1
    path.write_text(json.dumps(record))
    result = build_program_sample_features(
        tmp_path / "projection",
        reference_dir=ref,
        output_dir=tmp_path / "review",
        min_cells=2,
        min_valid_fraction=0.5,
    )
    rows = result["features"].query('sample_id in ["s1", "s2"]')
    assert rows.status.eq("review").all()
    assert rows.mean_usage_fraction.isna().all()
    assert rows.reason.eq("convergence_review").all()
