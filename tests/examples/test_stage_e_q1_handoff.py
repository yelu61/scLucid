"""Exercise the actual QC/PP persistence to paired-Q1 engineering handoff."""

import json
from pathlib import Path

import pandas as pd

from validation.qc_preprocess.run_stage_e_q1_handoff import audit_q1_outputs, run


def test_saved_policy_variants_feed_auditable_paired_q1(tmp_path):
    report = run(
        tmp_path / "stage_e",
        n_donors=3,
        cells_per_stratum=4,
        qc_variants=("recommended",),
        pp_variants=("baseline", "deviance"),
    )

    assert report["status"] == "PASS_ENGINEERING_HANDOFF"
    assert report["scientific_performance"] == "NOT_EVALUATED"
    assert report["selected_policy_variant"] is None
    assert len(report["variants"]) == 2
    for variant in report["variants"]:
        assert variant["status"] == "COMPLETED"
        assert variant["h5ad_verification"]["status"] == "COMPLETE"
        assert variant["q1"]["execution_status"] == "COMPLETED"
        assert variant["q1"]["biological_units"] == 3
        assert variant["q1"]["samples"] == 6
        effects = pd.read_csv(
            Path(variant["q1_output_dir"]) / "abundance_state_effects.csv"
        )
        assert len(effects) == 4
        assert set(effects["status"]).issubset({"ok", "degenerate_variance"})
        assert effects.loc[effects["status"].eq("degenerate_variance"), "reason"].ne("").all()
        audit_q1_outputs(Path(variant["variant_dir"]))


def test_q1_output_tampering_is_not_accepted_by_independent_audit(tmp_path):
    report = run(
        tmp_path / "stage_e",
        n_donors=3,
        cells_per_stratum=4,
        qc_variants=("recommended",),
        pp_variants=("baseline",),
    )
    variant_dir = Path(report["variants"][0]["variant_dir"])
    effects_path = variant_dir / "q1" / "abundance_state_effects.csv"
    effects_path.write_text(effects_path.read_text() + "\n")

    try:
        audit_q1_outputs(variant_dir)
    except ValueError as error:
        assert "hash" in str(error).lower()
    else:
        raise AssertionError("Changed Q1 output must fail hash/readback audit")

    assert json.loads((tmp_path / "stage_e" / "summary.json").read_text())["status"] == (
        "PASS_ENGINEERING_HANDOFF"
    )
