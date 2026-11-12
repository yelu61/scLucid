"""N4 development-data acceptance: frozen definitions, ORA, sample handoff and replay.

Figure contract: descriptive two-patient usages and reference gene weights, not
condition differences or transport validation. Quantitative grid, Python-only,
183 x 105 mm, editable SVG/PDF and 300 dpi PNG; source CSVs beside each figure.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import anndata as ad
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from gseapy.parser import read_gmt
from threadpoolctl import threadpool_limits

from scLucid.tumor.microenvironment.covariation import analyze_ecosystem_covariation
from scLucid.tumor.program_annotation import (
    _read_analysis,
    annotate_programs,
    freeze_program_reference,
    load_program_reference,
)
from scLucid.tumor.program_features import build_program_sample_features
from scLucid.tumor.programs import _file_hash
from scLucid.tumor.programs_joint import project_malignant_programs


def figure(root):
    """All specimen means; positive top-five genes per program are a display subset."""
    features = _read_analysis(root / "joint_cnmf" / "features")["features"]
    ref = load_program_reference(root / "joint_cnmf" / "reference")
    programs = list(ref["catalogue"].index)
    usage = features.pivot(
        index="program_id", columns="sample_id", values="mean_usage_fraction"
    ).reindex(programs)
    chosen = sorted(
        {g for _, row in ref["spectra"].iterrows() for g in row[row > 0].nlargest(5).index}
    )
    weights = ref["spectra"].loc[programs, chosen]
    usage.to_csv(root / "figure_usage_source.csv")
    weights.to_csv(root / "figure_weights_source.csv")
    pd.DataFrame(
        {"display_id": [f"P{i+1}" for i in range(len(programs))], "program_id": programs}
    ).to_csv(root / "figure_program_ids.csv", index=False)
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "DejaVu Sans"],
            "font.size": 7,
            "pdf.fonttype": 42,
            "svg.fonttype": "none",
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )
    fig, axes = plt.subplots(
        1,
        2,
        figsize=(183 / 25.4, 105 / 25.4),
        gridspec_kw={"width_ratios": [1, 2.4]},
        layout="constrained",
    )
    for ax, data, title, label in zip(
        axes,
        [usage, weights],
        ["a  Specimen activity (2 patients)", "b  Positive top-five genes per program"],
        ["Mean usage fraction", "Relative count-space weight"],
    ):
        values = data.to_numpy(float)
        cmap = plt.get_cmap("Blues").copy()
        cmap.set_bad("#cccccc")
        image = ax.imshow(
            np.ma.masked_invalid(values),
            aspect="auto",
            cmap=cmap,
            vmin=0,
            vmax=1 if data is usage else float(np.nanmax(values)),
        )
        ax.set_xticks(range(data.shape[1]), data.columns, rotation=60, ha="right")
        ax.set_yticks(range(len(programs)), [f"P{i+1}" for i in range(len(programs))])
        ax.set_title(title, loc="left", fontsize=8)
        fig.colorbar(image, ax=ax, orientation="horizontal", pad=0.24, label=label, shrink=0.9)
    fig.suptitle("Frozen joint cNMF dictionary: development-data description", fontsize=9)
    fig.savefig(root / "program_handoff.svg")
    fig.savefig(root / "program_handoff.pdf")
    fig.savefig(root / "program_handoff.png", dpi=300)
    plt.close(fig)
    (root / "figure_qa.json").write_text(
        json.dumps(
            dict(
                claim="Descriptive feature handoff; no independently validated recurrence or condition effect",
                n_patients=2,
                n_selected_cells=635,
                replication="specimens map one-to-one to patients",
                center="arithmetic mean of valid projected malignant-cell usage fractions",
                spread="none; two descriptive specimen means, no inferential intervals",
                test="none in figure; ORA recorded separately with global program x term BH",
                exclusions="usage panel: none; weights panel: union of positive top-five genes per program only",
                background="grey means unavailable, never zero",
                units="new count-space reference; not original scaled-count N1 fractions",
                display_program_mapping="figure_program_ids.csv",
                preflight_notes="PNG is a 300 dpi engineering preview, not a TIFF submission. Width is 183/25.4 inches = 183 mm; static source scanner misreads the division.",
            ),
            indent=2,
        )
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=Path("data/moncada2020.pdac.h5ad"))
    parser.add_argument(
        "--source", type=Path, default=Path("validation_outputs/nmf_n23_20261014/moncada_final")
    )
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--replay-of", type=Path)
    args = parser.parse_args()
    root = args.output.resolve()
    root.mkdir(parents=True, exist_ok=False)
    a = ad.read_h5ad(args.input)
    resource = Path("src/scLucid/resources/human_hallmark_v2025.gmt")
    original_sets = read_gmt(str(resource))
    gene_sets = {name: sorted(set(genes)) for name, genes in original_sets.items()}
    categories = {
        "HALLMARK_E2F_TARGETS": "cell_cycle",
        "HALLMARK_G2M_CHECKPOINT": "cell_cycle",
        "HALLMARK_HYPOXIA": "stress",
        "HALLMARK_UNFOLDED_PROTEIN_RESPONSE": "stress",
    }
    sources = {
        "local_cnmf_A": args.source / "local_cnmf_PDAC-A",
        "joint_cnmf": args.source / "joint_cnmf",
        "meta_cnmf": args.source / "meta_cnmf_0.85",
        "joint_nmf": args.source / "joint_nmf",
    }
    design = dict(
        input_sha256=_file_hash(args.input),
        resource_file=str(resource),
        resource_sha256=_file_hash(resource),
        resource_terms=len(gene_sets),
        removed_duplicate_genes=sum(len(original_sets[k]) - len(v) for k, v in gene_sets.items()),
        scope="both patients are development data; no condition comparison or external validation",
        top_n=50,
        min_set_size=3,
        max_set_size=500,
        fdr=0.05,
        min_cells=30,
        min_valid_fraction=0.8,
        projection_max_iter=10000,
        active_threshold=0.2,
        active_rule="usage fraction > threshold",
        residual_threshold=None,
        full_gene_coverage=True,
        seed="no new factorization",
        reference_labels="Hallmark functional evidence only; no automatic CNV/technical causation label",
    )
    (root / "design.json").write_text(json.dumps(design, indent=2))
    records = {}
    with threadpool_limits(limits=1):
        for name, source in sources.items():
            directory = root / name
            directory.mkdir()
            if args.replay_of:
                reference_dir = args.replay_of / name / "reference"
                reference = load_program_reference(reference_dir)
            else:
                reference_dir = directory / "reference"
                reference = freeze_program_reference(
                    source,
                    output_dir=reference_dir,
                    definition_note="N4 fixed development dictionary; no outcome selection",
                )
            annotation = annotate_programs(
                reference_dir,
                gene_sets=gene_sets,
                background=list(reference["spectra"].columns),
                resource_name="bundled human Hallmark",
                resource_version=f"v2025; sha256={design['resource_sha256']}",
                resource_species="human",
                term_categories=categories,
                output_dir=directory / "annotation",
                top_n=50,
                min_set_size=3,
                max_set_size=500,
            )
            projection = project_malignant_programs(
                a,
                model_dir=reference_dir,
                output_dir=directory / "projection",
                sample_key="sample",
                patient_key="patient",
                malignant_key="cell_type",
                malignant_labels=["Cancer clone A", "Cancer clone B"],
                species="human",
                assay="scRNA-seq",
                min_cells=30,
                max_iter=10000,
            )
            handoff = build_program_sample_features(
                directory / "projection",
                reference_dir=reference_dir,
                annotation_dir=directory / "annotation",
                output_dir=directory / "features",
                min_cells=30,
                min_valid_fraction=0.8,
                active_threshold=0.2,
            )
            cfg = handoff["manifest"]["settings"]
            assert len(handoff["sample_table"]) == 2
            assert set(handoff["features"].source_status) == set(
                reference["catalogue"].source_status
            )
            assert len(handoff["features"]) == 2 * len(reference["catalogue"])
            q2 = analyze_ecosystem_covariation(
                handoff["sample_table"],
                unit_col="patient_id",
                feature_cols=cfg["feature_cols"],
                feature_definition=cfg["feature_definition"],
                feature_scale=cfg["feature_scale"],
                n_bootstrap=0,
            )
            assert q2["edges"].status.eq("not_estimable").all()
            q2["edges"].to_csv(directory / "q2_estimability.csv", index=False)
            handoff["features"].to_csv(directory / "sample_features.csv", index=False)
            records[name] = dict(
                n_programs=len(reference["catalogue"]),
                source_status=reference["catalogue"].source_status.value_counts().to_dict(),
                annotation_status=annotation["annotations"]
                .annotation_status.value_counts()
                .to_dict(),
                testable_ora=int(annotation["enrichment"].status.eq("ok").sum()),
                significant_ora=int(annotation["enrichment"].q_value.le(0.05).sum()),
                feature_status=handoff["features"].status.value_counts().to_dict(),
                n_projected=int(projection["cell_audit"].status.eq("projected").sum()),
                projection_warnings=projection["manifest"]["settings"]["convergence_warnings"],
                q2_status="not_estimable: two patients",
                q1_status="not_run: no condition contrast defined",
                reference_definition=cfg["definition_id"],
                feature_definition=cfg["feature_definition"],
            )
            if args.replay_of:
                for stage, fresh in [
                    ("annotation", annotation),
                    ("projection", projection),
                    ("features", handoff),
                ]:
                    saved = _read_analysis(args.replay_of / name / stage)
                    for key in fresh["manifest"]["tables"]:
                        pd.testing.assert_frame_equal(
                            fresh[key],
                            saved[key],
                            check_dtype=False,
                            check_names=False,
                            atol=1e-10,
                            rtol=1e-10,
                        )
    if not args.replay_of:
        figure(root)
    record = dict(
        status="PASS_N4_ENGINEERING",
        runs=records,
        replay=bool(args.replay_of),
        source_sha256={
            p: _file_hash(p)
            for p in [
                __file__,
                "src/scLucid/tumor/program_annotation.py",
                "src/scLucid/tumor/program_features.py",
                "src/scLucid/tumor/programs_joint.py",
                "src/scLucid/tumor/microenvironment/covariation.py",
            ]
        },
        limitations=[
            "two development patients; N5 unexecuted",
            "ORA conditional on fixed 500 discovery genes; no mechanistic or differential-expression claim",
            "No automatic QC/CNV filtering, ranked GSEA or signature scoring; these require separate evidence/declared methods",
        ],
    )
    (root / "execution.json").write_text(json.dumps(record, indent=2))
    print(json.dumps(record, indent=2))


if __name__ == "__main__":
    main()
