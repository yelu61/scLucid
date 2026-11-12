#!/usr/bin/env python3
"""Select a consensus profile using only prespecified Hao P1/P2 development donors."""
from __future__ import annotations
import json
import os
from pathlib import Path
import subprocess
import sys
import hashlib
from itertools import product

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / 'src'))
import anndata as ad
import pandas as pd
from validation.analysis import run_multidonor_annotation_benchmark as bench


def main():
    out = ROOT / 'validation_outputs/annotation_consensus_development'
    design_path = ROOT / 'validation/fixtures/annotation_consensus/development_design.json'
    design = json.loads(design_path.read_text())
    source = ROOT / 'data/external/hao_citeseq/prepared'
    panel = ROOT / design['fixed_panel']
    ontology = ROOT / 'validation/fixtures/hao_annotation/ontology.json'
    truth = pd.read_csv(source / 'truth.tsv', sep='\t', dtype=str, keep_default_na=False)
    dev = truth.loc[truth.split.eq('development')].copy()
    assert set(dev.donor) == set(design['development_donors'])
    assert set(dev.donor).isdisjoint(design['previously_inspected_regression_only'])
    # The historical runner accepts only split=test. Create an explicitly
    # documented P1/P2-only adapter, never recategorizing P3-P8 for development.
    before = out / 'before_snapshot'
    inputs = out / 'baseline_development_inputs'
    inputs.mkdir(exist_ok=True)
    assert not (out / 'selected_profile.json').exists(), 'Refuse to overwrite selection'
    matrix = ad.read_h5ad(source / 'counts.h5ad')
    matrix = matrix[dev.cell_id].copy()
    matrix.write_h5ad(inputs / 'counts.h5ad')
    dev['original_split'] = dev['split']
    dev['split'] = 'test'
    dev.to_csv(inputs / 'truth.tsv', sep='\t', index=False)
    (inputs / 'adapter.json').write_text(json.dumps({'purpose':'Historical-runner API adapter only; ALL cells are original development P1/P2', 'donors':sorted(set(dev.donor)), 'design_sha256':bench.sha256(design_path)},indent=2))
    baseline = out / 'before_development'
    subprocess.run([sys.executable, str(before / 'validation/analysis/run_multidonor_annotation_benchmark.py'),
        '--input-h5ad', str(inputs / 'counts.h5ad'), '--truth-tsv', str(inputs / 'truth.tsv'),
        '--marker-toml', str(panel), '--ontology-json', str(ontology), '--output-dir', str(baseline)], check=True,
        env={**os.environ, 'PYTHONPATH':str(before / 'src')}, cwd=before)
    metrics = pd.read_csv(baseline / 'donor_metrics.tsv', sep='\t')
    baseline_lineage = metrics.loc[(metrics.method=='B_overlap_flat') & (metrics.scenario=='full_panel') & (metrics.level=='lineage') & (metrics.evaluation_scope=='all_reference'), 'macro_f1'].mean()
    results=[]
    for confidence, fraction in product(design['grid']['min_confidence'], design['grid']['min_support_fraction']):
        name=f'c{confidence:.2f}_s{fraction:.2f}'
        options={**design['fixed_options'], 'min_confidence':confidence, 'min_support_fraction':fraction}
        bench.METHODS={'F_consensus_hierarchical':{'method':'auroc_consensus','hierarchical':True,'marker_options':options}}
        dest=out / name
        bench.run(source/'counts.h5ad', source/'truth.tsv', panel, ontology, dest, evaluation_split='development')
        m=pd.read_csv(dest/'donor_metrics.tsv',sep='\t')
        m=m[(m.scenario=='full_panel') & (m.evaluation_scope=='all_reference')]
        rejection=pd.read_csv(dest/'donor_rejection.tsv',sep='\t')
        rejection=rejection[rejection.scenario!='full_panel']
        quality=m.groupby('level').macro_f1.mean()
        wrong=(rejection.incorrect_fine_assignment_rate + rejection.incorrect_coarse_assignment_rate).mean()
        known_unknown=rejection.in_panel_strict_unknown_rate.mean()
        results.append({'profile':name, 'min_confidence':confidence, 'min_support_fraction':fraction,
            'lineage_macro_f1':quality['lineage'], 'family_macro_f1':quality['family'], 'subtype_macro_f1':quality['subtype'],
            'ood_wrong_assignment':wrong, 'in_panel_strict_unknown':known_unknown,
            'objective':quality.mean()-.5*wrong-.25*known_unknown,
            'eligible':quality['lineage']>=baseline_lineage-.03, 'baseline_lineage_macro_f1':baseline_lineage})
        pd.DataFrame(results).to_csv(out/'development_grid.tsv',sep='\t',index=False)
    grid=pd.DataFrame(results)
    selectable=grid[grid.eligible] if grid.eligible.any() else grid
    selected=selectable.sort_values(['objective','min_confidence','min_support_fraction'],ascending=False).iloc[0]
    options={**design['fixed_options'],'min_confidence':float(selected.min_confidence),'min_support_fraction':float(selected.min_support_fraction)}
    record={'design_sha256':bench.sha256(design_path),'selected_profile':selected.profile,'selection_constraint_met':bool(grid.eligible.any()),
        'selected_using_only':['P1','P2'], 'independent_predictions_seen':False, 'marker_options':options,
        'selection_metrics':selected.to_dict(), 'development_grid_sha256':bench.sha256(out/'development_grid.tsv')}
    (out/'selected_profile.json').write_text(json.dumps(record,indent=2)+'\n')
    print(json.dumps(record,indent=2))

if __name__=='__main__':
    main()
