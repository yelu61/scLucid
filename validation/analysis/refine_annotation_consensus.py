#!/usr/bin/env python3
"""Second, explicitly documented development-only refinement threshold search."""
from pathlib import Path
import json
import sys
from itertools import product
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT)); sys.path.insert(0,str(ROOT/'src'))
import pandas as pd
from validation.analysis import run_multidonor_annotation_benchmark as bench


def main():
    out=ROOT/'validation_outputs/annotation_consensus_development'
    initial=json.loads((out/'selected_profile.json').read_text())
    source=ROOT/'data/external/hao_citeseq/prepared'
    design_path=ROOT/'validation/fixtures/annotation_consensus/refinement_design.json'
    design=json.loads(design_path.read_text())
    assert not (out/'final_profile.json').exists()
    rows=[{**initial['selection_metrics'],'refinement_min_confidence':initial['marker_options']['min_confidence'],
           'refinement_min_score_margin':initial['marker_options']['min_score_margin']}]
    for confidence,margin in product(design['refinement_min_confidence'],design['refinement_min_score_margin']):
        name=f'refine_c{confidence:.2f}_m{margin:.2f}'
        options={**initial['marker_options'],'refinement_min_confidence':confidence,'refinement_min_score_margin':margin}
        bench.METHODS={'F_consensus_hierarchical':{'method':'auroc_consensus','hierarchical':True,'marker_options':options}}
        dest=out/name
        bench.run(source/'counts.h5ad',source/'truth.tsv',ROOT/'validation/fixtures/hao_annotation/panel.toml',
            ROOT/'validation/fixtures/hao_annotation/ontology.json',dest,evaluation_split='development')
        m=pd.read_csv(dest/'donor_metrics.tsv',sep='\t');m=m[(m.scenario=='full_panel')&(m.evaluation_scope=='all_reference')]
        r=pd.read_csv(dest/'donor_rejection.tsv',sep='\t');r=r[r.scenario!='full_panel']
        q=m.groupby('level').macro_f1.mean();wrong=(r.incorrect_fine_assignment_rate+r.incorrect_coarse_assignment_rate).mean();rejected=r.in_panel_strict_unknown_rate.mean()
        rows.append({'profile':name,'refinement_min_confidence':confidence,'refinement_min_score_margin':margin,
            'lineage_macro_f1':q['lineage'],'family_macro_f1':q['family'],'subtype_macro_f1':q['subtype'],
            'ood_wrong_assignment':wrong,'in_panel_strict_unknown':rejected,'objective':q.mean()-.5*wrong-.25*rejected,
            'eligible':q['lineage']>=initial['selection_metrics']['baseline_lineage_macro_f1']-.03})
        pd.DataFrame(rows).to_csv(out/'refinement_grid.tsv',sep='\t',index=False)
    grid=pd.DataFrame(rows)
    winner=grid[grid.eligible].sort_values(['objective','refinement_min_confidence','refinement_min_score_margin'],ascending=False).iloc[0]
    options={**initial['marker_options'],'refinement_min_confidence':float(winner.refinement_min_confidence),'refinement_min_score_margin':float(winner.refinement_min_score_margin)}
    record={'initial_selection':initial,'refinement_design_sha256':bench.sha256(design_path),
        'selected_using_only':['P1','P2'],'independent_predictions_seen':False,'selected_profile':winner.profile,
        'marker_options':options,'selection_metrics':winner.to_dict(),'refinement_grid_sha256':bench.sha256(out/'refinement_grid.tsv')}
    (out/'final_profile.json').write_text(json.dumps(record,indent=2)+'\n')
    print(json.dumps(record,indent=2))
if __name__=='__main__':main()
