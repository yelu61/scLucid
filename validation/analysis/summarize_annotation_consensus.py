#!/usr/bin/env python3
"""Compare immutable old/new external predictions, including reference sensitivity."""
from __future__ import annotations
import json
from pathlib import Path
import shutil
import sys
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
import pandas as pd
from validation.analysis.run_multidonor_annotation_benchmark import (
    score_levels, score_rejection, known, SCENARIOS, descendants, donor_equal_and_paired, sha256,
)


def main():
    base=ROOT/'validation_outputs/annotation_kotliarov_independent'
    source=ROOT/'data/external/kotliarov2020_annotation'
    output=ROOT/'docs/assets/annotation_validation/consensus_independent'
    output.mkdir(parents=True,exist_ok=True)
    ontology=json.loads((ROOT/'validation/fixtures/hao_annotation/ontology.json').read_text())
    manifests={side:json.loads((base/side/'manifest.json').read_text()) for side in ['before','after']}
    assert all(v['status']=='COMPLETED' for v in manifests.values())
    assert manifests['before']['input_hashes']==manifests['after']['input_hashes']
    assert manifests['before']['preprocessing']==manifests['after']['preprocessing']
    # Independent runs must produce byte-identical clusters for every donor.
    clusters={}
    for p in sorted((base/'before').glob('donor_*/clusters.tsv')):
        other=base/'after'/p.relative_to(base/'before')
        assert sha256(p)==sha256(other), f'Clustering differs: {p}'
        clusters[str(p.relative_to(base/'before'))]=sha256(p)
    predictions=pd.concat([pd.read_csv(base/side/'cell_predictions.tsv',sep='\t',dtype=str,keep_default_na=False) for side in ['before','after']],ignore_index=True)
    metrics=pd.concat([pd.read_csv(base/side/'donor_metrics.tsv',sep='\t') for side in ['before','after']],ignore_index=True)
    rejections=pd.concat([pd.read_csv(base/side/'donor_rejection.tsv',sep='\t') for side in ['before','after']],ignore_index=True)
    rejections['reference_source']='protein_phenotype_reference'
    # Score T-only families separately: whole-panel family scores also include B/NK.
    primary=pd.read_csv(source/'prepared/truth.tsv',sep='\t',dtype=str,keep_default_na=False).set_index('cell_id')
    sensitivity=pd.read_csv(source/'t_only_sensitivity_truth.tsv',sep='\t',dtype=str,keep_default_na=False).set_index('cell_id')
    extra_metrics,extra_rejections=[],[]
    for ref_name,ref in [('primary_T_only',primary),('sensitivity_T_only',sensitivity)]:
        ref=ref.copy()
        ref.loc[ref.reference_lineage.ne('T cells'),['reference_label','reference_lineage','reference_family','reference_subtype']]=''
        classes={level:sorted(set(ref.loc[ref[f'reference_{level}'].map(known),f'reference_{level}'])) for level in ['lineage','family','subtype']}
        for (donor,method,scenario),g in predictions.groupby(['donor','method','scenario']):
            truth=ref.reindex(g.cell_id).fillna('')
            pred=pd.Series(g.raw_prediction.to_numpy(),index=truth.index)
            m,_,_=score_levels(truth,pred,ontology,classes_by_level=classes)
            for key,value in {'donor':donor,'method':method,'scenario':scenario,'reference_source':ref_name}.items():m[key]=value
            extra_metrics.append(m)
            removed=descendants(SCENARIOS[scenario],ontology) if SCENARIOS[scenario] else set()
            r,_=score_rejection(truth,pred,ontology,removed)
            extra_rejections.append({**r,'donor':donor,'method':method,'scenario':scenario,'reference_source':ref_name})
    metrics=pd.concat([metrics,*extra_metrics],ignore_index=True)
    rejections=pd.concat([rejections,pd.DataFrame(extra_rejections)],ignore_index=True)
    rejections['wrong_assignment_rate']=rejections.incorrect_fine_assignment_rate+rejections.incorrect_coarse_assignment_rate
    rejections['safe_rejection_rate']=rejections.strict_unknown_rate+rejections.correct_ancestor_fallback_rate
    metrics.to_csv(output/'donor_metrics.tsv',sep='\t',index=False)
    rejections.to_csv(output/'donor_rejection.tsv',sep='\t',index=False)
    summary,_=donor_equal_and_paired(metrics)
    summary.to_csv(output/'donor_equal_summary.tsv',sep='\t',index=False)
    r=rejections.assign(level='ontology_rejection')
    measures=['strict_unknown_rate','correct_ancestor_fallback_rate','wrong_assignment_rate','safe_rejection_rate','in_panel_strict_unknown_rate','in_panel_lineage_rejection_rate','in_panel_family_rejection_rate','in_panel_subtype_rejection_rate']
    rs,_=donor_equal_and_paired(r,measures=measures)
    rs.to_csv(output/'donor_equal_rejection_summary.tsv',sep='\t',index=False)
    paired=[]
    for table,cols in [(metrics,['macro_f1','accuracy','coverage']), (r,measures)]:
        keys=['reference_source','scenario','level']+(['evaluation_scope'] if 'evaluation_scope' in table else [])
        for labels,g in table.groupby(keys,dropna=False):
            for metric in cols:
                pivot=g.pivot(index='donor',columns='method',values=metric)
                for new,old in [('F_consensus_hierarchical','D_auroc_hierarchical'),('F_consensus_hierarchical','B_overlap_flat'),('E_consensus_flat','C_auroc_flat'),('F_consensus_hierarchical','E_consensus_flat')]:
                    if new not in pivot or old not in pivot:continue
                    complete=pivot[[new,old]].dropna();delta=complete[new]-complete[old]
                    for donor,value in delta.items():
                        paired.append({**dict(zip(keys,labels)),'comparison':new+'-minus-'+old,'metric':metric,'donor':donor,'difference':value,'paired_mean':delta.mean(),'n_paired_donors':len(delta)})
    pd.DataFrame(paired).to_csv(output/'paired_differences.tsv',sep='\t',index=False)
    pc=pd.concat([pd.read_csv(base/side/'per_class_metrics.tsv',sep='\t') for side in ['before','after']],ignore_index=True)
    pc.to_csv(output/'per_class_metrics.tsv',sep='\t',index=False)
    for name in ['protein_gate_diagnostics.json','protein_gate_coverage.tsv','preparation_manifest.json']:
        shutil.copy2(source/'prepared'/name,output/name)
    for name in ['protocol.json','reference_sensitivity_protocol.json','adt_quality_review.json','t_only_sensitivity_summary.json']:
        if (source/name).exists():shutil.copy2(source/name,output/name)
    for name in ['development_grid.tsv','refinement_grid.tsv','selected_profile.json','final_profile.json']:
        shutil.copy2(ROOT/'validation_outputs/annotation_consensus_development'/name,output/name)
    shutil.copy2(ROOT/'validation/fixtures/annotation_consensus/validation_freeze.json',output/'validation_freeze.json')
    record={'status':'COMPLETED','independent_dataset':'Kotliarov2020','n_donors':len(manifests['after']['test_donors']),
        'matched_cluster_sha256':clusters,'manual_review_passed':False,'annotation_parameters_selected_using_only':['P1','P2'],
        'baseline_snapshot_manifest_sha256':sha256(ROOT/'validation_outputs/annotation_consensus_development/before_snapshot/snapshot_manifest.json'),
        'runs':{side:{**{k:v for k,v in m.items() if k not in ['method_parameters','timings']},'full_manifest_sha256':sha256(base/side/'manifest.json'),'predictions_sha256':sha256(base/side/'cell_predictions.tsv')} for side,m in manifests.items()},
        'comparison_analysis_sha256':sha256(Path(__file__)),'reference_sensitivity':'Added following ADT-only QC before any annotation performance readout; same frozen predictions, no RNA parameter retuning. Primary protocol unchanged.'}
    (output/'run_record.json').write_text(json.dumps(record,indent=2)+'\n')
    primary_summary=summary[(summary.reference_source=='protein_phenotype_reference')&(summary.scenario=='full_panel')&(summary.evaluation_scope=='all_reference')]
    print(primary_summary.pivot(index='method',columns=['level','metric'],values='donor_equal_mean').round(4).to_string())
    print(rs[(rs.reference_source=='protein_phenotype_reference')&(rs.scenario!='full_panel')].pivot(index=['scenario','method'],columns='metric',values='donor_equal_mean').round(4).to_string())
if __name__=='__main__':main()
