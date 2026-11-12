#!/usr/bin/env python3
"""Run frozen before/after implementations on a new, independently prepared study."""
from __future__ import annotations
import argparse
import json
import sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
SNAPSHOT=ROOT/'validation_outputs/annotation_consensus_development/before_snapshot'


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',choices=['before','after'],required=True)
    for name in ['input-h5ad','truth-tsv','output-dir']:
        parser.add_argument('--'+name,type=Path,required=True)
    parser.add_argument('--reference-source',default='protein_phenotype_reference')
    args=parser.parse_args()
    code_root=SNAPSHOT if args.source=='before' else ROOT
    sys.path.insert(0,str(code_root/'src'))
    # Import the selected package before loading the common evaluation runner.
    # Its package __path__ stays attached to that implementation throughout.
    import scLucid.analysis.annotation as annotation
    from scLucid.analysis.annotation import marker_metrics
    import scLucid.utils.manager as manager
    assert Path(annotation.__file__).resolve().is_relative_to(code_root/'src')
    assert Path(marker_metrics.__file__).resolve().is_relative_to(code_root/'src')
    sys.path.insert(0,str(ROOT))
    from validation.analysis import run_multidonor_annotation_benchmark as bench
    freeze=json.loads((ROOT/'validation/fixtures/annotation_consensus/validation_freeze.json').read_text())
    # A different implementation after independent results requires a new study,
    # not silently rerunning this claimed holdout.
    if args.source=='after':
        for path,digest in freeze['source_sha256'].items():
            assert bench.sha256(ROOT/path)==digest, f'Frozen source changed: {path}'
        options=freeze['marker_options']
        flat_options={k:v for k,v in options.items() if not k.startswith('refinement_')}
        bench.METHODS={
            'E_consensus_flat':{'method':'auroc_consensus','hierarchical':False,'marker_options':flat_options},
            'F_consensus_hierarchical':{'method':'auroc_consensus','hierarchical':True,'marker_options':options}}
    else:
        original=json.loads((SNAPSHOT/'snapshot_manifest.json').read_text())
        # Core source bytes must match the pre-change manifest.
        files=original['source_sha256']
        for path in sorted((code_root/'src/scLucid/analysis/annotation').glob('*.py')):
            key=str(path.relative_to(code_root))
            assert key in files, f'Unrecorded baseline module: {key}'
            assert bench.sha256(path)==files[key]
    result=bench.run(args.input_h5ad,args.truth_tsv,ROOT/'validation/fixtures/hao_annotation/panel.toml',
        ROOT/'validation/fixtures/hao_annotation/ontology.json',args.output_dir,reference_source=args.reference_source)
    # Correct the common runner's default source-path inventory to the modules
    # actually imported, while retaining the shared evaluation source hashes.
    result['source_hashes']={key:(bench.sha256(code_root/key) if key.startswith('src/') else value)
                             for key,value in result['source_hashes'].items()}
    result.update(implementation=args.source, actual_annotation_module=str(annotation.__file__),
        actual_marker_metrics_module=str(marker_metrics.__file__),
        validation_freeze_sha256=bench.sha256(ROOT/'validation/fixtures/annotation_consensus/validation_freeze.json'),
        evaluation_wrapper_sha256=bench.sha256(Path(__file__)),
        independent_evaluation=True,
        comparison_boundary='Frozen old B/C/D versus development-selected E/F on identical external counts, panel, preprocessing and reference gates; E/F isolates hierarchy with same root scoring thresholds.')
    (args.output_dir/'manifest.json').write_text(json.dumps(result,indent=2,default=str)+'\n')
    print(json.dumps({'status':result['status'],'source':args.source,'donors':result['test_donors']}))

if __name__=='__main__':main()
