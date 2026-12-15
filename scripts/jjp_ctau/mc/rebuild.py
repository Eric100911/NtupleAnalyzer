#!/usr/bin/env python3
"""Rebuild JJP MC selected trees with the existing assocPV+GEN-match selection.

LCG109a is required. Inputs/outputs are immutable manifests and fresh directories.
No lifetime/error cut, extra vertex/trigger cut, or slot reorder is introduced.
"""
from __future__ import annotations
import argparse
from scripts.jjp_ctau.config import parse_options
from dataclasses import replace
import datetime
import json
from pathlib import Path
import shutil
import os
import tempfile
import sys
import time
import numpy as np
REPO=Path(__file__).resolve().parents[3]
CLASSES=('TPS','DPS_1','DPS_2_CS','DPS_2_G','SPS_CS','SPS_G')
RAW_NAMES={'TPS':'TPS','DPS_1':'DPS1','DPS_2_CS':'DPS2_CS','DPS_2_G':'DPS2_G','SPS_CS':'SPS_CS','SPS_G':'SPS_G'}
_DICTIONARY_READY=False
DEFAULT_BASE=Path('/home/storage29/users/chiwang/JpsiJpsiPhi/analysis/Efficiency/v06_all_subprocesses_20261108/transfer')


def source_file_indices(entries, offsets):
    """Map global original chain entry to ordered manifest file, including empties."""
    return np.searchsorted(np.asarray(offsets)[1:], entries, side='right')


def validate_output(path):
    import uproot
    import awkward as ak
    from scripts.jjp_ctau.studies.raw import valid
    with uproot.open(path) as root:
        tree=root['selected']
        fields=[f'{obj}_{field}' for obj in ('Jpsi_1','Jpsi_2','Phi') for field in ('mass','pt','px','py','pz','ctau','ctauErr')]
        arrays=tree.arrays(fields+['sel_'+f for f in fields]+['bestCandIdx','source_entry','source_file_index'],library='ak')
        idx=np.asarray(arrays['bestCandIdx']); rows=np.arange(len(idx));copied={}
        for field in fields:
            source=np.asarray(arrays[field][ak.local_index(arrays[field])==arrays['bestCandIdx']][:,0]) if len(idx) else np.array([])
            selected=np.asarray(arrays['sel_'+field])
            same=(source==selected)|(np.isnan(source)&np.isnan(selected))
            if not np.all(same):raise AssertionError(f'Copied values differ: {field}')
            copied[field]={'exact_matches_including_nan':int(same.sum()),'nonfinite':int((~np.isfinite(selected)).sum()),'sentinel':int((np.isfinite(selected)&~valid(selected)).sum())}
        identity=list(zip(np.asarray(arrays['source_file_index']).tolist(),np.asarray(arrays['source_entry']).tolist()))
        if len(set(identity))!=len(identity):raise AssertionError('Duplicate source identities')
    return {'rows':len(idx),'copied_fields':copied,'unique_source_identity':True}




def validate_external_source(path, manifest_path):
    """Compare persisted identities and 21 scalars with independent raw reads."""
    import uproot
    import awkward as ak
    manifest=json.loads(Path(manifest_path).read_text())
    offsets=manifest['chain_entry_offsets']
    fields=[f'{obj}_{field}' for obj in ('Jpsi_1','Jpsi_2','Phi') for field in ('mass','pt','px','py','pz','ctau','ctauErr')]
    ids=['runNum','lumiNum','evtNum']
    with uproot.open(path) as root:
        selected=root['selected'].arrays(['source_entry','source_file_index','bestCandIdx']+ids+['sel_'+f for f in fields],library='ak')
    source_entries=np.asarray(selected['source_entry']);file_indices=np.asarray(selected['source_file_index'])
    checked=0;files_checked=0
    for file_index,raw_path in enumerate(manifest['files']):
        rows=np.flatnonzero(file_indices==file_index)
        if not len(rows):continue
        local=source_entries[rows]-offsets[file_index]
        if np.any(local>=offsets[file_index+1]-offsets[file_index]):raise AssertionError('Raw local index outside source file')
        with uproot.open(raw_path) as root:
            raw=root[manifest['tree']].arrays(ids+fields,library='ak')
        for row,entry in zip(rows,local):
            entry=int(entry);best=int(selected['bestCandIdx'][row])
            for key in ids:
                if int(raw[key][entry])!=int(selected[key][row]):raise AssertionError(f'External event identity differs: {raw_path} {entry} {key}')
            for key in fields:
                a=float(raw[key][entry][best]);b=float(selected['sel_'+key][row])
                if not (a==b or (np.isnan(a) and np.isnan(b))):raise AssertionError(f'External selected scalar differs: {raw_path} {entry} {key}')
            checked+=1
        files_checked+=1
    if checked!=len(source_entries):raise AssertionError('Not every selected row externally checked')
    return {'selected_rows_checked':checked,'source_files_with_selected_rows':files_checked,'event_identity_fields':ids,'exact_scalar_fields':fields,'all_external_raw_values_match':True}


def validate_selection_output(path):
    """Independently rerun existing winner and GEN predicates on saved rows."""
    import ROOT
    from ntuple_analyzer.pipeline_common import declare_rdf_helpers,MUON_ID_BRANCHES
    from scripts.kinematics.merge_apply_cuts import build_best_index_expr,build_genmatch_expr
    declare_rdf_helpers()
    rdf=ROOT.RDataFrame('selected',str(path)).Define('muon_id_mask',MUON_ID_BRANCHES['soft'])
    rdf=rdf.Define('check_best',build_best_index_expr('JJP_mc')).Define('check_genmatch',build_genmatch_expr('JJP_mc'))
    total=rdf.Count();wrong=rdf.Filter('check_best != bestCandIdx').Count();bad=rdf.Filter('!check_genmatch').Count()
    ROOT.RDF.RunGraphs([total,wrong,bad])
    result={'rows':int(total.GetValue()),'wrong_best_index':int(wrong.GetValue()),'failed_genmatch':int(bad.GetValue())}
    if result['wrong_best_index'] or result['failed_genmatch']:raise AssertionError(result)
    return result


def rebuild_class(sample, files, output_dir, jobs=1):
    import ROOT
    import uproot
    from ntuple_analyzer.pipeline_common import (TREE_NAME,MUON_ID_BRANCHES,build_root_string_vector,declare_rdf_helpers,get_dataset_schema,define_selected_columns)
    from scripts.kinematics.merge_apply_cuts import build_best_index_expr,build_genmatch_expr,prepare_snapshot_metadata,apply_snapshot_casts
    if sample not in CLASSES:raise ValueError(sample)
    path=output_dir/f'jjp_mc_{sample.lower()}_selected.root'
    if path.exists():raise FileExistsError(path)
    info=[];offsets=[0]
    for file in files:
        with uproot.open(file) as root:entries=root[TREE_NAME].num_entries
        stat=Path(file).stat();info.append({'path':str(Path(file).resolve()),'entries':entries,'bytes':stat.st_size,'mtime_ns':stat.st_mtime_ns});offsets.append(offsets[-1]+entries)
    manifest={'sample':sample,'tree':TREE_NAME,'files':[r['path'] for r in info],'metadata':info,'chain_entry_offsets':offsets}
    (output_dir/f'{sample}_input_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    ROOT.gROOT.SetBatch(True)
    # Preserve nested trigger vectors; Snapshot needs their explicit dictionary.
    global _DICTIONARY_READY
    if not _DICTIONARY_READY:
        dictionary_dir=Path(tempfile.mkdtemp(prefix='jjp_rebuild_dict_',dir='/tmp/chiw'))
        previous_cwd=Path.cwd()
        try:
            os.chdir(dictionary_dir)
            ROOT.gInterpreter.GenerateDictionary('ROOT::VecOps::RVec<std::vector<int>>', 'ROOT/RVec.hxx;vector')
        finally:
            os.chdir(previous_cwd)
        _DICTIONARY_READY=True
    if jobs>1 and not ROOT.IsImplicitMTEnabled():ROOT.EnableImplicitMT(jobs)
    declare_rdf_helpers();schema=get_dataset_schema('JJP','mc')
    schema=replace(schema,selected_branch_map=tuple((a.replace('_Idx','_RecoKaonTrackIdx'),b.replace('_Idx','_RecoKaonTrackIdx')) if a in ('Phi_K_1_Idx','Phi_K_2_Idx') else (a,b) for a,b in schema.selected_branch_map))
    columns,casts=prepare_snapshot_metadata(files[0],schema)
    rdf=ROOT.RDataFrame(TREE_NAME,build_root_string_vector(files))
    rdf=rdf.Define('source_entry','static_cast<ULong64_t>(rdfentry_)')
    limits=','.join(str(v)+'ULL' for v in offsets[1:])
    function_name='RebuildSourceFile_'+sample
    ROOT.gInterpreter.Declare(f'int {function_name}(ULong64_t e) {{ const std::vector<ULong64_t> ends={{{limits}}}; return static_cast<int>(std::upper_bound(ends.begin(),ends.end(),e)-ends.begin()); }}')
    expr=f'{function_name}(source_entry)'
    rdf=rdf.Define('source_file_index',expr)
    total=rdf.Count()
    rdf=rdf.Define('muon_id_mask',MUON_ID_BRANCHES['soft'])
    rdf=rdf.Define('bestCandIdx',build_best_index_expr(schema.schema_key))
    selected=rdf.Filter('bestCandIdx >= 0','pass_assocPV_selection');kin=selected.Count()
    selected=selected.Filter(build_genmatch_expr(schema.schema_key),'pass_genmatch_selection');matched=selected.Count()
    # Copy every selected field from the already chosen original candidate.
    selected=apply_snapshot_casts(define_selected_columns(selected,schema),casts)
    options=ROOT.RDF.RSnapshotOptions();options.fMode='CREATE';options.fLazy=True
    snapshot=selected.Snapshot('selected',str(path),build_root_string_vector(columns+['source_entry','source_file_index']),options)
    start=time.time();ROOT.RDF.RunGraphs([total,kin,matched,snapshot])
    result={'sample':sample,'status':'complete','output':str(path.resolve()),'files':len(files),'input_events':int(total.GetValue()),'assocPV_selected':int(kin.GetValue()),'genmatched_selected':int(matched.GetValue()),'elapsed_seconds':time.time()-start,'output_bytes':path.stat().st_size,'manifest':str((output_dir/f'{sample}_input_manifest.json').resolve()),'validation':validate_output(path)}
    if result['input_events']!=offsets[-1]:raise AssertionError('Input count mismatch')
    (output_dir/f'{sample}_result.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps(result | {'validation':'copied fields verified'}),flush=True)
    return result


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--raw-base',type=Path,default=DEFAULT_BASE)
    parser.add_argument('--samples',nargs='+',choices=CLASSES,default=list(CLASSES))
    parser.add_argument('--output-dir',type=Path,required=True)
    parser.add_argument('--max-files',type=int,help='Bounded smoke only; default all files')
    parser.add_argument('--jobs',type=int,default=1,help='Must be one: reliable external raw source-entry mapping')
    args=parse_options(parser, argv)
    if args.jobs != 1:parser.error('Use --jobs 1: this ROOT IMT chain does not provide externally reliable rdfentry_ source mapping')
    args.output_dir.mkdir(parents=True,exist_ok=False)
    summary={'created_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'argv':sys.argv,'raw_base':str(args.raw_base),'population':'Existing BestCandIndexJJP soft-muon assocPV selection then existing GEN match AFTER winner; no extra cuts or lifetime selection; stored Jpsi slots unchanged.','source_identity':'Single-thread RDF only: source_entry is original global ordered-chain entry, externally verified; source_file_index from manifest offsets. IMT is rejected after reproduced raw mapping failure.','jobs':args.jobs,'disk_free_bytes_at_start':shutil.disk_usage(args.output_dir).free,'classes':{}}
    if summary['disk_free_bytes_at_start']<5*1024**3:raise RuntimeError('Need at least 5GiB free scratch')
    for sample in args.samples:
        files=sorted(str(p.resolve()) for p in (args.raw_base/('JJP_'+RAW_NAMES[sample])).glob('*.root'))
        if args.max_files:files=files[:args.max_files]
        if not files:raise FileNotFoundError(f'No raw files for {sample}')
        print(f'[start] {sample}: {len(files)} files',flush=True)
        summary['classes'][sample]=rebuild_class(sample,files,args.output_dir,args.jobs)
        (args.output_dir/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
        (args.output_dir/'selected_manifest.json').write_text(json.dumps({c:r['output'] for c,r in summary['classes'].items()},indent=2)+'\n')
    return 0
if __name__=='__main__':raise SystemExit(main())
