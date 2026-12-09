#!/usr/bin/env python3
"""Read-only stored-Phi genealogy audit of existing selected MC rows (LCG109a).

Reports observable stored-code patterns only. It does not infer prompt origin,
select raw candidates, change selected rows or associate a hard-process seed.
"""
from __future__ import annotations
import argparse
from scripts.jjp_ctau.config import parse_options
from collections import Counter
import json
from pathlib import Path
import sys
import awkward as ak
import uproot

CLASSES=('TPS','DPS_1','DPS_2_CS','DPS_2_G','SPS_CS','SPS_G')
SELECTED_BASE=Path('/home/storage29/users/chiwang/JpsiJpsiPhi/MC_samples/selected-merged-v3')
DEFAULT_PATHS={name:SELECTED_BASE/f'jjp_mc_{name.lower()}_selected.root' for name in CLASSES}
BRANCHES=('bestCandIdx','Phi_K_1_genMatchIdx','Phi_K_2_genMatchIdx',
          'Phi_K_1_genMatchSource','Phi_K_2_genMatchSource',
          'MC_GenPart_pdgId','MC_GenPart_motherPdgId','MC_GenPart_motherGenIdx')


def open_heavy_hadron_code(pdg,heavy):
    """Absolute meson/baryon digit pattern; exclude quarks, diquarks, quarkonia."""
    if heavy not in (4,5):raise ValueError('heavy must be charm4 or beauty5')
    value=abs(int(pdg));core=value%10000
    if not 100<=value<1000000000:return False
    q1=core//1000;q2=(core//100)%10;q3=(core//10)%10
    if q1==0:return 1<=q2<=6 and 1<=q3<=6 and q2!=q3 and heavy in (q2,q3)
    return all(1<=q<=6 for q in (q1,q2,q3)) and heavy in (q1,q2,q3)


def audit_file(path,tree_name='selected'):
    """Follow only selected matched Phi's retained chain, retaining row accounting."""
    path=Path(path)
    counts=Counter();mother=Counter();terminal=Counter();chain_length=Counter()
    with uproot.open(path,handler=uproot.source.file.MultithreadedFileSource,num_workers=1) as root:
        tree=root[tree_name];available=set(tree.keys())
        missing=set(BRANCHES)-available
        if missing:raise ValueError(f'{path}: missing selected truth branches {sorted(missing)}')
        metadata={'tree':tree_name,'tree_entries':int(tree.num_entries),'root_keys':root.keys(),
                  'branch_count':len(available),'required_branch_types':{b:tree[b].typename for b in BRANCHES},
                  'phi_scalar_columns':[n for n in tree.keys() if n.startswith('sel_Phi_')],
                  'explicit_prompt_or_statusflag_branches':[n for n in tree.keys() if 'prompt' in n.lower() or 'statusflag' in n.lower()]}
        for chunk in tree.iterate(list(BRANCHES),step_size=5000,library='ak'):
            for row in ak.to_list(chunk):
                counts['all_selected_rows']+=1
                candidate=int(row['bestCandIdx'])
                pdg=row['MC_GenPart_pdgId'];mpdg=row['MC_GenPart_motherPdgId'];midx=row['MC_GenPart_motherGenIdx']
                if candidate<0 or any(candidate>=len(row[b]) for b in BRANCHES[1:5]):
                    counts['invalid_candidate_index']+=1;continue
                children=[int(row[f'Phi_K_{j}_genMatchIdx'][candidate]) for j in (1,2)]
                sources=[int(row[f'Phi_K_{j}_genMatchSource'][candidate]) for j in (1,2)]
                if sources!=[1,1]:counts['source_not_both_one']+=1;continue
                if any(child<0 or child>=len(pdg) or child>=len(midx) or child>=len(mpdg) for child in children):
                    counts['invalid_matched_child_index']+=1;continue
                if any(abs(pdg[child])!=321 for child in children):counts['matched_child_not_kaon_pdg']+=1
                if children[0]==children[1]:counts['same_matched_child_index']+=1
                parents=[int(midx[child]) for child in children]
                if parents[0]<0 or parents[0]!=parents[1] or any(abs(mpdg[child])!=333 for child in children):
                    counts['not_common_recorded_phi_mother']+=1;continue
                parent=parents[0]
                if parent>=len(pdg) or parent>=len(mpdg) or parent>=len(midx):
                    counts['invalid_parent_index']+=1;continue
                if abs(pdg[parent])!=333:counts['resolved_parent_pdg_not_phi']+=1;continue
                counts['selected_phi_common_parent_resolved']+=1
                mother[str(int(mpdg[parent]))]+=1
                if int(midx[parent])<0:counts['phi_stored_mother_not_retained']+=1
                seen=set();current=parent;codes=[];depth=0
                while 0<=current<len(pdg) and current<len(midx) and current<len(mpdg):
                    if current in seen:counts['retained_chain_cycle']+=1;break
                    seen.add(current);codes.extend([int(pdg[current]),int(mpdg[current])]);depth+=1
                    next_index=int(midx[current])
                    if next_index<0:terminal[str(mpdg[current])]+=1;break
                    if next_index>=len(pdg):counts['chain_index_out_of_range']+=1;break
                    if int(mpdg[current])!=int(pdg[next_index]):counts['retained_mother_pdg_index_disagreement']+=1
                    current=next_index
                chain_length[str(depth)]+=1
                beauty=any(open_heavy_hadron_code(code,5) for code in codes)
                charm=any(open_heavy_hadron_code(code,4) for code in codes)
                label=('affirmative_stored_openbeauty_code' if beauty else
                       'affirmative_stored_opencharm_code_beauty_unresolved' if charm else
                       'no_affirmative_stored_openheavy_code_not_prompt')
                counts[label]+=1
    return {'path':str(path.resolve()),'metadata':metadata,'counts':dict(counts),
            'selected_phi_stored_first_mother_pdg_counts':dict(mother.most_common()),
            'retained_chain_lengths_including_phi':dict(chain_length),
            'chain_terminal_stored_mother_pdg_counts':dict(terminal.most_common())}


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sample',action='append',default=[],metavar='CLASS=PATH',
                        help='Override an explicit selected file; defaults to known legacy paths including missing TPS')
    parser.add_argument('--tree',default='selected')
    parser.add_argument('--output',type=Path,required=True)
    args=parse_options(parser, argv)
    if args.output.exists():raise FileExistsError('Refusing to overwrite an audit artifact')
    paths=dict(DEFAULT_PATHS)
    for item in args.sample:
        name,sep,value=item.partition('=')
        if not sep or name not in CLASSES or not value:raise ValueError('--sample requires a known CLASS=PATH')
        paths[name]=Path(value)
    rows=[]
    for name in CLASSES:
        path=paths[name]
        if not path.is_file():
            rows.append({'class':name,'path':str(path),'status':'selected_file_missing'});continue
        rows.append({'class':name,'status':'inspected',**audit_file(path,args.tree)})
    result={'schema_version':1,'samples':rows,'classification_performed':False,
            'population':'all existing selected rows; no cuts, reranking, weights, error or fit-domain requirement',
            'semantics':{'chain':'only selected Phi via both kaon source1 common mother; never unrelated event GEN particles',
                         'positive_evidence':'absolute PDG code pattern; affirmative evidence, not PDG charge/sign',
                         'mother':'first mother in input pruned record; not guaranteed direct physical parent',
                         'missing_ancestry':'unobserved upstream origin stays unresolved; no code does not imply prompt',
                         'hard_process':'selected Phi hard-process association unavailable',
                         'predicate':'100<=absPDG<1e9; last4 digits valid meson/baryon quark pattern; exclude equal-flavour quarkonia and diquarks'},
            'command':sys.argv}
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'output':str(args.output),'samples':[{'class':r['class'],'status':r['status'],'rows':r.get('counts',{}).get('all_selected_rows')} for r in rows]}))
    return 0


if __name__=='__main__':raise SystemExit(main())
