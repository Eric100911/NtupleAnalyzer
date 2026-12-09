#!/usr/bin/env python3
"""Raw selected-MC J/psi lifetime comparisons, with independent ordered slots.

Input is an explicit fresh CLASS->selected ROOT manifest. No weights, fits,
lifetime/error/mass cuts or area normalization. ctau/ctauErr is a diagnostic
standardized observable, not a truth residual or proof of prompt origin.
"""
from __future__ import annotations
import argparse
from scripts.jjp_ctau.config import parse_options
from collections import Counter
import datetime
import itertools
import json
from pathlib import Path
import subprocess
import sys
import numpy as np

REPO = Path(__file__).resolve().parents[3]
from scripts.jjp_ctau.studies.raw import load_selected, valid, VIEWS, SENTINELS
from scripts.jjp_ctau.mc.phi import statistics, rapidity, bin_indices, quantiles, QUANTILES, CLASSES

OBJECTS = ('Jpsi_1', 'Jpsi_2')
LABELS = {'Jpsi_1': r'Leading $J/\psi$', 'Jpsi_2': r'Subleading $J/\psi$'}
PT_EDGES = np.array([0., 10., 20., 40., np.inf])
Y_EDGES = np.array([0., .8, 1.6, 2.4, np.inf])
PULL_EDGES = np.linspace(-10., 10., 101)
ERROR_EDGES = np.linspace(0., .05, 101)



def matched_jpsi_origin(row, stored_slot):
    """Affirmative retained open-heavy ancestry only; absence never means prompt."""
    from scripts.jjp_ctau.mc.truth import open_heavy_hadron_code
    mu = [int(row[f'sel_Jpsi_{stored_slot}_mu_{i}_Idx']) for i in (1,2)]
    if mu[0] == mu[1]: return {'status': 'same_reco_muon_index'}
    if any(i < 0 or i >= len(row['muGenMatchIdx']) or i >= len(row['muGenMatchSource']) for i in mu):
        return {'status': 'invalid_reco_muon_index'}
    if any(row['muGenMatchSource'][i] != 1 for i in mu): return {'status': 'source_not_both_one'}
    child = [int(row['muGenMatchIdx'][i]) for i in mu]
    pdg,mother,mpdg,status = (row[k] for k in ('MC_GenPart_pdgId','MC_GenPart_motherGenIdx','MC_GenPart_motherPdgId','MC_GenPart_status'))
    n = min(len(pdg),len(mother),len(mpdg),len(status))
    if child[0] == child[1]: return {'status': 'same_matched_child_index'}
    if any(i < 0 or i >= n for i in child): return {'status': 'invalid_matched_child_index'}
    if int(pdg[child[0]]) * int(pdg[child[1]]) != -169: return {'status': 'matched_children_not_opposite_sign_muons'}
    parents = [int(mother[i]) for i in child]
    if parents[0] < 0 or parents[0] != parents[1] or any(abs(mpdg[i]) != 443 for i in child):
        return {'status': 'not_shared_recorded_jpsi_parent'}
    parent = parents[0]
    if parent >= n or abs(pdg[parent]) != 443: return {'status': 'invalid_resolved_jpsi_parent'}
    idx,seen,codes,copies = parent,set(),[],0
    terminal = None
    while 0 <= idx < n and idx not in seen:
        seen.add(idx);codes.extend([int(pdg[idx]),int(mpdg[idx])])
        copies += int(abs(pdg[idx]) == 443)
        terminal = int(mpdg[idx]);idx = int(mother[idx])
    beauty = any(open_heavy_hadron_code(code,5) for code in codes)
    charm = any(open_heavy_hadron_code(code,4) for code in codes)
    return {'status': 'matched_jpsi_parent_resolved', 'retained_chain_label': 'affirmative_openbeauty' if beauty else 'affirmative_opencharm_beauty_unresolved' if charm else 'no_affirmative_openheavy_not_prompt',
            'parent_status': int(status[parent]), 'first_stored_mother_pdg': int(mpdg[parent]),
            'retained_chain_length': len(seen), 'jpsi_copies_in_chain': copies,
            'terminal_stored_mother_pdg': terminal, 'chain_cycle': idx in seen,
            'chain_terminal_index': idx, 'prompt_classification': None, 'matched_gen_muon_indices': child, 'matched_gen_parent_index': parent,
            'parent_mother_index': int(mother[parent]), 'parent_mother_pdg': int(mpdg[parent])}


def audit_origin(path, tree_name='selected', max_entries=None):
    import uproot
    import awkward as ak
    branches=[f'sel_Jpsi_{slot}_mu_{mu}_Idx' for slot in (1,2) for mu in (1,2)]
    branches += ['sel_Jpsi_1_pt','sel_Jpsi_2_pt','muGenMatchIdx','muGenMatchSource',
                 'MC_GenPart_pdgId','MC_GenPart_status','MC_GenPart_motherPdgId','MC_GenPart_motherGenIdx']
    counters={obj:{key:Counter() for key in ('status','retained_chain_label','parent_status','first_stored_mother_pdg','retained_chain_length','jpsi_copies_in_chain','terminal_stored_mother_pdg','chain_cycle')} for obj in OBJECTS}
    with uproot.open(path,handler=uproot.source.file.MultithreadedFileSource,num_workers=1) as root:
        tree=root[tree_name];missing=set(branches)-set(tree.keys())
        if missing:return {'status':'unavailable','missing_branches':sorted(missing),'prompt_classification':None}
        explicit=[key for key in tree.keys() if 'prompt' in key.lower() or 'statusflag' in key.lower()]
        extra=[key for key in ['source_entry','source_file_index','bestCandIdx','run','event','lumi','runNum','evtNum','lumiNum'] + [f'sel_Jpsi_{slot}_{field}' for slot in (1,2) for field in ('ctau','ctauErr')] if key in tree.keys()]
        branches += [key for key in extra if key not in branches]
        examples=[]
        count=0
        for chunk in tree.iterate(branches,entry_stop=max_entries,step_size=5000,library='ak'):
            for row in ak.to_list(chunk):
                count+=1;swap=row['sel_Jpsi_2_pt'] > row['sel_Jpsi_1_pt']
                for obj,slot in zip(OBJECTS,(2,1) if swap else (1,2)):
                    result=matched_jpsi_origin(row,slot)
                    if result.get('retained_chain_label') in ('affirmative_openbeauty','affirmative_opencharm_beauty_unresolved'):
                        examples.append({'selected_entry':count-1,'ordered_object':obj,'stored_slot':slot,'jpsi_pt_swapped':bool(swap),
                            'source_identifiers':{key:row[key] for key in ('source_entry','source_file_index','bestCandIdx','run','event','lumi','runNum','evtNum','lumiNum') if key in row},
                            'stored_ctau_cm':row.get(f'sel_Jpsi_{slot}_ctau'),'stored_ctauErr_cm':row.get(f'sel_Jpsi_{slot}_ctauErr'),**result})
                    for key in counters[obj]:
                        if key in result:counters[obj][key][str(result[key])]+=1
    return {'status':'available','rows':count,'objects':{obj:{key:dict(value) for key,value in fields.items()} for obj,fields in counters.items()},
            'explicit_prompt_or_statusflag_branches':explicit,'affirmative_openheavy_examples':examples,
            'ordering':'Truth muon indices use the same per-event pT swap as every reconstructed observable.',
            'interpretation':'Common matched GEN443 from two distinct opposite-sign GEN muons; repeated443 copies traversed. Retained open-heavy ancestry is affirmative evidence only. Missing/incomplete pruned ancestors and no seen heavy ancestor do not establish prompt origin.',
            'shape_used_for_origin':False,'prompt_classification':None}


def object_data(arrays, obj):
    data = {field: arrays[f'{obj}_{field}'] for field in ('mass', 'pt', 'px', 'py', 'pz', 'ctau', 'ctauErr')}
    data['y'] = rapidity(data['px'], data['py'], data['pz'], data['mass'])
    good = valid(data['ctau']) & valid(data['ctauErr']) & (data['ctauErr'] > 0)
    pull = np.full(len(data['ctau']), np.nan)
    np.divide(data['ctau'], data['ctauErr'], out=pull, where=good)
    data['pull'] = np.where(np.isfinite(pull), pull, np.nan)
    return data


def metrics(data, mask):
    result = statistics(data, mask)
    good = valid(data['ctau'][mask])
    n = int(good.sum())
    fraction = result['negative_ctau_fraction']
    result['negative_fraction_binomial_standard_error'] = float(np.sqrt(fraction * (1-fraction) / n)) if n else None
    result['sparse_quantile_warning'] = n < 100
    pull = data['pull'][mask]
    pull = pull[np.isfinite(pull)]
    result['ctau_over_ctauErr'] = {'valid_rows': len(pull), 'invalid_or_nonpositive_error_rows': int(mask.sum()) - len(pull),
        'quantile_probabilities': QUANTILES, 'quantiles': quantiles(pull),
        'width68': float(np.diff(np.quantile(pull, [.16, .84]))[0]) if len(pull) else None,
        'plot_range': [-10., 10.], 'underflow': int((pull < -10).sum()), 'overflow': int((pull > 10).sum()),
        'interpretation': 'Stored ctau/error, not (reco-truth)/error; origin and uncertainty calibration remain separate.'}
    return result


def summarize_object(data):
    pt, ay = bin_indices(data['pt'], PT_EDGES), bin_indices(np.abs(data['y']), Y_EDGES)
    masks = {(i,j): (pt == i) & (ay == j) for i in range(4) for j in range(4)}
    all_rows = np.ones(len(pt), bool)
    return {'inclusive': metrics(data, all_rows),
            'kinematics': {'pt_quantile_probabilities': QUANTILES, 'pt_quantiles_GeV': quantiles(data['pt'][valid(data['pt'])]),
                'abs_y_quantiles': quantiles(np.abs(data['y'][valid(data['y'])])),
                'invalid_pt_rows': int((~valid(data['pt'])).sum()),
                'invalid_y_rows': int((~valid(data['y'])).sum()),
                'negative_pt_rows': int((valid(data['pt']) & (data['pt'] < 0)).sum()),
                'binned_rows': int(((pt >= 0) & (ay >= 0)).sum()),
                'excluded_from_bins_only': int(((pt < 0) | (ay < 0)).sum())},
            'bins': {f'pt{i}_absy{j}': metrics(data, mask) for (i,j), mask in masks.items()}}, masks


def shape_comparison(a, b, minimum=100):
    """Independent-class descriptive effects; KS non-rejection is not equivalence."""
    from scipy.stats import ks_2samp, wasserstein_distance
    a, b = a[valid(a)], b[valid(b)]
    if min(len(a), len(b)) < minimum:
        return {'n_a': len(a), 'n_b': len(b), 'status': 'insufficient_for_shape_comparison', 'minimum_rows': minimum}
    qa, qb = np.quantile(a, [.16,.5,.84]), np.quantile(b, [.16,.5,.84])
    fa, fb = np.mean(a < 0), np.mean(b < 0)
    ks = ks_2samp(a, b, method='asymp')
    return {'n_a': len(a), 'n_b': len(b), 'status': 'descriptive', 'median_b_minus_a_cm': float(qb[1]-qa[1]),
            'width68_a_cm': float(qa[2]-qa[0]), 'width68_b_cm': float(qb[2]-qb[0]),
            'width68_b_over_a': float((qb[2]-qb[0])/(qa[2]-qa[0])) if qa[2] > qa[0] else None,
            'negative_fraction_b_minus_a': float(fb-fa),
            'negative_fraction_difference_standard_error': float(np.sqrt(fa*(1-fa)/len(a)+fb*(1-fb)/len(b))),
            'ks_distance': float(ks.statistic), 'ks_pvalue_unadjusted': float(ks.pvalue),
            'wasserstein_distance_cm': float(wasserstein_distance(a,b)),
            'interpretation': 'Unadjusted exploratory KS p-value; large samples detect small changes, non-rejection does not establish equivalence; finite bins retain spectrum/selection/origin confounding.'}


def compare_classes(samples, masks):
    comparisons = {}
    for obj in OBJECTS:
        comparisons[obj] = {}
        for a,b in itertools.combinations(samples, 2):
            rows = {'inclusive': shape_comparison(samples[a][obj]['ctau'], samples[b][obj]['ctau'])}
            for i in range(4):
                for j in range(4):
                    rows[f'pt{i}_absy{j}'] = shape_comparison(samples[a][obj]['ctau'][masks[a][obj][i,j]],
                                                           samples[b][obj]['ctau'][masks[b][obj][i,j]])
            comparisons[obj][f'{a}__{b}'] = rows
    return comparisons


def make_plots(samples, masks, output):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import mplhep as hep
    hep.style.use(hep.style.CMS)
    plt.rcParams.update({'font.size': 13, 'axes.labelsize': 15, 'xtick.labelsize': 12, 'ytick.labelsize': 12})
    colors = dict(zip(CLASSES, plt.get_cmap('tab10').colors))
    paths=[]
    def draw(ax, obj, key, edges, bin_key=None):
        displayed_count=0
        for name, objects in samples.items():
            data = objects[obj]
            mask = np.ones(len(data['ctau']), bool) if bin_key is None else masks[name][obj][bin_key]
            vals = data[key]
            good = np.isfinite(vals) if key == 'pull' else valid(vals)
            if key == 'ctauErr': good &= vals > 0
            shown = vals[mask & good]
            displayed_count += int(((shown >= edges[0]) & (shown <= edges[-1])).sum())
            ax.hist(shown, bins=edges, histtype='step', color=colors[name], lw=1.2,
                    label=f'{name} N={int(mask.sum())}; valid={len(shown)}')
        if displayed_count == 0:
            ax.set_ylim(.5,2.)
        else:
            ax.set_ylim(bottom=.5)
        ax.set(yscale='log', xlim=(edges[0],edges[-1]),
               ylabel=f'Candidates / {edges[1]-edges[0]:g}' + (' cm' if key != 'pull' else ''),
               xlabel={'ctau':r'Stored $c\tau$ [cm]', 'ctauErr':r'Stored $c\tau$ uncertainty [cm]',
                       'pull':r'Stored $c\tau/\sigma(c\tau)$'}[key])
        ax.legend(loc='upper right', fontsize=8)
        hep.cms.label('Work In Progress', data=False, ax=ax, loc=0, rlabel='', fontsize=11)
    def save(fig,name):
        for extension in ('png','pdf'):
            p=output/f'{name}.{extension}';fig.savefig(p,dpi=130);paths.append(str(p))
        plt.close(fig)
    for view, (low, high, width) in VIEWS.items():
        edges=np.linspace(low,high,round((high-low)/width)+1)
        fig,axes=plt.subplots(1,2,figsize=(15,6))
        fig.subplots_adjust(left=.09,right=.98,bottom=.15,top=.78,wspace=.32)
        for obj,ax in zip(OBJECTS,axes):
            draw(ax,obj,'ctau',edges);ax.text(.5,1.17,LABELS[obj],transform=ax.transAxes,ha='center')
        save(fig,f'jpsi_inclusive_{view}')
        for obj in OBJECTS:
            for i in range(4):
                fig,axes=plt.subplots(1,4,figsize=(23,5.7))
                fig.subplots_adjust(left=.05,right=.99,bottom=.16,top=.72,wspace=.36)
                for j,ax in enumerate(axes):
                    draw(ax,obj,'ctau',edges,(i,j))
                    ax.text(.5,1.26,f'{LABELS[obj]}\n{PT_EDGES[i]:g} ≤ pT < {PT_EDGES[i+1]:g} GeV; {Y_EDGES[j]:g} ≤ |y| < {Y_EDGES[j+1]:g}',transform=ax.transAxes,ha='center',fontsize=10)
                save(fig,f'{obj}_pt{i}_{view}')
    for key,edges in [('ctauErr',ERROR_EDGES),('pull',PULL_EDGES)]:
        fig,axes=plt.subplots(1,2,figsize=(15,6))
        fig.subplots_adjust(left=.09,right=.98,bottom=.15,top=.78,wspace=.32)
        for obj,ax in zip(OBJECTS,axes):
            draw(ax,obj,key,edges);ax.text(.5,1.17,LABELS[obj],transform=ax.transAxes,ha='center')
        save(fig,f'jpsi_inclusive_{key}')
    return paths


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest',type=Path,required=True,help='Fresh rebuild CLASS->selected ROOT path JSON')
    parser.add_argument('--output-dir',type=Path,required=True)
    parser.add_argument('--tree',default='selected')
    parser.add_argument('--max-entries',type=int)
    parser.add_argument('--skip-plots',action='store_true')
    args=parse_options(parser, argv)
    if args.max_entries is not None and args.max_entries <= 0: parser.error('--max-entries must be positive')
    paths=json.loads(args.manifest.read_text())
    if set(paths)-set(CLASSES):parser.error('Unknown manifest class')
    if args.output_dir.exists():raise FileExistsError('Use a fresh output directory')
    report={'created_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(), 'argv':sys.argv,
        'git_head':subprocess.check_output(['git','rev-parse','HEAD'],text=True).strip(),
        'manifest':str(args.manifest.resolve()),'manifest_mapping':paths,'weights':None,'normalization':None,
        'population':'Every fresh selected row. No mass/lifetime/error cuts; stable common descending Jpsi pT permutation across mass,momentum,ctau,ctauErr; no reranking.',
        'ctau_convention':'Stored signed transverse beamspot ctau and error [cm], unchanged',
        'common_bins':{'pt_GeV':[0,10,20,40,'infinity'],'abs_y':[0,.8,1.6,2.4,'infinity'],
            'convention':'Left closed/right open; invalid coordinates retained inclusive but excluded from bin views only.'},
        'physics_result_accepted':False,'prompt_origin_assumed':False,'shared_slot_shapes_imposed':False,
        'limitations':['MC production class and reconstructed shape do not establish prompt origin.',
            'ctau/error is not a residual relative to truth; its width is not automatically calibrated.',
            'Raw width mixes resolution, origin, spectrum and selection; matched finite bins retain residual confounding.',
            'KS tests are unadjusted descriptive diagnostics, not equivalence tests; leading/subleading yields share events and are not compared as independent samples.'],
        'classes':{}}
    samples={};masks={}
    for name in CLASSES:
        path=paths.get(name)
        if path is None or not Path(path).exists():
            report['classes'][name]={'status':'missing','path':path,'reason':'No fresh selected input; no legacy substitution'};continue
        arrays,source=load_selected(path,tree_name=args.tree,max_entries=args.max_entries,jpsi_order='pt')
        source.update(path=str(Path(path).resolve()),tree=args.tree)
        samples[name]={obj:object_data(arrays,obj) for obj in OBJECTS};masks[name]={}
        results={}
        for obj,data in samples[name].items():results[obj],masks[name][obj]=summarize_object(data)
        report['classes'][name]={'status':'available','source':source,'objects':results,
            'matched_origin_audit':audit_origin(path,args.tree,args.max_entries)}
    report['class_shape_comparisons']=compare_classes(samples,masks)
    args.output_dir.mkdir(parents=True)
    report['plots']=[]
    (args.output_dir/'summary.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    if not args.skip_plots:report['plots']=make_plots(samples,masks,args.output_dir)
    (args.output_dir/'summary.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'available':list(samples),'missing':[name for name in CLASSES if name not in samples],
        'rows':{name:report['classes'][name]['source']['rows_read'] for name in samples},'plot_files':len(report['plots']),
        'summary':str(args.output_dir/'summary.json')}))
    return 0

if __name__=='__main__':raise SystemExit(main())
