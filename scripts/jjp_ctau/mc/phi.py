#!/usr/bin/env python3
"""Unweighted stored Phi ctau cross-check, preserving every selected input row.

Run with LCG109a sourced. Repeat --sample CLASS=PATH to replace/add a selected
file; a JSON --manifest may instead map class names to paths or null. Missing
classes remain explicit. No candidate reranking, mass/lifetime cuts, weights,
area normalization or fits. Raw candidate-vector inputs are rejected.
"""
from __future__ import annotations
import argparse
from scripts.jjp_ctau.config import parse_options
import datetime
import json
from pathlib import Path
import subprocess
import sys
import numpy as np

REPO = Path(__file__).resolve().parents[3]
from scripts.jjp_ctau.studies.raw import valid, describe, SENTINELS, VIEWS

CLASSES = ('TPS', 'DPS_1', 'DPS_2_CS', 'DPS_2_G', 'SPS_CS', 'SPS_G')
BASE = Path('/home/storage29/users/chiwang/JpsiJpsiPhi/MC_samples/selected-merged-v3')
PT_EDGES = np.array([0., 5., 10., 20., np.inf])
Y_EDGES = np.array([0., .8, 1.6, 2.4, np.inf])
QUANTILES = [0., .001, .01, .025, .16, .5, .84, .975, .99, .999, 1.]
ERROR_EDGES = np.linspace(0., .10, 101)


def quantiles(values):
    return np.quantile(values, QUANTILES).tolist() if len(values) else []


def rapidity(px, py, pz, mass):
    mt = np.sqrt(px*px + py*py + mass*mass)
    with np.errstate(invalid='ignore', divide='ignore'):
        y = np.arcsinh(pz / mt)
    return np.where(valid(px) & valid(py) & valid(pz) & valid(mass) & (mt > 0), y, np.nan)


def bin_indices(values, edges):
    """Left-closed/right-open common bins, final infinity covers finite tails."""
    indices = np.searchsorted(edges, values, side='right') - 1
    good = valid(values) & (values >= edges[0]) & (values < edges[-1])
    return np.where(good, indices, -1)


def statistics(data, mask):
    values, errors = data['ctau'][mask], data['ctauErr'][mask]
    result = describe(data['ctau'], data['ctauErr'], mask)
    result['ctau_quantile_probabilities'] = QUANTILES
    accepted = values[valid(values)]
    result['ctau_quantiles_cm'] = quantiles(accepted)
    result['ctau_width68_cm'] = float(np.diff(np.quantile(accepted,[.16,.84]))[0]) if len(accepted) else None
    result['ctau_width95_cm'] = float(np.diff(np.quantile(accepted,[.025,.975]))[0]) if len(accepted) else None
    err = errors[valid(errors) & (errors > 0)]
    result['ctauErr']['quantile_probabilities'] = QUANTILES
    result['ctauErr']['quantiles_cm'] = quantiles(err)
    result['ctauErr']['plot_range_cm'] = [0., .10]
    result['ctauErr']['plot_overflow'] = int((err > .10).sum())
    result['ctauErr']['finite_nonpositive_nonsentinel'] = int((valid(errors) & (errors <= 0)).sum())
    result['ctauErr']['negative_nonsentinel'] = int((valid(errors) & (errors < 0)).sum())
    result['ctauErr']['zero'] = int((errors == 0).sum())
    return result


def load_sample(path, tree_name='selected', max_entries=None):
    import uproot
    path = Path(path).resolve()
    with uproot.open(path) as root:
        tree = root[tree_name]
        prefix = 'sel_' if 'sel_Phi_ctau' in tree.keys() else ''
        names = {key: prefix+'Phi_'+key for key in ('ctau', 'mass', 'pt')}
        for key in ('ctauErr', 'px', 'py', 'pz', 'eta'):
            name = prefix+'Phi_'+key
            if name in tree.keys():
                names[key] = name
        missing = set(names.values()) - set(tree.keys())
        if missing:
            raise ValueError(f'Missing selected Phi columns: {sorted(missing)}')
        data = {key: tree[name].array(entry_stop=max_entries, library='np') for key, name in names.items()}
        if any(value.ndim != 1 or value.dtype.kind not in 'fiu' for value in data.values()):
            raise ValueError('Expected scalar selected rows, not raw candidate vectors')
        error_present = 'ctauErr' in data
        if not error_present:
            data['ctauErr'] = np.full(len(data['ctau']), np.nan)
        entries = tree.num_entries
    if all(key in data for key in ('px', 'py', 'pz')):
        data['coordinate'] = rapidity(data['px'], data['py'], data['pz'], data['mass'])
        axis = 'signed_y_from_px_py_pz_mass'
    elif 'eta' in data:
        data['coordinate'] = np.where(valid(data['eta']), data['eta'], np.nan)
        axis = 'signed_eta_fallback'
    else:
        raise ValueError('Need Phi px/py/pz/mass or eta for common kinematic bins')
    stat = path.stat()
    return data, {'path': str(path), 'bytes': stat.st_size, 'mtime_ns': stat.st_mtime_ns,
                  'tree': tree_name, 'tree_entries': entries, 'rows_read': len(data['ctau']),
                  'branches': names, 'coordinate': axis, 'ctauErr_present': error_present,
                  'ctauErr_missing_handling': None if error_present else 'All errors unavailable, represented as nonfinite for accounting; stored ctau retained'}


def summarize(data):
    all_rows = np.ones(len(data['ctau']), dtype=bool)
    pt = bin_indices(data['pt'], PT_EDGES)
    ay = bin_indices(np.abs(data['coordinate']), Y_EDGES)
    masks = {(i,j): (pt == i) & (ay == j) for i in range(4) for j in range(4)}
    mass = data['mass']
    summary = {'inclusive': statistics(data, all_rows),
               'phi_default_mass_domain_rows_count_only': int((valid(mass) & (mass >= .99) & (mass <= 1.07)).sum()),
               'kinematics': {'pt_quantiles_GeV': quantiles(data['pt'][valid(data['pt'])]),
                              'signed_coordinate_quantiles': quantiles(data['coordinate'][valid(data['coordinate'])]),
                              'invalid_pt_rows': int((~valid(data['pt'])).sum()),
                              'negative_pt_rows': int((valid(data['pt']) & (data['pt'] < 0)).sum()),
                              'invalid_coordinate_rows': int((~valid(data['coordinate'])).sum()),
                              'binned_rows': int(((pt >= 0) & (ay >= 0)).sum()),
                              'excluded_from_bins_only': int(((pt < 0) | (ay < 0)).sum())},
               'bins': {f'pt{i}_absy{j}': statistics(data, mask) for (i,j),mask in masks.items()}}
    if all(key in data for key in ('px','py')):
        calculated = np.hypot(data['px'],data['py'])
        good = valid(data['pt']) & valid(data['px']) & valid(data['py'])
        delta = data['pt'][good]-calculated[good]
        summary['kinematics']['stored_pt_vs_hypot'] = {'valid_pairs': int(good.sum()), 'max_absolute_difference_GeV': float(np.max(np.abs(delta))) if len(delta) else None, 'median_absolute_difference_GeV': float(np.median(np.abs(delta))) if len(delta) else None, 'rows_difference_gt_1e_minus_4_GeV': int((np.abs(delta)>1e-4).sum()), 'definition': 'Diagnostic only; bins always use original stored Phi pt.'}
    return summary, masks


def make_plots(samples, masks, output, coordinate_label):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import mplhep as hep
    hep.style.use(hep.style.CMS)
    plt.rcParams.update({'font.size': 12, 'axes.labelsize': 13, 'legend.fontsize': 10})
    plots = []
    colors = dict(zip(CLASSES, plt.get_cmap('tab10').colors))
    def finish(fig, axes, name, wide=False):
        for ax in np.atleast_1d(axes).flat:
            hep.cms.label('Work In Progress', data=False, ax=ax, loc=0, rlabel='', fontsize=10 if wide else 14)
        fig.subplots_adjust(left=.06 if wide else .13, right=.98 if wide else .95, bottom=.17 if wide else .14, top=.73 if wide else .82, wspace=.36)
        for extension in ('png', 'pdf'):
            path = output / f'{name}.{extension}'; fig.savefig(path, dpi=140); plots.append(str(path))
        plt.close(fig)
    def draw(ax, datasets, bins, error=False):
        for sample, mask in datasets:
            values = samples[sample]['ctauErr' if error else 'ctau']
            good = valid(values) & mask
            if error: good &= values > 0
            n = int(good.sum()) if error else int(mask.sum())
            ax.hist(values[good], bins=bins, histtype='step', linewidth=1.4, color=colors[sample], label=f'{sample} N={n}')
        ax.set(yscale='log', ylim=(.5,None), xlim=(bins[0],bins[-1]), xlabel=r'Stored $\phi$ $c\tau$ uncertainty [cm]' if error else r'Stored $\phi$ $c\tau$ [cm]', ylabel=f'Candidates / {bins[1]-bins[0]:g} cm')
        ax.legend(loc='upper right', fontsize=8 if len(datasets)>1 else 10)
    for view,(low,high,width) in VIEWS.items():
        bins = np.linspace(low,high,round((high-low)/width)+1)
        for sample,data in samples.items():
            fig,ax=plt.subplots(figsize=(8,6));draw(ax,[(sample,np.ones(len(data['ctau']),bool))],bins)
            finish(fig,ax,f'{sample}_{view}')
        fig,ax=plt.subplots(figsize=(9,7));draw(ax,[(s,np.ones(len(d['ctau']),bool)) for s,d in samples.items()],bins)
        finish(fig,ax,f'overlay_{view}')
    fig,ax=plt.subplots(figsize=(9,7));draw(ax,[(s,np.ones(len(d['ctau']),bool)) for s,d in samples.items()],ERROR_EDGES,error=True)
    finish(fig,ax,'overlay_ctauErr')
    for i in range(4):
        for view,(low,high,width) in dict(VIEWS, ctauErr=(0.,.10,.001)).items():
            bins=np.linspace(low,high,round((high-low)/width)+1)
            fig,axes=plt.subplots(1,4,figsize=(22,5.5))
            for j,ax in enumerate(axes):
                draw(ax,[(s,masks[s][i,j]) for s in samples],bins,error=view=='ctauErr')
                ax.text(.5,1.23,f'{PT_EDGES[i]:g} ≤ pT < {PT_EDGES[i+1]:g} GeV; {Y_EDGES[j]:g} ≤ {coordinate_label} < {Y_EDGES[j+1]:g}',ha='center',transform=ax.transAxes,fontsize=11)
            finish(fig,axes,f'common_pt{i}_{view}',wide=True)
    return plots


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sample',action='append',default=[],metavar='CLASS=PATH')
    parser.add_argument('--manifest',type=Path,help='JSON map CLASS to selected ROOT path or null; replaces defaults')
    parser.add_argument('--tree',default='selected')
    parser.add_argument('--max-entries',type=int)
    parser.add_argument('--output-dir',type=Path,required=True)
    args=parse_options(parser, argv)
    if args.max_entries is not None and args.max_entries <= 0: parser.error('--max-entries must be positive')
    paths={c: BASE/f'jjp_mc_{c.lower()}_selected.root' for c in CLASSES}
    if args.manifest: paths={c: None for c in CLASSES};paths.update(json.loads(args.manifest.read_text()))
    for item in args.sample:
        key,value=item.split('=',1)
        if key not in CLASSES: parser.error(f'Unknown class {key}')
        paths[key]=value
    if set(paths)-set(CLASSES): parser.error('Unknown manifest classes')
    args.output_dir.mkdir(parents=True,exist_ok=False)
    summary={'created_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(), 'argv':sys.argv,
             'git_head':subprocess.check_output(['git','rev-parse','HEAD'],text=True).strip(),
             'population':'All selected rows, no reranking or mass/lifetime/error cuts. Only relevant invalid coordinates omitted from their histograms.',
             'weights':None,'normalization':None,'sentinels':SENTINELS,
             'truth':'Production class is not prompt/nonprompt truth; current producer source semantics do not establish legacy compiled version.',
             'common_bins':{'pt_GeV':[0,5,10,20,'infinity'],'abs_coordinate':[0,.8,1.6,2.4,'infinity'],
                            'edges':'Left closed/right open. Invalid/negative pt excluded only from common-bin plots, retained inclusive. Last bins retain finite tails.',
                            'choice':'Fixed broad physics bins shared by all classes, includes selected Phi threshold region near4GeV and all finite high-pT/rapidity tails; no adaptive per-class edges.'},
             'classes':{},'limitations':['Low-stat DPS_2_G and SPS_G are descriptive only; no ratio or equality claim.', 'Stored ctauErr is an uncertainty estimator, not validated pure-prompt resolution.']}
    samples={};masks={};axes=set()
    for name in CLASSES:
        path=paths.get(name)
        if path is None or not Path(path).exists():
            summary['classes'][name]={'status':'missing','path':str(path) if path else None,'rows':0,'reason':'No selected input found; raw/weighted alternatives not substituted', 'raw_availability': 'Raw TPS files located under MC_samples/rootNtuple/TPS/output/JJP_TPS; different population, not used' if name=='TPS' else None};continue
        print(f'[read] {name}: {path}', flush=True)
        data,provenance=load_sample(path,args.tree,args.max_entries)
        print(f'[loaded] {name}: {provenance["rows_read"]} rows', flush=True)
        stats,masks[name]=summarize(data);samples[name]=data;axes.add(provenance['coordinate'])
        summary['classes'][name]={'status':'available','provenance':provenance,**stats}
    if len(axes)>1: raise ValueError('Mixed rapidity and eta sources cannot share comparison bins; provide consistently defined inputs')
    summary['coordinate']=next(iter(axes),None)
    print('[plot] rendering selected rows', flush=True)
    summary['plots']=make_plots(samples,masks,args.output_dir,'|y|' if 'signed_y_from_px_py_pz_mass' in axes else '|eta|') if samples else []
    (args.output_dir/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'available':list(samples),'missing':[c for c in CLASSES if c not in samples],'plot_files':len(summary['plots']),'summary':str(args.output_dir/'summary.json')}))
    return 0

if __name__=='__main__':raise SystemExit(main())
