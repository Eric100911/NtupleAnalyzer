#!/usr/bin/env python3
"""Unweighted selected-data KK mass-sideband cτ controls; no fits or MC ancestry.

Run after sourcing LCG109a. Raw plots use N/actual bin width. Separate, explicitly
normalized plots divide by the full valid-cτ population of each mass region.
"""
from __future__ import annotations
import argparse
from scripts.jjp_ctau.config import parse_options
import json
from pathlib import Path
import sys
import numpy as np

REPO=Path(__file__).resolve().parents[3]
from scripts.jjp_ctau.studies.raw import valid
REGIONS={'low_sideband':(.99,1.005),'signal_window':(1.01,1.03),'high_sideband':(1.035,1.07)}
LABELS={'low_sideband':r'Low sideband: 0.990–1.005 GeV',
        'signal_window':r'Mass window: 1.010–1.030 GeV',
        'high_sideband':r'High sideband: 1.035–1.070 GeV'}
DOMAINS={'Jpsi_1_mass':(2.9,3.3),'Jpsi_2_mass':(2.9,3.3),'Phi_mass':(.99,1.07)}
VIEWS={'main':(-.05,.10,.0025),'extended':(-.05,.50,.005)}


def between(values,low,high):
    values=np.asarray(values)
    return np.isfinite(values)&(values>=low)&(values<=high)


def masks(data):
    domain=np.ones(len(data['Phi_mass']),bool)
    for key,(low,high) in DOMAINS.items():domain &= between(data[key],low,high)
    return domain,{name:domain&between(data['Phi_mass'],*interval) for name,interval in REGIONS.items()}


def statistics(values,errors):
    values=np.asarray(values,float);errors=np.asarray(errors,float)
    good=valid(values);x=values[good];good_error=valid(errors)&(errors>0)
    q=np.quantile(x,[0,.025,.16,.5,.84,.975,1]).tolist() if len(x) else []
    result={'rows':len(values),'valid_ctau':len(x),'nonfinite_ctau':int((~np.isfinite(values)).sum()),
            'sentinel_ctau':int((np.isfinite(values)&~good).sum()),'negative':int((x<0).sum()),
            'negative_fraction':float(np.mean(x<0)) if len(x) else None,
            'quantile_probabilities':[0,.025,.16,.5,.84,.975,1],'ctau_quantiles_cm':q,
            'width68_cm':q[4]-q[2] if len(x) else None,
            'valid_positive_errors':int(good_error.sum()),'nonfinite_errors':int((~np.isfinite(errors)).sum()),
            'error_median_cm':float(np.median(errors[good_error])) if good_error.any() else None,
            'core':{},'tails':{},'views':{}}
    for t in (.005,.01):
        n=int((abs(x)<t).sum());result['core'][str(t)]={'count_strict_abs_lt':n,'fraction':n/len(x) if len(x) else None}
    for t in (.05,.1):
        n=int((x < -t).sum());p=int((x > t).sum())
        result['tails'][str(t)]={'negative':n,'positive':p,'negative_fraction':n/len(x) if len(x) else None,'positive_fraction':p/len(x) if len(x) else None}
    for view,(low,high,width) in VIEWS.items():
        result['views'][view]={'underflow':int((x<low).sum()),'overflow':int((x>high).sum()),'in_range':int(between(x,low,high).sum()),'range_cm':[low,high],'bin_width_cm':width}
    return result


def density(values,edges,normalized=False):
    x=np.asarray(values,float);x=x[valid(x)]
    counts,_=np.histogram(x,edges);widths=np.diff(edges)
    divisor=len(x) if normalized else 1
    if not divisor:return counts,np.zeros(len(counts)),np.zeros(len(counts))
    y=counts/(widths*divisor)
    # Conditional on fixed region N, each normalized bin has marginal binomial
    # variance; bins covary negatively. These are pointwise errors, not a fit χ².
    error=np.sqrt(counts*(1-counts/divisor))/(widths*divisor) if normalized else np.sqrt(counts)/widths
    return counts,y,error


def sideband_ratio(low_count,high_count):
    a,b=int(low_count),int(high_count)
    if b==0:return {'low':a,'high':b,'density_ratio':None,'poisson_error':None}
    scale=(REGIONS['high_sideband'][1]-REGIONS['high_sideband'][0])/(REGIONS['low_sideband'][1]-REGIONS['low_sideband'][0])
    return {'low':a,'high':b,'density_ratio':scale*a/b,
            'poisson_error':scale*np.sqrt(a/b**2+a*a/b**3)}


def draw_plot(samples,view,normalized,output):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import mplhep as hep
    hep.style.use(hep.style.CMS)
    low,high,width=VIEWS[view];edges=np.linspace(low,high,round((high-low)/width)+1)
    fig,ax=plt.subplots(figsize=(10,8));records={};positive_bounds=[];upper_bounds=[]
    for i,name in enumerate(REGIONS):
        count,y,error=density(samples[name],edges,normalized)
        ax.errorbar((edges[:-1]+edges[1:])/2,y,yerr=error,fmt='o',ms=3,capsize=0,color=f'C{i}',
                    label=f'{LABELS[name]} (N={len(samples[name]):,})')
        positive_bounds.extend((y-error)[(y-error)>0].tolist());upper_bounds.extend((y+error).tolist())
        records[name]={'counts':count.tolist(),'density':y.tolist(),'pointwise_errors':error.tolist(),
                       'normalization_population':len(samples[name]) if normalized else None}
    ax.set_yscale('log');ax.set_xlim(low,high)
    ax.set_ylim(bottom=min(positive_bounds)*.6,top=max(upper_bounds)*1.8)
    ax.set_xlabel(r'Stored $KK\ c\tau$ [cm]')
    ax.set_ylabel(r'$N_{\rm bin}/(N_{\rm region}\,\Delta c\tau)$ [cm$^{-1}$]' if normalized else r'Candidates / cm')
    hep.cms.label('Work In Progress',data=True,ax=ax,loc=0,rlabel='',fontsize=16)
    ax.legend(loc='upper right',frameon=False,fontsize=12)
    fig.subplots_adjust(left=.14,right=.97,bottom=.17,top=.90)
    caption='Explicit shape comparison: normalized over all valid cτ in each mass region.' if normalized else 'Unweighted selected data; counts divided by actual cτ bin width.'
    fig.text(.14,.055,caption,fontsize=12)
    if normalized:fig.text(.14,.025,'Displayed range need not contain the full normalized probability.',fontsize=11)
    stem=f'{"shape" if normalized else "raw"}_sideband_ctau_{view}'
    for ext in ('png','pdf'):fig.savefig(output/f'{stem}.{ext}',dpi=170)
    plt.close(fig)
    return {'edges_cm':edges.tolist(),'bin_widths_cm':np.diff(edges).tolist(),'regions':records}


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,required=True);parser.add_argument('--tree',default='selected')
    parser.add_argument('--output-dir',type=Path,required=True);parser.add_argument('--report',type=Path)
    args=parse_options(parser, argv)
    if args.output_dir.exists():raise FileExistsError('Use a fresh output directory')
    import uproot
    from uproot.source.futures import TrivialExecutor
    with uproot.open(args.input,decompression_executor=TrivialExecutor(),interpretation_executor=TrivialExecutor()) as root:
        tree=root[args.tree];prefix='sel_' if 'sel_Phi_mass' in tree.keys() else ''
        names={key:prefix+key for key in list(DOMAINS)+['Phi_ctau','Phi_ctauErr']}
        arrays=tree.arrays(list(names.values()),library='np');data={key:arrays[name] for key,name in names.items()}
        entries=int(tree.num_entries)
    if any(a.ndim!=1 for a in data.values()):raise ValueError('Selected scalar branches required; no raw candidate selection')
    domain,regions=masks(data);samples={name:data['Phi_ctau'][mask][valid(data['Phi_ctau'][mask])] for name,mask in regions.items()}
    summaries={name:statistics(data['Phi_ctau'][mask],data['Phi_ctauErr'][mask]) for name,mask in regions.items()}
    print(json.dumps({'input_rows':entries,'all_mass_domain_rows':int(domain.sum()),'regions':summaries}),flush=True)
    from scipy.stats import ks_2samp
    low=samples['low_sideband'];high=samples['high_sideband'];ks=ks_2samp(low,high,method='asymp')
    intervals={'negative_tail':(-np.inf,-.01),'negative_core':(-.01,0.),'positive_core':(0.,.01),'positive_tail':(.01,np.inf)}
    ratio={}
    for name,(lo,hi) in intervals.items():
        a=int(((low>=lo)&(low<hi)).sum());b=int(((high>=lo)&(high<hi)).sum());ratio[name]={'range_cm':[lo if np.isfinite(lo) else None,hi if np.isfinite(hi) else None],**sideband_ratio(a,b)}
    result={'input':str(args.input.resolve()),'tree':args.tree,'branches':names,'input_rows':entries,
            'all_mass_domain_rows':int(domain.sum()),'excluded_mass_domain_rows':int((~domain).sum()),
            'mass_domains_GeV':DOMAINS,'mass_regions_GeV':REGIONS,'regions':summaries,
            'ks_low_vs_high':{'statistic':float(ks.statistic),'asymptotic_pvalue':float(ks.pvalue),
                             'interpretation':'Exploratory comparison of observed mixtures, not a pure-background equivalence test.'},
            'mass_width_scaled_low_high_ratio_by_ctau':ratio,'plots':{},
            'population':'Unweighted selected DATA; all three broad mass fit domains; no Jpsi signal windows; no ctau/error/vertex cut or fit.',
            'normalization':'Raw N/delta_ctau. Explicit shape-control plots additionally use N/(N_region*delta_ctau), where N_region includes every valid ctau including display overflow.',
            'uncertainties':'Raw Poisson sqrt(n)/width; normalized marginal binomial sqrt(n*(1-n/N))/(N*width), with negative inter-bin covariances; no χ² fit.',
            'argv':sys.argv}
    args.output_dir.mkdir(parents=True)
    for view in VIEWS:
        for normalized in (False,True):result['plots'][f'{"shape" if normalized else "raw"}_{view}']=draw_plot(samples,view,normalized,args.output_dir)
    (args.output_dir/'summary.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    np.savez_compressed(args.output_dir/'sideband_selected_data.npz',**samples)
    if args.report:write_report(result,args.report,args.output_dir)
    print(json.dumps({'output':str(args.output_dir),'ks':result['ks_low_vs_high'],'ratios':ratio}),flush=True)
    return 0


def write_report(result,path,output):
    import os
    relative=lambda p:os.path.relpath(p,path.parent)
    lines=['# Selected-data KK mass-sideband cτ control — 2026-12-03','',
           'A peak near zero in a KK mass sideband is compatible with prompt tracks, the candidate vertex/PV construction, and finite resolution. It does not identify a genuine prompt φ component. The observed low- and high-sideband controls below test the background mixture directly without fitting or subtracting it.','',
           f"The input has {result['input_rows']:,} selected DATA rows; {result['all_mass_domain_rows']:,} lie in all three broad fit domains: both J/ψ masses in [2.9,3.3] GeV and KK mass in [0.99,1.07] GeV. There are no tighter J/ψ signal windows, weights, or cτ/error cuts. Stored signed cτ is unchanged. These are unweighted candidate counts, not mass-extracted genuine-φ yields and not MC.",'',
           '| KK region [GeV] | Rows | cτ < 0 | Median [cm] | width68 [cm] | abs(cτ) < 0.005 cm | abs(cτ) < 0.01 cm |','|---|---:|---:|---:|---:|---:|---:|']
    for name,q in result['regions'].items():
        lo,hi=REGIONS[name];v=q['ctau_quantiles_cm']
        lines.append(f"| {name}: {lo:.3f}–{hi:.3f} | {q['rows']:,} | {q['negative_fraction']*100:.2f}% | {v[3]:.6f} | {q['width68_cm']:.6f} | {q['core']['0.005']['fraction']*100:.2f}% | {q['core']['0.01']['fraction']*100:.2f}% |")
    lines+=['','`width68` is q84−q16, not a fitted Gaussian σ. Core thresholds are strict inequalities; no row is removed from the region statistics by these labels. Full quantiles, error availability, signed tails at 0.05/0.1 cm and display under/overflow counts are saved in the numerical summary.','',
            f"The low-versus-high sideband unbinned KS statistic is {result['ks_low_vs_high']['statistic']:.4f}, with exploratory asymptotic p = {result['ks_low_vs_high']['asymptotic_pvalue']:.4g}. It compares the observed mixtures and can reflect kinematics, genuine-φ leakage or different background sources. It is not a test that either sideband is a pure background sample.",'',
            'To expose possible mass–cτ dependence, the table compares sideband counts divided by their mass-window widths. The ratio is (N_low/0.015 GeV)/(N_high/0.035 GeV); errors use independent Poisson propagation. A constant background mass shape independent of cτ would give a constant ratio, though real φ leakage and changing mixtures can also move it. No fit or factorization hypothesis test is performed.','',
            '| Signed cτ region [cm] | Low count | High count | Mass-width-scaled low/high ratio |','|---|---:|---:|---:|']
    for name,r in result['mass_width_scaled_low_high_ratio_by_ctau'].items():
        val=f"{r['density_ratio']:.3f} ± {r['poisson_error']:.3f}" if r['density_ratio'] is not None else 'undefined'
        lines.append(f"| {name}: {r['range_cm']} | {r['low']:,} | {r['high']:,} | {val} |")
    lines+=['','## Consequences for the mass–lifetime model','',
            'A false KK combination can have a narrow central cτ peak if its tracks originate near the PV or the selection favors a common nearby vertex. Track/vertex resolution and PV assignment smear that population to both signs. This peak is therefore a background lifetime structure that can overlap the prompt genuine-φ core. Treating all peaking cτ candidates as prompt φ would mix the two components. The sideband cτ width is not a pure-φ detector-resolution calibration.','',
            'The simultaneous mass extraction uses mass information to distinguish genuine φ from false KK. A cτ peak in the mass background is allowed in principle because the background yield can vary between cτ bins. A problem arises if the background **mass shape** changes with cτ while a common shape is imposed: the model can move counts between the φ yield and background yield, producing local dips or excesses in the extracted φ distribution. Sideband shape differences and low/high-ratio variation flag that possibility, but do not alone prove an extraction bias.','',
            'For a later multidimensional model, genuine-φ and false-KK components need their own lifetime descriptions. A factorization assumption of mass × lifetime for the false-KK component requires validation; a conditional mass background or shape variation could be checked if the current shared shape fails. Those model changes are not implemented by this control study.','',
            'Neither sideband is guaranteed pure false KK: the φ line shape has tails, and the low/high windows differ in threshold proximity and kinematics. A normalized sideband should not be subtracted blindly or fixed as an exact background PDF under the φ peak. The central mass window also contains background and is not a signal-purity definition.','',
            '## Reproduction and numerical products','',
            'Implementation: [study_phi_mass_sideband_ctau.py](../../scripts/jjp_ctau/studies/phi_sidebands.py). Focused tests: [test_phi_sideband_ctau.py](../../tests/test_phi_sideband_ctau.py).',
            '', '```bash',"bash -c 'source /cvmfs/sft.cern.ch/lcg/views/LCG_109a/x86_64-el9-gcc13-opt/setup.sh && \\",
            '  PYTHONDONTWRITEBYTECODE=1 python3 -m scripts.jjp_ctau.studies.phi_sidebands \\',
            f'    --input {result["input"]} \\',
            "    --output-dir /tmp/chiw/phi_sidebands_fresh'",'```','',
            f"The completed run uses synchronous uproot decompression and interpretation executors. It reads only five selected scalar branches, writes a fresh output directory, and does not access MC ancestry. [summary.json]({relative(output/'summary.json')}) records selections, every plotted bin/count/error/normalization, region statistics, exploratory KS and sideband ratios. [Selected cτ arrays]({relative(output/'sideband_selected_data.npz')}) preserve the three mass-region control populations.",'',
            '## Figure gallery','',
            'All four figures use logarithmic yield/density axes and the original signed linear cτ axis. Main bins are 0.0025 cm; extended bins are 0.005 cm. Raw controls retain N/Δcτ without area normalization. The separate shape controls explicitly use N/(N_region Δcτ), with N_region counted over all valid cτ, including display under/overflow. Their full-range integral is one; the displayed partial range need not integrate to one. Shape errors are marginal binomial errors and the bins have negative covariance. No fit, pull or χ² is shown.']
    for view in VIEWS:
        for kind in ('raw','shape'):
            stem=f'{kind}_sideband_ctau_{view}'
            lines+=['',f'![{kind.capitalize()} selected-data KK mass-sideband ctau control, {view} view]({relative(output/(stem+".png"))})','',f'[PDF]({relative(output/(stem+".pdf"))})']
    for view in VIEWS:
        for kind in ('raw','shape'):
            if not (output/f'{kind}_sideband_ctau_{view}.png').is_file():raise AssertionError('Missing gallery figure')
    path.parent.mkdir(parents=True,exist_ok=True);path.write_text('\n'.join(lines)+'\n')

if __name__=='__main__':raise SystemExit(main())
