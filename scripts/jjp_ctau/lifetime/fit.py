#!/usr/bin/env python3
"""Fit twelve analytic lifetime models to shared-mass-fit yields and full Cyy.

Fresh output only. The one-dimensional prompt/nonprompt decompositions are
exploratory proxies, not prompt-fraction measurements or a joint mass-ctau fit.
"""
from __future__ import annotations
import argparse
from scripts.jjp_ctau.config import parse_options
import datetime
import json
from pathlib import Path
import sys
import numpy as np

REPO=Path(__file__).resolve().parents[3]
from scripts.jjp_ctau.lifetime.models import LIFETIME_MODELS,fit_signal_yields,integrate_model
from scripts.jjp_ctau.plotting.density import plot_log_yield_points, log_yield_note

OBJECTS=('Jpsi_1','Jpsi_2','Phi')
LABELS={'Jpsi_1':r'Leading $J/\psi$','Jpsi_2':r'Subleading $J/\psi$','Phi':r'$\phi$'}
MODEL_LABELS={'g_exp':r'G + Exp $\otimes$ G','g_2exp':r'G + 2Exp $\otimes$ G',
              'dg_exp':r'2G + Exp $\otimes$ G','dg_2exp':r'2G + 2Exp $\otimes$ G'}

def clean(value):
    if isinstance(value,dict):return {k:clean(v) for k,v in value.items()}
    if isinstance(value,(list,tuple)):return [clean(v) for v in value]
    if isinstance(value,(float,np.floating)) and not np.isfinite(value):return None
    return value

def plot_fit(ax,edges,y,errors,fit,log=True,all_signed=True):
    widths=np.diff(edges)
    audit=plot_log_yield_points(ax,edges,y,errors)
    prediction=np.asarray(fit['predictions'])/widths
    ax.stairs(np.where(prediction>0,prediction,np.nan),edges,color='C0',lw=1.8,label='Total model')
    p=fit['params'];prompt=dict(p,fprompt=1.);nonprompt=dict(p,fprompt=0.)
    for n,component,color,style,label in ((p['Nprompt'],prompt,'C2','--','Prompt term'),(p['Nnonprompt'],nonprompt,'C3',':','Nonprompt term')):
        density=n*integrate_model(edges,fit['model'],component)/widths
        ax.stairs(np.where(density>0,density,np.nan),edges,color=color,ls=style,label=label)
    ax.set_ylim(top=max(ax.get_ylim()[1],float(np.nanmax(prediction))*3.))
    ax.set_xlim(edges[0],edges[-1]);ax.set_ylabel('Signal candidates / cm');ax.set_xlabel(r'$c\tau$ [cm]')
    ax.grid(alpha=.15)
    return audit

def plots(obj,edges,y,cov,fits,out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import mplhep as hep
    hep.style.use(hep.style.CMS)
    errors=np.sqrt(np.maximum(np.diag(cov),0))
    fig,axes=plt.subplots(2,2,figsize=(15,11))
    fig.subplots_adjust(left=.09,right=.98,bottom=.09,top=.89,hspace=.45,wspace=.28)
    for ax,fit in zip(axes.flat,fits.values()):
        audit=plot_fit(ax,edges,y,errors,fit)
        hep.cms.label('Work In Progress',data=True,loc=0,ax=ax,fontsize=13,rlabel='')
        ax.set_title(MODEL_LABELS[fit['model']],fontsize=15,pad=30)
        pv=fit['pvalue_approx'];ptext=f'{pv:.2g}' if pv is not None else 'undefined'
        ax.text(.98,.97,f"$\\chi^2$/ndof = {fit['chi2']:.1f}/{fit['ndof']}; p ≈ {ptext}\n{('BOUNDARY / HESSIAN FLAG' if not fit.get('convergence_valid',False) else 'POOR LIFETIME GOF' if fit['status']=='flagged' else 'NUMERICALLY USABLE')}",
                transform=ax.transAxes,ha='right',va='top',fontsize=11,color='darkred' if fit['status']=='flagged' else 'black')
        ax.tick_params(labelsize=12);ax.xaxis.label.set_size(15);ax.yaxis.label.set_size(15)
    axes.flat[0].legend(fontsize=10,loc='upper right',bbox_to_anchor=(.99,.83))
    fig.suptitle(LABELS[obj]+' — analytic lifetime models',fontsize=18,y=.98)
    fig.text(.09,.015,'Exploratory: shared mass-model GOF inadequate. '+log_yield_note(audit),fontsize=10,color='darkred')
    for ext in ('png','pdf'):fig.savefig(out/f'{obj}_four_models.{ext}',dpi=160)
    for ax in axes.flat:ax.set_xlim(-.02,.04)
    fig.suptitle(LABELS[obj]+' — analytic lifetime models; core view',fontsize=18,y=.98)
    for ext in ('png','pdf'):fig.savefig(out/f'{obj}_four_models_core.{ext}',dpi=160)
    plt.close(fig)
    for kind,fit in fits.items():
        fig,axes=plt.subplots(2,1,figsize=(9,9),sharex=True,gridspec_kw={'height_ratios':[2,1]})
        fig.subplots_adjust(left=.15,right=.96,bottom=.10,top=.84,hspace=.10)
        audit=plot_fit(axes[0],edges,y,errors,fit)
        hep.cms.label('Work In Progress',data=True,loc=0,ax=axes[0],fontsize=16,rlabel='')
        axes[0].legend(fontsize=11,loc='upper right');axes[0].set_xlabel('')
        axes[1].plot((edges[:-1]+edges[1:])/2,np.asarray(fit['diagonal_pulls'],float),'o',markersize=3,color='black')
        axes[1].axhline(0,color='.6',lw=.8);axes[1].set_yscale('linear')
        axes[1].set_ylabel(r'Residual / $\sqrt{C_{ii}}$',fontsize=15)
        axes[1].set_xlabel(r'$c\tau$ [cm]')
        axes[1].grid(alpha=.15)
        fig.suptitle(LABELS[obj]+' — '+MODEL_LABELS[kind],y=.98,fontsize=18)
        pv=fit['pvalue_approx'];ptext=f'{pv:.3g}' if pv is not None else 'undefined'
        fig.text(.15,.015,'Exploratory: shared mass-model GOF inadequate.\n'+log_yield_note(audit),fontsize=9,color='darkred')
        fig.text(.15,.89,f"χ²/ndof = {fit['chi2']:.2f}/{fit['ndof']}, p ≈ {ptext}; {('BOUNDARY / HESSIAN FLAG' if not fit.get('convergence_valid',False) else 'POOR LIFETIME GOF' if fit['status']=='flagged' else 'NUMERICALLY USABLE')}",fontsize=11)
        for ext in ('png','pdf'):fig.savefig(out/f'{obj}_{kind}.{ext}',dpi=160)
        plt.close(fig)

def write_report(summary,path):
    import os
    out=Path(summary['output_dir']);rel=lambda p:os.path.relpath(p,path.parent)
    lines=['# Analytic fits to mass-extracted ctau yields — 2026-12-03','',
    'Object spectra are each fitted with four analytic prompt/nonprompt models. These one-dimensional decompositions are exploratory shape descriptions; the fitted prompt fractions are not measurements of a physical prompt fraction. No MC histogram or MC-fitted resolution is used in these data fits.','',
    'The shared mass model has inadequate goodness of fit in these data. All reported lifetime fits are conditional exploratory results, even where the lifetime optimizer and covariance are numerically usable. A good lifetime χ² does not establish that the extracted signal spectrum is unbiased. φ also has a mass-shape width boundary and low-yield bins with approximate Wald intervals crossing zero, so its Wald covariance and downstream inference are especially approximate.\n\nThe first-stage RooSimultaneous mass fit shares signal/background mass-shape parameters across ctau bins and leaves each bin’s signal and background yields independent. This second stage fits its signal-yield vector with the full marginal signal-yield covariance, including cross-bin correlations induced by shared mass shapes. The JSON inputs retain the mass-fit status and boundary diagnostics.','',
    'For every Gaussian or exponential-convolved Gaussian, CDF differences give exact bin probabilities and each component is normalized on the finite fit domain. Fractions and Nprompt/Nnonprompt refer to that domain. The prompt double Gaussian has one common mean, ordered widths, and a core fraction. The nonprompt exponentials are convolved with one Gaussian using the same mean and narrow core sigma, including when the prompt model uses two Gaussians. Two exponential lifetimes are positive and ordered.','',
    'The objective is (y − prediction)ᵀ Cyy⁺ (y − prediction). Only covariance eigenmodes above 10⁻¹⁰ of the largest absolute eigenvalue are used; discarded and materially negative modes are recorded, with no artificial diagonal regularization. ndof = retained covariance rank − all floated parameters; the effective ndof from identifiable directions is saved separately. The free overall normalization is counted. Parameter covariance is 2 times the inverse observed χ² Hessian, without scaling by reduced χ². Boundary fits, indefinite Hessians, and unidentifiable directions are flagged; their Hessian errors and asymptotic p-values require particular caution.','',
    'Bounds in cm: mean [−0.02, 0.02], core sigma [0.00005, 0.05], second/core width ratio [1.001,30], first lifetime [0.0001,1], second lifetime between the first and 2; fractions [0,1]. Three fixed starting configurations are tried once, and the lowest objective is retained. The choices and every attempt are recorded. A p-value below 0.01 is visibly flagged as poor fit quality.','',
    '| Object | Model | χ²/ndof | Approx. p | Status | Diagnostics |','|---|---|---:|---:|---|---|']
    for obj,record in summary['objects'].items():
        for kind,fit in record['fits'].items():
            p=fit['pvalue_approx'];ps=f'{p:.3g}' if p is not None else 'undefined'
            lines.append(f"| {obj} | {kind} | {fit['chi2']:.2f}/{fit['ndof']} | {ps} | {('numerically usable' if fit['status']=='qualified' else 'flagged')} | {'; '.join(fit['flags']) or 'none'} |")
    lines += ['', 'The complete numerical JSON retains a `qualified` lifetime-status code only for regular numerical fits with lifetime p ≥ 0.01; every extraction remains `extraction_measurement_accepted=false`. The reported p-values use a plug-in covariance estimated by the first-stage mass fit and are approximate two-stage diagnostics, not calibrated likelihood-ratio tests.\n\nAll signal-yield axes are logarithmic and show yields divided by actual bin width, with errors from the diagonal of the full yield covariance. They are not unit-area normalized. A downward triangle at the positive display floor marks an error interval extending below it; an open triangle marks an actual zero or negative yield. The annotations count intervals crossing zero and nonpositive yields; numerical yields and intervals remain unchanged. Individual lower panels show covariance-diagonal residual pulls on linear axes. These pulls are correlated; orthogonal covariance-mode pulls are also supplied numerically.','',
    'Numerical output: '+f"[complete fits]({rel(out/'lifetime_fits.json')}). The file contains full parameter covariance/correlation matrices, the observed Hessian and its eigenvalues, retained covariance modes, bin predictions/residuals, optimizer statuses, boundaries, and source paths.",'',
    'Reproduce in a fresh output directory:','', '```bash',"source /cvmfs/sft.cern.ch/lcg/views/LCG_109a/x86_64-el9-gcc13-opt/setup.sh",'python3 -m scripts.jjp_ctau.lifetime.fit \\',f"  --input-dir {summary['input_dir']} \\", '  --allow-exploratory --output-dir /tmp/chiw/ctau_lifetime_fits_fresh', 'python3 -m unittest discover -s tests -p test_binned_ctau_models.py -v','```','', '## Figure gallery','']
    for obj in summary['objects']:
        lines += [f'### {obj}','',f"![{obj}: four analytic lifetime models, including signed yields]({rel(out/f'{obj}_four_models.png')})",'']
        lines += [f"![{obj}: core view of the same full-domain analytic fits]({rel(out/f'{obj}_four_models_core.png')})",'']
        for kind in LIFETIME_MODELS:
            lines += [f"![{obj} {kind}: finite-bin fit and all signed mass yields]({rel(out/f'{obj}_{kind}.png')})",'']
    path.write_text('\n'.join(lines)+'\n')
    for obj in summary['objects']:
        for stem in (f'{obj}_four_models',f'{obj}_four_models_core',*[f'{obj}_{k}' for k in LIFETIME_MODELS]):
            assert (out/f'{stem}.png').is_file()

def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input-dir',type=Path,required=True)
    parser.add_argument('--output-dir',type=Path,required=True)
    parser.add_argument('--report',type=Path)
    parser.add_argument('--skip-plots',action='store_true',help='Save fit JSON without plotting; render the saved fits separately')
    parser.add_argument('--allow-exploratory',action='store_true',help='Explicitly allow numerically usable mass fits with inadequate mass-model GOF')
    parser.add_argument('--object-input',action='append',default=[],metavar='OBJECT=YIELDS_JSON')
    parser.add_argument('--objects',nargs='+',choices=OBJECTS,default=list(OBJECTS))
    parser.add_argument('--append-new-objects',action='store_true',help='Add only never-fitted objects to this run; existing object results cannot be replaced')
    args=parse_options(parser, argv)
    if args.output_dir.exists() and not args.append_new_objects:raise FileExistsError(f'Refusing existing output: {args.output_dir}')
    sources={obj:args.input_dir/obj/'yields.json' for obj in args.objects}
    for override in args.object_input:
        obj,source=override.split('=',1)
        if obj not in args.objects:raise ValueError('Object override must be among requested objects')
        sources[obj]=Path(source)
    data={obj:json.loads(path.read_text()) for obj,path in sources.items()}
    for obj,record in data.items():
        if not record['fit'].get('numerical_covariance_usable',record['fit']['accepted_covariance']):
            raise ValueError(f'{obj}: first-stage fit covariance was not accepted; no second-stage fit run')
        pvalue=record.get('gof',{}).get('pearson_pvalue')
        if (pvalue is None or pvalue<.01 or record['fit'].get('shape_at_boundary') or record['fit'].get('signal_boundary_bins')) and not args.allow_exploratory:
            raise ValueError(f'{obj}: inadequate/boundary shared mass fit; --allow-exploratory is required')
    args.output_dir.mkdir(parents=True,exist_ok=args.append_new_objects)
    summary={'created_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
             'input_dir':str(args.input_dir),'output_dir':str(args.output_dir),'objects':{},
             'interpretation':'Exploratory 1D analytic shape proxies, not a prompt fraction measurement; no MC templates or MC resolution inputs.'}
    if args.append_new_objects:
        summary=json.loads((args.output_dir/'lifetime_fits.json').read_text())
        if Path(summary['input_dir']).resolve()!=args.input_dir.resolve():raise ValueError('Cannot append from different input directory')
        if set(summary['objects']) & set(args.objects):raise ValueError('Refusing to replace existing fitted objects')
    for obj,record in data.items():
        edges=np.array(record['edges_cm']);y=np.array(record['signal_yields']);cov=np.array(record['signal_yield_covariance'])
        fits={}
        for kind in LIFETIME_MODELS:
            fits[kind]=fit_signal_yields(y,cov,edges,kind)
            fits[kind]['extraction_measurement_accepted']=False
            fits[kind]['mass_extraction_qualification']='Exploratory: shared mass-model GOF inadequate'
            fits[kind]['mass_extraction_boundary_flags']={'signal_bins':record['fit'].get('signal_boundary_bins',[]),'shape_parameters':record['fit'].get('shape_at_boundary',[])}
            fit=fits[kind]
            print(f"{obj} {kind}: chi2/ndof={fit['chi2']:.3f}/{fit['ndof']} {fit['status']} {'; '.join(fit['flags'])}",flush=True)
        summary['objects'][obj]={'source_yields':str(sources[obj]),'mass_fit':record['fit'],'mass_gof':{k:v for k,v in record.get('gof',{}).items() if k.startswith('global_') or k.startswith('pearson_')},'extraction_measurement_accepted':False,
                                 'signal_yields':y.tolist(),'signal_yield_covariance':cov.tolist(),'edges_cm':edges.tolist(),'fits':fits}
        if not args.skip_plots:plots(obj,edges,y,cov,fits,args.output_dir)
        (args.output_dir/'lifetime_fits.json').write_text(json.dumps(clean(summary),indent=2,allow_nan=False)+'\n')
    if args.report and not args.skip_plots:write_report(summary,args.report)
    print(args.output_dir/'lifetime_fits.json')

if __name__=='__main__':main()
