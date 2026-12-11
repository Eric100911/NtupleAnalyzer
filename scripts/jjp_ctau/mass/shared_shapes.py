#!/usr/bin/env python3
"""Extract single-resonance signal yields in signed cτ bins with shared mass shapes.

Source LCG109a in the same shell. This is an unweighted simultaneous 1D mass
fit per object, not the 3D all-resonances signal yield and not an sPlot. The
inclusive mass fit only initializes the joint fit; it supplies no constraint.
"""
from __future__ import annotations
import argparse
from scripts.jjp_ctau.config import parse_options
import json
from pathlib import Path
import sys
import numpy as np

REPO = Path(__file__).resolve().parents[3]
from scripts.jjp_ctau.binning import bin_indices, resolve_object_edges
from scripts.jjp_ctau.io.selected_ntuple import LABELS, OBJECTS, WINDOWS, load_mass_ctau_selected
from scripts.jjp_ctau.mass.models import mass_shapes
from scripts.jjp_ctau.plotting.density import plot_log_yield_points, log_yield_note

DEFAULT_EDGES = [-.05,-.03,-.02,-.015,-.01,-.0075,-.005,-.003,-.002,-.001,-.0005,0,.0005,.001,.002,.003,.005,.0075,.01,.015,.02,.03,.05,.075,.10,.15,.20,.30,.50]



def build_simultaneous(obj, masses, indices, n_bins):
    import ROOT
    mass, signal, background, keep, model_name = mass_shapes(obj)
    category = ROOT.RooCategory('ctau_bin', 'signed ctau bin')
    model = ROOT.RooSimultaneous('simultaneous_mass', 'Shared mass shapes and independent bin yields', category)
    counts = np.bincount(indices, minlength=n_bins)
    yields, models = {}, {}
    for i, count in enumerate(counts):
        if not count:
            continue
        label = f'bin{i:03d}'
        category.defineType(label, i)
        ns = ROOT.RooRealVar(f'Nsig_{label}', f'Nsig_{label}', .5*count, 0., max(100., 2.*count))
        nb = ROOT.RooRealVar(f'Nbkg_{label}', f'Nbkg_{label}', .5*count, 0., max(100., 2.*count))
        pdf = ROOT.RooAddPdf(f'mass_{label}', f'mass_{label}', ROOT.RooArgList(signal, background), ROOT.RooArgList(ns,nb))
        model.addPdf(pdf, label)
        yields[i] = (ns, nb)
        models[i] = pdf
        keep.extend([ns, nb, pdf])
    args = ROOT.RooArgSet(mass, category)
    data = ROOT.RooDataSet('mass_ctau_data', 'Unweighted masses categorized by ctau', args)
    for value, i in zip(masses, indices):
        mass.setVal(float(value)); category.setIndex(int(i)); data.add(args)
    keep.extend([category, model, data, args])
    return {'mass':mass,'signal':signal,'background':background,'category':category,
            'model':model,'data':data,'counts':counts,'yields':yields,'models':models,
            'keep':keep,'model_name':model_name,'masses':np.asarray(masses),'indices':np.asarray(indices)}


def fit_options(strategy=1):
    import ROOT
    return [ROOT.RooFit.Save(True), ROOT.RooFit.Extended(True), ROOT.RooFit.Strategy(strategy),
            ROOT.RooFit.Hesse(True), ROOT.RooFit.PrintLevel(-1), ROOT.RooFit.PrintEvalErrors(0),
            ROOT.RooFit.Warnings(False), ROOT.RooFit.NumCPU(1)]


def fit_bundle(bundle):
    import ROOT
    n = len(bundle['masses'])
    if n < 10:
        raise ValueError('At least ten in-range candidates required')
    mass = bundle['mass']
    args = ROOT.RooArgSet(mass)
    inclusive = ROOT.RooDataSet('inclusive_data','Inclusive seed sample',args)
    for value in bundle['masses']:
        mass.setVal(float(value)); inclusive.add(args)
    ns = ROOT.RooRealVar('inclusive_Nsig','inclusive_Nsig',n*.5,0.,2.*n)
    nb = ROOT.RooRealVar('inclusive_Nbkg','inclusive_Nbkg',n*.5,0.,2.*n)
    seed_model = ROOT.RooAddPdf('inclusive_model','Initialization only',ROOT.RooArgList(bundle['signal'],bundle['background']),ROOT.RooArgList(ns,nb))
    seed_result = seed_model.fitTo(inclusive,*fit_options())
    fraction = ns.getVal()/max(1.,ns.getVal()+nb.getVal())
    for i,(signal,background) in bundle['yields'].items():
        signal.setVal(max(.01,fraction*bundle['counts'][i])); background.setVal(max(.01,(1-fraction)*bundle['counts'][i]))
    result = bundle['model'].fitTo(bundle['data'],*fit_options())
    attempts = [{'status':int(result.status()),'covQual':int(result.covQual()),'edm':float(result.edm()),'strategy':1}]
    if result.status() != 0 or result.covQual() < 3 or result.edm() > 1e-3:
        result = bundle['model'].fitTo(bundle['data'],*fit_options(2))
        attempts.append({'status':int(result.status()),'covQual':int(result.covQual()),'edm':float(result.edm()),'strategy':2})
    if result.status() != 0 or result.covQual() < 3 or result.edm() > 1e-3:
        # Continue the same likelihood with a tighter convergence target; no
        # parameter, bin, population or PDF is fixed or changed for this retry.
        nll=bundle['model'].createNLL(bundle['data'],ROOT.RooFit.Extended(True),ROOT.RooFit.Offset(True))
        minimizer=ROOT.RooMinimizer(nll)
        minimizer.setStrategy(2);minimizer.setEps(1e-5)
        minimizer.setMaxFunctionCalls(100000);minimizer.setMaxIterations(20000);minimizer.setPrintLevel(-1)
        migrad=minimizer.minimize('Minuit2','migrad');hesse=minimizer.hesse();result=minimizer.save()
        attempts.append({'status':int(result.status()),'covQual':int(result.covQual()),'edm':float(result.edm()),'strategy':2,'method':'offset NLL; RooMinimizer eps1e-5; max100000calls','migrad_code':int(migrad),'hesse_code':int(hesse)})
        bundle['keep'].extend([nll,minimizer])
    bundle['keep'].extend([args,inclusive,ns,nb,seed_model,seed_result,result])
    return result, {'status':int(seed_result.status()),'covQual':int(seed_result.covQual()),'signal_fraction_start':fraction}, attempts


def parameter_record(var):
    value, error = float(var.getVal()), float(var.getError())
    lo, hi = float(var.getMin()),float(var.getMax())
    near = min(value-lo,hi-value) < max(1e-7,.01*error)
    return {'name':var.GetName(),'value':value,'error':error,'min':lo,'max':hi,'at_boundary':bool(near)}


def summarize(bundle, result, edges, seed, attempts):
    import ROOT
    from scipy.stats import chi2
    edges = np.asarray(edges,float); n = len(edges)-1
    final = result.floatParsFinal(); names=[final.at(i).GetName() for i in range(final.getSize())]
    covariance = np.array([[float(result.covarianceMatrix()[i][j]) for j in range(len(names))] for i in range(len(names))])
    values=np.zeros(n); backgrounds=np.zeros(n); indices=[]; active=[]; bins=[]
    for i,(ns,nb) in bundle['yields'].items():
        values[i]=ns.getVal(); backgrounds[i]=nb.getVal(); indices.append(names.index(ns.GetName())); active.append(i)
    cyy = np.zeros((n,n)); cyy[np.ix_(active,active)] = covariance[np.ix_(indices,indices)]
    errs=np.sqrt(np.maximum(0,np.diag(cyy)))
    for i in range(n):
        nsnb = bundle['yields'].get(i)
        bins.append({'index':i,'label':f'bin{i:03d}','low_cm':float(edges[i]),'high_cm':float(edges[i+1]),
                     'count':int(bundle['counts'][i]),'signal_yield':float(values[i]),'signal_error':float(errs[i]),
                     'background_yield':float(backgrounds[i]),
                     'signal_at_boundary':False if nsnb is None else parameter_record(nsnb[0])['at_boundary'],
                     'background_at_boundary':False if nsnb is None else parameter_record(nsnb[1])['at_boundary'],
                     'empty_bin':nsnb is None,'error_interpretation':'No independent yield parameter for empty bin' if nsnb is None else 'Marginal Hessian error; Wald approximation unreliable at a yield boundary'})
    # Integrate the mass PDFs for a numerical global goodness-of-fit diagnostic.
    mass = bundle['mass']; mass_edges=np.linspace(mass.getMin(),mass.getMax(),51)
    norm=ROOT.RooArgSet(mass); sigprob=[]; bkgprob=[]
    for j,(lo,hi) in enumerate(zip(mass_edges[:-1],mass_edges[1:])):
        label=f'gof{j}'; mass.setRange(label,float(lo),float(hi))
        for pdf, probs in ((bundle['signal'],sigprob),(bundle['background'],bkgprob)):
            integral=pdf.createIntegral(norm,ROOT.RooFit.NormSet(norm),ROOT.RooFit.Range(label)); probs.append(integral.getVal())
    expected=values[:,None]*sigprob+backgrounds[:,None]*bkgprob
    observed=np.array([np.histogram(bundle['masses'][bundle['indices']==i],mass_edges)[0] for i in range(n)])
    populated=observed>0; terms=expected.copy()
    terms[populated]=observed[populated]*np.log(observed[populated]/np.maximum(expected[populated],1e-300))-observed[populated]+expected[populated]
    good=expected>=5; pearson=float(np.sum((observed[good]-expected[good])**2/expected[good])); ndf=int(good.sum()-len(names))
    statuses=[{'label':str(result.statusLabelHistory(i)),'code':int(result.statusCodeHistory(i))} for i in range(result.numStatusHistory())]
    cyy_active=cyy[np.ix_(active,active)]
    eigenvalues=np.linalg.eigvalsh(cyy_active)
    covariance_rank=int(np.linalg.matrix_rank(cyy_active,hermitian=True))
    accepted = result.status()==0 and result.covQual()==3 and np.isfinite(result.edm()) and result.edm()<1e-3 and np.isfinite(covariance).all() and eigenvalues.min()>0 and covariance_rank==len(active)
    return {'schema_version':1,'object':None,'model':bundle['model_name'], 'edges_cm':edges.tolist(),
            'counts':bundle['counts'].tolist(),'signal_yields':values.tolist(),'background_yields':backgrounds.tolist(),
            'signal_yield_errors':errs.tolist(),'signal_yield_covariance':cyy.tolist(),
            'yield_covariance_note':'Signal-yield block of full inverse Hessian with shared mass-shape nuisances floating; includes induced cross-bin covariance. Empty bins have zero rows/columns and no fitted yield parameter.',
            'bins':bins,'inclusive_seed_fit':seed,
            'fit':{'status':int(result.status()),'covQual':int(result.covQual()),'edm':float(result.edm()),'min_nll':float(result.minNll()),
                   'accepted_covariance':bool(accepted),'numerical_covariance_usable':bool(accepted),'signal_covariance_eigenvalues':eigenvalues.tolist(),'signal_covariance_rank':covariance_rank,'active_signal_yield_parameters':len(active),'attempts':attempts,'status_history':statuses,'n_floating_parameters':len(names),
                   'parameters':[parameter_record(final.at(i)) for i in range(len(names))],
                   'full_parameter_order':names,'full_covariance':covariance.tolist(),
                   'signal_boundary_bins':[i for i,b in enumerate(bins) if b['signal_at_boundary']],
                   'shape_at_boundary':[p['name'] for p in [parameter_record(final.at(i)) for i in range(len(names))] if p['at_boundary'] and not p['name'].startswith(('Nsig_','Nbkg_'))]},
            'gof':{'mass_edges_GeV':mass_edges.tolist(),'observed':observed.tolist(),'expected':expected.tolist(),
                   'signal_mass_probabilities':sigprob,'background_mass_probabilities':bkgprob,
                   'global_poisson_deviance':float(2*terms.sum()),'global_pearson_chi2_expected_ge_5':pearson,
                   'pearson_ndof':ndf,'pearson_pvalue':float(chi2.sf(pearson,ndf)) if ndf>0 else None,
                   'pearson_cells_used':int(good.sum()),'cells_below_5_expected':int((~good).sum()),
                   'ndof_definition':'Number of category/mass cells with expected >= 5 minus all floating joint mass-fit parameters; approximate diagnostic with sparse categories'}}


def plot_yields(summary, output, caption='Work In Progress'):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import mplhep as hep
    hep.style.use(hep.style.CMS)
    edges=np.asarray(summary['edges_cm'])
    y=np.asarray(summary['signal_yields']); err=np.sqrt(np.maximum(np.diag(summary['signal_yield_covariance']),0.))
    obj=summary['object']; label=LABELS[OBJECTS.index(obj)]; outputs=[]
    for view,(lo,hi) in {'main':(-.05,.10),'positive_extended':(-.05,.50)}.items():
        visible=(edges[:-1]>=lo)&(edges[1:]<=hi)
        for scale in ('log',):
            fig,ax=plt.subplots(figsize=(9,7));fig.subplots_adjust(left=.16,right=.97,bottom=.15,top=.78)
            audit=plot_log_yield_points(ax,edges,y,err,visible=visible)
            ax.set_xlim(lo,hi);ax.set_xlabel(r'Signed $c\tau$ [cm]');ax.set_ylabel(r'Signal yield / cm')
            hep.cms.label(caption,data=True,ax=ax,loc=0,fontsize=16,rlabel='')
            fig.text(.97,.94,label,ha='right',va='center',fontsize=15)
            note='Shared mass shape; independent bin yields'
            if not summary['fit']['accepted_covariance']:
                note+='; FIT QUALITY FAILED'
            if summary['fit']['shape_at_boundary']:
                note+='; mass-shape parameter at bound'
            if summary['gof']['pearson_pvalue'] is not None and summary['gof']['pearson_pvalue']<.01:
                note+='\nPoor global mass goodness of fit; exploratory spectrum'
            mass_gof=summary['gof']
            note+=f"\nGlobal mass fit $\\chi^2/\\mathrm{{ndof}}$ = {mass_gof['global_pearson_chi2_expected_ge_5']:.1f}/{mass_gof['pearson_ndof']}"
            fig.text(.16,.90,note,ha='left',va='center',fontsize=10)
            fig.text(.16,.025,log_yield_note(audit),fontsize=9)
            path=output/f'{obj}_mass_extracted_ctau_{view}_{scale}'
            for ext in ('png','pdf'):fig.savefig(path.with_suffix('.'+ext),dpi=160);outputs.append(path.with_suffix('.'+ext).name)
            plt.close(fig)
    return outputs


def run_object(obj, data, edges, output, caption, make_plots=True):
    import ROOT
    ctau=data[obj+'_ctau'];mass=data[obj+'_mass'];indices=bin_indices(ctau,edges);selected=indices>=0
    bundle=build_simultaneous(obj,mass[selected],indices[selected],len(edges)-1)
    result,seed,attempts=fit_bundle(bundle);summary=summarize(bundle,result,edges,seed,attempts);summary['object']=obj
    summary['selection']={'mass_domain_selected_rows':len(mass),'nonfinite_ctau':int((~np.isfinite(ctau)).sum()),
                          'underflow':int((np.isfinite(ctau)&(ctau<edges[0])).sum()),'overflow':int((np.isfinite(ctau)&(ctau>edges[-1])).sum()),
                          'in_ctau_range':int(selected.sum()),'ctauErr_used_for_selection':False}
    summary['mass_model_adequacy']={'global_pearson_pvalue':summary['gof']['pearson_pvalue'], 'poor_global_gof_p_lt_0p01':summary['gof']['pearson_pvalue'] is not None and summary['gof']['pearson_pvalue'] < .01, 'mass_shape_at_boundary':summary['fit']['shape_at_boundary'], 'interpretation':'Conditional shared-shape mass extraction; numerical covariance validity does not establish mass-model adequacy'}
    summary['extraction_measurement_accepted']=False
    summary['exploratory_only']=True
    summary['quality_flags']={'poor_global_mass_gof':summary['mass_model_adequacy']['poor_global_gof_p_lt_0p01'],'mass_shape_at_boundary':summary['fit']['shape_at_boundary'],'signal_yield_boundary_bins':summary['fit']['signal_boundary_bins'],'shared_mass_shape_assumption':'Global goodness of fit rejects the specified common signal/background mass model when p<0.01; a numerical covariance is conditional on that model'}
    objdir=output/obj;objdir.mkdir()
    np.savez_compressed(objdir/'selected_mass_ctau.npz',mass_GeV=mass[selected],ctau_cm=ctau[selected],ctauErr_cm=data[obj+'_ctauErr'][selected],bin_index=indices[selected],edges_cm=edges)
    workspace=ROOT.RooWorkspace('workspace','Mass fit and data')
    getattr(workspace,'import')(bundle['model']);getattr(workspace,'import')(bundle['data'])
    rootfile=ROOT.TFile(str(objdir/'mass_fit.root'),'CREATE');workspace.Write();result.Write('fit_result');rootfile.Close()
    summary['plots']=plot_yields(summary,objdir,caption) if make_plots else []
    (objdir/'yields.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'object':obj,'entries':int(selected.sum()),'Nsig':sum(summary['signal_yields']),'status':summary['fit']['status'],'covQual':summary['fit']['covQual'],'edm':summary['fit']['edm'],'boundary_bins':summary['fit']['signal_boundary_bins']}),flush=True)
    return summary


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',required=True);parser.add_argument('--tree',default='selected');parser.add_argument('--output-dir',required=True)
    parser.add_argument('--objects',nargs='+',choices=OBJECTS,default=list(OBJECTS));parser.add_argument('--edges',nargs='+',type=float,default=DEFAULT_EDGES)
    parser.add_argument('--object-edges',action='append',default=[],metavar='OBJECT=EDGE,EDGE,...',help='Override the shared signed-ctau edges for one requested object; may be repeated for distinct objects')
    parser.add_argument('--skip-plots',action='store_true',help='Save fitted numerical products without rendering; existing plotting helpers can render them later')
    parser.add_argument('--max-entries',type=int);parser.add_argument('--cms-caption',default='Work In Progress')
    args=parse_options(parser, argv)
    import ROOT
    ROOT.gROOT.SetBatch(True);ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.WARNING)
    output=Path(args.output_dir);output.mkdir(parents=True,exist_ok=False)
    edges=np.asarray(args.edges,float);object_edges=resolve_object_edges(args.objects,edges,args.object_edges)
    print('Loading selected scalar masses/pt/ctau/ctauErr with synchronous uproot executors',flush=True)
    from ntuple_analyzer.mass_lifetime.binned_mass import load_selected_mass_data

    data, source = load_selected_mass_data(args.input, args.tree, args.max_entries)
    rows = source.pop('mass_domain_rows')
    source.pop('excluded_mass_domain_rows')
    print(json.dumps(source), flush=True)
    overview={'input':str(Path(args.input).resolve()),'source':source,'population':'Original selected rows with all three masses in existing fit_splot domains; pT-order Jpsi mass, momentum, ctau and ctauErr together. Each fit includes the other resonances inclusively within these domains.',
              'mass_domains_GeV':{o:WINDOWS[o]['domain'] for o in OBJECTS},'mass_domain_rows':rows,'excluded_mass_domain_rows':source['rows_read']-rows,
              'weights':None,'additional_mass_signal_windows':None,'ctauErr_selection':None,'edges_cm':edges.tolist(),'object_edges_cm':{obj:value.tolist() for obj,value in object_edges.items()},'objects':{}}
    (output/'selection.json').write_text(json.dumps(overview,indent=2)+'\n')
    for obj in args.objects:
        summary=run_object(obj,data,object_edges[obj],output,args.cms_caption,make_plots=not args.skip_plots)
        overview['objects'][obj]={'yields_json':f'{obj}/yields.json','fit':{key:summary['fit'][key] for key in ('status','covQual','edm','accepted_covariance','signal_boundary_bins','shape_at_boundary')},'signal_yield_sum':sum(summary['signal_yields'])}
        (output/'selection.json').write_text(json.dumps(overview,indent=2,allow_nan=False)+'\n')
    return 0

if __name__=='__main__':raise SystemExit(main())
