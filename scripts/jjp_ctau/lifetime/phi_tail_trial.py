#!/usr/bin/env python3
"""Conditional empirical-MC Phi lifetime excess-tail trial; no origin inference.

LCG109a required. Original signed cm ctau and all selected candidates are retained
until explicit mass/domain requirements. MC origin is an assumption, not truth.
"""
from __future__ import annotations
import argparse
from scripts.jjp_ctau.config import parse_options
from dataclasses import dataclass
import json
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import minimize
from scipy.signal import lfilter
from scipy.special import softmax
from scipy.stats import chi2

INVALID=(-999.,999.,-9999.,9999.,-99999.,99999.,-999999.,999999.)
MASS_BRANCHES=('sel_Jpsi_1_mass','sel_Jpsi_2_mass','sel_Phi_mass')


def valid(values):
    x=np.asarray(values,float)
    return np.isfinite(x)&~np.isin(x,INVALID)


@dataclass
class EmpiricalResponse:
    edges: np.ndarray
    counts: np.ndarray

    def __post_init__(self):
        self.edges=np.asarray(self.edges,float);self.counts=np.asarray(self.counts,float)
        if self.edges.ndim!=1 or len(self.edges)!=len(self.counts)+1 or np.any(np.diff(self.edges)<=0):
            raise ValueError('Histogram edges/counts mismatch')
        if not np.isfinite(self.counts).all() or np.any(self.counts<0) or self.counts.sum()<=0:
            raise ValueError('Response requires finite nonnegative populated counts')
        widths=np.diff(self.edges)
        if not np.allclose(widths,widths[0],rtol=1e-10,atol=1e-14):raise ValueError('Uniform histogram bins required')
        self.width=float(widths[0]);self.heights=self.counts/(self.counts.sum()*self.width)
        self.cdf_edges=np.r_[0.,np.cumsum(self.counts)/self.counts.sum()]

    def evaluate(self,x,tau=None):
        """Exact piecewise-constant density and positive-exp convolution PDF/CDF.

        Mixture components are later normalized individually on the fit domain.
        No pseudocount, smoothing, density floor or error cut is applied.
        """
        values=np.asarray(x,float);idx=np.searchsorted(self.edges,values,side='right')-1
        inside=(idx>=0)&(idx<len(self.counts));safe=np.clip(idx,0,len(self.counts)-1)
        delta=np.clip(values-self.edges[safe],0,self.width)
        if tau is None:
            pdf=np.where(inside,self.heights[safe],0.)
            cdf=np.where(values<self.edges[0],0.,np.where(values>=self.edges[-1],1.,self.cdf_edges[safe]+self.heights[safe]*delta))
            return pdf,cdf
        tau=float(tau)
        if not np.isfinite(tau) or tau<=0:raise ValueError('Positive finite exponential scale required')
        one_minus=-np.expm1(-self.width/tau);decay=np.exp(-self.width/tau)
        # q at each edge solves q'= (R-q)/tau exactly within every bin.
        qedges=np.r_[0.,lfilter([one_minus],[1.,-decay],self.heights)]
        bin_integrals=self.heights*self.width+(qedges[:-1]-self.heights)*tau*one_minus
        cedges=np.r_[0.,np.cumsum(bin_integrals)]
        od=-np.expm1(-delta/tau)
        pdf=qedges[safe]*np.exp(-delta/tau)+self.heights[safe]*od
        cdf=cedges[safe]+self.heights[safe]*delta+(qedges[safe]-self.heights[safe])*tau*od
        right=values>=self.edges[-1]
        excess=np.maximum(values-self.edges[-1],0.)
        pdf=np.where(right,qedges[-1]*np.exp(-excess/tau),np.where(values<self.edges[0],0.,pdf))
        cdf=np.where(right,cedges[-1]+qedges[-1]*tau*(-np.expm1(-excess/tau)),np.where(values<self.edges[0],0.,cdf))
        return np.maximum(pdf,0.),np.clip(cdf,0.,1.)

    def normalized(self,x,domain,tau=None):
        pdf,cdf=self.evaluate(x,tau);bounds=self.evaluate(np.asarray(domain),tau)[1]
        z=float(bounds[1]-bounds[0])
        if not z>0:raise ValueError('Response has no probability in fit domain')
        return pdf/z,(cdf-bounds[0])/z,z


def decode(theta,n,tau_limits):
    """Ordered exponential scales from positive simplex spacings; no label switch."""
    low,high=tau_limits
    spacing=softmax(np.r_[theta[:n],0.])
    tau=low+(high-low)*np.cumsum(spacing)[:-1]
    weights=softmax(np.r_[0.,theta[n:]])
    return tau,weights


def encode(taus,weights,tau_limits):
    low,high=tau_limits;fraction=(np.asarray(taus)-low)/(high-low)
    spacing=np.diff(np.r_[0.,fraction,1.])
    return np.r_[np.log(spacing[:-1]/spacing[-1]),np.log(np.asarray(weights)[1:]/weights[0])]


def observed_covariance(objective,theta,bounds):
    x=np.asarray(theta,float);step=np.maximum(2e-4,np.abs(x)*1e-4);n=len(x)
    if any(x[i]-step[i]<=a or x[i]+step[i]>=b for i,(a,b) in enumerate(bounds)):
        return None,'optimizer_parameter_at_bound',None
    h=np.zeros((n,n));f0=objective(x)
    for i in range(n):
        ei=np.zeros(n);ei[i]=step[i]
        h[i,i]=(objective(x+ei)-2*f0+objective(x-ei))/step[i]**2
        for j in range(i):
            ej=np.zeros(n);ej[j]=step[j]
            h[i,j]=h[j,i]=(objective(x+ei+ej)-objective(x+ei-ej)-objective(x-ei+ej)+objective(x-ei-ej))/(4*step[i]*step[j])
    eigen=np.linalg.eigvalsh(h)
    if not np.isfinite(h).all() or eigen.min()<=0:return None,'nonpositive_observed_hessian',eigen.tolist()
    if eigen.max()/eigen.min()>1e10:return None,'ill_conditioned_observed_hessian',eigen.tolist()
    return np.linalg.inv(h),'positive_definite',eigen.tolist()


def fit_tail_model(values,response,n_tails,domain=(-.05,.50),tau_limits=(.0005,.30),bins=110):
    """Unweighted conditional mixture; extended total yield has analytic MLE Nobs."""
    x=np.asarray(values,float)
    if x.ndim!=1 or len(x)<100 or not np.isfinite(x).all() or np.any(x<domain[0]) or np.any(x>domain[1]):
        raise ValueError('At least100 finite rows already within declared domain required')
    if n_tails not in (1,2,3):raise ValueError('Use one,two,three exponentials')
    prompt=response.normalized(x,domain)[0]
    def density(theta):
        taus,weights=decode(theta,n_tails,tau_limits)
        components=[prompt]+[response.normalized(x,domain,tau)[0] for tau in taus]
        return np.asarray(components).T@weights
    def objective(theta):
        pdf=density(theta)
        return float(-np.log(pdf).sum()) if np.isfinite(pdf).all() and np.all(pdf>0) else 1.e100
    starts={1:([.015],[.06],[.18]),2:([.01,.08],[.025,.18],[.07,.26]),
            3:([.006,.035,.14],[.015,.08,.24],[.04,.14,.28])}[n_tails]
    bounds=[(-8.,8.)]*n_tails+[(-12.,12.)]*n_tails
    attempts=[]
    for index,taus in enumerate(starts):
        prompt_fraction=(.75,.50,.25)[index]
        weights=np.r_[prompt_fraction,np.repeat((1-prompt_fraction)/n_tails,n_tails)]
        initial=encode(taus,weights,tau_limits)
        fit=minimize(objective,initial,method='L-BFGS-B',bounds=bounds,
                     options={'maxiter':1800,'ftol':1e-11,'gtol':2e-5,'maxls':35})
        attempts.append(fit)
    fit=min(attempts,key=lambda result:result.fun);theta=np.asarray(fit.x);taus,weights=decode(theta,n_tails,tau_limits)
    cov,cov_status,eigen=observed_covariance(objective,theta,bounds)
    physical=np.r_[taus,weights];physical_cov=None;physical_corr=None;errors=None
    if cov is not None:
        jac=np.zeros((len(physical),len(theta)));delta=1e-5
        for i in range(len(theta)):
            unit=np.zeros(len(theta));unit[i]=delta
            a,b=decode(theta+unit,n_tails,tau_limits);c,d=decode(theta-unit,n_tails,tau_limits)
            jac[:,i]=(np.r_[a,b]-np.r_[c,d])/(2*delta)
        physical_cov=jac@cov@jac.T;errors=np.sqrt(np.maximum(0,np.diag(physical_cov)))
        denom=errors[:,None]*errors[None,:]
        physical_corr=np.divide(physical_cov,denom,out=np.zeros_like(physical_cov),where=denom>0)
    edges=np.linspace(*domain,bins+1)
    cdfs=[response.normalized(edges,domain)[1]]+[response.normalized(edges,domain,tau)[1] for tau in taus]
    probabilities=np.maximum(np.diff(np.asarray(cdfs),axis=1),0.)
    expected_components=len(x)*weights[:,None]*probabilities;expected=expected_components.sum(axis=0)
    observed=np.histogram(x,edges)[0];good=expected>=5
    pearson=float(np.sum((observed[good]-expected[good])**2/expected[good]))
    ndf=int(good.sum()-1-2*n_tails)
    populated=observed>0
    if np.all(expected[populated]>0):
        terms=expected.copy();terms[populated]=observed[populated]*np.log(observed[populated]/expected[populated])-observed[populated]+expected[populated]
        deviance=2*float(terms.sum())
    else:deviance=None
    boundary=bool(any(abs(theta[i]-a)<.01 or abs(theta[i]-b)<.01 for i,(a,b) in enumerate(bounds)) or np.min(weights)<1e-4 or np.min(np.diff(np.r_[tau_limits[0],taus,tau_limits[1]]))<.01*(tau_limits[1]-tau_limits[0]))
    accepted=bool(fit.success and cov is not None and not boundary and np.isfinite(fit.fun) and fit.fun<1e99)
    return {'n_exponentials':n_tails,'domain_cm':list(domain),'tau_limits_cm':list(tau_limits),
            'counts':{'observed':len(x),'analytic_extended_total_yield':len(x),'poisson_total_error':float(np.sqrt(len(x)))},
            'fit':{'optimizer':'scipy L-BFGS-B; three predeclared starts','success':bool(fit.success),'status':int(fit.status),
                   'message':str(fit.message),'shape_nll':float(fit.fun),'extended_nll_without_constant':float(fit.fun)+len(x)-len(x)*np.log(len(x)),
                   'free_shape_parameters':2*n_tails,'extended_parameters_including_total':2*n_tails+1,
                   'aic_shape':float(2*(2*n_tails)+2*fit.fun),'bic_shape':float(2*n_tails*np.log(len(x))+2*fit.fun),
                   'at_or_near_boundary':boundary,'identifiable_numerical_fit':accepted,
                   'boundary_definition':'optimizer within.01 of bound, weight<1e-4, or ordered tau gap/boundary distance<1% of allowed tau span',
                   'wald_error_caution':bool(boundary or cov is None),
                   'attempts':[{'success':bool(a.success),'status':int(a.status),'shape_nll':float(a.fun),'theta':a.x.tolist(),'message':str(a.message)} for a in attempts]},
            'taus_cm':taus.tolist(),'component_weights_in_fit_domain':weights.tolist(),'parameter_order':[f'tau{i+1}_cm' for i in range(n_tails)]+['reference_weight']+[f'tail{i+1}_weight' for i in range(n_tails)],
            'errors':None if errors is None else errors.tolist(),'physical_covariance':None if physical_cov is None else physical_cov.tolist(),
            'physical_correlation':None if physical_corr is None else physical_corr.tolist(),'optimizer_covariance':None if cov is None else cov.tolist(),
            'covariance_status':cov_status,'hessian_eigenvalues':eigen,'physical_covariance_note':'simplex weights sum to1 so physical covariance is singular by construction; independent optimizer covariance is tested; Wald errors near bounds unreliable',
            'gof':{'pearson_chi2':pearson,'ndf':ndf,'pearson_pvalue':float(chi2.sf(pearson,ndf)) if ndf>0 else None,
                   'deviance_all_bins':deviance,'excluded_pearson_low_expected_bins':int((~good).sum()),'note':'expected>=5 Pearson; fixed-MC conditional PDF; no template uncertainty'},
            'binned':{'edges_cm':edges.tolist(),'observed':observed.tolist(),'expected':expected.tolist(),'expected_components':expected_components.tolist()},
            'physics_inference_accepted':False,'interpretation':'reference MC assumed prompt-like; fitted tails are excess-shape components in raw mass-window data, not physical nonprompt fractions'}


def load_selected(path):
    import uproot
    branches=list(MASS_BRANCHES)+['sel_Phi_ctau','sel_Phi_ctauErr']
    with uproot.open(path,handler=uproot.source.file.MultithreadedFileSource,num_workers=1) as root:
        tree=root['selected'];arrays=tree.arrays(branches,library='np')
        if any(np.asarray(a).ndim!=1 for a in arrays.values()):raise ValueError('Scalar selected rows required')
        metadata={'path':str(Path(path).resolve()),'tree':'selected','entries':int(tree.num_entries),'branches':branches,'bytes':Path(path).stat().st_size}
    return arrays,metadata


def make_response(arrays,support=(-1.,1.),width=.001):
    values=np.asarray(arrays['sel_Phi_ctau'],float);finite=valid(values)
    edges=np.linspace(support[0],support[1],int(round((support[1]-support[0])/width))+1)
    counts=np.histogram(values[finite],edges)[0]
    audit={'input_rows':len(values),'invalid_or_sentinel':int((~finite).sum()),'finite_negative_rows':int(np.count_nonzero(finite&(values<0))),
           'below_template_support':int(np.count_nonzero(finite&(values<support[0]))),'above_template_support':int(np.count_nonzero(finite&(values>support[1]))),
           'inside_template_support':int(counts.sum()),'template_support_cm':list(support),'bin_width_cm':width,
           'ctau_error_invalid_nonpositive_rows_audit_only':int(np.count_nonzero(~np.isfinite(arrays['sel_Phi_ctauErr'])|(arrays['sel_Phi_ctauErr']<=0))),
           'selection':'all existing selected MC rows, no extra mass/lifetime/error cut; template support only defines conditional response',
           'template_origin':'prompt-like reference ASSUMPTION; selected matched MC not certified prompt; stored heavy-flavour origin unresolved',
           'uncertainty':'MC histogram fixed; statistical shape uncertainty and ancestry uncertainty not propagated'}
    return EmpiricalResponse(edges,counts),audit


def select_data(arrays,domain):
    total=len(arrays['sel_Phi_ctau']);mass=np.ones(total,bool)
    for branch,limits in zip(MASS_BRANCHES,((2.9,3.3),(2.9,3.3),(.99,1.07))):
        values=np.asarray(arrays[branch],float);mass &= np.isfinite(values)&(values>=limits[0])&(values<=limits[1])
    phi=np.asarray(arrays['sel_Phi_mass']);window=mass&(phi>=1.01)&(phi<=1.03)
    ctau=np.asarray(arrays['sel_Phi_ctau'],float);finite=window&valid(ctau);inside=finite&(ctau>=domain[0])&(ctau<=domain[1])
    error=np.asarray(arrays['sel_Phi_ctauErr'],float)
    return ctau[inside],{'input_rows':total,'all_three_mass_domain_rows':int(mass.sum()),'phi_signal_mass_window_rows':int(window.sum()),
                        'invalid_or_sentinel_ctau_in_mass_window':int(np.count_nonzero(window&~valid(ctau))),
                        'below_fit_domain':int(np.count_nonzero(finite&(ctau<domain[0]))),'above_fit_domain':int(np.count_nonzero(finite&(ctau>domain[1]))),
                        'fit_rows':int(inside.sum()),'negative_fit_rows':int(np.count_nonzero(inside&(ctau<0))),
                        'invalid_nonpositive_errors_in_fit_audit_only':int(np.count_nonzero(inside&(~np.isfinite(error)|(error<=0)))),
                        'phi_mass_window_GeV':[1.01,1.03],'all_mass_windows_GeV':[[2.9,3.3],[2.9,3.3],[.99,1.07]],
                        'interpretation':'raw unweighted mass-window mixture; fake resonance background not subtracted',
                        'ctau_error_selection':False,'lifetime_rescale':False}


def plots(output,response,arrays_mc,arrays_data,results):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import mplhep as hep
    hep.style.use(hep.style.CMS)
    fig,axes=plt.subplots(1,2,figsize=(14,5.5))
    for ax,values,label,is_data in [(axes[0],arrays_mc['sel_Phi_ctau'],'Reference MC (origin assumption)',False),(axes[1],arrays_data['sel_Phi_ctau'],'All selected data',True)]:
        values=np.asarray(values,float);ax.hist(values[valid(values)],bins=np.linspace(-.15,.6,151),histtype='step',label=label)
        ax.set_yscale('log');ax.set_xlabel(r'Stored signed $c\tau_\phi$ [cm]');ax.set_ylabel('Raw candidates / bin');ax.legend(fontsize=10)
        hep.cms.label('Work In Progress',ax=ax,data=is_data,loc=0,rlabel='')
    fig.subplots_adjust(left=.08,right=.98,bottom=.18,top=.84,wspace=.28);fig.savefig(output/'raw_mc_data_counts.png');plt.close(fig)
    for result in results:
        b=result['binned'];edges=np.asarray(b['edges_cm']);centers=(edges[1:]+edges[:-1])/2
        observed=np.asarray(b['observed']);expected=np.asarray(b['expected']);components=np.asarray(b['expected_components'])
        fig,(ax,residual)=plt.subplots(2,1,figsize=(10,8),sharex=True,gridspec_kw={'height_ratios':[3,1]})
        ax.errorbar(centers,observed,yerr=np.sqrt(observed),fmt='o',ms=3,color='black',label='Data mass window (raw mixture)')
        ax.stairs(expected,edges,label=f"Reference + {result['n_exponentials']} exponential tails")
        for i,component in enumerate(components):ax.stairs(component,edges,ls='--',lw=.8,label='Reference' if i==0 else f'Tail {i}')
        ax.set_yscale('log');ax.set_ylim(bottom=.2);ax.set_ylabel('Candidates / bin');ax.legend(fontsize=10)
        hep.cms.label('Work In Progress',ax=ax,data=True,loc=0,rlabel='')
        residual.axhline(0,color='gray');residual.plot(centers,np.divide(observed-expected,np.sqrt(expected),out=np.zeros_like(expected),where=expected>0),'o',ms=3)
        residual.set_ylabel('Pearson residual',fontsize=12);residual.set_xlabel(r'Stored signed $c\tau_\phi$ [cm]')
        fig.subplots_adjust(left=.15,right=.97,bottom=.12,top=.87,hspace=.08);fig.savefig(output/f"tail_model_{result['n_exponentials']}.png");plt.close(fig)


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data-input',type=Path,default=Path('/home/storage29/users/chiwang/JpsiJpsiPhi/analysis/Efficiency/jjp_data_selected.root'))
    parser.add_argument('--mc-input',type=Path,required=True)
    parser.add_argument('--alternative-mc-input',type=Path)
    parser.add_argument('--output-dir',type=Path,required=True)
    parser.add_argument('--ctau-domain',nargs=2,type=float,default=[-.05,.50])
    args=parse_options(parser, argv)
    if args.output_dir.exists():raise FileExistsError('Use a fresh trial directory')
    domain=tuple(args.ctau_domain)
    if not np.isfinite(domain).all() or not domain[0]<0<domain[1]:raise ValueError('Declare a finite signed ctau range')
    mc,mc_source=load_selected(args.mc_input);data,data_source=load_selected(args.data_input)
    response,template_audit=make_response(mc);values,selection=select_data(data,domain)
    args.output_dir.mkdir(parents=True)
    np.savez(args.output_dir/'empirical_reference.npz',edges_cm=response.edges,raw_counts=response.counts)
    results=[]
    for tails in (1,2,3):
        result=fit_tail_model(values,response,tails,domain)
        results.append(result)
        (args.output_dir/f'fit_{tails}_exponentials.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    alternative=None
    if args.alternative_mc_input:
        alt,source=load_selected(args.alternative_mc_input);r,audit=make_response(alt)
        alternative={'source':source,'template_audit':audit,'one_exponential':fit_tail_model(values,r,1,domain)}
        (args.output_dir/'alternative_reference.json').write_text(json.dumps(alternative,indent=2,allow_nan=False)+'\n')
    summary={'schema_version':1,'data_source':data_source,'mc_source':mc_source,'selection':selection,'template_audit':template_audit,
             'model':'individually finite-domain normalized R and causal R convolutions with 1/2/3 positive exponentials; nonnegative simplex weights and ordered tau',
             'template_support':'piecewise-constant empirical histogram [-1,1]cm,width.001cm; no pseudocount or smoothing',
             'fraction_convention':'weights within declared data fit domain; not physical production fractions',
             'nominal_mc_origin_assumption':'MC reference assumed prompt-like for trial only; actual ancestry not certified',
             'normalization':'raw histograms preserved; density normalization required internally for unweighted likelihood',
             'errors':'inverse observed ordinary-NLL Hessian; fixed template statistical/systematic uncertainties omitted',
             'comparison':[{'tails':r['n_exponentials'],'fit':r['fit'],'gof':r['gof'],'taus_cm':r['taus_cm'],'weights':r['component_weights_in_fit_domain'],'covariance_status':r['covariance_status']} for r in results],
             'alternative_reference':alternative,'physics_inference_accepted':False,'command':sys.argv}
    (args.output_dir/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    plots(args.output_dir,response,mc,data,results)
    print(json.dumps({'output':str(args.output_dir),'data_rows':len(values),'fits':[{'tails':r['n_exponentials'],'success':r['fit']['success'],'identifiable':r['fit']['identifiable_numerical_fit'],'nll':r['fit']['shape_nll'],'covariance':r['covariance_status']} for r in results],'physics_inference_accepted':False}))
    return 0 if all(r['fit']['identifiable_numerical_fit'] for r in results) else 2


if __name__=='__main__':raise SystemExit(main())
