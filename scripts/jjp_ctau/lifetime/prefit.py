#!/usr/bin/env python3
"""Explicit-control, finite-domain ctau prefits in the original producer cm units.

No sample discovery, truth inference, efficiency correction, or sWeight is used.
JSON manifests provide independent controls; partial calibrations stay partial.
"""
from __future__ import annotations
import argparse
from scripts.jjp_ctau.config import parse_options
import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from scipy.stats import norm, exponnorm, chi2, kstest

SENTINELS = (-999.,999.,-9999.,9999.,-99999.,99999.,-999999.,999999.)
OBJECTS = ('jpsi1', 'jpsi2', 'phi')
ROLES = ('prompt', 'nonprompt', 'genuine_comb', 'fake')


def sideband_mask(masses, axis, intervals, signal_windows):
    """One object's mass sidebands with BOTH opposite objects in signal windows.

    This defines a contaminated background proxy, never a pure-fake truth label.
    Windows and sidebands use inclusive boundaries and must not overlap on axis.
    """
    a = np.asarray(masses, float)
    if a.ndim != 2 or a.shape[1] != 3 or axis not in (0, 1, 2):
        raise ValueError('Expected masses(n,3) and sideband axis 0,1,2')
    if len(signal_windows) != 3 or not intervals:
        raise ValueError('Three explicit signal windows and nonempty sidebands required')
    windows = np.asarray(signal_windows, float)
    bands = np.asarray(intervals, float)
    if windows.shape != (3, 2) or bands.ndim != 2 or bands.shape[1] != 2:
        raise ValueError('Mass windows must contain low/high pairs')
    if not np.isfinite(windows).all() or not np.isfinite(bands).all() or np.any(windows[:,0] >= windows[:,1]) or np.any(bands[:,0] >= bands[:,1]):
        raise ValueError('Mass windows must be finite and increasing')
    if np.any((bands[:,0] <= windows[axis,1]) & (bands[:,1] >= windows[axis,0])):
        raise ValueError('Sideband intervals overlap the signal window')
    mask = np.isfinite(a).all(axis=1)
    for j in range(3):
        if j != axis:
            mask &= (a[:,j] >= windows[j,0]) & (a[:,j] <= windows[j,1])
    in_sideband = np.zeros(len(a), bool)
    for lo, hi in bands:
        in_sideband |= (a[:,axis] >= lo) & (a[:,axis] <= hi)
    return mask & in_sideband


def _shapes(model, p, x):
    """Return untruncated density and CDF; x/p use dimensionless fit coordinates."""
    mean, sigma = p[:2]
    gpdf, gcdf = norm.pdf(x, mean, sigma), norm.cdf(x, mean, sigma)
    if model == 'gaussian':
        return gpdf, gcdf
    if model == 'double_gaussian':
        sigma2, f = p[2:]
        return f*gpdf+(1-f)*norm.pdf(x,mean,sigma2), f*gcdf+(1-f)*norm.cdf(x,mean,sigma2)
    if model == 'nonprompt':
        tau = p[2]
        ep,ec = exponnorm.pdf(x,tau/sigma,loc=mean,scale=sigma), exponnorm.cdf(x,tau/sigma,loc=mean,scale=sigma)
        if len(p) == 5:
            sigma2,fraction = p[3:]; return fraction*ep+(1-fraction)*exponnorm.pdf(x,tau/sigma2,loc=mean,scale=sigma2), fraction*ec+(1-fraction)*exponnorm.cdf(x,tau/sigma2,loc=mean,scale=sigma2)
        return ep,ec
    if model == 'prompt_nonprompt':
        tau, f = p[2:]
        ep, ec = _shapes('nonprompt', p[:3], x)
        return f*gpdf+(1-f)*ep, f*gcdf+(1-f)*ec
    if model == 'fake_bilateral':
        tau, f = p[2:]
        ep, ec = _shapes('nonprompt', p[:3], x)
        # Reflection of a positive exGaussian about the common mean.
        reflected = 2*mean-np.asarray(x)
        npdf = exponnorm.pdf(reflected,tau/sigma,loc=mean,scale=sigma)
        ncdf = 1-exponnorm.cdf(reflected,tau/sigma,loc=mean,scale=sigma)
        return f*ep+(1-f)*npdf, f*ec+(1-f)*ncdf
    raise ValueError(f'Unknown ctau model: {model}')


def _logpdf(model, p, x):
    mean, sigma = p[:2]
    g = norm.logpdf(x, mean, sigma)
    if model == 'gaussian': return g
    if model == 'double_gaussian':
        return np.logaddexp(np.log(p[3])+g, np.log1p(-p[3])+norm.logpdf(x,mean,p[2]))
    ep = exponnorm.logpdf(x,p[2]/sigma,loc=mean,scale=sigma)
    if model == 'nonprompt':
        if len(p)==5: return np.logaddexp(np.log(p[4])+ep,np.log1p(-p[4])+exponnorm.logpdf(x,p[2]/p[3],loc=mean,scale=p[3]))
        return ep
    if model == 'prompt_nonprompt': return np.logaddexp(np.log(p[3])+g,np.log1p(-p[3])+ep)
    if model == 'fake_bilateral':
        neg = exponnorm.logpdf(2*mean-np.asarray(x),p[2]/sigma,loc=mean,scale=sigma)
        return np.logaddexp(np.log(p[3])+ep,np.log1p(-p[3])+neg)
    raise ValueError('Unknown model')


def _normalized_model(model,p,x,lo=-.5,hi=.5):
    """CDF/PDF/logPDF with RooAddPdf finite-domain component fractions."""
    mean,sigma=p[:2]
    if model in ('gaussian','nonprompt') and (model!='nonprompt' or len(p)==3):
        pdf,cdf=_shapes(model,p,x); endpoints=_shapes(model,p,np.array([lo,hi]))[1]
        z=endpoints[1]-endpoints[0]
        if not z>0: return np.zeros_like(np.asarray(x)),np.zeros_like(np.asarray(x)),np.full_like(np.asarray(x),-np.inf)
        return pdf/z,(cdf-endpoints[0])/z,_logpdf(model,p,x)-np.log(z)
    if model=='double_gaussian':
        a=_normalized_model('gaussian',p[:2],x,lo,hi)
        b=_normalized_model('gaussian',[mean,p[2]],x,lo,hi); f=p[3]
    elif model=='nonprompt':
        a=_normalized_model('nonprompt',p[:3],x,lo,hi)
        b=_normalized_model('nonprompt',[mean,p[3],p[2]],x,lo,hi); f=p[4]
    elif model=='prompt_nonprompt':
        a=_normalized_model('gaussian',p[:2],x,lo,hi)
        b=_normalized_model('nonprompt',p[:3],x,lo,hi); f=p[3]
    elif model=='fake_bilateral':
        a=_normalized_model('nonprompt',p[:3],x,lo,hi)
        reflected=_normalized_model('nonprompt',p[:3],2*mean-np.asarray(x),2*mean-hi,2*mean-lo)
        b=(reflected[0],1-reflected[1],reflected[2]); f=p[3]
    else: raise ValueError('Unknown normalized model')
    return f*a[0]+(1-f)*b[0],f*a[1]+(1-f)*b[1],np.logaddexp(np.log(f)+a[2],np.log1p(-f)+b[2])


def _hessian(fun, p, bounds):
    """Central finite-difference observed Hessian; flag boundary/nonpositive cases."""
    p = np.asarray(p, float)
    step = np.maximum(1.e-5, np.abs(p)*1.e-4)
    if any(p[i]-step[i] <= lo or p[i]+step[i] >= hi for i,(lo,hi) in enumerate(bounds)):
        return None, 'parameter_at_boundary'
    h = np.zeros((len(p),len(p)))
    f0 = fun(p)
    for i in range(len(p)):
        ei = np.zeros(len(p)); ei[i] = step[i]
        h[i,i] = (fun(p+ei)-2*f0+fun(p-ei))/step[i]**2
        for j in range(i):
            ej = np.zeros(len(p)); ej[j] = step[j]
            h[i,j] = h[j,i] = (fun(p+ei+ej)-fun(p+ei-ej)-fun(p-ei+ej)+fun(p-ei-ej))/(4*step[i]*step[j])
    if not np.isfinite(h).all() or np.linalg.eigvalsh(h).min() <= 0:
        return None, 'nonpositive_observed_hessian'
    return np.linalg.inv(h), 'positive_definite'


def fit_ctau_prefit(values, *, object_name, role, model, domain, provenance,
                    synthetic=False, bins=30, errors=None, fixed_resolution=None):
    """Fit an explicit independent control, returning JSON-safe audit and calibration.

    provenance must state source, selection, control_type and truth_basis.
    control_type is prompt_mc, nonprompt_control, sideband_proxy or exploratory.
    independently_verified is an explicit upstream assertion, not inferred here.
    Invalid/sentinel values and out-of-domain rows are counted and excluded.
    errors are audited only; this absolute-cm fit does not condition on ctauErr.
    """
    if object_name not in OBJECTS or role not in ROLES:
        raise ValueError('Unknown lifetime object or role')
    expected = {'prompt':('gaussian','double_gaussian'), 'nonprompt':('nonprompt',),
                'genuine_comb':('prompt_nonprompt',), 'fake':('nonprompt','fake_bilateral')}
    if model not in expected[role]:
        raise ValueError(f'Model {model} is incompatible with role {role}')
    prov = dict(provenance)
    if any(not prov.get(k) for k in ('source','selection','control_type','truth_basis')):
        raise ValueError('Explicit source, selection, control_type and truth_basis are required')
    if prov['control_type'] not in ('prompt_mc','nonprompt_control','sideband_proxy','exploratory'):
        raise ValueError('Unknown control_type')
    if prov['control_type'] == 'sideband_proxy' and role != 'fake':
        raise ValueError('Sidebands support fake-background exploratory proxies only')
    if prov['control_type'] == 'prompt_mc' and role != 'prompt':
        raise ValueError('prompt_mc only calibrates the prompt role')
    if prov['control_type'] == 'nonprompt_control' and role != 'nonprompt':
        raise ValueError('nonprompt_control only calibrates the nonprompt role')
    if not isinstance(synthetic, bool) or not isinstance(prov.get('independently_verified',False),bool):
        raise ValueError('synthetic/independently_verified must be explicit booleans')
    limits = np.asarray(domain,float)
    if limits.shape != (2,) or not np.isfinite(limits).all() or limits[0] >= limits[1]:
        raise ValueError('Finite increasing ctau domain required')
    raw = np.asarray(values,float)
    if raw.ndim != 1:
        raise ValueError('Scalar ctau rows required')
    finite = np.isfinite(raw) & ~np.isin(raw,SENTINELS)
    inside = finite & (raw >= limits[0]) & (raw <= limits[1])
    x_cm = raw[inside]
    if len(x_cm) < 30 or not 5 <= bins <= 200:
        raise ValueError('At least 30 usable control rows and 5..200 GOF bins required')
    span = float(limits[1]-limits[0]); center = float(np.mean(limits))
    x = (x_cm-center)/span
    mean = float(np.clip(np.median(x),-.4,.4)); sd = float(np.clip(np.std(x),.01,.3))
    names = ['mean','sigma']; init = [mean,sd]; bounds = [(-1.,1.),(1.e-5,2.)]
    if model == 'double_gaussian':
        names += ['sigma2','fraction']; init = [mean,max(sd*.6,.005),sd*1.4,.7]; bounds += [(1.e-5,2.),(.001,.999)]
    elif model in ('nonprompt','prompt_nonprompt','fake_bilateral'):
        names += ['tau']; init += [sd]; bounds += [(1.e-5,5.)]
        if model != 'nonprompt':
            names += ['fraction' if model=='prompt_nonprompt' else 'positive_fraction']; init += [.5]; bounds += [(.001,.999)]
    def objective(p):
        logpdf = _normalized_model(model,p,x)[2]
        if not np.isfinite(logpdf).all():
            return 1.e100
        return float(-logpdf.sum())
    fixed = {}
    if fixed_resolution is not None:
        if role != 'nonprompt' or model != 'nonprompt':
            raise ValueError('Fixed shared resolution is supported for nonprompt controls only')
        if not fixed_resolution.get('provenance'):
            raise ValueError('Shared resolution requires explicit independent calibration provenance')
        m, sig = float(fixed_resolution['mean']),float(fixed_resolution['sigma'])
        if not np.isfinite([m,sig]).all() or sig <= 0:
            raise ValueError('Invalid fixed shared Gaussian resolution')
        fixed = {0:(m-center)/span,1:sig/span}
        if ('sigma2' in fixed_resolution) != ('fraction' in fixed_resolution):
            raise ValueError('DoubleGaussian fixed resolution requires sigma2 and fraction together')
        if 'sigma2' in fixed_resolution:
            sig2, frac = float(fixed_resolution['sigma2']),float(fixed_resolution['fraction'])
            if not np.isfinite([sig2,frac]).all() or sig2<=0 or not 0<frac<1:
                raise ValueError('Invalid shared doubleGaussian resolution')
            names += ['sigma2','fraction']; init += [sig2/span,frac]; bounds += [(1.e-5,2.),(.00001,.99999)]
            fixed.update({3:sig2/span,4:frac})
        for i,value in fixed.items():
            if not bounds[i][0] < value < bounds[i][1]:
                raise ValueError('Shared resolution is outside control bounds')
            init[i] = value
    free = [i for i in range(len(init)) if i not in fixed]
    def expand(q):
        full = np.array(init,float); full[free] = q
        return full
    def free_objective(q): return objective(expand(q))
    attempts = []
    for factor in (1.,.5,1.5):
        start = np.array(init,float); start[1 if 1 in free else 2] *= factor
        bounded = [bounds[i] for i in free]
        coarse = minimize(free_objective,start[free],method='Powell',bounds=bounded,
                          options={'maxiter':1000,'ftol':1.e-10,'xtol':1.e-7})
        fit = minimize(free_objective,coarse.x,method='L-BFGS-B',bounds=bounded,
                       options={'maxiter':3000,'ftol':1.e-12,'gtol':1.e-6})
        attempts.extend([coarse,fit])
    fit = min(attempts,key=lambda f:float(f.fun))
    p = expand(fit.x)
    free_cov, cov_status = _hessian(free_objective,fit.x,[bounds[i] for i in free])
    cov = None if free_cov is None else np.zeros((len(p),len(p)))
    if cov is not None: cov[np.ix_(free,free)] = free_cov
    if model == 'double_gaussian' and p[1] > p[2]:
        # Canonical narrow-core ordering, including the covariance Jacobian.
        p[1],p[2],p[3] = p[2],p[1],1-p[3]
        if cov is not None:
            j = np.eye(4)[[0,2,1,3]]; j[3,3] = -1
            cov = j@cov@j.T
    physical = p.copy(); scale = np.ones(len(p))
    for i,name in enumerate(names):
        if name not in ('fraction','positive_fraction'):
            scale[i] = span; physical[i] *= span
            if name == 'mean': physical[i] += center
    if cov is not None:
        cov = cov*scale[:,None]*scale[None,:]
        err = np.sqrt(np.diag(cov)); corr = np.divide(cov,err[:,None]*err[None,:],out=np.zeros_like(cov),where=(err[:,None]*err[None,:])>0)
    else:
        err = None; corr = None
    edges = np.linspace(-.5,.5,bins+1)
    cdf = _normalized_model(model,p,edges)[1]
    observed = np.histogram(x,edges)[0]; expected_counts = len(x)*np.diff(cdf)
    good = expected_counts >= 5
    statistic = float(np.sum((observed[good]-expected_counts[good])**2/expected_counts[good]))
    ndf = int(np.count_nonzero(good)-1-len(free))
    def truncated_cdf(v):
        return np.clip(_normalized_model(model,p,np.asarray(v))[1],0,1)
    ks = kstest(x,truncated_cdf)
    parameters = {name:{'value':float(physical[i]),'error':None if err is None else float(err[i])} for i,name in enumerate(names)}
    production_ready = False # Numerical prefit and upstream assertion cannot establish physics validation.
    audit = {'input_rows':len(raw),'invalid_or_sentinel':int(np.count_nonzero(~finite)),
             'outside_domain':int(np.count_nonzero(finite & ~inside)),'fit_rows':len(x),
             'negative_ctau_rows':int(np.count_nonzero(x_cm<0)),'negative_ctau_fraction':float(np.mean(x_cm<0))}
    if errors is not None:
        e = np.asarray(errors,float)
        if e.shape != raw.shape: raise ValueError('ctauErr shape must match ctau')
        audit['nonpositive_or_invalid_error_rows'] = int(np.count_nonzero(inside & (~np.isfinite(e)|(e<=0))))
        valid_error=inside & np.isfinite(e) & (e>0)
        audit['median_positive_ctau_error_cm']=float(np.median(e[valid_error])) if valid_error.any() else None
    return {'schema_version':1,'synthetic':synthetic,'object':object_name,'role':role,'model':model,
            'ctau_range':limits.tolist(),'units':'cm','fraction_convention':'mixture of individually finite-domain normalized components (RooAddPdf)','resolution_mode':'absolute_cm','parameters':parameters,
            'parameter_order':names,'covariance':None if cov is None else cov.tolist(),
            'correlation':None if corr is None else corr.tolist(),'covariance_status':cov_status,'fixed_resolution':fixed_resolution,
            'fit':{'success':bool(fit.success),'status':int(fit.status),'message':str(fit.message),
                   'nll':float(fit.fun)+len(x)*np.log(span),'attempts':len(attempts),
                   'attempt_results':[{'status':int(a.status),'success':bool(a.success),'nll':float(a.fun)+len(x)*np.log(span),'message':str(a.message)} for a in attempts]},
            'gof':{'pearson_chi2':statistic,'ndf':ndf,'pvalue':float(chi2.sf(statistic,ndf)) if ndf>0 else None,
                   'bins_with_expected_ge5':int(np.count_nonzero(good)),'excluded_low_expected_bins':int(np.count_nonzero(~good)),
                   'ks_statistic':float(ks.statistic),'ks_pvalue_uncalibrated':float(ks.pvalue),
                   'note':'KS fitted-parameter p-value is descriptive; Pearson excludes bins with expected<5.'},
            'binned_prediction':{'edges_cm':(edges*span+center).tolist(),'observed':observed.tolist(),'expected':expected_counts.tolist(),
                'pearson_residual':np.divide(observed-expected_counts,np.sqrt(expected_counts),out=np.zeros_like(expected_counts),where=expected_counts>0).tolist()},
            'counts':audit,'provenance':prov,'production_ready':production_ready,
            'interpretation':'independent control calibration' if production_ready else 'exploratory control/proxy prefit; not validated for production origin inference'}


def assemble_calibration(results):
    """Assemble only fitted roles; never supply missing calibration by default."""
    results = list(results)
    if not results: raise ValueError('No control prefits')
    domains = {tuple(r['ctau_range']) for r in results}
    if len(domains) != 1: raise ValueError('Control ctau domains must agree')
    synthetic = {r['synthetic'] for r in results}
    if len(synthetic) != 1: raise ValueError('Cannot mix synthetic and real controls')
    lifetime, specifications, seen = {}, {}, set()
    excluded_roles=[]
    prompt_models = {r['model'] for r in results if r['role']=='prompt'}
    if len(prompt_models)>1: raise ValueError('Joint calibration requires one prompt model family')
    for r in results:
        key = r['object'],r['role']
        if key in seen: raise ValueError('Duplicate object/role control; combine the control explicitly')
        seen.add(key)
        if not r['fit']['success'] or r['covariance_status']!='positive_definite':
            excluded_roles.append({'object':r['object'],'role':r['role'],'reason':'failed optimization or unidentifiable covariance'})
            continue
        fields = lifetime.setdefault(r['object'],{})
        for name,item in r['parameters'].items():
            if r['role']=='prompt': target = name
            elif r['role']=='nonprompt':
                if name!='tau' or not r.get('fixed_resolution'): continue # Unmatched-resolution tau is diagnostic only.
                shared = r['fixed_resolution']
                for field in ('mean','sigma','sigma2','fraction'):
                    if field in shared and field in fields and not np.isclose(shared[field],fields[field],rtol=1.e-8,atol=1.e-12):
                        raise ValueError('Nonprompt fixed resolution differs from assembled prompt calibration')
                target = name
            elif r['role']=='genuine_comb': target = 'comb_prompt_fraction' if name=='fraction' else 'comb_'+name
            else: target = 'fake_'+name
            fields[target] = item['value']
            specifications[r['object']+'_'+target] = {'value':item['value'],'error':item['error'],'fixed':True}
        if r['role']=='fake' and r['model']=='nonprompt':
            fields['fake_positive_fraction']=1. # The fitted model is exactly single-sided.
            specifications[r['object']+'_fake_positive_fraction']={'value':1.,'error':0.,'fixed':True}
    for r in results:
        if r['role']=='nonprompt' and r.get('fixed_resolution') and r['object'] in lifetime:
            fields=lifetime[r['object']]
            for field in ('mean','sigma','sigma2','fraction'):
                if field in fields and (field not in r['fixed_resolution'] or not np.isclose(r['fixed_resolution'][field],fields[field],rtol=1.e-8,atol=1.e-12)):
                    raise ValueError('Nonprompt fixed resolution differs from assembled prompt calibration')
    ready = False # Assembly never establishes complete independent role validation.
    return {'schema_version':1,'synthetic':next(iter(synthetic)), 'ctau_range':list(next(iter(domains))),
            'prompt_model':next(iter(prompt_models),'gaussian'),'lifetime':lifetime,'parameters':specifications,
            'role_results':results,'assembly_excluded_roles':excluded_roles,'provenance':{'controls':[r['provenance'] for r in results],
            'production_ready':ready,'normalization':'unweighted selected-control finite-domain density',
            'missing_roles':'absent fields intentionally remain absent; not a complete joint calibration',
            'uncertainty':'prefit errors recorded but fixed parameter errors are not propagated to joint fit',
            'resolution_transfer':'nonprompt tau exported only when fit with explicit fixed shared prompt resolution; otherwise diagnostic role artifact only'},
            'production_ready':ready}


def _read_control(control):
    path = Path(control['path']); branches = [control['ctau_branch']]
    for key in ('ctau_error_branch',):
        if control.get(key): branches.append(control[key])
    if control.get('sideband'): branches += control['sideband']['mass_branches']
    ordering=control.get('jpsi_order','stored')
    if ordering not in ('stored','pt'): raise ValueError('jpsi_order must be stored or pt')
    if ordering=='pt':
        ordering_branches=control.get('ordering_branches')
        if not ordering_branches or set(ordering_branches)!=set(('pt','ctau','ctau_error')) or any(len(v)!=2 for v in ordering_branches.values()):
            raise ValueError('pT ordering requires explicit two-slot pt/ctau/ctau_error branch lists')
        branches += [b for pair in ordering_branches.values() for b in pair]
    if path.suffix == '.parquet':
        import pandas as pd
        frame = pd.read_parquet(path,columns=list(dict.fromkeys(branches)))
        arrays = {k:frame[k].to_numpy() for k in branches}
    else:
        import uproot
        with uproot.open(path,handler=uproot.source.file.MultithreadedFileSource,num_workers=1) as root:
            arrays = root[control['tree']].arrays(list(dict.fromkeys(branches)),library='np')
    values = np.asarray(arrays[control['ctau_branch']],float)
    errors = None if not control.get('ctau_error_branch') else np.asarray(arrays[control['ctau_error_branch']],float)
    adapter_counts={'jpsi_order':ordering,'jpsi_swapped_rows':0}
    swap=None
    if ordering=='pt':
        pt1,pt2=[np.asarray(arrays[b],float) for b in ordering_branches['pt']]
        if not np.isfinite(pt1).all() or not np.isfinite(pt2).all(): raise ValueError('Nonfinite Jpsi ordering pT')
        swap=pt2>pt1; adapter_counts['jpsi_swapped_rows']=int(swap.sum())
        if control['object'] in ('jpsi1','jpsi2'):
            slot=0 if control['object']=='jpsi1' else 1
            ctau=np.column_stack([arrays[b] for b in ordering_branches['ctau']]); ctau[swap]=ctau[swap,::-1]
            ctauerr=np.column_stack([arrays[b] for b in ordering_branches['ctau_error']]); ctauerr[swap]=ctauerr[swap,::-1]
            values=ctau[:,slot]; errors=ctauerr[:,slot]
    if control.get('sideband'):
        sb = control['sideband']
        if control['provenance']['control_type'] != 'sideband_proxy':
            raise ValueError('A sideband selection must declare sideband_proxy provenance')
        masses = np.column_stack([arrays[k] for k in sb['mass_branches']])
        if swap is not None: masses[swap,:2]=masses[swap,:2][:,::-1]
        mask = sideband_mask(masses,sb['axis'],sb['intervals'],sb['signal_windows'])
        values = values[mask]
        if errors is not None: errors = errors[mask]
    adapter_counts['selected_control_rows']=len(values)
    return values,errors,adapter_counts


def plot_prefit(result,path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import mplhep as hep
    hep.style.use(hep.style.CMS)
    b=result['binned_prediction']; edges=np.asarray(b['edges_cm']); centers=(edges[1:]+edges[:-1])/2
    observed=np.asarray(b['observed']); expected=np.asarray(b['expected'])
    fig,(ax,ratio)=plt.subplots(2,1,figsize=(9,8),sharex=True,gridspec_kw={'height_ratios':[3,1]})
    ax.errorbar(centers,observed,yerr=np.sqrt(observed),fmt='o',color='black',ms=3,label='Unweighted control')
    ax.stairs(expected,edges,label=result['model']); ax.set_ylabel('Candidates / bin'); ax.legend(fontsize=11)
    hep.cms.label('Work In Progress',data=not result['synthetic'],ax=ax,loc=0)
    fig.text(.15,.94,result['object']+' '+result['role']+' exploratory prefit',fontsize=11)
    ratio.axhline(0,color='grey'); ratio.plot(centers,b['pearson_residual'],'o',ms=3)
    ratio.set_ylabel('Residual',fontsize=12); ratio.set_xlabel(r'Stored signed $c\tau$ [cm]')
    fig.subplots_adjust(left=.15,right=.97,bottom=.12,top=.88,hspace=.08)
    fig.savefig(path); plt.close(fig)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--manifest',type=Path,required=True,help='JSON with explicit controls list; each source is already selected scalar ROOT/parquet')
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--plot-dir',type=Path,help='Fresh directory for control histogram/PDF/residual PNGs')
    args = parse_options(p, argv)
    if args.output.exists(): raise FileExistsError('Refusing to overwrite prefit calibration')
    if args.plot_dir is not None and args.plot_dir.exists(): raise FileExistsError('Use a fresh prefit plot directory')
    manifest = json.loads(args.manifest.read_text())
    results = []
    for control in manifest['controls']:
        values,errors,adapter_counts = _read_control(control)
        prov = dict(control['provenance']); prov['source'] = str(Path(control['path']).resolve())
        prov['input_adapter'] = {k:control[k] for k in ('tree','ctau_branch','ctau_error_branch','sideband','jpsi_order','ordering_branches') if k in control}
        prov['adapter_counts']=adapter_counts
        results.append(fit_ctau_prefit(values,object_name=control['object'],role=control['role'],
            model=control['model'],domain=manifest['ctau_range'],provenance=prov,
            synthetic=manifest.get('synthetic',False),bins=manifest.get('bins',30),errors=errors,
            fixed_resolution=control.get('fixed_resolution')))
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(assemble_calibration(results),indent=2,allow_nan=False)+'\n')
    if args.plot_dir is not None:
        args.plot_dir.mkdir(parents=True)
        for r in results: plot_prefit(r,args.plot_dir/(r['object']+'_'+r['role']+'.png'))
    return 0 if all(r['fit']['success'] and r['covariance_status']=='positive_definite' for r in results) else 2

if __name__=='__main__': raise SystemExit(main())
