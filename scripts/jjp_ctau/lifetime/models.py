"""Finite-domain, bin-integrated lifetime models and covariance-aware fits.

All lengths are cm. Fractions and component counts refer to the supplied finite
fit domain. Double-G prompt resolution shares its mean and narrow core width
with the *single-Gaussian* nonprompt convolution. No MC shape enters data fits.
"""
from __future__ import annotations
import numpy as np
from scipy.optimize import least_squares, minimize
from scipy.stats import norm, exponnorm, chi2 as chi2_distribution

LIFETIME_MODELS = ('g_exp', 'g_2exp', 'dg_exp', 'dg_2exp')

def _prob(edges, distribution, domain):
    """Stable CDF differences: survival-function differences in the upper tail."""
    edges = np.asarray(edges, float)
    cdf, sf = distribution.cdf(edges), distribution.sf(edges)
    delta = np.where(cdf[:-1] > .5, sf[:-1] - sf[1:], np.diff(cdf))
    lo, hi = domain
    normalization = (distribution.sf(lo)-distribution.sf(hi) if distribution.cdf(lo)>.5
                     else distribution.cdf(hi)-distribution.cdf(lo))
    if not np.isfinite(normalization) or normalization <= 0:
        raise ValueError('Component has no finite probability in fit domain')
    return np.maximum(delta, 0.) / normalization

def integrate_model(edges, kind, params, domain=None):
    """Return unit-normalized finite-bin probabilities (not densities).

    params: mean, sigma; double Gaussian also sigma2>sigma,fcore. Lifetime
    models add fprompt,tau[,tau2>tau,fshort]. Optional norm is ignored here.
    Each mixture component is separately normalized over domain before mixing.
    """
    edges = np.asarray(edges, float)
    domain = tuple(domain or (edges[0], edges[-1]))
    if np.any(np.diff(edges)<=0) or edges[0]<domain[0] or edges[-1]>domain[1]:
        raise ValueError('Increasing edges must lie within fit domain')
    mu, sigma = params['mean'], params['sigma']
    if sigma <= 0: raise ValueError('sigma must be positive')
    prompt = _prob(edges, norm(loc=mu,scale=sigma),domain)
    if kind in ('double_gaussian','dg_exp','dg_2exp'):
        if params['sigma2'] <= sigma: raise ValueError('sigma2 must exceed sigma')
        prompt = params['fcore']*prompt+(1-params['fcore'])*_prob(edges,norm(loc=mu,scale=params['sigma2']),domain)
    if kind in ('gaussian','double_gaussian'): return prompt
    if kind not in LIFETIME_MODELS: raise ValueError(f'Unknown model {kind}')
    tau=params['tau']
    if tau<=0: raise ValueError('tau must be positive')
    nonprompt=_prob(edges,exponnorm(tau/sigma,loc=mu,scale=sigma),domain)
    if kind.endswith('2exp'):
        tau2=params['tau2']
        if tau2<=tau: raise ValueError('tau2 must exceed tau')
        nonprompt=params['fshort']*nonprompt+(1-params['fshort'])*_prob(edges,exponnorm(tau2/sigma,loc=mu,scale=sigma),domain)
    return params['fprompt']*prompt+(1-params['fprompt'])*nonprompt

def covariance_modes(covariance, relative_threshold=1e-10):
    covariance=np.asarray(covariance,float)
    if covariance.ndim!=2 or covariance.shape[0]!=covariance.shape[1] or not np.all(np.isfinite(covariance)):
        raise ValueError('Finite square covariance required')
    eigenvalues,eigenvectors=np.linalg.eigh((covariance+covariance.T)/2)
    threshold=max(float(np.max(np.abs(eigenvalues)))*relative_threshold,np.finfo(float).tiny)
    keep=eigenvalues>threshold
    whitening=(eigenvectors[:,keep]/np.sqrt(eigenvalues[keep])).T
    return whitening, {'rank':int(keep.sum()),'eigenvalues':eigenvalues.tolist(),'threshold':threshold,
        'discarded_nonpositive':int(np.sum(eigenvalues<=0)), 'discarded_small_positive':int(np.sum((eigenvalues>0)&~keep)),
        'condition_retained':float(eigenvalues[keep].max()/eigenvalues[keep].min()) if keep.any() else None,
        'material_negative_modes':int(np.sum(eigenvalues < -threshold))}

def _setup(kind,total,start_index=0):
    # Dimensionless optimizer coordinates, with physical bounds stated below.
    initial=[np.log(max(total,1)),.75,0.,np.log(.002*(1+.4*start_index))]
    lower=[np.log(.001),0.,-4.,np.log(.00005)]
    upper=[np.log(max(total*20,1000)),1.,4.,np.log(.05)]
    if kind.startswith('dg'):
        initial += [np.log(2.5+start_index),.8];lower += [np.log(1.001),0.];upper += [np.log(30.),1.]
    initial += [np.log([.015,.04,.08][start_index%3])]
    lower += [np.log(.0001)];upper += [np.log(1.)]
    if kind.endswith('2exp'):
        initial += [[.025,.07,.15][start_index%3],.6];lower += [.0001,0.];upper += [.9999,1.]
    return np.asarray(initial),np.asarray(lower),np.asarray(upper)

def _decode(q,kind):
    p={'norm':float(np.exp(q[0])),'fprompt':float(q[1]),'mean':float(q[2]*.005),'sigma':float(np.exp(q[3]))}
    idx=4
    if kind.startswith('dg'):
        p.update(sigma2=p['sigma']*float(np.exp(q[idx])),fcore=float(q[idx+1]));idx+=2
    p['tau']=float(np.exp(q[idx]));idx+=1
    if kind.endswith('2exp'): p.update(tau2=p['tau']+(2.-p['tau'])*float(q[idx]),fshort=float(q[idx+1]))
    p['Nprompt']=p['norm']*p['fprompt'];p['Nnonprompt']=p['norm']*(1-p['fprompt'])
    return p

def _jacobian(fun,q,step=2e-5):
    q=np.asarray(q,float);columns=[]
    for i in range(len(q)):
        shift=np.zeros(len(q));shift[i]=step
        columns.append((np.atleast_1d(fun(q+shift))-np.atleast_1d(fun(q-shift)))/(2*step))
    return np.column_stack(columns)

def _hessian(fun,q,step=5e-4):
    n=len(q);h=np.zeros((n,n));base=fun(q);steps=np.full(n,step)
    # Boundary fits can approach ordered-component coincidence. Keep numerical
    # derivatives in the mathematical domain; this does not rescue their errors.
    for i in range(n):
        for attempt in range(20):
            ei=np.zeros(n);ei[i]=steps[i]
            try:
                plus,minus=fun(q+ei),fun(q-ei)
                if np.isfinite(plus+minus):break
            except ValueError:pass
            steps[i] *= .5
        else:raise ValueError("Cannot evaluate local Hessian")
        h[i,i]=(plus-2*base+minus)/steps[i]**2
    for i in range(n):
        ei=np.zeros(n);ei[i]=steps[i]
        for j in range(i):
            ej=np.zeros(n);ej[j]=steps[j]
            h[i,j]=h[j,i]=(fun(q+ei+ej)-fun(q+ei-ej)-fun(q-ei+ej)+fun(q-ei-ej))/(4*steps[i]*steps[j])
    return h

def _uncertainties(objective,q,decode,hessian_multiplier):
    hessian=_hessian(objective,q)
    ev,vec=np.linalg.eigh(hessian);cut=max(np.max(np.abs(ev))*1e-8,1e-12);keep=ev>cut
    qcov=(vec[:,keep]*(hessian_multiplier/ev[keep]))@vec[:,keep].T
    params=decode(q);names=list(params)
    jac=_jacobian(lambda v:np.array(list(decode(v).values())),q)
    covariance=jac@qcov@jac.T
    errors=np.sqrt(np.maximum(np.diag(covariance),0));den=np.outer(errors,errors)
    corr=np.divide(covariance,den,out=np.zeros_like(covariance),where=den>0)
    return {'param_names':names,'covariance':covariance.tolist(),'correlation':corr.tolist(),
            'errors':dict(zip(names,errors.tolist())),'hessian':hessian.tolist(),'hessian_eigenvalues':ev.tolist(),
            'hessian_positive_rank':int(keep.sum()),'hessian_covariance_multiplier':hessian_multiplier,
            'hessian_covariance_valid':bool(np.all(ev>cut))}

def fit_signal_yields(y,covariance,edges,kind,domain=None,n_starts=3):
    """Full-covariance GLS. Positive covariance modes only; no regularization.

    Fixed three starts are compared once. Boundary/indefinite/rank failures are
    reported, never silently promoted to accepted fits. Chi-square Hessian
    covariance is 2 H^-1; no residual chi-square scaling is applied.
    """
    y=np.asarray(y,float);edges=np.asarray(edges,float);covariance=np.asarray(covariance,float)
    if kind not in LIFETIME_MODELS or len(edges)!=len(y)+1: raise ValueError('Model/shape mismatch')
    whiten,modes=covariance_modes(covariance)
    if not modes['rank']: raise ValueError('Covariance has no positive modes')
    residual=lambda q:whiten@(y-_decode(q,kind)['norm']*integrate_model(edges,kind,_decode(q,kind),domain))
    objective=lambda q:float(np.sum(residual(q)**2))
    attempts=[];solutions=[]
    for i in range(n_starts):
        q,lo,hi=_setup(kind,max(y.sum(),1.),i)
        solution=least_squares(residual,q,bounds=(lo,hi),max_nfev=2500,ftol=1e-9,xtol=1e-9,gtol=1e-8)
        solutions.append(solution)
        attempts.append({'start_index':i,'success':bool(solution.success),'chi2':objective(solution.x),'message':solution.message,'nfev':int(solution.nfev)})
    solution=min(solutions,key=lambda fit:objective(fit.x));q=solution.x
    p=_decode(q,kind);prediction=p['norm']*integrate_model(edges,kind,p,domain)
    uncertainty=_uncertainties(objective,q,lambda v:_decode(v,kind),2.)
    singular=np.linalg.svd(_jacobian(residual,q),compute_uv=False)
    identifiable=int(np.sum(singular>max(singular[0]*1e-6,1e-8)))
    ndof=modes['rank']-len(q);ndof_effective=modes['rank']-identifiable;chi2=objective(q)
    boundary_indices=np.where((q-lo)<1e-4*(hi-lo))[0].tolist()+np.where((hi-q)<1e-4*(hi-lo))[0].tolist()
    flags=[]
    if boundary_indices: flags.append('parameter_boundary: Hessian errors and chi-square p-value nonstandard')
    if identifiable<len(q): flags.append('unidentifiable_parameter_directions')
    if not uncertainty['hessian_covariance_valid']: flags.append('non_positive_or_singular_observed_Hessian')
    if modes['material_negative_modes']: flags.append('materially_indefinite_input_covariance')
    if ndof<=0: flags.append('nonpositive_ndof')
    if chi2_distribution.sf(chi2,ndof)<.01 if ndof>0 else False: flags.append('poor_goodness_of_fit_p_lt_0.01')
    diagonal=np.sqrt(np.maximum(np.diag(covariance),0))
    diagpull=np.divide(y-prediction,diagonal,out=np.full(len(y),np.nan),where=diagonal>0)
    return {'model':kind,'params':p,**uncertainty,'chi2':chi2,'ndof':ndof,
        'ndof_nominal':ndof,'ndof_effective':ndof_effective,'ndof_convention':'retained covariance rank minus all floated parameters; effective rank diagnostic saved separately',
        'pvalue_approx':float(chi2_distribution.sf(chi2,ndof)) if ndof>0 else None,
        'optimizer_success':bool(solution.success),'optimizer_message':solution.message,'optimality':float(solution.optimality),
        'optimizer_coordinates':q.tolist(),'optimizer_lower_bounds':lo.tolist(),'optimizer_upper_bounds':hi.tolist(),
        'optimizer_parameter_names':['log_norm','fprompt','mean_div_0.005cm','log_sigma']+(['log_sigma2_div_sigma','fcore'] if kind.startswith('dg') else [])+['log_tau']+(['tau2_gap_fraction_to_2cm','fshort'] if kind.endswith('2exp') else []),
        'n_float_parameters':len(q),'n_identifiable_parameters':identifiable,'jacobian_singular_values':singular.tolist(),
        'covariance_modes':modes,'boundary_parameter_indices':sorted(set(boundary_indices)),
        'convergence_valid':bool(solution.success and not [flag for flag in flags if not flag.startswith('poor_goodness')]),
        'status':'qualified' if solution.success and not flags else 'flagged','flags':flags,'attempts':attempts,
        'predictions':prediction.tolist(),'residuals':(y-prediction).tolist(),'diagonal_pulls':diagpull.tolist(),
        'decorrelated_mode_pulls':residual(q).tolist(),'zero_variance_bins':np.where(diagonal==0)[0].tolist(),
        'domain_cm':list(domain or (edges[0],edges[-1])),'edges_cm':edges.tolist(),
        'parameter_bounds':'mean [-0.02,0.02], sigma [0.00005,0.05], sigma2/sigma [1.001,30], tau [0.0001,1], tau2 in (tau,2); fractions [0,1]'}

def _pool_expected(observed,expected,minimum=5.):
    groups=[];start=0;s=0.
    for i,value in enumerate(expected):
        s+=value
        if s>=minimum: groups.append([start,i+1]);start=i+1;s=0.
    if start<len(expected):
        if groups:groups[-1][1]=len(expected)
        else:groups=[[0,len(expected)]]
    obs=np.array([sum(observed[a:b]) for a,b in groups]);exp=np.array([sum(expected[a:b]) for a,b in groups])
    return groups,obs,exp

def fit_binned_gaussian(counts,edges,n_gauss=1,domain=None):
    """Extended binned Poisson MLE; Pearson test pools all adjacent tail bins.

    Pooling is deterministic from fitted expectations, includes every bin, and
    its asymptotic p-value is diagnostic (boundaries/adaptive pooling qualify it).
    """
    counts=np.asarray(counts,float);edges=np.asarray(edges,float)
    if np.any(counts<0) or counts.sum()<=0: raise ValueError('Positive raw counts required')
    if n_gauss not in (1,2):raise ValueError('n_gauss must be 1 or 2')
    kind='gaussian' if n_gauss==1 else 'double_gaussian'
    def decode(q):
        p={'norm':float(np.exp(q[0])),'mean':float(q[1]*.005),'sigma':float(np.exp(q[2]))}
        if n_gauss==2:p.update(sigma2=p['sigma']*float(np.exp(q[3])),fcore=float(q[4]))
        return p
    def objective(q):
        p=decode(q);expected=np.maximum(p['norm']*integrate_model(edges,kind,p,domain),1e-300)
        return float(np.sum(expected-counts*np.log(expected)))
    lo=[np.log(.001),-4,np.log(.00005)];hi=[np.log(max(counts.sum()*20,1000)),4,np.log(.05)]
    initial=[np.log(counts.sum()),0,np.log(.002)]
    if n_gauss==2:lo += [np.log(1.001),0];hi += [np.log(30),1];initial += [np.log(3),.8]
    fit=minimize(objective,initial,method='L-BFGS-B',bounds=list(zip(lo,hi)),options={'maxiter':1500,'ftol':1e-12,'gtol':1e-7})
    p=decode(fit.x);expected=p['norm']*integrate_model(edges,kind,p,domain)
    groups,observed,pooled_expected=_pool_expected(counts,expected)
    statistic=float(np.sum((observed-pooled_expected)**2/np.maximum(pooled_expected,1e-300)))
    ndof=len(groups)-len(fit.x);boundaries=np.where((fit.x-np.array(lo)<1e-4*(np.array(hi)-lo)) | (np.array(hi)-fit.x<1e-4*(np.array(hi)-lo)))[0].tolist()
    uncertainty=_uncertainties(objective,fit.x,decode,1.)
    return {'params':p,**uncertainty,'predictions':expected.tolist(),'chi2':statistic,'ndof':ndof,
        'pvalue':float(chi2_distribution.sf(statistic,ndof)) if ndof>0 else None,
        'status':'qualified' if fit.success and not boundaries and uncertainty['hessian_covariance_valid'] else 'flagged',
        'optimizer_success':bool(fit.success),'optimizer_message':str(fit.message),'boundaries':boundaries,
        'pooled_bin_ranges':groups,'pooled_observed':observed.tolist(),'pooled_expected':pooled_expected.tolist(),
        'n_float_parameters':len(fit.x),'n_pooled_bins':len(groups),
        'pooling_minimum_expected':5.,'pooling_warning':'All original bins retained by adjacent pooling; asymptotic test after model-dependent pooling.',
        'nll':objective(fit.x),'domain_cm':list(domain or (edges[0],edges[-1])),'model':kind}
