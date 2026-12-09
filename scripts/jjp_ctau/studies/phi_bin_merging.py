#!/usr/bin/env python3
"""Two predeclared Phi ctau-bin merges, actual mass/GLS refits, and raw diagnostics.

Source LCG 109a. The fit models, selected population, and finite domain are fixed.
No plotting or significance test between different binning schemes is performed.
"""
from __future__ import annotations
import argparse
from scripts.jjp_ctau.config import parse_options
import csv
import datetime
import json
from pathlib import Path
import subprocess
import sys
import numpy as np

REPO=Path(__file__).resolve().parents[3]
if str(REPO) not in sys.path:sys.path.insert(0,str(REPO))
from scripts.jjp_ctau.mass.shared_shapes import bin_indices
SCHEMES={
 'central_005':[-.05,-.03,-.02,-.015,-.01,-.005,0,.005,.01,.015,.02,.03,.05,.075,.10,.15,.20,.30,.50],
 'central_010':[-.05,-.03,-.02,-.01,0,.01,.02,.03,.05,.075,.10,.15,.20,.30,.50],
}


def validate_merge_edges(original,merged):
    original,merged=np.asarray(original,float),np.asarray(merged,float)
    bin_indices(np.array([0.]),merged)
    if merged[0]!=original[0] or merged[-1]!=original[-1] or not set(merged).issubset(set(original)):
        raise ValueError('Merges must retain the domain and use only original bin boundaries')


def mass_bin_diagnostics(record):
    edges=record['edges_cm'];names=record['fit']['full_parameter_order']
    covariance=np.asarray(record['fit']['full_covariance']);obs=np.asarray(record['gof']['observed']);exp=np.asarray(record['gof']['expected'])
    rows=[]
    for i in range(len(edges)-1):
        a,b=(names.index(f'{kind}_bin{i:03d}') for kind in ('Nsig','Nbkg'))
        errors=np.sqrt([covariance[a,a],covariance[b,b]])
        keep=exp[i]>=5
        chi2=float(np.sum((obs[i,keep]-exp[i,keep])**2/exp[i,keep]))
        populated=obs[i]>0
        terms=exp[i].copy();terms[populated]=obs[i,populated]*np.log(obs[i,populated]/exp[i,populated])-obs[i,populated]+exp[i,populated]
        rows.append({'bin_index':i,'lo_cm':edges[i],'hi_cm':edges[i+1],'candidate_count':record['counts'][i],
            'signal_yield':record['signal_yields'][i],'signal_error':float(errors[0]),
            'background_yield':record['background_yields'][i],'background_error':float(errors[1]),
            'signal_background_correlation':float(covariance[a,b]/np.prod(errors)),
            'signal_fraction_of_candidates':record['signal_yields'][i]/record['counts'][i],
            'pearson_chi2_expected_ge_5':chi2,'mass_cells_used':int(keep.sum()),
            'nominal_conditional_ndof':int(keep.sum())-2,'excluded_low_expected_cells':int((~keep).sum()),
            'all_cell_poisson_deviance':float(2*terms.sum()),
            'ndof_note':'Projection diagnostic conditional on globally fitted shared shape; subtract only two local yields, not an independent fit test'})
    if not np.isclose(sum(row['pearson_chi2_expected_ge_5'] for row in rows),record['gof']['global_pearson_chi2_expected_ge_5']):
        raise ValueError('Per-bin Pearson contributions fail global sum')
    return rows


def validate_actual_products(mass_dir,lifetime_dir,baseline_dir):
    mass=json.loads((mass_dir/'Phi/yields.json').read_text())
    lifetime=json.loads((lifetime_dir/'lifetime_fits.json').read_text())['objects']['Phi']
    with np.load(mass_dir/'Phi/selected_mass_ctau.npz') as new,np.load(baseline_dir/'Phi/selected_mass_ctau.npz') as old:
        for field in ('mass_GeV','ctau_cm','ctauErr_cm'):
            np.testing.assert_array_equal(new[field],old[field])
        np.testing.assert_array_equal(np.bincount(new['bin_index'],minlength=len(mass['counts'])),mass['counts'])
    covariance=np.asarray(mass['signal_yield_covariance']);full=np.asarray(mass['fit']['full_covariance'])
    indices=[mass['fit']['full_parameter_order'].index(f'Nsig_bin{i:03d}') for i in range(len(mass['counts']))]
    np.testing.assert_array_equal(covariance,full[np.ix_(indices,indices)])
    eigen=np.linalg.eigvalsh(covariance)
    if eigen.min()<=0 or np.linalg.matrix_rank(covariance)!=len(mass['counts']):raise ValueError('Numerically unusable signal covariance')
    for fit in lifetime['fits'].values():
        residual=np.asarray(mass['signal_yields'])-np.asarray(fit['predictions'])
        if not np.isclose(residual@np.linalg.solve(covariance,residual),fit['chi2'],rtol=1e-9):raise ValueError('GLS objective mismatch')
        if fit['edges_cm']!=mass['edges_cm'] or not np.isclose(sum(fit['predictions']),fit['params']['norm'],rtol=1e-12):raise ValueError('Finite-bin model mismatch')
    return mass,lifetime,{'same_original_mass_ctau_ctauErr_arrays':True,'marginal_signal_covariance_exact':True,
        'covariance_rank':int(np.linalg.matrix_rank(covariance)),'minimum_covariance_eigenvalue':float(eigen.min()),
        'lifetime_full_covariance_objectives_verified':True,'candidate_count':sum(mass['counts'])}


def command_run(command,log):
    print('RUN '+ ' '.join(command),flush=True)
    with log.open('w') as handle:subprocess.run(command,cwd=REPO,stdout=handle,stderr=subprocess.STDOUT,check=True)


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,required=True)
    parser.add_argument('--baseline-dir',type=Path,required=True)
    parser.add_argument('--output-dir',type=Path,required=True)
    args=parse_options(parser, argv)
    if args.output_dir.exists():raise FileExistsError('Use a fresh output directory')
    baseline=json.loads((args.baseline_dir/'Phi/yields.json').read_text())
    for edges in SCHEMES.values():validate_merge_edges(baseline['edges_cm'],edges)
    args.output_dir.mkdir(parents=True)
    output={'created_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'argv':sys.argv,
        'input':str(args.input.resolve()),'baseline_dir':str(args.baseline_dir.resolve()),
        'predeclared_schemes_cm':SCHEMES,'same_mass_model_and_domain':True,
        'comparison_note':'Different binning changes observations and ndof. Changes in chi2 are descriptive, not a likelihood-ratio significance.','schemes':{}}
    for scheme,edges in SCHEMES.items():
        directory=args.output_dir/scheme;directory.mkdir()
        mass_dir=directory/'mass';lifetime_dir=directory/'lifetime'
        mass_command=[sys.executable,'-m','scripts.jjp_ctau.mass.shared_shapes','--input',str(args.input.resolve()),'--objects','Phi','--object-edges','Phi='+','.join(map(str,edges)),'--skip-plots','--output-dir',str(mass_dir.resolve())]
        command_run(mass_command,directory/'mass_fit.log')
        mass=json.loads((mass_dir/'Phi/yields.json').read_text())
        print(json.dumps({'scheme':scheme,'stage':'mass_complete','bins':len(mass['counts']),'candidate_count':sum(mass['counts']),'signal_sum':sum(mass['signal_yields']),'status':mass['fit']['status'],'covQual':mass['fit']['covQual'],'edm':mass['fit']['edm']}),flush=True)
        if not mass['fit']['numerical_covariance_usable']:
            output['schemes'][scheme]={'mass_fit':mass['fit'],'lifetime_not_run':'Mass fit covariance is numerically unusable'}
            (args.output_dir/'summary.json').write_text(json.dumps(output,indent=2,allow_nan=False)+'\n')
            raise RuntimeError(scheme+': unusable mass covariance')
        lifetime_command=[sys.executable,'-m','scripts.jjp_ctau.lifetime.fit','--input-dir',str(mass_dir.resolve()),'--objects','Phi','--allow-exploratory','--skip-plots','--output-dir',str(lifetime_dir.resolve())]
        command_run(lifetime_command,directory/'lifetime_fit.log')
        mass,lifetime,validation=validate_actual_products(mass_dir,lifetime_dir,args.baseline_dir)
        rows=mass_bin_diagnostics(mass)
        with (directory/'mass_bin_diagnostics.csv').open('w',newline='') as handle:
            writer=csv.DictWriter(handle,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
        covariance=np.asarray(mass['signal_yield_covariance'])
        result={'edges_cm':edges,'mass_dir':str(mass_dir.resolve()),'lifetime_dir':str(lifetime_dir.resolve()),
            'mass_command':mass_command,'lifetime_command':lifetime_command,'validation':validation,
            'signal_yield_sum':sum(mass['signal_yields']),'signal_yield_sum_error_full_covariance':float(np.sqrt(covariance.sum())),
            'mass_fit':{k:mass['fit'][k] for k in ('status','covQual','edm','n_floating_parameters','signal_covariance_rank','signal_boundary_bins','shape_at_boundary','attempts')},
            'mass_shape_parameters':[p for p in mass['fit']['parameters'] if not p['name'].startswith(('Nsig_','Nbkg_'))],
            'mass_gof':{k:v for k,v in mass['gof'].items() if k not in ('observed','expected','mass_edges_GeV')},
            'mass_bin_diagnostics':rows,'lifetime_fits':{kind:{k:fit[k] for k in ('chi2','ndof','pvalue_approx','status','flags','hessian_covariance_valid','convergence_valid','n_identifiable_parameters','n_float_parameters')} for kind,fit in lifetime['fits'].items()}}
        output['schemes'][scheme]=result
        (directory/'validation.json').write_text(json.dumps(validation,indent=2,allow_nan=False)+'\n')
        (args.output_dir/'summary.json').write_text(json.dumps(output,indent=2,allow_nan=False)+'\n')
        print(json.dumps({'scheme':scheme,'stage':'all_complete','signal_sum':result['signal_yield_sum'],'signal_sum_error':result['signal_yield_sum_error_full_covariance'],'mass_chi2':result['mass_gof']['global_pearson_chi2_expected_ge_5'],'mass_ndof':result['mass_gof']['pearson_ndof'],'lifetime':{k:[v['chi2'],v['ndof']] for k,v in result['lifetime_fits'].items()}}),flush=True)
    return 0

if __name__=='__main__':raise SystemExit(main())
