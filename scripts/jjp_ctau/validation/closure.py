#!/usr/bin/env python3
"""Synthetic independent-control prefits -> schema -> JJP joint toy compatibility.

Run under LCG109a. This manufactures labelled synthetic controls solely for
software validation; it never reads data/MC or claims a physics calibration.
"""
from __future__ import annotations
import argparse
from scripts.jjp_ctau.config import parse_options
import json
from pathlib import Path
import sys

REPO = Path(__file__).resolve().parents[3]
import numpy as np
from scipy.stats import truncnorm
from scripts.jjp_ctau.lifetime.prefit import fit_ctau_prefit,assemble_calibration
from scripts.jjp_ctau.joint.fit import build_model,generate_toy,fit_model,summarize_fit


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mode',choices=('5d','6d'),default='6d')
    parser.add_argument('--output-dir',type=Path,required=True)
    parser.add_argument('--control-rows',type=int,default=2500)
    parser.add_argument('--seed',type=int,default=2026111901)
    args=parse_options(parser, argv)
    if args.output_dir.exists():raise FileExistsError('Use a fresh validation directory')
    if not 500<=args.control_rows<=10000:raise ValueError('Use a bounded 500..10000 rows per synthetic control')
    args.output_dir.mkdir(parents=True)
    rng=np.random.default_rng(args.seed); domain=(-.08,.15); n=args.control_rows
    def gaussian(mean,sigma,count):
        return truncnorm.rvs((domain[0]-mean)/sigma,(domain[1]-mean)/sigma,
                            loc=mean,scale=sigma,size=count,random_state=rng)
    def decay(mean,sigma,tau,count,negative=False):
        if count==0:return np.array([],float)
        values=[]; total=0
        while total<count:
            z=rng.normal(mean,sigma,count)+rng.exponential(tau,count)
            if negative:z=2*mean-z
            z=z[(z>=domain[0])&(z<=domain[1])]; values.append(z);total+=len(z)
        return np.concatenate(values)[:count]
    def mixture(a,b,fraction):
        first=rng.binomial(n,fraction)
        return np.r_[a(first),b(n-first)]
    results=[]
    objects=('jpsi1','jpsi2') if args.mode=='5d' else ('jpsi1','jpsi2','phi')
    for index,obj in enumerate(objects):
        provenance={'source':str(Path(__file__).resolve()),'seed':args.seed,
                    'selection':'independently sampled finite-domain role-labelled synthetic control; no real inputs',
                    'control_type':'exploratory','truth_basis':'explicit synthetic generator role',
                    'independently_verified':False}
        def prefit(values,role,model,**kwargs):
            result=fit_ctau_prefit(values,object_name=obj,role=role,model=model,domain=domain,
                                  provenance=provenance,synthetic=True,**kwargs)
            results.append(result)
            return result
        prompt=mixture(lambda count:gaussian(0,.006+index*.001,count),
                       lambda count:gaussian(0,.014+index*.001,count),.8)
        result=prefit(prompt,'prompt','double_gaussian')
        shared={key:result['parameters'][key]['value'] for key in ('mean','sigma','sigma2','fraction')}
        shared['provenance']='independent synthetic prompt prefit for '+obj
        nonprompt=mixture(lambda count:decay(shared['mean'],shared['sigma'],.04,count),
                         lambda count:decay(shared['mean'],shared['sigma2'],.04,count),shared['fraction'])
        prefit(nonprompt,'nonprompt','nonprompt',fixed_resolution=shared)
        genuine=mixture(lambda count:gaussian(-.001,.012,count),lambda count:decay(-.001,.012,.06,count),.4)
        prefit(genuine,'genuine_comb','prompt_nonprompt')
        fake=mixture(lambda count:decay(-.002,.02,.07,count),lambda count:decay(-.002,.02,.07,count,True),.6)
        prefit(fake,'fake','fake_bilateral')
    calibration=assemble_calibration(results)
    calibration['mass_shape']={'fixed':'all'}
    (args.output_dir/'calibration.json').write_text(json.dumps(calibration,indent=2,allow_nan=False)+'\n')
    controls_passed=all(result['fit']['success'] and result['covariance_status']=='positive_definite' for result in results)
    if not controls_passed:
        (args.output_dir/'validation_summary.json').write_text(json.dumps({'controls_passed':False,'physics_validation':False},indent=2)+'\n')
        return 2
    bundle=build_model(args.mode,calibration,total_events=10000)
    data,truth=generate_toy(bundle,seed=args.seed+1)
    fit=fit_model(bundle,data)
    report=summarize_fit(bundle,data,fit,truth)
    report['validation_scope']='synthetic independent-control prefits to schema to joint RooFit toy; software compatibility only'
    (args.output_dir/'joint_fit.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    summary={'mode':args.mode,'seed':args.seed,'control_rows_each':n,'controls':len(results),
             'controls_passed':controls_passed,'joint_status':report['status'],
             'joint_covariance_quality':report['covariance_quality'],'joint_edm':report['edm'],
             'joint_convergence_passed':report['convergence_passed'],'physics_validation':False}
    (args.output_dir/'validation_summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    print(json.dumps(summary))
    return 0 if report['convergence_passed'] else 2


if __name__=='__main__':raise SystemExit(main())
