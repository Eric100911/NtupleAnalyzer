#!/usr/bin/env python3
"""Fit the stored J/ψ shared and independent mass-extracted lifetime spectra."""
import argparse
import json
from pathlib import Path
import numpy as np
from scripts.jjp_ctau.lifetime.models import (
    LIFETIME_MODELS, covariance_modes, fit_signal_yields, integrate_model,
)
from scripts.jjp_ctau.lifetime.fit import clean
from scripts.jjp_ctau.config import parse_options

def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input-dir', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    args = parse_options(parser, argv)
    source = json.loads((args.input_dir / 'fit_summary.json').read_text())
    edges = np.array(source['edges_cm'])
    variants = ('shared', 'independent')
    values = np.array([[slot[key]['yields'] for key in variants] for slot in source['roles']])[..., 0]
    with np.load(args.input_dir / 'bootstrap.npz') as data:
        samples = data['yields'][..., 0]
    assert samples.shape[0] == source['bootstrap_accepted']
    np.testing.assert_allclose(samples.std(axis=0, ddof=1), np.array([
        [slot[key]['yield_errors'] for key in variants] for slot in source['roles']
    ])[..., 0])
    result = {}
    for slot, yields, replicas in zip(
        ('leading', 'subleading', 'stacked'),
        (*values, values.sum(axis=0)),
        (samples[:, 0], samples[:, 1], samples.sum(axis=1)),
    ):
        record = {}
        joint_covariance = np.cov(replicas.reshape(len(replicas), -1), rowvar=False)
        for key, observations, draws in zip(variants, yields, replicas.transpose(1, 0, 2)):
            covariance = np.cov(draws, rowvar=False)
            whiten, modes = covariance_modes(covariance)
            assert modes['rank'] == len(observations)
            fits = {}
            for model in LIFETIME_MODELS:
                fit = fit_signal_yields(observations, covariance, edges, model)
                predictions = fit['params']['norm'] * integrate_model(edges, model, fit['params'])
                np.testing.assert_allclose(predictions, fit['predictions'])
                np.testing.assert_allclose(predictions.sum(), fit['params']['norm'])
                np.testing.assert_allclose(np.linalg.norm(whiten @ (observations-predictions))**2, fit['chi2'])
                fits[model] = fit
                print(slot, key, model, round(fit['params']['fprompt']*100, 2),
                      round(fit['errors']['fprompt']*100, 2), round(fit['chi2'], 2),
                      fit['ndof'], round(fit['pvalue_approx'], 4), fit['flags'], flush=True)
            record[key] = {'signal_yields': observations.tolist(),
                           'signal_yield_covariance': covariance.tolist(), 'fits': fits}
        record['joint_yield_covariance_shared_then_independent'] = joint_covariance.tolist()
        result[slot] = record
    with args.output.open('x') as stream:
        json.dump(clean(dict(source=str(args.input_dir), edges_cm=edges.tolist(),
                             bootstrap_replicas=len(samples), results=result)),
                  stream, indent=2, allow_nan=False)
        stream.write('\n')

if __name__ == '__main__':
    main()

\n