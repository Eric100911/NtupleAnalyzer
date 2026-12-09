#!/usr/bin/env python3
"""Refit the signed φ lifetime spectrum from independent mass-bin yields."""
from __future__ import annotations

import argparse
from scripts.jjp_ctau.config import parse_options
import json
from pathlib import Path
import sys

import numpy as np

from scripts.jjp_ctau.lifetime.models import LIFETIME_MODELS, fit_signal_yields, integrate_model
from scripts.jjp_ctau.lifetime.fit import MODEL_LABELS, clean, plot_fit


def run(independent_path, shared_path):
    independent = json.loads(independent_path.read_text())
    shared = json.loads(shared_path.read_text())['objects']['Phi']
    edges = np.array(independent['ctau_edges_cm'])
    rows = independent['bins']
    yields = np.array([row['parameters']['Nsig']['value'] for row in rows])
    covariance = np.array(independent['signal_yield_covariance'])
    np.testing.assert_array_equal(edges, shared['edges_cm'])
    np.testing.assert_allclose([row['shared_yields']['Nsig']['value'] for row in rows],
                               shared['signal_yields'], atol=1e-9, rtol=0)
    np.testing.assert_array_equal(covariance, np.diag(np.diag(covariance)))
    variances = [
        row['fit']['covariance'][i][i]
        for row in rows for i in [row['fit']['parameter_order'].index('Nsig')]
    ]
    np.testing.assert_allclose(np.diag(covariance), variances)
    if not all(row['fit']['covariance_ok'] for row in rows) or not np.all(np.diag(covariance) > 0):
        raise ValueError('Expected usable local HESSE covariance in every φ mass bin')

    results = {}
    for kind in LIFETIME_MODELS:
        fit = fit_signal_yields(yields, covariance, edges, kind)
        predictions = fit['params']['norm'] * integrate_model(edges, kind, fit['params'])
        np.testing.assert_allclose(predictions, fit['predictions'])
        pulls = (yields - predictions) / np.sqrt(np.diag(covariance))
        np.testing.assert_allclose(np.dot(pulls, pulls), fit['chi2'])
        np.testing.assert_allclose(predictions.sum(), fit['params']['norm'])
        results[kind] = fit
        print(f"{kind}: {fit['chi2']:.3f}/{fit['ndof']} {fit['flags']}", flush=True)

    return {
        'edges_cm': edges.tolist(), 'signal_yields': yields.tolist(),
        'signal_yield_covariance': covariance.tolist(), 'n_candidates': independent['n_candidates'],
        'independent_source': str(independent_path), 'shared_source': str(shared_path),
        'mass_fit_flags': [
            {'ctau_range_cm': row['ctau_range_cm'],
             'parameters_at_bound': [name for name, p in row['parameters'].items() if p['at_boundary']],
             'pearson_pvalue_approx': row['gof']['pvalue_approx']}
            for row in rows
        ],
        'fits': results, 'shared_fits': shared['fits'],
        'shared_signal_yields': shared['signal_yields'],
        'shared_signal_yield_covariance': shared['signal_yield_covariance'],
        'extraction_measurement_accepted': False,
    }


def render(result, output):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    import mplhep as hep

    hep.style.use(hep.style.CMS)
    edges = np.array(result['edges_cm'])
    centers = (edges[1:] + edges[:-1]) / 2
    widths = np.diff(edges)
    yields = np.array(result['signal_yields'])
    errors = np.sqrt(np.diag(result['signal_yield_covariance']))
    shared_yields = np.array(result['shared_signal_yields'])
    shared_errors = np.sqrt(np.diag(result['shared_signal_yield_covariance']))
    fits = result['fits']

    def cms(ax, **kwargs):
        hep.cms.label('Work In Progress', data=True, loc=0, ax=ax, fontsize=12, rlabel='', **kwargs)

    def fit_label(fit):
        return rf"$\chi^2$/ndof {fit['chi2']:.2f}/{fit['ndof']}   $p\approx{fit['pvalue_approx']:.3g}$"

    def plot_model(ax, fit):
        plot_fit(ax, edges, yields, errors, fit)
        ax.tick_params(labelsize=11)
        ax.xaxis.label.set_size(13)
        ax.yaxis.label.set_size(13)

    with PdfPages(output / 'Phi_lifetime_summary.pdf') as pdf:
        fig, axes = plt.subplots(1, 2, figsize=(12, 5.5))
        fig.subplots_adjust(left=.10, right=.98, top=.81, bottom=.17, wspace=.30)
        cms(axes[0])
        for ax, title, domain in zip(axes, ('Full fit range', 'Central cτ bins'),
                                     [(-.05, .50), (-.05, .05)]):
            for points, uncertainty, color, marker, name in (
                (shared_yields, shared_errors, '#A04D92', 'x', 'Shared mass shapes'),
                (yields, errors, '#0072B2', 'o', 'Independent mass shapes'),
            ):
                ax.errorbar(centers, points / widths, uncertainty / widths, xerr=widths/2,
                            fmt=marker, ms=3.5, lw=1, color=color, label=name)
            ax.set(xlim=domain, ylim=(100, 2e5), yscale='log', xlabel=r'Signed $c\tau(\phi)$ [cm]',
                   title=title)
            ax.tick_params(labelsize=11)
            ax.xaxis.label.set_size(13)
            ax.title.set_size(14)
        axes[0].set_ylabel('Signal candidates / cm', fontsize=14)
        axes[0].legend(fontsize=10)
        fig.text(.10, .04, 'Local HESSE errors. Intervals crossing zero extend to the logarithmic display floor.',
                 fontsize=10)
        fig.savefig(output / 'Phi_yield_density_comparison.png', dpi=150)
        pdf.savefig(fig)
        plt.close(fig)

        for name, domain in [('full', (-.05, .50)), ('core', (-.05, .05))]:
            fig, axes = plt.subplots(2, 2, figsize=(12, 9))
            fig.subplots_adjust(left=.10, right=.97, top=.81, bottom=.09, hspace=.53, wspace=.31)
            cms(axes[0, 0], pad=.17)
            for ax, (kind, fit) in zip(axes.flat, fits.items()):
                plot_model(ax, fit)
                flag = ' · fit flagged' if fit['status'] == 'flagged' else ''
                ax.set_title(MODEL_LABELS[kind] + '\n' + fit_label(fit) + flag, fontsize=12)
                ax.set_xlim(*domain)
            axes[0, 0].legend(fontsize=9, loc='upper right')
            fig.suptitle('φ lifetime fits · ' + ('full fit range' if name == 'full' else 'central view'),
                         y=.98, fontsize=16)
            fig.savefig(output / f'Phi_four_models_{name}.png', dpi=150)
            pdf.savefig(fig)
            plt.close(fig)

        for kind, fit in fits.items():
            fig, axes = plt.subplots(2, 2, figsize=(12, 7.5), sharex='col',
                                     gridspec_kw={'height_ratios': (2, 1)})
            fig.subplots_adjust(left=.11, right=.98, top=.83, bottom=.12, wspace=.29, hspace=.19)
            cms(axes[0, 0], pad=.17)
            for ax, res, title, domain in zip(*axes, ('Full fit range', 'Central view'),
                                              [(-.05, .50), (-.05, .05)]):
                plot_model(ax, fit)
                ax.set(xlabel='', xlim=domain)
                ax.set_title(title, fontsize=14)
                res.errorbar(centers, fit['diagonal_pulls'], xerr=widths/2, fmt='o',
                             ms=3, lw=1, color='black')
                res.axhline(0, color='.5', lw=.8)
                res.set(xlabel=r'Signed $c\tau(\phi)$ [cm]', ylabel='Residual / error', xlim=domain)
                res.tick_params(labelsize=11)
                res.xaxis.label.set_size(13)
                res.yaxis.label.set_size(13)
            axes[0, 0].legend(fontsize=9, loc='upper right')
            fig.suptitle(MODEL_LABELS[kind] + '   ' + fit_label(fit), fontsize=16, y=.98)
            if fit['status'] == 'flagged':
                fig.text(.11, .03, 'Fit flags: ' + ', '.join(f.split(':')[0].replace('_', ' ')
                                                            for f in fit['flags']), fontsize=9)
            pdf.savefig(fig)
            plt.close(fig)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--independent', type=Path, required=True)
    parser.add_argument('--shared', type=Path, required=True)
    parser.add_argument('--output-dir', type=Path, required=True)
    args = parse_options(parser, argv)
    args.output_dir.mkdir(parents=True)
    result = run(args.independent, args.shared)
    (args.output_dir / 'lifetime_fits.json').write_text(json.dumps(clean(result), indent=2,
                                                                 allow_nan=False) + '\n')
    render(result, args.output_dir)


if __name__ == '__main__':
    main()

\n