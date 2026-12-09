#!/usr/bin/env python3
"""Fit the selected phi mass independently in each of the 22 baseline cτ bins."""
from __future__ import annotations

import argparse
from scripts.jjp_ctau.config import parse_options
import csv
import json
from pathlib import Path
import sys

import numpy as np

from scripts.jjp_ctau.plotting.density import poisson_deviance_residual
from scripts.jjp_ctau.mass.shared_shapes import bin_indices, mass_shapes, parameter_record
from scripts.jjp_ctau.plotting.phi_projections import conditional_mass_gof

CTAU_EDGES = np.array([
    -.05, -.03, -.02, -.015, -.01, -.0075, -.005, -.0025, 0, .0025, .005,
    .0075, .01, .015, .02, .03, .05, .075, .10, .15, .20, .30, .50,
])
SHAPES = ('phi_mean', 'phi_sigma', 'phi_bkg_p', 'phi_bkg_a1')
PARAMETERS = ('Nsig', 'Nbkg', *SHAPES)
SHARED_COLOR = '#A04D92'
FIT_COLOR = '#0072B2'


def load_baseline(path):
    baseline = json.loads((path / 'yields.json').read_text())
    np.testing.assert_array_equal(baseline['edges_cm'], CTAU_EDGES)
    mass_edges = np.asarray(baseline['gof']['mass_edges_GeV'])
    np.testing.assert_allclose(mass_edges, np.linspace(.99, 1.07, 51), rtol=0, atol=1e-14)
    with np.load(path / 'selected_mass_ctau.npz') as sample:
        masses = sample['mass_GeV']
        ctau = sample['ctau_cm']
        categories = sample['bin_index']
    np.testing.assert_array_equal(categories, bin_indices(ctau, CTAU_EDGES))
    observed = np.array([
        np.histogram(masses[categories == i], mass_edges)[0] for i in range(22)
    ])
    np.testing.assert_array_equal(observed, baseline['gof']['observed'])
    np.testing.assert_array_equal(observed.sum(axis=1), baseline['counts'])
    if len(masses) != observed.sum() or not np.isfinite(masses).all():
        raise ValueError('The stored baseline sample contains out-of-domain masses or cτ values')
    return baseline, mass_edges, masses, categories, observed


def minimize(ROOT, nll, strategy, *, hesse=False):
    minimizer = ROOT.RooMinimizer(nll)
    minimizer.setPrintLevel(-1)
    minimizer.setStrategy(strategy)
    minimizer.setEps(.001)
    minimizer.setMaxFunctionCalls(30000)
    status = int(minimizer.minimize('Minuit2', 'Migrad'))
    hesse_status = int(minimizer.hesse()) if hesse else None
    result = minimizer.save()
    return result, {
        'migrad': status, 'hesse': hesse_status, 'status': int(result.status()),
        'covQual': int(result.covQual()), 'edm': float(result.edm()),
        'nll_relative_to_common_offset': float(nll.getVal()),
    }


def set_values(variables, values):
    for var, value in zip(variables, values):
        var.setVal(float(value))


def fit_converged(info):
    return (info['migrad'] == 0 and np.isfinite(info['edm'])
            and info['edm'] < 1e-4 and np.isfinite(info['nll_relative_to_common_offset']))


def profile_yield(ROOT, nll, variables, best, best_nll, signal_error, candidate_count):
    """Find conditional ΔNLL=0.5 crossings, with physical endpoints if needed."""
    from scipy.optimize import brentq

    ns, nb, mean, sigma, *_ = variables
    profile = {}
    points = {}
    successful = True

    def evaluate(yield_value):
        if yield_value not in points:
            ns.setConstant(True)
            # At zero signal the two signal shape parameters disappear from the NLL.
            mean.setConstant(yield_value == 0)
            sigma.setConstant(yield_value == 0)
            starts = [best, (best[0], best[1], 1.01946, .002, best[4], best[5])]
            trials = []
            for start in starts:
                set_values(variables, start)
                ns.setVal(yield_value)
                nb.setVal(max(.001, candidate_count - yield_value))
                _, info = minimize(ROOT, nll, 1)
                if not fit_converged(info):
                    _, info = minimize(ROOT, nll, 2)
                trials.append(info)
            good = [info['nll_relative_to_common_offset'] for info in trials
                    if fit_converged(info)]
            points[yield_value] = min(good) - best_nll if good else None
        delta = points[yield_value]
        if delta is None:
            raise ValueError('Conditional fit failed')
        return delta

    try:
        for key, direction, bound in (('lower', -1, ns.getMin()), ('upper', 1, ns.getMax())):
            try:
                step = max(signal_error, 1.)
                endpoint = float(np.clip(best[0] + direction * step, ns.getMin(), ns.getMax()))
                delta = evaluate(endpoint)
                while delta < .5 and endpoint != bound:
                    step *= 2
                    endpoint = float(np.clip(best[0] + direction * step, ns.getMin(), ns.getMax()))
                    delta = evaluate(endpoint)
                at_limit = endpoint == bound and delta < .5
                interval = endpoint if at_limit else brentq(
                    lambda value: evaluate(value) - .5, *sorted((endpoint, best[0])), xtol=.002
                )
                profile[key] = {'value': interval, 'at_limit': at_limit}
            except (RuntimeError, ValueError):
                profile[key] = None
                successful = False
    finally:
        for var in (ns, mean, sigma):
            var.setConstant(False)
        set_values(variables, best)
    minimum_offset = min((delta for delta in points.values() if delta is not None), default=0.)
    return {
        **profile, 'valid': successful and minimum_offset > -.002,
        'smallest_scanned_delta_nll': minimum_offset,
        'scan': [{'signal_yield': key, 'delta_nll': value} for key, value in sorted(points.items())],
    }


def shape_probabilities(ROOT, pdf, mass, edges):
    norm = ROOT.RooArgSet(mass)
    values = []
    for j, (lo, hi) in enumerate(zip(edges[:-1], edges[1:])):
        label = f'mass_cell_{j}'
        mass.setRange(label, lo, hi)
        integral = pdf.createIntegral(norm, ROOT.RooFit.NormSet(norm), ROOT.RooFit.Range(label))
        values.append(float(integral.getVal()))
    values = np.asarray(values)
    total = float(np.sum(values))
    if not np.isclose(total, 1., rtol=1e-3, atol=0.) or np.any(values <= 0):
        raise ValueError(f'Invalid mass-cell integrals for {pdf.GetName()}: sum={total}')
    return values / total, total


def independent_gof(observed, expected):
    from scipy.stats import chi2

    retained = expected >= 5
    n_cells = int(retained.sum())
    ndof = n_cells - len(PARAMETERS)
    pearson = float(np.sum((observed[retained] - expected[retained]) ** 2 / expected[retained]))
    deviance = float(np.sum(poisson_deviance_residual(observed, expected) ** 2))
    return {
        'pearson_chi2': pearson, 'nominal_ndof': ndof, 'retained_cells': n_cells,
        'pvalue_approx': float(chi2.sf(pearson, ndof)) if ndof > 0 else None,
        'poisson_deviance': deviance,
    }


def fit_bin(ROOT, i, masses, observed, mass_edges, shared, output):
    mass, signal, background, keep, model_name = mass_shapes('Phi')
    parameter_by_name = {var.GetName(): var for var in keep}
    count = len(masses)
    shared_params = {p['name']: p for p in shared['fit']['parameters']}
    shared_values = [shared_params[name]['value'] for name in SHAPES]
    default_values = [parameter_by_name[name].getVal() for name in SHAPES]
    ns = ROOT.RooRealVar('Nsig', 'Signal yield', .15 * count, 0., max(100., 2. * count))
    nb = ROOT.RooRealVar('Nbkg', 'Background yield', .85 * count, 0., max(100., 2. * count))
    variables = [ns, nb, *(parameter_by_name[name] for name in SHAPES)]
    if parameter_by_name['phi_sigma'].getMax() != .005:
        raise ValueError('Expected the historical sigma upper bound of 0.005 GeV')
    model = ROOT.RooAddPdf('mass_model', model_name, ROOT.RooArgList(signal, background),
                           ROOT.RooArgList(ns, nb))
    mass_set = ROOT.RooArgSet(mass)
    data = ROOT.RooDataSet('mass_data', 'Unweighted selected masses', mass_set)
    for value in masses:
        mass.setVal(float(value))
        data.add(mass_set)
    nll = model.createNLL(data, ROOT.RooFit.Extended(True), ROOT.RooFit.Offset(True))
    nll.getVal()  # Initialize one common reference before changing fit seeds.
    starts = [
        ('shared', [max(.01, shared['signal_yields'][i]), shared['background_yields'][i],
                    *shared_values]),
        ('nominal', [.15 * count, .85 * count, *default_values]),
        ('low_mean', [.08 * count, .92 * count, 1.012, .001, *shared_values[2:]]),
        ('high_mean', [.08 * count, .92 * count, 1.026, .001, *shared_values[2:]]),
    ]
    trials = []
    for label, start in starts:
        set_values(variables, start)
        _, info = minimize(ROOT, nll, 1)
        trials.append({
            'seed': label, 'start': start, 'values': [v.getVal() for v in variables], **info,
        })
    # Refine each distinct converged solution within two NLL units of the best.
    valid_trials = [trial for trial in trials if fit_converged(trial)]
    ranked = sorted(valid_trials or trials, key=lambda trial: trial['nll_relative_to_common_offset'])
    refinements = []
    for trial in ranked:
        if refinements and trial['nll_relative_to_common_offset'] > (
            ranked[0]['nll_relative_to_common_offset'] + 2.
        ):
            break
        set_values(variables, trial['values'])
        result, info = minimize(ROOT, nll, 2, hesse=True)
        refinements.append((result, {
            'seed': trial['seed'], 'values': [var.getVal() for var in variables], **info,
        }))
    converged_refinements = [item for item in refinements if fit_converged(item[1])]
    result, final = min(converged_refinements or refinements,
                        key=lambda item: item[1]['nll_relative_to_common_offset'])
    best = final['values']
    set_values(variables, best)
    params = {var.GetName(): parameter_record(var) for var in result.floatParsFinal()}
    matrix_order = [var.GetName() for var in result.floatParsFinal()]
    covariance = np.array([
        [float(result.covarianceMatrix()[j][k]) for k in range(len(matrix_order))]
        for j in range(len(matrix_order))
    ])
    covariance_ok = bool(
        fit_converged(final) and final['status'] == 0 and final['hesse'] == 0 and final['covQual'] == 3
        and np.isfinite(covariance).all() and np.linalg.eigvalsh(covariance).min() > 0
    )
    profile = None
    if best[0] <= 2 * params['Nsig']['error'] or not covariance_ok:
        profile = profile_yield(
            ROOT, nll, variables, best, final['nll_relative_to_common_offset'],
            params['Nsig']['error'], count,
        )
    sigprob, sigsum = shape_probabilities(ROOT, signal, mass, mass_edges)
    bkgprob, bkgsum = shape_probabilities(ROOT, background, mass, mass_edges)
    sig_counts, bkg_counts = best[0] * sigprob, best[1] * bkgprob
    expected = sig_counts + bkg_counts
    shared_expected = np.asarray(shared['gof']['expected'][i])
    gof = independent_gof(observed, expected)
    shared_gof = conditional_mass_gof(observed, shared_expected)
    label = f'bin{i:03d}'
    rootdir = output.mkdir(label)
    rootdir.cd()
    workspace = ROOT.RooWorkspace('workspace')
    getattr(workspace, 'import')(model, ROOT.RooFit.Silence())
    getattr(workspace, 'import')(data, ROOT.RooFit.Silence())
    workspace.Write()
    result.Write('fit_result')
    output.cd()
    return {
        'index': i, 'label': label, 'ctau_range_cm': CTAU_EDGES[i:i+2].tolist(),
        'candidates': count, 'parameters': params,
        'fit': {**final, 'covariance_ok': covariance_ok, 'parameter_order': matrix_order,
                'covariance': covariance.tolist(), 'initial_attempts': trials,
                'refinements': [info for _, info in refinements]},
        'profile_signal_yield': profile,
        'observed': observed.tolist(), 'expected': expected.tolist(),
        'signal_expected': sig_counts.tolist(), 'background_expected': bkg_counts.tolist(),
        'raw_probability_sums': [sigsum, bkgsum], 'gof': gof,
        'shared_expected': shared_expected.tolist(), 'shared_gof': shared_gof,
        'shared_yields': {name: shared_params[f'{name}_{label}'] for name in ('Nsig', 'Nbkg')},
    }


def run_fits(baseline_path, output_dir):
    import ROOT

    ROOT.gROOT.SetBatch(True)
    ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.WARNING)
    ROOT.RooAbsReal.defaultIntegratorConfig().setEpsAbs(1e-9)
    ROOT.RooAbsReal.defaultIntegratorConfig().setEpsRel(1e-9)
    baseline, mass_edges, masses, categories, observed = load_baseline(baseline_path)
    rootfile = ROOT.TFile(str(output_dir / 'mass_fits.root'), 'CREATE')
    if rootfile.IsZombie():
        raise OSError(f'Cannot create {rootfile.GetName()}')
    rows = []
    try:
        for i in range(len(CTAU_EDGES) - 1):
            row = fit_bin(ROOT, i, masses[categories == i], observed[i], mass_edges, baseline, rootfile)
            rows.append(row)
            print(
                f"{row['label']} {row['ctau_range_cm']} "
                f"Nsig={row['parameters']['Nsig']['value']:.2f}, "
                f"chi2/ndof={row['gof']['pearson_chi2']:.2f}/{row['gof']['nominal_ndof']}, "
                f"status/covQual={row['fit']['status']}/{row['fit']['covQual']}", flush=True,
            )
    finally:
        rootfile.Close()
    signal_variances = []
    for row in rows:
        fit = row['fit']
        index = fit['parameter_order'].index('Nsig')
        signal_variances.append(fit['covariance'][index][index])
    return {
        'baseline_directory': str(baseline_path), 'n_candidates': int(masses.size),
        'shared_global_gof': {key: baseline['gof'][key] for key in (
            'global_pearson_chi2_expected_ge_5', 'pearson_ndof', 'global_poisson_deviance',
        )},
        'shared_shapes': {
            p['name']: p for p in baseline['fit']['parameters'] if p['name'] in SHAPES
        },
        'shared_signal_yield_sum': float(np.sum(baseline['signal_yields'])),
        'shared_signal_yield_sum_hesse_error': float(np.sqrt(
            np.sum(baseline['signal_yield_covariance'])
        )),
        'independent_signal_yield_sum': sum(row['parameters']['Nsig']['value'] for row in rows),
        'independent_signal_yield_sum_local_hesse_error': float(np.sqrt(sum(signal_variances))),
        'signal_yield_covariance': np.diag(signal_variances).tolist(),
        'mass_edges_GeV': mass_edges.tolist(), 'ctau_edges_cm': CTAU_EDGES.tolist(),
        'fixed_parameters_GeV': {'phi_width': .004249, 'phi_bkg_thr': .987354},
        'bins': rows,
    }

def render_plots(payload, output_dir):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import mplhep as hep
    from scipy.stats import chi2

    hep.style.use(hep.style.CMS)
    rows = payload['bins']
    mass_edges = np.asarray(payload['mass_edges_GeV'])
    mass_centers = (mass_edges[1:] + mass_edges[:-1]) / 2
    ctau_edges = np.asarray(payload['ctau_edges_cm'])
    widths = np.diff(ctau_edges)
    centers = ctau_edges[:-1] + widths / 2
    figures = {}

    def save(fig, name, title):
        for ext in ('png', 'pdf'):
            fig.savefig(output_dir / f'{name}.{ext}', dpi=155)
        plt.close(fig)
        figures[name] = title

    def cms(ax):
        hep.cms.label('Work In Progress', data=True, loc=0, ax=ax, fontsize=13, rlabel='')

    for row in rows:
        fig, (ax, res) = plt.subplots(
            2, 1, figsize=(8.7, 7.5), sharex=True, gridspec_kw={'height_ratios': (3, 1)},
        )
        fig.subplots_adjust(left=.15, right=.97, bottom=.12, top=.83, hspace=.08)
        cms(ax)
        interval = ctau_label(row)
        title = f'φ mass fit for cτ in {interval} cm'
        fig.text(.15, .935, title, fontsize=15)
        observed = np.asarray(row['observed'])
        lower = .5 * chi2.ppf(.15865, 2 * np.maximum(observed, 1))
        lower[observed == 0] = 0
        upper = .5 * chi2.isf(.15865, 2 * (observed + 1))
        ax.errorbar(mass_centers, observed, yerr=[observed - lower, upper - observed],
                    fmt='o', ms=3, color='black', label='Data')
        ax.stairs(row['expected'], mass_edges, color=FIT_COLOR, label='Independent total')
        ax.stairs(row['shared_expected'], mass_edges, color=SHARED_COLOR,
                  ls='-.', label='Shared-shape total')
        for component, param, color, ls in (
            ('Signal', 'Nsig', '#009E73', ':'), ('Background', 'Nbkg', '#D55E00', '--'),
        ):
            p = row['parameters'][param]
            ax.stairs(row[f'{component.lower()}_expected'], mass_edges, color=color,
                      ls=ls, label=f"{component} ({p['value']:.0f} candidates)")
        ax.set_ylabel('Candidates / 1.6 MeV')
        ax.set_ylim(0, 1.65 * max(upper.max(), max(row['expected']), max(row['shared_expected'])))
        ax.legend(loc='upper right', fontsize=10.5, bbox_to_anchor=(1, .90))
        gof = row['gof']
        ax.text(.98, .96, r'Independent $\chi^2$/ndof  '
                + format_gof(gof, 'pearson_chi2', 'nominal_ndof'),
                transform=ax.transAxes, ha='right', va='top', fontsize=12)
        flags = [name for name, p in row['parameters'].items() if p['at_boundary']]
        notes = ['At bounds ' + ', '.join(flags)] if flags else []
        if not row['fit']['covariance_ok']:
            notes.append('Covariance flagged')
        if notes:
            fig.text(.15, .025, ' · '.join(notes), fontsize=10)
        for expected, color, marker in (
            (row['expected'], FIT_COLOR, 'o'), (row['shared_expected'], SHARED_COLOR, 'x'),
        ):
            res.plot(mass_centers, poisson_deviance_residual(observed, expected),
                     marker, ms=3.2, color=color)
        res.axhline(0, color='.5', lw=.8)
        res.set(xlabel=r'$m(K^+K^-)$ [GeV]', ylabel='Deviance\nresidual',
                xlim=(mass_edges[0], mass_edges[-1]))
        res.yaxis.label.set_size(15)
        save(fig, 'mass_' + row['label'], title)

    def points(ax, y, yerr, visible, color, marker, label):
        ax.errorbar(centers[visible], np.asarray(y)[visible], xerr=widths[visible] / 2,
                    yerr=None if yerr is None else np.asarray(yerr)[..., visible],
                    fmt=marker, ms=4, color=color, capsize=2, label=label)

    def flags(ax, y, name, visible):
        flagged = visible & np.array([
            row['parameters'][name]['at_boundary'] or not row['fit']['covariance_ok'] for row in rows
        ])
        if flagged.any():
            ax.scatter(centers[flagged], y[flagged], marker='D', s=80, facecolors='none',
                       edgecolors='#AD3926', zorder=5, label='Bound or covariance flag')

    for view, domain in [('full', (-.05, .50)), ('core', (-.01, .01))]:
        visible = (ctau_edges[:-1] >= domain[0]) & (ctau_edges[1:] <= domain[1])
        for density, name in [(False, 'yields'), (True, 'yield_density')]:
            fig, axes = plt.subplots(2, 1, figsize=(9, 8.1), sharex=True)
            fig.subplots_adjust(left=.18, right=.97, bottom=.12, top=.88, hspace=.13)
            cms(axes[0])
            scale = widths if density else np.ones_like(widths)
            unit = 'cm' if density else 'bin'
            for ax, param, component in zip(axes, ('Nsig', 'Nbkg'), ('Signal', 'Background')):
                shared = [row['shared_yields'][param] for row in rows]
                y = np.array([row['parameters'][param]['value'] for row in rows]) / scale
                errors = np.array([yield_errors(row, param) for row in rows]).T / scale
                points(ax, np.array([p['value'] for p in shared]) / scale,
                       np.array([p['error'] for p in shared]) / scale,
                       visible, SHARED_COLOR, 'x', 'Shared shape')
                points(ax, y, errors, visible, FIT_COLOR, 'o', 'Independent')
                flags(ax, y, param, visible)
                ax.set_ylabel(f'{component} / {unit}')
            axes[0].legend(loc='best', fontsize=10)
            axes[-1].set(xlabel=r'Signed $c\tau(\phi)$ [cm]', xlim=domain)
            save(fig, f'{name}_{view}', f'Fitted signal and background counts per {unit} ({view})')

        fig, axes = plt.subplots(2, 2, figsize=(11, 8), sharex=True)
        fig.subplots_adjust(left=.125, right=.96, bottom=.13, top=.88, hspace=.16, wspace=.34)
        cms(axes[0, 0])
        for ax, name, factor, label in zip(
            axes.flat, SHAPES, (1000, 1000, 1, 1),
            ('Voigtian mean [MeV]', r'Gaussian $\sigma$ [MeV]',
             r'Background exponent $p$', r'Background slope $a_1$ [GeV$^{-1}$]'),
        ):
            params = [row['parameters'][name] for row in rows]
            y = factor * np.array([p['value'] for p in params])
            yerr = factor * np.array([p['error'] for p in params])
            ax.axhline(factor * payload['shared_shapes'][name]['value'],
                       color=SHARED_COLOR, ls='-.', lw=1.4, label='Shared shape')
            points(ax, y, yerr, visible, FIT_COLOR, 'o', 'Independent')
            flags(ax, y, name, visible)
            ax.set_ylabel(label, fontsize=16)
            ax.ticklabel_format(useOffset=False, axis='y')
            ax.set_xlim(domain)
            if name == 'phi_sigma':
                ax.legend(loc='best', fontsize=9)
        for ax in axes[-1]:
            ax.set_xlabel(r'Signed $c\tau(\phi)$ [cm]')
        save(fig, f'mass_shape_parameters_{view}', f'Mass-shape parameters ({view})')

    fig, axes = plt.subplots(2, 1, figsize=(9, 8.1), sharex=True)
    fig.subplots_adjust(left=.16, right=.97, bottom=.12, top=.88, hspace=.13)
    cms(axes[0])
    visible = np.ones(len(rows), dtype=bool)
    for key, pearson, ndof, color, marker, label in (
        ('shared_gof', 'pearson_chi2_expected_ge_5', 'conditional_ndof', SHARED_COLOR, 'x', 'Shared shape'),
        ('gof', 'pearson_chi2', 'nominal_ndof', FIT_COLOR, 'o', 'Independent'),
    ):
        values = [row[key] for row in rows]
        ratio = [p[pearson] / p[ndof] if p[ndof] > 0 else np.nan for p in values]
        deviance = [p['poisson_deviance'] for p in values]
        for ax, y in zip(axes, (ratio, deviance)):
            points(ax, y, None, visible, color, marker, label)
    axes[0].axhline(1, color='.5', lw=.8)
    axes[0].set_ylabel(r'Pearson $\chi^2$/ndof', fontsize=17)
    axes[0].legend(loc='best', fontsize=11)
    axes[1].set(xlabel=r'Signed $c\tau(\phi)$ [cm]', ylabel='Poisson deviance',
                xlim=(ctau_edges[0], ctau_edges[-1]))
    save(fig, 'fit_quality', 'Mass goodness of fit vs signed cτ')
    return figures


def ctau_label(row):
    lo, hi = row['ctau_range_cm']
    closing = ']' if hi == CTAU_EDGES[-1] else ')'
    return f'[{lo:g}, {hi:g}{closing}'


def format_gof(record, statistic, ndof):
    return f'{record[statistic]:.1f}/{record[ndof]}' if record[ndof] > 0 else 'n/a'


def yield_errors(row, param):
    p = row['parameters'][param]
    profile = row['profile_signal_yield'] if param == 'Nsig' else None
    if profile and profile['valid']:
        return p['value'] - profile['lower']['value'], profile['upper']['value'] - p['value']
    return p['error'], p['error']


def write_summary(payload, figures, output_dir):
    rows = payload['bins']
    fields = ['bin', 'ctau_low_cm', 'ctau_high_cm', 'candidates']
    for name in PARAMETERS:
        fields.extend((name, f'{name}_hesse_error', f'{name}_at_bound'))
    fields.extend(('status', 'covQual', 'covariance_ok', 'profile_lower', 'profile_upper',
                   'pearson_chi2', 'nominal_ndof', 'poisson_deviance',
                   'shared_pearson_chi2', 'shared_conditional_ndof'))
    with (output_dir / 'parameters.csv').open('w', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(fields)
        for row in rows:
            values = [row['label'], *row['ctau_range_cm'], row['candidates']]
            for name in PARAMETERS:
                p = row['parameters'][name]
                values.extend((p['value'], p['error'], p['at_boundary']))
            profile = row['profile_signal_yield']
            values.extend(row['fit'][field] for field in ('status', 'covQual', 'covariance_ok'))
            values.extend(profile[side]['value'] if profile and profile['valid'] else ''
                          for side in ('lower', 'upper'))
            values.extend(row['gof'][field] for field in ('pearson_chi2', 'nominal_ndof', 'poisson_deviance'))
            values.extend(row['shared_gof'][field] for field in ('pearson_chi2_expected_ge_5', 'conditional_ndof'))
            writer.writerow(values)

    independent_chi2 = sum(row['gof']['pearson_chi2'] for row in rows)
    independent_ndof = sum(row['gof']['nominal_ndof'] for row in rows)
    deviance = sum(row['gof']['poisson_deviance'] for row in rows)
    old = payload['shared_global_gof']
    converged = sum(row['fit']['covariance_ok'] for row in rows)

    def sigma_at(bound):
        result = []
        for row in rows:
            p = row['parameters']['phi_sigma']
            if p['at_boundary'] and abs(p['value'] - p[bound]) < abs(p['value'] - p['max' if bound == 'min' else 'min']):
                result.append(ctau_label(row))
        return ', '.join(result) or 'none'

    poor = [ctau_label(row) for row in rows if row['gof']['pvalue_approx'] is not None
            and row['gof']['pvalue_approx'] < .01]
    center = rows[8]
    cs, cp = center['shared_yields']['Nsig'], center['parameters']['Nsig']
    central_gof = format_gof(center['gof'], 'pearson_chi2', 'nominal_ndof')
    central_old = format_gof(center['shared_gof'], 'pearson_chi2_expected_ge_5', 'conditional_ndof')
    lines = [
        '# Independent φ mass fits in 22 signed cτ bins', '',
        f'The 22 unbinned extended mass fits use all {payload["n_candidates"]:,} unweighted '
        'candidates from the saved shared-shape fit. The mass domain is 0.99–1.07 GeV. '
        'The stored signed beamSpotV cτ spans −0.05 to 0.50 cm, with 0.0025 cm bins around zero. '
        '[Shared-shape baseline](../data_yields_phi_coarse/Phi/yields.json)', '',
        'Each bin fits its two yields, the Voigtian mean and Gaussian σ, and the threshold-power '
        'background exponent and exponential slope. The Voigtian natural width is fixed at '
        '4.249 MeV, the threshold is fixed at 0.987354 GeV, and the Gaussian σ range is 0.2–5 MeV. '
        'Four deterministic starting points probe local minima. The output retains per-bin HESSE '
        'covariance and signal-yield profiles when the signal estimate lies within two HESSE errors '
        'of zero or the covariance is flagged.', '',
        f'The aggregate Pearson χ²/nominal ndof is **{independent_chi2:.1f}/{independent_ndof}** '
        f'for independent fits and **{old["global_pearson_chi2_expected_ge_5"]:.1f}/{old["pearson_ndof"]}** '
        f'for the shared fit. The corresponding all-cell Poisson deviances are **{deviance:.1f}** '
        f'and **{old["global_poisson_deviance"]:.1f}**. The Pearson calculation uses each model’s '
        'mass cells with expected counts of at least five. The independent fit subtracts six '
        'parameters per cτ bin. Per-bin shared-shape comparisons are conditional and subtract '
        'two yields. The Pearson degrees of freedom and p-values are approximate diagnostics, '
        'particularly for sparse bins and fits at parameter bounds.', '',
        f'In [0, 0.0025) cm, χ²/ndof changes from **{central_old}** to **{central_gof}** '
        f'and the fitted signal yield from **{cs["value"]:.1f} ± {cs["error"]:.1f}** '
        f'to **{cp["value"]:.1f} ± {cp["error"]:.1f}**. '
        f'The independent Gaussian σ is {1000 * center["parameters"]["phi_sigma"]["value"]:.2f} MeV there.', '',
        f'{converged}/22 bins have status 0, covariance quality 3, EDM below 10⁻⁴ and a '
        f'positive-definite covariance. σ reaches 5 MeV in {sigma_at("max")} cm. '
        f'It reaches 0.2 MeV in {sigma_at("min")} cm. The nominal per-bin Pearson '
        f'p-value falls below 0.01 in {", ".join(poor) or "none"} cm.', '',
        f'The summed fitted single-φ yield is '
        f'**{payload["independent_signal_yield_sum"]:.1f} ± '
        f'{payload["independent_signal_yield_sum_local_hesse_error"]:.1f}** '
        f'with a local HESSE error from disjoint candidate bins. The shared-shape result is '
        f'**{payload["shared_signal_yield_sum"]:.1f} ± '
        f'{payload["shared_signal_yield_sum_hesse_error"]:.1f}** '
        'using its full covariance. The two estimates use the same data. '
        'The quoted uncertainties describe the fitted mass models.', '',
        'Yield plots show counts per cτ bin and counts per cm using the actual bin widths. '
        'Independent error bars use marginal HESSE errors, with profile endpoints for signal yields '
        'where the scan is valid. The scan reoptimizes the nuisance parameters at fixed signal yield '
        'and uses ΔNLL = 0.5 or the physical endpoint. Open diamonds flag bounds or covariance issues.', '',
        '[Results and covariance matrices](fit_summary.json) · [Parameter table](parameters.csv) '
        '· [RooFit workspaces and fit results](mass_fits.root)', '',
        '## Reproduce', '', "```" + 'bash',
        'source /cvmfs/sft.cern.ch/lcg/views/LCG_109a/x86_64-el9-gcc13-opt/setup.sh',
        'python3 -m scripts.jjp_ctau.mass.independent_shapes \\',
        '  --baseline-dir analysis_outputs/ctau_mass_extracted_20261203/data_yields_phi_coarse/Phi \\',
        '  --output-dir /tmp/chiw/phi_independent_fresh',
        "```", '', '## Figure gallery', '',
    ]
    for name, title in sorted(figures.items(), key=lambda item: item[0].startswith('mass_bin')):
        lines.extend((f'### {title}', '', f'![{title}]({name}.png)', f'[PDF]({name}.pdf)', ''))
    (output_dir / 'README.md').write_text('\n'.join(lines))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--baseline-dir', required=True, type=Path)
    parser.add_argument('--output-dir', required=True, type=Path)
    args = parse_options(parser, argv)
    args.output_dir.mkdir(parents=True, exist_ok=False)
    payload = run_fits(args.baseline_dir, args.output_dir)
    summary = args.output_dir / 'fit_summary.json'
    summary.write_text(json.dumps(payload, indent=2, allow_nan=False) + '\n')
    figures = render_plots(payload, args.output_dir)
    write_summary(payload, figures, args.output_dir)


if __name__ == '__main__':
    main()

\n