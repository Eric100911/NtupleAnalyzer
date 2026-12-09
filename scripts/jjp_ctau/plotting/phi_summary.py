#!/usr/bin/env python3
"""Summarize saved independent φ mass fits and compare cτ trends at two scales."""
from __future__ import annotations

import argparse
from scripts.jjp_ctau.config import parse_options
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
import mplhep as hep
import numpy as np
from scipy.integrate import simpson
from scipy.stats import chi2

from scripts.jjp_ctau.mass.independent_shapes import (
    FIT_COLOR, SHARED_COLOR, SHAPES, ctau_label, format_gof, yield_errors,
)
from scripts.jjp_ctau.mc.subprocesses import poisson_deviance_residual

CURVES = (
    ('Independent total', FIT_COLOR, '-'),
    ('Signal', '#009E73', ':'),
    ('Background', '#D55E00', '--'),
    ('Shared-shape total', SHARED_COLOR, '-.'),
)
CTAU = r'Signed $c\tau(\phi)$ [cm]'


def evaluate_curves(independent_file, shared_file, rows, edges):
    import ROOT

    subdivisions = 24
    grid = np.linspace(edges[0], edges[-1], (len(edges) - 1) * subdivisions + 1)
    bin_width = edges[1] - edges[0]

    def component_curves(workspace, model_name, yields):
        mass = workspace.var('mass')
        model = workspace.pdf(model_name)
        norm = ROOT.RooArgSet(mass)
        curves = np.empty((2, grid.size))
        signal, background = model.pdfList().at(0), model.pdfList().at(1)
        for j, value in enumerate(grid):
            mass.setVal(value)
            for density, count, curve in zip((signal, background), yields, curves):
                curve[j] = density.getVal(norm) * count * bin_width
        return curves

    shared = shared_file.Get('workspace')
    curves = []
    max_difference = 0.
    cell_indices = np.arange(len(edges) - 1)[:, None] * subdivisions + np.arange(subdivisions + 1)
    for row in rows:
        label = row['label']
        independent = independent_file.Get(f'{label}/workspace')
        signal, background = component_curves(
            independent, 'mass_model', [row['parameters'][p]['value'] for p in ('Nsig', 'Nbkg')]
        )
        shared_total = component_curves(
            shared, f'mass_{label}', [row['shared_yields'][p]['value'] for p in ('Nsig', 'Nbkg')]
        ).sum(axis=0)
        projected = np.array([signal + background, signal, background, shared_total])
        # A curve is drawn in candidates per mass bin. Integrating its density
        # over each mass cell should recover the saved binned expectations.
        integrated = simpson(projected[:, cell_indices], dx=bin_width / subdivisions, axis=-1) / bin_width
        reference = np.array([
            row[k] for k in ('expected', 'signal_expected', 'background_expected', 'shared_expected')
        ])
        np.testing.assert_allclose(integrated, reference, atol=1e-5, rtol=2e-4, err_msg=label)
        max_difference = max(max_difference, float(np.max(np.abs(integrated - reference))))
        curves.append(projected)
    print(f'Checked {len(rows)} saved spectra. Maximum curve-integral difference: {max_difference:.3g} candidates.')
    return grid, curves


def mass_pages(pdf, rows, mass_edges, grid, curves):
    centers = (mass_edges[:-1] + mass_edges[1:]) / 2
    for start in range(0, len(rows), 4):
        page_rows = rows[start:start + 4]
        fig = plt.figure(figsize=(11.7, 8.3))
        outer = fig.add_gridspec(2, 2, left=.10, right=.97, top=.83, bottom=.10,
                                 hspace=.49, wspace=.24)
        for row, projected, slot in zip(page_rows, curves[start:start + 4], outer):
            inner = slot.subgridspec(2, 1, height_ratios=(3, 1), hspace=.08)
            ax = fig.add_subplot(inner[0])
            res = fig.add_subplot(inner[1], sharex=ax)
            plt.setp(ax.get_xticklabels(), visible=False)
            obs = np.array(row['observed'])
            lower = .5 * chi2.ppf(.15865, 2 * np.maximum(obs, 1))
            lower[obs == 0] = 0
            upper = .5 * chi2.isf(.15865, 2 * (obs + 1))
            ax.errorbar(centers, obs, [obs - lower, upper - obs], fmt='o', color='black',
                        ms=2.4, lw=.75, zorder=3)
            for values, (_, color, style) in zip(projected, CURVES):
                ax.plot(grid, values, color=color, ls=style, lw=1.45)
            gof = format_gof(row['gof'], 'pearson_chi2', 'nominal_ndof')
            ax.set_title(f"$c\\tau$ in {ctau_label(row)} cm    $\\chi^2$/ndof {gof}", fontsize=12)
            ax.set_ylabel('Candidates / 1.6 MeV', fontsize=10)
            ax.set_ylim(0, 1.10 * max(upper.max(), projected.max()))
            res.axhline(0, color='.55', lw=.8)
            for key, color, marker in [('expected', FIT_COLOR, 'o'), ('shared_expected', SHARED_COLOR, 'x')]:
                res.plot(centers, poisson_deviance_residual(obs, row[key]), marker=marker,
                         linestyle='none', color=color, ms=2.6)
            res.set_xlim(mass_edges[0], mass_edges[-1])
            res.set_xlabel(r'$m(K^+K^-)$ [GeV]', fontsize=11)
            res.set_ylabel('Deviance\nresidual', fontsize=9)
            ax.tick_params(labelsize=9)
            res.tick_params(labelsize=9)
        hep.cms.label('Work In Progress', data=True, loc=0, ax=fig.axes[0], fontsize=12, rlabel='',
                      pad=.19)
        fig.text(.97, .948, f'φ mass fits  |  cτ bins {start + 1}–{start + len(page_rows)} of {len(rows)}',
                 ha='right', fontsize=15)
        handles = [Line2D([], [], marker='o', ls='', color='black', label='Data')]
        handles.extend(Line2D([], [], color=color, ls=style, label=name)
                       for name, color, style in CURVES)
        fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(.54, .017),
                   ncol=len(handles), fontsize=10, frameon=False)
        pdf.savefig(fig)
        plt.close(fig)


def trend_page(pdf, payload, specs, title, note):
    rows = payload['bins']
    edges = np.array(payload['ctau_edges_cm'])
    widths = np.diff(edges)
    x = edges[:-1] + widths / 2
    limits = [(float(edges[0]), float(edges[-1])), (-.05, .05)]
    fig, axes = plt.subplots(len(specs), 2, figsize=(11.7, 8.3), sharex='col', squeeze=False)
    fig.subplots_adjust(left=.13, right=.97, top=.83, bottom=.15, wspace=.20, hspace=.19)
    hep.cms.label('Work In Progress', data=True, loc=0, ax=axes[0, 0], fontsize=12, rlabel='', pad=.20)
    fig.text(.97, .95, title, ha='right', fontsize=16)
    for ax, heading in zip(axes[0], ['Full cτ range', r'Zoom $|c\tau|\leq0.05$ cm']):
        ax.set_title(heading, fontsize=12)
    for pair, (label, y, errors, reference, ref_errors, bound, flagged) in zip(axes, specs):
        y = np.array(y)
        for ax, (lo, hi) in zip(pair, limits):
            keep = (edges[:-1] >= lo) & (edges[1:] <= hi)
            xerr = widths[keep] / 2
            if np.ndim(reference):
                ax.errorbar(x[keep], np.asarray(reference)[keep], xerr=xerr,
                            yerr=None if ref_errors is None else np.asarray(ref_errors)[keep],
                            fmt='x', color=SHARED_COLOR, ms=4, lw=.9, label='Shared shape')
            else:
                ax.axhline(reference, color=SHARED_COLOR, ls='-.', lw=1.2, label='Shared shape')
            ax.errorbar(x[keep], y[keep], xerr=xerr, fmt='o', color=FIT_COLOR, ms=3.5, lw=1,
                        yerr=None if errors is None else np.asarray(errors)[..., keep],
                        label='Independent')
            if bound is not None:
                ax.axhline(bound, color='.40', ls=':', lw=1, label='5 MeV ceiling')
            if flagged is not None:
                mask = keep & flagged
                ax.scatter(x[mask], y[mask], s=45, marker='D', facecolors='none',
                           edgecolors='#A63427', zorder=5, label='Bound or covariance flag')
            ax.set_xlim(lo, hi)
            ax.ticklabel_format(useOffset=False, axis='y')
            ax.tick_params(labelsize=10)
        pair[0].set_ylabel(label, fontsize=11)
    for ax in axes[-1]:
        ax.set_xlabel(CTAU, fontsize=12)
    entries = {}
    for ax in axes[:, 0]:
        handles, labels = ax.get_legend_handles_labels()
        entries.update(zip(labels, handles))
    fig.legend(entries.values(), entries.keys(), loc='lower center', bbox_to_anchor=(.55, .059),
               ncol=len(entries), fontsize=10)
    fig.text(.13, .039, note + ' The two views use separate y-axis scales.', fontsize=9)
    pdf.savefig(fig)
    plt.close(fig)


def trend_specs(payload):
    rows = payload['bins']
    widths = 1000 * np.diff(payload['ctau_edges_cm'])
    yields = []
    for name, label in [('Nsig', 'Signal [10³/cm]'), ('Nbkg', 'Background [10³/cm]')]:
        old = [row['shared_yields'][name] for row in rows]
        yields.append((label, np.array([row['parameters'][name]['value'] for row in rows]) / widths,
                       np.array([yield_errors(row, name) for row in rows]).T / widths,
                       np.array([p['value'] for p in old]) / widths,
                       np.array([p['error'] for p in old]) / widths, None, None))
    local = [row['gof'] for row in rows]
    shared = [row['shared_gof'] for row in rows]
    goodness = [(r'Pearson $\chi^2$/ndof',
                   [p['pearson_chi2'] / p['nominal_ndof'] for p in local], None,
                   [p['pearson_chi2_expected_ge_5'] / p['conditional_ndof'] for p in shared],
                   None, None, None),
                ('Poisson deviance', [p['poisson_deviance'] for p in local], None,
                 [p['poisson_deviance'] for p in shared], None, None, None)]
    shapes = []
    labels = ('Voigtian mean [MeV]', r'Gaussian $\sigma$ [MeV]', 'Threshold exponent $p$',
              r'Exp. slope $a_1$ [GeV$^{-1}$]')
    for name, label, factor in zip(SHAPES, labels, (1000, 1000, 1, 1)):
        params = [row['parameters'][name] for row in rows]
        flags = np.array([p['at_boundary'] or not row['fit']['covariance_ok']
                          for p, row in zip(params, rows)])
        bound = 5. if name == 'phi_sigma' else None
        shapes.append((label, [factor * p['value'] for p in params],
                       [factor * p['error'] for p in params],
                       factor * payload['shared_shapes'][name]['value'], None, bound, flags))
    return yields, goodness, shapes


def main(argv=None):
    import ROOT

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fit-dir', type=Path, required=True)
    parser.add_argument('--shared-dir', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parse_options(parser, argv)
    if args.output.exists():
        parser.error(f'Output already exists: {args.output}')
    payload = json.loads((args.fit_dir / 'fit_summary.json').read_text())
    rows = payload['bins']
    mass_edges = np.array(payload['mass_edges_GeV'])
    hep.style.use(hep.style.CMS)
    ROOT.gROOT.SetBatch(True)
    ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.WARNING)
    ROOT.RooAbsReal.defaultIntegratorConfig().setEpsRel(1e-9)
    ROOT.RooAbsReal.defaultIntegratorConfig().setEpsAbs(1e-9)
    with ROOT.TFile.Open(str(args.fit_dir / 'mass_fits.root')) as individual:
        with ROOT.TFile.Open(str(args.shared_dir / 'mass_fit.root')) as baseline:
            grid, curves = evaluate_curves(individual, baseline, rows, mass_edges)
    yields, goodness, shapes = trend_specs(payload)
    with PdfPages(args.output, metadata={'Title': 'Phi mass fits and signed decay-length trends'}) as pdf:
        mass_pages(pdf, rows, mass_edges, grid, curves)
        trend_page(pdf, payload, yields, 'Signal and background yield densities',
                   'Each fitted yield is divided by its cτ bin width.')
        trend_page(pdf, payload, goodness, 'Mass fit quality',
                   'Pearson diagnostics subtract six parameters locally and two with shared shapes held fixed.')
        shape_note = 'Error bars show marginal Hessian errors. Open diamonds mark bounds or covariance flags.'
        trend_page(pdf, payload, shapes[:2], 'Signal mass-shape parameters', shape_note)
        trend_page(pdf, payload, shapes[2:], 'Background mass-shape parameters', shape_note)



if __name__ == '__main__':
    main()

\n