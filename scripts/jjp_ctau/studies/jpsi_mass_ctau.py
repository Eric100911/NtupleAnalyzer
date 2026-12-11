#!/usr/bin/env python3
"""Compare shared and cτ-dependent J/ψ mass shapes, with paired event bootstrap."""
import argparse
from scripts.jjp_ctau.config import parse_options
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import minimize
from scipy.special import erf, erfc, xlogy
from scipy.stats import chi2

from scripts.jjp_ctau.binning import bin_indices
from scripts.jjp_ctau.io.selected_ntuple import WINDOWS, order_jpsi
from scripts.jjp_ctau.mass.models import mass_shapes

EDGES = np.array([-.05, -.01, -.0075, -.005, -.003, -.002, -.001, -.0005, 0,
                  .0005, .001, .002, .003, .005, .0075, .01, .015, .02,
                  .03, .05, .075, .1, .15, .5])
MASS = np.linspace(2.9, 3.3, 81)
BINS = len(EDGES) - 1
CELLS = len(MASS) - 1
SLOTS = ('Jpsi_1', 'Jpsi_2')
LABELS = (r'Leading $J/\psi_1$', r'Subleading $J/\psi_2$', 'Stacked J/ψ')
SHAPES = ('mean_GeV', 'sigma_GeV', 'alpha_left', 'alpha_right', 'slope_per_GeV')
SCALE = np.array([.01, .01, 1., 1., 10.])
OFFSET = np.array([3.096, 0., 0., 0., 0.])
START = np.array([0., 2.5, 1.5, 1.5, -.2])
BOUNDS = [(-4.6, 5.4), (.3, 8.), (.1, 10.), (.1, 10.), (-5., 5.)]
FIT_TYPES = ('shared', 'independent')


def mass_components(shape, mass, density=False):
    """Analytic Crystal Ball (nL=nR=5) and exponential on the mass domain."""
    mean, sigma, left, right, slope = (shape * SCALE + OFFSET).T[..., None]
    standardized = (np.r_[MASS[0], mass, MASS[-1]] - mean) / sigma
    def area(lo, hi):
        llo = np.maximum(-lo - left, 0)
        lhi = np.maximum(-hi - left, 0)
        rlo = np.maximum(lo - right, 0)
        rhi = np.maximum(hi - right, 0)

        def tail(alpha, near, far):
            base = 1 + alpha * near / 5
            log_ratio = np.log1p(alpha * (far - near) / (5 * base))
            return np.exp(-alpha**2 / 2) * 1.25 / alpha * base**-4 * -np.expm1(-4 * log_ratio)

        a = np.clip(lo, -left, right) / np.sqrt(2)
        b = np.clip(hi, -left, right) / np.sqrt(2)
        core = np.where(a >= 0, erfc(a) - erfc(b),
                        np.where(b <= 0, erfc(-b) - erfc(-a), erf(b) - erf(a)))
        return np.sqrt(np.pi / 2) * core + tail(left, lhi, llo) + tail(right, rlo, rhi)

    norm = area(standardized[..., :1], standardized[..., -1:])
    safe_slope = np.where(np.abs(slope) < 1e-8, 1e-8, slope)
    if density:
        t = standardized[..., 1:-1]
        cb = np.where(t < -left, np.exp(-left**2 / 2) *
                      (1 + left * np.maximum(-t - left, 0) / 5) ** -5,
                      np.where(t > right, np.exp(-right**2 / 2) *
                               (1 + right * np.maximum(t - right, 0) / 5) ** -5,
                               np.exp(-t**2 / 2)))
        exp = safe_slope * np.exp(safe_slope * (mass - MASS[0]))
        return cb / (norm * sigma), exp / np.expm1(safe_slope * np.ptp(MASS))
    exp = np.expm1(safe_slope * (mass - MASS[0])) / np.expm1(safe_slope * np.ptp(MASS))
    return area(standardized[..., 1:-2], standardized[..., 2:-1]) / norm, np.diff(exp, axis=-1)


def solve(counts, shared, start, retry=False):
    n = len(counts)
    totals = counts.sum(axis=1)
    # Per-bin scaling leaves the independent optima unchanged and balances the gradients.
    weights = counts / (max(1., totals.mean()) if shared else np.maximum(1, totals)[:, None])
    shape_count = 1 if shared else n
    shifts = np.eye(5) * 1e-5

    def objective(flat):
        shapes = flat[:5 * shape_count].reshape(shape_count, 5)
        frac = flat[5 * shape_count:, None]
        sig, bkg = mass_components(shapes, MASS)
        prob = frac * sig + (1 - frac) * bkg
        with np.errstate(divide='raise', invalid='raise'):
            score = -weights / prob
            plus_s, plus_b = mass_components((shapes[:, None] + shifts).reshape(-1, 5), MASS)
            minus_s, minus_b = mass_components((shapes[:, None] - shifts).reshape(-1, 5), MASS)
            ds = (plus_s - minus_s).reshape(shape_count, 5, CELLS) / 2e-5
            db = (plus_b - minus_b).reshape(shape_count, 5, CELLS) / 2e-5
            shape_grad = np.sum(score[:, None] *
                                (frac[:, None] * ds + (1 - frac[:, None]) * db), axis=-1)
            if shared:
                shape_grad = shape_grad.sum(axis=0)
            fraction_grad = np.sum(score * (sig - bkg), axis=-1)
        return -np.sum(weights * np.log(prob)), np.r_[shape_grad.ravel(), fraction_grad]

    bounds = BOUNDS * shape_count + [(0., 1.)] * n
    result = minimize(objective, start, jac=True, method='L-BFGS-B', bounds=bounds,
                      options={'maxiter': 1600 if retry else 850, 'ftol': 2e-12, 'gtol': 2e-6,
                               'maxls': 40})
    return result


def unpack(flat, shared):
    k = 1 if shared else BINS
    return np.broadcast_to(flat[:5*k].reshape(k, 5), (BINS, 5)), flat[5*k:]


def expected(flat, counts, shared):
    shape, fraction = unpack(flat, shared)
    signal, background = mass_components(shape, MASS)
    yield_pair = np.stack([fraction, 1 - fraction], axis=-1) * counts.sum(axis=1)[:, None]
    components = np.stack([signal, background], axis=1) * yield_pair[..., None]
    return yield_pair, components


def fit_models(counts):
    shared = solve(counts, True, np.r_[START, np.full(BINS, .65)], retry=True)
    local_start = np.r_[np.tile(shared.x[:5], BINS), shared.x[5:]]
    local = solve(counts, False, local_start, retry=True)
    alternate = solve(counts, False, np.r_[np.tile(START, BINS), np.full(BINS, .55)], retry=True)
    # Every bin factorizes, so pick the better independently attained minimum in each.
    local_shapes, frac = unpack(local.x, False)
    alt_shapes, alt_frac = unpack(alternate.x, False)
    _, first = expected(local.x, counts, False)
    _, second = expected(alternate.x, counts, False)
    use_alt = np.sum(xlogy(counts, second.sum(axis=1) / first.sum(axis=1)), axis=1) > 0
    start = np.r_[np.where(use_alt[:, None], alt_shapes, local_shapes).ravel(),
                  np.where(use_alt, alt_frac, frac)]
    refined = solve(counts, False, start, retry=True)
    return shared, refined


def load_data(path, tree_name="selected", max_entries=None):
    from ntuple_analyzer.datasets.selected import load_selected, open_selected

    with open_selected(path) as root:
        branches = set(root[tree_name].keys())
    event_id = next((name for name in ('evtNum', 'eventNum', 'event', 'Event', 'evt', 'eventId', 'eventID', 'evtId') if name in branches), None)
    if {'runNum', 'lumiNum'}.issubset(branches) and event_id:
        id_columns = ['runNum', 'lumiNum', event_id]
    else:
        id_columns = []
    fields = ['Phi_mass'] + [f'{slot}_{field}' for slot in SLOTS
                                for field in ('mass', 'ctau', 'pt')]
    data, metadata = load_selected(path, tree_name, max_entries, jpsi_order='stored',
                                   columns=fields, extra_columns=id_columns)
    selected = np.ones(metadata['rows_read'], dtype=bool)
    for role in (*SLOTS, 'Phi'):
        lo, hi = WINDOWS[role]['domain']
        selected &= (data[f'{role}_mass'] >= lo) & (data[f'{role}_mass'] <= hi)
    columns = {name: data[name][selected] for name in fields}
    ordered, swaps = order_jpsi(columns, ('mass', 'ctau', 'pt'))
    mass, ctau = [np.stack([ordered[f'{slot}_{field}'] for slot in SLOTS])
                  for field in ('mass', 'ctau')]
    ctau_bins = np.stack([bin_indices(values, EDGES) for values in ctau])
    mass_bins = np.clip(np.searchsorted(MASS, mass, side='right') - 1, 0, CELLS - 1)
    cell = np.where(ctau_bins >= 0, ctau_bins * CELLS + mass_bins, -1)
    if id_columns:
        ids = np.rec.fromarrays([data[name][selected] for name in id_columns])
        groups = np.unique(ids, return_inverse=True)[1]
    else:
        groups = np.arange(selected.sum())
    provenance = dict(selected_rows=int(selected.sum()), pt_swaps=swaps,
                      event_id_branches=id_columns, event_groups=int(groups.max()+1),
                      in_ctau_range=(ctau_bins >= 0).sum(axis=1).tolist(),
                      ctau_underflow=(ctau < EDGES[0]).sum(axis=1).tolist(),
                      ctau_overflow=(ctau > EDGES[-1]).sum(axis=1).tolist(),
                      nonfinite_ctau=(~np.isfinite(ctau)).sum(axis=1).tolist())
    return cell, groups, provenance


def histograms(cells, row_weights):
    return np.array([np.bincount(role[role >= 0], weights=row_weights[role >= 0],
                                minlength=BINS * CELLS).reshape(BINS, CELLS) for role in cells])


def check_roofit():
    import ROOT

    rng = np.random.default_rng(34)
    mass, sig, bkg, keep, _ = mass_shapes('Jpsi_1')
    parameters = {var.GetName(): var for var in keep}
    names = ('jpsi_mean', 'jpsi_sigma', 'jpsi_alpha_l', 'jpsi_alpha_r', 'jpsiJpsi_1_bkg_slope')
    norm = ROOT.RooArgSet(mass)
    max_diff = 0.
    points = np.linspace(MASS[0], MASS[-1], 151)
    for shape in (START, *rng.uniform([-.5, .6, .4, .4, -3], [.5, 4, 4, 4, 3], (6, 5))):
        for name, value in zip(names, shape * SCALE + OFFSET):
            parameters[name].setVal(float(value))
        ref = []
        for point in points:
            mass.setVal(float(point))
            ref.append([sig.getVal(norm), bkg.getVal(norm)])
        curves = np.array(mass_components(shape[None], points, density=True))[:, 0]
        max_diff = max(max_diff, float(np.max(np.abs(curves - np.array(ref).T))))
        np.testing.assert_allclose(curves, np.array(ref).T, atol=1e-9, rtol=1e-9)
    return max_diff


def init_bootstrap(cells, groups, starts):
    global BOOTSTRAP_INPUTS
    BOOTSTRAP_INPUTS = cells, groups, starts


def bootstrap(seed):
    cells, groups, starts = BOOTSTRAP_INPUTS
    rng = np.random.default_rng(seed)
    weights = rng.poisson(1, groups.max() + 1)[groups]
    counts = histograms(cells, weights)
    fitted, statuses = [], []
    for slot, slot_starts in zip(counts, starts):
        role, ok = [], []
        for shared, start in zip((True, False), slot_starts):
            result = solve(slot, shared, start)
            if not result.success:
                result = solve(slot, shared, result.x, retry=True)
            role.append(result.x)
            ok.append(bool(result.success))
        fitted.append(role)
        statuses.append(ok)
    return counts.sum(axis=-1), fitted, np.asarray(statuses)


def residuals(obs, exp):
    return np.sign(obs-exp) * np.sqrt(np.maximum(0, 2*(xlogy(obs, obs/exp)-obs+exp)))


def diagnostics(obs, exp, shared):
    cells = exp >= 5
    pearson = np.sum(np.where(cells, (obs-exp)**2/exp, 0), axis=1)
    deviance = np.sum(residuals(obs, exp)**2, axis=1)
    used = cells.sum(axis=1)
    ndof = used - (2 if shared else 7)
    global_ndof = int(used.sum() - (2 * BINS + 5 if shared else 7 * BINS))
    return dict(pearson=pearson.tolist(), deviance=deviance.tolist(), used=used.tolist(),
                conditional_or_nominal_ndof=ndof.tolist(), global_pearson=float(pearson.sum()),
                global_ndof=global_ndof, global_deviance=float(deviance.sum()),
                global_p_approx=float(chi2.sf(pearson.sum(), global_ndof)))


def analyze(source, n_bootstrap, workers, tree_name="selected", max_entries=None):
    cells, groups, provenance = load_data(source, tree_name, max_entries)
    counts = histograms(cells, np.ones(len(groups)))
    fits = [fit_models(role) for role in counts]
    if not all(r.success for role in fits for r in role):
        raise RuntimeError('A central fit failed to converge')
    roofit_diff = check_roofit()
    print('Central minimizers:', [[(r.success, r.nit) for r in role] for role in fits], flush=True)
    starts = [[r.x for r in role] for role in fits]
    seeds = np.random.SeedSequence(20261208).generate_state(n_bootstrap)
    with ProcessPoolExecutor(max_workers=workers, initializer=init_bootstrap,
                             initargs=(cells, groups, starts)) as pool:
        records = list(pool.map(bootstrap, seeds))
    accepted = [record for record in records if record[2].all()]
    if len(accepted) < max(2, .9 * n_bootstrap):
        raise RuntimeError(f'Only {len(accepted)} of {n_bootstrap} bootstrap fits converged')
    print(f'Paired bootstrap completed: {len(accepted)}/{n_bootstrap}', flush=True)
    bootstrap_totals = np.asarray([r[0] for r in accepted])
    bootstrap_parameters = [r[1] for r in accepted]
    yield_samples = np.empty((len(accepted), 2, 2, BINS, 2))
    shape_samples = np.empty((len(accepted), 2, 2, BINS, 5))
    for replica, parameters in enumerate(bootstrap_parameters):
        for slot, role in enumerate(parameters):
            for j, flat in enumerate(role):
                shape, frac = unpack(flat, j == 0)
                shape_samples[replica, slot, j] = shape * SCALE + OFFSET
                yield_samples[replica, slot, j] = (
                    np.stack([frac, 1-frac], axis=-1) * bootstrap_totals[replica, slot, :, None]
                )
    roles = []
    for slot, role in enumerate(fits):
        variants = {}
        for j, fit in enumerate(role):
            shape, fraction = unpack(fit.x, j == 0)
            yields, components = expected(fit.x, counts[slot], j == 0)
            np.testing.assert_allclose(components.sum(axis=-1), yields, atol=1e-8)
            boundaries = np.any(np.isclose(shape, np.array(BOUNDS)[:, 0], atol=2e-4) |
                                np.isclose(shape, np.array(BOUNDS)[:, 1], atol=2e-4), axis=1)
            variants[FIT_TYPES[j]] = dict(
                shape=(shape * SCALE + OFFSET).tolist(), yields=yields.tolist(),
                components=components.tolist(), diagnostics=diagnostics(counts[slot], components.sum(axis=1), j == 0),
                success=bool(fit.success), optimizer_message=str(fit.message), shape_at_bound=boundaries.tolist(),
                yield_at_bound=np.isclose(fraction, 0, atol=1e-5).tolist(),
                shape_errors=shape_samples[:, slot, j].std(axis=0, ddof=1).tolist(),
                yield_errors=yield_samples[:, slot, j].std(axis=0, ddof=1).tolist(),
            )
        roles.append(variants)
    # Variance of a stacked histogram cell accounts for both tracks entering the same cell.
    occupied = cells >= 0
    identities = np.broadcast_to(groups, cells.shape)[occupied] * BINS * CELLS + cells[occupied]
    event_cells, multiplicity = np.unique(identities, return_counts=True)
    stacked_variance = np.bincount(event_cells % (BINS * CELLS), weights=multiplicity**2,
                                   minlength=BINS * CELLS).reshape(BINS, CELLS)
    return dict(source=str(source), provenance=provenance, edges_cm=EDGES.tolist(),
                mass_edges_GeV=MASS.tolist(), shape_names=SHAPES, counts=counts.tolist(),
                roles=roles, bootstrap_requested=n_bootstrap, bootstrap_accepted=len(accepted),
                bootstrap_seed=20261208, stacked_count_variance=stacked_variance.tolist(),
                bootstrap_optimizer_failures=(~np.asarray([r[2] for r in records])).sum(axis=0).tolist(),
                roofit_max_pdf_difference=roofit_diff), yield_samples, shape_samples


def render(output, summary, yield_samples, caption="Work In Progress"):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.lines import Line2D
    import mplhep as hep

    hep.style.use(hep.style.CMS)
    grid = np.linspace(MASS[0], MASS[-1], 801)
    width = MASS[1] - MASS[0]
    centers = (MASS[1:] + MASS[:-1]) / 2
    ctau_centers = (EDGES[1:] + EDGES[:-1]) / 2
    ctau_widths = np.diff(EDGES)
    colors = ('#A04D92', '#0072B2')
    component_colors = ('#009E73', '#D55E00')
    roles = summary['roles']
    observations = np.asarray(summary['counts'])
    bounds = np.array([r['independent']['shape_at_bound'] for r in roles])
    yields = np.array([[r[k]['yields'] for k in FIT_TYPES] for r in roles])
    binned = np.array([[r[k]['components'] for k in FIT_TYPES] for r in roles])
    shapes = np.array([[r[k]['shape'] for k in FIT_TYPES] for r in roles])
    curves = np.empty((*binned.shape[:-1], len(grid)))
    for slot in range(2):
        for j in range(2):
            standardized = (shapes[slot, j] - OFFSET) / SCALE
            curves[slot, j] = np.stack(mass_components(standardized, grid, density=True), axis=1)
    curves *= yields[..., None] * width

    def cms(ax):
        hep.cms.label(caption, ax=ax, data=True, loc=0, fontsize=11, rlabel='', pad=.15)

    for slot, label in enumerate(LABELS):
        stacked = slot == 2
        obs = observations.sum(axis=0) if stacked else observations[slot]
        observed_errors = np.sqrt(summary['stacked_count_variance'] if stacked else obs)
        display = curves.sum(axis=0) if stacked else curves[slot]
        prediction = (binned.sum(axis=0) if stacked else binned[slot]).sum(axis=2)
        with PdfPages(output / f'{("Jpsi_1", "Jpsi_2", "stacked")[slot]}_mass_spectra.pdf') as pdf:
            for start in range(0, BINS, 4):
                fig = plt.figure(figsize=(11.7, 8.3))
                outer = fig.add_gridspec(2, 2, left=.10, right=.97, bottom=.11, top=.84,
                                         hspace=.45, wspace=.25)
                for i, pos in zip(range(start, min(start + 4, BINS)), outer):
                    inner = pos.subgridspec(2, 1, height_ratios=(3, 1), hspace=.09)
                    ax = fig.add_subplot(inner[0])
                    res = fig.add_subplot(inner[1], sharex=ax)
                    plt.setp(ax.get_xticklabels(), visible=False)
                    ax.errorbar(centers, obs[i], observed_errors[i], fmt='o', ms=2.2,
                                color='black', lw=.7, zorder=4)
                    for j in range(2):
                        ax.plot(grid, display[j, i].sum(axis=0), color=colors[j], lw=1.4,
                                ls='--' if j == 0 else '-')
                        if stacked:
                            pull = (obs[i] - prediction[j, i]) / np.sqrt(np.maximum(1, summary['stacked_count_variance'][i]))
                        else:
                            pull = residuals(obs[i], prediction[j, i])
                        res.plot(centers, pull, 'x' if j == 0 else 'o', color=colors[j], ms=2)
                    for k, color in enumerate(component_colors):
                        ax.plot(grid, display[1, i, k], color=color, lw=1.15, ls=':')
                    close = ']' if i == BINS - 1 else ')'
                    subtitle = f'$c\\tau$ in [{EDGES[i]:g}, {EDGES[i+1]:g}{close} cm'
                    if not stacked:
                        info = roles[slot]['independent']['diagnostics']
                        subtitle += f"    $\\chi^2$/ndof {info['pearson'][i]:.1f}/{info['conditional_or_nominal_ndof'][i]}"
                    ax.set_title(subtitle, fontsize=11)
                    ax.set_ylabel('Candidates / 5 MeV', fontsize=9)
                    ax.set_ylim(0, 1.16 * max(np.max(obs[i] + observed_errors[i]), display[:, i].sum(axis=1).max()))
                    res.axhline(0, color='.55', lw=.7)
                    res.set(xlim=(MASS[0], MASS[-1]))
                    res.set_ylabel('Residual / error' if stacked else 'Deviance residual', fontsize=8)
                    res.set_xlabel(r'$m(\mu^+\mu^-)$ [GeV]', fontsize=10)
                    ax.tick_params(labelsize=8)
                    res.tick_params(labelsize=8)
                cms(fig.axes[0])
                fig.text(.97, .95, f'{label} mass spectra · cτ bins {start+1}–{min(start+4, BINS)}',
                         ha='right', fontsize=15)
                legend = [Line2D([], [], ls='', marker='o', color='black', label='Data'),
                          Line2D([], [], ls='--', color=colors[0], label='Shared shapes'),
                          Line2D([], [], ls='-', color=colors[1], label='Independent shapes')]
                legend += [Line2D([], [], ls=':', color=color, label=name)
                           for color, name in zip(component_colors, ('Independent signal', 'Independent background'))]
                fig.legend(handles=legend, loc='lower center', bbox_to_anchor=(.54, .022),
                           ncol=len(legend), frameon=False, fontsize=9)
                pdf.savefig(fig)
                plt.close(fig)

    def trend_page(pdf, label, metrics):
        fig, axes = plt.subplots(len(metrics), 2, figsize=(11.7, 8.3), squeeze=False, sharex='col')
        fig.subplots_adjust(left=.13, right=.96, bottom=.15, top=.83, hspace=.23, wspace=.25)
        cms(axes[0, 0])
        fig.text(.96, .95, label, ha='right', fontsize=16)
        for ax, title in zip(axes[0], ('Full signed cτ range', 'Central view')):
            ax.set_title(title, fontsize=12)
        for pair, (axis_label, values, errors, flagged) in zip(axes, metrics):
            for ax, (lo, hi) in zip(pair, ((-.05, .50), (-.01, .01))):
                visible = (EDGES[:-1] >= lo) & (EDGES[1:] <= hi)
                for j in range(2):
                    keep = visible & np.isfinite(values[j])
                    ax.errorbar(ctau_centers[keep], values[j, keep], xerr=ctau_widths[keep] / 2,
                                yerr=None if errors is None else errors[j, keep],
                                fmt='x' if j == 0 else 'o', color=colors[j], ms=3.5,
                                lw=1, label=FIT_TYPES[j].capitalize())
                if flagged is not None:
                    mark = visible & flagged & np.isfinite(values[1])
                    ax.scatter(ctau_centers[mark], values[1, mark], marker='D', s=38,
                               facecolors='none', edgecolors='#AD3926', zorder=5)
                ax.set_xlim(lo, hi)
                ax.ticklabel_format(axis='y', useOffset=False)
                ax.tick_params(labelsize=10)
            pair[0].set_ylabel(axis_label, fontsize=11)
        for ax in axes[-1]:
            ax.set_xlabel(r'Signed $c\tau$ [cm]', fontsize=12)
        handles, labels = axes[0, 0].get_legend_handles_labels()
        if any(metric[3] is not None for metric in metrics):
            handles.append(Line2D([], [], ls='', marker='D', mfc='none', mec='#AD3926'))
            labels.append('Bound or sparse bin')
        fig.legend(handles, labels, loc='lower center', ncol=len(labels), fontsize=10,
                   bbox_to_anchor=(.55, .035))
        pdf.savefig(fig)
        plt.close(fig)

    with PdfPages(output / 'Jpsi_mass_ctau_trends.pdf') as pdf:
        for slot, label in enumerate(LABELS):
            stacked = slot == 2
            fit_yields = yields.sum(axis=0) if stacked else yields[slot]
            replicas = yield_samples.sum(axis=1) if stacked else yield_samples[:, slot]
            error = replicas.std(axis=0, ddof=1)
            bound = bounds.any(axis=0) if stacked else bounds[slot]
            yield_metrics = [(f'{name} [10³/cm]', fit_yields[..., j] / (1000 * ctau_widths),
                              error[..., j] / (1000 * ctau_widths), bound)
                             for j, name in enumerate(('Signal', 'Background'))]
            trend_page(pdf, f'{label} · mass-extracted yields', yield_metrics)
            if stacked:
                signal = curves.sum(axis=0)[:, :, 0]
                cumul = np.cumsum((signal[..., 1:] + signal[..., :-1]) / 2, axis=-1)
                halfwidth = np.empty((2, BINS))
                for j in range(2):
                    for i in range(BINS):
                        if cumul[j, i, -1] <= 0:
                            halfwidth[j, i] = np.nan
                            continue
                        low, high = np.interp([.16, .84], np.r_[0, cumul[j, i] / cumul[j, i, -1]], grid)
                        halfwidth[j, i] = 1000 * (high - low) / 2
                peak = np.where(signal.max(axis=-1) > 0, 1000 * grid[np.argmax(signal, axis=-1)], np.nan)
                summary['stacked_signal_peak_MeV'] = peak.tolist()
                summary['stacked_central_68_halfwidth_MeV'] = halfwidth.tolist()
                trend_page(pdf, f'{label} · fitted signal mixture', [
                    ('Peak [MeV]', peak, None, bound),
                    ('Central 68% half-width [MeV]', halfwidth, None, bound),
                ])
            else:
                role = roles[slot]
                errors = np.array([role[k]['shape_errors'] for k in FIT_TYPES])
                names = ('Peak mean [MeV]', 'Core width [MeV]', 'Left tail α', 'Right tail α',
                         r'Background slope [GeV$^{-1}$]')
                metrics = [(name, shapes[slot, :, :, i] * factor, errors[..., i] * factor, bound)
                           for i, (name, factor) in enumerate(zip(names, (1000, 1000, 1, 1, 1)))]
                for start in (0, 2, 4):
                    trend_page(pdf, f'{label} · mass-shape parameters', metrics[start:start + 2])
                diag = [role[k]['diagnostics'] for k in FIT_TYPES]
                ndof = np.array([item['conditional_or_nominal_ndof'] for item in diag])
                pearson = np.array([item['pearson'] for item in diag])
                ratio = np.divide(pearson, ndof, out=np.full_like(pearson, np.nan), where=ndof > 0)
                trend_page(pdf, f'{label} · mass fit quality', [
                    ('Pearson χ²/ndof', ratio, None, bound | (ndof <= 0).any(axis=0)),
                    ('Poisson deviance', np.array([item['deviance'] for item in diag]), None, bound),
                ])


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--output-dir', type=Path, required=True)
    parser.add_argument('--bootstrap', type=int, default=240)
    parser.add_argument('--workers', type=int, default=10)
    args = parse_options(parser, argv)
    from ntuple_analyzer.mass_lifetime.binned_mass import fit_jpsi_mass_ctau

    fit_jpsi_mass_ctau(args.input, args.output_dir, bootstrap_replicas=args.bootstrap,
                      workers=args.workers, make_plots=True)


if __name__ == '__main__':
    main()
