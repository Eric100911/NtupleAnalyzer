#!/usr/bin/env python3
"""Raw stored transverse decay-length diagnostics for selected JJP rows.

No weights, lifetime selection, normalization, sideband subtraction, or fits.
Signal/sideband windows are fixed diagnostic choices, not purity definitions.
Run with LCG 109a sourced, e.g. python3 -m scripts.jjp_ctau.studies.raw
--input ../jjp_data_selected.root --output-dir /tmp/chiw/raw_ctau_fresh.
Unprefixed scalar selected trees are accepted; raw candidate vectors are rejected
because choosing a new candidate would change the selected population.
"""
from __future__ import annotations
import argparse
from scripts.jjp_ctau.config import parse_options
import datetime
import json
from pathlib import Path
import subprocess
import sys
import numpy as np

from scripts.jjp_ctau.io.selected_ntuple import (
    FIELDS, LABELS, OBJECTS, SENTINELS, VIEWS, WINDOWS, load_selected, order_jpsi, valid,
)


def between(values, interval):
    return np.isfinite(values) & (values >= interval[0]) & (values <= interval[1])


def regions(data, obj):
    mass = data[f'{obj}_mass']
    definition = WINDOWS[obj]
    return {'inclusive': np.ones(len(mass), dtype=bool),
            'signal_window': between(mass, definition['signal']),
            'sidebands': np.logical_or.reduce([between(mass, w) for w in definition['sidebands']])}


def describe(values, errors, mask):
    values, errors = values[mask], errors[mask]
    good, good_err = valid(values), valid(errors) & (errors > 0)
    finite_errors = errors[good_err]
    summary = {'rows': int(mask.sum()), 'nonfinite': int((~np.isfinite(values)).sum()),
               'sentinel': int(np.isin(values, SENTINELS).sum()), 'valid_ctau': int(good.sum()), 'negative_ctau': int((good & (values < 0)).sum()), 'negative_ctau_fraction': float((good & (values < 0)).sum() / good.sum()) if good.sum() else None,
               'ctauErr': {'valid_positive': int(good_err.sum()),
                           'nonfinite': int((~np.isfinite(errors)).sum()),
                           'sentinel': int(np.isin(errors, SENTINELS).sum()),
                           'finite_nonpositive': int((np.isfinite(errors) & (errors <= 0)).sum()),
                           'quantiles_0_16_50_84_100_cm': np.quantile(finite_errors, [0, .16, .5, .84, 1]).tolist() if len(finite_errors) else []}}
    summary['views'] = {}
    for name, (low, high, width) in VIEWS.items():
        summary['views'][name] = {'range_cm': [low, high], 'bin_width_cm': width,
                                 'underflow': int((good & (values < low)).sum()),
                                 'overflow': int((good & (values > high)).sum()),
                                 'in_range': int((good & (values >= low) & (values <= high)).sum())}
    return summary


def paired_exchange_diagnostic(data, permutations=200, seed=20261119):
    """Paired random-slot swap null; descriptive only for selected marginals."""
    x, y = data['Jpsi_1_ctau'], data['Jpsi_2_ctau']
    mask = valid(x) & valid(y)
    x, y = x[mask], y[mask]
    if not len(x):
        return {'valid_pairs': 0, 'cdf_max_distance': None, 'permutation_pvalue': None}
    edges = np.r_[-np.inf, np.linspace(-.05, .10, 151), np.inf]
    ix = np.searchsorted(edges, x, side='right') - 1
    iy = np.searchsorted(edges, y, side='right') - 1
    nbin = len(edges)-1
    def statistic(signs):
        delta = np.bincount(ix, weights=signs, minlength=nbin) - np.bincount(iy, weights=signs, minlength=nbin)
        return float(np.max(np.abs(np.cumsum(delta))) / len(x))
    observed = statistic(np.ones(len(x)))
    rng = np.random.default_rng(seed)
    exceed = sum(statistic(rng.choice([-1.,1.], size=len(x))) >= observed for _ in range(permutations))
    return {'valid_pairs': len(x), 'rows_excluded_pairwise': int((~mask).sum()),
            'histogram_cdf_max_distance': observed, 'permutations': permutations,
            'seed': seed, 'permutation_pvalue': (exceed+1)/(permutations+1),
            'binning': 'Signed ctau .001 cm boundaries [-.05,.10], plus both infinite flow bins; no lifetime truncation.',
            'null': 'Paired random exchange of the two selected Jpsi slots.',
            'interpretation': 'Selected marginal diagnostic, confounded by kinematics/selection/background; pT ordering is intrinsically nonexchangeable. Passing does not establish equal signal PDFs.'}


def plot(data, output, caption, jpsi_order='pt'):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import mplhep as hep
    from matplotlib.colors import LogNorm
    from scipy.stats import spearmanr
    hep.style.use(hep.style.CMS)
    plt.rcParams.update({'font.size': 14, 'axes.labelsize': 15, 'legend.fontsize': 11})
    paths = []
    labels = LABELS if jpsi_order == 'pt' else (r'J/psi source slot 1', r'J/psi source slot 2', r'Phi')
    def finish(fig, axes, name):
        for ax in np.atleast_1d(axes).flat:
            hep.cms.label(caption, data=True, ax=ax, loc=0, fontsize=14, com=None, rlabel='')
        fig.subplots_adjust(left=.12, right=.94, bottom=.14, top=.82, wspace=.38)
        for extension in ('png', 'pdf'):
            path = output / f'{name}.{extension}'
            fig.savefig(path, dpi=150)
            paths.append(str(path))
        plt.close(fig)
    for view, (low, high, width) in VIEWS.items():
        bins = np.linspace(low, high, round((high-low)/width)+1)
        for obj, label in zip(OBJECTS, labels):
            fig, ax = plt.subplots(figsize=(8, 6))
            vals = data[f'{obj}_ctau']
            for region, mask in regions(data, obj).items():
                selected = vals[mask & valid(vals)]
                ax.hist(selected, bins=bins, histtype='step', linewidth=1.6,
                        label=f'{region.replace("_", " ")} (N={mask.sum()})')
            ax.set(xlabel=label + r' $c\tau$ [cm]', ylabel=f'Candidates / {width:g} cm', yscale='log', xlim=(low, high), ylim=(.5, None))
            ax.legend(loc='upper right')
            finish(fig, ax, f'{obj}_{view}')
        for region in ('inclusive', 'signal_window', 'sidebands'):
            fig, ax = plt.subplots(figsize=(8, 6))
            for obj, label in zip(OBJECTS, labels):
                vals = data[f'{obj}_ctau']; mask = regions(data, obj)[region]
                ax.hist(vals[mask & valid(vals)], bins=bins, histtype='step', linewidth=1.6, label=label + f' (N={mask.sum()})')
            ax.set(xlabel=r'$c\tau$ [cm]', ylabel=f'Candidates / {width:g} cm', yscale='log', xlim=(low, high), ylim=(.5, None))
            ax.legend(loc='upper right', title=region.replace('_', ' '))
            finish(fig, ax, f'comparison_{region}_{view}')
    correlations = {}
    pairs = [(f'{obj}_mass', f'{obj}_ctau', WINDOWS[obj]['domain'], [-.05, .10]) for obj in OBJECTS]
    pairs += [(f'{a}_ctau', f'{b}_ctau', [-.05,.10], [-.05,.10]) for a,b in (('Jpsi_1','Jpsi_2'),('Jpsi_1','Phi'),('Jpsi_2','Phi'))]
    for xkey, ykey, xr, yr in pairs:
        x, y = data[xkey], data[ykey]; mask = valid(x) & valid(y)
        corr = float(np.corrcoef(x[mask],y[mask])[0,1]) if mask.sum() > 1 and np.std(x[mask]) > 0 and np.std(y[mask]) > 0 else None
        name = f'{xkey}_vs_{ykey}'
        correlations[name] = {'valid_pairs': int(mask.sum()), 'pearson_all_valid': corr, 'spearman_all_valid': float(spearmanr(x[mask], y[mask]).statistic) if corr is not None else None, 'interpretation': 'Raw selected mass-domain diagnostic; backgrounds and finite-domain truncation prevent signal factorization inference.'}
        fig, ax = plt.subplots(figsize=(8,6))
        counts = ax.hist2d(x[mask], y[mask], bins=60, range=[xr,yr], norm=LogNorm(vmin=1))
        fig.colorbar(counts[3], ax=ax, label='Candidates')
        ax.set(xlabel=xkey + (' [GeV]' if xkey.endswith('mass') else ' [cm]'), ylabel=ykey+' [cm]')
        finish(fig, ax, name)
    return paths, correlations


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True)
    parser.add_argument('--tree', default='selected')
    parser.add_argument('--output-dir', required=True)
    parser.add_argument('--max-entries', type=int)
    parser.add_argument('--jpsi-order', choices=('stored', 'pt'), default='pt')
    parser.add_argument('--cms-caption', default='Work In Progress')
    args = parse_options(parser, argv)
    if args.max_entries is not None and args.max_entries <= 0:
        parser.error('--max-entries must be positive')
    output = Path(args.output_dir)
    output.mkdir(parents=True, exist_ok=False)
    data, source = load_selected(args.input, args.tree, args.max_entries, args.jpsi_order)
    source.update({'input': str(Path(args.input).resolve()), 'input_bytes': Path(args.input).stat().st_size,
                   'input_mtime_ns': Path(args.input).stat().st_mtime_ns, 'argv': sys.argv,
                   'git_head': subprocess.check_output(['git', 'rev-parse', 'HEAD'], text=True).strip(),
                   'created_utc': datetime.datetime.now(datetime.timezone.utc).isoformat()})
    fit_domain = np.logical_and.reduce([between(data[f'{obj}_mass'], WINDOWS[obj]['domain']) for obj in OBJECTS])
    summary = {'provenance': source, 'mass_windows_GeV_inclusive_edges': WINDOWS,
               'ordering': args.jpsi_order + ': pt mode applies descending pt with stable ties, common permutation for mass, pt, px, py, pz, ctau, ctauErr; stored mode reproduces fit_splot source slots.',
               'population': 'Every input selected row; no recandidate selection or extra cuts. Individual mass windows use only that object mass.',
               'fit_domain_rows': int(fit_domain.sum()), 'fit_domain_definition': 'All three masses inside fit_splot default domain; count only, not an extra plotting cut.',
               'invalid_handling': 'Nonfinite and exact declared sentinels omitted only from relevant plotted variable; no ctauErr-based selection.',
               'sentinel_values': SENTINELS, 'weights': None, 'normalization': None,
               'objects': {obj: {reg: describe(data[f'{obj}_ctau'], data[f'{obj}_ctauErr'], mask) for reg, mask in regions(data,obj).items()} for obj in OBJECTS}}
    summary['all_selected_objects'] = summary['objects']
    data = {key: values[fit_domain] for key, values in data.items()}
    summary['population'] = 'All three masses inside fit_splot default domain; per-object signal and sideband masks are applied within this shared population. No lifetime selection.'
    summary['objects'] = {obj: {reg: describe(data[f'{obj}_ctau'], data[f'{obj}_ctauErr'], mask) for reg, mask in regions(data,obj).items()} for obj in OBJECTS}
    summary['fit_domain_definition'] = 'All three masses inside fit_splot default domain, inclusive edges; default plotting population.'
    summary['plots'], summary['correlations'] = plot(data, output, args.cms_caption, args.jpsi_order)
    (output/'summary.json').write_text(json.dumps(summary, indent=2, allow_nan=False)+'\n')
    print(json.dumps({'rows': source['rows_read'], 'jpsi_swaps': source['jpsi_swaps'], 'plots': len(summary['plots']), 'summary': str(output/'summary.json')}))
    return 0

if __name__ == '__main__':
    raise SystemExit(main())
