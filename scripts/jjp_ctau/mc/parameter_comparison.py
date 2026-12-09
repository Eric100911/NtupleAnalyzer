#!/usr/bin/env python3
"""Compare saved selected-MC ctau fits and correct variable-bin displays.

No optimizer is called. Length parameters are stored in cm and tabulated in um.
The density area is the original number of candidates, not one.
"""
from __future__ import annotations
import argparse
from scripts.jjp_ctau.config import parse_options
import copy
import csv
import datetime
import itertools
import json
from pathlib import Path
import sys
import numpy as np

REPO = Path(__file__).resolve().parents[3]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))
from scripts.jjp_ctau.lifetime.models import integrate_model

CLASSES = ('TPS', 'DPS_1', 'DPS_2_CS', 'DPS_2_G', 'SPS_CS', 'SPS_G')
OBJECTS = ('Jpsi_1', 'Jpsi_2', 'Phi')
LABELS = {'Jpsi_1': r'Leading $J/\psi$', 'Jpsi_2': r'Subleading $J/\psi$', 'Phi': r'$\phi$'}
LENGTH_PARAMETERS = ('mean', 'sigma', 'sigma2')


def bin_density(counts, edges):
    """Return N/dx and sqrt(N)/dx; preserve the count integral and length units."""
    counts, edges = np.asarray(counts, float), np.asarray(edges, float)
    if counts.ndim != 1 or edges.ndim != 1 or len(edges) != len(counts) + 1:
        raise ValueError('One scalar count per bin and one additional edge required')
    widths = np.diff(edges)
    if not np.all(np.isfinite(counts)) or np.any(counts < 0):
        raise ValueError('Finite nonnegative counts required')
    if not np.all(np.isfinite(edges)) or np.any(widths <= 0):
        raise ValueError('Finite increasing edges required')
    return counts / widths, np.sqrt(counts) / widths


def covariance_error(fit, parameter):
    """Only expose errors backed by a valid saved Hessian covariance."""
    if not fit.get('hessian_covariance_valid'):
        return None
    index = fit['param_names'].index(parameter)
    covariance = np.asarray(fit['covariance'], float)
    if not np.all(np.isfinite(covariance)) or covariance[index, index] < 0:
        return None
    error = float(np.sqrt(covariance[index, index]))
    if not np.isclose(error, fit['errors'][parameter], rtol=1e-10, atol=1e-14):
        raise ValueError('Saved error disagrees with covariance diagonal')
    return error


def build_comparison(source):
    """Re-express saved counts and predictions without changing fitted results."""
    edges = np.asarray(source['ctau_edges_cm'], float)
    widths = np.diff(edges)
    payload = {'ctau_edges_cm': edges.tolist(), 'fits': copy.deepcopy(source['fits']),
               'spectra': {}, 'parameters': [], 'pair_differences': [],
               'phi_zero_bins': [], 'common_kinematics': [], 'correlations': []}
    for sample in CLASSES:
        payload['spectra'][sample] = {}
        for obj in OBJECTS:
            population = source['populations'][sample][obj]
            counts = np.asarray(population['fit_counts'], float)
            density, error = bin_density(counts, edges)
            if counts.sum() != population['fit_domain_rows']:
                raise ValueError('Histogram/domain population mismatch')
            spectrum = {'counts': counts.tolist(), 'density_per_cm': density.tolist(),
                        'density_error_per_cm': error.tolist(), 'predictions_per_cm': {}}
            for n in ('1', '2'):
                fit = source['fits'][sample][obj][n]
                prediction = np.asarray(fit['predictions'], float)
                regenerated = fit['params']['norm'] * integrate_model(edges, fit['model'], fit['params'], fit['domain_cm'])
                if not np.allclose(prediction, regenerated, rtol=1e-12, atol=1e-12):
                    raise ValueError('Saved prediction not equal to finite-bin model integrals')
                spectrum['predictions_per_cm'][n] = (prediction / widths).tolist()
                row = {'subprocess': sample, 'object': obj, 'model': fit['model'],
                       'n_domain': population['fit_domain_rows'], 'chi2': fit['chi2'],
                       'ndof': fit['ndof'], 'pvalue': fit['pvalue'],
                       'poor_gof_p_lt_0_01': fit['poor_gof_p_lt_0_01'],
                       'numerical_status': fit['status'], 'covariance_valid': fit['hessian_covariance_valid']}
                for parameter, value in fit['params'].items():
                    scale = 1e4 if parameter in LENGTH_PARAMETERS else 1
                    name = parameter + ('_um' if parameter in LENGTH_PARAMETERS else '')
                    uncertainty = covariance_error(fit, parameter)
                    row[name] = value * scale
                    row[name + '_error'] = uncertainty * scale if uncertainty is not None else None
                payload['parameters'].append(row)
                if n == '2':
                    names = fit['param_names']
                    for a, b in (('sigma', 'sigma2'), ('sigma', 'fcore'), ('sigma2', 'fcore')):
                        payload['correlations'].append({'subprocess': sample, 'object': obj,
                            'parameter_a': a, 'parameter_b': b,
                            'correlation': fit['correlation'][names.index(a)][names.index(b)]})
            payload['spectra'][sample][obj] = spectrum
            total = population['selected_rows']
            common = population['common_bins']
            p = {'subprocess': sample, 'object': obj, 'selected_rows': total,
                 'outside_common_bins': population['kinematics_outside_common_bins']}
            for i in range(4):
                count = sum(common[f'pt{i}_absy{j}']['selected_rows'] for j in range(4))
                p[f'pt_bin_{i}_count'] = count
                p[f'pt_bin_{i}_fraction'] = count / total
            for j in range(4):
                p[f'absy_bin_{j}_count'] = sum(common[f'pt{i}_absy{j}']['selected_rows'] for i in range(4))
            payload['common_kinematics'].append(p)
    # The pooled spectrum is a bookkeeping sum, not a newly fitted MC mixture.
    for sample in (*CLASSES, 'pooled_unweighted'):
        counts = (np.asarray(source['populations'][sample]['Phi']['fit_counts'], int) if sample in CLASSES else
                  sum(np.asarray(source['populations'][s]['Phi']['fit_counts'], int) for s in CLASSES))
        density, error = bin_density(counts, edges)
        for i in np.flatnonzero((edges[:-1] >= -.005) & (edges[1:] <= .0075)):
            payload['phi_zero_bins'].append({'subprocess': sample, 'lo_cm': float(edges[i]),
                'hi_cm': float(edges[i + 1]), 'width_cm': float(widths[i]), 'count': int(counts[i]),
                'density_per_cm': float(density[i]), 'density_error_per_cm': float(error[i])})
    for obj, n in itertools.product(OBJECTS, ('1', '2')):
        for a, b in itertools.combinations(CLASSES, 2):
            fa, fb = (source['fits'][s][obj][n] for s in (a, b))
            parameters = ('mean', 'sigma') if n == '1' else ('mean', 'sigma', 'sigma2', 'fcore')
            for parameter in parameters:
                scale = 1e4 if parameter in LENGTH_PARAMETERS else 1
                ea, eb = (covariance_error(f, parameter) for f in (fa, fb))
                error = float(np.hypot(ea, eb)) * scale if ea is not None and eb is not None else None
                payload['pair_differences'].append({'object': obj, 'model': fa['model'],
                    'class_a': a, 'class_b': b, 'parameter': parameter,
                    'unit': 'um' if parameter in LENGTH_PARAMETERS else 'fraction',
                    'a_minus_b': (fa['params'][parameter] - fb['params'][parameter]) * scale,
                    'conditional_independent_error': error,
                    'both_pass_p_ge_0_01': not (fa['poor_gof_p_lt_0_01'] or fb['poor_gof_p_lt_0_01'])})
    return payload


def add_phi_coarse_display(source, payload):
    # Bounded Phi-only reads provide exact counts at the new display edges.
    import uproot
    from uproot.source.futures import TrivialExecutor
    from scripts.jjp_ctau.studies.raw import valid
    from scripts.jjp_ctau.mc.subprocesses import PHI_DISPLAY_EDGES
    edges = PHI_DISPLAY_EDGES
    payload['phi_coarse_display'] = {'edges_cm': edges.tolist(), 'spectra': {}}
    for sample in CLASSES:
        meta = source['sources'][sample]
        path = Path(meta['path'])
        if path.stat().st_size != meta['bytes'] or path.stat().st_mtime_ns != meta['mtime_ns']:
            raise ValueError('Selected input provenance changed')
        with uproot.open(path, decompression_executor=TrivialExecutor(), interpretation_executor=TrivialExecutor()) as root:
            values = root['selected'][meta['branches']['Phi_ctau']].array(library='np')
        counts = np.histogram(values[valid(values)], edges)[0]
        density, error = bin_density(counts, edges)
        if int(counts.sum()) != source['populations'][sample]['Phi']['fit_domain_rows']:
            raise ValueError('Phi coarse display loses fit-domain counts')
        predictions = {}
        for n in ('1', '2'):
            fit = payload['fits'][sample]['Phi'][n]
            predictions[n] = (fit['params']['norm'] * integrate_model(edges, fit['model'], fit['params'], fit['domain_cm']) / np.diff(edges)).tolist()
        payload['phi_coarse_display']['spectra'][sample] = {'counts': counts.tolist(),
            'density_per_cm': density.tolist(), 'density_error_per_cm': error.tolist(),
            'predictions_per_cm': predictions}


def save_csv(path, rows):
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def make_plots(payload, output):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import mplhep as hep
    hep.style.use(hep.style.CMS)
    edges = np.asarray(payload['ctau_edges_cm'])
    centers = (edges[:-1] + edges[1:]) / 2
    gallery = []

    def panel(ax, sample, obj, density, limits, fine_reference=False):
        coarse = obj == 'Phi' and not fine_reference
        spectrum = payload['phi_coarse_display']['spectra'][sample] if coarse else payload['spectra'][sample][obj]
        panel_edges = np.asarray(payload['phi_coarse_display']['edges_cm']) if coarse else edges
        panel_centers = (panel_edges[:-1] + panel_edges[1:]) / 2
        counts = np.asarray(spectrum['counts'])
        values = np.asarray(spectrum['density_per_cm']) if density else counts
        errors = np.asarray(spectrum['density_error_per_cm']) if density else np.sqrt(counts)
        ax.errorbar(panel_centers, values, yerr=errors, fmt='o', ms=3, color='black', lw=1, label='Selected MC')
        for n, color in (('1', '#0072B2'), ('2', '#D55E00')):
            fit = payload['fits'][sample][obj][n]
            prediction = spectrum['predictions_per_cm'][n] if density else fit['predictions']
            label = n + 'G: ' + rf'$\chi^2$/ndof={fit["chi2"]:.1f}/{fit["ndof"]}'
            if fit['poor_gof_p_lt_0_01']:
                label += '; poor GOF'
            ax.stairs(prediction, panel_edges, color=color, label=label, lw=1.4)
        visible = (panel_edges[:-1] < limits[1]) & (panel_edges[1:] > limits[0])
        positive = values[visible & (values > 0)]
        lower = float(positive.min() / 8) if len(positive) else .1
        upper = float(np.max((values + errors)[visible]) * (8 if fine_reference else 3))
        ax.set(yscale='log', xlim=limits, ylim=(max(lower, 1e-3), max(upper, 1)),
               xlabel=r'Signed $c\tau$ [cm]', ylabel=r'$N/\Delta(c\tau)$ [cm$^{-1}$]' if density else 'Candidates / variable bin')
        ax.set_title(sample, fontsize=14, pad=9)
        ax.legend(fontsize=9, loc='upper right', framealpha=.88)
        ax.tick_params(labelsize=11)
        ax.xaxis.label.set_size(13)
        ax.yaxis.label.set_size(13)

    def header(fig, title):
        axis = fig.add_axes([.075, .950, .27, .001])
        axis.set_axis_off()
        hep.cms.label('Work In Progress', data=False, ax=axis, loc=0, rlabel='', fontsize=14)
        fig.text(.40, .950, title, fontsize=15, va='bottom')

    def finish(fig, name, caption):
        for suffix in ('png', 'pdf'):
            fig.savefig(output / f'{name}.{suffix}', dpi=160)
        plt.close(fig)
        gallery.append({'name': name, 'caption': caption})

    for obj in OBJECTS:
        fig, axes = plt.subplots(2, 3, figsize=(18, 11))
        for sample, ax in zip(CLASSES, axes.flat):
            panel(ax, sample, obj, True, (-.05, .10))
        header(fig, LABELS[obj] + '; density display; unchanged fits in [-0.05,0.50] cm')
        fig.subplots_adjust(left=.075, right=.985, bottom=.08, top=.90, hspace=.35, wspace=.30)
        name = obj + '_density_overview'
        finish(fig, name, obj + ': six-class density comparison with the saved G and DG fits')
    for view, limits in (('core', (-.01, .01)), ('main', (-.05, .10))):
        fig, axes = plt.subplots(6, 2, figsize=(16, 24))
        for sample, row in zip(CLASSES, axes):
            for density, ax in zip((False, True), row):
                panel(ax, sample, 'Phi', density, limits, fine_reference=True)
        header(fig, r'$\phi$: original fine-bin diagnostic; counts (left), density (right)')
        fig.subplots_adjust(left=.085, right=.98, bottom=.04, top=.94, hspace=.48, wspace=.26)
        name = 'Phi_counts_vs_density_' + view
        finish(fig, name, 'Phi ' + view + ': paired raw counts and counts divided by actual bin width')
    return gallery


def value_error(fit, parameter):
    scale = 1e4 if parameter in LENGTH_PARAMETERS else 1
    precision = 3 if parameter == 'fcore' else 1
    value = fit['params'][parameter] * scale
    error = covariance_error(fit, parameter)
    return f'{value:.{precision}f} ± {error * scale:.{precision}f}' if error is not None else f'{value:.{precision}f} (error unavailable)'


def report(payload, source, output):
    lines = ['# Subprocess ctau parameters and the phi dip at zero', '',
        'The apparent common dip at zero in the variable-bin phi count plots is caused by the narrower bins. Dividing each count and its sqrt(N) error by its actual width removes that display artifact. The original raw counts, fit binning, fit parameters, finite-bin predictions and pooled chi2/ndof are unchanged. This comparison performs no refits.', '',
        '## Phi bins around zero', '',
        'The six-class bookkeeping sum below keeps each sample at its original unweighted population; it is not a cross-section-weighted physical mixture. The full per-class table is [phi_zero_bins.csv](phi_zero_bins.csv).', '',
        '| Lower edge [cm] | Upper edge [cm] | Width [cm] | Count | Count/width [1/cm] | sqrt(N)/width [1/cm] |',
        '|---:|---:|---:|---:|---:|---:|']
    for row in payload['phi_zero_bins']:
        if row['subprocess'] == 'pooled_unweighted':
            lines.append(f'|{row["lo_cm"]:g}|{row["hi_cm"]:g}|{row["width_cm"]:g}|{row["count"]}|{row["density_per_cm"]:.0f}|{row["density_error_per_cm"]:.0f}|')
    lines += ['', 'The central [-0.0005,0] and [0,0.0005] cm bins contain 444 and 430 candidates, giving 888000 and 860000 candidates/cm. Adjacent [-0.002,-0.001] and [0.001,0.002] cm bins contain 791 and 871 candidates in twice the width, giving 791000 and 871000 candidates/cm. There is no shared central density deficit. Individual sparse bins still fluctuate: SPS_CS has only one entry in [0,0.0005] cm, while its neighboring narrow bins have 8 and 13. This residual fluctuation should not be interpreted as the same deterministic display effect.', '',
        'The density area is the raw number of in-domain candidates: sum[(N_i/width_i)*width_i] = sum N_i. No area normalization is applied. Model steps are the saved integrated expected counts divided by width, so they show a bin-averaged density, not the PDF evaluated at the bin center.', '',
        '## Complete fitted parameters', '',
        'All length values below are in micrometers (1 cm = 10000 um). G has one Gaussian; DG has a shared mean, narrow sigma_core, wider sigma_wide, and fraction fcore. Each Gaussian component is individually normalized on the finite fit domain [-0.05,0.50] cm; fcore is its core fraction within that domain. The widths are Gaussian scale parameters, not the standard deviations of their truncated components. N is the observed fit-domain count. Uncertainties are the square roots of the valid saved Hessian covariance diagonals. Full precision values and covariance matrices remain in [comparison.json](comparison.json); machine-readable rows are in [parameters.csv](parameters.csv).', '',
        'Numerical optimization and Hessian checks pass for all 36 fits. Shape adequacy is separate: 17/18 G and 12/18 DG fits have the diagnostic pooled p<0.01; all six phi DG fits fail it. The errors therefore describe conditional local curvature within these models and do not include shape mismatch. They do not establish universal prompt resolution or physical prompt fractions.', '',
        '### Single Gaussian', '',
        '| Object | Class | N | Mean [um] | Sigma [um] | chi2/ndof | Diagnostic p | GOF |',
        '|---|---|---:|---:|---:|---:|---:|---|']
    for obj in OBJECTS:
        for sample in CLASSES:
            fit = payload['fits'][sample][obj]['1']
            count = source['populations'][sample][obj]['fit_domain_rows']
            lines.append(f'|{obj}|{sample}|{count}|{value_error(fit,"mean")}|{value_error(fit,"sigma")}|{fit["chi2"]:.1f}/{fit["ndof"]}|{fit["pvalue"]:.2g}|{"poor" if fit["poor_gof_p_lt_0_01"] else "p>=0.01"}|')
    lines += ['', '### Double Gaussian', '',
        '| Object | Class | Mean [um] | Sigma core [um] | Sigma wide [um] | fcore | chi2/ndof | Diagnostic p | GOF |',
        '|---|---|---:|---:|---:|---:|---:|---:|---|']
    for obj in OBJECTS:
        for sample in CLASSES:
            fit = payload['fits'][sample][obj]['2']
            formatted = '|'.join(value_error(fit, key) for key in ('mean', 'sigma', 'sigma2', 'fcore'))
            lines.append(f'|{obj}|{sample}|{formatted}|{fit["chi2"]:.1f}/{fit["ndof"]}|{fit["pvalue"]:.2g}|{"poor" if fit["poor_gof_p_lt_0_01"] else "p>=0.01"}|')
    lines += ['', '## Quantitative subprocess comparison', '',
        'Leading J/psi DG core widths range from 12.5 ± 2.3 um (SPS_CS) to 16.2 ± 0.7 um (DPS_2_CS). DPS_2_CS minus DPS_1 is 3.5 ± 0.8 um in the DG core width; both have diagnostic p>=0.01. Subleading J/psi DG core widths span 14.5 ± 1.2 to 18.7 ± 0.5 um. The TPS minus SPS_G difference is 2.5 ± 0.5 um, although both of these subleading fits have poor GOF. Phi DG core widths are 110.6–118.7 um in five classes, and 154.2 ± 6.8 um in the sparsest SPS_CS class. Its broad sigma is 1006.8 ± 347.8 um with fcore=0.974 ± 0.017, illustrating how a small broad component is weakly constrained. All phi fits have poor GOF, so these estimates describe fitted shapes, not unbiased truth-level resolution.', '',
        'The near-zero J/psi means are stable at the um scale. Phi DG means are approximately +4 to +11 um, while single-G means are approximately +16 to +24 um and widths approximately 194–211 um. The single Gaussian absorbs tails into its mean and width; its width is therefore not interchangeable with a DG core width. Comparisons must keep the chosen model fixed.', '',
        'All pairwise parameter differences are saved in [pair_differences.csv](pair_differences.csv). The quoted errors on differences assume independent subprocess samples and combine each model-conditional marginal error in quadrature. They are not a test of a common physical resolution. Within a DG fit the core width, broad width and fraction covary; the three relevant correlation coefficients are listed in [dg_correlations.csv](dg_correlations.csv), with the complete matrices in JSON. A fraction or width change should be assessed jointly, especially for SPS_CS.', '',
        'These inclusive samples have different pT/y populations. The table below gives the observed fraction in each common pT interval, summed over the existing absolute-y bins. It documents composition, without reweighting or fitting conditional resolutions. [common_kinematics.csv](common_kinematics.csv) also keeps the absolute-y occupancies. Existing per-bin ctau comparisons are linked in the source report. A causal subprocess resolution comparison would need matched or conditional kinematics and a suitable shape model.', '',
        '| Object | Class | pT 0–10 GeV | 10–20 GeV | 20–40 GeV | >=40 GeV |',
        '|---|---|---:|---:|---:|---:|']
    for row in payload['common_kinematics']:
        fractions = '|'.join(f'{100*row[f"pt_bin_{i}_fraction"]:.1f}%' for i in range(4))
        lines.append(f'|{row["object"]}|{row["subprocess"]}|{fractions}|')
    lines += ['', '## Fit and source provenance', '',
        'The saved fitter constructs each expected count from Gaussian CDF differences at the actual bin edges, divided by that component\'s probability in the finite fit domain. Both G and DG already account for variable bin widths. Re-evaluating those integrals reproduces all 36 saved prediction arrays. No fitter or optimizer is called here, and the original fits are copied exactly into the comparison JSON.', '',
        'The pooled Pearson GOF keeps every original bin but merges adjacent low-expectation bins using model-specific expectations. G and DG can consequently have different pooled bins and ndof. The asymptotic p-values are diagnostics; a difference in these chi2 values is not a likelihood-ratio significance. Density conversion changes the display only.', '',
        'The paired count/density diagnostics retain the original 28 fit bins to expose the artifact. The phi density overview uses 22 coarsened display bins, with 0.0025 cm central bins; its observed counts are read from the same selected inputs and its models are reintegrated over the display edges without refitting. The authoritative MC main/common-kinematic phi displays use 0.0025 cm uniform bins and extended displays use 0.005 cm bins. Input paths, byte sizes and modification times of the source JSON and model helper, the original selected-input provenance, and the exact command are in [provenance.json](provenance.json).', '',
        '[Original MC report](../mc_plots/README.md) · [Original fit JSON](../mc_plots/summary.json)', '',
        'Reproduce into a fresh directory:', '', '```bash',
        "bash -c 'source /cvmfs/sft.cern.ch/lcg/views/LCG_109a/x86_64-el9-gcc13-opt/setup.sh && \\",
        '  PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR=/tmp/chiw/jjp_mplcache \\',
        '  python3 -m scripts.jjp_ctau.mc.parameter_comparison \\',
        '    --source analysis_outputs/ctau_mass_extracted_20261203/mc_plots/summary.json \\',
        "    --output-dir /tmp/chiw/ctau_parameter_comparison_fresh'", '```', '', '## Figure gallery', '']
    for item in payload['figures']:
        name, caption = item['name'], item['caption']
        lines += [caption, '', f'![{caption}]({name}.png)', f'[PDF]({name}.pdf)', '']
    (output / 'README.md').write_text('\n'.join(lines))


def file_provenance(path):
    stat = path.stat()
    return {'path': str(path.resolve()), 'bytes': stat.st_size, 'mtime_ns': stat.st_mtime_ns}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, required=True)
    parser.add_argument('--output-dir', type=Path, required=True)
    args = parse_options(parser, argv)
    if args.output_dir.exists():
        raise FileExistsError('Use a fresh output directory')
    source = json.loads(args.source.read_text())
    payload = build_comparison(source)
    add_phi_coarse_display(source, payload)
    args.output_dir.mkdir(parents=True)
    payload['figures'] = make_plots(payload, args.output_dir)
    payload['display'] = 'Raw count density N/bin_width_cm, not area normalized; predictions are saved bin integrals/bin_width_cm.'
    payload['no_refit'] = True
    provenance = {'created_utc': datetime.datetime.now(datetime.timezone.utc).isoformat(),
        'argv': sys.argv if argv is None else argv,
        'source': file_provenance(args.source), 'source_created_utc': source['created_utc'],
        'original_numerical_reuse_source': source.get('numerical_reuse_source'),
        'selected_sources': source['sources'],
        'model_helper': file_provenance(REPO / 'scripts/jjp_ctau/lifetime/models.py'),
        'comparison_script': file_provenance(Path(__file__)), 'fit_domain_cm': [-.05, .50],
        'length_conversion': '1 cm = 10000 um', 'no_refit': True,
        'unchanged_saved_fits': payload['fits'] == source['fits']}
    for name in ('parameters', 'pair_differences', 'phi_zero_bins', 'common_kinematics'):
        save_csv(args.output_dir / (name + '.csv'), payload[name])
    save_csv(args.output_dir / 'dg_correlations.csv', payload['correlations'])
    (args.output_dir / 'comparison.json').write_text(json.dumps(payload, indent=2, allow_nan=False) + '\n')
    (args.output_dir / 'provenance.json').write_text(json.dumps(provenance, indent=2, allow_nan=False) + '\n')
    report(payload, source, args.output_dir)
    print(json.dumps({'output': str(args.output_dir), 'parameters': len(payload['parameters']),
        'pair_differences': len(payload['pair_differences']), 'figures': len(payload['figures']),
        'unchanged_fits': provenance['unchanged_saved_fits']}))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
