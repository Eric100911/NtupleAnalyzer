"""Finite-bin display densities; input histograms and fit likelihoods remain counts."""
from __future__ import annotations

import numpy as np


def _widths(edges):
    edges = np.asarray(edges, dtype=float)
    widths = np.diff(edges)
    if edges.ndim != 1 or not np.all(np.isfinite(edges)) or not np.all(widths > 0):
        raise ValueError('Density display requires finite, strictly increasing bin edges')
    return widths


def count_density(counts, edges):
    """Return N/bin-width and sqrt(N)/bin-width, preserving the count integral."""
    counts = np.asarray(counts, dtype=float)
    widths = _widths(edges)
    if counts.shape != widths.shape or np.any(~np.isfinite(counts)) or np.any(counts < 0):
        raise ValueError('Require one finite nonnegative count per bin')
    return counts / widths, np.sqrt(counts) / widths


def plot_log_yield_points(ax, edges, yields, errors, *, visible=None, label='Mass-extracted signal'):
    """Display signed fitted yields on a positive log axis without changing them.

    Positive error intervals are drawn to the positive display floor. Downward
    triangles mark intervals crossing zero; open downward triangles mark actual
    nonpositive yields. These floor markers are annotations, not measured values.
    """
    edges = np.asarray(edges, dtype=float)
    widths = _widths(edges)
    values, errors = np.asarray(yields, float) / widths, np.asarray(errors, float) / widths
    centers = (edges[:-1] + edges[1:]) / 2
    visible = np.ones(values.shape, bool) if visible is None else np.asarray(visible, bool)
    valid = visible & np.isfinite(values) & np.isfinite(errors) & (errors >= 0)
    positive = valid & (values > 0)
    nonpositive = valid & (values <= 0)
    upper = max(float(np.max((values + errors)[valid])) * 5., 1.) if valid.any() else 1.
    floor = float(values[positive].min()) * .12 if positive.any() else upper * 1e-4
    ax.set_yscale('log'); ax.set_ylim(floor, max(upper, floor * 100.))
    lower_error = values[positive] - np.maximum(values[positive] - errors[positive], floor)
    ax.errorbar(centers[positive], values[positive], xerr=widths[positive] / 2,
                yerr=np.vstack((lower_error, errors[positive])), fmt='o', color='black',
                markersize=3.5, capsize=1, label=label)
    crosses_zero = positive & (values - errors <= 0)
    below_floor = positive & (values - errors < floor)
    if below_floor.any():
        ax.scatter(centers[below_floor], np.full(below_floor.sum(), floor), marker='v', s=20,
                   color='black', clip_on=False, zorder=5)
    if nonpositive.any():
        ax.scatter(centers[nonpositive], np.full(nonpositive.sum(), floor), marker='v', s=30,
                   facecolors='none', edgecolors='black', clip_on=False, zorder=6)
    audit = {'visible_bins': int(valid.sum()), 'positive_yields': int(positive.sum()),
             'nonpositive_yields': int(nonpositive.sum()),
             'positive_intervals_cross_zero': int(crosses_zero.sum()),
             'positive_intervals_below_floor': int(below_floor.sum()), 'display_floor_per_cm': floor}
    return audit


def log_yield_note(audit):
    """Explain every log-floor marker without giving it a measured-yield meaning."""
    return (f"Log-floor markers: {audit['positive_intervals_cross_zero']} error intervals cross zero; "
            f"{audit['nonpositive_yields']} nonpositive yields (open triangles).")


def finite_display_edges(base_edges, values, *, minimum_upper):
    """Replace an open upper bin with a finite edge covering every finite value.

    The common bins below the last edge retain their physics boundaries. Values
    below the first edge are accounted for as underflow by the histogram audit.
    """
    base_edges = np.asarray(base_edges, dtype=float)
    finite = np.asarray(values, dtype=float)
    finite = finite[np.isfinite(finite)]
    upper = max(float(minimum_upper), float(np.ceil(finite.max())) if finite.size else 0.)
    if upper <= base_edges[-2]:
        upper = float(base_edges[-2] + 1.)
    edges = np.r_[base_edges[:-1], upper]
    _widths(edges)
    return edges


def histogram_probability_density2d(pt, abs_y, pt_edges, abs_y_edges):
    """Return H/(N_in_map*dpt*d|y|), masking zero cells, and population audit."""
    pt, abs_y = np.asarray(pt, dtype=float), np.asarray(abs_y, dtype=float)
    if pt.shape != abs_y.shape or pt.ndim != 1:
        raise ValueError('Require paired one-dimensional coordinates')
    area = _widths(pt_edges)[:, None] * _widths(abs_y_edges)[None, :]
    finite = np.isfinite(pt) & np.isfinite(abs_y)
    in_map = finite & (pt >= pt_edges[0]) & (pt <= pt_edges[-1]) & (abs_y >= abs_y_edges[0]) & (abs_y <= abs_y_edges[-1])
    counts = np.histogram2d(pt[finite], abs_y[finite], bins=(pt_edges, abs_y_edges))[0]
    n_in_map = int(counts.sum())
    density = counts / (n_in_map * area) if n_in_map else np.zeros_like(counts)
    masked = np.ma.masked_where(~np.isfinite(density) | (density <= 0), density)
    audit = {
        'selected_rows': int(pt.size), 'finite_coordinate_rows': int(finite.sum()),
        'invalid_coordinate_rows': int((~finite).sum()), 'normalization_rows': n_in_map,
        'out_of_range_rows': int((finite & ~in_map).sum()),
        'pt_underflow_rows': int((finite & (pt < pt_edges[0])).sum()),
        'pt_overflow_rows': int((finite & (pt > pt_edges[-1])).sum()),
        'abs_y_underflow_rows': int((finite & (abs_y < abs_y_edges[0])).sum()),
        'abs_y_overflow_rows': int((finite & (abs_y > abs_y_edges[-1])).sum()),
        'counts': counts.astype(int).tolist(), 'density_GeV_inverse': density.tolist(),
        'area_weighted_integral': float(np.sum(density * area)),
        'zero_density_cells_masked': int((counts == 0).sum()),
    }
    return masked, audit


def render_phi_density_maps(samples, output_dir, plt, hep, *, classes, pt_base_edges, abs_y_base_edges):
    """Render six Phi pT-|y| densities on common finite bins and log color limits."""
    from matplotlib.colors import LogNorm

    all_pt = np.concatenate([samples[sample]['Phi']['pt'] for sample in classes])
    all_abs_y = np.concatenate([np.abs(samples[sample]['Phi']['y']) for sample in classes])
    pt_edges = finite_display_edges(pt_base_edges, all_pt, minimum_upper=80.)
    abs_y_edges = finite_display_edges(abs_y_base_edges, all_abs_y, minimum_upper=4.)
    maps, populations = {}, {}
    for sample in classes:
        data = samples[sample]['Phi']
        maps[sample], populations[sample] = histogram_probability_density2d(data['pt'], np.abs(data['y']), pt_edges, abs_y_edges)
    positive = np.concatenate([density.compressed() for density in maps.values()])
    limits = [float(positive.min()), float(positive.max())] if positive.size else [1., 10.]
    if limits[0] == limits[1]:
        limits = [limits[0] / np.sqrt(10.), limits[1] * np.sqrt(10.)]
    norm = LogNorm(vmin=limits[0], vmax=limits[1])
    fig, axs = plt.subplots(2, 3, figsize=(19, 11), sharex=True, sharey=True)
    for sample, ax in zip(classes, axs.flat):
        artist = ax.pcolormesh(pt_edges, abs_y_edges, maps[sample].T, norm=norm, cmap='viridis', shading='flat')
        ax.set_title(f'{sample}; N={populations[sample]["normalization_rows"]}', fontsize=13, pad=9)
        ax.set_xlabel(r'$p_T(\phi)$ [GeV]', fontsize=14)
        ax.set_ylabel(r'$|y(\phi)|$', fontsize=14)
        ax.tick_params(labelsize=12)
    fig.subplots_adjust(left=.065, right=.88, bottom=.085, top=.89, hspace=.32, wspace=.18)
    cax = fig.add_axes([.905, .15, .017, .67])
    fig.colorbar(artist, cax=cax, label=r'Normalized density [GeV$^{-1}$]')
    cax.tick_params(labelsize=12)
    header = fig.add_axes([.065, .96, .27, .01]); header.set_axis_off()
    hep.cms.label('Work In Progress', data=False, ax=header, loc=0, rlabel='', fontsize=12)
    fig.text(.37, .97, r'$\phi$ selected MC; unit-area density; common logarithmic color scale', fontsize=15)
    name = 'Phi_pt_abs_y_normalized_log'
    for suffix in ('png', 'pdf'):
        fig.savefig(output_dir / f'{name}.{suffix}', dpi=145)
    plt.close(fig)
    audit = {
        'normalization': 'H_ij / (N_in_map * delta_pt_i * delta_abs_y_j)',
        'pt_edges_GeV': pt_edges.tolist(), 'abs_y_edges': abs_y_edges.tolist(),
        'color_scale': 'LogNorm; zero cells masked', 'common_color_limits_GeV_inverse': limits,
        'populations': populations,
    }
    return name, audit


def poisson_deviance_residual(observed, expected):
    """Signed Poisson deviance; positive observations at zero mean are infinite."""
    observed, expected = np.asarray(observed, float), np.asarray(expected, float)
    term = expected - observed
    positive = (observed > 0) & (expected > 0)
    term[positive] += observed[positive] * np.log(observed[positive] / expected[positive])
    result = np.sign(observed - expected) * np.sqrt(2 * np.maximum(term, 0.))
    result[(observed > 0) & (expected == 0)] = np.inf
    return result
