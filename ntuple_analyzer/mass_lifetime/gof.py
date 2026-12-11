"""Numerical goodness-of-fit calculations shared by mass and lifetime fits."""

import numpy as np


def poisson_deviance_residual(observed, expected):
    """Return signed Poisson deviance residuals for finite count arrays."""
    observed, expected = np.asarray(observed, float), np.asarray(expected, float)
    term = expected - observed
    positive = (observed > 0) & (expected > 0)
    term[positive] += observed[positive] * np.log(observed[positive] / expected[positive])
    result = np.sign(observed - expected) * np.sqrt(2 * np.maximum(term, 0.))
    result[(observed > 0) & (expected == 0)] = np.inf
    return result


def conditional_mass_gof(observed, expected):
    """Conditional mass diagnostic with shared shapes held fixed."""
    from scipy.stats import chi2

    observed, expected = np.asarray(observed, float), np.asarray(expected, float)
    good = expected >= 5.
    statistic = float(np.sum((observed[good] - expected[good])**2 / expected[good]))
    ndof = int(good.sum()) - 2
    residual = poisson_deviance_residual(observed, expected)
    return {
        'pearson_chi2_expected_ge_5': statistic,
        'conditional_ndof': ndof,
        'mass_cells_used': int(good.sum()),
        'mass_cells_below_5_expected': int((~good).sum()),
        'conditional_pvalue': float(chi2.sf(statistic, ndof)) if ndof > 0 else None,
        'poisson_deviance': float(np.sum(residual**2)),
        'interpretation': 'Conditional shared-shape diagnostic: shared mass shapes held fixed; subtracts only the two category yields. Not an independent category refit or additive allocation of global ndof.',
    }
