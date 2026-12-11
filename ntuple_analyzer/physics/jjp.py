"""Physical definitions shared by the JJP selected-event analyses."""

import numpy as np

OBJECTS = ('Jpsi_1', 'Jpsi_2', 'Phi')
FIELDS = ('mass', 'pt', 'px', 'py', 'pz', 'ctau', 'ctauErr')
SENTINELS = (-999999., -99999., -9999., -999., 999., 9999., 99999., 999999.)

# Fit and diagnostic windows. Raw candidate selection has its own requirements.
WINDOWS = {
    'Jpsi_1': {'domain': [2.9, 3.3], 'signal': [3.05, 3.15], 'sidebands': [[2.9, 3.0], [3.2, 3.3]]},
    'Jpsi_2': {'domain': [2.9, 3.3], 'signal': [3.05, 3.15], 'sidebands': [[2.9, 3.0], [3.2, 3.3]]},
    'Phi': {'domain': [.99, 1.07], 'signal': [1.01, 1.03], 'sidebands': [[.99, 1.00], [1.04, 1.07]]},
}


def order_jpsi(data, fields=FIELDS):
    """Apply one stable stored-pT permutation to all specified J/psi fields."""
    if not (np.isfinite(data['Jpsi_1_pt']).all() and np.isfinite(data['Jpsi_2_pt']).all()):
        raise ValueError('Cannot pT-order nonfinite Jpsi pt; use stored order explicitly for diagnosis.')
    swap = data['Jpsi_2_pt'] > data['Jpsi_1_pt']
    ordered = {name: values.copy() for name, values in data.items()}
    for field in fields:
        first, second = f'Jpsi_1_{field}', f'Jpsi_2_{field}'
        ordered[first] = np.where(swap, data[second], data[first])
        ordered[second] = np.where(swap, data[first], data[second])
    return ordered, int(swap.sum())


def valid(values):
    """Identify finite entries other than the declared sentinels."""
    return np.isfinite(values) & ~np.isin(values, SENTINELS)


def rapidity(px, py, pz, mass):
    """Return signed rapidity from the momentum and mass."""
    transverse_mass = np.sqrt(np.asarray(mass)**2 + np.asarray(px)**2 + np.asarray(py)**2)
    with np.errstate(divide='ignore', invalid='ignore'):
        return np.arcsinh(np.asarray(pz) / transverse_mass)
