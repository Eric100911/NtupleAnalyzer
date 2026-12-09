import unittest

import numpy as np

from scripts.jjp_ctau.binning import bin_indices
from scripts.jjp_ctau.io.selected_ntuple import order_jpsi
from scripts.jjp_ctau.studies.jpsi_mass_ctau import (
    BINS, EDGES, MASS, expected, fit_models, mass_components,
)


class JpsiMassCtauTests(unittest.TestCase):
    def test_common_signed_c_tau_edges_and_jpsi_permutation(self):
        self.assertEqual(BINS, 23)
        values = np.array([EDGES[0], 0., EDGES[-1], EDGES[0] - 1e-4, np.nan])
        np.testing.assert_array_equal(bin_indices(values, EDGES), [0, 8, 22, -1, -1])
        source = {
            'Jpsi_1_pt': np.array([3., 1.]),
            'Jpsi_2_pt': np.array([1., 3.]),
            'Jpsi_1_mass': np.array([3.10, 3.11]),
            'Jpsi_2_mass': np.array([3.09, 3.08]),
            'Jpsi_1_ctau': np.array([.01, .02]),
            'Jpsi_2_ctau': np.array([-.01, -.02]),
        }
        ordered, swaps = order_jpsi(source, ('mass', 'ctau'))
        self.assertEqual(swaps, 1)
        np.testing.assert_array_equal(ordered['Jpsi_1_mass'], [3.10, 3.08])
        np.testing.assert_array_equal(ordered['Jpsi_1_ctau'], [.01, -.02])

    def test_independent_shapes_contain_shared_shapes_as_a_special_case(self):
        shape = np.tile(np.array([0., 2.2, 1.5, 1.8, -.4]), (BINS, 1))
        signal, background = mass_components(shape, MASS)
        fractions = np.linspace(.35, .72, BINS)
        totals = np.linspace(600, 1100, BINS)
        mean_counts = totals[:, None] * (
            fractions[:, None] * signal + (1 - fractions[:, None]) * background
        )
        counts = np.rint(mean_counts).astype(int)
        shared, independent = fit_models(counts)
        self.assertTrue(shared.success)
        self.assertTrue(independent.success)
        _, shared_prediction = expected(shared.x, counts, True)
        _, independent_prediction = expected(independent.x, counts, False)
        self.assertEqual(shared_prediction.shape, (BINS, 2, len(MASS)-1))
        self.assertEqual(independent_prediction.shape, shared_prediction.shape)
        def log_likelihood(prediction):
            positive = counts > 0
            return float(np.sum(counts[positive] * np.log(prediction.sum(axis=1)[positive])))
        self.assertGreaterEqual(log_likelihood(independent_prediction),
                                log_likelihood(shared_prediction) - 1e-6)


if __name__ == '__main__':
    unittest.main()

\n