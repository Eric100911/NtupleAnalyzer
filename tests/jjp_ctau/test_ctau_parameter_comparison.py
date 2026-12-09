"""Physics-display invariants for the saved MC ctau comparison (no refits)."""
import copy
import json
from pathlib import Path
from os import environ
import sys
import unittest
from unittest.mock import patch
import numpy as np

REPO = Path(__file__).resolve().parents[2]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))
from scripts.jjp_ctau.mc.parameter_comparison import bin_density, build_comparison, covariance_error


class DensityTests(unittest.TestCase):
    def test_variable_bin_density_and_poisson_error_preserve_counts(self):
        edges = np.array([-.002, -.001, -.0005, 0, .0005, .001, .002])
        counts = np.array([20, 10, 10, 10, 10, 20])
        density, error = bin_density(counts, edges)
        np.testing.assert_allclose(density, 20000.)
        np.testing.assert_allclose(error * np.diff(edges), np.sqrt(counts))
        self.assertAlmostEqual(float(np.dot(density, np.diff(edges))), counts.sum())

    def test_final_edge_is_retained_and_units_convert(self):
        edges = np.array([-.05, 0., .001, .5])
        values = np.array([-.05, 0., .0005, .001, .5])
        counts = np.histogram(values, edges)[0]
        self.assertEqual(int(counts.sum()), len(values))
        self.assertEqual(int(counts[-1]), 2)
        density_cm, _ = bin_density(counts, edges)
        density_um, _ = bin_density(counts, edges * 1e4)
        np.testing.assert_allclose(density_um, density_cm / 1e4)
        self.assertAlmostEqual(float(np.dot(density_um, np.diff(edges * 1e4))), len(values))

    def test_bad_edges_and_nonscalar_counts_are_rejected(self):
        for counts, edges in (([1, 2], [0, 1, 1]), ([1], [0, np.inf]), ([[1]], [0, 1]), ([-1], [0, 1])):
            with self.assertRaises(ValueError):
                bin_density(counts, edges)

    def test_invalid_covariance_does_not_expose_error(self):
        self.assertIsNone(covariance_error({'hessian_covariance_valid': False}, 'sigma'))

    def test_saved_results_reused_exactly_without_optimizer(self):
        source_path = Path(environ.get('JJP_CTAU_REFERENCE', REPO/'analysis_outputs/ctau_mass_extracted_20261203')) / 'mc_plots/summary.json'
        if not source_path.exists():
            self.skipTest('Saved analysis product is not installed')
        source = json.loads(source_path.read_text())
        before = copy.deepcopy(source)
        with patch('scripts.jjp_ctau.lifetime.models.minimize', side_effect=AssertionError('Refit forbidden')):
            output = build_comparison(source)
        self.assertEqual(source, before)
        self.assertEqual(output['fits'], before['fits'])
        self.assertEqual(len(output['parameters']), 36)
        self.assertEqual(len(output['pair_differences']), 270)
        widths = np.diff(output['ctau_edges_cm'])
        for sample in output['spectra']:
            for obj, spectrum in output['spectra'][sample].items():
                np.testing.assert_allclose(np.array(spectrum['density_per_cm']) * widths, spectrum['counts'])
                for n in ('1', '2'):
                    np.testing.assert_allclose(np.array(spectrum['predictions_per_cm'][n]) * widths,
                                               before['fits'][sample][obj][n]['predictions'], rtol=1e-14)


if __name__ == '__main__':
    unittest.main()
