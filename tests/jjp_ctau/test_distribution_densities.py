"""Density displays must preserve counts and normalize finite-area maps correctly."""
import unittest

import numpy as np

from scripts.jjp_ctau.plotting.density import (
    count_density, finite_display_edges, histogram_probability_density2d, plot_log_yield_points,
)


class DistributionDensityTests(unittest.TestCase):
    def test_variable_width_display_preserves_count_integral_and_poisson_errors(self):
        counts = np.array([4, 9, 0, 25])
        original = counts.copy()
        edges = np.array([-.05, -.02, 0., .001, .5])
        density, error = count_density(counts, edges)
        widths = np.diff(edges)
        self.assertAlmostEqual(np.sum(density * widths), counts.sum())
        np.testing.assert_allclose(error * widths, np.sqrt(counts))
        np.testing.assert_array_equal(counts, original)
        self.assertEqual(density[2], 0.)
        with self.assertRaises(ValueError):
            count_density([1, 2], [0, 1, np.inf])

    def test_probability_density_includes_right_edge_and_audits_all_rows(self):
        pt = np.array([0., 1., 3., 3., 4., -1., np.nan])
        abs_y = np.array([0., .5, 2., .5, .5, 1., .5])
        pt_edges, y_edges = np.array([0., 1., 3.]), np.array([0., .5, 2.])
        density, audit = histogram_probability_density2d(pt, abs_y, pt_edges, y_edges)
        area = np.diff(pt_edges)[:, None] * np.diff(y_edges)[None, :]
        self.assertEqual(audit['normalization_rows'], 4)
        self.assertEqual(audit['out_of_range_rows'], 2)
        self.assertEqual(audit['invalid_coordinate_rows'], 1)
        self.assertEqual(sum(map(sum, audit['counts'])), 4)
        self.assertAlmostEqual(np.sum(density.filled(0.) * area), 1.)
        self.assertTrue(density.mask[0, 1])
        self.assertTrue(density.mask[1, 0])
        self.assertTrue(np.all(density.compressed() > 0.))
        self.assertEqual(audit['zero_density_cells_masked'], 2)

    def test_global_finite_edges_cover_tails_without_infinite_areas(self):
        edges = finite_display_edges([0., 10., 20., 40., np.inf], [0., 40., 121.4, np.nan], minimum_upper=80.)
        np.testing.assert_array_equal(edges, [0., 10., 20., 40., 122.])
        density, audit = histogram_probability_density2d([121.4, 122.], [4.5, 5.], edges, [0., .8, 1.6, 2.4, 5.])
        self.assertEqual(audit['normalization_rows'], 2)
        self.assertEqual(audit['out_of_range_rows'], 0)
        self.assertAlmostEqual(audit['area_weighted_integral'], 1.)

    def test_empty_map_has_only_masked_cells_and_no_fake_positive_density(self):
        density, audit = histogram_probability_density2d([np.nan], [0.], [0., 2.], [0., 1.])
        self.assertEqual(density.count(), 0)
        self.assertEqual(audit['normalization_rows'], 0)
        self.assertEqual(audit['area_weighted_integral'], 0.)

    def test_log_display_marks_nonpositive_yields_without_changing_data(self):
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        edges = np.array([0., 1., 3., 4., 5.])
        yields, errors = np.array([-1., 0., 2., 10.]), np.array([2., 1., 3., 1.])
        before = yields.copy(), errors.copy()
        fig, ax = plt.subplots()
        audit = plot_log_yield_points(ax, edges, yields, errors)
        self.assertEqual(ax.get_yscale(), 'log')
        self.assertGreater(ax.get_ylim()[0], 0.)
        self.assertEqual(audit['nonpositive_yields'], 2)
        self.assertEqual(audit['positive_intervals_cross_zero'], 1)
        np.testing.assert_array_equal(ax.lines[0].get_ydata(), [2., 10.])
        np.testing.assert_array_equal(yields, before[0])
        np.testing.assert_array_equal(errors, before[1])
        fig.canvas.draw()
        plt.close(fig)

    def test_all_zero_yields_remain_annotations_on_log_axis(self):
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots()
        audit = plot_log_yield_points(ax, [0., 1., 4.], [0., 0.], [1., 2.])
        self.assertEqual(audit['positive_yields'], 0)
        self.assertEqual(audit['nonpositive_yields'], 2)
        self.assertEqual(len(ax.lines[0].get_ydata()), 0)
        fig.canvas.draw()
        plt.close(fig)


if __name__ == '__main__':
    unittest.main()
