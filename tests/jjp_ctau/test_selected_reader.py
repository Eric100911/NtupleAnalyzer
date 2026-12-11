"""Scalar selected-event interface and fit-independent population coverage."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
import uproot

from ntuple_analyzer.datasets.selected import load_selected
from ntuple_analyzer.physics.jjp import rapidity


class SelectedReaderTest(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.directory = Path(tmp.name)

    def _write(self, prefix, columns):
        path = self.directory / 'selected.root'
        arrays = {
            (prefix + name if name.startswith(('Jpsi_', 'Phi_')) else name): np.asarray(values)
            for name, values in columns.items()
        }
        with uproot.recreate(path) as file:
            file['events'] = arrays
        return path

    def test_selective_loading_chooses_prefix_without_lifetime_observables(self):
        source = {
            'Jpsi_1_mass': [3.02, 3.03],
            'Jpsi_2_mass': [3.17, 3.16],
            'Jpsi_1_pt': [8., 10.],
            'Jpsi_2_pt': [10., 10.],
            'Jpsi_1_px': [12., 13.],
            'Jpsi_2_px': [9., 8.],
            'Phi_mass': [1.02, 2.],
            'event': [11, 17],
        }
        for prefix in ('', 'sel_'):
            with self.subTest(prefix=prefix):
                path = self._write(prefix, source)
                data, metadata = load_selected(
                    path, 'events', columns=('Jpsi_1_mass', 'Jpsi_1_px', 'Phi_mass'),
                    extra_columns=('event',),
                )
                self.assertEqual(tuple(data), ('Jpsi_1_mass', 'Jpsi_1_px', 'Phi_mass', 'event'))
                np.testing.assert_array_equal(data['Jpsi_1_mass'], [3.17, 3.03])
                np.testing.assert_array_equal(data['Jpsi_1_px'], [9., 13.])
                np.testing.assert_array_equal(data['Phi_mass'], [1.02, 2.])
                np.testing.assert_array_equal(data['event'], [11, 17])
                self.assertEqual(metadata['jpsi_swaps'], 1)
                self.assertEqual(metadata['tree_entries'], 2)
                self.assertEqual(metadata['branches']['Jpsi_2_mass'], prefix + 'Jpsi_2_mass')
                self.assertEqual(metadata['rows_read'], 2)

    def test_stored_order_reads_only_requested_mass(self):
        path = self._write(
            'sel_', {'Phi_mass': [1.019, 1.024], 'event': [11, 11], 'jpsi_swapped': [True, False]},
        )
        data, metadata = load_selected(
            path, 'events', max_entries=1, jpsi_order='stored', columns=('Phi_mass',),
            extra_columns=('event', 'jpsi_swapped'),
        )
        np.testing.assert_array_equal(data['Phi_mass'], [1.019])
        self.assertEqual(data['jpsi_swapped'].tolist(), [True])
        self.assertIsNone(metadata['nonfinite_jpsi_pt_rows'])
        self.assertEqual((metadata['rows_read'], metadata['tree_entries']), (1, 2))

    def test_shared_rapidity_is_signed(self):
        y = rapidity([3., 3.], [4., 4.], [-5., 5.], [1., 1.])
        np.testing.assert_allclose(y, np.arcsinh(np.array([-5., 5.]) / np.sqrt(26.)))


if __name__ == '__main__':
    unittest.main()
