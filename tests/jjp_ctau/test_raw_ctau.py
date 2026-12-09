"""Bounded tests for stored lifetime alignment and diagnostic accounting."""
import importlib.util
from pathlib import Path
import unittest
import numpy as np
spec = importlib.util.spec_from_file_location('raw_ctau', Path(__file__).resolve().parents[2]/'scripts/jjp_ctau/studies/raw.py')
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)

class RawCtauTest(unittest.TestCase):
    def test_common_permutation_and_ties(self):
        data = {f'{o}_{f}': np.array([1.,2.,3.])+10*i for i,o in enumerate(m.OBJECTS) for f in m.FIELDS}
        data['Jpsi_1_pt'] = np.array([2.,1.,3.])
        data['Jpsi_2_pt'] = np.array([1.,2.,3.])
        ordered, swaps = m.order_jpsi(data)
        self.assertEqual(swaps, 1)
        np.testing.assert_array_equal(ordered['Jpsi_1_mass'] + ordered['Jpsi_2_mass'], data['Jpsi_1_mass'] + data['Jpsi_2_mass'])
        for field in m.FIELDS:
            np.testing.assert_array_equal(ordered[f'Jpsi_1_{field}'], np.where([False,True,False],data[f'Jpsi_2_{field}'],data[f'Jpsi_1_{field}']))
        np.testing.assert_array_equal(ordered['Phi_ctau'], data['Phi_ctau'])

    def test_nonfinite_pt_cannot_define_order(self):
        data = {'Jpsi_1_pt': np.array([np.nan]), 'Jpsi_2_pt': np.array([2.])}
        with self.assertRaisesRegex(ValueError, 'Cannot pT-order'):
            m.order_jpsi(data)

    def test_identical_paired_lifetimes_exchange_null(self):
        x = np.array([-.1, 0., .1, .5])
        result = m.paired_exchange_diagnostic({'Jpsi_1_ctau': x, 'Jpsi_2_ctau': x}, permutations=9)
        self.assertEqual(result['histogram_cdf_max_distance'], 0.)
        self.assertEqual(result['permutation_pvalue'], 1.)

    def test_invalid_and_flow_accounting(self):
        values = np.array([-.06,-.05,0.,.10,.11,np.nan,-999.])
        result = m.describe(values,np.array([1.,0.,-1.,np.nan,-999.,2.,3.]),np.ones(7,dtype=bool))
        self.assertEqual(result['valid_ctau'],5)
        self.assertEqual(result['nonfinite'],1)
        self.assertEqual(result['sentinel'],1)
        self.assertFalse(m.valid(np.array([-999999.]))[0])
        self.assertEqual(result['views']['main']['in_range'],3)
        self.assertEqual(result['views']['main']['underflow'],1)
        self.assertEqual(result['views']['main']['overflow'],1)
        self.assertEqual(result['ctauErr']['valid_positive'],3)

    def test_mass_regions_do_not_cut_lifetime(self):
        data={'Phi_mass':np.array([1.01,1.03,.99,1.07,1.035]),'Phi_ctau':np.array([1.,-1.,100.,-100.,0.])}
        regions=m.regions(data,'Phi')
        self.assertEqual(regions['inclusive'].sum(),5)
        self.assertEqual(regions['signal_window'].sum(),2)
        self.assertEqual(regions['sidebands'].sum(),2)

if __name__ == '__main__':
    unittest.main()
