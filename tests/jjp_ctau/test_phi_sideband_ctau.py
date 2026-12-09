import unittest
import numpy as np
from scripts.jjp_ctau.studies.phi_sidebands import masks,statistics,density,sideband_ratio

class SidebandTest(unittest.TestCase):
    def test_disjoint_regions_and_broad_other_masses(self):
        data={'Phi_mass':np.array([.99,1.005,1.01,1.03,1.035,1.07,1.02,1.02]),
              'Jpsi_1_mass':np.array([2.9]*6+[2.8,3.0]),'Jpsi_2_mass':np.array([3.3]*7+[3.31])}
        domain,regions=masks(data)
        self.assertEqual(domain.sum(),6)
        np.testing.assert_array_equal(sum(regions.values()),domain.astype(int))
        self.assertEqual([int(m.sum()) for m in regions.values()],[2,2,2])
    def test_density_width_and_full_population_normalization(self):
        x=np.array([-2,0.,.1,.2,.4,2.]);edges=np.array([0,.2,.5])
        counts,y,error=density(x,edges)
        np.testing.assert_array_equal(counts,[2,2]);np.testing.assert_allclose(y,[10,2/.3])
        n,shape,e=density(x,edges,True)
        self.assertAlmostEqual(np.sum(shape*np.diff(edges)),4/6)
        np.testing.assert_allclose(e,np.sqrt(n*(1-n/6))/(6*np.diff(edges)))
    def test_core_boundaries_and_error_not_selection(self):
        q=statistics([-.01,-.005,0,.005,.01,np.nan,-999],[np.nan]*7)
        self.assertEqual(q['rows'],7);self.assertEqual(q['valid_ctau'],5)
        self.assertEqual(q['core']['0.005']['count_strict_abs_lt'],1)
        self.assertEqual(q['core']['0.01']['count_strict_abs_lt'],3)
        self.assertEqual(q['valid_positive_errors'],0)
    def test_mass_width_scaled_ratio(self):
        self.assertAlmostEqual(sideband_ratio(15,35)['density_ratio'],1)
        self.assertIsNone(sideband_ratio(2,0)['density_ratio'])

if __name__=='__main__':unittest.main()
