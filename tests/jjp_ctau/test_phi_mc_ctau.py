import unittest
import numpy as np
from scripts.jjp_ctau.mc.phi import bin_indices,statistics,summarize,rapidity,PT_EDGES

class PhiMCCtauTest(unittest.TestCase):
    def test_common_bin_boundaries_and_invalid(self):
        values=np.array([0.,4.9,5.,10.,20.,100.,-1.,np.nan,np.inf,-999999.])
        np.testing.assert_array_equal(bin_indices(values,PT_EDGES),[0,0,1,2,3,3,-1,-1,-1,-1])

    def test_error_invalid_does_not_remove_ctau_or_tails(self):
        data={'ctau':np.array([-.2,0.,.8,np.nan,-999999.]),'ctauErr':np.array([np.nan,-999999.,0.,-.1,.01])}
        stats=statistics(data,np.ones(5,bool))
        self.assertEqual(stats['rows'],5);self.assertEqual(stats['valid_ctau'],3)
        self.assertEqual(stats['negative_ctau_fraction'],1/3)
        self.assertEqual(stats['views']['main']['underflow'],1)
        self.assertEqual(stats['views']['main']['overflow'],1)
        self.assertEqual(stats['ctauErr']['valid_positive'],1)
        self.assertEqual(stats['ctauErr']['finite_nonpositive_nonsentinel'],2)

    def test_inclusive_population_retains_invalid_kinematics_and_outside_mass(self):
        data={'ctau':np.array([-.3,.2]),'ctauErr':np.array([.1,.2]),'pt':np.array([5.,np.nan]),'coordinate':np.array([.8,1.]),'mass':np.array([1.02,2.])}
        stats,masks=summarize(data)
        self.assertEqual(stats['inclusive']['rows'],2)
        self.assertEqual(stats['phi_default_mass_domain_rows_count_only'],1)
        self.assertEqual(stats['kinematics']['binned_rows'],1)
        self.assertEqual(masks[1,1].sum(),1)

    def test_histogram_closed_final_edge_flow_identity(self):
        for low, high in ((-.05,.10),(-.05,.50)):
            values=np.array([low-.01, low, 0., high, high+.01])
            data={'ctau':values, 'ctauErr':np.ones(5)}
            result=statistics(data,np.ones(5,bool))
            view=result['views']['main' if high==.10 else 'positive_extended']
            self.assertEqual(view['in_range'],3)
            self.assertEqual(view['underflow'],1)
            self.assertEqual(view['overflow'],1)
            self.assertEqual(sum(view[k] for k in ('in_range','underflow','overflow')),result['valid_ctau'])

    def test_rapidity_uses_mass_and_retains_sign(self):
        y=rapidity(np.array([3.,3.]),np.array([4.,4.]),np.array([-5.,5.]),np.array([1.,1.]))
        self.assertAlmostEqual(y[0],-np.arcsinh(5/np.sqrt(26)))
        self.assertAlmostEqual(y[1],-y[0])

if __name__=='__main__':unittest.main()
