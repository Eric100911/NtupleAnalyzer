import unittest
import numpy as np
from scripts.jjp_ctau.mc.subprocesses import common_masks,population,object_arrays,CTAU_EDGES,poisson_deviance_residual
from scripts.jjp_ctau.studies.raw import order_jpsi

class SubprocessPopulationTests(unittest.TestCase):
    def test_common_bins_partition_boundaries_and_tails(self):
        data={'pt':np.array([0.,10.,20.,40.,1e5,np.nan]),'y':np.array([0.,.8,1.6,2.4,-9.,0.])}
        masks=common_masks(data)
        summed=np.sum(list(masks.values()),axis=0)
        np.testing.assert_array_equal(summed,[1,1,1,1,1,0])
        self.assertTrue(masks[3,3][4])

    def test_bad_errors_do_not_exclude_valid_ctau(self):
        data={'ctau':np.array([-.06,-.05,0.,.5,.6,np.nan,-999.]),'ctauErr':np.array([np.nan,-1.,0.,.01,.01,.01,.01])}
        result=population(data)
        self.assertEqual(result['selected_rows'],7)
        self.assertEqual(result['valid_ctau'],5)
        self.assertEqual(result['fit_domain_rows'],3)
        self.assertEqual(sum(result['fit_counts']),3)
        self.assertEqual(result['below_fit_domain'],1)
        self.assertEqual(result['above_fit_domain'],1)
        self.assertEqual(result['ctau_error_invalid_nonpositive_audit_only'],3)

    def test_deviance_residual_zero_expectation_is_not_zero(self):
        result=poisson_deviance_residual([0.,0.,1.,4.],[0.,2.,0.,4.])
        self.assertEqual(result[0],0.)
        self.assertEqual(result[1],-2.)
        self.assertTrue(np.isposinf(result[2]))
        self.assertEqual(result[3],0.)

    def test_joint_pt_permutation_reaches_rapidity_and_lifetime(self):
        data={}
        for obj in ('Jpsi_1','Jpsi_2','Phi'):
            for field in ('mass','pt','px','py','pz','ctau','ctauErr'):
                data[f'{obj}_{field}']=np.array([1. if obj!='Jpsi_2' else 2.])
        ordered,n=order_jpsi(data)
        self.assertEqual(n,1)
        result=object_arrays(ordered,'Jpsi_1')
        self.assertEqual(result['ctau'][0],2.)
        self.assertAlmostEqual(result['y'][0],np.arcsinh(1/np.sqrt(3)))

if __name__=='__main__':unittest.main()
