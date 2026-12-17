import unittest
import numpy as np
from scripts.templates.mass_classifier_observables import summarize_signal_mixture

class SavedGofTests(unittest.TestCase):
    def fixture(self):
        return dict(signal_yields=[3.,2.,1.],prediction=[2.,2.,1.],signal_covariance=np.eye(3).tolist(),prediction_covariance=np.eye(3).tolist())
    def test_missing_cross_covariance_is_conditional(self):
        out=summarize_signal_mixture(self.fixture())
        self.assertFalse(out['cross_covariance_available'])
        self.assertIsNone(out['residual_quadratic'])
        self.assertAlmostEqual(out['standardized_residuals'][0],1/np.sqrt(2))
        self.assertFalse(out['formal_gof_available'])
        diagnostic = out['chi2_diagnostic']
        self.assertAlmostEqual(diagnostic['chi2'], .5)
        self.assertEqual(diagnostic['ndof'], 3)
        self.assertIsNone(diagnostic['p_value'])
    def test_nonpositive_variance_masked_rank_retained(self):
        data=self.fixture();data['residual_covariance']=[[2.,0.,0.],[0.,0.,0.],[0.,0.,-1.]]
        out=summarize_signal_mixture(data)
        self.assertEqual(out['masked_bins'],[1,2]);self.assertAlmostEqual(out['residual_quadratic'],.5)
        self.assertIsNone(out['p_value'])
    def test_low_rank_not_formal(self):
        data=self.fixture();data['residual_covariance']=np.ones((3,3)).tolist()
        out=summarize_signal_mixture(data)
        self.assertEqual(out['covariance_diagnostics']['rank'],1)
        self.assertFalse(out['full_rank_residual_covariance_available'])
    def test_indefinite_not_inverted(self):
        data=self.fixture();data['residual_covariance']=[[1.,2.,0.],[2.,1.,0.],[0.,0.,1.]]
        out=summarize_signal_mixture(data)
        self.assertFalse(out['covariance_diagnostics']['positive_semidefinite'])
        self.assertIsNone(out['residual_quadratic'])

if __name__=='__main__':unittest.main()
