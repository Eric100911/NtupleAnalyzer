"""Statistical invariants for finite-bin ctau fits (requires LCG 109a)."""
import importlib.util
from pathlib import Path
import unittest
import numpy as np

spec=importlib.util.spec_from_file_location('binned_ctau_models',Path(__file__).resolve().parents[2]/'scripts/jjp_ctau/lifetime/models.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
EDGES=np.array([-.05,-.03,-.02,-.015,-.01,-.0075,-.005,-.003,-.002,-.001,-.0005,0,.0005,.001,.002,.003,.005,.0075,.01,.015,.02,.03,.05,.075,.10,.15,.20,.30,.50])

class LifetimeTests(unittest.TestCase):
    def test_all_models_normalize_and_finite_extreme(self):
        p=dict(mean=.001,sigma=.002,sigma2=.008,fcore=.7,fprompt=.6,tau=.03,tau2=.15,fshort=.8)
        for kind in ('gaussian','double_gaussian')+m.LIFETIME_MODELS:
            probabilities=m.integrate_model(EDGES,kind,p)
            self.assertAlmostEqual(sum(probabilities),1.,places=12)
            self.assertTrue(np.all(probabilities>=0))
        p.update(mean=-.019,sigma=.00005,tau=.0001,tau2=1.8)
        self.assertTrue(np.isfinite(m.integrate_model(EDGES,'dg_2exp',p)).all())

    def test_double_gaussian_fraction_is_within_domain(self):
        edges=np.linspace(-.002,.006,20);p=dict(mean=.001,sigma=.002,sigma2=.02,fcore=.3)
        expected=.3*m.integrate_model(edges,'gaussian',p)+.7*m.integrate_model(edges,'gaussian',dict(mean=p['mean'],sigma=p['sigma2']))
        np.testing.assert_allclose(m.integrate_model(edges,'double_gaussian',p),expected)

    def test_gls_recovery_full_covariance_effect_and_hessian(self):
        p=dict(norm=20000.,fprompt=.65,mean=.0002,sigma=.002,tau=.035)
        y=p['norm']*m.integrate_model(EDGES,'g_exp',p)
        diag=np.maximum(y,5.);direction=np.linspace(-1,1,len(y));cov=np.diag(diag)+30*np.outer(direction,direction)
        fit=m.fit_signal_yields(y,cov,EDGES,'g_exp',n_starts=1)
        for key in ('norm','fprompt','sigma','tau'):
            self.assertAlmostEqual(fit['params'][key]/p[key],1.,places=4)
        self.assertEqual(fit['ndof'],len(y)-5)
        self.assertEqual(fit['hessian_covariance_multiplier'],2.)
        perturb=y+15*direction
        full=m.fit_signal_yields(perturb,cov,EDGES,'g_exp',n_starts=1)
        diagonal=m.fit_signal_yields(perturb,np.diag(np.diag(cov)),EDGES,'g_exp',n_starts=1)
        self.assertGreater(abs(full['chi2']-diagonal['chi2']),.01)

    def test_covariance_modes_do_not_regularize(self):
        whitening,info=m.covariance_modes(np.diag([10.,0.,-1.]))
        self.assertEqual(info['rank'],1);self.assertEqual(info['material_negative_modes'],1)
        self.assertEqual(whitening.shape,(1,3))

    def test_absent_nonprompt_is_flagged(self):
        p=dict(mean=0.,sigma=.002)
        y=50000*m.integrate_model(EDGES,'gaussian',p)
        fit=m.fit_signal_yields(y,np.diag(np.maximum(y,1.)),EDGES,'g_exp',n_starts=1)
        self.assertEqual(fit['status'],'flagged')
        self.assertTrue(fit['boundary_parameter_indices'] or fit['n_identifiable_parameters']<fit['n_float_parameters'])

    def test_hessian_near_ordered_lifetime_boundary(self):
        q,_,_=m._setup('g_2exp',20000.)
        q[-2]=.00011  # a central step of .0005 would reverse lifetime order
        def objective(v):
            prob=m.integrate_model(EDGES,'g_2exp',m._decode(v,'g_2exp'))
            return float(prob@prob)
        self.assertTrue(np.isfinite(m._hessian(objective,q)).all())

    def test_mc_poisson_fit_retains_all_bins(self):
        counts=np.round(20000*m.integrate_model(EDGES,'gaussian',dict(mean=.0003,sigma=.0025)))
        fit=m.fit_binned_gaussian(counts,EDGES)
        self.assertAlmostEqual(fit['params']['sigma'],.0025,places=5)
        self.assertEqual(fit['pooled_bin_ranges'][0][0],0)
        self.assertEqual(fit['pooled_bin_ranges'][-1][1],len(counts))
        self.assertAlmostEqual(sum(fit['pooled_observed']),counts.sum())
        self.assertEqual(fit['ndof'],len(fit['pooled_bin_ranges'])-3)

if __name__=='__main__':unittest.main()
