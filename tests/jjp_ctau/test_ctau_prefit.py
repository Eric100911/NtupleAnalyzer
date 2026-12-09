"""Bounded numerical physics checks for finite-domain control prefits (LCG109a)."""
import unittest
import tempfile
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scripts.jjp_ctau.lifetime.prefit import _shapes, fit_ctau_prefit, assemble_calibration, sideband_mask, _normalized_model, _read_control


def provenance(kind='exploratory', verified=False):
    return {'source':'synthetic_test_fixture','selection':'explicit generated control',
            'control_type':kind,'truth_basis':'generator labels in test only',
            'independently_verified':verified}


class PrefitTests(unittest.TestCase):
    def test_all_shapes_normalize_in_asymmetric_finite_domain(self):
        for model,p in [('gaussian',[.1,.08]),('double_gaussian',[.1,.04,.15,.7]),
                        ('nonprompt',[.1,.06,.18]),('prompt_nonprompt',[.1,.06,.18,.4]),
                        ('fake_bilateral',[.1,.06,.18,.6])]:
            lo,hi=-.17,.34
            cdf=_normalized_model(model,p,np.array([lo,hi]),lo,hi)[1]
            integral=quad(lambda x:float(_normalized_model(model,p,x,lo,hi)[0]),lo,hi,epsabs=1.e-10)[0]
            np.testing.assert_allclose(cdf,[0.,1.],atol=1.e-10)
            self.assertAlmostEqual(integral,1.,places=8,msg=model)

    def test_density_and_cdf_match_joint_roofit_lifetime_pdfs(self):
        import ROOT
        from scripts.jjp_ctau.joint.fit import _lifetime_pdfs, synthetic_calibration
        ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.ERROR)
        calibration=synthetic_calibration('double_gaussian')
        lo,hi=-.013,.083
        calibration['ctau_range']=[lo,hi]
        obs=ROOT.RooRealVar('prefit_compare_ctau','',lo,hi)
        p=calibration['lifetime']['jpsi1']
        keep=[]
        pdfs=_lifetime_pdfs(obs,'jpsi1',calibration,{},keep,[],[])
        models={
            'P':('double_gaussian',[p['mean'],p['sigma'],p['sigma2'],p['fraction']]),
            'N':('nonprompt',[p['mean'],p['sigma'],p['tau'],p['sigma2'],p['fraction']]),
            'genuine_comb':('prompt_nonprompt',[p['comb_mean'],p['comb_sigma'],p['comb_tau'],p['comb_prompt_fraction']]),
            'fake':('fake_bilateral',[p['fake_mean'],p['fake_sigma'],p['fake_tau'],p['fake_positive_fraction']])}
        argset=ROOT.RooArgSet(obs)
        for role,(model,parameters) in models.items():
            for x in np.linspace(lo+1.e-5,hi-1.e-5,7):
                obs.setVal(float(x))
                density,cdf,_=_normalized_model(model,parameters,float(x),lo,hi)
                self.assertAlmostEqual(pdfs[role].getVal(argset)/float(density),1.,places=5,msg=role)
                obs.setRange('prefit_compare_integral',lo,float(x))
                integral=pdfs[role].createIntegral(argset,ROOT.RooFit.NormSet(argset),ROOT.RooFit.Range('prefit_compare_integral')).getVal()
                self.assertAlmostEqual(float(integral),float(cdf),places=6,msg=role)

    def test_gaussian_recovery_and_audited_exclusions(self):
        rng=np.random.default_rng(20261119)
        x=np.r_[rng.normal(.002,.009,3500),np.nan,-99999.,-999999.,1.]
        r=fit_ctau_prefit(x,object_name='jpsi1',role='prompt',model='gaussian',domain=(-.04,.04),
                         provenance=provenance('prompt_mc',True),synthetic=True,errors=np.ones(len(x))*.01)
        self.assertTrue(r['fit']['success'])
        self.assertEqual(r['counts']['invalid_or_sentinel'],3)
        self.assertGreaterEqual(r['counts']['outside_domain'],1)
        self.assertLess(abs(r['parameters']['mean']['value']-.002),.0007)
        self.assertLess(abs(r['parameters']['sigma']['value']-.009),.0007)
        self.assertEqual(r['covariance_status'],'positive_definite')
        self.assertFalse(r['production_ready'])
        self.assertEqual(np.asarray(r['correlation']).shape,(2,2))

    def test_nonprompt_recovery(self):
        rng=np.random.default_rng(1106)
        x=rng.normal(.001,.007,5000)+rng.exponential(.025,5000)
        r=fit_ctau_prefit(x,object_name='jpsi2',role='nonprompt',model='nonprompt',domain=(-.05,.15),
                         provenance=provenance('nonprompt_control'),synthetic=True)
        self.assertTrue(r['fit']['success'])
        self.assertLess(abs(r['parameters']['tau']['value']-.025),.003)
        self.assertLess(abs(r['parameters']['sigma']['value']-.007),.002)

    def test_shared_nonprompt_resolution_and_transfer_guard(self):
        rng=np.random.default_rng(99)
        x=rng.normal(.001,.007,4000)+rng.exponential(.025,4000)
        kwargs=dict(object_name='jpsi1',role='nonprompt',model='nonprompt',domain=(-.05,.15),
                    provenance=provenance('nonprompt_control'),synthetic=True)
        diagnostic=fit_ctau_prefit(x,**kwargs)
        self.assertNotIn('tau',assemble_calibration([diagnostic])['lifetime']['jpsi1'])
        fitted=fit_ctau_prefit(x,**kwargs,fixed_resolution={'mean':.001,'sigma':.007,'provenance':'independent prompt control'})
        self.assertAlmostEqual(fitted['parameters']['sigma']['value'],.007)
        self.assertEqual(fitted['parameters']['sigma']['error'],0.)
        self.assertLess(abs(fitted['parameters']['tau']['value']-.025),.002)
        self.assertIn('tau',assemble_calibration([fitted])['lifetime']['jpsi1'])
        prompt=dict(fitted,role='prompt',model='gaussian',parameters={'mean':{'value':.002,'error':.0001},'sigma':{'value':.007,'error':.0001}})
        with self.assertRaises(ValueError):assemble_calibration([prompt,fitted])

    def test_double_gaussian_shared_nonprompt_resolution(self):
        rng=np.random.default_rng(1907); n=4000
        sigma=np.where(rng.random(n)<.8,.006,.014)
        x=rng.normal(0,sigma)+rng.exponential(.03,n)
        r=fit_ctau_prefit(x,object_name='jpsi1',role='nonprompt',model='nonprompt',domain=(-.1,.2),
            provenance=provenance('nonprompt_control'),synthetic=True,
            fixed_resolution={'mean':0.,'sigma':.006,'sigma2':.014,'fraction':.8,'provenance':'independent doubleGaussian control'})
        self.assertLess(abs(r['parameters']['tau']['value']-.03),.003)
        self.assertEqual(r['parameters']['sigma2']['error'],0.)
        self.assertEqual(r['parameters']['fraction']['value'],.8)

    def test_sideband_requires_opposite_resonances(self):
        masses=np.array([[2.95,3.10,1.02],[2.95,2.95,1.02],[3.10,3.10,1.02],[3.25,3.10,1.02]])
        mask=sideband_mask(masses,0,[[2.9,3.0],[3.2,3.3]],[[3.04,3.15],[3.04,3.15],[1.01,1.03]])
        np.testing.assert_array_equal(mask,[True,False,False,True])
        with self.assertRaises(ValueError):
            sideband_mask(masses,0,[[2.9,3.1]],[[3.04,3.15],[3.04,3.15],[1.01,1.03]])

    def test_proxy_is_partial_and_cannot_claim_prompt(self):
        x=np.random.default_rng(5).normal(0,.012,300)
        with self.assertRaises(ValueError):
            fit_ctau_prefit(x,object_name='phi',role='prompt',model='gaussian',domain=(-.1,.1),
                           provenance=provenance('sideband_proxy',True))
        r=fit_ctau_prefit(x,object_name='phi',role='fake',model='fake_bilateral',domain=(-.1,.1),
                         provenance=provenance('sideband_proxy',True))
        result=assemble_calibration([r])
        self.assertFalse(result['production_ready'])
        self.assertNotIn('sigma',result['lifetime'].get('phi',{}))
        self.assertEqual(result['role_results'][0]['role'],'fake')
        with self.assertRaises(ValueError): assemble_calibration([r,r])

    def test_coherent_pt_adapter_and_nonfinite_ordering_rejection(self):
        import uproot
        arrays={'m1':np.array([3.1,2.95]),'m2':np.array([2.95,3.1]),'mp':np.array([1.02,1.02]),
                'pt1':np.array([7.,9.]),'pt2':np.array([9.,7.]),
                't1':np.array([.01,.03]),'t2':np.array([.02,.04]),
                'e1':np.array([.001,.003]),'e2':np.array([.002,.004])}
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/'selected.root'
            def write():
                with uproot.recreate(path) as f:
                    f.mktree('selected',{k:'float64' for k in arrays});f['selected'].extend(arrays)
            write()
            control={'path':str(path),'tree':'selected','object':'jpsi1','ctau_branch':'t1','ctau_error_branch':'e1',
                     'jpsi_order':'pt','ordering_branches':{'pt':['pt1','pt2'],'ctau':['t1','t2'],'ctau_error':['e1','e2']},
                     'provenance':{'control_type':'sideband_proxy'},
                     'sideband':{'mass_branches':['m1','m2','mp'],'axis':0,'intervals':[[2.9,3.0]],
                                 'signal_windows':[[3.04,3.15],[3.04,3.15],[1.01,1.03]]}}
            values,errors,counts=_read_control(control)
            np.testing.assert_allclose(values,[.02,.03]);np.testing.assert_allclose(errors,[.002,.003])
            self.assertEqual(counts['jpsi_swapped_rows'],1)
            arrays['pt1'][0]=np.nan;write()
            with self.assertRaises(ValueError):_read_control(control)

    def test_missing_control_provenance_rejected(self):
        with self.assertRaises(ValueError):
            fit_ctau_prefit(np.zeros(40),object_name='jpsi1',role='prompt',model='gaussian',
                           domain=(-.1,.1),provenance={'source':'MC_filename'})

if __name__=='__main__': unittest.main()
