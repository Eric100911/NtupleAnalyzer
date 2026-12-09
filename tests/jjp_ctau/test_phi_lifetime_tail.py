"""Analytical empirical convolution and finite-domain synthetic recovery."""
import unittest
import numpy as np
from scipy.integrate import quad
from scripts.jjp_ctau.lifetime.phi_tail_trial import EmpiricalResponse,fit_tail_model


class EmpiricalTailTests(unittest.TestCase):
    def test_piecewise_convolution_matches_quadrature_and_domain_normalization(self):
        response=EmpiricalResponse(np.array([-.1,0.,.1,.2]),np.array([2.,5.,1.]))
        tau=.07
        for x in (-.12,-.06,.03,.17,.28,.7):
            exact=response.evaluate(np.array([x]),tau)[0][0]
            numerical=sum(quad(lambda u:float(response.heights[i])*np.exp(-(x-u)/tau)/tau,a,min(b,x))[0] for i,(a,b) in enumerate(zip(response.edges[:-1],response.edges[1:])) if x>a)
            self.assertAlmostEqual(exact,numerical,places=10)
        domain=(-.04,.35)
        self.assertAlmostEqual(quad(lambda x:float(response.normalized(np.array([x]),domain,tau)[0][0]),*domain,points=[0.,.1,.2])[0],1.,places=8)
        np.testing.assert_allclose(response.normalized(np.array(domain),domain,tau)[1],[0.,1.],atol=1e-12)
        # CDF derivative agrees with density away from histogram edges.
        x=.04;delta=1e-6
        derivative=(response.evaluate(x+delta,tau)[1]-response.evaluate(x-delta,tau)[1])/(2*delta)
        self.assertAlmostEqual(float(derivative),float(response.evaluate(x,tau)[0]),places=7)

    def test_one_tail_synthetic_recovery(self):
        rng=np.random.default_rng(20261119)
        edges=np.linspace(-.05,.05,101);centers=(edges[1:]+edges[:-1])/2
        counts=np.exp(-.5*(centers/.008)**2)*10000
        response=EmpiricalResponse(edges,counts);n=6000
        chosen=rng.choice(len(counts),size=n,p=counts/counts.sum());base=edges[chosen]+rng.random(n)*np.diff(edges)[chosen]
        values=base+np.where(rng.random(n)<.35,rng.exponential(.055,n),0.)
        domain=(-.05,.5);values=values[(values>=domain[0])&(values<=domain[1])]
        result=fit_tail_model(values,response,1,domain)
        self.assertTrue(result['fit']['success'])
        self.assertLess(abs(result['taus_cm'][0]-.055),.008)
        self.assertLess(abs(result['component_weights_in_fit_domain'][1]-.35),.05)
        self.assertEqual(result['covariance_status'],'positive_definite')
        self.assertAlmostEqual(sum(result['binned']['expected']),len(values),places=7)
        self.assertTrue(all(x>=0 for x in result['component_weights_in_fit_domain']))
        self.assertFalse(result['physics_inference_accepted'])


if __name__=='__main__':unittest.main()
