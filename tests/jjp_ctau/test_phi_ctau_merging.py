"""Conservation and exact profile-covariance checks for declared Phi merges."""
from pathlib import Path
from os import environ
import json
import sys
import unittest
import numpy as np
REPO=Path(__file__).resolve().parents[2]
if str(REPO) not in sys.path:sys.path.insert(0,str(REPO))
from scripts.jjp_ctau.studies.phi_bin_merging import SCHEMES,validate_merge_edges,validate_actual_products,mass_bin_diagnostics
from scripts.jjp_ctau.mass.shared_shapes import bin_indices
BASE=np.array([-.05,-.03,-.02,-.015,-.01,-.0075,-.005,-.0025,0,.0025,.005,.0075,.01,.015,.02,.03,.05,.075,.10,.15,.20,.30,.50])

class PhiCtauMergingTests(unittest.TestCase):
    def test_predeclared_merges_preserve_domain_and_all_original_boundaries(self):
        for (name,edges),bins in zip(SCHEMES.items(),(18,14)):
            validate_merge_edges(BASE,edges)
            self.assertEqual(len(edges)-1,bins)
            values=np.r_[BASE,np.linspace(-.05,.5,1001),[-.051,.501,np.nan]]
            before=bin_indices(values,BASE)>=0;after=bin_indices(values,edges)>=0
            np.testing.assert_array_equal(after,before)
            self.assertEqual(int(np.histogram(values[after],edges)[0].sum()),int(after.sum()))
        with self.assertRaises(ValueError):validate_merge_edges(BASE,[-.05,.001,.5])
        with self.assertRaises(ValueError):validate_merge_edges(BASE,[-.03,0,.5])

    def test_saved_merged_products_preserve_population_covariance_and_gls(self):
        bundle=Path(environ.get('JJP_CTAU_REFERENCE', REPO/'analysis_outputs/ctau_mass_extracted_20261203'))
        if not (bundle/'phi_bin_merging/summary.json').exists():self.skipTest('Actual merged-fit products are not installed')
        for scheme in SCHEMES:
            directory=bundle/'phi_bin_merging'/scheme
            mass,lifetime,validation=validate_actual_products(directory/'mass',directory/'lifetime',bundle/'data_yields_phi_coarse')
            self.assertEqual(validation['candidate_count'],46005)
            self.assertEqual(validation['covariance_rank'],len(SCHEMES[scheme])-1)
            self.assertEqual(mass['fit']['n_floating_parameters'],2*len(mass['counts'])+4)
            self.assertEqual(len(lifetime['fits']),4)
            rows=mass_bin_diagnostics(mass)
            self.assertEqual(sum(row['mass_cells_used'] for row in rows)-mass['fit']['n_floating_parameters'],mass['gof']['pearson_ndof'])
            self.assertFalse(mass['extraction_measurement_accepted'])

if __name__=='__main__':unittest.main()
