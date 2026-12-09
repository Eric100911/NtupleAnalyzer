"""Coarse Phi bins preserve populations and the shared-shape mass likelihood."""
from pathlib import Path
from os import environ
import sys
import json
import unittest
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from scripts.jjp_ctau.mass.shared_shapes import DEFAULT_EDGES,resolve_object_edges,bin_indices,build_simultaneous

PHI_EDGES=np.array([-.05,-.03,-.02,-.015,-.01,-.0075,-.005,-.0025,0,.0025,.005,.0075,.01,.015,.02,.03,.05,.075,.10,.15,.20,.30,.50])
OVERRIDE='Phi='+','.join(str(value) for value in PHI_EDGES)

class PhiCoarseBinningTests(unittest.TestCase):
    def test_phi_override_keeps_default_jpsi_bins_and_inclusive_domain(self):
        edges=resolve_object_edges(('Jpsi_1','Jpsi_2','Phi'),DEFAULT_EDGES,[OVERRIDE])
        np.testing.assert_array_equal(edges['Jpsi_1'],DEFAULT_EDGES)
        np.testing.assert_array_equal(edges['Jpsi_2'],DEFAULT_EDGES)
        np.testing.assert_array_equal(edges['Phi'],PHI_EDGES)
        self.assertEqual(len(edges['Phi'])-1,22)
        core=(PHI_EDGES[:-1]>=-.01)&(PHI_EDGES[1:]<=.01)
        np.testing.assert_allclose(np.diff(PHI_EDGES)[core],.0025)
        # Final endpoint and every interior boundary enter exactly one category.
        values=np.r_[PHI_EDGES,[-.051,.501,np.nan]]
        indices=bin_indices(values,edges['Phi'])
        self.assertEqual(int((indices>=0).sum()),len(PHI_EDGES))
        self.assertEqual(indices[len(PHI_EDGES)-1],21)
        with self.assertRaises(ValueError):resolve_object_edges(('Phi',),DEFAULT_EDGES,['Jpsi_1=0,1'])
        with self.assertRaises(ValueError):resolve_object_edges(('Phi',),DEFAULT_EDGES,[OVERRIDE,OVERRIDE])

    def test_all_22_categories_share_mass_shapes_and_keep_independent_yields(self):
        import ROOT
        ROOT.gROOT.SetBatch(True)
        masses=np.tile(np.linspace(.995,1.065,12),22)
        indices=np.repeat(np.arange(22),12)
        bundle=build_simultaneous('Phi',masses,indices,22)
        signals=[ROOT.addressof(bundle['models'][i].pdfList().at(0)) for i in range(22)]
        backgrounds=[ROOT.addressof(bundle['models'][i].pdfList().at(1)) for i in range(22)]
        self.assertEqual(len(set(signals)),1)
        self.assertEqual(len(set(backgrounds)),1)
        yields=[ROOT.addressof(bundle['models'][i].coefList().at(0)) for i in range(22)]
        self.assertEqual(len(set(yields)),22)
        self.assertEqual(bundle['data'].numEntries(),264)
        np.testing.assert_array_equal(bundle['counts'],12)

    def test_actual_22bin_fit_keeps_population_and_full_profile_covariance(self):
        bundle=Path(environ.get('JJP_CTAU_REFERENCE', Path(__file__).resolve().parents[2]/'analysis_outputs/ctau_mass_extracted_20261203'))
        path=bundle/'data_yields_phi_coarse/Phi/yields.json'
        if not path.exists():self.skipTest('Production fit products are not installed')
        record=json.loads(path.read_text())
        self.assertEqual(sum(record['counts']),46005)
        np.testing.assert_array_equal(record['edges_cm'],PHI_EDGES)
        with np.load(bundle/'data_yields_phi_coarse/Phi/selected_mass_ctau.npz') as new, np.load(bundle/'data_yields_final/Phi/selected_mass_ctau.npz') as old:
            for name in ('mass_GeV','ctau_cm','ctauErr_cm'):
                np.testing.assert_array_equal(new[name],old[name])
            np.testing.assert_array_equal(np.bincount(new['bin_index'],minlength=22),record['counts'])
        indices=[record['fit']['full_parameter_order'].index(f'Nsig_bin{i:03d}') for i in range(22)]
        covariance=np.asarray(record['signal_yield_covariance'])
        full=np.asarray(record['fit']['full_covariance'])
        np.testing.assert_array_equal(covariance,full[np.ix_(indices,indices)])
        self.assertEqual(np.linalg.matrix_rank(covariance),22)
        self.assertGreater(np.linalg.eigvalsh(covariance).min(),0)
        self.assertGreater(np.abs(covariance-np.diag(np.diag(covariance))).max(),1.)
        self.assertFalse(record['extraction_measurement_accepted'])

if __name__=='__main__':unittest.main()
