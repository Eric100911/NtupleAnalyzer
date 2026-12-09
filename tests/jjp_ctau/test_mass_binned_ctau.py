"""Behavioral checks for shared-shape mass-yield extraction; source LCG109a."""
from pathlib import Path
import sys
import unittest
from unittest.mock import patch
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from scripts.jjp_ctau.mass.shared_shapes import bin_indices, build_simultaneous, fit_bundle, summarize, load_mass_ctau_selected
import ROOT
ROOT.gROOT.SetBatch(True)
ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.ERROR)

class MassBinnedCtauTests(unittest.TestCase):
    def test_edges_are_exhaustive_and_last_edge_inclusive(self):
        actual=bin_indices(np.array([-.1,0.,.1,.2,.3,np.nan]),[0.,.1,.2])
        np.testing.assert_array_equal(actual,[-1,0,1,1,-1,-1])
        with self.assertRaises(ValueError):bin_indices(np.array([0.]),[0.,0.])

    def test_selected_loader_applies_one_stable_pt_permutation_without_error_cut(self):
        class FakeBranch:
            def __init__(self, values):
                self.values = values

            def array(self, entry_stop=None, library=None):
                return np.asarray(self.values[:entry_stop] if entry_stop else self.values)

        class FakeTree:
            def __init__(self, branches):
                self.branches = branches
                self.num_entries = 2

            def keys(self):
                return list(self.branches)

            def __getitem__(self, name):
                return FakeBranch(self.branches[name])

        class FakeRoot:
            def __init__(self, tree):
                self.tree = tree

            def __enter__(self):
                return self

            def __exit__(self, *args):
                return False

            def __getitem__(self, name):
                if name != 'selected':
                    raise KeyError(name)
                return self.tree

        columns = {}
        for obj, base in [('Jpsi_1', 100.), ('Jpsi_2', 200.), ('Phi', 300.)]:
            for field, offset in [('mass', 1.), ('ctau', 2.), ('ctauErr', 3.)]:
                columns[f'sel_{obj}_{field}'] = [base + offset, base + offset + 10.]
        columns['sel_Jpsi_1_pt'] = [5., 7.]
        columns['sel_Jpsi_2_pt'] = [9., 7.]
        columns['sel_Phi_pt'] = [3., 3.]
        columns['sel_Jpsi_2_ctauErr'][0] = -1.
        fake_root = FakeRoot(FakeTree(columns))

        with patch('uproot.open', return_value=fake_root):
            data, source = load_mass_ctau_selected(Path('unused.root'), 'selected')

        self.assertEqual(source['rows_read'], 2)
        self.assertEqual(source['jpsi_swaps'], 1)
        np.testing.assert_array_equal(data['Jpsi_1_mass'], [201., 111.])
        np.testing.assert_array_equal(data['Jpsi_1_ctau'], [202., 112.])
        np.testing.assert_array_equal(data['Jpsi_1_ctauErr'], [-1., 113.])
        np.testing.assert_array_equal(data['Jpsi_2_mass'], [101., 211.])

    def test_shared_shapes_and_independent_yields_recover_toy(self):
        ROOT.RooRandom.randomGenerator().SetSeed(271828)
        # Generate exactly known component counts with the production shape builders.
        from scripts.jjp_ctau.mass.shared_shapes import mass_shapes
        mass,signal,background,keep,_=mass_shapes('Phi')
        masses=[];indices=[];truth=[1800,1200,600]
        for i,(ns,nb) in enumerate(zip(truth,[1200,1800,2400])):
            for pdf,count in ((signal,ns),(background,nb)):
                toy=pdf.generate(ROOT.RooArgSet(mass),count)
                masses.extend(toy.get(j).getRealValue('mass') for j in range(count))
                indices.extend([i]*count)
        bundle=build_simultaneous('Phi',np.array(masses),np.array(indices),3)
        a=bundle['models'][0];b=bundle['models'][1]
        self.assertEqual(ROOT.addressof(a.pdfList().at(0)),ROOT.addressof(b.pdfList().at(0)))
        self.assertEqual(ROOT.addressof(a.pdfList().at(1)),ROOT.addressof(b.pdfList().at(1)))
        self.assertNotEqual(ROOT.addressof(a.coefList().at(0)),ROOT.addressof(b.coefList().at(0)))
        result,seed,attempts=fit_bundle(bundle)
        report=summarize(bundle,result,[-.05,0.,.01,.5],seed,attempts)
        self.assertTrue(report['fit']['accepted_covariance'],report['fit'])
        cov=np.array(report['signal_yield_covariance']);self.assertTrue(np.all(np.linalg.eigvalsh(cov)>0))
        self.assertGreater(np.max(np.abs(cov-np.diag(np.diag(cov)))),1.)
        pulls=(np.array(report['signal_yields'])-truth)/np.sqrt(np.diag(cov))
        self.assertTrue(np.all(np.abs(pulls)<4.),pulls)
        self.assertEqual(report['counts'],[3000,3000,3000])
        # Empty bins are explicit and do not create unconstrained yield variables.
        empty=build_simultaneous('Phi',np.array(masses),np.array(indices),4)
        self.assertNotIn(3,empty['yields'])
        self.assertEqual(empty['counts'][3],0)

if __name__=='__main__':unittest.main()
