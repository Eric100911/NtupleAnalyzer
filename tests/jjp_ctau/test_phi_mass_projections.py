"""Saved-PDF mass projections preserve category data and integrated components."""
import json
from pathlib import Path
from os import environ
import unittest
import numpy as np
from scripts.jjp_ctau.plotting.phi_projections import select_central_bins, conditional_mass_gof, load_projections

BASE=Path(environ.get('JJP_CTAU_REFERENCE', Path(__file__).resolve().parents[2]/'analysis_outputs/ctau_mass_extracted_20261203'))

class PhiMassProjectionTests(unittest.TestCase):
    def test_central_category_selection_and_conditional_dof(self):
        self.assertEqual(select_central_bins([-.02,-.01,-.005,0,.005,.01,.02]),[1,2,3,4])
        gof=conditional_mass_gof([10,20,2,5],[10,10,4,5])
        self.assertEqual(gof['mass_cells_used'],3)
        self.assertEqual(gof['conditional_ndof'],1)
        self.assertAlmostEqual(gof['pearson_chi2_expected_ge_5'],10.)
        self.assertIn('Not an independent category refit',gof['interpretation'])

    def test_saved_baseline_components_match_mass_fit_and_category_data(self):
        source=BASE/'data_yields_phi_coarse/Phi'
        if not (source/'mass_fit.root').exists():self.skipTest('Saved production workspace not installed')
        payload=load_projections(source)
        self.assertEqual(len(payload['projections']),8)
        # Preserve the production RooFit numerical integrals exactly. The
        # threshold-background cell integrals sum to 1 within 5e-5 here.
        self.assertAlmostEqual(payload['signal_mass_probability_sum'],1.,delta=1e-4)
        self.assertAlmostEqual(payload['background_mass_probability_sum'],1.,delta=1e-4)
        for row in payload['projections']:
            np.testing.assert_allclose(np.asarray(row['signal_expected'])+row['background_expected'],row['expected'],rtol=1e-13)
            self.assertEqual(sum(row['observed']),row['candidates'])
            self.assertAlmostEqual(sum(row['signal_expected']),row['signal_yield'],delta=1e-4*max(row['signal_yield'],1.))
            self.assertAlmostEqual(sum(row['background_expected']),row['background_yield'],delta=1e-4*max(row['background_yield'],1.))
            self.assertEqual(row['gof']['conditional_ndof'],48)

    def test_merged_mapping_preserves_whole_selected_population(self):
        reference=BASE/'data_yields_phi_coarse/Phi/selected_mass_ctau.npz'
        if not reference.exists():self.skipTest('Production input not installed')
        checked=0
        with np.load(reference) as old:
            for variant in ('central_005','central_010'):
                directory=BASE/'phi_bin_merging'/variant/'mass/Phi'
                if not (directory/'yields.json').exists():continue
                summary=json.loads((directory/'yields.json').read_text())
                with np.load(directory/'selected_mass_ctau.npz') as merged:
                    np.testing.assert_array_equal(old['mass_GeV'],merged['mass_GeV'])
                    np.testing.assert_array_equal(old['ctau_cm'],merged['ctau_cm'])
                    counts=np.array([np.histogram(merged['mass_GeV'][merged['bin_index']==i],summary['gof']['mass_edges_GeV'])[0] for i in range(len(summary['counts']))])
                    np.testing.assert_array_equal(counts,summary['gof']['observed'])
                    np.testing.assert_array_equal(counts.sum(axis=1),summary['counts'])
                    self.assertEqual(counts.sum(),46005)
                checked+=1
        if not checked:self.skipTest('Merged products not installed')

if __name__=='__main__':unittest.main()
