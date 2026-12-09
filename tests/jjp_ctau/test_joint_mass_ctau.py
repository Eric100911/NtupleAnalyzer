#!/usr/bin/env python3
"""Bounded meaningful checks of composition, domains, ordering and closure."""
import copy
import unittest
import numpy as np
import ROOT
from scripts.jjp_ctau.joint.fit import (build_model, component_table, synthetic_calibration,
    validate_calibration, make_dataset, generate_toy, fit_model, summarize_fit, compare_modes, profile_yield)
from scripts.jjp_ctau.studies.raw import order_jpsi, FIELDS


class JointFitTest(unittest.TestCase):
    def test_components_calibration_and_common_permutation(self):
        self.assertEqual([len(component_table(m)) for m in ('3d', '5d', '6d')], [8, 11, 15])
        cal = synthetic_calibration()
        with self.assertRaisesRegex(ValueError, 'Synthetic'):
            validate_calibration(cal, '6d', real_data=True)
        del cal['lifetime']['phi']['fake_tau']
        with self.assertRaisesRegex(ValueError, 'Incomplete'):
            validate_calibration(cal, '6d')
        data = {f'Jpsi_{i}_{field}': np.array([10. * i + j, 30. * i + j])
                for i in (1, 2) for j, field in enumerate(FIELDS)}
        data['Jpsi_1_pt'], data['Jpsi_2_pt'] = np.array([1., 5.]), np.array([2., 5.])
        ordered, swaps = order_jpsi(data)
        self.assertEqual(swaps, 1)
        for field in FIELDS:
            self.assertEqual(ordered['Jpsi_1_' + field][0], data['Jpsi_2_' + field][0])
            self.assertEqual(ordered['Jpsi_1_' + field][1], data['Jpsi_1_' + field][1])
            self.assertTrue(np.array_equal(np.sort(np.r_[ordered['Jpsi_1_' + field], ordered['Jpsi_2_' + field]]),
                                           np.sort(np.r_[data['Jpsi_1_' + field], data['Jpsi_2_' + field]])))

    def test_domains_and_gaussian_negative_tail(self):
        bundle = build_model('5d', synthetic_calibration('gaussian'))
        columns = {k: np.full(4, (v.getMin() + v.getMax()) / 2) for k, v in bundle.observables.items()}
        columns['jpsi1_ctau'][:] = [-.01, .01, -.15, np.nan]
        columns['jpsi2_mass'][1] = 3.31
        data, selection = make_dataset(columns, bundle)
        self.assertEqual(data.numEntries(), 2)
        self.assertEqual(selection['negative_ctau']['jpsi1_ctau'], 2)
        obs = bundle.observables['jpsi1_ctau']
        obs.setRange('negative_test', obs.getMin(), 0.)
        prompt = bundle.components['sss_PP'].getComponents().find('jpsi1_prompt_core')
        fraction = prompt.createIntegral(ROOT.RooArgSet(obs), ROOT.RooFit.NormSet(ROOT.RooArgSet(obs)), ROOT.RooFit.Range('negative_test')).getVal()
        self.assertAlmostEqual(fraction, .5, delta=.001)
        for pdf in bundle.components.values():
            integral = pdf.createIntegral(ROOT.RooArgSet(*bundle.observables.values()), ROOT.RooFit.NormSet(ROOT.RooArgSet(*bundle.observables.values()))).getVal()
            self.assertAlmostEqual(integral, 1., places=6)

    def test_paired_same_event_comparison(self):
        report = compare_modes(synthetic_calibration(), seed=20261122)
        self.assertEqual(report['five_dimensional']['entries'], report['six_dimensional']['entries'])
        self.assertTrue(report['five_dimensional']['convergence_passed'])
        self.assertTrue(report['six_dimensional']['convergence_passed'])
        six = report['six_dimensional']
        names = six['yield_order']
        indices = [names.index('sss_PPP'), names.index('sss_PPN')]
        expected_variance = sum(six['yield_covariance'][i][j] for i in indices for j in indices)
        self.assertAlmostEqual(report['prompt_pair_6d']['error'] ** 2, expected_variance, places=6)
        self.assertEqual(report['prompt_pair_5d']['components'], ['sss_PP'])

    def test_constraint_and_profile_common_nll(self):
        cal = synthetic_calibration('gaussian')
        for value, spec in [(-.1, {}), (.045, {'fixed': False, 'min': -1., 'max': 1.})]:
            bad = copy.deepcopy(cal)
            bad['parameters']['jpsi1_tau'] = dict(value=value, **spec)
            with self.assertRaises(ValueError):
                build_model('5d', bad)
        bad = copy.deepcopy(cal)
        bad['parameters']['jpsi1_fraction'] = {'value': 1.4}
        with self.assertRaises(ValueError):
            build_model('5d', bad)
        cal['parameters']['jpsi1_mean'] = {'value': 0., 'min': -.005, 'max': .005, 'constraint_sigma': .001}
        cal['parameters']['jpsi1_tau'] = {'value': .045, 'min': .001, 'max': .2, 'constraint_sigma': .004, 'provenance': 'synthetic independent calibration'}
        bundle = build_model('5d', cal, total_events=7000)
        data, _ = generate_toy(bundle, seed=20261123)
        result = fit_model(bundle, data)
        report = summarize_fit(bundle, data, result)
        self.assertTrue(report['convergence_passed'])
        self.assertEqual(len(report['constraints']), 2)
        self.assertAlmostEqual(bundle.parameters['mass_jpsi1_mean'].getVal(), 3.096)
        self.assertNotEqual(bundle.parameters['mass_jpsi1_mean'].GetName(), bundle.parameters['jpsi1_mean'].GetName())
        self.assertAlmostEqual(report['parameters']['mass_jpsi1_mean']['value'], 3.096)
        self.assertIn('jpsi1_tau', report['floating_parameter_order'])
        scan = profile_yield(bundle, data, result, points=5)
        self.assertTrue(all(row['status'] == 0 for row in scan['points']))
        self.assertLess(abs(min(row['delta_nll'] for row in scan['points'])), .01)
        self.assertTrue(all(x is not None for x in scan['approximate_delta_nll_half_crossings']))

    def test_fixed_template_5d_6d_closure(self):
        for mode, seed in [('5d', 20261120), ('6d', 20261121)]:
            bundle = build_model(mode, synthetic_calibration(), total_events=10000)
            counts = {name: 550 if name.startswith('sss') else 350 + i * 25 for i, name in enumerate(bundle.yields)}
            data, truth = generate_toy(bundle, counts, seed)
            result = fit_model(bundle, data)
            report = summarize_fit(bundle, data, result, truth)
            self.assertEqual(report['status'], 0)
            self.assertEqual(report['covariance_quality'], 3)
            self.assertLess(report['edm'], .001)
            self.assertLess(abs(report['sum_component_yields'] - data.numEntries()), 2.)
            self.assertFalse(any(row['at_boundary'] for row in report['yields'].values()))
            self.assertLess(max(abs(row['pull']) for row in report['yields'].values()), 5.)
            self.assertTrue(np.all(np.linalg.eigvalsh(report['yield_covariance']) > 0))
            print(mode, {k: report[k] for k in ('entries', 'status', 'covariance_quality', 'edm', 'sum_component_yields')},
                  'max_abs_pull', max(abs(row['pull']) for row in report['yields'].values()))


if __name__ == '__main__':
    unittest.main()
