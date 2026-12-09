import json
from pathlib import Path
import unittest

from scripts.jjp_ctau.lifetime.models import LIFETIME_MODELS


RESULT = (Path(__file__).resolve().parents[2]
          / 'analysis_outputs/jjp_ctau/jpsi_mass_ctau_crosscheck/jpsi_lifetime_comparison.json')


class JpsiExtractedLifetimeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not RESULT.exists():
            raise unittest.SkipTest('Reproduced J/ψ lifetime comparison product is not present')
        cls.summary = json.loads(RESULT.read_text())

    def test_all_samples_and_models_are_saved(self):
        self.assertEqual(self.summary['bootstrap_replicas'], 240)
        self.assertEqual(set(self.summary['results']), {'leading', 'subleading', 'stacked'})
        for sample in self.summary['results'].values():
            for variant in ('shared', 'independent'):
                self.assertEqual(set(sample[variant]['fits']), set(LIFETIME_MODELS))

    def test_double_gaussian_two_exponential_reference_values(self):
        expected = {
            'leading': (.3852273997171996, .0083, 13.787128671188299, 14),
            'subleading': (.4075168713415929, .0108, 18.642627803378936, 14),
            'stacked': (.38706424235672315, .0087, 10.96672375940608, 14),
        }
        for sample, (fraction, error, chi2, ndof) in expected.items():
            fit = self.summary['results'][sample]['independent']['fits']['dg_2exp']
            self.assertAlmostEqual(fit['params']['fprompt'], fraction, places=11)
            self.assertAlmostEqual(fit['errors']['fprompt'], error, delta=.0001)
            self.assertAlmostEqual(fit['chi2'], chi2, places=9)
            self.assertEqual(fit['ndof'], ndof)


if __name__ == '__main__':
    unittest.main()

\n