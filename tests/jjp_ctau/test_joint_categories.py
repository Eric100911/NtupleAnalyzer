"""Regression checks for simultaneous categories and saved joint projections."""

from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np
import ROOT

from ntuple_analyzer.mass_lifetime import joint, toys


class JointCategoriesTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.calibration = joint.synthetic_calibration("gaussian")
        bundle = joint.build_model("5d", cls.calibration)
        cls.columns = {}
        for i, label in enumerate(("low score", "high score")):
            counts = dict.fromkeys(bundle.yields, 230 + i * 30)
            data, _ = toys.generate_toy(bundle, counts, seed=20261119 + i)
            cls.columns[label] = {str(key): values for key, values in data.to_numpy().items()}

    def test_fixed_shapes_match_independent_categories(self):
        options = dict(mode="5d", calibration=self.calibration, projection_bins=20)
        independent, _ = joint.fit_joint(self.columns, scope="independent", **options)
        simultaneous, _ = joint.fit_joint(self.columns, scope="simultaneous", **options)
        self.assertTrue(simultaneous["convergence_passed"])
        for label in self.columns:
            a, b = [result["category_results"][label] for result in (independent, simultaneous)]
            self.assertEqual(a["entries"], b["entries"])
            for name, row in a["yields"].items():
                self.assertAlmostEqual(row["value"], b["yields"][name]["value"], delta=.5)
                self.assertAlmostEqual(row["error"], b["yields"][name]["error"], delta=.2)

    def test_mixed_treatments_and_saved_projections(self):
        from ntuple_analyzer.mass_lifetime import categories

        treatments = {
            "mass_jpsi1_mean": "shared",
            "jpsi1_mean": {"treatment": "shared", "min": -.006, "max": .006,
                           "constraint_sigma": .002},
            "mass_jpsi2_sigma": "independent",
            "mass_phi_mean": "fixed",
        }
        result, curves = categories.fit_simultaneous_categories(
            self.columns, "5d", self.calibration, treatments, projection_bins=20)
        self.assertTrue(result["convergence_passed"])
        self.assertEqual([row["parameter"] for row in result["constraints"]], ["shared_jpsi1_mean"])
        order = result["floating_parameter_order"]
        self.assertEqual(order.count("shared_mass_jpsi1_mean"), 1)
        self.assertIn("category_0_mass_jpsi2_sigma", order)
        self.assertIn("category_1_mass_jpsi2_sigma", order)
        self.assertTrue(all("mass_phi_mean" not in name for name in order))
        covariance = np.asarray(result["floating_parameter_covariance"])
        np.testing.assert_allclose(covariance, covariance.T)
        self.assertEqual(covariance.shape, (len(order), len(order)))
        self.assertIn("low score:sss_PP|high score:sss_PP", result["cross_category_signal_yield_covariance"])

        with TemporaryDirectory() as temporary:
            source, output = Path(temporary) / "fit", Path(temporary) / "plots"
            joint.save_fit_products(source, result, curves)
            script = (
                "import sys\n"
                "sys.modules['ROOT'] = None\n"
                "from ntuple_analyzer.mass_lifetime.views import replot_joint\n"
                "replot_joint(*sys.argv[1:])\n"
            )
            subprocess.run([sys.executable, "-c", script, str(source), str(output)], check=True)
            self.assertEqual(len(list(output.rglob("*.png"))), 10)
