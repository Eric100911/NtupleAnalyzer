"""Drive the existing Make engine against bounded selected joint-fit inputs."""

import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
import ROOT
import uproot

from ntuple_analyzer import workflow
from ntuple_analyzer.config import load_config
from ntuple_analyzer.mass_lifetime import joint, toys


class MassLifetimeWorkflowTest(unittest.TestCase):
    def test_joint_fits_and_plots_have_independent_invalidation(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            calibration = joint.synthetic_calibration()
            bundle = joint.build_model("3d", calibration)
            data, _ = toys.generate_toy(bundle, dict.fromkeys(bundle.yields, 150))
            columns = {str(key): values for key, values in data.to_numpy().items()}
            columns = {f"sel_{branch}_mass": columns[f"{name}_mass"]
                       for branch, name in zip(joint.BRANCH_OBJECTS, joint.OBJECTS)}
            columns.update(sel_Jpsi_1_pt=np.full(data.numEntries(), 10.),
                           sel_Jpsi_2_pt=np.full(data.numEntries(), 5.))
            with uproot.recreate(root / "selected.root") as output:
                output.mktree("selected", {key: values.dtype for key, values in columns.items()})
                output["selected"].extend(columns)
            (root / "calibration.json").write_text(json.dumps(calibration))
            config_path = root / "config.json"
            config_text = {
                "schema_version": "ntuple-analyzer-analysis/v1", "channel": "JJP",
                "run_dir": "run", "inputs": {"selected_data": {"path": "selected.root"}},
                "mass_lifetime": {
                    "joint-fit": {"mode": "3d", "calibration": "calibration.json"},
                    "mass-lifetime-plots": {"joint_dir": True, "joint_dpi": 55},
                },
            }

            def configure():
                config_path.write_text(json.dumps(config_text))
                return load_config(config_path)

            config = configure()
            graph = workflow.graph(config, "mass-lifetime")
            self.assertEqual(list(graph), ["joint-fit", "mass-lifetime-plots"])
            run = root / "run" / "stages"
            fit, plot = run / "joint-fit", run / "mass-lifetime-plots"
            stamps = lambda: tuple((folder / ".complete.json").stat().st_mtime_ns for folder in (fit, plot))

            self.assertEqual(workflow.run(config, "mass-lifetime"), 0)
            before = stamps()
            self.assertEqual(workflow.run(config, "mass-lifetime"), 0)
            self.assertEqual(stamps(), before)

            config_text["mass_lifetime"]["mass-lifetime-plots"]["caption"] = "Preliminary"
            config = configure()
            self.assertEqual(workflow.run(config, "mass-lifetime"), 0)
            changed = stamps()
            self.assertEqual(changed[0], before[0])
            self.assertGreater(changed[1], before[1])

            (plot / "joint/jpsi1_mass.png").unlink()
            self.assertEqual(workflow.run(config, "mass-lifetime"), 0)
            figures_restored = stamps()
            self.assertEqual(figures_restored[0], changed[0])
            self.assertGreater(figures_restored[1], changed[1])
            self.assertTrue((plot / "joint/jpsi1_mass.png").is_file())

            (fit / "curves.npz").unlink()
            self.assertEqual(workflow.run(config, "mass-lifetime"), 0)
            self.assertGreater(stamps()[0], figures_restored[0])
            self.assertGreater(stamps()[1], figures_restored[1])
            self.assertTrue((fit / "curves.npz").is_file())
