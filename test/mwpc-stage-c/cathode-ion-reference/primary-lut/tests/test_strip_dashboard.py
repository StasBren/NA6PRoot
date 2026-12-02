#!/usr/bin/env python3
"""Synthetic, read-only smoke test for na60_strip_dashboard.py (no Garfield or K2A)."""
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import na60_strip_dashboard as dashboard


class DashboardSmoke(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.event = "muon_0587"
        self.eval = self.root / "mip_chain_demo" / "k2a" / self.event
        (self.eval / "replay").mkdir(parents=True)
        (self.eval / "prompt").mkdir()
        centers = np.array([5.0, 15.0, 25.0, 35.0])
        ion = pd.DataFrame({"time_center_ns": centers,
                            "U_132": [0.2, 0.1, 0.05, 0.0],
                            "U_133": [0.1, 0.05, 0.0, 0.0],
                            "V_145": [0.15, 0.1, 0.05, 0.0]})
        prompt = pd.DataFrame({"time_center_ns": centers,
                               "U_132": [0.02, 0.0, 0.0, 0.0],
                               "U_133": [0.01, 0.0, 0.0, 0.0],
                               "V_145": [0.03, 0.0, 0.0, 0.0]})
        ion.to_csv(self.eval / "replay" / "waveforms.csv", index=False)
        prompt.to_csv(self.eval / "prompt" / "prompt_waveforms.csv", index=False)

    def test_select_existing_evaluation(self):
        self.assertEqual(dashboard.choose_eval(self.root, self.event, None), self.eval)
        self.assertEqual(dashboard.choose_eval(self.root, self.event, str(self.eval)), self.eval)

    def test_integrated_charge_and_prompt(self):
        d = dashboard.read_curves(self.eval)
        self.assertAlmostEqual(d["dt"], 10.0)
        self.assertEqual(len(d["t"]), 4)
        self.assertEqual(d["planes"]["U"]["total_strips"], 2)
        self.assertAlmostEqual(d["planes"]["U"]["Q_ions"][-1], 5.0)
        self.assertAlmostEqual(d["planes"]["U"]["Q_electrons"][-1], 0.3)
        self.assertAlmostEqual(d["planes"]["V"]["Q_total"][-1], 3.3)

    def test_html_render_is_read_only_and_refuses_overwrite(self):
        out = self.root / "dashboard.html"
        cmd = [sys.executable, str(Path(dashboard.__file__)), "--runs-root", str(self.root),
               "--event", self.event, "--out", str(out)]
        p = subprocess.run(cmd, text=True, capture_output=True, check=False)
        self.assertEqual(p.returncode, 0, p.stderr)
        html = out.read_text()
        self.assertIn("muon_0587", html)
        self.assertIn("Plotly.newPlot", html)
        self.assertIn("cumulative induced charge", html)
        second = subprocess.run(cmd, text=True, capture_output=True, check=False)
        self.assertNotEqual(second.returncode, 0)
        self.assertIn("already exists", second.stderr + second.stdout)
        self.assertTrue((self.eval / "replay" / "waveforms.csv").is_file())
        self.assertTrue((self.eval / "prompt" / "prompt_waveforms.csv").is_file())


if __name__ == "__main__":
    unittest.main()
