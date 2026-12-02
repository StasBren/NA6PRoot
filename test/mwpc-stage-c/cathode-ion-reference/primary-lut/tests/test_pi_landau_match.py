#!/usr/bin/env python3
"""Synthetic regression and frozen selection checks; no Geant4 or K2A execution."""
import csv
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import pi_landau_match as m


class LandauMatchTests(unittest.TestCase):
    def test_frozen_geant4_selection_and_energy_scale(self):
        rows, digest = m.load_selection(m.SELECTION)
        self.assertEqual(len(rows), 1000)
        self.assertEqual(len(digest), 64)
        self.assertEqual([sum(r["channel"] == c for r in rows.values())
                          for c in ("Jpsi", "Phi", "Omega")], [334, 333, 333])
        mean = sum(float(r["edep_eV"]) for r in rows.values()) / 1000
        self.assertAlmostEqual(mean, 1268.479197872105, places=5)

    def test_exact_archive_identity_and_induced_charge(self):
        selections, _ = m.load_selection(m.SELECTION)
        crossing, g = next(iter(selections.items()))
        with tempfile.TemporaryDirectory() as tmp:
            ex = Path(tmp)
            metadata = {
                "crossing_id": crossing,
                "station": int(g["station"]),
                "det_id": int(g["det_id"]),
                "pdg": int(g["pdg"]),
                "path_length_mm": float(g["path_length_mm"]),
            }
            (ex / "muon_0000.event.json").write_text(json.dumps(metadata))
            event = {
                "event": "muon_0000", "electrons": "50", "clusters": "20",
                "ion_charge_fC": "300", "k2a_usable": "True", "k2a_status": "OK",
                "U_tp100_sum_peak_fC": "17", "V_tp100_sum_peak_fC": "16",
                "U_tp100_lead_peak_fC": "5", "V_tp100_lead_peak_fC": "4",
            }
            for t in m.TIME_WINDOWS:
                event[f"U_ion_fC_t{t}"] = str(t / 10)
                event[f"V_ion_fC_t{t}"] = str(t / 20)
            row = m.matched(selections, [event], ex)[0]
            self.assertAlmostEqual(row["edep_eV"], float(g["edep_eV"]))
            self.assertAlmostEqual(row["UV_ion_t500_fC"], 75.0)
            self.assertEqual(row["U_sum_peak_100_fC_equiv"], 17.0)
            event["event"] = "muon_0001"
            with self.assertRaisesRegex(RuntimeError, "no extracted event.json"):
                m.matched(selections, [event], ex)

    def test_selection_only_no_overwrite(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "new"
            m.main(["--selection-only", "--no-plots", "--out", str(out)])
            report = json.loads((out / "summary.json").read_text())
            self.assertEqual(report["selection"]["n_original_geant4_crossings"], 1000)
            self.assertEqual(report["archive"]["n_matched"], 0)
            with self.assertRaisesRegex(RuntimeError, "refusing overwrite"):
                m.main(["--selection-only", "--no-plots", "--out", str(out)])


if __name__ == "__main__":
    unittest.main()
