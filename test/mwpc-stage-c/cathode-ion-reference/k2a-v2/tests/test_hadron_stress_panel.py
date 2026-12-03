"""No-physics tests: hadron stress panel chooses real supported PDGs and never overwrites."""
import json
from pathlib import Path
import sys
import tempfile
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from hadron_stress_panel import CASES,plan,read_tracks,status

class HadronPanel(unittest.TestCase):
    def test_exact_physical_probe_catalogue(self):
        names=[x[0] for x in CASES]
        self.assertEqual(len(names),13)
        self.assertEqual(len(set(names)),13)
        self.assertIn("alpha_0p30",names)
        self.assertIn("deuteron_0p30",names)
        self.assertIn("proton_0p15",names)
        self.assertTrue(all(.03<=x[3]<=20 for x in CASES))
        self.assertEqual([x[1] for x in CASES if x[0]=="muon_control_3p0"],[13])

    def test_plan_is_explicitly_not_k2a_nor_absorber_rate(self):
        with tempfile.TemporaryDirectory() as t:
            root=Path(t)/"run"
            plan(root)
            j=json.loads((root/"plan.json").read_text())
            self.assertTrue(j["not_end_to_end_K2A"])
            self.assertTrue(j["no_observed_absorber_background_rate"])
            self.assertEqual(len(j["cases"]),13)
            self.assertEqual(j["geant_events_per_case"],8)
            with self.assertRaisesRegex(RuntimeError,"overwrite"):
                plan(root)
            status(root)

    def test_heed_complete_track_schema(self):
        with tempfile.TemporaryDirectory() as t:
            p=Path(t)/"heed_tracks.csv"
            p.write_text(
                "track,clusters,electrons,total_dE_eV,mean_cluster_electrons,max_cluster_electrons,max_cluster_dE_eV\n"+
                "0,7,60,1250,8.57,34,450\n1,10,140,2000,14,90,1300\n")
            data=read_tracks(p)
            self.assertEqual(data["tracks"],2)
            self.assertEqual(data["mean_conduction_electrons_per_full_track"],100)
            self.assertEqual(data["max_cluster_electrons"],90)
            self.assertEqual(data["maximum_conduction_electrons"],140)

if __name__=="__main__":
    unittest.main()
