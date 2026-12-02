"""Synthetic-only regression for read-only S0 weighting phase-domain audit."""
import csv
import json
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from v2b_s0_phase_audit import audit


def fixture(root,du=3.2,dv=3.2):
    inp=root/"frozen";inp.mkdir()
    p=np.array([[0.,9.03,.1,du,dv],[10.,9.03,3.,du,dv]],dtype="<f8")
    p.tofile(inp/"vertices.f64")
    with (inp/"ions.csv").open("w",newline="") as f:
        w=csv.writer(f)
        w.writerow(["row","primary","weight","birth_ns","end_ns",
                    "first_vertex","vertices","upper_index","lower_index"])
        w.writerow([0,0,1,0,10,0,2,0,0])
    (inp/"complete.txt").write_text(
        "rows=1\nvertices=2\nexact_ions=1\nstep_mm=0.005\n")
    spec=root/"frozen_lut.npz"
    meta={"model":"P3_9wire_infinite_plates_ideal_contiguous_strips",
          "strip_mm":1.7,"stereo_tan":0.1,"phase_max_mm":12.0}
    with spec.open("wb") as f:
        np.savez(f,meta=json.dumps(meta))
    return inp,spec


class PhaseAuditTests(unittest.TestCase):
    def test_outer_wire_V_window_fails_and_relabelled_frame_is_safe(self):
        with tempfile.TemporaryDirectory() as t:
            root=Path(t);inp,lut=fixture(root)
            out=root/"phase.json"
            orig=(inp/"vertices.f64").read_bytes()
            audit(inp,lut,out,4)
            self.assertEqual((inp/"vertices.f64").read_bytes(),orig)
            data=json.loads(out.read_text())
            old=data["original_fixed_11_strip_window"]
            self.assertTrue(old["U"]["phase_pass"])
            self.assertFalse(old["V"]["phase_pass"])
            self.assertAlmostEqual(old["V"]["max_required_abs_phase_mm"],12.603)
            pairs={(q["shift_U"],q["shift_V"]) for q in data["safe_11_strip_candidates"]}
            self.assertIn((0,1),pairs)
            self.assertEqual(data["collecting_wire_birth_indices"],[3])
            self.assertTrue(out.with_suffix(".md").is_file())
            with self.assertRaisesRegex(RuntimeError,"exists"):
                audit(inp,lut,out,4)

    def test_no_clamping_or_fake_safe_shift_for_unreachable_phase(self):
        with tempfile.TemporaryDirectory() as t:
            root=Path(t);inp,lut=fixture(root,du=50.,dv=50.)
            out=root/"no_safe.json"
            audit(inp,lut,out,4)
            data=json.loads(out.read_text())
            self.assertEqual(data["safe_candidates"],[])
            self.assertGreater(
                data["original_fixed_11_strip_window"]["U"]["max_required_abs_phase_mm"],12.)

    def test_real_landing_strip_does_not_get_silently_dropped(self):
        with tempfile.TemporaryDirectory() as t:
            root=Path(t);inp,lut=fixture(root,du=7.1,dv=7.1)
            out=root/"landing.json"
            audit(inp,lut,out,4)
            data=json.loads(out.read_text())
            # Original upper cathode landing is strip floor((7.1-0.903)/1.7+.5)=4.
            self.assertEqual(data["original_fixed_11_strip_window"]["missing_landing_ion_rows"],0)
            narrow=[c for c in data["all_window_candidates"]
                    if c["half_strips"]==2 and c["shift_U"]==0 and c["shift_V"]==0][0]
            self.assertEqual(narrow["missing_landing_ion_rows"],1)
            self.assertFalse(narrow["safe_candidate"])


if __name__=="__main__":
    unittest.main()
