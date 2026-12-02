"""Synthetic reference-frame safety: original ion data are never modified."""
import csv
import json
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from v2b_s0_recenter import make_plan,reframe,sha


class Args: pass


def fixture(tmp):
    root=Path(tmp)
    export=root/"frozen_export";export.mkdir()
    original=np.array([
        [5.,6.03,.02,0.,0.],
        [17.,6.03,3.00,0.,0.],
        [10.,6.03,-.02,0.,0.],
        [20.,6.03,-3.00,0.,0.]
    ],dtype="<f8")
    original.tofile(export/"vertices.f64")
    head=["row","primary","weight","birth_ns","end_ns",
          "first_vertex","vertices","upper_index","lower_index"]
    with (export/"ions.csv").open("w",newline="") as f:
        w=csv.writer(f);w.writerow(head)
        w.writerows([[0,0,1,5,17,0,2,8,9],[1,0,1,10,20,2,2,8,9]])
    (export/"complete.txt").write_text("rows=2\nexact_ions=2\nvertices=4\n")
    mom=root/"moments.csv"
    with mom.open("w",newline="") as f:
        w=csv.writer(f)
        w.writerow(["primary","wire","D_U_mm","D_V_mm","base_U","base_V"])
        w.writerow([0,2,0.,0.,8,9])
    phase=root/"phase.json"
    phase.write_text(json.dumps({
        "physical_ion_rows":2,"phase_limit_mm":12.,
        "original_base_strips":{"U":8,"V":9},
        "safe_11_strip_candidates":[
            {"half_strips":5,"shift_U":-2,"shift_V":0,
             "max_phase_U":11.5,"max_phase_V":10.8}]}))
    kernel=root/"kernel";kernel.mkdir()
    (kernel/"kernel.json").write_text(json.dumps({"green_axes":{
        "D_mm":(np.arange(-60,61)*.17).round(10).tolist(),
        "dD_mm":.17,"d_sub":10}}))
    a=Args();a.phase=phase;a.moments=mom;a.kernel=kernel
    a.export=export;a.shift_u=-2;a.shift_v=0;a.out=root/"plan"
    return a,original


class FrameTests(unittest.TestCase):
    def test_exact_reframing_preserves_every_true_ion_space_time_and_charge(self):
        with tempfile.TemporaryDirectory() as t:
            a,original=fixture(t)
            old_hash=sha(a.export/"vertices.f64")
            make_plan(a)
            data=json.loads((a.out/"plan.json").read_text())
            self.assertEqual(data["shared_roi_counts"],{"U":9,"V":9})
            self.assertEqual(data["K2A_evaluated_roi_labels"],
                             data["shared_roi_labels"])
            self.assertEqual(len(data["original_readout_intersection_labels"]["V"]),11)
            self.assertEqual(data["noncommon_physical_channels"]["U"]
                             ["S0_not_in_comparison_physical_strips"],[1,2])
            self.assertEqual(data["noncommon_physical_channels"]["U"]
                             ["K2A_not_evaluated_physical_strips"],[12,13])
            b=Args();b.plan=a.out/"plan.json";b.export=None
            b.out=Path(t)/"physical_reframed_S0"
            reframe(b)
            self.assertEqual(sha(a.export/"vertices.f64"),old_hash)
            fresh=np.fromfile(b.out/"vertices.f64",dtype="<f8").reshape(-1,5)
            np.testing.assert_array_equal(fresh[:,:3],original[:,:3])
            np.testing.assert_array_equal(fresh[:,4],original[:,4])
            np.testing.assert_allclose(fresh[:,3],original[:,3]+3.4,rtol=0,atol=1e-14)
            with (b.out/"ions.csv").open() as f:
                rows=list(csv.DictReader(f))
            self.assertEqual([int(x["upper_index"]) for x in rows],[6,6])
            self.assertEqual([int(x["lower_index"]) for x in rows],[9,9])
            self.assertEqual([float(x["weight"]) for x in rows],[1.,1.])
            with self.assertRaisesRegex(RuntimeError,"exists"):
                reframe(b)

    def test_unaudited_strip_shift_refused(self):
        with tempfile.TemporaryDirectory() as t:
            a,_=fixture(t)
            a.shift_u=-1
            with self.assertRaisesRegex(RuntimeError,"did NOT pass"):
                make_plan(a)
            self.assertFalse(a.out.exists())

    def test_model_d_grid_must_cover_physical_intersection(self):
        with tempfile.TemporaryDirectory() as t:
            a,_=fixture(t)
            (a.kernel/"kernel.json").write_text(json.dumps({"green_axes":{
                "D_mm":(np.arange(-20,21)*.17).round(10).tolist(),
                "dD_mm":.17,"d_sub":10}}))
            with self.assertRaisesRegex(RuntimeError,"no common contiguous"):
                make_plan(a)
            self.assertFalse(a.out.exists())

    def test_frozen_121_node_D_axis_excludes_one_V_edge_but_supports_9_each(self):
        # Real failure: original V +5 physical strip exceeds frozen D table
        # by one or more grid corners for some original source clouds.
        with tempfile.TemporaryDirectory() as t:
            a,_=fixture(t)
            with a.moments.open("w",newline="") as f:
                w=csv.writer(f)
                w.writerow(["primary","wire","D_U_mm","D_V_mm","base_U","base_V"])
                w.writerow([0,2,0.,-1.9,8,9])
            make_plan(a)
            data=json.loads((a.out/"plan.json").read_text())
            self.assertEqual(data["shared_roi_counts"],{"U":9,"V":9})
            self.assertNotIn("V_14",data["shared_roi_labels"]["V"])
            self.assertIn("V_14",
                [f"V_{x}" for x in data["noncommon_physical_channels"]["V"]
                 ["K2A_D_unsupported_physical_strips"]])
            self.assertEqual(len(data["K2A_evaluated_roi_labels"]["U"]),9)
            self.assertEqual(len(data["K2A_evaluated_roi_labels"]["V"]),9)
            self.assertEqual(data["K2A_roi_equal_plane_width"],9)
            self.assertTrue(data["K2A_excluded_interpolation_corner_failures"]["V"])

    def test_no_reframe_after_source_has_changed(self):
        with tempfile.TemporaryDirectory() as t:
            a,_=fixture(t)
            make_plan(a)
            with (a.export/"complete.txt").open("a") as f:
                f.write("altered=1\n")
            b=Args();b.plan=a.out/"plan.json";b.export=None
            b.out=Path(t)/"physical_reframed_S0"
            with self.assertRaisesRegex(RuntimeError,"changed"):
                reframe(b)
            self.assertFalse(b.out.exists())


if __name__=="__main__": unittest.main()
