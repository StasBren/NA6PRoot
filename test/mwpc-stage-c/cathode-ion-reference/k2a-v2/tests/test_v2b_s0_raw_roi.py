"""Synthetic standalone tests of 0664 real-timed S0 vs D-supported K2A ROI.

No independent physics run, no installed Garfield requirement.
"""
import json
from pathlib import Path
import sys
import tempfile
import unittest
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from v2b_s0_raw_roi_compare import make_comparison


def save(root,name,t,ch,signal):
    pp=root/name/"replay";pp.mkdir(parents=True)
    np.savetxt(pp/"waveforms.csv",np.column_stack([t,signal]),delimiter=",",
               header="time_center_ns,"+",".join(ch),comments="")


class RawS0ROI(unittest.TestCase):
    def test_existing_7us_K2A_equal_raw_S0_on_common_strips_despite_source_edges(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            u=[f"U_{k}" for k in range(190,201)]
            v=[f"V_{k}" for k in range(310,321)]
            uc=u[1:10];vc=v[1:10]
            plan={
                "status":"S0_REFERENCE_FRAME_SAFE; K2A_PHYSICAL_ROI_CHECKED; NO_NEW_PHYSICS_RUN",
                "shift":{"U":0,"V":0},
                "S0_physical_11_strip_labels":{"U":u,"V":v},
                "K2A_original_11_strip_labels":{"U":u,"V":v},
                "K2A_evaluated_roi_labels":{"U":uc,"V":vc},
                "shared_roi_labels":{"U":uc,"V":vc},
                "shared_roi_counts":{"U":9,"V":9}}
            (root/"plan.json").write_text(json.dumps(plan))
            ts=np.arange(10000)*10.+5.
            labels=u+v
            original=np.column_stack([
                np.ones(10000)*(.1 if k in (u[0],u[-1],v[0],v[-1]) else .02)
                for k in labels])
            actual=np.column_stack([np.full(700,.02) for k in uc+vc])
            save(root,"S0",ts,labels,original)
            save(root,"K2A",ts[:700],uc+vc,actual)
            res=make_comparison(root/"plan.json",root/"S0",root/"K2A",
                                root/"report")
            self.assertEqual(res["source_timing"],"ORIGINAL_MICROSCOPIC_ION_BIRTH_TIMES")
            self.assertFalse(res["temporal_collapse_contribution_separated"])
            self.assertFalse(res["full_11x2_readout_compared"])
            self.assertEqual(res["common_physical_ROI"]["U"],uc)
            for plane in ("U","V"):
                self.assertAlmostEqual(res["common_roi_comparison"]["planes"][plane]
                                       ["full_waveform_relative_L2"],0)
                ed=res["excluded_physical_edges"][plane]
                self.assertGreater(ed["100ns"]["S0_excluded_abs_strip_charge_fC"],0)
                self.assertIsNone(ed["100ns"]["K2A_unevaluated_abs_strip_charge_fC"])
                self.assertTrue(ed["K2A_excluded_edge_charge_unknown"])
            self.assertTrue((root/"report/comparison.md").exists())
            with self.assertRaisesRegex(RuntimeError,"overwrite"):
                make_comparison(root/"plan.json",root/"S0",root/"K2A",root/"report")

    def test_full_11_by_11_physical_readout_covers_all_channels_when_D_allows(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            u=[f"U_{k}" for k in range(11)]
            v=[f"V_{k}" for k in range(21,32)]
            plan={
                "status":"S0_REFERENCE_FRAME_SAFE; K2A_PHYSICAL_ROI_CHECKED",
                "shift":{"U":0,"V":0},
                "S0_physical_11_strip_labels":{"U":u,"V":v},
                "K2A_original_11_strip_labels":{"U":u,"V":v},
                "K2A_evaluated_roi_labels":{"U":u,"V":v},
                "shared_roi_labels":{"U":u,"V":v},
                "shared_roi_counts":{"U":11,"V":11}}
            (root/"plan.json").write_text(json.dumps(plan))
            t=np.arange(10000)*10.+5.
            val=np.column_stack([np.full(10000,.1) for _ in range(22)])
            save(root,"S0",t,u+v,val)
            save(root,"K2A",t[:700],u+v,val[:700])
            q=make_comparison(root/"plan.json",root/"S0",root/"K2A",
                              root/"report")
            self.assertTrue(q["full_11x2_readout_compared"])
            for plane in ("U","V"):
                self.assertFalse(q["excluded_physical_edges"][plane]
                                 ["K2A_excluded_edge_charge_unknown"])
                self.assertEqual(q["excluded_physical_edges"][plane]["100ns"]
                                 ["S0_excluded_abs_strip_charge_fC"],0.)

    def test_unsupported_physical_K2A_strip_rejected_before_output(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            u=[f"U_{k}" for k in range(11)]
            v=[f"V_{k}" for k in range(21,32)]
            uc=u[1:10];vc=v[1:10]
            plan={
                "status":"S0_REFERENCE_FRAME_SAFE; K2A_PHYSICAL_ROI_CHECKED",
                "shift":{"U":0,"V":0},
                "S0_physical_11_strip_labels":{"U":u,"V":v},
                "K2A_original_11_strip_labels":{"U":u,"V":v},
                "K2A_evaluated_roi_labels":{"U":uc,"V":vc},
                "shared_roi_labels":{"U":uc,"V":vc},
                "shared_roi_counts":{"U":9,"V":9}}
            (root/"plan.json").write_text(json.dumps(plan))
            t=np.arange(10000)*10.+5.
            save(root,"S0",t,u+v,np.zeros((10000,22)))
            mismatched=uc.copy()
            mismatched[-1]="U_999"
            save(root,"K2A",t[:700],mismatched+vc,np.zeros((700,18)))
            with self.assertRaisesRegex(RuntimeError,"D-supported planned physical channels"):
                make_comparison(root/"plan.json",root/"S0",root/"K2A",
                                root/"report")
            self.assertFalse((root/"report").exists())

if __name__=="__main__":
    unittest.main()
