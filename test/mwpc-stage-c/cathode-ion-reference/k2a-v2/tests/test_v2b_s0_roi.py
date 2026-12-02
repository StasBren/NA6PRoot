"""Synthetic-only S0 frame comparison: exact channel ROI and explicit edge loss."""
import json
from pathlib import Path
import sys
import tempfile
import unittest
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from v2b_s0_roi_compare import main
from unittest.mock import patch


def wave(root,label,time,channels,current):
    dest=root/label/"replay";dest.mkdir(parents=True)
    np.savetxt(dest/"waveforms.csv",np.column_stack((time,current)),
               delimiter=",",header="time_center_ns,"+",".join(channels),
               comments="")


class ROITests(unittest.TestCase):
    def test_exact_shared_strip_L2_zero_despite_large_unshared_edges(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            su=[f"U_{x}" for x in range(1,12)]
            mu=[f"U_{x}" for x in range(3,14)]
            v=[f"V_{x}" for x in range(4,15)]
            sharedU=[f"U_{x}" for x in range(3,12)]
            sharedV=v[1:-1]
            plan={"status":"S0_REFERENCE_FRAME_SAFE; K2A_PHYSICAL_ROI_CHECKED",
                  "S0_physical_11_strip_labels":{"U":su,"V":v},
                  "K2A_original_11_strip_labels":{"U":mu,"V":v},
                  "K2A_evaluated_roi_labels":{"U":sharedU,"V":sharedV},
                  "shared_roi_labels":{"U":sharedU,"V":sharedV},
                  "shared_roi_counts":{"U":9,"V":9}}
            (root/"plan.json").write_text(json.dumps(plan))
            ts=np.arange(10000)*10.+5.
            sk=su+v;mk=mu+v
            fullC=np.column_stack([np.full(len(ts),.2 if name in ("U_1","U_2")
                                          else .01) for name in sk])
            fullR=fullC.copy()
            modelnames=sharedU+sharedV
            fullK=np.column_stack([np.full(700,.01) for name in modelnames])
            wave(root,"raw",ts,sk,fullR)
            wave(root,"cloud",ts,sk,fullC)
            wave(root,"K2A",ts[:700],modelnames,fullK)
            argv=["prog","--plan",str(root/"plan.json"),
                  "--s0-raw",str(root/"raw"),
                  "--s0-cloud",str(root/"cloud"),
                  "--k2a",str(root/"K2A"),
                  "--out",str(root/"report")]
            with patch.object(sys,"argv",argv):main()
            out=json.loads((root/"report/comparison.json").read_text())
            self.assertAlmostEqual(
                out["common_roi_comparison"]["planes"]["U"]
                ["full_waveform_relative_L2"],0.)
            self.assertAlmostEqual(
                out["common_roi_comparison"]["planes"]["V"]
                ["full_waveform_relative_L2"],0.)
            self.assertGreater(out["excluded_edge_charge"]["U"]["100ns"]
                               ["S0_excluded_edge_abs_charge_fC"],0.)
            self.assertIsNone(out["excluded_edge_charge"]["U"]["100ns"]
                              ["K2A_excluded_edge_abs_charge_fC"])
            self.assertTrue(out["excluded_edge_charge"]["U"]
                            ["K2A_unevaluated_edge_charge_is_unknown"])
            self.assertEqual(out["common_physical_ROI"]["U"],sharedU)
            self.assertTrue(out["ROI_scope_not_full_readout"])
            self.assertEqual(out["common_physical_ROI"]["V"],sharedV)

    def test_mismatched_absolute_strip_labels_are_not_renamed(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            su=[f"U_{x}" for x in range(1,12)]
            mu=[f"U_{x}" for x in range(3,14)]
            v=[f"V_{x}" for x in range(4,15)]
            sharedU=[f"U_{x}" for x in range(3,12)]
            sharedV=v[1:-1]
            plan={"status":"S0_REFERENCE_FRAME_SAFE;",
                  "S0_physical_11_strip_labels":{"U":su,"V":v},
                  "K2A_original_11_strip_labels":{"U":mu,"V":v},
                  "K2A_evaluated_roi_labels":{"U":sharedU,"V":sharedV},
                  "shared_roi_labels":{"U":sharedU,"V":sharedV},
                  "shared_roi_counts":{"U":9,"V":9}}
            (root/"plan.json").write_text(json.dumps(plan))
            t=np.arange(10000)*10.+5.
            wave(root,"raw",t,su+v,np.zeros((10000,22)))
            wave(root,"cloud",t,su+v,np.zeros((10000,22)))
            # One physically wrong U channel: NO positional column mapping.
            bad=sharedU.copy()
            bad[-1]="U_99"
            wave(root,"K2A",t[:700],bad+sharedV,np.zeros((700,18)))
            argv=["prog","--plan",str(root/"plan.json"),
                  "--s0-raw",str(root/"raw"),
                  "--s0-cloud",str(root/"cloud"),
                  "--k2a",str(root/"K2A"),
                  "--out",str(root/"report")]
            with patch.object(sys,"argv",argv):
                with self.assertRaisesRegex(RuntimeError,"physical channel identity"):
                    main()
            self.assertFalse((root/"report").exists())


if __name__=="__main__": unittest.main()
