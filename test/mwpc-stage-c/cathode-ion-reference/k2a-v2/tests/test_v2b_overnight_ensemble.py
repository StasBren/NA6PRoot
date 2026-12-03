"""Synthetic-only checks of the read-only 44-event S0 ensemble postmortem.

No ROOT, Garfield, archived ion files or true weighting-waveform computation.
"""
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from v2b_overnight_ensemble import run

def write(p,obj):
    p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(json.dumps(obj)+"\n")

class ReadOnlyEnsembleTests(unittest.TestCase):
    def test_completed_real_report_schema_and_legacy_0664_status(self):
        with tempfile.TemporaryDirectory() as t:
            root=Path(t)
            events=[f"muon_{k:04d}" for k in range(46)]
            sources={e:{"r_max_um":160.+i,
                        "outlier_Q_fraction":0.01,
                        "outlier_Q_fC":0.05} for i,e in enumerate(events)}
            write(root/"plan.json",{"candidate_order":events,"candidates":sources})
            complete=[]
            for i,e in enumerate(events[:2]):
                n=11 if i==0 else 9
                u=[f"U_{k}" for k in range(n)]
                v=[f"V_{k}" for k in range(n)]
                labels={"U":u,"V":v}
                home=root/"radius"/e
                write(home/"ROI_plan/plan.json",{"shared_roi_labels":labels})
                write(home/"domain.json",{
                    "new_kernel_unsupported_wire_ions":0,
                    "new_kernel_G_full_ion_domain_covered":True,
                    "new_kernel_outside_r_ions":0})
                def q():
                    return {"difference_sum_fC":-0.1,
                            "relative_difference_sum":-0.001,
                            "max_per_strip_difference_fC":0.01,
                            "max_per_strip_difference_over_S0_largest_strip":0.001,
                            "centroid_difference_strips":1e-5,
                            "leading_strip_abs_S0":"U_3",
                            "leading_strip_abs_candidate":"U_3"}
                cmp={"time_bins":700,"dt_ns":10.,"comparison_window_ns":[0.,7000.],
                     "planes":{p:{"full_waveform_relative_L2":0.004,
                                  "charge":{"100":q(),"500":q()}} for p in ("U","V")}}
                edge={p:{"S0_excluded_physical_channels":[] if n==11 else [p+"_10"],
                         "K2A_not_evaluated_physical_channels":[] if n==11 else [p+"_10"],
                         "100ns":{"K2A_unevaluated_abs_strip_charge_fC":None,
                                  "S0_excluded_fraction_of_total_abs_strip_charge":0 if n==11 else 0.01}}
                      for p in ("U","V")}
                write(home/"raw_ROI_comparison/comparison.json",{
                    "source_timing":"ORIGINAL_MICROSCOPIC_ION_BIRTH_TIMES",
                    "temporal_collapse_contribution_separated":False,
                    "common_physical_ROI":labels,
                    "full_11x2_readout_compared":n==11,
                    "common_roi_comparison":cmp,
                    "excluded_physical_edges":edge})
                complete.append({"id":e,"common_U_strips":n,"common_V_strips":n,
                                 "full_ion_new_green_domain":True,"actual_ion_starts":1000})
            skipped={e:"No phase-safe complete 11-strip physical readout window" for e in events[2:]}
            write(root/"status.json",{
                "status":"ALL_CANDIDATES_ATTEMPTED",
                "completed_radius_events":complete,
                "skipped_radius_events":skipped,
                "0664_cloud_control":"NOT_ATTEMPTED",
                "s0_0664_cloud_control":"PASS"})
            output=root/"aggregate_v1"
            run(root,output)
            data=json.loads((output/"summary.json").read_text())
            self.assertEqual(data["census"]["completed"],2)
            self.assertEqual(data["census"]["full_11x11"],1)
            self.assertEqual(data["census"]["ROI_limited"],1)
            self.assertEqual(data["census"]["leading_mismatch_100ns_plane_events"],0)
            self.assertEqual(data["0664_timing_control"]["actual_runner_key"],"PASS")
            self.assertEqual(data["statistics"]["U"]["waveform_L2_percent"]["max"],0.4)
            self.assertTrue((output/"plane_metrics.csv").is_file())
            with self.assertRaisesRegex(RuntimeError,"overwrite"):
                run(root,output)

if __name__=="__main__":
    unittest.main()
