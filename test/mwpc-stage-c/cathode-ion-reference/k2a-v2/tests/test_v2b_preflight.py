#!/usr/bin/env python3
"""Synthetic-only K2A-v2b geometry and unshaped response regression checks."""
import sys
import tempfile
from pathlib import Path
import unittest

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from v2b_grid_plan import extend_original_radius_nodes
from v2b_waveform_compare import analyze


class RadiusExtensionTests(unittest.TestCase):
    def setUp(self):
        self.old=[15.0001,16.,20.,30.,50.,80.,135.246]

    def test_no_unnecessary_new_nodes(self):
        full,below,above=extend_original_radius_nodes(self.old,15.0001,135.246)
        self.assertEqual(full,self.old)
        self.assertEqual(below,[])
        self.assertEqual(above,[])

    def test_old_nodes_never_modified(self):
        full,below,above=extend_original_radius_nodes(self.old,15.00008,220.)
        self.assertEqual(full[len(below):len(below)+len(self.old)],self.old)
        self.assertEqual(len(below),1)
        self.assertGreater(below[0],15.)
        self.assertLess(below[0],15.00008)
        self.assertGreaterEqual(full[-1],1.005*220.)
        self.assertEqual(full,sorted(full))

    def test_unsupported_ion_radius_blocks(self):
        with self.assertRaisesRegex(RuntimeError,"995"):
            extend_original_radius_nodes(self.old,15.0001,999.)


class WaveformTests(unittest.TestCase):
    def test_s0_and_equal_candidate_agree_by_plane(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            s0=root/"s0"/"replay"
            cand=root/"k2a"/"replay"
            s0.mkdir(parents=True);cand.mkdir(parents=True)
            time=np.arange(50)*10.+5.
            u=np.r_[np.ones(10)*.2,np.zeros(40)]
            v=np.r_[np.ones(10)*.1,np.zeros(40)]
            dat=np.column_stack([time,u,v])
            for p in (s0,cand):
                np.savetxt(p/"waveforms.csv",dat,delimiter=",",
                           header="time_center_ns,U_0,V_1",comments="")
            x=analyze(root/"s0",root/"k2a")
            self.assertAlmostEqual(x["planes"]["U"]["full_waveform_relative_L2"],0.)
            self.assertAlmostEqual(x["planes"]["V"]["full_waveform_relative_L2"],0.)
            self.assertAlmostEqual(x["planes"]["U"]["charge"]["100"]["S0_sum_fC"],20.)
            self.assertEqual(x["planes"]["U"]["charge"]["100"]["leading_strip_abs_S0"],"U_0")

    def test_different_time_header_and_reordered_strips_align(self):
        # S0 can use a different label for the *time* column; its strip
        # identities and numeric 10ns grid must still match the candidate.
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            s0=root/"s0"/"replay"
            cand=root/"model"/"replay"
            s0.mkdir(parents=True);cand.mkdir(parents=True)
            time=np.arange(50)*10.+5.
            u=np.r_[np.ones(10)*.2,np.zeros(40)]
            v=np.r_[np.ones(10)*.1,np.zeros(40)]
            np.savetxt(s0/"waveforms.csv",np.column_stack([time,u,v]),
                       delimiter=",",header="t_ns,U_2,V_-1",comments="")
            np.savetxt(cand/"waveforms.csv",np.column_stack([time,v,u]),
                       delimiter=",",header="time_center_ns,V_-1,U_2",comments="")
            x=analyze(root/"s0",root/"model")
            self.assertEqual(x["alignment"]["S0_time_column"],"t_ns")
            self.assertEqual(x["alignment"]["candidate_time_column"],"time_center_ns")
            self.assertTrue(x["alignment"]["candidate_columns_reordered"])
            self.assertAlmostEqual(x["planes"]["U"]["full_waveform_relative_L2"],0.)
            self.assertAlmostEqual(x["planes"]["V"]["full_waveform_relative_L2"],0.)

    def test_real_numeric_time_offset_is_rejected(self):
        # A 5ns offset is a PHYSICAL binning ambiguity, not just metadata.
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            s0=root/"s0"/"replay"
            cand=root/"model"/"replay"
            s0.mkdir(parents=True);cand.mkdir(parents=True)
            time=np.arange(50)*10.+5.
            sig=np.ones(50)*.1
            np.savetxt(s0/"waveforms.csv",np.column_stack([time,sig,sig]),
                       delimiter=",",header="t_ns,U_2,V_-1",comments="")
            np.savetxt(cand/"waveforms.csv",np.column_stack([time+5,sig,sig]),
                       delimiter=",",header="time_center_ns,U_2,V_-1",comments="")
            with self.assertRaisesRegex(RuntimeError,"NUMERIC TIME"):
                analyze(root/"s0",root/"model")

    def test_missing_strip_not_silently_accepted(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            s0=root/"s0"/"replay"
            cand=root/"model"/"replay"
            s0.mkdir(parents=True);cand.mkdir(parents=True)
            time=np.arange(50)*10.+5.
            sig=np.ones(50)*.1
            np.savetxt(s0/"waveforms.csv",np.column_stack([time,sig,sig]),
                       delimiter=",",header="t_ns,U_2,V_-1",comments="")
            np.savetxt(cand/"waveforms.csv",np.column_stack([time,sig,sig]),
                       delimiter=",",header="time_center_ns,U_3,V_-1",comments="")
            with self.assertRaisesRegex(RuntimeError,"CHANNEL"):
                analyze(root/"s0",root/"model")

    def test_signed_current_difference_is_visible(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            s0=root/"s0"/"replay"
            cand=root/"k2a"/"replay"
            s0.mkdir(parents=True);cand.mkdir(parents=True)
            time=np.arange(50)*10.+5.
            dat=np.column_stack([time,np.ones(50)*.1,np.ones(50)*.2])
            np.savetxt(s0/"waveforms.csv",dat,delimiter=",",
                       header="time_center_ns,U_-1,V_2",comments="")
            dat[:,1]*=1.1
            np.savetxt(cand/"waveforms.csv",dat,delimiter=",",
                       header="time_center_ns,U_-1,V_2",comments="")
            x=analyze(root/"s0",root/"k2a")
            self.assertAlmostEqual(
                x["planes"]["U"]["charge"]["100"]["relative_difference_sum"],.1)
            self.assertAlmostEqual(
                x["planes"]["V"]["charge"]["100"]["difference_sum_fC"],0.)

if __name__=="__main__":
    unittest.main()
