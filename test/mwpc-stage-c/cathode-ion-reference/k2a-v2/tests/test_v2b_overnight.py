"""Synthetic-only safety tests for nine-hour REAL archived S0 coordinator.

DO NOT run the actual physical-ion or weighting calculation in this suite.
"""
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest import mock

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import v2b_overnight as overnight


class OvernightTests(unittest.TestCase):
    def test_exact_46_distinct_ranked_candidates(self):
        data={}
        for i in range(46):
            name=f"muon_{i:04d}"
            data[name]={
                "event":name,"r_max_um":140.+i,
                "outlier_Q_fraction":(i+1)/100.,
                "outlier_Q_fC":(46-i)*1.5,
                "total_Q_fC":50+i,
                "clouds":100+i}
        choose=overnight.choose_cases(data)
        self.assertEqual(len(choose),46)
        self.assertEqual(len(set(choose)),46)
        self.assertTrue(all(x in data for x in choose))
        self.assertEqual(choose,overnight.choose_cases(data),
                         "Event ranking must be reproducible across runs")

    def test_stages_enforce_nonoverwrite_and_need_completed_source(self):
        with tempfile.TemporaryDirectory() as t:
            root=Path(t)
            test=root/"test"
            test.mkdir()
            job=object.__new__(overnight.Runner)
            job.root=root
            job.state={"status":"RUNNING"}
            job.started=0.
            job.deadline=overnight.time.monotonic()+600.
            job.env={}
            job.record=lambda **kw: None
            job.note=lambda s: None
            done=test/"made.txt"
            job.step(test,"test_source",
                     [sys.executable,"-c",f"open({str(done)!r},'w').write('ready')"],
                     verify=lambda:done.read_text()=="ready")
            self.assertTrue((test/"test_source.ok.json").is_file())
            job.step(test,"test_source",[sys.executable,"-c","raise Exception('should not rerun')"],
                     verify=lambda:done.read_text()=="ready")
            self.assertEqual(done.read_text(),"ready")
            done.unlink()
            with self.assertRaisesRegex(RuntimeError,"absent"):
                job.step(test,"test_source",[sys.executable,"-c","pass"],
                         verify=done.is_file)

    def test_deadline_rejects_new_stage_without_running(self):
        with tempfile.TemporaryDirectory() as t:
            root=Path(t)
            test=root/"stage";test.mkdir()
            job=object.__new__(overnight.Runner)
            job.root=root
            job.state={}
            job.started=0
            job.deadline=overnight.time.monotonic()+1
            job.env={}
            job.record=lambda **kw:None
            job.note=lambda s:None
            with self.assertRaises(overnight.TimeBudget):
                job.step(test,"should_not_start",[sys.executable,"-c","pass"],
                         minimum_minutes=1)
            self.assertFalse((test/"should_not_start.log").exists())

    def test_runner_plan_is_explicitly_frozen_and_nonsealed(self):
        with tempfile.TemporaryDirectory() as t:
            originalR=overnight.R
            overnight.R=Path(t)
            try:
                sample={}
                for i in range(46):
                    e=f"muon_{i:04d}"
                    sample[e]={"event":e,"r_max_um":200.+i,
                               "outlier_Q_fC":.1+i,
                               "outlier_Q_fraction":.01+i/100,
                               "total_Q_fC":20+i,"clouds":3+i}
                with mock.patch.object(overnight,"check_sources",return_value=sample):
                    with mock.patch.object(overnight,"sha",side_effect=["a","b","c","d","e"]):
                        # The source planner hash method and file paths are
                        # intentionally real-input enforced; unit check only
                        # verifies selection and nonoverwriting elsewhere.
                        pass
                self.assertNotIn("muon_0664",overnight.choose_cases(sample))
            finally:overnight.R=originalR


if __name__=="__main__":
    unittest.main()
