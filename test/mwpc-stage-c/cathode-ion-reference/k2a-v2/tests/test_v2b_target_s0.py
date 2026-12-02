#!/usr/bin/env python3
"""Synthetic-only real-archive S0 source/time-domain safety regression.

Does NOT provide a physical S0 waveform validation or imply Garfield runs.
"""
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from v2b_target_s0 import audit, plan


class Obj:
    pass


def csvwrite(path,head,rows):
    with path.open("w",newline="") as f:
        w=csv.writer(f);w.writerow(head);w.writerows(rows)

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


class SourceTests(unittest.TestCase):

    def test_preserves_true_paths_and_collapses_only_per_cloud_timing(self):
        with tempfile.TemporaryDirectory() as t:
            root=Path(t)
            raw=root/"export";raw.mkdir()
            full=[
                [2.,6.03,.02,.0,.0],
                [14.,6.03,.3,.0,.0],
                [8.,6.03,-.02,.0,.0],
                [20.,6.03,-.3,.0,.0]]
            np.array(full,dtype="<f8").tofile(raw/"vertices.f64")
            csvwrite(raw/"ions.csv",
                     ["row","primary","weight","birth_ns","end_ns",
                      "first_vertex","vertices","upper_index","lower_index"],
                     [[0,0,1,2,14,0,2,8,9],
                      [1,0,1,8,20,2,2,8,9]])
            (raw/"complete.txt").write_text(
                "rows=2\nexact_ions=2\nweight_sum=2\nvertices=4\nstep_mm=0.005\n")
            mm=root/"original_moments.csv"
            csvwrite(mm,["primary","wire","t_ns","N_fC"],
                     [[0,2,5,2*1.602176634e-4]])
            before=sha(raw/"vertices.f64")
            new=root/"cloud"
            p=subprocess.run([sys.executable,str(ROOT/"v2b_cloud_time_reference.py"),
                              "--frozen-export",str(raw),"--moments",str(mm),
                              "--out",str(new)],capture_output=True,text=True)
            self.assertEqual(p.returncode,0,p.stdout+"\n"+p.stderr)
            self.assertEqual(sha(raw/"vertices.f64"),before,
                             "Original frozen S0 path modified!")
            beforeArr=np.fromfile(raw/"vertices.f64",dtype="<f8").reshape(-1,5)
            afterArr=np.fromfile(new/"vertices.f64",dtype="<f8").reshape(-1,5)
            np.testing.assert_array_equal(beforeArr[:,1:],afterArr[:,1:])
            self.assertEqual(afterArr[:,0].tolist(),[5.,17.,5.,17.])
            with (new/"ions.csv").open(newline="") as f:
                rows=list(csv.DictReader(f))
            self.assertEqual([float(x["birth_ns"]) for x in rows],[5.,5.])
            self.assertEqual([float(x["end_ns"]) for x in rows],[17.,17.])

    def test_original_charge_cannot_be_falsified_by_collapsing(self):
        with tempfile.TemporaryDirectory() as t:
            root=Path(t);raw=root/"export";raw.mkdir()
            np.array([[2.,6.03,.02,0,0],[14.,6.03,.3,0,0]],dtype="<f8").tofile(raw/"vertices.f64")
            csvwrite(raw/"ions.csv",
                     ["row","primary","weight","birth_ns","end_ns",
                      "first_vertex","vertices","upper_index","lower_index"],
                     [[0,0,1,2,14,0,2,8,9]])
            (raw/"complete.txt").write_text("rows=1\nexact_ions=1\nvertices=2\n")
            mm=root/"bad.csv"
            csvwrite(mm,["primary","wire","t_ns","N_fC"],[[0,2,2,999.]])
            out=root/"new"
            p=subprocess.run([sys.executable,str(ROOT/"v2b_cloud_time_reference.py"),
                              "--frozen-export",str(raw),"--moments",str(mm),
                              "--out",str(out)],capture_output=True,text=True)
            self.assertNotEqual(p.returncode,0)
            self.assertIn("charge inconsistent",p.stderr)
            self.assertFalse(out.exists())

    def test_domain_audit_distinguishes_wide_wires_from_new_radial_grid(self):
        with tempfile.TemporaryDirectory() as t:
            root=Path(t);export=root/"export";export.mkdir()
            # Birth on collecting wire +2 at r=200um, and old grid <135um.
            np.array([[5.,6.2,0,0,0],[10.,6.2,.05,0,0]],
                     dtype="<f8").tofile(export/"vertices.f64")
            csvwrite(export/"ions.csv",
                     ["row","primary","weight","birth_ns","end_ns",
                      "first_vertex","vertices","upper_index","lower_index"],
                     [[0,0,1,5,10,0,2,0,0]])
            (export/"complete.txt").write_text("rows=1\nvertices=2\n")
            old=root/"old";old.mkdir()
            new=root/"new";new.mkdir()
            (old/"kernel.json").write_text(json.dumps({"green_axes":{
                "wires":[-1,0,1],"r_um":[15.001,135.]}}))
            (new/"kernel.json").write_text(json.dumps({"green_axes":{
                "wires":list(range(-3,4)),"r_um":[15.001,600.]}}))
            arg=Obj();arg.export=export;arg.old=old;arg.new=new;arg.out=root/"domain.json"
            res=audit(arg)
            self.assertEqual(res["original_wire_outlier_ions"],1)
            self.assertEqual(res["original_radial_outlier_ions"],1)
            self.assertTrue(res["new_kernel_G_full_ion_domain_covered"])
            self.assertEqual(res["observed_ion_birth_wires"],[2])
            arg.out=root/"domain2.json"
            (new/"kernel.json").write_text(json.dumps({"green_axes":{
                "wires":list(range(-3,4)),"r_um":[15.001,180.]}}))
            self.assertFalse(audit(arg)["new_kernel_G_full_ion_domain_covered"])

    def test_sealed_heldout_slot_fails_plan_before_touching_root(self):
        with tempfile.TemporaryDirectory() as t:
            root=Path(t)
            d=root/"extract";d.mkdir()
            archives=[]
            for k in ("muon_0599","muon_0664"):
                a=root/k;a.mkdir();(a/"ion_births.root").write_bytes(b"dummy")
                (a/"SHA256SUMS").write_text("fake provenance\n")
                csvwrite(d/(k+".moments.csv"),["primary","wire","N_fC","r_eff_um"],
                         [[0,2,.1,100.]])
                archives.append((k,a/"ion_births.root"))
            midx=[f"muon_{i:04d}" for i in range(1000) if i not in [23,24,25]][:977]
            self.assertEqual(len(midx),977)
            self.assertIn("muon_0599",midx)
            self.assertIn("muon_0664",midx)
            csvwrite(root/"mip.csv",["event","k2a_usable","k2a_status"],
                     [(k,"False","WIRE_NOT_IN_KERNEL") if k in ("muon_0599","muon_0664")
                       else (k,"True","OK") for k in midx])
            sel=root/"sealed.csv"
            csvwrite(sel,["index"],[[599]])
            items=[{"id":k,"status":"OK","archive":str(dict(archives).get(k,root/k/"ion_births.root"))}
                   for k in midx]
            (d/"batch.json").write_text(json.dumps({
                "n_events":977,"n_failed":0,"sealed_list":str(sel),"events":items}))
            arg=Obj();arg.mip=root/"mip.csv";arg.extract=d
            arg.ids="muon_0599,muon_0664";arg.out=root/"planned"
            with self.assertRaisesRegex(RuntimeError,"sealed"):
                plan(arg)
            self.assertFalse(arg.out.exists())


if __name__=="__main__":
    unittest.main()
