#!/usr/bin/env python3
"""Mandatory geometry/frame parity test of fast10k preparation against stored 2100V Garfield metadata.

Only nonsealed IDs listed in the existing MIP-chain CSV are inspected.
Uses *actual* fast10k_prepare.geometry and compares station anode shift,
U/V absolute strip bases and complete patch-frame entry/exit coordinates
against the frozen microscopic 2100V extraction. No physics runs.
"""
from __future__ import annotations
import argparse
import csv
import json
from pathlib import Path
import sys
import numpy as np

from fast10k_prepare import geometry
from primary_lut import segment

def ensure(x,msg):
    if not x:raise RuntimeError(msg)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mip-events",type=Path,required=True)
    ap.add_argument("--extract",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    ap.add_argument("--tol-mm",type=float,default=1e-8)
    a=ap.parse_args()
    ensure(not a.out.exists(),"Output exists; refusing overwrite")
    ensure(0<a.tol_mm<=1e-4,"Invalid or excessively loose tolerance")
    with a.mip_events.open(newline="") as f:
        ids=[r["event"] for r in csv.DictReader(f)]
    ensure(len(ids)>=100 and len(ids)==len(set(ids)),"MIP source census invalid")
    errors=[];checked=0;by_station={}
    for eid in ids:
        ensure(eid.startswith("muon_") and eid[5:].isdigit(),
               "Refusing unrecognized archive slot ID: "+eid)
        mp=a.extract/(eid+".event.json")
        fp=a.extract/(eid+".frame.json")
        ensure(mp.is_file() and fp.is_file(),"Missing nonsealed event/frame metadata: "+eid)
        ev=json.loads(mp.read_text()); frame=json.loads(fp.read_text())
        row={k:ev[k] for k in (
            "station","pdg","u_in_mm","v_in_mm","w_in_mm",
            "u_out_mm","v_out_mm","w_out_mm","momentum_GeV","path_length_mm")}
        row["edep_eV"]=0.
        try:
            p0,p1,f,_=geometry(row)
            truth0,truth1=segment(ev)
            for k in ("patch_shift_cm","w_in_mm","u_in_mm","stereo_tan","strip_pitch_mm"):
                ensure(abs(float(f[k])-float(frame[k]))*(
                    10. if k=="patch_shift_cm" else 1.) <=a.tol_mm,
                       eid+": frame field "+k+" mismatch")
            for k in ("base_U","base_V"):
                ensure(int(f[k])==int(frame[k]),eid+": strip base "+k+" mismatch")
            ensure(np.max(np.abs(p0-truth0))<=a.tol_mm,eid+": entry patch position mismatch")
            ensure(np.max(np.abs(p1-truth1))<=a.tol_mm,eid+": exit patch position mismatch")
            by_station[str(int(ev["station"]))]=by_station.get(str(int(ev["station"])),0)+1
        except Exception as exc:
            errors.append({"event":eid,"error":str(exc)})
        checked+=1
    a.out.mkdir(parents=True)
    report={"pass":not errors,"events_checked":checked,"by_station":by_station,
            "max_tolerance_mm":a.tol_mm,"failure_count":len(errors),
            "errors":errors[:100],
            "scope":"nonsealed 2100V frozen microscopic event/frame metadata only; no Geant4 Garfield or K2A execution"}
    (a.out/"frame_gate.json").write_text(json.dumps(report,indent=2)+"\n")
    ensure(not errors,f"Fast 10k frame FAILED for {len(errors)} archived muons; see "+str(a.out/"frame_gate.json"))
    print("PASS fast10k geometry vs frozen 2100V extracted frames:",checked,"muons; station counts:",by_station)
    print("REPORT:",a.out/"frame_gate.json")

if __name__=="__main__":
    try:main()
    except Exception as e:
        print("FAST10K FRAME GATE ERROR:",e,file=sys.stderr)
        sys.exit(2)
