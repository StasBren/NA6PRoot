#!/usr/bin/env python3
"""Compare independent S0 cloud-aligned export moments with untouched archive BirthMoments.

Unlike s_compare_moments.py's two *collapsed* input comparison, the
original raw-archive t_rms_ns contains REAL intra-cloud timing spread.
We intentionally collapse that in the new S0_cloud branch, so compare
only K2A's input moments (t_ns, Q, radius, Fourier, D, frame) and
record but do not require equality of t_rms_ns.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import sys

FIELDS=("t_ns","N_fC","r_eff_um","D_U_mm","D_V_mm",
        "C1","S1","C2","S2","A","min_clearance_um")
INTEGER=("base_U","base_V")

def load(p):
    with p.open(newline="") as f: x=list(csv.DictReader(f))
    d={(int(v["primary"]),int(v["wire"])):v for v in x}
    if not x or len(x)!=len(d):raise RuntimeError("Empty/duplicate cloud moments "+str(p))
    return d

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--original",type=Path,required=True)
    p.add_argument("--independent-s0",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--rtol",type=float,default=1e-6)
    p.add_argument("--shift-u",type=int,default=0,
                   help="expected exact physical strip frame shift in U")
    p.add_argument("--shift-v",type=int,default=0,
                   help="expected exact physical strip frame shift in V")
    a=p.parse_args()
    if abs(a.shift_u)>10 or abs(a.shift_v)>10:
        raise RuntimeError("Unexpected large physical strip frame translation")
    shift={"U":a.shift_u,"V":a.shift_v}
    pitch=1.7
    if a.out.exists():raise RuntimeError("Refusing to overwrite "+str(a.out))
    x,y=load(a.original),load(a.independent_s0)
    if set(x)!=set(y):
        raise RuntimeError("Original/S0 cloud (primary, wire) keys differ, no valid S0 comparison")
    rows=[];ok=True
    for k in sorted(x):
        for j in INTEGER:
            side=j[-1]
            if int(x[k][j])+shift[side]!=int(y[k][j]):
                raise RuntimeError("Original/S0 physical strip frame not exactly rebased "+repr((k,j)))
    for key in FIELDS:
        maxabs=0.;maxnorm=0.;worst=None
        for k in sorted(x):
            old=float(x[k][key]);new=float(y[k][key])
            if key in ("D_U_mm","D_V_mm"):
                old-=pitch*shift[key[2]]
            if not (math.isfinite(old) and math.isfinite(new)):
                raise RuntimeError("Nonfinite field "+key+" cloud "+str(k))
            diff=abs(old-new)
            norm=diff/max(1.,abs(old))
            if norm>maxnorm:maxnorm=norm;worst=k;maxabs=diff
        rows.append({"quantity":key,"max_abs":maxabs,"max_scaled_diff":maxnorm,
                     "worst_cloud":worst,"pass":maxnorm<=a.rtol})
        ok &= maxnorm<=a.rtol
    report={"status":"PASS" if ok else "FAIL",
            "original_file":str(a.original.resolve()),
            "independent_S0_cloud_time_file":str(a.independent_s0.resolve()),
            "cloud_count":len(x),"tolerance_relative_to_max1":a.rtol,
            "physical_strip_base_shift":shift,
            "D_frame_rule":"new D_side = old D_side - 1.7mm * shift_side",
            "t_rms_ns":"not compared: raw microscopic spread intentionally time-collapsed",
            "fields":rows}
    a.out.write_text(json.dumps(report,indent=2)+"\n")
    print(report["status"],"independent archived-birth cloud-moment identity for",
          len(x),"clouds")
    if not ok:
        print([(r["quantity"],r["max_scaled_diff"],r["worst_cloud"])
               for r in rows if not r["pass"]])
        raise RuntimeError("S0 original-cloud physical moment parity FAILED")

if __name__=="__main__":
    try:main()
    except Exception as e:
        print("K2A-v2b REAL-CLOUD MOMENT GATE ERROR:",e,file=sys.stderr)
        sys.exit(2)
