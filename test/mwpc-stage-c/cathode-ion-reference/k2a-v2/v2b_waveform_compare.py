#!/usr/bin/env python3
"""S0 versus new full 7-wire K2A-v2b: signed UN-SHAPED strip waveform study.

Compares pre-existing S0 nonsealed development replays with K2A-v2b
waveforms calculated from SAME true-microscopic T1 ion-cloud moments.
Reports charge sharing, U/V 100/500ns charge, signed waveform L2 and
absolute charge-centroid discrepancy. No electronics shaping or
threshold timing gate is claimed here; none is inferred from 100ns charge.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import sys
import numpy as np

def require(b,msg):
    if not b:raise RuntimeError(msg)

def wave(path):
    with path.open() as f: h=f.readline().strip().split(",")
    a=np.loadtxt(path,delimiter=",",skiprows=1,ndmin=2)
    require(a.shape[1]==len(h) and a.shape[0]>=50,"Waveform header/data count mismatch: "+str(path))
    require(np.isfinite(a).all(),"Nonfinite waveform "+str(path))
    return h,a

def analyze(s0,k2a):
    h0,A=wave(s0/"replay/waveforms.csv")
    h1,B=wave(k2a/"replay/waveforms.csv")
    require(h0==h1 and A.shape==B.shape and np.allclose(A[:,0],B[:,0],atol=1e-10,rtol=0),
            "S0 and K2A waveform channels/time grid differ")
    ts=A[:,0]
    dt=float(np.median(np.diff(ts)))
    require(abs(dt-10.)<1e-8,"Unexpected unshaped 10ns sampling")
    out={"time_bins":len(ts),"dt_ns":dt,"planes":{}}
    for plane in ("U","V"):
        columns=[i for i,key in enumerate(h0) if key.startswith(plane+"_")]
        require(bool(columns),"Missing "+plane+" strips")
        x=A[:,columns];y=B[:,columns]
        denom=float(np.linalg.norm(x))
        info={"full_waveform_relative_L2":float(np.linalg.norm(y-x)/max(denom,1e-300)),
              "max_abs_current_difference_fC_per_ns":float(np.max(np.abs(y-x))),
              "charge":{}}
        for stop in (100,500):
            mask=(ts<=stop-0.5*dt)
            q0=x[mask].sum(axis=0)*dt
            q1=y[mask].sum(axis=0)*dt
            s0_=float(q0.sum());s1_=float(q1.sum())
            absmax=float(np.max(np.abs(q0)))
            indices=np.array([int(h0[i].split("_",1)[1]) for i in columns],float)
            def centroid(q):
                w=np.abs(q)
                return float(np.sum(w*indices)/w.sum()) if w.sum()>0 else None
            c0=centroid(q0);c1=centroid(q1)
            info["charge"][str(stop)]={
                "S0_sum_fC":s0_,"candidate_sum_fC":s1_,
                "difference_sum_fC":s1_-s0_,
                "relative_difference_sum":(s1_-s0_)/s0_ if abs(s0_)>1e-10 else None,
                "max_per_strip_difference_fC":float(np.max(np.abs(q1-q0))),
                "max_per_strip_difference_over_S0_largest_strip":
                        float(np.max(np.abs(q1-q0))/absmax) if absmax>0 else None,
                "leading_strip_abs_S0":h0[columns[int(np.argmax(np.abs(q0)))]],
                "leading_strip_abs_candidate":h0[columns[int(np.argmax(np.abs(q1)))]],
                "absolute_charge_centroid_S0":c0,
                "absolute_charge_centroid_candidate":c1,
                "centroid_difference_strips":c1-c0 if c0 is not None and c1 is not None else None
            }
        out["planes"][plane]=info
    return out

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--s0-run",type=Path,required=True)
    p.add_argument("--prediction",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--variant",choices=("G","K2Akern"),default="K2Akern")
    a=p.parse_args()
    require(not a.out.exists(),"Output exists; no overwrite")
    rows=[]
    for d in sorted(a.prediction.glob("muon_*/"+a.variant+"_v2b_*/replay/waveforms.csv")):
        model=d.parents[1]
        name=d.parents[2].name
        ref=a.s0_run/name/"S0"
        require((ref/"replay/waveforms.csv").is_file(),"Missing source S0 replay for "+name)
        res=analyze(ref,model)
        rows.append({"event":name,"source_S0":str(ref),"model":str(model),**res})
    require(bool(rows),"No "+a.variant+" v2b development waveforms found")
    a.out.mkdir(parents=True)
    (a.out/"waveform_comparison.json").write_text(json.dumps(rows,indent=2,allow_nan=False)+"\n")
    text=["# Preliminary "+a.variant+" v2b versus independent S0 ion-only waveforms",
          "",
          "**This is a physics comparison, not a declared PASS.** The signed unshaped waveforms",
          "use the same development muon's microscopic T1 ion births. Timing/threshold",
          "after shaping and high-angle/multitrack response still need separate validation.",
          "",
          "| Muon | Plane | full waveform L2 | ΔQ 100ns [fC] |",
          "|---|---|---:|---:|"]
    for row in rows:
        for plane in ("U","V"):
            d=row["planes"][plane]
            q=d["charge"]["100"]
            text.append(f"| {row['event']} | {plane} | {d['full_waveform_relative_L2']:.4g} | {q['difference_sum_fC']:.5g} |")
    text.extend(["","**No universal accuracy or acceptance claim until S0-based,",
                 "observable-specific tolerances (waveforms, leading strip, shaped peak,",
                 "timing, threshold flips) are independently fixed and passed.**"])
    (a.out/"waveform_comparison.md").write_text("\n".join(text)+"\n")
    print("PASS generated descriptive "+a.variant+" versus S0 comparison for",len(rows),"muons; physics approval still pending")
    print("REPORT",a.out/"waveform_comparison.md")

if __name__=="__main__":
    try:main()
    except Exception as ex:
        print("K2A-V2B S0 COMPARISON ERROR:",ex,file=sys.stderr)
        sys.exit(2)
