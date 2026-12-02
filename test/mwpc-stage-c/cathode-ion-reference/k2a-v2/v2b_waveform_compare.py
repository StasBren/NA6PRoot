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
    with path.open() as f:
        h=f.readline().strip().split(",")
    a=np.loadtxt(path,delimiter=",",skiprows=1,ndmin=2)
    require(a.shape[1]==len(h) and a.shape[0]>=50,
            "Waveform header/data count mismatch: "+str(path))
    require(np.isfinite(a).all(),"Nonfinite waveform "+str(path))
    require(len(h)==len(set(h)),"Duplicate waveform columns: "+str(path))
    require(all(c.startswith(("U_","V_")) for c in h[1:]),
            "Unrecognized strip channel in "+str(path)+": "+repr(h[1:]))
    return h,a


def align_waveforms(reference, model):
    """Match identical physical strips and numerical sample times.

    S0 may use a different time-column label from the G/K2A writers.
    The header label is NOT a detector channel. Never interpolate or shift
    numeric times to disguise a mismatch.
    """
    h0,A=wave(reference)
    h1,B=wave(model)
    src_channels=h0[1:]
    mod_channels=h1[1:]
    if set(src_channels)!=set(mod_channels):
        missing=sorted(set(src_channels)-set(mod_channels))
        extra=sorted(set(mod_channels)-set(src_channels))
        raise RuntimeError(
            "S0/model strip CHANNEL sets differ: missing="+repr(missing)+
            " extra="+repr(extra)+
            " S0="+str(reference)+" model="+str(model))
    n_reference=int(A.shape[0])
    n_model=int(B.shape[0])
    # S0 is a longer frozen 10ns waveform (10,000 bins); the Green/K2A
    # approximation was intentionally synthesized for only 7us (700 bins).
    # Compare *the model's complete window* against the same S0 prefix.
    # A reference shorter than the model is a genuine loss of validation
    # coverage and must not be silently truncated or padded.
    if n_reference<n_model:
        raise RuntimeError(
            "S0 reference SHORTER than full model window: "+
            str(n_reference)+" vs "+str(n_model)+" samples; "+
            "S0="+str(reference)+" model="+str(model))
    A=A[:n_model,:]
    if not np.allclose(A[:,0],B[:,0],atol=1e-10,rtol=0):
        td=np.abs(A[:,0]-B[:,0])
        k=int(np.argmax(td))
        raise RuntimeError(
            "S0/model NUMERIC TIME grids differ: first="+repr((A[0,0],B[0,0]))+
            " final="+repr((A[-1,0],B[-1,0]))+
            " max delta ns="+str(float(td[k]))+" at sample "+str(k)+
            "; no resampling or offset applied")
    order=[1+mod_channels.index(c) for c in src_channels]
    B=np.column_stack((B[:,0],B[:,order]))
    return h0,A,B,{
        "S0_time_column":h0[0],
        "candidate_time_column":h1[0],
        "time_grid_verified":"model's entire window equals S0 prefix to 1e-10 ns; no shift/resampling",
        "S0_total_time_bins":n_reference,
        "candidate_total_time_bins":n_model,
        "compared_time_bins":n_model,
        "S0_tail_bins_excluded":n_reference-n_model,
        "S0_tail_exclusion_reason":"S0 continues beyond the modeled integration window",
        "comparison_first_bin_center_ns":float(A[0,0]),
        "comparison_last_bin_center_ns":float(A[-1,0]),
        "S0_strip_order":src_channels,
        "candidate_original_strip_order":mod_channels,
        "candidate_columns_reordered":src_channels!=mod_channels
    }


def analyze(s0,k2a):
    h0,A,B,alignment=align_waveforms(
        s0/"replay/waveforms.csv",k2a/"replay/waveforms.csv")
    ts=A[:,0]
    dt=float(np.median(np.diff(ts)))
    require(abs(dt-10.)<1e-8,"Unexpected unshaped 10ns sampling")
    require(len(ts)>=50 and np.allclose(np.diff(ts),dt,atol=1e-10,rtol=0),
            "Nonuniform 10ns sample interval")
    require(abs(ts[0]-dt/2)<1e-10,
            "S0 time stamps are not 10ns bin CENTERS; do not silently reinterpret integrals")
    out={"time_bins":len(ts),"dt_ns":dt,
         "comparison_window_ns":[0.0,float(len(ts)*dt)],
         "alignment":alignment,"planes":{}}
    for plane in ("U","V"):
        columns=[i for i,key in enumerate(h0) if key.startswith(plane+"_")]
        require(bool(columns),"Missing "+plane+" strips")
        x=A[:,columns];y=B[:,columns]
        denom=float(np.linalg.norm(x))
        info={"full_waveform_relative_L2":float(np.linalg.norm(y-x)/max(denom,1e-300)),
              "waveform_L2_scope":"full common modeled window, excluding S0 tail",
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
    p.add_argument("--check-only",action="store_true",
                   help="Validate ALL input pairs and time/strip compatibility; write nothing")
    a=p.parse_args()
    if not a.check_only:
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
    compared=sorted({r["time_bins"] for r in rows})
    ref_lengths=sorted({r["alignment"]["S0_total_time_bins"] for r in rows})
    require(len(compared)==1 and len(ref_lengths)==1,
            "Different 7-wire/S0 sample lengths among development cases")
    window_ns=rows[0]["comparison_window_ns"][1]
    text=["# Preliminary "+a.variant+" v2b versus independent S0 ion-only waveforms",
          "",
          "**This is a physics comparison, not a declared PASS.** The signed unshaped waveforms",
          "use the same development muon's microscopic T1 ion births.",
          "Comparison window: **0–"+f"{window_ns:g}"+" ns**, "+
          str(compared[0])+" bins at 10 ns; reference S0 contains "+
          str(ref_lengths[0])+" bins. Only the first "+str(compared[0])+
          " S0 bins are compared; the later S0 tail is **excluded**, not set to zero.",
          "The full-waveform L2 column measures **only the common modeled window**.",
          "No interpolation, time shifting, strip renaming or electronics shaping is performed.",
          "Threshold timing and high-angle/multitrack response still need separate validation.",
          "",
          "| Muon | Plane | waveform L2 (common window) | ΔQ 100ns [fC] |",
          "|---|---|---:|---:|"]
    for row in rows:
        for plane in ("U","V"):
            d=row["planes"][plane]
            q=d["charge"]["100"]
            text.append(f"| {row['event']} | {plane} | {d['full_waveform_relative_L2']:.4g} | {q['difference_sum_fC']:.5g} |")
    text.extend(["","**No universal accuracy or acceptance claim until S0-based,",
                 "observable-specific tolerances (waveforms, leading strip, shaped peak,",
                 "timing, threshold flips) are independently fixed and passed.**"])
    if a.check_only:
        print("PASS read-only "+a.variant+" time/strip and waveform checks on",
              len(rows),"muons, comparison window",window_ns,"ns; no report written")
        return
    a.out.mkdir(parents=True)
    (a.out/"waveform_comparison.json").write_text(json.dumps(rows,indent=2,allow_nan=False)+"\n")
    (a.out/"waveform_comparison.md").write_text("\n".join(text)+"\n")
    print("PASS generated descriptive "+a.variant+" versus S0 comparison for",len(rows),"muons; physics approval still pending")
    print("REPORT",a.out/"waveform_comparison.md")

if __name__=="__main__":
    try:main()
    except Exception as ex:
        print("K2A-V2B S0 COMPARISON ERROR:",ex,file=sys.stderr)
        sys.exit(2)
