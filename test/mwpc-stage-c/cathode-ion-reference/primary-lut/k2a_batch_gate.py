#!/usr/bin/env python3
"""Mandatory, read-only scientific gate for K2A 100ns batch-vs-frozen 7us evaluator.

Uses ONLY previously processed, explicitly nonsealed muon IDs from the
existing mip_chain/mip_events.csv. No Garfield++/Heed/Geant4 runs and no
sealed archive enumeration. Input moments are the existing source CSVs.
The batch must reproduce the known 100 ns ion charges and blocked status
before running the 10k fast-model extrapolation.
"""
from __future__ import annotations
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import pi_landau_match as matched

COLS=("id","moments_path","edep_eV","n_primaries","source","station")

def check(ok,msg):
    if not ok: raise RuntimeError(msg)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mip-events",required=True,type=Path)
    p.add_argument("--extract",required=True,type=Path)
    p.add_argument("--kernel",required=True,type=Path)
    p.add_argument("--batch-bin",required=True,type=Path)
    p.add_argument("--out",required=True,type=Path)
    p.add_argument("--usable",type=int,default=30)
    p.add_argument("--blocked",type=int,default=8)
    p.add_argument("--abs-tol-fC",type=float,default=1e-5)
    p.add_argument("--rel-tol",type=float,default=1e-7)
    a=p.parse_args()
    check(a.usable>=1 and a.blocked>=1,"Need positive usable and blocked counts")
    check(not a.out.expanduser().exists(),"Gate output already exists; refusing overwrite")
    mips=matched.load_mip(a.mip_events)
    pos=[r for r in mips if r["k2a_usable"].lower()=="true"][:a.usable]
    neg=[r for r in mips if r["k2a_usable"].lower()!="true"][:a.blocked]
    check(len(pos)==a.usable and len(neg)==a.blocked,"Not enough events for independent gate")
    selected=pos+neg
    a.out.expanduser().mkdir(parents=True)
    jobs=a.out/"jobs.csv"
    with jobs.open("w",newline="") as file:
        wr=csv.DictWriter(file,fieldnames=COLS)
        wr.writeheader()
        for r in selected:
            eid=r["event"]  # only IDs explicitly listed by nonsealed mip-chain
            check(matched.VALID_ID.fullmatch(eid) is not None,
                  "Unexpected event slot (refusing archive access)")
            mp=a.extract/f"{eid}.moments.csv"
            check(mp.is_file(),"Nonsealed extracted moment CSV missing: "+str(mp))
            wr.writerow(dict(zip(COLS,(eid,str(mp.resolve()),0,
                                         r["electrons"],"reference",0))))
    out=a.out/"batch.csv"
    cp=subprocess.run([str(a.batch_bin.resolve()),"--kernel",str(a.kernel.resolve()),
                       "--manifest",str(jobs),"--out",str(out)],
                      capture_output=True,text=True)
    (a.out/"batch.log").write_text(cp.stdout+"\n"+cp.stderr)
    check(cp.returncode==0, "Batch C++ evaluator failed (exit code "
          + str(cp.returncode) + "): "
          + (cp.stderr.strip() or cp.stdout.strip())[-1200:]
          + f"\nFull log: {a.out/'batch.log'}")
    with out.open(newline="") as f:
        new={r["id"]:r for r in csv.DictReader(f)}
    errors=[]
    max_abs=0.
    comparisons=[]
    for old in selected:
        eid=old["event"]
        r=new.get(eid)
        if r is None:
            errors.append(eid+": missing batch result")
            continue
        expected=old["k2a_usable"].lower()=="true"
        seen=r["k2a_usable"].lower()=="true"
        if expected!=seen:
            errors.append(eid+": K2A acceptance mismatch "+str(expected)+" vs "+str(seen))
        if expected:
            for pl in ("U","V"):
                x=float(old[f"{pl}_ion_fC_t100"])
                y=float(r[f"Q_{pl}_ion_100ns_fC"])
                delta=abs(x-y)
                max_abs=max(max_abs,delta)
                if delta>max(a.abs_tol_fC,a.rel_tol*max(abs(x),abs(y))):
                    errors.append(f"{eid} {pl}: frozen 7us {x:.12g} vs batch 150ns {y:.12g}")
                comparisons.append({"event":eid,"plane":pl,"reference_fC":x,
                                    "batch_fC":y,"absolute_delta_fC":delta})
    report={"source_mip":str(a.mip_events),"extract":str(a.extract),
            "kernel":str(a.kernel),"batch_bin":str(a.batch_bin),
            "usable_checked":len(pos),"blocked_checked":len(neg),
            "max_absolute_delta_fC":max_abs,"failures":errors,
            "gate_pass":not errors,"reference":"existing frozen 7us K2A outputs at 100ns",
            "batch":"unchanged K2A evaluator with 150ns window, integrated first 10 bins",
            "comparisons":comparisons}
    (a.out/"gate.json").write_text(json.dumps(report,indent=2)+"\n")
    check(not errors, f"Batch-versus-reference parity FAILED {len(errors)} cases; see {a.out/'gate.json'}")
    print("PASS strict K2A 100 ns batch parity:",len(pos),
          "usable +",len(neg),"blocked; max difference =",max_abs,"fC")
    print("GATE:",a.out/"gate.json")

if __name__=="__main__":
    try:main()
    except Exception as e:
        print("K2A BATCH GATE ERROR:",e,file=sys.stderr)
        sys.exit(2)
