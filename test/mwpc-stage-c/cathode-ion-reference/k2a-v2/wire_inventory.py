#!/usr/bin/env python3
"""Read-only wire-coverage planning for K2A-v2b.

Census from explicitly listed NONSEALED 977 microscopic events and the
already generated 10000 fast-model muons. Never searches the sealed archive.
Counts REAL ion birth clouds by collecting wire index, so anode-kernel
extension can target actual multiwire phase space rather than guess.
This is geometric coverage planning, NOT S0 waveform validation and NOT
general hadron acceptance.
"""
from __future__ import annotations
import argparse
from collections import Counter,defaultdict
import csv
import hashlib
import json
from pathlib import Path
import sys

def rows(path, *, allow_empty=False):
    with Path(path).open(newline="") as f:
        reader=csv.DictReader(f)
        if not {"wire","N_fC","r_eff_um"}.issubset(reader.fieldnames or []) and allow_empty:
            raise RuntimeError("Bad moments CSV header "+str(path))
        r=list(reader)
    if not r and not allow_empty:raise RuntimeError("Empty "+str(path))
    return r

def sha(path):
    h=hashlib.sha256()
    with Path(path).open("rb") as f:
        for c in iter(lambda:f.read(1048576),b""):h.update(c)
    return h.hexdigest()

def census(src,tag,root,rmin,rmax):
    wirecloud=Counter();wireQ=defaultdict(float);wireEvents=Counter()
    events=0; event_unsupported=0; event_outer3=0
    ionAll=0.; ionUnsupported=0.
    hist=Counter();invalidRadius=0
    if tag=="micro":
        keys=[r["event"] for r in src]
        if len(keys)!=977 or len(set(keys))!=977:
            raise RuntimeError("Original 977-event nonsealed census mismatch")
        if not all(x.startswith("muon_") and x[5:].isdigit() for x in keys):
            raise RuntimeError("Refusing unexpected microscopic archive event")
    else:
        keys=[r["id"] for r in src]
        if len(keys)!=10000 or len(set(keys))!=10000:
            raise RuntimeError("Fast 10000-event census mismatch")
        if not all(x.startswith("fast_") and x[5:].isdigit() for x in keys):
            raise RuntimeError("Refusing unexpected fast-model event")
    for eid in keys:
        f=root/(eid+".moments.csv")
        if not f.is_file():raise RuntimeError("Missing explicit previously generated source "+str(f))
        cr=rows(f,allow_empty=True)
        wires=set();qtotal=0.;qbad=0.
        for c in cr:
            w=int(c["wire"]);q=float(c["N_fC"])
            if q<=0:raise RuntimeError("Nonpositive cloud charge: "+str(f))
            if not rmin<=float(c["r_eff_um"])<=rmax:invalidRadius+=1
            wirecloud[w]+=1;wireQ[w]+=q
            wires.add(w);qtotal+=q
            if abs(w)>1:qbad+=q
        for w in wires:wireEvents[w]+=1
        if any(abs(w)>1 for w in wires):event_unsupported+=1
        if any(abs(w)>3 for w in wires):event_outer3+=1
        hist[len(wires)]+=1
        events+=1;ionAll+=qtotal;ionUnsupported+=qbad
    return {
      "N":events,"num_clouds":sum(wirecloud.values()),
      "n_with_wires_not_in_original_pm1":event_unsupported,
      "n_with_wires_outside_future_pm3":event_outer3,
      "ion_birth_Q_total_fC":ionAll,
      "Q_on_wires_outside_pm1_fC":ionUnsupported,
      "Q_outside_pm1_fraction":ionUnsupported/ionAll if ionAll>0 else None,
      "radius_clouds_above_reference_grid":invalidRadius,
      "active_anodes_per_event":dict(sorted(hist.items())),
      "wires":{str(w):{"clouds":wirecloud[w],
                      "events_containing_this_wire":wireEvents[w],
                      "positive_ion_birth_Q_fC":wireQ[w],
                      "fraction_all_birth_charge":wireQ[w]/ionAll if ionAll>0 else None}
               for w in sorted(wirecloud)}
    }

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mip-events",type=Path,required=True)
    ap.add_argument("--extract",type=Path,required=True)
    ap.add_argument("--fast-events",type=Path,required=True)
    ap.add_argument("--fast-moments",type=Path,required=True)
    ap.add_argument("--kernel-dir",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    a=ap.parse_args()
    if a.out.exists():raise RuntimeError("Output directory already exists")
    kernel=json.loads((a.kernel_dir/"kernel.json").read_text())
    radial=[float(q) for q in kernel["green_axes"]["r_um"]]
    rmin,rmax=min(radial),max(radial)
    supported=[int(q) for q in kernel["green_axes"]["wires"]]
    if supported!=[-1,0,1]:
        raise RuntimeError("Expected exact original K2A kernel wires [-1,0,1]")
    micro=census(rows(a.mip_events),"micro",a.extract,rmin,rmax)
    fast=census(rows(a.fast_events),"fast",a.fast_moments,rmin,rmax)
    report={"scope":"nonsealed, existing 977 microscopic + 10000 preliminary fast J/psi muons",
            "kernel_radius_grid_um":[rmin,rmax],"kernel_wires":supported,
            "micro":micro,"fast":fast,
            "input_provenance":{
              "mip_events_csv_sha256":sha(a.mip_events),
              "fast_events_csv_sha256":sha(a.fast_events)},
            "physics_boundary":"This counts existing ion birth clouds, not K2A signal validity. "
                  "A future wider-wire kernel needs S0 full-waveform validation. "
                  "The 10k J/psi-selected Geant4 sample excludes some large-angle trajectories "
                  "and does not establish full hadron/full-event wire occupancy."}
    a.out.mkdir(parents=True)
    (a.out/"inventory.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    md=[
      "# K2A-v2b collecting-wire coverage inventory",
      "",
      "The source is the already existing nonsealed 2100 V reference and 10k preliminary J/psi fast chain.",
      "",
      "| Sample | N | Events with wire outside ±1 | Events with wire outside ±3 | Invalid-r clouds |",
      "|---|---:|---:|---:|---:|"
    ]
    for name,d in (("977 microscopic",micro),("10000 fast",fast)):
        md.append(f"| {name} | {d['N']} | {d['n_with_wires_not_in_original_pm1']} | "
                  f"{d['n_with_wires_outside_future_pm3']} | "
                  f"{d['radius_clouds_above_reference_grid']} |")
    md.extend(["","| Wire index | Microscopic clouds | Fast clouds | Fast Q fraction |",
               "|---|---:|---:|---:|"])
    for w in sorted(set(micro["wires"])|set(fast["wires"]),key=int):
        mc=micro["wires"].get(w,{})
        fc=fast["wires"].get(w,{})
        md.append(f"| {w} | {mc.get('clouds',0)} | {fc.get('clouds',0)} | "
                  f"{fc.get('fraction_all_birth_charge',0):.5g} |")
    md.extend(["",
       "**Next:** extend the *kernel*, not the source particle-specific evaluator, "
       "to the required interior wires. Compare extended Green tables against "
       "full S0 ion transport before trusting angular KA terms.",
       "",
       "**Not a particle-species benchmark:** muon-only samples do not constrain "
       "dense hadron/secondary showers or nonlinear space charge."])
    (a.out/"inventory.md").write_text("\n".join(md)+"\n")
    print("PASS K2A-v2b wire-coverage census, original and fast samples")
    print("MICRO outside ±1:",micro["n_with_wires_not_in_original_pm1"])
    print("FAST outside ±1:",fast["n_with_wires_not_in_original_pm1"])
    print("FAST outside ±3:",fast["n_with_wires_outside_future_pm3"])
    print("REPORT",a.out/"inventory.md")

if __name__=="__main__":
    try:main()
    except Exception as e:
        print("K2A-V2B INVENTORY ERROR:",e,file=sys.stderr)
        sys.exit(2)
