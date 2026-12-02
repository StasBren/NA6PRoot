#!/usr/bin/env python3
"""Audit prepared fast Geant4+LUT events versus K2A 100ns batch outputs.

Read-only on both stages; writes a new report folder. Never claims that a
10k FAST chain has been validated against real 10k Garfield++ at 2100 V.
"""
from __future__ import annotations
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import statistics
import math
import sys

def ensure(x,msg):
    if not x:raise RuntimeError(msg)

def digest(p):
    h=hashlib.sha256()
    with Path(p).open("rb") as f:
        for c in iter(lambda:f.read(1048576),b""):h.update(c)
    return h.hexdigest()

def load(p):
    with Path(p).open(newline="") as f:
        rows=list(csv.DictReader(f))
    ensure(len({r["id"] for r in rows})==len(rows),"Duplicate event ids")
    return {r["id"]:r for r in rows}

def vec(rows,key):
    vals=[float(r[key]) for r in rows]
    ensure(all(math.isfinite(x) for x in vals),"Nonfinite data in "+key)
    return vals

def st(xs):
    if not xs:return None
    mean=statistics.fmean(xs)
    return {"N":len(xs),"mean":mean,"RMS":math.sqrt(sum((x-mean)**2 for x in xs)/len(xs)),
            "min":min(xs),"max":max(xs)}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prepared",type=Path,required=True)
    p.add_argument("--batch",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    ensure(not a.out.exists(),"Refusing to overwrite existing report "+str(a.out))
    m=json.loads((a.prepared/"manifest.json").read_text())
    ensure("NOT validated" in m["status"],"Missing preliminary-status manifest flag")
    e=load(a.prepared/"events.csv")
    b=load(a.batch)
    ensure(set(e)==set(b) and len(b)==m["events_generated"],"Prepared/K2A event-id census mismatch")
    matched=[]
    for eid in e:
        x,y=e[eid],b[eid]
        ensure(abs(float(x["edep_eV"])-float(y["edep_eV"]))<1e-6,
               eid+": Geant4 deposition changed")
        ensure(int(x["n_primaries_kept"])==int(y["n_primaries"]),
               eid+": retained electron census changed")
        ensure(int(x["n_ion_clouds"])==int(y["n_clouds"]),
               eid+": cloud census changed")
        ensure(abs(float(x["Q_ion_fC"])-float(y["Q_avalanche_fC"]))<
               max(1e-6,1e-8*abs(float(x["Q_ion_fC"]))),
               eid+": total avalanche charge mismatch")
        matched.append({**x,**y})
    good=[r for r in matched if r["k2a_usable"]=="true"]
    bad=[r for r in matched if r["k2a_usable"]=="false"]
    ensure(len(good)+len(bad)==len(matched),"K2A did not return accepted/blocked booleans")
    values={"all_Geant4_edep_keV":st([v/1000 for v in vec(matched,"edep_eV")]),
            "accepted_Geant4_edep_keV":st([v/1000 for v in vec(good,"edep_eV")]),
            "all_fast_Heed_electrons":st(vec(matched,"n_primaries")),
            "all_fast_Garfield_LUT_charge_fC":st(vec(matched,"Q_avalanche_fC")),
            "accepted_fast_Garfield_LUT_charge_fC":st(vec(good,"Q_avalanche_fC")),
            "accepted_UV_ion_100ns_fC":st(vec(good,"Q_UV_ion_100ns_fC")),
            "accepted_K2A_blocked_charge_fC":st(vec(bad,"blocked_charge_fC"))}
    report={"status":"EXPLORATORY FAST-MODEL (not microscopic truth; physics discrepancies unresolved)",
            "generated":len(matched),"accepted":len(good),"blocked":len(bad),
            "accepted_fraction":len(good)/len(matched),
            "blocking_reasons":dict(Counter(r["k2a_status"] for r in bad)),
            "values":values,
            "ratio_of_means_Q100_to_ion_charge":(
                values["accepted_UV_ion_100ns_fC"]["mean"]/
                values["accepted_fast_Garfield_LUT_charge_fC"]["mean"]
                if good else None),
            "source_sha256":digest(a.prepared/"events.csv"),
            "batch_sha256":digest(a.batch),
            "preparation_manifest":str(a.prepared/"manifest.json"),
            "physical_note":"Geant4 Edep and modelled cluster ionization are distinct stochastic realizations. "
                            "This data does not replace Heed+Garfield 2100 V microscopic validation.",
            "selection_note":"K2A domain failures are simulation-domain exclusions, never hardware hit inefficiency."}
    a.out.mkdir(parents=True)
    (a.out/"report.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    lines=["# Preliminary high-statistics 2100 V fast-model report",
           f"Events {len(matched)}; accepted {len(good)}; K2A blocked {len(bad)}.",
           f"Blocking statuses: {report['blocking_reasons']}",
           "These are **fast-model outputs**, not 10k real Garfield++ 2100 V avalanches."]
    lines.extend(f"- {name}: mean={x['mean']:.5g}, RMS={x['RMS']:.5g}, N={x['N']}"
                 for name,x in values.items() if x is not None)
    (a.out/"report.md").write_text("\n\n".join(lines)+"\n")
    print("PASS fast 10k census:",len(matched),"accepted",len(good),"blocked",len(bad))
    print("PRELIMINARY",a.out/"report.md")

if __name__=="__main__":
    try:main()
    except Exception as exc:
        print("FAST10K REPORT ERROR:",exc,file=sys.stderr)
        sys.exit(2)
