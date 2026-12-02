#!/usr/bin/env python3
"""Read-only numerical variance decomposition for 2100V fast μ crossings.

Use on preliminary pilot and/or 10k output. Does NOT claim Geant4 gas
energy loss and Heed-like ionization are paired realizations. The true
question is which fast-model stage increases charge-distribution width:
empirical primaries, avalanche LUT or finite-time K2A.
No plotting/PDF and no physics simulation.
"""
from __future__ import annotations
import argparse
import csv
import json
import math
from pathlib import Path
import statistics
import sys


def load(path):
    with path.open(newline="") as f:
        d=list(csv.DictReader(f))
    out={r["id"]:r for r in d}
    if not d or len(out)!=len(d):raise RuntimeError("Empty or duplicate event IDs in "+str(path))
    return out


def stats(a):
    if not a:return None
    u=statistics.fmean(a)
    rms=math.sqrt(sum((x-u)**2 for x in a)/len(a))
    return {"n":len(a),"mean":u,"RMS":rms,"RMS_over_mean":rms/u if u else None}


def corr(x,y):
    if len(x)!=len(y) or len(x)<2:return None
    u,v=statistics.fmean(x),statistics.fmean(y)
    den=math.sqrt(sum((a-u)**2 for a in x)*sum((b-v)**2 for b in y))
    return sum((a-u)*(b-v) for a,b in zip(x,y))/den if den else None


def number(r,key):
    v=float(r[key])
    if not math.isfinite(v):raise RuntimeError("Nonfinite "+key)
    return v


def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("--prepared",type=Path,required=True)
    a.add_argument("--batch",type=Path,required=True)
    a.add_argument("--out",type=Path,required=True)
    x=a.parse_args()
    if x.out.exists():raise RuntimeError("Output already exists; refusing overwrite")
    A=load(x.prepared/"events.csv");B=load(x.batch)
    if set(A)!=set(B):raise RuntimeError("Prepared and K2A batch ID sets differ")
    common=[(a,b) for k,a in A.items() for b in [B[k]] if b["k2a_usable"]=="true"]
    bad=[(a,b) for k,a in A.items() for b in [B[k]] if b["k2a_usable"]=="false"]
    if not common:raise RuntimeError("No K2A usable events")
    edep=[number(a,"edep_eV")/1000. for a,b in common]
    N=[number(a,"n_primaries_kept") for a,b in common]
    ion=[number(b,"Q_avalanche_fC") for a,b in common]
    q100=[number(b,"Q_UV_ion_100ns_fC") for a,b in common]
    qratio=[y/q for q,y in zip(ion,q100) if q>0]
    nozero=[i for i,n in enumerate(N) if n>0]
    gain=[ion[i]/(N[i]*1.602176634e-4) for i in nozero]
    corr_dict={
      "Geant4_Edep_vs_empirical_primaries":corr(edep,N),
      "empirical_primaries_vs_LUT_ion_charge":corr(N,ion),
      "LUT_ion_charge_vs_K2A_100ns_UV":corr(ion,q100),
      "empirical_primaries_vs_K2A_100ns_UV":corr(N,q100),
    }
    per_station={}
    for a,b in common:
        per_station.setdefault(a["station"],[]).append((a,b))
    stations={}
    for key,items in sorted(per_station.items(),key=lambda p:int(p[0])):
        stations[key]={"events":len(items),
                       "Edep_keV":stats([number(a,"edep_eV")/1000. for a,b in items]),
                       "primary_electrons":stats([number(a,"n_primaries_kept") for a,b in items]),
                       "LUT_ion_fC":stats([number(b,"Q_avalanche_fC") for a,b in items]),
                       "K2A_UV_100ns_fC":stats([number(b,"Q_UV_ion_100ns_fC") for a,b in items])}
    total={
       "attempted":len(A),"usable":len(common),"blocked":len(bad),
       "all_stations":{"Edep_keV":stats(edep),
                       "fast_primary_electrons":stats(N),
                       "LUT_ion_charge_fC":stats(ion),
                       "K2A_UV_100ns_fC":stats(q100),
                       "Q100_over_Qion_event_ratio":stats(qratio),
                       "effective_ion_gain_per_kept_electron":stats(gain)},
       "Q100_over_Qion_ratio_of_means":
              (statistics.fmean(q100)/statistics.fmean(ion) if statistics.fmean(ion)>0 else None),
       "correlations":corr_dict,
       "stations":stations,
       "zero_primary_events_usable":sum(n==0 for n in N),
       "zero_ion_charge_events_usable":sum(q==0 for q in ion),
       "scope_note":"Fast empirical Heed clusters are independent stochastic ionization outcomes of "
         "the same Geant4 muon crossing, NOT event-by-event matched energy deposits.",
       "status":"preliminary fast 2100V LUT+K2A, not 2100V microscopic Garfield truth"}
    x.out.mkdir(parents=True)
    (x.out/"stage_variance.json").write_text(json.dumps(total,indent=2,allow_nan=False)+"\n")
    lines=[
      "# Preliminary fast-chain stage-by-stage variance",
      "",
      f"All selected fast 2100V events {len(A)}; K2A usable {len(common)}; blocked {len(bad)}.",
      "",
      "| Observable, accepted matched population | Mean | RMS | RMS / mean |",
      "|---|---:|---:|---:|"
    ]
    for name,st in total["all_stations"].items():
        if st is not None:
            lines.append(f"| {name} | {st['mean']:.6g} | {st['RMS']:.6g} | "
                         f"{st['RMS_over_mean']:.4g} |" if st["RMS_over_mean"] is not None else
                         f"| {name} | {st['mean']:.6g} | {st['RMS']:.6g} | undefined |")
    lines.extend(["","## Correlations (same selected muon crossing)",""])
    for key,val in corr_dict.items():
        lines.append(f"- {key}: {val:.4g}" if val is not None else f"- {key}: not defined")
    lines.extend(["",
                  "**Important:** Geant4 energy loss vs empirical primary ionization is not "
                  "a paired microscopic energy-loss comparison.",
                  "Correlations of LUT avalanche charge and K2A charge are meaningful "
                  "as consecutive stages of this fast simulation.",
                  "No results here should be read as a 10k microscopic Garfield validation."])
    (x.out/"stage_variance.md").write_text("\n".join(lines)+"\n")
    print("PASS stage-variance census",len(A),"attempted",len(common),"accepted",len(bad),"blocked")
    for k,v in total["all_stations"].items():
        if v is not None:print(k,": mean",v["mean"],"RMS/mean",v["RMS_over_mean"])
    print("REPORT",x.out/"stage_variance.md")

if __name__=="__main__":
    try:main()
    except Exception as e:
        print("FAST10K STAGE VARIANCE ERROR:",e,file=sys.stderr)
        sys.exit(2)
