#!/usr/bin/env python3
"""Mixed native crossing -> primary source -> frozen LUT2 -> K2A batch.
All native chamber rows retained in ledger, including unsupported species.
Muons use original fast empirical ionization; supported hadrons/ions use
actual species-correct TrackHeed conduction starts (no microscopic avalanche).
This is a hybrid fast integration test, not detector efficiency/occupancy.
"""
import argparse
import csv
import collections
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import time
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"primary-lut"))
import primary_lut as PL
import fast10k_prepare as F

HADRONS={211,-211,321,-321,2212,-2212,1000010020,1000020040}
PCOLS=["primary","cluster","k0","du0_mm","v0_mm","w0_mm","t0_ns"]
def require(b,s):
    if not b:raise RuntimeError(s)
def sha(p):
    return F.sha(p)
def getrows(p):
    with p.open(newline="") as f:return list(csv.DictReader(f))
def writecsv(p,fields,data):
    with p.open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(data)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=["check","run"])
    p.add_argument("--transport",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--heed-bin",type=Path,required=True)
    p.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    a=p.parse_args()
    root=a.root.resolve();d=a.transport.resolve();out=a.out.resolve()
    require(not out.exists(),"no overwrite "+str(out))
    lutdir=root/"lut_20261130T190842Z"
    kernel=root/"k2a_v2b_green_kernel_v2/kernel"
    batch=root/"fast10k_batch_build_v1/k2a_batch_100ns"
    summary=json.loads((d/"transport_summary.json").read_text())
    source=d/"crossings.csv"
    require(sha(source)==summary["crossings_sha256"],"native CSV hash mismatch")
    require(json.loads((root/"fast10k_frame_gate_v1/frame_gate.json").read_text())["pass"] is True,
            "original geometry gate not passed")
    require(json.loads((root/"k2a_batch_gate_v2/gate.json").read_text())["gate_pass"] is True,
            "original K2A batch gate not passed")
    require(json.loads((kernel.parent/"kernel_regression/kernel_overlap.json").read_text())["status"]=="PASS_NUMERICAL_OVERLAP",
            "v2b kernel regression not passed")
    pilot=json.loads((root/"fast10k_pilot100_v1/manifest.json").read_text())
    for key,name in (("lut_json_sha256","lut.json"),("lut_npz_sha256","lut.npz"),("ionization_npz_sha256","ionization.npz")):
        require(sha(lutdir/name)==pilot[key],"LUT2 differs from original 100-muon pilot")
    for f in (a.heed_bin,batch,kernel/"K.npy",kernel/"KPHI0.npy"):
        require(f.is_file(),"missing "+str(f))
    lut=PL.LUT(lutdir,"cell")
    require(lut.ion is not None,"missing empirical muon source")
    native=getrows(source)
    require(len(native)==summary["gas_crossings"],"crossing count mismatch")
    prepared=[];jobs=[];ledger=[]
    for i,r in enumerate(native):
        tag=f"crossing_{i:08d}";pdg=int(r["pdg"])
        rec=dict(id=tag,event=int(r["event"]),hit_index=int(r["hit_index"]),
                 track_id=int(r["track_id"]),det_id=int(r["det_id"]),station=int(r["station"]),
                 pdg=pdg,time_ns=r["time_ns"],edep_eV=r["edep_eV"],
                 source_model="",status="",n_primaries="",n_clouds="",birth_fC="",
                 k2a_status="",Q_U_ion_100ns_fC="",Q_V_ion_100ns_fC="")
        ledger.append(rec)
        if abs(pdg)!=13 and pdg not in HADRONS:
            rec["status"]="UNSUPPORTED_PDG";continue
        try:
            mom=math.hypot(*(float(r[k]) for k in ("pu_in_GeV","pv_in_GeV","pw_in_GeV")))
            # Original geometry function's PDG guard is muon-specific.
            # Only its species-INDEPENDENT coordinate calculation is reused.
            # Physical PDG and mass remain in ledger and Heed input.
            p0,p1,frame,momentum=F.geometry(dict(r,pdg=13,momentum_GeV=mom))
        except Exception as e:
            rec["status"]="GEOMETRY_BLOCKED";rec["k2a_status"]=str(e);continue
        rec["source_model"]="EMPIRICAL_MUON" if abs(pdg)==13 else "NATIVE_CHORD_HEED"
        rec["status"]="SOURCE_READY"
        prepared.append((r,rec,p0,p1,frame,momentum))
        if pdg in HADRONS:
            seed=1+int(hashlib.sha256((tag+"|202612037").encode()).hexdigest()[:12],16)%2000000000
            jobs.append(dict(zip(("id","pdg","p_GeV","u0","v0","w0","u1","v1","w1","seed"),
                                 (tag,pdg,momentum,*p0,*p1,seed))))
    print("Native crossing census",len(native),"source-ready",len(prepared),
          "hadron Heed jobs",len(jobs),"preflight statuses",dict(collections.Counter(x["status"] for x in ledger)))
    if a.mode=="check":
        print("CHECK ONLY; no primary generation or K2A")
        return
    out.mkdir(parents=True);(out/"moments").mkdir()
    start=time.perf_counter()
    hj=out/"heed_jobs.csv";hp=out/"heed_primaries.csv";hs=out/"heed_status.csv"
    writecsv(hj,("id","pdg","p_GeV","u0","v0","w0","u1","v1","w1","seed"),jobs)
    if jobs:
        with (out/"heed.log").open("w") as f:
            subprocess.run([str(a.heed_bin),str(hj),str(hp),str(hs)],stdout=f,stderr=subprocess.STDOUT,check=True)
        statuses={x["id"]:x for x in getrows(hs)}
        require(len(statuses)==len(jobs) and set(statuses)=={x["id"] for x in jobs},"Heed status census mismatch")
        prims=pd.read_csv(hp)
        require(set(prims.id).issubset(statuses),"orphan Heed primary")
        groups={k:g[PCOLS].reset_index(drop=True) for k,g in prims.groupby("id",sort=False)}
    else:
        statuses={};groups={}
    t_heed=time.perf_counter()-start
    k_jobs=[]
    for i,(r,rec,p0,p1,frame,p) in enumerate(prepared):
        tag=rec["id"];pdg=rec["pdg"]
        rng=PL.rng_for("mixed_native",202612037,tag)
        try:
            if abs(pdg)==13:
                prim,st=lut.ion.generate(p0,p1,p/PL.ION.MU_MASS_GEV,rng,spread="empirical")
            else:
                s=statuses[tag]
                if s["status"]!="HEED_COMPLETE":
                    rec["status"]=s["status"];continue
                prim=groups.get(tag,pd.DataFrame(columns=PCOLS))
                require(len(prim)==int(s["kept_electrons"]),"Heed retained count differs")
            rec["n_primaries"]=len(prim)
            if not len(prim):
                rec["status"]="NO_PRIMARY_ELECTRONS";continue
            m=PL.moments_rows(prim,frame,lambda x:lut.draw(x.du0_mm,x.v0_mm,rng))
            rec["n_clouds"]=len(m);rec["birth_fC"]=float(m.N_fC.sum())
            if not len(m):
                rec["status"]="NO_AVALANCHE_CLOUDS";continue
            mp=out/"moments"/(tag+".moments.csv")
            PL.write_moments(m,mp)
            rec["status"]="K2A_READY"
            k_jobs.append(dict(zip(F.COLS,(tag,str(mp),r["edep_eV"],len(prim),
                                         "mixed_native",r["station"]))))
        except Exception as e:
            rec["status"]="SOURCE_OR_LUT_FAILED";rec["k2a_status"]=str(e)
        if (i+1)%100==0:print("Prepared",i+1,"/",len(prepared),flush=True)
    t_prepare=time.perf_counter()-start-t_heed
    writecsv(out/"k2a_jobs.csv",F.COLS,k_jobs)
    fields=list(ledger[0])
    writecsv(out/"crossing_ledger.csv",fields,ledger)
    t_batch=0.
    if k_jobs:
        t0=time.perf_counter()
        with (out/"batch.log").open("w") as f:
            subprocess.run([str(batch),"--kernel",str(kernel),"--manifest",str(out/"k2a_jobs.csv"),
                            "--out",str(out/"batch.csv")],stdout=f,stderr=subprocess.STDOUT,check=True)
        t_batch=time.perf_counter()-t0
        results={x["id"]:x for x in getrows(out/"batch.csv")}
        require(len(results)==len(k_jobs) and set(results)=={x["id"] for x in k_jobs},"K2A batch census mismatch")
        for rec in ledger:
            x=results.get(rec["id"])
            if x is None:continue
            require(int(x["n_primaries"])==rec["n_primaries"] and
                    math.isclose(float(x["Q_avalanche_fC"]),rec["birth_fC"],rel_tol=1e-9,abs_tol=1e-8),
                    "K2A input census mismatch")
            rec["k2a_status"]=x["k2a_status"]
            if x["k2a_usable"]=="true":
                rec["status"]="K2A_COMPUTED"
                for q in ("Q_U_ion_100ns_fC","Q_V_ion_100ns_fC"):rec[q]=x[q]
            else:
                rec["status"]="K2A_BLOCKED_DOMAIN"
                # batch placeholders for blocked cases are NOT measured zero charge.
    writecsv(out/"crossing_ledger.csv",fields,ledger)
    bystation={};byPDG={}
    for rec in ledger:
        bystation.setdefault(str(rec["station"]),collections.Counter())[rec["status"]]+=1
        byPDG.setdefault(str(rec["pdg"]),collections.Counter())[rec["status"]]+=1
    statuses=collections.Counter(x["status"] for x in ledger)
    result=dict(status="MIXED_CHAIN_DIAGNOSTIC_COMPLETE",scope="preliminary per-crossing 100ns ion response; not calibrated detector efficiency; no electronics/pileup",
                native_transport=summary,source_sha256=sha(source),lut=pilot["lut"],
                kernel=str(kernel),kernel_metadata_sha256=sha(kernel/"kernel.json"),
                heed_binary_sha256=sha(a.heed_bin),batch_binary_sha256=sha(batch),
                statuses=statuses,stations=bystation,pdg=byPDG,
                seconds={"heed":t_heed,"lut_prepare":t_prepare,"k2a_batch":t_batch})
    (out/"summary.json").write_text(json.dumps(result,indent=2)+"\n")
    lines=["# Mixed full-geometry fast chain integration diagnostic","",
           f"Generated hadrons + signal muons: {summary['generated_total']}",
           f"Native chamber crossings: {len(ledger)}",f"Crossing outcomes: {dict(statuses)}",
           "", "| Station | Native crossings | K2A computed | Other outcomes |",
           "|---|---:|---:|---|"]
    for st in range(6):
        x=bystation.get(str(st),{})
        lines.append(f"| MS{st} | {sum(x.values())} | {x.get('K2A_COMPUTED',0)} | {dict((k,v) for k,v in x.items() if k!='K2A_COMPUTED')} |")
    lines += ["","PDG-wise status and stage timing: summary.json.",
              "Original event/track/chamber/PDG and all blocked rows: crossing_ledger.csv.",
              "K2A computed is numerical coverage, NOT detector efficiency. No calibrated electronics."]
    (out/"summary.md").write_text("\n".join(lines)+"\n")
    print((out/"summary.md").read_text())
if __name__=="__main__":
    main()
