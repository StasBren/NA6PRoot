#!/usr/bin/env python3
"""NA60+ direct-to-MWPC slow-hadron/ion stress smoke (Geant4 AND TrackHeed).

The installed Geant4 MWPC gun uses actual chamber materials and FTFP_BERT;
the independent TrackHeed source uses the 2100V 3mm-wire-pitch Ar/CO2 gas.
Their results are different CONDITIONAL tests, not event-by-event matching:
Geant4 can stop a hadron in FR4 before gas; Heed is deliberately seeded
inside gas and thus probes the worst-case primary ionisation.

NO muon-trained empirical primary LUT is applied to p/d/alpha tracks.
NO ion avalanche, numerical-weighting S0, K2A, VMM3a, absorber-survival
rate or detector-occupancy calculation is represented by this pilot.
No already frozen 2100 V muon or K2A file is read or written.
"""
from __future__ import annotations
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import time

CASES=[
 # name, Geant4 PDG, Garfield TrackHeed name, MOMENTUM (total GeV/c)
 ("muon_control_3p0",13,"mu-",3.0),
 ("pi_plus_0p15",211,"pi+",0.15),
 ("pi_plus_0p50",211,"pi+",0.50),
 ("kaon_plus_0p20",321,"K+",0.20),
 ("kaon_plus_0p60",321,"K+",0.60),
 ("proton_0p15",2212,"p",0.15),
 ("proton_0p35",2212,"p",0.35),
 ("proton_1p00",2212,"p",1.00),
 ("antiproton_0p40",-2212,"pbar",0.40),
 ("deuteron_0p30",1000010020,"d",0.30),
 ("deuteron_1p00",1000010020,"d",1.00),
 ("alpha_0p30",1000020040,"alpha",0.30),
 ("alpha_1p00",1000020040,"alpha",1.00),
]
# Total p, NOT momentum per nucleon. Negative ions intentionally not included.

def need(v,msg):
    if not v:raise RuntimeError(msg)

def digest(path):
    h=hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda:f.read(1<<20),b""):
            h.update(chunk)
    return h.hexdigest()

def jsonwrite(path,data):
    p=Path(path)
    p.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")

def readkv(p):
    out={}
    for line in p.read_text().splitlines():
        if "=" in line:
            key,val=line.split("=",1);out[key]=val
    return out

def read_tracks(p):
    with p.open(newline="") as f: data=list(csv.DictReader(f))
    need(data,"Empty true-Heed primary ionisation track file")
    electrons=[int(r["electrons"]) for r in data]
    clusters=[int(r["clusters"]) for r in data]
    max_cluster=max(int(r["max_cluster_electrons"]) for r in data)
    return {"tracks":len(data),"mean_conduction_electrons_per_full_track":
            sum(electrons)/len(electrons),
            "maximum_conduction_electrons":max(electrons),
            "mean_clusters":sum(clusters)/len(clusters),
            "max_cluster_electrons":max_cluster,
            "mean_heed_energy_transfer_eV":
            sum(float(r["total_dE_eV"]) for r in data)/len(data)}

def plan(root):
    need(not root.exists(),"No overwrite: stress run/plan already exists "+str(root))
    root.mkdir(parents=True)
    j={"scope":"Geant4 FTFP_BERT isolated real materials + independent 2100V ArCO2 TrackHeed direct gas source",
       "status":"PLANNED_NOT_RUN",
       "cases":[{"name":name,"pdg":pdg,"heed_particle":particle,
                 "total_momentum_GeV_c":p} for name,pdg,particle,p in CASES],
       "geant_events_per_case":8,"heed_tracks_per_case":3,
       "heed_2100V_3mm_wire_pitch_and_3plus3mm_gas_gap":True,
       "anode_diameter_um":30,"no_observed_absorber_background_rate":True,
       "not_end_to_end_K2A":True,"no_electronics":True,
       "outputs_not_in_frozen_977_or_10000_muon_space":True}
    jsonwrite(root/"plan.json",j)
    print("PASS planned 13 distinct charged-track stress configurations:",root)
    for x in j["cases"]:print(x["name"],x["pdg"],x["heed_particle"],x["total_momentum_GeV_c"])

def run_case(root,item,env,geant,heed,maxtime):
    name=item["name"]
    c=root/"cases"/name
    c.mkdir(parents=True,exist_ok=False)
    geant_cmd=[str(geant),str(c/"geant"),"8",str(item["total_momentum_GeV_c"]),
               str(item["pdg"]),str(2026120300+CASES.index((
                   name,item["pdg"],item["heed_particle"],item["total_momentum_GeV_c"]))) ]
    heed_prefix=c/"heed"
    heed_cmd=[str(heed),
        "--particle",item["heed_particle"],
        "--momentum-gev",str(item["total_momentum_GeV_c"]),
        "--tracks","3","--seed",str(2026120500+CASES.index((
            name,item["pdg"],item["heed_particle"],item["total_momentum_GeV_c"]))),
        "--pitch-mm","3","--gap-minus-mm","3","--gap-plus-mm","3",
        "--hv","2100","--u0-mm","0.3","--wire-diam-um","30",
        "--max-clusters","30000","--output-prefix",str(heed_prefix)]
    results={"name":name,"momentum_GeV_c":item["total_momentum_GeV_c"],
             "pdg":item["pdg"],"heed_particle":item["heed_particle"],
             "Geant4":"NOT_RUN","Heed":"NOT_RUN",
             "not_K2A_simulation":True}
    for label,cmd in (("Geant4",geant_cmd),("Heed",heed_cmd)):
        log=c/(label.lower()+".log")
        start=time.monotonic()
        with log.open("w") as f:
            f.write("Command: "+repr(cmd)+"\n");f.flush()
            try:
                proc=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,
                                    env=env,timeout=maxtime,check=False)
                rc=proc.returncode
            except subprocess.TimeoutExpired:
                rc=124
        results[label]="PASS" if rc==0 else "FAILED"
        results[label+"_return_code"]=rc
        results[label+"_elapsed_s"]=time.monotonic()-start
        results[label+"_log"]=str(log)
        if rc==0:
            if label=="Geant4":
                summary=c/"geant/summary.txt"
                need(summary.is_file(),"No Geant4 detector transport summary")
                j=readkv(summary)
                results["geant_gas_entry_fraction"]=float(j["primary_enter_gas_fraction"])
                results["geant_total_gas_edep_keV"]=float(j["total_energy_deposit_keV"])
                results["geant_total_gas_steps"]=int(j["total_gas_steps"])
            else:
                data=read_tracks(c/"heed_tracks.csv")
                results.update({"heed_"+k:v for k,v in data.items()})
        jsonwrite(c/"status.json",results)
    return results

def execute(root,geant,heed,maxtime):
    p=root/"plan.json"
    need(p.is_file(),"Run PLAN first")
    frozen=json.loads(p.read_text())
    need(frozen["status"]=="PLANNED_NOT_RUN" and
         not (root/"status.json").exists() and not (root/"cases").exists(),
         "Pilot already started, do not overwrite")
    geant=geant.resolve();heed=heed.resolve()
    need(geant.is_file() and os.access(geant,os.X_OK),"Missing runnable built Geant4 hadron MWPC gun")
    need(heed.is_file() and os.access(heed,os.X_OK),"Missing runnable built Garfield++ hadron TrackHeed target")
    need(30<=maxtime<=600,"Per-generator safety timeout must be 30..600 seconds")
    (root/"cases").mkdir()
    env=dict(os.environ)
    status={"status":"RUNNING","pinned_binaries":{
        str(geant):digest(geant),str(heed):digest(heed)},"cases":[]}
    jsonwrite(root/"status.json",status)
    for item in frozen["cases"]:
        print("RUN",item["name"],"pGeV",item["total_momentum_GeV_c"],flush=True)
        try:rs=run_case(root,item,env,geant,heed,maxtime)
        except Exception as exc:
            rs={"name":item["name"],"Geant4":"ERROR","Heed":"ERROR",
                "error":str(exc),"not_K2A_simulation":True}
        status["cases"].append(rs)
        jsonwrite(root/"status.json",status)
    status["status"]="FINISHED_MAY_HAVE_PARTICLE_FAILURES"
    jsonwrite(root/"status.json",status)
    csvpath=root/"results.csv"
    cols=["name","momentum_GeV_c","pdg","heed_particle",
          "Geant4","geant_gas_entry_fraction","geant_total_gas_edep_keV",
          "geant_total_gas_steps","Heed","heed_mean_conduction_electrons_per_full_track",
          "heed_mean_clusters","heed_maximum_conduction_electrons",
          "heed_max_cluster_electrons","error"]
    with csvpath.open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=cols,extrasaction="ignore")
        w.writeheader();w.writerows(status["cases"])
    lines=["# Direct slow charged-particle gas-entry and primary-Heed stress",
           "",
           "**This is NOT a full NA60+ hadron-background prediction or K2A ion waveform test.**",
           "Geant4 isolated prototype with real chamber materials (conditional gun)",
           "versus separate direct-gas Garfield TrackHeed ionisation source.",
           "","| Particle scenario | Geant4 primary gas entry fraction | Geant4 gas Edep [keV] (sum of 8 shots) | Heed mean conduction electrons per injected track | Heed max electrons/cluster | Status |",
           "|---|---:|---:|---:|---:|---|"]
    for r in status["cases"]:
        show=lambda key:("%0.6g"%r[key] if key in r else "UNAVAILABLE")
        lines.append("| "+r["name"]+" | "+show("geant_gas_entry_fraction")+" | "+
                     show("geant_total_gas_edep_keV")+" | "+
                     show("heed_mean_conduction_electrons_per_full_track")+" | "+
                     show("heed_max_cluster_electrons")+" | "+
                     r["Geant4"]+"/"+r["Heed"]+" |")
    lines+=["","No one-to-one correspondence of Geant4 gas steps to Heed tracks is claimed.",
            "A low-momentum hadron may stop in the chamber wall; direct-in-gas Heed deliberately bypasses that stopping.",
            "These signals are not avalanche ion-birth moments. Do not feed them to K2A or the muon-trained primary LUT.",
            "For detector rates, run the already-existing full PbPb generator and transport through upstream absorbers.",
            "Any failed Geant4 ion PDG must be fixed/registered explicitly before claiming heavy-ion transport."]
    (root/"summary.md").write_text("\n".join(lines)+"\n")
    print((root/"summary.md").read_text())

def status(root):
    p=root/"status.json"
    if not p.is_file():
        print("PLAN ONLY",root/"plan.json");return
    d=json.loads(p.read_text())
    print(d["status"],"completed attempted",len(d["cases"]),"/13")
    print("RESULT",root/"summary.md")
    for c in d["cases"]:print(c["name"],c["Geant4"],c["Heed"])

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=("plan","run","status"))
    p.add_argument("--tag",default="v1")
    p.add_argument("--root",type=Path)
    p.add_argument("--geant-bin",type=Path)
    p.add_argument("--heed-bin",type=Path)
    p.add_argument("--max-generator-seconds",type=int,default=300)
    a=p.parse_args()
    need(a.tag.startswith("v") and a.tag[1:].isdigit(),"Use version tags v1/v2 ...")
    root=a.root or Path.home()/"na6p/primary_lut_2100_runs"/("k2a_v2b_hadron_stress_"+a.tag)
    if a.mode=="plan":plan(root)
    elif a.mode=="status":status(root)
    else:
        need(a.geant_bin is not None and a.heed_bin is not None,
             "RUN requires compiled --geant-bin and --heed-bin; do not run unverified source")
        execute(root,a.geant_bin,a.heed_bin,a.max_generator_seconds)

if __name__=="__main__":
    try:main()
    except Exception as ex:
        print("HADRON STRESS ERROR:",ex,file=sys.stderr)
        sys.exit(2)
