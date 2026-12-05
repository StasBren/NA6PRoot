#!/usr/bin/env python3
"""Prepare fresh native hadron holdout, no response-based selection.
Reuse historical traced scan runner (generic run/report despite its muon name).
One crossing per distinct unused track. Quotas are caps, not forced census.
"""
import argparse,hashlib,json,sys
from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"primary-lut"))
import primary_lut as PL
import fast10k_prepare as F
from muon_joint_source import frozen
from hadron_joint_source import load_heavy
from hadron_heed_calibration import SPECIES,COLS

CAP={2212:64,211:32,-211:32,321:24,-321:16,1000010020:12,-2212:12,1000020040:12}
EDGES=np.array([.5,1.,2.,4.5,12.,25.,100.,250.])
REPEATS=30
def need(ok,msg):
    if not ok:raise RuntimeError(msg)
def sha(p):return PL.sha256(p)
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    a=ap.parse_args();R=a.root.resolve()
    # Existing runner selects the directory by tag; no changes to it.
    d=R/"muon_ionization_calibration_hadron_native_v1"
    need(not d.exists(),"refusing overwrite")
    ld=frozen(R);load_heavy(R,PL.LUT(ld,"cell").ion)
    manifest=R/"hadron_joint_source_v1/manifest.json"
    native=R/"mixed_crossings_100000_v1/crossings.csv"
    need(sha(native)=="0436d081b1ec50106fee919d7304d9806300bd328dcbcaa26e9d222846824292","native hash")
    prior=R/"mixed_microscopic_panel_v1/panel.csv"
    need(sha(prior)==json.loads((prior.parent/"summary.json").read_text())["sha256"][str(prior)],"prior panel hash")
    seen=set()
    for f in (prior,R/"muon_ionization_calibration_native_v1/panel.csv",R/"muon_ionization_calibration_joint_v1/panel.csv"):
        p=pd.read_csv(f);seen.update(zip(p.event.astype(int),p.track_id.astype(int)))
    n=pd.read_csv(native,float_precision="round_trip");need(len(n)==93158,"native census")
    rng=PL.rng_for("hadron-native-holdout",202612055)
    cand=[];rejected=Counter()
    for i,z in n[n.pdg.isin(SPECIES)].iterrows():
        pdg=int(z.pdg);key=(int(z.event),int(z.track_id))
        if key in seen:rejected["PRIOR_PANEL_TRACK"]+=1;continue
        p=float(np.linalg.norm(z[["pu_in_GeV","pv_in_GeV","pw_in_GeV"]].to_numpy(float)))
        bg=p/SPECIES[pdg][1]
        if not .5<=bg<=250.:rejected["OUTSIDE_RATE_DOMAIN"]+=1;continue
        try:
            p0,p1,frame,_=F.geometry(dict(z.to_dict(),pdg=13,momentum_GeV=p))
            L=float(np.linalg.norm(p1-p0));delta=(p1-p0)/L
            need(p>=.03 and max(abs(p0[1]),abs(p1[1]))<=3.00001 and abs(.1*p0[1]+min(1e-4,.01*L)*delta[1])<.3,"Heed guard")
        except Exception:
            rejected["GEOMETRY_OR_HEED_ENTRY"]+=1;continue
        b=int(np.clip(np.searchsorted(EDGES,bg,side="right")-1,0,len(EDGES)-2))
        cat="SHORT" if L<5.9 else "LONG" if L>12. else "ORDINARY_LENGTH"
        cand.append(dict(panel_id=f"crossing_{i:08d}",event=key[0],track_id=key[1],hit_index=int(z.hit_index),
            station=int(z.station),det_id=int(z.det_id),pdg=pdg,p_GeV=p,bg=bg,bg_bin=b,path_mm=L,length_class=cat,
            native_path_mm=float(z.path_length_mm),edep_eV=float(z.edep_eV),**dict(zip(COLS[3:9],[*p0,*p1])),**frame))
    c=pd.DataFrame(cand);need(len(c)>0,"no eligible native hadrons")
    picked=[]
    # Round robin over momentum bins; choose randomly within station and
    # length strata. Rare bins/length strata first, no response-based cuts.
    for pdg,cap in CAP.items():
        g=c[c.pdg==pdg]
        queues={}
        for b,h in g.groupby("bg_bin"):
            q={k:list(rng.permutation(v.index.to_numpy())) for k,v in h.groupby(["length_class","station"])}
            queues[b]=q
        count=0
        order=sorted(queues,key=lambda b:sum(len(v) for v in queues[b].values()))
        while count<cap:
            added=False
            for b in order:
                q=queues[b]
                for k in sorted(q,key=lambda k:(len(q[k]),k)):
                    while q[k]:
                        i=int(q[k].pop());z=c.loc[i];key=(int(z.event),int(z.track_id))
                        if key in seen:continue
                        seen.add(key);picked.append(i);count+=1;added=True;break
                    else:continue
                    break
                if count==cap:break
            if not added:break
    panel=c.loc[picked].sort_values(["pdg","bg_bin","panel_id"]).reset_index(drop=True)
    need(len(panel)>0 and not panel.duplicated(["event","track_id"]).any(),"panel selection")
    used=set()
    paths=[R/"mixed_microscopic_panel_v1/heed_reference_jobs.csv",
           R/"hadron_heed_domain_scan_v1/jobs.csv",R/"hadron_heed_calibration_v1/jobs.csv"]
    paths += [R/("muon_ionization_calibration_"+t)/"jobs.csv" for t in ("v1","offgrid_v1","native_v1","joint_v1")]
    for f in paths:used.update(pd.read_csv(f,usecols=["seed"]).seed.astype(int))
    jobs=[];idx=[]
    for z in panel.itertuples(index=False):
        for rep in range(REPEATS):
            ident=f"hadron_{z.panel_id}_r{rep:03d}"
            seed=1+int(hashlib.sha256(("hadron-native-20261205|"+ident).encode()).hexdigest()[:12],16)%2000000000
            while seed in used:seed=seed%2000000000+1
            used.add(seed)
            jobs.append(dict(zip(COLS,(ident,z.pdg,z.p_GeV,z.u0,z.v0,z.w0,z.u1,z.v1,z.w1,seed))))
            idx.append(dict(id=ident,bg=z.bg,cohort=z.panel_id,replicate=rep,path_mm=z.path_mm))
    d.mkdir();panel.to_csv(d/"panel.csv",index=False,float_format="%.17g")
    pd.DataFrame(jobs).sample(frac=1,random_state=202612055).to_csv(d/"jobs.csv",index=False,float_format="%.17g")
    pd.DataFrame(idx).to_csv(d/"index.csv",index=False,float_format="%.17g")
    plan=dict(status="HADRON_NATIVE_TEST_PLANNED",jobs=len(jobs),crossings=len(panel),repeats=REPEATS,
        heavy_sha256=sha(manifest),native_sha256=sha(native),prior_panel_sha256=sha(prior),
        frozen_ionization_sha256=sha(ld/"ionization.npz"),jobs_sha256=sha(d/"jobs.csv"),index_sha256=sha(d/"index.csv"),panel_sha256=sha(d/"panel.csv"),
        bg_edges=EDGES.tolist(),eligible_crossings=len(c),rejections=dict(rejected),caps=CAP,
        selected_by_pdg=panel.pdg.value_counts().sort_index().to_dict(),
        selected_by_length=panel.length_class.value_counts().to_dict(),native_events=int(panel.event.nunique()),
        scope="Fresh distinct tracks from same 147-event native bank, excludes previous panels. Stratified caps, rare species/bins may be underfilled. No selection on K2A success or avalanche charge. No alpha/pbar native holdout if none eligible. All species use nominal mass for beta-gamma. No physical simulation yet.")
    PL.jwrite(d/"plan.json",plan);print((d/"plan.json").read_text())
if __name__=="__main__":main()
