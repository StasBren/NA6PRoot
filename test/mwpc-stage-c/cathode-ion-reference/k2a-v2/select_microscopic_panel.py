#!/usr/bin/env python3
"""Freeze an independent native-crossing validation panel, with separate
random ordinary and deliberately selected extreme strata. No avalanche simulation.
Keep original source identities, never treat missing response as zero.
"""
import argparse,hashlib,json,math,sys,csv
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"primary-lut"))
import fast10k_prepare as F

def need(ok,msg):
    if not ok:raise RuntimeError(msg)
def sha(p):
    return F.sha(p)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    p.add_argument("--tag",default="v1")
    p.add_argument("--seed",type=int,default=202612039)
    p.add_argument("--heed-repeats",type=int,default=20)
    a=p.parse_args();R=a.root.resolve()
    need(1<=a.heed_repeats<=100,"bad repeat count")
    native=R/"mixed_crossings_100000_v1/crossings.csv"
    src=R/"mixed_fast_crossings_100000_v1"
    out=R/("mixed_microscopic_panel_"+a.tag)
    need(not out.exists(),"refusing overwrite")
    summary=json.loads((src/"summary.json").read_text())
    need(sha(native)==summary["source_sha256"]=="0436d081b1ec50106fee919d7304d9806300bd328dcbcaa26e9d222846824292","native hash mismatch")
    x=pd.read_csv(src/"crossing_ledger.csv",float_precision="round_trip")
    n=pd.read_csv(native,float_precision="round_trip")
    keys=["event","hit_index","track_id","det_id","station","pdg"]
    need(len(x)==len(n)==93158 and x.id.is_unique and np.array_equal(x[keys].to_numpy(),n[keys].to_numpy()),"native census/identity")
    need(x.status.value_counts().to_dict()==summary["statuses"],"status census")
    need(summary["common_accepted"]==74141 and summary["old_accepted"]==74141 and summary["bounded_accepted"]==21,"unexpected fresh benchmark")
    x["p_in_MeV"]=1000*np.linalg.norm(n[["pu_in_GeV","pv_in_GeV","pw_in_GeV"]].to_numpy(),axis=1)
    x["p_out_MeV"]=1000*np.linalg.norm(n[["pu_out_GeV","pv_out_GeV","pw_out_GeV"]].to_numpy(),axis=1)
    x["angle_change_deg"]=np.hypot(x.delta_theta_u_deg,x.delta_theta_w_deg)
    x["common"]=(x.status=="K2A_COMPUTED")&(x.old_k2a_usable.astype(str).str.lower()=="true")
    for plane in ("U","V"):
        q=f"Q_{plane}_ion_100ns_fC"
        x[plane+"_abs_delta_fC"]=(x[q]-x["old_"+q]).abs()
    x["max_abs_delta_fC"]=x[["U_abs_delta_fC","V_abs_delta_fC"]].max(axis=1)
    denom=x[["old_Q_U_ion_100ns_fC","old_Q_V_ion_100ns_fC"]].abs().max(axis=1)
    x["max_delta_over_old_plane_peak"]=x.max_abs_delta_fC/denom.where(denom>0)
    rng=np.random.default_rng(a.seed)
    selected={};ordinary_tracks=set()
    # Balanced species/station selection from common accepted, strict jobs.
    # Equal species quotas are NOT population weights.
    good=x[x.common & (x.omitted_fC.fillna(0)==0)]
    def ordinary(pdg,quota):
        g=good[good.pdg==pdg]
        queues={int(st):list(rng.permutation(rows.index.to_numpy())) for st,rows in g.groupby("station")}
        count=0
        while count<quota and any(queues.values()):
            for st in sorted(queues):
                while queues[st]:
                    i=int(queues[st].pop())
                    key=(int(x.at[i,"event"]),int(x.at[i,"track_id"]))
                    if key in ordinary_tracks:continue
                    ordinary_tracks.add(key);selected[i]=["ordinary_balanced_random"];count+=1;break
                if count>=quota:break
        print("ordinary",pdg,count,"/",quota,flush=True)
    for pdg in (13,-13,11,-11,211,-211,321,-321,2212):ordinary(pdg,16)
    ordinary(1000010020,4);ordinary(1000020040,1)
    ordinary_ids=list(selected)
    def add(g,label,count,metric=None,ascending=False):
        if metric:
            g=g[g[metric].notna() & np.isfinite(g[metric])].sort_values([metric,"id"],ascending=[ascending,True])
        else:g=g.loc[rng.permutation(g.index.to_numpy())]
        for i in g.index[:count]:
            selected.setdefault(int(i),[]).append(label)
    common=x[x.common]
    accepted=x[x.status=="K2A_COMPUTED"]
    add(common,"max_U_Q100_difference",4,"U_abs_delta_fC")
    add(common,"max_V_Q100_difference",4,"V_abs_delta_fC")
    add(common,"max_normalized_Q100_difference",4,"max_delta_over_old_plane_peak")
    add(accepted,"high_birth_charge",5,"birth_fC")
    add(accepted,"low_nonzero_birth_charge",3,"birth_fC",True)
    add(accepted,"long_chord",4,"path_mm")
    add(accepted[accepted.pdg.abs()==11],"large_electron_deflection",4,"angle_change_deg")
    add(accepted[~accepted.common],"new_only_recovered",5,"path_mm")
    add(accepted[accepted.omitted_fC.fillna(0)>0],"bounded_radial_omission",4,"omitted_fC")
    add(x[x.status=="K2A_BLOCKED_DOMAIN"],"K2A_domain_refusal_long",4,"path_mm")
    add(x[x.status=="K2A_BLOCKED_DOMAIN"],"K2A_domain_refusal_random",4)
    for pdg in (11,-11):
        add(x[(x.status=="OUTSIDE_HEED_SOURCE_DOMAIN")&(x.pdg==pdg)],"low_momentum_source_refusal",3)
    add(x[x.status=="GEOMETRY_BLOCKED"],"geometry_refusal_short",4,"path_mm",True)
    add(x[x.status=="GEOMETRY_BLOCKED"],"geometry_refusal_long",3,"path_mm")
    add(x[x.status=="NO_PRIMARY_ELECTRONS"],"no_primary_control",2)
    add(x[x.status=="NO_AVALANCHE_CLOUDS"],"no_avalanche_control",2)
    add(x[x.status=="UNSUPPORTED_PDG"],"unsupported_species_audit",7)
    jobs=pd.read_csv(src/"k2a_jobs.csv").set_index("id")
    need(jobs.index.is_unique and len(jobs)==76427,"moment jobs census")
    supported={13,-13,11,-11,211,-211,321,-321,2212,-2212,1000010020,1000020040}
    records=[];heed=[];refindex=[]
    cols=["id","pdg","p_GeV","u0","v0","w0","u1","v1","w1","seed"]
    for i,labels in selected.items():
        row=x.loc[i];rr=n.loc[i].to_dict();ident=row.id;pdg=int(row.pdg)
        z={**rr,**{"fast_"+k:v for k,v in row.to_dict().items() if k not in keys}}
        z["panel_id"]=ident;z["selection_reasons"]="|".join(labels)
        z["ordinary_random"]=i in ordinary_ids
        z["moments_path"]="";z["moments_sha256"]=""
        if ident in jobs.index:
            mp=Path(jobs.loc[ident,"moments_path"])
            need(mp.is_file() and mp.resolve().is_relative_to(src.resolve()),"missing/foreign moments")
            z["moments_path"]=str(mp);z["moments_sha256"]=sha(mp)
        z["reference_status"]="NATIVE_STEPS_OR_SPECIES_MODEL_REQUIRED"
        if pdg in supported:
            try:
                mom=float(row.p_in_MeV)/1000
                p0,p1,frame,_=F.geometry(dict(rr,pdg=13,momentum_GeV=mom))
                # Same guard as the current native-chord source, except muons
                # use independent true Heed instead of the empirical source.
                need(mom>=(.001 if abs(pdg)==11 else .03),"momentum guard")
                need(max(abs(p0[1]),abs(p1[1]))<=3.00001,"gas plane guard")
            except Exception as e:z["reference_reason"]=str(e)
            else:
                z["reference_status"]="CHORD_HEED_CANDIDATE"
                z["reference_reason"]=""
                for k,v in frame.items():z["frame_"+k]=v
                for rep in range(a.heed_repeats):
                    ref=f"{ident}_r{rep:03d}"
                    seed=1+int(hashlib.sha256(f"{a.seed}|{ref}|independent_heed".encode()).hexdigest()[:12],16)%2000000000
                    heed.append(dict(zip(cols,(ref,pdg,mom,*p0,*p1,seed))))
                    refindex.append(dict(id=ref,panel_id=ident,replicate=rep,seed=seed,pdg=pdg))
        records.append(z)
    out.mkdir()
    pd.DataFrame(records).to_csv(out/"panel.csv",index=False)
    pd.DataFrame(heed,columns=cols).to_csv(out/"heed_reference_jobs.csv",index=False)
    pd.DataFrame(refindex).to_csv(out/"heed_reference_index.csv",index=False)
    report=dict(status="PANEL_SELECTED_NOT_SIMULATED",seed=a.seed,heed_repeats=a.heed_repeats,
        native_crossings=93158,panel_size=len(records),ordinary_random=len(ordinary_ids),
        other_selected=len(records)-len(ordinary_ids),
        reference_status=dict(Counter(z["reference_status"] for z in records)),
        selection_counts=dict(Counter(label for labels in selected.values() for label in labels)),
        pdg=dict(Counter(str(z["pdg"]) for z in records)),heed_jobs=len(heed),
        scope="balanced random ordinary crossings plus deliberately selected extremes; not a population-weighted efficiency estimate; chord source not valid for all native paths",
        sha256={str(f):sha(f) for f in (native,src/"crossing_ledger.csv",src/"summary.json",src/"k2a_jobs.csv",out/"panel.csv",out/"heed_reference_jobs.csv",out/"heed_reference_index.csv")})
    (out/"summary.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report,indent=2))
if __name__=="__main__":main()
