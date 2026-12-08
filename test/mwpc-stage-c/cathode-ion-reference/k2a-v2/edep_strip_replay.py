#!/usr/bin/env python3
"""P0c: read-only per-strip ion Q100 replay of the sealed off-grid avalanche clouds."""
import argparse,json,subprocess,time
from pathlib import Path
import numpy as np
import pandas as pd
from electron_heed_domain_scan import PL,need,sha
from full_crossing_lut2_validation import lut_paths,QCOLS,KID
from edep_k2a_low_energy import ARMS,boot
from edep_wire_diagnostic import diff_ci
SALT="edep-strip-p0c-20261208"
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    ap.add_argument("--cxx",default="c++")
    a=ap.parse_args();R=a.root.resolve();src=R/"edep_offgrid_domain_v1";wire=R/"edep_wire_diagnostic_v1";out=R/"edep_strip_replay_v1"
    need(not out.exists(),"refusing overwrite")
    t0=time.perf_counter()
    s=json.loads((src/"summary.json").read_text());p=json.loads((src/"plan.json").read_text());w=json.loads((wire/"summary.json").read_text())
    need(s["status"]=="FRESH_OFFGRID_RESPONSE_DIAGNOSTIC" and w["status"]=="WIRE_DIAGNOSTIC_NOT_NEW_VALIDATION","prior status")
    need(s["rows"]==7680 and sha(src/"plan.json")==s["plan_sha256"],"prior census/plan")
    need(sha(src/"summary.json")==w["input_sha256"][str(src/"summary.json")],"wire provenance")
    for f,h in s["hashes"].items():need(sha(src/f)==h,"source file changed "+f)
    for f,h in w["output_sha256"].items():need(sha(wire/f)==h,"wire output changed "+f)
    mh=json.loads((wire/"inspected_moments_sha256.json").read_text())
    d=pd.read_csv(src/"ledger.csv",float_precision="round_trip")
    j=pd.read_csv(src/"k2a_jobs.csv")
    old=pd.read_csv(src/"batch.csv",float_precision="round_trip").set_index("id")
    need(len(d)==7680 and d.id.is_unique and d.usable.all() and j.id.is_unique and old.index.is_unique,"input ledger")
    need(set(j.id)==set(old.index)==set(d.loc[d.n_clouds>0,"id"]),"response census")
    need(set(mh)=={"moments/"+x+".csv" for x in j.id},"moment seal census")
    for x in j.itertuples(index=False):
        f=src/"moments"/(x.id+".csv")
        need(Path(x.moments_path).resolve()==f.resolve() and sha(f)==mh[str(f.relative_to(src))],"moment hash "+x.id)
    ld,kd=lut_paths(R)
    for f in (ld/"lut.json",ld/"lut.npz",kd/"kernel.json"):need(sha(f)==p["inputs"][str(f)],"model changed")
    here=Path(__file__).resolve().parent;pl=here.parent/"primary-lut"
    driver=here/"edep_strip_replay.cc";backend=pl/"kernel_eval_anode_accum.cc";header=pl/"K2AStripEvaluatorCentral33Bounded.hh"
    out.mkdir();exe=out/"edep_strip_replay"
    cmd=[a.cxx,"-std=c++17","-O3",str(driver),str(backend),"-o",str(exe)]
    with (out/"build.log").open("w") as f:subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True)
    with (out/"compiler.txt").open("w") as f:subprocess.run([a.cxx,"--version"],stdout=f,stderr=subprocess.STDOUT,check=True)
    PL.jwrite(out/"plan.json",dict(status="FIXED_ARCHIVE_STRIP_REPLAY",compile=cmd,kernel_id=KID,dt_ns=100,window_ns=100,half_strips=5,
        inputs={str(f):sha(f) for f in (src/"summary.json",src/"plan.json",wire/"summary.json",wire/"inspected_moments_sha256.json",driver,backend,header,here.parent/"k2a-inline/K2AKernelIO.hh",here.parent/"k2a-inline/MomentAccumulator.hh",Path(__file__).resolve(),exe,ld/"lut.json",ld/"lut.npz",kd/"kernel.json")},
        scope="Reuse all existing moment files; compare same endpoint totals and status before shape analysis. Fixed synthetic strip phase, no new source or response randomness. Signed ion charge; positive charge used for descriptive centroid/width only; negative component explicitly measured. No electronics/threshold/efficiency or reconstruction performance claims."))
    with (out/"run.log").open("w") as log:
        subprocess.run([str(exe),"--kernel",str(kd),"--kernel-id",KID,"--manifest",str(src/"k2a_jobs.csv"),
            "--out",str(out/"batch.csv"),"--strips",str(out/"strips.csv")],stdout=log,stderr=subprocess.STDOUT,check=True)
    new=pd.read_csv(out/"batch.csv",float_precision="round_trip").set_index("id")
    need(new.index.is_unique and set(new.index)==set(old.index),"replay census");new=new.loc[old.index]
    for col in ("n_primaries","n_clouds","k2a_usable","k2a_status","omitted_clouds"):
        need(new[col].equals(old[col]),"replay status/census "+col)
    err={}
    for col in (*QCOLS,"Q_avalanche_fC","omitted_fC","blocked_charge_fC"):
        x=new[col].to_numpy(float);y=old[col].to_numpy(float)
        need(np.allclose(x,y,rtol=1e-11,atol=1e-9),"replay parity "+col)
        err[col]=float(np.max(np.abs(x-y)))
    q=pd.read_csv(out/"strips.csv",float_precision="round_trip")
    need(not q.duplicated(["id","plane","strip"]).any() and set(q.id).issubset(new.index) and set(q.plane).issubset({"U","V"}),"strip identity")
    need(np.isfinite(q.Q_ion_100ns_fC).all() and np.equal(q.strip,np.rint(q.strip)).all(),"finite strip charge")
    for plane in ("U","V"):
        totals=q[q.plane==plane].groupby("id").Q_ion_100ns_fC.sum().reindex(new.index,fill_value=0.)
        need(np.allclose(totals,new[f"Q_{plane}_ion_100ns_fC"],rtol=1e-11,atol=1e-9),"signed strip sum parity "+plane)
    # All original events remain in the census, including no-cloud / zero-Q cases.
    pitch=float(p["frame"]["strip_pitch_mm"])
    need(pitch==1.7 and p["frame"]["base_U"]==p["frame"]["base_V"]==0,"synthetic frame")
    rows=[]
    for (eid,plane),g in q.groupby(["id","plane"],sort=False):
        charge=g.Q_ion_100ns_fC.to_numpy(float);pos=np.maximum(charge,0);neg=float(np.maximum(-charge,0).sum());mass=float(pos.sum())
        x=g.strip.to_numpy(float)*pitch
        cen=float(np.dot(pos,x)/mass) if mass>0 else np.nan
        width=float(np.sqrt(np.dot(pos,(x-cen)**2)/mass)) if mass>0 else np.nan
        rows.append(dict(id=eid,plane=plane,signed_Q_fC=float(charge.sum()),positive_Q_fC=mass,negative_Q_fC=neg,
            centroid_mm=cen,abs_centroid_mm=abs(cen),width_mm=width,
            nonleading_fraction=float((mass-pos.max())/mass) if mass>0 else np.nan,
            central_fraction=float(pos[x==0].sum()/mass) if mass>0 else np.nan))
    base=d[["id","node","rep","arm","E_eV","geometry","wire_count","multiwire","n_clouds","birth_fC","k2a_status"]]
    b=pd.concat([base.assign(plane="U"),base.assign(plane="V")],ignore_index=True)
    t=b.merge(pd.DataFrame(rows),on=["id","plane"],how="left",validate="one_to_one")
    for col in ("signed_Q_fC","positive_Q_fC","negative_Q_fC"):t[col]=t[col].fillna(0.)
    t["has_positive_Q"]=t.positive_Q_fC.gt(0)
    need(len(t)==15360,"plane/event census")
    t.to_csv(out/"strip_event_metrics.csv",index=False)
    # Signed centroids use differences not ratios. Conditional shape metrics
    # are undefined for zero positive charge; explicitly report conditioning counts.
    metrics=("signed_Q_fC","positive_Q_fC","negative_Q_fC","centroid_mm","abs_centroid_mm","width_mm","nonleading_fraction","central_fraction")
    cmp=[]
    for (node,plane),g in t.groupby(["node","plane"]):
        x=g[g.arm==ARMS[0]];y=g[g.arm==ARMS[1]]
        need(len(x)==len(y)==256,"node arm census")
        for col in metrics:
            u=x[col].dropna().to_numpy(float);v=y[col].dropna().to_numpy(float)
            row=dict(node=int(node),E_eV=int(g.E_eV.iloc[0]),geometry=g.geometry.iloc[0],plane=plane,metric=col,n_candidate=len(u),n_heed=len(v),
                candidate_positive_events=int(x.has_positive_Q.sum()),heed_positive_events=int(y.has_positive_Q.sum()))
            if len(u) and len(v):
                row.update(candidate_mean=float(u.mean()),heed_mean=float(v.mean()),difference=float(u.mean()-v.mean()),
                    difference_ci95=diff_ci(u,v,PL.rng_for(SALT,node,plane,col)),candidate_sd=float(u.std()),heed_sd=float(v.std()))
                if col!="centroid_mm" and np.all(u>=0) and np.all(v>=0):
                    row.update(boot(u,v,PL.rng_for(SALT,"ratio",node,plane,col)))
            cmp.append(row)
    comp=pd.DataFrame(cmp);comp.to_csv(out/"comparison.csv",index=False)
    # Pooled positive charge profile, not a reconstructed strip-hit distribution.
    qt=q.merge(base[["id","node","arm","E_eV","geometry"]],on="id",validate="many_to_one")
    qt["positive_Q_fC"]=qt.Q_ion_100ns_fC.clip(lower=0)
    profile=qt.groupby(["node","E_eV","geometry","plane","arm","strip"],as_index=False).positive_Q_fC.sum()
    profile["fraction"]=profile.positive_Q_fC/profile.groupby(["node","plane","arm"]).positive_Q_fC.transform("sum").replace(0,np.nan)
    profile.to_csv(out/"pooled_profiles.csv",index=False)
    pv=profile.pivot(index=["node","E_eV","geometry","plane","strip"],columns="arm",values="fraction").fillna(0).reset_index()
    tv=[]
    for (node,plane),g in pv.groupby(["node","plane"]):
        a1=g[ARMS[0]].to_numpy();b1=g[ARMS[1]].to_numpy()
        tv.append(dict(node=int(node),E_eV=int(g.E_eV.iloc[0]),geometry=g.geometry.iloc[0],plane=plane,
            positive_profile_TV=float(.5*np.abs(a1-b1).sum()) if np.isclose(a1.sum(),1) and np.isclose(b1.sum(),1) else None))
    tv=pd.DataFrame(tv);tv.to_csv(out/"profile_tv.csv",index=False)
    PL.jwrite(out/"summary.json",dict(status="STRIP_RELEVANCE_REPLAY_NOT_DETECTOR_VALIDATION",plan_sha256=sha(out/"plan.json"),rows=len(t),strip_rows=len(q),
        max_endpoint_abs_difference_fC=err,negative_charge_total_fC=float(t.negative_Q_fC.sum()),positive_charge_total_fC=float(t.positive_Q_fC.sum()),seconds=time.perf_counter()-t0,
        outputs={f.name:sha(f) for f in out.iterdir() if f.is_file()},
        scope="Same sealed source/avalanche draws and frozen K2A, exact signed sum parity; no independent sample. Conditional positive-charge shape metrics and pooled profiles. Pointwise independent injection bootstrap, no multiplicity correction, no detector acceptance margins. Fixed strip phase and ideal interior geometry; no prompt, shaping, threshold or electronics."))
    focus=comp[comp.metric.isin(["centroid_mm","abs_centroid_mm","width_mm","nonleading_fraction"])]
    print("Endpoint parity max absolute errors fC",err)
    print("Negative/positive charge totals fC",t.negative_Q_fC.sum(),t.positive_Q_fC.sum())
    print("Shape metrics (conditional on positive charge)")
    print(focus[["E_eV","geometry","plane","metric","n_candidate","n_heed","candidate_mean","heed_mean","difference","difference_ci95"]].to_string(index=False))
    print("\nPooled positive strip-profile TV")
    print(tv.to_string(index=False))
    print("REPORT",out/"summary.json")
if __name__=="__main__":main()
