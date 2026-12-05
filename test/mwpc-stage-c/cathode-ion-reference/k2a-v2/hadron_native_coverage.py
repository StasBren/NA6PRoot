#!/usr/bin/env python3
"""Read-only native hadron kinematic census and discrete Heed pilot coverage.
No new simulation, calibration, or production thresholds. Never interpret
warning-free pilot nodes as a proven continuous physical validity domain.
"""
import argparse,json,sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"primary-lut"))
import primary_lut as PL
import fast10k_prepare as F
from hadron_heed_domain_scan import SPECIES,BG

def need(ok,msg):
    if not ok:raise RuntimeError(msg)
def sha(p):return PL.sha256(p)
KEY=["event","hit_index","track_id","det_id","station","pdg"]
EDGES=[0,.15,.25,.35,.5,.65,.85,1,1.5,2,3,4.5,6,12,25,50,100,250,np.inf]
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    ap.add_argument("--tag",default="v1")
    a=ap.parse_args();R=a.root.resolve();out=R/("hadron_native_coverage_"+a.tag)
    need(not out.exists(),"refusing overwrite")
    bank=R/"mixed_crossings_100000_v1";resp=R/"mixed_fast_crossings_100000_v1"
    pilot=R/"hadron_heed_domain_scan_v1"
    native=bank/"crossings.csv";ledger=resp/"crossing_ledger.csv"
    summary=json.loads((bank/"transport_summary.json").read_text())
    need(sha(native)==summary["crossings_sha256"]=="0436d081b1ec50106fee919d7304d9806300bd328dcbcaa26e9d222846824292","native hash")
    n=pd.read_csv(native,float_precision="round_trip");l=pd.read_csv(ledger,float_precision="round_trip")
    need(len(n)==len(l)==93158 and l.id.is_unique,"native ledger census")
    need(np.array_equal(n[KEY].to_numpy(),l[KEY].to_numpy()),"native ledger identity")
    need(list(l.id)==[f"crossing_{i:08d}" for i in range(len(n))],"ledger ordering")
    rs=json.loads((resp/"summary.json").read_text())
    need(l.status.value_counts().to_dict()==rs["statuses"],"response census")
    plan=json.loads((pilot/"plan.json").read_text());run=json.loads((pilot/"heed/run.json").read_text())
    for f,k in (("jobs.csv","jobs_sha256"),("index.csv","index_sha256")):
        need(sha(pilot/f)==plan[k],"pilot plan changed")
    for f,h in run["sha256"].items():need(sha(pilot/"heed"/f)==h,"pilot raw changed")
    ps=json.loads((pilot/"audit/summary.json").read_text())
    need(ps["status"]=="HADRON_DOMAIN_RECONNAISSANCE_NOT_CALIBRATED" and ps["jobs"]==3264 and ps["clean_jobs"]==2688 and ps["warning_jobs"]==528,"pilot census")
    need(ps["unattributed_warning_lines"]==0 and ps["unattributed_other_lines"]==0,"unattributed pilot diagnostics")
    nodes=pd.DataFrame(ps["cohorts"])
    need(len(nodes)==272 and not nodes.duplicated(["pdg","bg","cohort"]).any(),"pilot nodes")
    clean=nodes.groupby(["pdg","bg"]).node_status.apply(lambda x:len(x)==2 and (x=="ALL_CLEAN_PILOT_ONLY").all())
    for pdg in SPECIES:
        need(all(bool(clean.loc[pdg,b])==(b>=.5) for b in BG),"pilot pattern changed")
    # Compare pilot rates against the independent muon training curve at
    # exactly shared nodes. Pool counts/exposure across the two geometries,
    # not unweighted averages of their estimated rates.
    mu=R/"muon_ionization_calibration_v1"
    mplan=json.loads((mu/"plan.json").read_text())
    mrun=json.loads((mu/"heed/run.json").read_text())
    for f,k in (("jobs.csv","jobs_sha256"),("index.csv","index_sha256")):
        need(sha(mu/f)==mplan[k],"muon plan changed")
    for f,h in mrun["sha256"].items():need(sha(mu/"heed"/f)==h,"muon raw changed")
    ms=json.loads((mu/"audit/summary.json").read_text())
    need(ms["jobs"]==17000 and ms["clean_jobs"]==17000,"muon calibration census")
    q=pd.DataFrame(ms["cohorts"])
    q=q[q.cohort=="TRAIN_NORMAL"].set_index("bg")
    need(len(q)==17 and q.index.is_unique,"muon training nodes")
    ratios=[]
    for (pdg,b),g in nodes[nodes.node_status=="ALL_CLEAN_PILOT_ONLY"].groupby(["pdg","bg"]):
        if b not in q.index:continue
        need(len(g)==2 and (g.clean_jobs==12).all(),"pilot exposure")
        charge2=4 if pdg==1000020040 else 1
        exposure=float((g.clean_jobs*g.path_mm).sum())
        count=int(g.clusters.sum());rate=count/exposure
        mr=float(q.loc[b,"lambda_per_mm"])
        # Independent-track SEM, propagated from two cohort-specific rate SEMs.
        w=(g.clean_jobs*g.path_mm).to_numpy(float)/exposure
        sem=float(np.sqrt(np.sum((w*g.lambda_sem.to_numpy(float))**2)))
        ratio=rate/(charge2*mr)
        rsem=ratio*np.hypot(sem/rate,float(q.loc[b,"lambda_sem"])/mr)
        ratios.append(dict(pdg=int(pdg),bg=float(b),charge_squared=charge2,pilot_clusters=count,
           exposure_mm=exposure,rate_per_mm=rate,rate_sem=sem,muon_rate_per_mm=mr,
           ratio_to_z2_muon=ratio,ratio_sem=rsem))
    ratio_table=pd.DataFrame(ratios)
    # Compute native p and kinetic energies even for prior source failures.
    # For small p use T=p^2/(sqrt(m^2+p^2)+m) to avoid cancellation.
    rows=[]
    for i,z in n[n.pdg.isin(SPECIES)].iterrows():
        pdg=int(z.pdg);name,m=SPECIES[pdg]
        p0=z[["pu_in_GeV","pv_in_GeV","pw_in_GeV"]].to_numpy(float)
        p1=z[["pu_out_GeV","pv_out_GeV","pw_out_GeV"]].to_numpy(float)
        a0=float(np.linalg.norm(p0));a1=float(np.linalg.norm(p1));bg=a0/m
        T0=a0*a0/(np.hypot(m,a0)+m);T1=a1*a1/(np.hypot(m,a1)+m)
        dx=z[["u_out_mm","v_out_mm","w_out_mm"]].to_numpy(float)-z[["u_in_mm","v_in_mm","w_in_mm"]].to_numpy(float)
        L=float(np.linalg.norm(dx));path=float(z.path_length_mm);edep=float(z.edep_eV)
        need(np.isfinite([a0,a1,bg,T0,T1,L,path,edep]).all() and min(path,edep)>=0,"invalid native kinematics")
        def angle(a,b):
            na=np.linalg.norm(a);nb=np.linalg.norm(b)
            return float(np.degrees(np.arctan2(np.linalg.norm(np.cross(a,b)),np.dot(a,b)))) if na>0 and nb>0 else None
        turn=angle(p0,p1);entry=angle(p0,dx)
        frac=(T0-T1)/T0 if T0>0 else None
        geom="READY";heed="READY";reason=""
        try:
            x,y,_,_=F.geometry(dict(z.to_dict(),pdg=13,momentum_GeV=a0))
        except Exception as e:
            geom="BLOCKED";heed="NOT_CHECKED";reason=str(e)
        else:
            # Replicate actual traced binary source guards in cm, including margin.
            x=.1*x;y=.1*y;d=y-x;lc=float(np.linalg.norm(d))
            if not(a0>=.03 and .005<lc<10. and max(abs(x[1]),abs(y[1]))<=.300001):
                heed="OUTSIDE_HEED_SOURCE_DOMAIN"
            elif abs(x[1]+min(1.e-4,lc*.1)*d[1]/lc)>=.3:
                heed="ENTRY_NOT_INSIDE_GAS"
        band="BELOW_EXPLORED_CLEAN_RANGE" if bg<.5 else "ABOVE_EXPLORED_CLEAN_RANGE" if bg>250 else "WITHIN_EXPLORED_CLEAN_RANGE"
        # These are sensitivity flags, not validated physical cuts.
        rows.append(dict(id=l.id.iat[i],**{k:int(z[k]) for k in KEY},species=name,
             p_in_GeV=a0,p_out_GeV=a1,bg_in=bg,bg_out=a1/m,
             kinetic_in_GeV=T0,kinetic_out_GeV=T1,kinetic_loss_fraction=frac,
             edep_over_kinetic_in=edep*1e-9/T0 if T0>0 else None,
             edep_eV=edep,path_mm=path,chord_mm=L,turn_deg=turn,entry_chord_angle_deg=entry,
             bg_band=band,geometry=geom,geometry_reason=reason,heed_guard=heed,
             exits_below_bg05=a1/m<.5,zero_out_momentum=a1==0,
             previous_status=l.status.iat[i],previous_k2a_status=l.k2a_status.iat[i],
             previous_reported_electrons=l.reported_electrons.iat[i],previous_source_compute_ms=l.source_compute_ms.iat[i]))
    t=pd.DataFrame(rows)
    need(len(t)==11149,"expected native hadron/ion census")
    need(not t.id.duplicated().any(),"duplicate crossing")
    t["bg_bin"]=pd.cut(t.bg_in,EDGES,right=False).astype(str)
    # Include exact upper endpoint 250 in range even though histogram bin starts at 250.
    def stats(g):
        tracks=g[["event","track_id"]].drop_duplicates()
        e=g[(g.geometry=="READY")&(g.heed_guard=="READY")&(g.bg_band=="WITHIN_EXPLORED_CLEAN_RANGE")]
        z=dict(crossings=len(g),tracks=len(tracks),events=int(g.event.nunique()),
             band_counts=g.bg_band.value_counts().to_dict(),geometry_counts=g.geometry.value_counts().to_dict(),
             heed_guard_counts=g.heed_guard.value_counts().to_dict(),previous_status=g.previous_status.value_counts().to_dict(),
             candidate_range_and_guard=len(e),candidate_range_and_guard_fraction=len(e)/len(g) if len(g) else None,
             all_crossings_range_and_guard_tracks=int(e.groupby(["event","track_id"]).size().reindex(g.groupby(["event","track_id"]).size().index,fill_value=0).eq(g.groupby(["event","track_id"]).size()).sum()),
             sensitivity_in_range={})
        for c,thresholds in (("kinetic_loss_fraction",[.01,.05,.1,.2]),("turn_deg",[1,5,10]),("entry_chord_angle_deg",[1,5,10])):
            v=e[c].dropna().to_numpy(float)
            z["sensitivity_in_range"][c]={"known":len(v),"unknown":len(e)-len(v),
                "above":{str(k):int(np.sum(v>k)) for k in thresholds}}
        z["sensitivity_in_range"]["negative_kinetic_loss"]=int((e.kinetic_loss_fraction<0).sum())
        z["sensitivity_in_range"]["exits_below_bg05"]=int(e.exits_below_bg05.sum())
        z["sensitivity_in_range"]["zero_out_momentum"]=int(e.zero_out_momentum.sum())
        for c in ("bg_in","path_mm","chord_mm","kinetic_loss_fraction","turn_deg","entry_chord_angle_deg","edep_eV"):
            v=g[c].dropna().to_numpy(float)
            z[c+"_quantiles"]={str(k):float(np.quantile(v,k)) for k in (0,.01,.1,.5,.9,.99,1)} if len(v) else {}
        return z
    report=dict(status="HADRON_NATIVE_COVERAGE_DIAGNOSTIC_NOT_PHYSICS_PASS",all=stats(t),
         by_species={str(k):stats(g) for k,g in t.groupby("pdg")},
         absent_requested_species=[int(k) for k in SPECIES if k not in set(t.pdg)],
         pilot_rate_scaling={str(k):dict(nodes=len(g),mean_ratio=float(g.ratio_to_z2_muon.mean()),rms_relative_residual=float(np.sqrt(np.mean((g.ratio_to_z2_muon-1)**2))),max_abs_relative_residual=float(np.max(np.abs(g.ratio_to_z2_muon-1)))) for k,g in ratio_table.groupby("pdg")},
         all_native_crossings=len(n),hadron_crossings=len(t),
         scope="Nominal PDG masses, actual native entrance/exit momentum. Range [.5,250] only brackets clean discrete pilot nodes; not continuous validation or production domain. Geometry and source guards reproduced; sensitivity flags not applied as cuts. Kinetic loss from entrance/exit momentum, not synonymous with local edep. Old response status not proof of physical validity, warning attribution absent. No zero-hit tracks, no efficiency/occupancy claim.",
         sha256={str(f):sha(f) for f in (native,ledger,resp/"summary.json",pilot/"plan.json",pilot/"audit/summary.json",pilot/"heed/run.json",mu/"audit/summary.json",mu/"heed/run.json")})
    out.mkdir()
    t.to_csv(out/"crossings.csv",index=False)
    ratio_table.to_csv(out/"pilot_rate_scaling.csv",index=False)
    counts=t.groupby(["pdg","bg_bin"],observed=True).agg(crossings=("id","size"),geometry_ready=("geometry",lambda x:int((x=="READY").sum())),previous_computed=("previous_status",lambda x:int((x=="K2A_COMPUTED").sum()))).reset_index()
    counts.to_csv(out/"momentum_census.csv",index=False)
    PL.jwrite(out/"summary.json",report)
    table=[]
    for pdg,v in report["by_species"].items():
        table.append(dict(pdg=pdg,crossings=v["crossings"],tracks=v["tracks"],below=v["band_counts"].get("BELOW_EXPLORED_CLEAN_RANGE",0),above=v["band_counts"].get("ABOVE_EXPLORED_CLEAN_RANGE",0),in_range_guard=v["candidate_range_and_guard"],kin_loss_gt5pct=v["sensitivity_in_range"]["kinetic_loss_fraction"]["above"]["0.05"],turn_gt5deg=v["sensitivity_in_range"]["turn_deg"]["above"]["5"],exit_bg_below05=v["sensitivity_in_range"]["exits_below_bg05"]))
    print(pd.DataFrame(table).to_string(index=False))
    print(json.dumps(PL.jsafe(report["all"]),indent=2))
    print("PILOT RATE SCALING (descriptive, not a fit)")
    print(pd.DataFrame.from_dict(report["pilot_rate_scaling"],orient="index").to_string())
    print("ABSENT REQUESTED SPECIES",report["absent_requested_species"])
    print("REPORT",out/"summary.json")
if __name__=="__main__":main()
