#!/usr/bin/env python3
"""Fresh off-grid electron-domain screen with frozen midpoint/F~.2 and LUT2/K2A."""
import argparse,json,hashlib,re,time,subprocess
from pathlib import Path
import numpy as np
import pandas as pd
from electron_heed_domain_scan import PL,need,sha
from g4_pai_box_benchmark import CFG,audit_detail
from g4_pai_box_recover import run_wait4,read_run
from edep_source_screen import placements,keep,measures,within
from edep_lut2_birth_screen import pool_arrays,aggregates,candidate,reference,cells
from edep_k2a_low_energy import ARMS,FRAME,primary,boot
from full_crossing_lut2_validation import lut_paths,run_k2a,k2a_row,QCOLS,KID
import fast10k_prepare as F
SALT="edep-offgrid-domain-v1-20261207"
# v in mm, dv = signed direction cosine relative to +v.
GEOM=(("CENTER_OBLIQUE",0.,.5),("MIDGAP_OBLIQUE_OUT",1.5,2**-.5),
      ("EDGE_OUT",2.7,1.),("EDGE_IN",2.7,-1.))
NODES=[(E,g,v,dv) for E in (2000,5000,8000) for g,v,dv in GEOM]+[
    (1000,"NEAR_EXIT_OUTWARD",2.9,1.),(3000,"CENTER_NORMAL",0.,1.),(10000,"CENTER_PARALLEL",0.,0.)]
WARN=re.compile(r"warning|error|failed|unknown|not implemented|not supported|not recogni[sz]ed|not found|problem|inaccurate|invalid|cannot|could not|out of range|negative values",re.I)
def seed(k):return 1+int(hashlib.sha256(k.encode()).hexdigest()[:12],16)%1990000000
def hashraw(d,out,raw):
    for f in d.iterdir():
        if f.is_file():raw[str(f.relative_to(out))]=sha(f)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    ap.add_argument("--g4-bin",type=Path,required=True)
    ap.add_argument("--heed-bin",type=Path,required=True)
    ap.add_argument("--central-bin",type=Path,required=True)
    ap.add_argument("--n",type=int,default=256)
    a=ap.parse_args();n=a.n;R=a.root.resolve();out=R/"edep_offgrid_domain_v1"
    need(128<=n<=1000 and not out.exists(),"invalid n or output exists")
    src=R/"edep_source_holdout_v1";old=R/"edep_k2a_low_energy_v1"
    s=json.loads((src/"summary.json").read_text());p=json.loads((src/"plan.json").read_text());o=json.loads((old/"summary.json").read_text())
    need(s["status"]=="FRESH_MIDPOINT_SCREEN_COMPLETE_NOT_DETECTOR_VALIDATION" and o["status"]=="LOW_ENERGY_K2A_PILOT_NOT_SOURCE_HOLDOUT_OR_DETECTOR_VALIDATION","prior status")
    need(sha(src/"plan.json")==s["plan_sha256"] and sha(old/"plan.json")==o["plan_sha256"],"prior plan hash")
    for name,digest in o["hashes"].items():need(sha(old/name)==digest,"prior response hash "+name)
    op=json.loads((old/"plan.json").read_text())
    gb=a.g4_bin.resolve();hb=a.heed_bin.resolve();cb=a.central_bin.resolve()
    for b in (gb,hb):need(sha(b)==p["source_sha256"][str(b)],"source binary changed")
    need(sha(cb)==op["inputs"][str(cb)],"central binary changed")
    ld,kd=lut_paths(R);lut=PL.LUT(ld,"cell");arr=pool_arrays(lut)
    for f in (ld/"lut.json",ld/"lut.npz",kd/"kernel.json"):
        need(sha(f)==op["inputs"][str(f)],"response model changed")
    used={202612037}
    for f in (R/"g4_pai_box_v2/jobs.csv",R/"g4_electron_box_v2/jobs.csv",src/"jobs.csv",
              R/"electron_heed_domain_scan_v1/jobs.csv",R/"hadron_heed_domain_scan_v1/jobs.csv",
              R/"hadron_heed_calibration_v1/jobs.csv",R/"muon_ionization_calibration_hadron_native_v1/jobs.csv",
              R/"mixed_fast_crossings_100000_v1/heed_jobs.csv",R/"mixed_microscopic_panel_v1/heed_reference_jobs.csv",
              *[R/("muon_ionization_calibration_"+t)/"jobs.csv" for t in ("v1","offgrid_v1","native_v1","joint_v1")]):
        used.update(pd.read_csv(f,usecols=["seed"]).seed.astype(int))
    for j in json.loads((R/"electron_delta_probe_v1/plan.json").read_text())["jobs"]+p["heed_jobs"]:
        used.update(range(j["seed"],j["seed"]+j["repeats"]))
    nold=len(used);hj=[];jobs=[]
    for node,(E,g,v,dv) in enumerate(NODES):
        ident=f"E{E:06d}_{g}";hs=seed(f"{SALT}|H|{ident}")
        while any(k in used for k in range(hs,hs+n)):hs=hs%1990000000+1
        used.update(range(hs,hs+n))
        hj.append(dict(node=node,E_eV=E,geometry=g,v_mm=v,dv=dv,id=ident,seed=hs,repeats=n))
        for rep in range(n):
            gs=seed(f"{SALT}|G|{ident}|{rep}")
            while gs in used:gs=gs%1990000000+1
            used.add(gs);jobs.append((node,rep,gs,E,v,dv))
    js=pd.DataFrame(jobs,columns=["node","rep","seed","E_eV","v_mm","dv"]);js.insert(0,"event",np.arange(len(js)))
    need(len(used)-nold==2*len(js),"seed census")
    out.mkdir();(out/"moments").mkdir()
    js.to_csv(out/"jobs.csv",index=False);js.iloc[:,1:].to_csv(out/"jobs.txt",sep=" ",header=False,index=False)
    for name,b in (("g4",gb),("heed",hb),("central",cb)):
        ldd=subprocess.run(["ldd",str(b)],capture_output=True,text=True,check=True)
        need("not found" not in ldd.stdout+ldd.stderr,"unresolved library "+name)
        (out/(name+"_ldd.txt")).write_text(ldd.stdout+ldd.stderr)
    PL.jwrite(out/"plan.json",dict(status="FRESH_OFFGRID_FIXED_MODEL",n=n,heed_jobs=hj,settings=CFG,
        frame=FRAME,kernel_id=KID,source_law="W28.4 post-cut midpoint; binomial ceil(mu/.8), iid marks",salt=SALT,
        inputs={str(f):sha(f) for f in (src/"summary.json",old/"summary.json",gb,hb,cb,ld/"lut.json",ld/"lut.npz",kd/"kernel.json",out/"jobs.csv",out/"jobs.txt",Path(__file__).resolve())},
        scope="12 fresh energy/angle/depth nodes and 3 repeated-condition fresh-seed controls. Fixed injection u=.75,w=0, B=0, same gas box; no native geometry or transport change. Frozen model selected on prior panel, independent fresh source draws. Pointwise exploratory ±5% mean Q100 and [.8,1.25] variance ratio, not detector acceptance."))
    # Read prior variance/charge-sharing intervals without rerunning it.
    prev=pd.read_csv(old/"comparison.csv")
    print("PRIOR response variance intervals and wire/off-main charge")
    print(prev[prev.metric.isin([QCOLS[-1],"wire_count","off_main_wire_fC"])][["E_eV","geometry","metric","ratio","variance_ratio","variance_ratio_ci95"]].to_string(index=False),flush=True)
    t0=time.perf_counter();raw={}
    d=out/"STANDARD";d.mkdir()
    res=run_wait4([str(gb),str(out/"jobs.txt"),*map(str,CFG),str(d/"g4"),"STANDARD","DETAIL"],d/"run.log")
    PL.jwrite(d/"process_time.json",res);need(res["returncode"]==0,"G4 process")
    ev,report=read_run(d,"STANDARD","DETAIL",js);detail=audit_detail(d,ev,js)
    st=pd.read_csv(d/"g4_steps.csv",float_precision="round_trip");st=st[st.edep_eV>0]
    hashraw(d,out,raw)
    PL.jwrite(out/"progress.json",dict(g4=report,detail=detail,raw_sha256=raw))
    print("G4 PASS",len(ev),flush=True)
    rows=[];batchjobs=[];refstats=[];source_stats=[]
    for j in hj:
        node=j["node"];ident=j["id"];d=out/ident;d.mkdir()
        files=[d/x for x in ("status.csv","electrons.csv","ions.csv")]
        res=run_wait4([str(hb),str(j["E_eV"]),str(j["v_mm"]),str(j["dv"]),str(n),str(j["seed"]),*map(str,files)],d/"run.log")
        PL.jwrite(d/"process_time.json",res)
        lines=(d/"run.log").read_text(errors="replace").splitlines()
        need(res["returncode"]==0 and f"DELTA_END_ALL {n}" in lines and sum(l.startswith("DELTA_BEGIN ") for l in lines)==n,"Heed process "+ident)
        need(not any(WARN.search(l) for l in lines),"Heed diagnostic quarantine "+ident)
        ht,el,ion=[pd.read_csv(f,float_precision="round_trip") for f in files]
        need(ht.rep.tolist()==list(range(n)) and ht.seed.tolist()==list(range(j["seed"],j["seed"]+n)),"Heed identity")
        need(not el.duplicated(["rep","primary"]).any() and not ion.duplicated(["rep","ion"]).any(),"duplicate Heed coordinates")
        need(set(el.rep).issubset(ht.rep) and set(ion.rep).issubset(ht.rep),"orphan coordinates")
        need(np.array_equal(el.groupby("rep").size().reindex(ht.rep,fill_value=0),ht.reported_electrons),"electron census")
        need(np.array_equal(ion.groupby("rep").size().reindex(ht.rep,fill_value=0),ht.reported_ions),"ion census")
        need((ht.reported_electrons==ht.kept_electrons+ht.outside_gas+ht.inside_wire).all(),"retention identity")
        el=el[el.retained==1];need(np.array_equal(el.groupby("rep").size().reindex(ht.rep,fill_value=0),ht.kept_electrons),"retained census")
        need(np.isfinite(el.select_dtypes(include=[np.number])).all().all() and np.isfinite(ion.select_dtypes(include=[np.number])).all().all(),"finite Heed")
        z=el[["u_mm","v_mm","w_mm"]].to_numpy(float);t=el.t_ns.to_numpy(float);r=el.rep.to_numpy(int)
        hc=reference(aggregates(lut,r,z,np.ones(len(z)),n,arr))
        _,hm,_=measures(r,z,t,np.ones(len(z)),n,cut=False)
        rr,zz,tt,w=placements(st[st.node==node],n,"MIDPOINT");good=keep(zz);rr,zz,tt,w=rr[good],zz[good],tt[good],w[good]
        gc=candidate(aggregates(lut,rr,zz,w,n,arr),"BINOMIAL_F02")
        _,gm,_=measures(rr,zz,tt,w,n,cut=False)
        rng=PL.rng_for(SALT,"source-stat",node)
        for met in ("N_mean","birth_mean"):
            source_stats.append(dict(node=node,E_eV=j["E_eV"],geometry=j["geometry"],metric=met,**boot(gc[met],hc[met],rng)))
        eg=ev[ev.node==node].set_index("rep")
        refstats.append(dict(node=node,E_eV=j["E_eV"],geometry=j["geometry"],g4_contained_fraction=float((eg.escape_eV<=.1).mean()),
            heed_kept_mean=float(ht.kept_electrons.mean()),heed_ion_mean=float(ht.reported_ions.mean()),
            candidate_within_rms=within(gm).tolist(),heed_within_rms=within(hm).tolist(),
            candidate_surface_fraction=float(gc["surface"].sum()/max(gc["N_mean"].sum(),1e-300)),
            heed_surface_fraction=float(hc["surface"].sum()/max(hc["N_mean"].sum(),1e-300)),**res))
        for arm in ARMS:
            for rep in range(n):
                tag=f"n{node:02d}_{arm.lower()}_r{rep:04d}"
                if arm==ARMS[0]:
                    mask=rr==rep;q=w[mask];mu=float(q.sum());k=max(1,int(np.ceil(mu/.8)))
                    rng=PL.rng_for(SALT,"count-position",node,rep)
                    N=int(rng.binomial(k,mu/k));ix=rng.choice(len(q),size=N,p=q/mu) if N else np.empty(0,int)
                    axyz=zz[mask][ix];at=tt[mask][ix];cond=gc;edep=float(eg.loc[rep,"edep_eV"])
                else:
                    mask=r==rep;axyz=z[mask];at=t[mask];N=len(axyz);cond=hc;edep="nan"
                need(np.isfinite(at).all() and (at>=0).all(),"start times")
                cells(lut,axyz);P=primary(axyz,at)
                rng=PL.rng_for(SALT,"aval",arm,node,rep)
                m=PL.moments_rows(P,FRAME,lambda x:lut.draw(x.du0_mm,x.v0_mm,rng))
                birth=float(m.N_fC.sum())
                row=dict(node=node,E_eV=j["E_eV"],geometry=j["geometry"],rep=rep,arm=arm,id=tag,
                    n_primaries=N,n_clouds=len(m),birth_fC=birth,analytic_birth_fC=float(cond["birth_mean"][rep]),
                    analytic_birth_var=float(cond["birth_var"][rep]),wire_count=0,off_main_wire_fC=0.,multiwire=0,
                    mean_cloud_t_ns=None,cloud_t_rms_ns=None,late_birth_fC=0.)
                if birth>0:
                    wq=m.groupby("wire").N_fC.sum();tm=float(np.dot(m.N_fC,m.t_ns)/birth)
                    row.update(wire_count=len(wq),multiwire=int(len(wq)>1),off_main_wire_fC=float(birth-wq.max()),
                        mean_cloud_t_ns=tm,cloud_t_rms_ns=float(np.sqrt(np.dot(m.N_fC,(m.t_ns-tm)**2+m.t_rms_ns**2)/birth)),
                        late_birth_fC=float(m.loc[m.t_ns>=100,"N_fC"].sum()))
                rows.append(row)
                if len(m):
                    mp=out/"moments"/(tag+".csv");PL.write_moments(m,mp)
                    batchjobs.append(dict(zip(F.COLS,(tag,str(mp),edep,N,arm,0))))
                else:row.update(usable=True,k2a_status="NO_CLOUDS",omitted_fC=0.,**{k:0. for k in QCOLS})
        hashraw(d,out,raw);PL.jwrite(out/"progress.json",dict(g4=report,detail=detail,reference=refstats,raw_sha256=raw))
        print(ident,"Heed PASS",n,"contained G4",round(refstats[-1]["g4_contained_fraction"],4),"response prepared",2*n,flush=True)
    need(len(rows)==2*n*len(NODES) and len(batchjobs)>0,"response census")
    pd.DataFrame(rows).to_csv(out/"prepared.csv",index=False)
    pd.DataFrame(batchjobs,columns=F.COLS).to_csv(out/"k2a_jobs.csv",index=False)
    prep=time.perf_counter()-t0;t0=time.perf_counter()
    batch=run_k2a(cb,kd,out/"k2a_jobs.csv",out/"batch.csv",out/"batch.log")
    batch_s=time.perf_counter()-t0
    need(batch.index.is_unique and set(batch.index)=={j["id"] for j in batchjobs},"batch census")
    for row in rows:
        if row["id"] not in batch.index:continue
        x=batch.loc[row["id"]];row.update(k2a_row(x,row["n_primaries"],row["n_clouds"],row["birth_fC"]))
        if row["usable"]:need(np.isfinite([row[k] for k in QCOLS]).all(),"finite usable charge")
    d=pd.DataFrame(rows);need(d.id.is_unique and d.loc[~d.usable,QCOLS].isna().all().all(),"ledger/blocked charge")
    d.to_csv(out/"ledger.csv",index=False);rr=[]
    for node,g in d.groupby("node"):
        x=g[g.arm==ARMS[0]];y=g[g.arm==ARMS[1]]
        base=dict(node=int(node),E_eV=int(g.E_eV.iloc[0]),geometry=g.geometry.iloc[0],candidate_usable=int(x.usable.sum()),heed_usable=int(y.usable.sum()))
        for arm,t in ((ARMS[0],x),(ARMS[1],y)):
            sd=float(np.sqrt(t.analytic_birth_var.sum()))
            base[arm+"_birth_mc_z"]=float((t.birth_fC-t.analytic_birth_fC).sum()/sd) if sd>0 else None
        for metric in ("n_primaries","birth_fC","wire_count","multiwire","off_main_wire_fC","late_birth_fC",*QCOLS,"mean_cloud_t_ns","cloud_t_rms_ns"):
            result=boot(x[metric].dropna(),y[metric].dropna(),PL.rng_for(SALT,"response",int(node),metric))
            rr.append(dict(**base,metric=metric,**result))
    tab=pd.DataFrame(rr);tab.to_csv(out/"comparison.csv",index=False);pd.DataFrame(source_stats).to_csv(out/"source_moments.csv",index=False);pd.DataFrame(refstats).to_csv(out/"reference.csv",index=False)
    qtab=tab[tab.metric==QCOLS[-1]].copy()
    def inside(ci,lo,hi):return isinstance(ci,list) and ci[0]>=lo and ci[1]<=hi
    qtab["mean_within5"]=qtab.ratio_ci95.apply(lambda c:inside(c,.95,1.05))
    qtab["var_within25"]=qtab.variance_ratio_ci95.apply(lambda c:inside(c,.8,1.25))
    qtab.to_csv(out/"q100_screen.csv",index=False)
    PL.jwrite(out/"summary.json",dict(status="FRESH_OFFGRID_RESPONSE_DIAGNOSTIC",plan_sha256=sha(out/"plan.json"),n=n,rows=len(d),prep_s=prep,batch_s=batch_s,raw_sha256=raw,
        statuses=d.groupby(["arm","k2a_status"]).size().reset_index(name="n").to_dict("records"),
        hashes={f.name:sha(f) for f in (out/"ledger.csv",out/"comparison.csv",out/"source_moments.csv",out/"reference.csv",out/"q100_screen.csv",out/"batch.csv",out/"k2a_jobs.csv")},
        scope="Fresh source and avalanche randomness, fixed selected model; no tuning. Conditional usable-only Q if blocked, all rows retained. Pointwise intervals, no multiplicity correction; variance ratios include source and avalanche. Actual summed ion charge, collecting wire and cloud time, not threshold/electronics or resolution. No continuous-domain certification, no native ownership validation."))
    print("\nFresh Q100 mean and variance screen")
    print(qtab[["E_eV","geometry","ratio","ratio_ci95","variance_ratio","variance_ratio_ci95","mean_within5","var_within25","candidate_usable","heed_usable"]].to_string(index=False))
    print("\nFresh wire-count and multiwire comparison")
    print(tab[tab.metric.isin(["wire_count","multiwire"])][["E_eV","geometry","metric","candidate_mean","heed_mean","ratio","ratio_ci95"]].to_string(index=False))
    print("STATUSES",d.groupby(["arm","k2a_status"]).size().to_string())
    print("REPORT",out/"summary.json")
if __name__=="__main__":main()
