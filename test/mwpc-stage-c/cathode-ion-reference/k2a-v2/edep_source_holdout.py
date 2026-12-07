#!/usr/bin/env python3
"""Fresh independent finite-box panel; fixed W and midpoint source, no fit."""
import argparse,hashlib,json,re,subprocess,time
from pathlib import Path
import numpy as np
import pandas as pd
from electron_heed_domain_scan import PL,need,sha
from g4_pai_box_benchmark import MODELS,CFG,ENERGIES,GEOMS,W,audit_detail
from g4_pai_box_recover import read_run,run_wait4
from edep_source_screen import placements,measures,statistics,within,tv,asnum,WIRE,STRIP
from g4_electron_box_statistics import ci,div

B=4000
def seed(key):
    return 1+int(hashlib.sha256(key.encode()).hexdigest()[:12],16)%1990000000

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    ap.add_argument("--g4-bin",type=Path,required=True)
    ap.add_argument("--heed-bin",type=Path,required=True)
    ap.add_argument("--n",type=int,default=512)
    a=ap.parse_args();n=a.n;R=a.root.resolve();out=R/"edep_source_holdout_v1"
    need(64<=n<=1000 and not out.exists(),"invalid n or output exists")
    g=R/"g4_pai_box_v2";h=R/"electron_delta_probe_v1";screen=R/"edep_source_screen_v1"
    gp=json.loads((g/"plan.json").read_text());hp=json.loads((h/"plan.json").read_text());hs=json.loads((h/"summary.json").read_text())
    ss=json.loads((screen/"summary.json").read_text())
    need(ss["status"]=="EXPECTED_SOURCE_WEIGHT_SCREEN_NOT_PHYSICS_VALIDATION","prior screen missing")
    for f,digest in ss["output_sha256"].items():need(sha(screen/f)==digest,"screen hash "+f)
    need(sha(h/"plan.json")==hs["plan_sha256"],"old Heed plan hash")
    for f in (g/"plan.json",g/"progress.json",h/"summary.json"):
        need(sha(f)==ss["input_sha256"][str(f)],"prior screen input changed")
    gb=a.g4_bin.resolve();hb=a.heed_bin.resolve()
    need(sha(gb)==gp["source_sha256"][str(gb)],"G4 binary identity")
    need(sha(hb)==hp["binary_sha256"],"Heed binary identity")
    used=set(pd.read_csv(g/"jobs.csv").seed.astype(int))
    used.update(pd.read_csv(R/"g4_electron_box_v2/jobs.csv").seed.astype(int))
    for j in hp["jobs"]:used.update(range(j["seed"],j["seed"]+j["repeats"]))
    used.add(202612037)
    for f in (R/"electron_heed_domain_scan_v1/jobs.csv",R/"hadron_heed_domain_scan_v1/jobs.csv",R/"hadron_heed_calibration_v1/jobs.csv",R/"muon_ionization_calibration_hadron_native_v1/jobs.csv",R/"mixed_fast_crossings_100000_v1/heed_jobs.csv",R/"mixed_microscopic_panel_v1/heed_reference_jobs.csv",*[R/("muon_ionization_calibration_"+t)/"jobs.csv" for t in ("v1","offgrid_v1","native_v1","joint_v1")]):
        used.update(pd.read_csv(f,usecols=["seed"]).seed.astype(int))
    old_count=len(used);jobs=[];hj=[]
    for E in ENERGIES:
        for geom,v,dv in GEOMS:
            node=len(hj);ident=f"E{E:06d}_{geom}"
            s=seed("edep-source-holdout-v1|Heed|"+ident)
            while any(k in used for k in range(s,s+n)):s=s%1990000000+1
            used.update(range(s,s+n));hj.append(dict(node=node,id=ident,E_eV=E,geometry=geom,v_mm=v,dv=dv,seed=s,repeats=n))
            for rep in range(n):
                s=seed(f"edep-source-holdout-v1|G4|{ident}|{rep}")
                while s in used:s=s%1990000000+1
                used.add(s);jobs.append((node,rep,s,E,v,dv))
    js=pd.DataFrame(jobs,columns=["node","rep","seed","E_eV","v_mm","dv"])
    js.insert(0,"event",np.arange(len(js)))
    need(len(used)-old_count==2*len(js),"fresh seed census")
    out.mkdir();js.to_csv(out/"jobs.csv",index=False);js.iloc[:,1:].to_csv(out/"jobs.txt",sep=" ",header=False,index=False)
    for name,b in (("g4",gb),("heed",hb)):
        ldd=subprocess.run(["ldd",str(b)],capture_output=True,text=True,check=True)
        need("not found" not in ldd.stdout+ldd.stderr,"unresolved library "+name)
        (out/(name+"_ldd.txt")).write_text(ldd.stdout+ldd.stderr)
    PL.jwrite(out/"plan.json",dict(status="FRESH_FIXED_MIDPOINT_PANEL",n=n,models=MODELS,settings=CFG,W_proxy_eV=W,
        heed_jobs=hj,source_sha256={str(f):sha(f) for f in (gb,hb,g/"plan.json",h/"plan.json",screen/"summary.json",out/"jobs.csv",out/"jobs.txt",Path(__file__).resolve())},
        scope="Fresh seeds relative to earlier source panels, G4 common seeds across models only. Fixed midpoint source and W=28.4 eV proxy, no tuning. 18 nodes, independent Heed vs G4 finite-box injections. No avalanche, no physical truth or detector acceptance. Pointwise 95% bootstrap; target ±10% mean-yield equivalence is exploratory, not production specification."))
    t0=time.perf_counter();raw={};perf=[];steps={};evs={}
    for model in MODELS:
        d=out/model;d.mkdir()
        cmd=[str(gb),str(out/"jobs.txt"),*map(str,CFG),str(d/"g4"),model,"DETAIL"]
        resource=run_wait4(cmd,d/"run.log")
        PL.jwrite(d/"process_time.json",resource)
        need(resource["returncode"]==0,"G4 failed "+model)
        ev,report=read_run(d,model,"DETAIL",js);detail=audit_detail(d,ev,js)
        st=pd.read_csv(d/"g4_steps.csv",float_precision="round_trip")
        steps[model]=st[st.edep_eV>0].copy();evs[model]=ev
        perf.append(dict(model=model,detail=detail,**report,**resource))
        for f in d.iterdir():
            if f.is_file():raw[str(f.relative_to(out))]=sha(f)
        PL.jwrite(out/"progress.json",dict(performance=perf,raw_sha256=raw))
        print(model,"PASS",len(ev),"events",flush=True)
    warning=re.compile(r"warning|error|failed|unknown|not implemented|not supported|not recogni[sz]ed|not found|problem|inaccurate|invalid|cannot|could not|out of range|negative values",re.I)
    rng=np.random.default_rng(2026120717);rows=[];projections=[];refchecks=[]
    for j in hj:
        node=j["node"];d=out/j["id"];d.mkdir()
        files=[d/x for x in ("status.csv","electrons.csv","ions.csv")]
        cmd=[str(hb),str(j["E_eV"]),str(j["v_mm"]),str(j["dv"]),str(n),str(j["seed"]),*map(str,files)]
        resource=run_wait4(cmd,d/"run.log")
        PL.jwrite(d/"process_time.json",resource)
        lines=(d/"run.log").read_text(errors="replace").splitlines()
        need(resource["returncode"]==0 and f"DELTA_END_ALL {n}" in lines and sum(l.startswith("DELTA_BEGIN ") for l in lines)==n,"Heed process/census "+j["id"])
        need(not any(warning.search(l) for l in lines),"Heed diagnostic quarantine "+j["id"])
        ht,el,ion=[pd.read_csv(f,float_precision="round_trip") for f in files]
        need(ht.rep.tolist()==list(range(n)) and ht.seed.tolist()==list(range(j["seed"],j["seed"]+n)),"Heed identity")
        need(not el.duplicated(["rep","primary"]).any() and not ion.duplicated(["rep","ion"]).any(),"duplicate reference coordinates")
        need(set(el.rep).issubset(ht.rep) and set(ion.rep).issubset(ht.rep),"orphan reference coordinates")
        need(np.array_equal(el.groupby("rep").size().reindex(ht.rep,fill_value=0),ht.reported_electrons),"electron count")
        need(np.array_equal(ion.groupby("rep").size().reindex(ht.rep,fill_value=0),ht.reported_ions),"ion count")
        need((ht.reported_electrons==ht.kept_electrons+ht.outside_gas+ht.inside_wire).all(),"retention accounting")
        k=el[el.retained==1]
        need(np.array_equal(k.groupby("rep").size().reindex(ht.rep,fill_value=0),ht.kept_electrons),"kept count")
        need(np.isfinite(el.select_dtypes(include=[np.number])).all().all() and np.isfinite(ion.select_dtypes(include=[np.number])).all().all(),"reference finite")
        _,hm,hh=measures(k.rep.to_numpy(int),k[["u_mm","v_mm","w_mm"]].to_numpy(float),k.t_ns.to_numpy(float),np.ones(len(k)),n,cut=False)
        hy=ht.kept_electrons.to_numpy(float)
        hi=rng.integers(0,n,(B,n));gi=rng.integers(0,n,(B,n))
        hmean=hy[hi].mean(axis=1);h0=statistics(hm.sum(axis=0))
        refchecks.append(dict(node=node,E_eV=j["E_eV"],geometry=j["geometry"],kept_mean=float(hy.mean()),ion_mean=float(ht.reported_ions.mean()),reported_mean=float(ht.reported_electrons.mean()),kept_sem=float(hy.std(ddof=1)/np.sqrt(n)),zero_fraction=float((hy==0).mean()),max_kept=int(hy.max()),**resource))
        for model in MODELS:
            st=steps[model][steps[model].node==node]
            r,m,hist=measures(*placements(st,n,"MIDPOINT"),n)
            x=m[:,0];rat=div(x[gi].mean(axis=1),hmean);interval=ci(rat)
            a0=statistics(m.sum(axis=0))
            rec=dict(model=model,node=node,E_eV=j["E_eV"],geometry=j["geometry"],n=n,proxy_mean=float(x.mean()),heed_mean=float(hy.mean()),ratio=asnum(div(x.mean(),hy.mean())),ratio_ci95=interval,
                equivalence10=bool(interval is not None and interval[0]>=.9 and interval[1]<=1.1),
                interval_outside10=bool(interval is not None and (interval[1]<.9 or interval[0]>1.1)),
                proxy_variance=float(x.var(ddof=1)),heed_variance=float(hy.var(ddof=1)),
                proxy_zero_fraction=float((x==0).mean()),heed_zero_fraction=float((hy==0).mean()),
                proxy_quantiles=np.quantile(x,[.5,.9,.95,.99]).tolist(),heed_quantiles=np.quantile(hy,[.5,.9,.95,.99]).tolist(),
                proxy_retention=asnum(div(x.sum(),r.sum())),proxy_within_rms=within(m).tolist(),heed_within_rms=within(hm).tolist(),
                centroid_delta=(a0[:3]-h0[:3]).tolist(),pooled_rms_delta=(a0[3:6]-h0[3:6]).tolist())
            rows.append(rec)
            for name,axis,p,q in zip(("wire","U","V"),(WIRE,STRIP,STRIP),hist,hh):
                pp=p.sum(axis=0);qq=q.sum(axis=0)
                projections.append(dict(model=model,node=node,E_eV=j["E_eV"],geometry=j["geometry"],axis=name,
                    tv=tv(pp,qq),proxy_mass=pp.tolist(),heed_mass=qq.tolist(),indices=axis.tolist()))
        for f in d.iterdir():
            if f.is_file():raw[str(f.relative_to(out))]=sha(f)
        PL.jwrite(out/"progress.json",dict(performance=perf,reference=refchecks,raw_sha256=raw))
        pd.DataFrame(rows).to_csv(out/"yield_progress.csv",index=False)
        print(j["id"],"Heed PASS",n,"mean kept",round(hy.mean(),3),flush=True)
    tab=pd.DataFrame(rows);pr=pd.DataFrame(projections)
    tab.to_csv(out/"yield.csv",index=False);pr.to_csv(out/"projection.csv",index=False);pd.DataFrame(refchecks).to_csv(out/"heed_nodes.csv",index=False)
    PL.jwrite(out/"summary.json",dict(status="FRESH_MIDPOINT_SCREEN_COMPLETE_NOT_DETECTOR_VALIDATION",plan_sha256=sha(out/"plan.json"),
        n=n,bootstrap_draws=B,performance=perf,reference=refchecks,raw_sha256=raw,seconds=time.perf_counter()-t0,
        output_sha256={f.name:sha(f) for f in (out/"yield.csv",out/"projection.csv",out/"heed_nodes.csv")}))
    print("\nFixed midpoint expected yield / Heed retained yield; pointwise intervals")
    print(tab[["model","E_eV","geometry","ratio","ratio_ci95","equivalence10","interval_outside10"]].to_string(index=False))
    print("\nProjection TV, mean across nodes")
    print(pr.groupby(["model","axis"]).tv.mean().unstack().to_string())
    print("REPORT",out/"summary.json")
if __name__=="__main__":main()
