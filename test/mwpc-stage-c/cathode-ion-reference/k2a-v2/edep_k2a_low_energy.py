#!/usr/bin/env python3
"""Sample fixed midpoint/binomial candidate and retained Heed through frozen LUT2/central33."""
import argparse,hashlib,json,time
from pathlib import Path
import numpy as np
import pandas as pd
from electron_heed_domain_scan import PL,need,sha
from edep_source_screen import placements,keep,asnum
from edep_lut2_birth_screen import cells
from full_crossing_lut2_validation import lut_paths,run_k2a,k2a_row,QCOLS,KID
import fast10k_prepare as F

SALT="edep-k2a-low-energy-pilot-20261207"
ARMS=("STANDARD_MIDPOINT_F02","HEED")
FRAME=dict(patch_shift_cm=0.,u_in_mm=0.,w_in_mm=0.,base_U=0,base_V=0,stereo_tan=.1,strip_pitch_mm=1.7)
B=4000
def rank(arm,node,rep):
    return hashlib.sha256(f"{SALT}|select|{arm}|{node}|{rep}".encode()).hexdigest()
def primary(z,t):
    k=np.rint(z[:,0]/3.).astype(int)
    return pd.DataFrame(dict(primary=np.arange(len(z)),cluster=np.arange(len(z)),k0=k,
        du0_mm=z[:,0]-3*k,v0_mm=z[:,1],w0_mm=z[:,2],t0_ns=t))
def boot(x,y,rng):
    x=np.asarray(x,float);y=np.asarray(y,float)
    if not len(x) or not len(y):return {}
    a=x[rng.integers(0,len(x),(B,len(x)))];b=y[rng.integers(0,len(y),(B,len(y)))]
    am=a.mean(axis=1);bm=b.mean(axis=1)
    av=a.var(axis=1);bv=b.var(axis=1)
    def interval(n,d):
        return np.quantile(n/d,[.025,.975]).tolist() if np.all(d>0) else None
    return dict(n_candidate=len(x),n_heed=len(y),candidate_mean=float(x.mean()),heed_mean=float(y.mean()),
        ratio=asnum(x.mean()/y.mean()) if y.mean()>0 else None,ratio_ci95=interval(am,bm),
        variance_ratio=asnum(x.var()/y.var()) if y.var()>0 else None,variance_ratio_ci95=interval(av,bv),
        candidate_quantiles=np.quantile(x,[.1,.5,.9,.95,.99]).tolist(),heed_quantiles=np.quantile(y,[.1,.5,.9,.95,.99]).tolist(),
        candidate_zero=float((x==0).mean()),heed_zero=float((y==0).mean()))
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.home()/ "na6p/primary_lut_2100_runs")
    ap.add_argument("--central-bin",type=Path,required=True)
    ap.add_argument("--n",type=int,default=256)
    a=ap.parse_args();R=a.root.resolve();src=R/"edep_source_holdout_v1";bs=R/"edep_lut2_birth_screen_v1";out=R/"edep_k2a_low_energy_v1"
    need(64<=a.n<=512 and not out.exists(),"bad n or output exists")
    s=json.loads((src/"summary.json").read_text());p=json.loads((src/"plan.json").read_text());b=json.loads((bs/"summary.json").read_text())
    need(s["n"]==512 and s["status"]=="FRESH_MIDPOINT_SCREEN_COMPLETE_NOT_DETECTOR_VALIDATION" and b["status"]=="EXACT_FROZEN_LUT2_BIRTH_MOMENTS_DIAGNOSTIC","previous panel status")
    need(sha(src/"plan.json")==s["plan_sha256"] and sha(src/"summary.json")==b["input_sha256"][str(src/"summary.json")],"source identity")
    for name,digest in b["output_sha256"].items():need(sha(bs/name)==digest,"birth data hash")
    for name,digest in s["raw_sha256"].items():
        if name.startswith("STANDARD/") or name.startswith("E"):need(sha(src/name)==digest,"source hash "+name)
    ld,kd=lut_paths(R);lut=PL.LUT(ld,"cell")
    for f in (ld/"lut.json",ld/"lut.npz"):
        need(sha(f)==b["input_sha256"][str(f)],"birth LUT identity")
    central=a.central_bin.resolve();need(central.is_file(),"central endpoint missing")
    st=pd.read_csv(src/"STANDARD/g4_steps.csv",float_precision="round_trip");st=st[st.edep_eV>0]
    ev=pd.read_csv(src/"STANDARD/g4_events.csv",float_precision="round_trip")
    prior=pd.read_csv(bs/"events.csv",float_precision="round_trip");prior=prior[prior.law=="BINOMIAL_F02"].set_index(["node","rep"])
    eligible=[j for j in p["heed_jobs"] if j["E_eV"]==1000 or (j["E_eV"] in (3000,10000) and j["geometry"]!="NEAR_EXIT_OUTWARD")]
    need(len(eligible)==7,"selected node census")
    # These are reused source events, with fresh stochastic response; not a fresh source holdout.
    sel=[dict(node=j["node"],E_eV=j["E_eV"],geometry=j["geometry"],arm=arm,rep=r)
         for j in eligible for arm in ARMS for r in sorted(range(512),key=lambda r:rank(arm,j["node"],r))[:a.n]]
    out.mkdir();(out/"moments").mkdir()
    pd.DataFrame(sel).to_csv(out/"selection.csv",index=False)
    PL.jwrite(out/"plan.json",dict(status="FIXED_LOW_ENERGY_RESPONSE_PILOT",n=a.n,selection_sha256=sha(out/"selection.csv"),
        frame=FRAME,salt=SALT,arms=ARMS,kernel_id=KID,
        inputs={str(f):sha(f) for f in (src/"summary.json",src/"plan.json",bs/"summary.json",ld/"lut.json",ld/"lut.npz",kd/"kernel.json",central,Path(__file__).resolve())},
        scope="Selected 7 prior good-mean nodes; independent hash subsets per source, no response-dependent selection; reused source panel, fresh count/location/LUT draws. Fixed W and binomial F~.2, no incident correction. Synthetic frame fixed wire and strip origin, not native geometry. K2A summed ion U/V Q100 only. No electronics or independent validation."))
    rows=[];jobs=[];t0=time.perf_counter()
    for j in eligible:
        node=j["node"];ident=j["id"]
        el=pd.read_csv(src/ident/"electrons.csv",float_precision="round_trip");el=el[el.retained==1]
        ht=pd.read_csv(src/ident/"status.csv").set_index("rep")
        eg=ev[ev.node==node].set_index("rep")
        rr,zz,tt,q=placements(st[st.node==node],512,"MIDPOINT");good=keep(zz)
        rr,zz,tt,q=rr[good],zz[good],tt[good],q[good]
        for arm in ARMS:
            for choice in (x for x in sel if x["node"]==node and x["arm"]==arm):
                rep=choice["rep"];tag=f"n{node:02d}_{arm.lower()}_r{rep:03d}"
                tgen=time.perf_counter()
                if arm==ARMS[0]:
                    m=rr==rep;w=q[m];mu=float(w.sum())
                    need(np.isclose(mu,prior.loc[(node,rep),"candidate_N_mean"],rtol=1e-12,atol=1e-8),"expected count mismatch")
                    rng=PL.rng_for(SALT,"count-position",node,rep)
                    k=max(1,int(np.ceil(mu/.8)));N=int(rng.binomial(k,mu/k))
                    idx=rng.choice(len(w),size=N,p=w/mu) if N else np.empty(0,dtype=int)
                    z=zz[m][idx];t=tt[m][idx];edep=float(eg.loc[rep,"edep_eV"]);pref="candidate_"
                else:
                    e=el[el.rep==rep].sort_values("primary")
                    N=len(e);need(N==ht.loc[rep,"kept_electrons"]==prior.loc[(node,rep),"heed_N_mean"],"Heed census")
                    z=e[["u_mm","v_mm","w_mm"]].to_numpy(float);t=e.t_ns.to_numpy(float);mu=float(N);edep="nan";pref="heed_"
                need(np.isfinite(t).all() and (t>=0).all(),"start time")
                cells(lut,z)
                P=primary(z,t)
                source_ms=1000*(time.perf_counter()-tgen)
                taval=time.perf_counter();rng=PL.rng_for(SALT,"aval",arm,node,rep)
                m=PL.moments_rows(P,FRAME,lambda x:lut.draw(x.du0_mm,x.v0_mm,rng))
                aval_ms=1000*(time.perf_counter()-taval)
                birth=float(m.N_fC.sum())
                row=dict(**choice,id=tag,expected_N=mu,n_primaries=N,n_clouds=len(m),birth_fC=birth,
                    analytic_birth_fC=float(prior.loc[(node,rep),pref+"birth_mean"]),
                    analytic_birth_var=float(prior.loc[(node,rep),pref+"birth_var"]),
                    source_ms=source_ms,aval_ms=aval_ms,wire_count=0,off_main_wire_fC=0.,mean_cloud_t_ns=None,cloud_t_rms_ns=None)
                if birth>0:
                    wq=m.groupby("wire").N_fC.sum()
                    tm=float(np.dot(m.N_fC,m.t_ns)/birth)
                    row.update(wire_count=len(wq),off_main_wire_fC=float(birth-wq.max()),
                        mean_cloud_t_ns=tm,cloud_t_rms_ns=float(np.sqrt(np.dot(m.N_fC,(m.t_ns-tm)**2+m.t_rms_ns**2)/birth)))
                rows.append(row)
                if len(m):
                    mp=out/"moments"/(tag+".csv");PL.write_moments(m,mp)
                    jobs.append(dict(zip(F.COLS,(tag,str(mp),edep,N,arm,0))))
                else:row.update(usable=True,k2a_status="NO_CLOUDS",omitted_fC=0.,**{k:0. for k in QCOLS})
        print(ident,"prepared",2*a.n,"source/response jobs",flush=True)
    need(len(rows)==14*a.n and len(jobs)>0,"prepared census")
    pd.DataFrame(rows).to_csv(out/"prepared.csv",index=False)
    pd.DataFrame(jobs,columns=F.COLS).to_csv(out/"jobs.csv",index=False)
    prep_s=time.perf_counter()-t0;t0=time.perf_counter()
    batch=run_k2a(central,kd,out/"jobs.csv",out/"batch.csv",out/"batch.log")
    batch_s=time.perf_counter()-t0
    need(batch.index.is_unique and set(batch.index)=={x["id"] for x in jobs},"K2A job census")
    for row in rows:
        if row["id"] not in batch.index:continue
        x=batch.loc[row["id"]]
        row.update(k2a_row(x,row["n_primaries"],row["n_clouds"],row["birth_fC"]))
        row["evaluate_ms"]=float(x.evaluate_ms)
        if row["usable"]:need(np.isfinite([row[k] for k in QCOLS]).all(),"nonfinite response")
    d=pd.DataFrame(rows);need(d.id.is_unique,"ledger identity")
    need(d.loc[~d.usable,QCOLS].isna().all().all(),"blocked charge must remain unknown")
    d.to_csv(out/"ledger.csv",index=False)
    rng=np.random.default_rng(2026120731);report=[]
    for node,g in d.groupby("node"):
        x=g[g.arm==ARMS[0]];y=g[g.arm==ARMS[1]]
        base=dict(node=int(node),E_eV=int(g.E_eV.iloc[0]),geometry=g.geometry.iloc[0],
                  candidate_usable=int(x.usable.sum()),heed_usable=int(y.usable.sum()))
        for arm,t in ((ARMS[0],x),(ARMS[1],y)):
            delta=float((t.birth_fC-t.analytic_birth_fC).sum())
            sd=float(np.sqrt(t.analytic_birth_var.sum()))
            base[arm+"_birth_mc_z"]=delta/sd if sd>0 else None
        for metric in ("n_primaries","birth_fC","wire_count","off_main_wire_fC",*QCOLS):
            a1=x[metric].dropna();b1=y[metric].dropna()
            report.append(dict(**base,metric=metric,**boot(a1,b1,rng)))
        # Timing is conditional on nonzero avalanche birth, never replace missing by zero.
        for metric in ("mean_cloud_t_ns","cloud_t_rms_ns"):
            report.append(dict(**base,metric=metric,**boot(x[metric].dropna(),y[metric].dropna(),rng)))
    tab=pd.DataFrame(report);tab.to_csv(out/"comparison.csv",index=False)
    PL.jwrite(out/"summary.json",dict(status="LOW_ENERGY_K2A_PILOT_NOT_SOURCE_HOLDOUT_OR_DETECTOR_VALIDATION",
        plan_sha256=sha(out/"plan.json"),rows=len(d),batch_jobs=len(batch),prep_s=prep_s,batch_s=batch_s,
        statuses=d.groupby(["arm","k2a_status"]).size().reset_index(name="n").to_dict("records"),
        hashes={f.name:sha(f) for f in (out/"selection.csv",out/"prepared.csv",out/"jobs.csv",out/"batch.csv",out/"ledger.csv",out/"comparison.csv")},
        scope="Independent bootstrap of source+single avalanche realizations, reused source dataset; conditional usable-only Q comparisons if blocked, no dropped blocked rows in ledger. Pointwise intervals not acceptance gates. Per-plane summed ion Q100, wire count and avalanche-cloud timing not strip multiplicity/threshold timing. Timings include Python/pandas/source CSV access and moments I/O, not native performance."))
    print(tab[tab.metric.isin(["birth_fC",QCOLS[-1],"wire_count"])][["E_eV","geometry","metric","ratio","ratio_ci95","variance_ratio","candidate_usable","heed_usable"]].to_string(index=False))
    print("MC z by node and arm")
    print(tab[tab.metric=="birth_fC"][["E_eV","geometry",ARMS[0]+"_birth_mc_z",ARMS[1]+"_birth_mc_z"]].to_string(index=False))
    print("STATUSES",d.groupby(["arm","k2a_status"]).size().to_string())
    print("REPORT",out/"summary.json")
if __name__=="__main__":main()
