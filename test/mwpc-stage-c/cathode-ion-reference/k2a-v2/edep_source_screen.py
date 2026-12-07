#!/usr/bin/env python3
"""Read-only A0/A1 feasibility screen: expected source weights, not sampled electrons."""
import argparse,json,time
from pathlib import Path
import numpy as np
import pandas as pd
from electron_heed_domain_scan import PL,need,sha
from g4_electron_box_benchmark import ENERGIES,GEOMS,W
from g4_pai_box_benchmark import MODELS,PHYS,effective_ionisation_models,audit_detail
from g4_electron_box_statistics import ci,div
B=2000
# Fixed ideal local geometry, not actual electronics or anode collection.
AXES=("u","v","w")
METHODS=("A0_CENTROID","A1_SEGMENT","MIDPOINT","ENDPOINT")
WIRE=np.arange(-4,5)
STRIP=np.arange(-8,9)
def keep(z):
    k=np.rint(z[:,0]/3.)
    return (np.abs(z[:,1])<3.)&(np.abs(z[:,0])<=10.)&(np.abs(z[:,2])<=10.)&(np.hypot(z[:,0]-3*k,z[:,1])>.015)
def measures(rep,z,t,weight,n,cut=True):
    # Raw moments per event, after the same ideal gas/wire cut as Heed probe.
    mask=keep(z) if cut else np.ones(len(z),dtype=bool)
    raw=np.bincount(rep,weights=weight,minlength=n)
    r=rep[mask];x=z[mask];q=weight[mask];t=t[mask]
    def add(y):return np.bincount(r,weights=q*y,minlength=n)
    m=np.column_stack([add(np.ones(len(r)))]+[add(x[:,i]) for i in range(3)]+
        [add(x[:,i]**2) for i in range(3)]+[add(t),add(t*t),add(np.abs(x[:,1])>=2.9)])
    hist=[]
    for coord,pitch,axis in ((x[:,0],3.,WIRE),(x[:,2]-.1*x[:,0],1.7,STRIP),(x[:,2]+.1*x[:,0],1.7,STRIP)):
        k=np.rint(coord/pitch).astype(int)-axis[0]
        need(((k>=0)&(k<len(axis))).all(),"proxy bin domain")
        hist.append(np.bincount(r*len(axis)+k,weights=q,minlength=n*len(axis)).reshape(n,len(axis)))
    need(np.allclose(m[:,0],hist[0].sum(axis=1),rtol=1e-12,atol=1e-8),"histogram mass")
    return raw,m,hist
def statistics(m):
    mu=div(m[...,1:4],m[...,0,None])
    rms=np.sqrt(np.maximum(0.,div(m[...,4:7],m[...,0,None])-mu**2))
    t=div(m[...,7],m[...,0])
    tr=np.sqrt(np.maximum(0.,div(m[...,8],m[...,0])-t*t))
    return np.concatenate([mu,rms,t[...,None],tr[...,None],div(m[...,9],m[...,0])[...,None]],axis=-1)
def within(m):
    # charge-weighted within-event spatial RMS, pooled over events.
    centroid=div(m[:,1:4],m[:,0,None])
    varsum=np.where(m[:,0,None]>0,m[:,4:7]-m[:,0,None]*centroid**2,0.)
    return np.sqrt(np.maximum(0.,varsum.sum(axis=0)/m[:,0].sum())) if m[:,0].sum()>0 else np.full(3,np.nan)
def placements(st,n,method,quadrature=32):
    a=st[["u0","v0","w0"]].to_numpy(float);b=st[["u1","v1","w1"]].to_numpy(float)
    t0=st.t0_ns.to_numpy(float);t1=st.t1_ns.to_numpy(float)
    r=st.rep.to_numpy(int)
    e=st.edep_eV.to_numpy(float)-st.niel_eV.to_numpy(float)
    need(np.isfinite(e).all() and (e>=-1e-9).all(),"nonionizing exceeds total deposit")
    q=np.maximum(e,0.)/W
    mid=(a+b)/2;tm=(t0+t1)/2
    if method=="A0_CENTROID":
        w=np.bincount(r,weights=q,minlength=n);valid=w>0
        z=np.column_stack([np.bincount(r,weights=q*mid[:,i],minlength=n)[valid]/w[valid] for i in range(3)])
        t=np.bincount(r,weights=q*tm,minlength=n)[valid]/w[valid]
        return np.flatnonzero(valid),z,t,w[valid]
    if method=="MIDPOINT":return r,mid,tm,q
    if method=="ENDPOINT":return r,b,t1,q
    need(method=="A1_SEGMENT","unknown placement")
    f=(np.arange(quadrature)+.5)/quadrature
    z=(a[:,None,:]+(b-a)[:,None,:]*f[None,:,None]).reshape(-1,3)
    t=(t0[:,None]+(t1-t0)[:,None]*f[None,:]).ravel()
    return np.repeat(r,quadrature),z,t,np.repeat(q/quadrature,quadrature)
def tv(a,b):
    if a.sum()<=0 or b.sum()<=0:return None
    return float(.5*np.abs(a/a.sum()-b/b.sum()).sum())
def asnum(x):
    return float(x) if np.isfinite(x) else None
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    a=ap.parse_args();R=a.root.resolve();g=R/"g4_pai_box_v2";h=R/"electron_delta_probe_v1";out=R/"edep_source_screen_v1"
    need(not out.exists(),"refusing overwrite")
    t0=time.perf_counter()
    plan=json.loads((g/"plan.json").read_text());progress=json.loads((g/"progress.json").read_text());hs=json.loads((h/"summary.json").read_text())
    need(plan["jobs"]==1152 and plan["draws_per_node"]==64,"wrong PAI panel")
    need(sha(g/"jobs.csv")==plan["source_sha256"][str(g/"jobs.csv")],"G4 jobs hash")
    need(sha(h/"plan.json")==hs["plan_sha256"] and hs["node_status_counts"]=={"CLEAN_API_PROBE_ONLY":33},"Heed reference")
    for f,digest in progress["raw_sha256"].items():need(sha(g/f)==digest,"G4 raw hash "+f)
    for f,digest in hs["raw_sha256"].items():need(sha(h/f)==digest,"Heed raw hash "+f)
    jobs=pd.read_csv(g/"jobs.csv",float_precision="round_trip")
    need(len(jobs)==1152 and jobs.seed.is_unique and jobs.event.tolist()==list(range(1152)),"G4 job census")
    steps={}
    for model in MODELS:
        d=g/f"{model}_d1";s=g/f"{model}_s1"
        p=[x for x in progress["performance"] if x["model"]==model and x["repeat"]=="d1"]
        need(len(p)==1 and p[0]["energy_failures"]==p[0]["limit_violations"]==0 and p[0]["output_mode_exact_parity"],"missing detail gate")
        for f in (d/"g4_steps.csv",d/"g4_secondaries.csv",d/"g4_events.csv",d/"run.log",s/"g4_events.csv"):
            need(str(f.relative_to(g)) in progress["raw_sha256"],"unhashed input")
        ev=pd.read_csv(d/"g4_events.csv",float_precision="round_trip")
        need(ev[PHYS].equals(pd.read_csv(s/"g4_events.csv",float_precision="round_trip")[PHYS]),"output parity")
        need(effective_ionisation_models((d/"run.log").read_text(),model)==p[0]["effective_ionisation_models"],"effective model")
        need(audit_detail(d,ev,jobs)==p[0]["detail_audit"],"detail audit")
        st=pd.read_csv(d/"g4_steps.csv",float_precision="round_trip")
        steps[model]=st[st.edep_eV>0].copy()
    out.mkdir()
    rng=np.random.default_rng(2026120708)
    ys=[];ss=[];bins=[];conv=[];event_rows=[]
    metrics=["centroid_u_mm","centroid_v_mm","centroid_w_mm","rms_u_mm","rms_v_mm","rms_w_mm","mean_t_ns","rms_t_ns","near_cathode_fraction"]
    for node in range(18):
        E=ENERGIES[node//3];geom=GEOMS[node%3][0];d=h/f"E{E:06d}_{geom}"
        for name in ("status.csv","electrons.csv","ions.csv"):
            need(str((d/name).relative_to(h)) in hs["raw_sha256"],"unhashed Heed node")
        ht=pd.read_csv(d/"status.csv");el=pd.read_csv(d/"electrons.csv");ion=pd.read_csv(d/"ions.csv")
        need(ht.rep.tolist()==list(range(32)) and not set(ht.seed)&set(jobs.seed),"Heed replicate/seed identity")
        need(np.array_equal(el.groupby("rep").size().reindex(ht.rep,fill_value=0),ht.reported_electrons),"electron census")
        need(np.array_equal(ion.groupby("rep").size().reindex(ht.rep,fill_value=0),ht.reported_ions),"ion census")
        k=el[el.retained==1]
        need(np.array_equal(k.groupby("rep").size().reindex(ht.rep,fill_value=0),ht.kept_electrons),"retained census")
        z=k[["u_mm","v_mm","w_mm"]].to_numpy(float)
        # Preserve original retained flag (cm arithmetic); don't re-cut reference.
        hr,hm,hh=measures(k.rep.to_numpy(int),z,k.t_ns.to_numpy(float),np.ones(len(k)),32,cut=False)
        hy=ht.kept_electrons.to_numpy(float)
        need(np.array_equal(hm[:,0],hy),"reference mass")
        hi=rng.integers(0,32,(B,32));gi=rng.integers(0,64,(B,64))
        hb=statistics(hm[hi].sum(axis=1));h0=statistics(hm.sum(axis=0))
        for model in MODELS:
            st=steps[model][steps[model].node==node]
            for method in METHODS:
                raw,m,hist=measures(*placements(st,64,method),64)
                x=m[:,0];ratio=div(x[gi].mean(axis=1),hy[hi].mean(axis=1))
                rec=dict(model=model,method=method,node=node,E_eV=E,geometry=geom,
                    g4_N=64,heed_N=32,expected_yield_before_cut=float(raw.mean()),expected_yield_after_cut=float(x.mean()),
                    heed_kept_mean=float(hy.mean()),heed_ion_mean=float(ht.reported_ions.mean()),
                    ratio_to_kept=asnum(div(x.mean(),hy.mean())),ratio_ci95=ci(ratio),
                    proxy_zero_fraction=float((x==0).mean()),heed_zero_fraction=float((hy==0).mean()),
                    proxy_variance=float(x.var(ddof=1)),heed_variance=float(hy.var(ddof=1)),
                    retention=asnum(div(x.sum(),raw.sum())),heed_retention=asnum(div(hy.sum(),ht.reported_electrons.sum())),
                    within_rms_u_mm=asnum(within(m)[0]),within_rms_v_mm=asnum(within(m)[1]),within_rms_w_mm=asnum(within(m)[2]),
                    heed_within_rms_u_mm=asnum(within(hm)[0]),heed_within_rms_v_mm=asnum(within(hm)[1]),heed_within_rms_w_mm=asnum(within(hm)[2]))
                ys.append(rec)
                a0=statistics(m.sum(axis=0));ab=statistics(m[gi].sum(axis=1))
                for i,metric in enumerate(metrics):
                    ss.append(dict(model=model,method=method,node=node,E_eV=E,geometry=geom,metric=metric,
                        proxy=asnum(a0[i]),heed=asnum(h0[i]),difference=asnum(a0[i]-h0[i]),ci95=ci(ab[:,i]-hb[:,i])))
                for name,axis,a1,b1 in zip(("nearest_wire","U_projected","V_projected"),(WIRE,STRIP,STRIP),hist,hh):
                    a2=a1.sum(axis=0);b2=b1.sum(axis=0)
                    # Within-event mass width, not number of fired channels.
                    aw=np.sum((a1>=.05*a1.sum(axis=1,keepdims=True))&(a1>0),axis=1)
                    bw=np.sum((b1>=.05*b1.sum(axis=1,keepdims=True))&(b1>0),axis=1)
                    bins.append(dict(model=model,method=method,node=node,E_eV=E,geometry=geom,axis=name,
                        tv_distance=tv(a2,b2),proxy_mean_bins_ge5pct=float(aw.mean()),heed_mean_bins_ge5pct=float(bw.mean()),
                        indices=axis.tolist(),proxy_mass=a2.tolist(),heed_mass=b2.tolist()))
                if method=="A1_SEGMENT":
                    r8,m8,h8=measures(*placements(st,64,method,8),64)
                    conv.append(dict(model=model,node=node,E_eV=E,geometry=geom,
                        relative_retained_mass_difference=asnum(div(abs(m8[:,0].sum()-x.sum()),raw.sum())),
                        wire_tv_8_vs32=tv(h8[0].sum(axis=0),hist[0].sum(axis=0)),
                        U_tv_8_vs32=tv(h8[1].sum(axis=0),hist[1].sum(axis=0)),
                        V_tv_8_vs32=tv(h8[2].sum(axis=0),hist[2].sum(axis=0))))
                event_rows.extend(dict(model=model,method=method,node=node,rep=i,expected_before_cut=float(raw[i]),expected_after_cut=float(x[i])) for i in range(64))
    tab=pd.DataFrame(ys);sp=pd.DataFrame(ss);bh=pd.DataFrame(bins);co=pd.DataFrame(conv)
    for name,t in (("yield",tab),("spatial",sp),("projection",bh),("quadrature",co),("events",pd.DataFrame(event_rows))):
        t.to_csv(out/(name+".csv"),index=False)
    PL.jwrite(out/"summary.json",dict(status="EXPECTED_SOURCE_WEIGHT_SCREEN_NOT_PHYSICS_VALIDATION",
        input_sha256={str(f):sha(f) for f in (g/"plan.json",g/"progress.json",h/"summary.json",Path(__file__).resolve())},
        W_proxy_eV=W,bootstrap_draws=B,model_method_nodes=len(tab),seconds=time.perf_counter()-t0,
        output_sha256={f.name:sha(f) for f in out.glob("*.csv")},
        scope="Independent finite-box Heed retained electron reference 32/node; G4 64/node per model, shared seeds across G4 arms. Expected weight max(Edep-NIEL,0)/28.4, no integer sampling/Fano or incident electron correction. A0 uses all-descendant event weighted centroid, not production group mapping. A1 uniform segments midpoint quadrature; no true collision sites. Gas and virtual wire cuts; retained reference unchanged. Pooled pointwise bootstrap and within-event spatial RMS; nearest-wire and projected coordinate bins are source proxies, NOT induced strips or detector hits. No fitting, LUT2 or K2A run, no physical equivalence gate."))
    a1=tab[tab.method=="A1_SEGMENT"]
    print("A1 expected retained yield / Heed retained mean")
    print(a1.pivot(index=["E_eV","geometry"],columns="model",values="ratio_to_kept").round(3).to_string())
    print("\nA0 vs A1 vs Heed within-event spatial RMS (mm), PAI")
    print(tab[(tab.model=="PAI")&tab.method.isin(["A0_CENTROID","A1_SEGMENT"])][["E_eV","geometry","method","within_rms_u_mm","within_rms_v_mm","within_rms_w_mm","heed_within_rms_u_mm","heed_within_rms_v_mm","heed_within_rms_w_mm"]].round(4).to_string(index=False))
    print("\nMean projected-bin TV by model and method (unweighted node mean)")
    print(bh.groupby(["model","method","axis"]).tv_distance.mean().unstack().round(4).to_string())
    print("\nMax 8-vs-32 quadrature discrepancies",co.select_dtypes(include=[np.number]).drop(columns=["node","E_eV"]).max().to_dict())
    print("REPORT",out/"summary.json")
if __name__=="__main__":main()
