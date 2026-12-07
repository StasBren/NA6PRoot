#!/usr/bin/env python3
"""Exact finite-LUT2 birth moments of midpoint source; no sampled avalanches or K2A."""
import argparse,json,time
from pathlib import Path
import numpy as np
import pandas as pd
from electron_heed_domain_scan import PL,need,sha
from edep_source_screen import placements,keep,asnum
from g4_electron_box_statistics import ci,div
from full_crossing_lut2_validation import Pools,lut_paths

B=4000
LAWS=("ROUND","BINOMIAL_F02","POISSON")
def pool_arrays(lut):
    pools=Pools(lut)
    x=[pools.cell_stats(c) for c in range(pools.ncell)]
    return np.array([v["p_zero"] for v in x]),np.array([v["mean_q"] for v in x]),np.array([v["var_q"]+v["mean_q"]**2 for v in x])

def cells(lut,z):
    k=np.rint(z[:,0]/3.)
    u=z[:,0]-3*k;v=z[:,1]
    need(np.isfinite(z).all() and (np.abs(u)<=1.5+1e-12).all() and (np.abs(v)<3).all()
        and (np.hypot(.1*u,.1*v)>.0015).all(),"start outside local LUT domain")
    su,sv=PL.fold_signs(u,v,lut.grid.fold)
    c=lut.grid.cell(su*u,sv*v)
    return c

def aggregates(lut,r,z,w,n,arrays):
    c=cells(lut,z);p0,m,m2=arrays
    def add(x):return np.bincount(r,weights=w*x,minlength=n)
    return dict(N=add(np.ones(len(r))),surv=add(1-p0[c]),birth=add(m[c]),second=add(m2[c]),
        fixed_var=add(np.maximum(0,m2[c]-m[c]**2)),fixed_surv_var=add(p0[c]*(1-p0[c])),
        log_p0=np.bincount(r,weights=w*np.log(np.maximum(p0[c],np.finfo(float).tiny)),minlength=n),
        any_p0zero=np.bincount(r,weights=w*(p0[c]==0),minlength=n)>0,
        surface=add(3-np.abs(z[:,1])<=.001))

def law(mu,F):
    # Exact integer law with E[N]=mu; not fitted Fano physics.
    if F=="ROUND":
        lo=np.floor(mu);f=mu-lo
        return f*(1-f),lambda p:p**lo*(1-f+f*p)
    if F=="BINOMIAL_F02":
        k=np.maximum(1,np.ceil(mu/.8))
        p=mu/k
        return mu*(1-p),lambda z:(1-p+p*z)**k
    if F=="POISSON":
        return mu,lambda p:np.exp(mu*(p-1))
    raise RuntimeError(F)

def candidate(a,F):
    mu=a["N"];v,pgf=law(mu,F)
    g=np.divide(a["birth"],mu,out=np.zeros_like(mu),where=mu>0)
    g2=np.divide(a["second"],mu,out=np.zeros_like(mu),where=mu>0)
    s=np.divide(a["surv"],mu,out=np.zeros_like(mu),where=mu>0)
    return dict(N_mean=mu,N_var=v,survival_mean=a["surv"],survival_var=mu*s*(1-s)+v*s*s,
        birth_mean=a["birth"],birth_var=mu*np.maximum(0,g2-g*g)+v*g*g,
        zero_birth_prob=pgf(1-s),surface=a["surface"])

def reference(a):
    return dict(N_mean=a["N"],N_var=np.zeros_like(a["N"]),survival_mean=a["surv"],survival_var=a["fixed_surv_var"],
        birth_mean=a["birth"],birth_var=a["fixed_var"],zero_birth_prob=np.where(a["any_p0zero"],0.,np.exp(a["log_p0"])),surface=a["surface"])

def mixed(x,key):
    # Uniform empirical mixture over independent injection events.
    m=x[key+"_mean"];v=x[key+"_var"]
    return float(m.mean()),float(v.mean()+m.var(ddof=0))

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    a=ap.parse_args();R=a.root.resolve();src=R/"edep_source_holdout_v1";tail=R/"edep_source_tail_audit_v1";out=R/"edep_lut2_birth_screen_v1"
    need(not out.exists(),"refusing overwrite")
    t0=time.perf_counter()
    s=json.loads((src/"summary.json").read_text());p=json.loads((src/"plan.json").read_text());ts=json.loads((tail/"summary.json").read_text())
    need(s["status"]=="FRESH_MIDPOINT_SCREEN_COMPLETE_NOT_DETECTOR_VALIDATION" and ts["status"]=="TAIL_AND_ACCOUNTING_DIAGNOSTIC_NOT_CAUSAL_VALIDATION","previous diagnostics missing")
    need(sha(src/"plan.json")==s["plan_sha256"] and sha(src/"summary.json")==ts["inputs"][str(src/"summary.json")],"input provenance")
    for name,digest in s["output_sha256"].items():need(sha(src/name)==digest,"holdout report changed "+name)
    for name,digest in ts["output_sha256"].items():need(sha(tail/name)==digest,"tail report changed "+name)
    for name,digest in s["raw_sha256"].items():
        if name.startswith("STANDARD/") or name.startswith("E"):need(sha(src/name)==digest,"raw input changed "+name)
    ld,kd=lut_paths(R);lut=PL.LUT(ld,"cell");arrays=pool_arrays(lut)
    n=s["n"];need(n==512,"unexpected sample size")
    st=pd.read_csv(src/"STANDARD/g4_steps.csv",float_precision="round_trip");st=st[st.edep_eV>0]
    prior=pd.read_csv(src/"yield.csv");prior=prior[prior.model=="STANDARD"].set_index("node")
    rng=np.random.default_rng(2026120729);rows=[];events=[]
    out.mkdir()
    for j in p["heed_jobs"]:
        node=j["node"];ident=j["id"]
        el=pd.read_csv(src/ident/"electrons.csv",float_precision="round_trip");ht=pd.read_csv(src/ident/"status.csv")
        el=el[el.retained==1]
        need(ht.rep.tolist()==list(range(n)) and np.array_equal(el.groupby("rep").size().reindex(ht.rep,fill_value=0),ht.kept_electrons),"Heed retained census")
        r=el.rep.to_numpy(int);z=el[["u_mm","v_mm","w_mm"]].to_numpy(float)
        h=reference(aggregates(lut,r,z,np.ones(len(z)),n,arrays))
        rr,zz,tt,q=placements(st[st.node==node],n,"MIDPOINT")
        good=keep(zz);g=aggregates(lut,rr[good],zz[good],q[good],n,arrays)
        need(np.isclose(g["N"].mean(),prior.loc[node,"proxy_mean"],rtol=1e-12,atol=1e-8) and np.isclose(h["N_mean"].mean(),prior.loc[node,"heed_mean"],rtol=1e-12,atol=1e-8),"holdout mean reconstruction")
        hi=rng.integers(0,n,(B,n));gi=rng.integers(0,n,(B,n))
        hmean=h["birth_mean"][hi].mean(axis=1)
        for name in LAWS:
            x=candidate(g,name)
            for key in ("N_mean","N_var","survival_mean","survival_var","birth_mean","birth_var","zero_birth_prob"):
                need(np.isfinite(x[key]).all() and (x[key]>=-1e-10).all(),"nonphysical moment "+key)
            need((x["zero_birth_prob"]<=1+1e-10).all(),"zero probability")
            nm,nv=mixed(x,"N");hn,hv=mixed(h,"N")
            bm,bv=mixed(x,"birth");hm,hbv=mixed(h,"birth")
            sm,sv=mixed(x,"survival");hsm,hsv=mixed(h,"survival")
            ratio=div(x["birth_mean"][gi].mean(axis=1),hmean)
            interval=ci(ratio)
            rows.append(dict(node=node,E_eV=j["E_eV"],geometry=j["geometry"],law=name,
                candidate_N=nm,heed_N=hn,candidate_N_var=nv,heed_N_var=hv,N_var_ratio=asnum(div(nv,hv)),
                candidate_surv=sm,heed_surv=hsm,candidate_surv_var=sv,heed_surv_var=hsv,
                candidate_birth_fC=bm,heed_birth_fC=hm,birth_ratio=asnum(div(bm,hm)),birth_ratio_ci95=interval,
                candidate_birth_var=bv,heed_birth_var=hbv,birth_var_ratio=asnum(div(bv,hbv)),
                candidate_zero_birth=float(x["zero_birth_prob"].mean()),heed_zero_birth=float(h["zero_birth_prob"].mean()),
                candidate_surface_fraction=asnum(div(x["surface"].sum(),x["N_mean"].sum())),
                heed_surface_fraction=asnum(div(h["surface"].sum(),h["N_mean"].sum()))))
            for i in range(n):
                events.append(dict(node=node,rep=i,law=name,**{"candidate_"+k:float(v[i]) for k,v in x.items()},
                    **{"heed_"+k:float(v[i]) for k,v in h.items()}))
    tab=pd.DataFrame(rows);tab.to_csv(out/"nodes.csv",index=False);pd.DataFrame(events).to_csv(out/"events.csv",index=False)
    PL.jwrite(out/"summary.json",dict(status="EXACT_FROZEN_LUT2_BIRTH_MOMENTS_DIAGNOSTIC",nodes=len(tab),bootstrap_draws=B,
        input_sha256={str(f):sha(f) for f in (src/"summary.json",src/"plan.json",tail/"summary.json",ld/"lut.json",ld/"lut.npz",Path(__file__).resolve())},
        output_sha256={f.name:sha(f) for f in out.glob("*.csv")},seconds=time.perf_counter()-t0,
        scope="Exact finite-cell-pool conditional moments, independent avalanches; STANDARD fixed midpoint expected post-cut N, no added incident electron. N law stochastic rounding, binomial ceil(mu/.8) and p=mu/k (variance approximately .2mu except small means), or Poisson; sensitivity only, not calibrated Fano law. Conditional iid location marks weighted by step deposit; Heed fixed retained starts. Mixture variance = mean conditional variance + empirical population variance of conditional mean. Pointwise independent-injection bootstrap of expected birth ratio, no pool/training uncertainty. Frozen surface-cell deficit unresolved, report <=1um mass. No K2A, strip hits, electronics or experimental validation."))
    print("Expected birth ratios (same for all three count laws); frozen LUT2")
    print(tab[tab.law=="ROUND"][["E_eV","geometry","candidate_N","heed_N","birth_ratio","birth_ratio_ci95","candidate_surface_fraction","heed_surface_fraction"]].to_string(index=False))
    print("\nPrimary-count variance ratio: candidate / Heed")
    print(tab.pivot(index=["E_eV","geometry"],columns="law",values="N_var_ratio").round(4).to_string())
    print("\nAvalanche birth variance ratio: candidate / Heed")
    print(tab.pivot(index=["E_eV","geometry"],columns="law",values="birth_var_ratio").round(4).to_string())
    print("\nProbability of zero avalanche birth, binomial F~.2 (diagnostic)")
    print(tab[tab.law=="BINOMIAL_F02"][["E_eV","geometry","candidate_zero_birth","heed_zero_birth"]].round(5).to_string(index=False))
    print("REPORT",out/"summary.json")
if __name__=="__main__":main()
