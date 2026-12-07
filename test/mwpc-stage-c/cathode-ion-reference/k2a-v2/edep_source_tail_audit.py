#!/usr/bin/env python3
"""Read-only tail/escape and electron-accounting audit of the fresh midpoint panel."""
import json,argparse,time
from pathlib import Path
import numpy as np
import pandas as pd
from electron_heed_domain_scan import PL,need,sha
from g4_pai_box_benchmark import MODELS,ENERGIES,GEOMS,W
from edep_source_screen import placements,measures,asnum
from g4_electron_box_statistics import ci,div
B=4000
def stats(x):
    x=np.asarray(x,float);n=len(x);s=x.sum();k=int(np.ceil(.05*n))
    return dict(mean=float(x.mean()),sem=float(x.std(ddof=1)/np.sqrt(n)),zero=float((x==0).mean()),
        quantiles=np.quantile(x,[.5,.9,.95,.99,1]).tolist(),
        top5_share=asnum(div(np.sort(x)[-k:].sum(),s)),top1_share=asnum(div(x.max(),s)),
        effective_weighted_events=asnum(div(s*s,(x*x).sum())))
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.home()/ "na6p/primary_lut_2100_runs")
    a=ap.parse_args();R=a.root.resolve();src=R/"edep_source_holdout_v1";old=R/"electron_delta_probe_v1";out=R/"edep_source_tail_audit_v1"
    need(not out.exists(),"refusing overwrite")
    t0=time.perf_counter()
    s=json.loads((src/"summary.json").read_text());p=json.loads((src/"plan.json").read_text())
    hs=json.loads((old/"summary.json").read_text())
    need(s["status"]=="FRESH_MIDPOINT_SCREEN_COMPLETE_NOT_DETECTOR_VALIDATION" and s["n"]==p["n"]==512,"holdout census")
    need(sha(src/"plan.json")==s["plan_sha256"],"holdout plan hash")
    for name,digest in s["output_sha256"].items():need(sha(src/name)==digest,"changed derived file "+name)
    for name,digest in s["raw_sha256"].items():need(sha(src/name)==digest,"changed raw file "+name)
    for name,digest in hs["raw_sha256"].items():need(sha(old/name)==digest,"old Heed raw hash "+name)
    jobs=pd.read_csv(src/"jobs.csv",float_precision="round_trip");n=s["n"]
    need(len(jobs)==18*n and jobs.seed.is_unique,"job census")
    prev=pd.read_csv(src/"yield.csv");need(len(prev)==54,"yield table census")
    evs={};sts={}
    for model in MODELS:
        d=src/model
        for f in ("g4_events.csv","g4_steps.csv"):need(str((d/f).relative_to(src)) in s["raw_sha256"],"missing input hash")
        evs[model]=pd.read_csv(d/"g4_events.csv",float_precision="round_trip")
        st=pd.read_csv(d/"g4_steps.csv",float_precision="round_trip")
        sts[model]=st[st.edep_eV>0].copy()
    out.mkdir();rng=np.random.default_rng(2026120722)
    rows=[];tails=[];account=[];refstat=[]
    for j in p["heed_jobs"]:
        node=j["node"];E=j["E_eV"];geom=j["geometry"];ident=j["id"]
        h=pd.read_csv(src/ident/"status.csv");hp=pd.read_csv(old/ident/"status.csv")
        for d,summary,table in ((src,s,h),(old,hs,hp)):
            need(str(Path(ident)/"status.csv") in summary["raw_sha256"],"missing Heed hash")
            need(table.rep.tolist()==list(range(len(table))),"reference order")
        need(len(h)==n and len(hp)==32 and not set(h.seed)&set(hp.seed),"Heed census/disjoint seeds")
        y=h.kept_electrons.to_numpy(float);yold=hp.kept_electrons.to_numpy(float)
        ni=h.reported_ions.to_numpy(float);ne=h.reported_electrons.to_numpy(float)
        need((ne==y+h.outside_gas+h.inside_wire).all(),"retention identity")
        refstat.append(dict(node=node,E_eV=E,geometry=geom,old_kept_mean=float(yold.mean()),new_kept_mean=float(y.mean()),
            old_top5_share=stats(yold)["top5_share"],**stats(y)))
        hi=rng.integers(0,n,(B,n));gi=rng.integers(0,n,(B,n))
        # A deterministic cut in units of W, not a claimed physical containment classifier.
        # Near-exit rare event analysis uses absolute yield caps as well as a 10% capacity cap.
        caps=sorted(set([1.,5.,20.,100.,.1*E/W]))
        acc=dict(node=node,E_eV=E,geometry=geom,heed_ion_mean=float(ni.mean()),heed_reported_mean=float(ne.mean()),
            heed_kept_mean=float(y.mean()),mean_e_minus_i=float((ne-ni).mean()),frac_e_minus_i_eq1=float((ne-ni==1).mean()),
            frac_e_minus_i_eq0=float((ne-ni==0).mean()),mean_outside=float(h.outside_gas.mean()),mean_inside_wire=float(h.inside_wire.mean()),
            frac_kept_zero=float((y==0).mean()),frac_kept_le1=float((y<=1).mean()))
        account.append(acc)
        for model in MODELS:
            ev=evs[model][evs[model].node==node].sort_values("rep")
            st=sts[model][sts[model].node==node]
            need(ev.rep.tolist()==list(range(n)),"G4 event order")
            raw,m,_=measures(*placements(st,n,"MIDPOINT"),n)
            x=m[:,0];expected=prev[(prev.model==model)&(prev.node==node)]
            need(len(expected)==1 and np.isclose(x.mean(),expected.proxy_mean.iloc[0],rtol=1e-12,atol=1e-8)
                 and np.isclose(y.mean(),expected.heed_mean.iloc[0],rtol=1e-12,atol=1e-8),"prior midpoint yield mismatch")
            esc=ev.escape_eV.to_numpy(float);contained=esc<=.1
            full=ev.edep_eV.to_numpy(float)
            need(np.all(np.abs(E-full-esc)<=np.maximum(.1,1e-6*E)),"G4 energy balance")
            # Final stopped e- deposition is an observable of the G4 tracking prescription,
            # not necessarily pure excitation or pure ionization. Do not subtract it.
            terminal=st[(st.pdg==11)&(st.T1_eV<=.1)&(st.world_exit==0)]
            tq=np.bincount(terminal.rep.to_numpy(int),weights=terminal.edep_eV.to_numpy(float),minlength=n)
            row=dict(model=model,node=node,E_eV=E,geometry=geom,**stats(x),
                heed_mean=float(y.mean()),heed_sem=stats(y)["sem"],heed_top5_share=stats(y)["top5_share"],
                heed_effective_weighted_events=stats(y)["effective_weighted_events"],
                g4_contained_fraction=float(contained.mean()),g4_contained_yield_contribution=float(x[contained].sum()/n),
                g4_escape_yield_contribution=float(x[~contained].sum()/n),
                g4_mean_escaped_eV=float(esc.mean()),g4_mean_terminal_step_dep_eV=float(tq.mean()),
                g4_retained_loss=float((raw-x).mean()),
                mean_difference=float(x.mean()-y.mean()),mean_difference_ci95=ci(x[gi].mean(axis=1)-y[hi].mean(axis=1)))
            rows.append(row)
            for cap in caps:
                xc=np.minimum(x,cap);yc=np.minimum(y,cap);xt=x-xc;yt=y-yc
                dc=xc[gi].mean(axis=1)-yc[hi].mean(axis=1)
                dt=xt[gi].mean(axis=1)-yt[hi].mean(axis=1)
                need(np.isclose((xc-yc.mean()).mean()+(xt-yt.mean()).mean(),x.mean()-y.mean()),"tail decomposition identity")
                tails.append(dict(model=model,node=node,E_eV=E,geometry=geom,cap_electrons=cap,
                    g4_above_fraction=float((x>cap).mean()),heed_above_fraction=float((y>cap).mean()),
                    g4_capped_mean=float(xc.mean()),heed_capped_mean=float(yc.mean()),
                    capped_difference=float(xc.mean()-yc.mean()),capped_difference_ci95=ci(dc),
                    g4_excess_mean=float(xt.mean()),heed_excess_mean=float(yt.mean()),
                    excess_difference=float(xt.mean()-yt.mean()),excess_difference_ci95=ci(dt)))
    tab=pd.DataFrame(rows);ta=pd.DataFrame(tails);ac=pd.DataFrame(account);rf=pd.DataFrame(refstat)
    for name,t in (("g4_tail",tab),("cap_decomposition",ta),("heed_accounting",ac),("heed_reference_tail",rf)):
        t.to_csv(out/(name+".csv"),index=False)
    PL.jwrite(out/"summary.json",dict(status="TAIL_AND_ACCOUNTING_DIAGNOSTIC_NOT_CAUSAL_VALIDATION",
        inputs={str(f):sha(f) for f in (src/"summary.json",src/"plan.json",old/"summary.json",Path(__file__).resolve())},
        bootstrap_draws=B,seconds=time.perf_counter()-t0,output_sha256={f.name:sha(f) for f in out.glob("*.csv")},
        scope="No new transport. Fixed W and midpoint weights; split mean exactly into capped contribution and upper excess, absolute caps diagnostic, not escape labels. G4 containment uses total escaped kinetic energy; Heed API lacks energy ledger, no containment inference. Heed reported e minus ion count is API accounting, not event-wise incident electron identity. Terminal-step deposit includes all local losses, no subtraction. Pointwise independent event bootstrap, no simultaneous inference or fit."))
    print("Heed near-exit tail: old/new independent means, effective weighted events, top5 share")
    print(rf[rf.geometry=="NEAR_EXIT_OUTWARD"][["E_eV","old_kept_mean","new_kept_mean","effective_weighted_events","top5_share","quantiles"]].to_string(index=False))
    print("\nHeed electron/ion accounting")
    print(ac[["E_eV","geometry","heed_ion_mean","heed_reported_mean","heed_kept_mean","mean_e_minus_i","frac_kept_zero"]].round(4).to_string(index=False))
    print("\nSTANDARD tail/escape summary")
    print(tab[tab.model=="STANDARD"][["E_eV","geometry","mean","heed_mean","top5_share","heed_top5_share","g4_contained_fraction","g4_contained_yield_contribution","g4_escape_yield_contribution","g4_mean_terminal_step_dep_eV"]].round(4).to_string(index=False))
    print("\nNear exit: split difference at fixed 20-electron cap (all three models)")
    print(ta[(ta.geometry=="NEAR_EXIT_OUTWARD")&(ta.cap_electrons==20.)][["model","E_eV","g4_above_fraction","heed_above_fraction","capped_difference","excess_difference","capped_difference_ci95","excess_difference_ci95"]].to_string(index=False))
    print("REPORT",out/"summary.json")
if __name__=="__main__":main()
