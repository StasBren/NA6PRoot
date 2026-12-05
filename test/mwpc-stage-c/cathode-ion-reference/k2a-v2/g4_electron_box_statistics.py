#!/usr/bin/env python3
"""Read-only electron gas-box statistical and spatial diagnostic.
No sampling of production ionization; event-level bootstrap, not ion-level.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from electron_heed_domain_scan import PL,need,sha

B=4000
W=28.4
AXES=["u","v","w"]

def ci(x):
    x=np.asarray(x,dtype=float)
    return np.quantile(x,[.025,.975],axis=0).tolist() if np.isfinite(x).all() else None

def div(a,b):
    a,b=np.broadcast_arrays(a,b)
    return np.divide(a,b,out=np.full(a.shape,np.nan),where=b>0)

def moments(rep,xyz,weight,n,extra=None):
    # Each row contributes raw weighted moments to its independent event.
    need(np.isfinite(xyz).all() and np.isfinite(weight).all() and (weight>=0).all(),"bad spatial input")
    def sumby(q):return np.bincount(rep,weights=q,minlength=n)
    second=xyz*xyz if extra is None else xyz*xyz+extra
    return np.column_stack([sumby(weight)]+[sumby(weight*xyz[:,j]) for j in range(3)]+
        [sumby(weight*second[:,j]) for j in range(3)]+
        [sumby(weight*(np.abs(xyz[:,1])>=2.9)),sumby(weight*(np.abs(xyz[:,1])>3.))])

def spatial(x):
    mu=div(x[...,1:4],x[...,0,None])
    rms=np.sqrt(np.maximum(0.,div(x[...,4:7],x[...,0,None])-mu*mu))
    return np.concatenate([mu,rms,div(x[...,7:9],x[...,0,None])],axis=-1)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    a=ap.parse_args();R=a.root.resolve();g=R/"g4_electron_box_v2";h=R/"electron_delta_probe_v1";out=R/"g4_electron_box_statistics_v1"
    need(not out.exists(),"refusing overwrite")
    s=json.loads((g/"summary.json").read_text());p=json.loads((g/"plan.json").read_text());hs=json.loads((h/"summary.json").read_text())
    need(s["events"]==9216 and s["nodes"]==72 and s["energy_balance_failed"]==s["step_limit_exceeded"]==0,"benchmark numerical gates")
    need(all(x["byte_identical"] for x in s["baseline_replay"].values()),"baseline parity")
    need(sha(g/"plan.json")==s["plan_sha256"] and sha(h/"plan.json")==hs["plan_sha256"],"plan hashes")
    need(sha(h/"summary.json")==p["source_sha256"][str(h/"summary.json")],"Heed summary identity")
    need(p["proxy_W_eV"]==W and p["N"]==128,"plan configuration")
    for f,digest in s["raw_sha256"].items():need(sha(g/f)==digest,"changed G4 output "+f)
    for f,digest in hs["raw_sha256"].items():need(sha(h/f)==digest,"changed Heed output "+f)
    js=pd.read_csv(g/"jobs.csv",float_precision="round_trip");need(len(js)==2304 and js.seed.is_unique and js.event.is_unique,"jobs census")
    names=["BASELINE","STEP_005","LOWEST_100","CUT_REFINED"];need(set(names)==set(p["configs"]),"configuration census");evs={};steps={}
    for name in names:
        ev=pd.read_csv(g/name/"events.csv",float_precision="round_trip").sort_values("event")
        st=pd.read_csv(g/name/"g4_steps.csv",float_precision="round_trip")
        need(np.array_equal(ev[js.columns].to_numpy(),js.to_numpy()) and ev.balance_ok.all(),"event identity")
        need(np.allclose(st.groupby("event").edep_eV.sum().reindex(ev.event),ev.edep_eV,rtol=1e-12,atol=1e-7),"deposit parity")
        evs[name]=ev;steps[name]=st[st.edep_eV>0].copy()
    rng=np.random.default_rng(2026120519);rows=[];sp=[];pairs=[];event_rows=[]
    labels=["centroid_u_mm","centroid_v_mm","centroid_w_mm","rms_u_mm","rms_v_mm","rms_w_mm","abs_v_ge_2p9_fraction","abs_v_gt_3_fraction"]
    for node in range(18):
        ref=p["reference"][str(node)];E=ref["E_eV"];geom=ref["geometry"];d=h/f"E{E:06d}_{geom}"
        ht=pd.read_csv(d/"status.csv");ion=pd.read_csv(d/"ions.csv");el=pd.read_csv(d/"electrons.csv")
        need(ht.rep.tolist()==list(range(32)),"Heed reps")
        need(not set(ht.seed).intersection(js.seed),"G4/Heed seed overlap")
        need(np.array_equal(ion.groupby("rep").size().reindex(ht.rep,fill_value=0),ht.reported_ions),"ion count")
        need(np.array_equal(el.groupby("rep").retained.sum().reindex(ht.rep,fill_value=0),ht.kept_electrons),"kept electron count")
        hi=rng.integers(0,32,size=(B,32));gi=rng.integers(0,128,size=(B,128))
        y=ht.reported_ions.to_numpy(float);hy=y[hi].mean(axis=1)
        hx={}
        for label,t in [("HEED_IONS",ion),("HEED_KEPT_ELECTRONS",el[el.retained==1])]:
            z=t[["u_mm","v_mm","w_mm"]].to_numpy(float)
            m=moments(t.rep.to_numpy(int),z,np.ones(len(t)),32)
            hx[label]=(spatial(m.sum(axis=0)),spatial(m[hi].sum(axis=1)))
        vals={}
        for name in names:
            ev=evs[name].loc[evs[name].node==node].sort_values("rep")
            need(ev.rep.tolist()==list(range(128)),"G4 reps")
            x=ev.edep_eV.to_numpy(float)/W;vals[name]=x
            xb=x[gi].mean(axis=1);ratio=div(xb,hy)
            rec=dict(config=name,node=node,E_eV=E,geometry=geom,proxy_mean=float(x.mean()),heed_ion_mean=float(y.mean()),
                ratio=float(x.mean()/y.mean()),ratio_ci95=ci(ratio),ratio_bootstrap_undefined=int((~np.isfinite(ratio)).sum()),
                mean_difference_ci95=ci(xb-hy),g4_zero_fraction=float((x==0).mean()),heed_zero_ion_fraction=float((y==0).mean()),
                g4_full_deposit_fraction=float(np.isclose(ev.edep_eV,E,rtol=0,atol=.1).mean()),
                g4_proxy_variance=float(x.var(ddof=1)),heed_ion_variance=float(y.var(ddof=1)),
                g4_proxy_quantiles=np.quantile(x,[.5,.9,.95,.99]).tolist(),heed_ion_quantiles=np.quantile(y,[.5,.9,.95,.99]).tolist(),
                g4_top5pct_share=float(np.sort(x)[-7:].sum()/x.sum()),heed_top2of32_share=float(np.sort(y)[-2:].sum()/y.sum()),
                primary_length_mean_mm=float(ev.primary_length_mm.mean()))
            rec["ratio_ci_excludes_one"]=None if rec["ratio_ci95"] is None else bool(rec["ratio_ci95"][0]>1 or rec["ratio_ci95"][1]<1)
            rows.append(rec)
            st=steps[name].loc[steps[name].node==node]
            z0=st[["u0","v0","w0"]].to_numpy(float);z1=st[["u1","v1","w1"]].to_numpy(float)
            w=st.edep_eV.to_numpy(float);rep=st.rep.to_numpy(int);mid=(z0+z1)/2
            for method,z,extra in [("ENDPOINT",z1,None),("MIDPOINT",mid,None),("SEGMENT_MOMENTS",mid,(z1-z0)**2/12)]:
                m=moments(rep,z,w,128,extra)
                need(np.allclose(m[:,0],ev.edep_eV,rtol=1e-12,atol=1e-7),"moment weight identity")
                a0=spatial(m.sum(axis=0));ab=spatial(m[gi].sum(axis=1))
                for hlabel,(h0,hb) in hx.items():
                    # Segment boundary fractions are midpoint indicators, not exact segment integrals.
                    for j,metric in enumerate(labels):
                        if method=="SEGMENT_MOMENTS" and j>=6:continue
                        sp.append(dict(config=name,node=node,E_eV=E,geometry=geom,method=method,reference=hlabel,metric=metric,
                            g4=float(a0[j]),heed=float(h0[j]),difference=float(a0[j]-h0[j]),difference_ci95=ci(ab[:,j]-hb[:,j])))
            event_rows.extend(dict(config=name,node=node,rep=int(i),proxy=float(v)) for i,v in enumerate(x))
        for prev,nxt in zip(names,names[1:]):
            x,y0=vals[nxt],vals[prev];delta=x-y0
            # Same injection seed per replicate across settings; not the same physical trajectory.
            pairs.append(dict(node=node,E_eV=E,geometry=geom,from_config=prev,to_config=nxt,mean_delta=float(delta.mean()),
                paired_delta_ci95=ci(delta[gi].mean(axis=1)),ratio=float(x.mean()/y0.mean()),
                paired_ratio_ci95=ci(div(x[gi].mean(axis=1),y0[gi].mean(axis=1)))))
    out.mkdir();tab=pd.DataFrame(rows);tab.to_csv(out/"yield.csv",index=False);pd.DataFrame(sp).to_csv(out/"spatial.csv",index=False)
    pd.DataFrame(pairs).to_csv(out/"settings_sensitivity.csv",index=False)
    pd.DataFrame(event_rows).to_csv(out/"g4_proxy_events.csv",index=False)
    PL.jwrite(out/"summary.json",dict(status="EXPLORATORY_EVENT_BOOTSTRAP_NOT_SOURCE_VALIDATION",bootstrap_draws=B,
        nodes=len(rows),spatial_rows=len(sp),yield_rows=rows,settings_pairs=pairs,
        scope="Pointwise percentile bootstrap intervals, 128 G4 and 32 Heed independent events per node; common seeds paired only among G4 settings, no multiple comparison correction. Ratios Edep/28.4eV versus Heed ion counts, not primary multiplicity validation; variance of continuous proxy excludes Fano and thermalization fluctuations. Spatial pooled Edep-weighted moments vs ion or retained-electron count moments. No equality of observables implied. Near-cathode indicator abs(v)>=2.9 includes outside; reported separately. No production change or new transport.",
        input_sha256={str(f):sha(f) for f in (g/"summary.json",g/"plan.json",h/"summary.json",Path(__file__).resolve())}))
    print(tab[["config","E_eV","geometry","ratio","ratio_ci95","g4_full_deposit_fraction","g4_top5pct_share","heed_top2of32_share"]].to_string(index=False))
    print("REFINED MIDPOINT vs HEED IONS")
    st=pd.DataFrame(sp);print(st[(st.config=="CUT_REFINED")&(st.method=="MIDPOINT")&(st.reference=="HEED_IONS")].pivot(index=["E_eV","geometry"],columns="metric",values="difference").to_string())
    print("REPORT",out/"summary.json")
if __name__=="__main__":main()
