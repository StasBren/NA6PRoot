#!/usr/bin/env python3
"""Audit momentum-resolved multiplicity and historical spatial templates.
Condition on actual held-out native Heed cluster positions and sizes. No
rate/multiplicity sampling in the spatial arm, no new Heed, no fit.
"""
import argparse,json,sys,time
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"primary-lut"))
import primary_lut as PL
from muon_rate_candidate import load_scan

def need(ok,msg):
    if not ok:raise RuntimeError(msg)
def sha(p):return PL.sha256(p)
def describe(x):
    x=np.asarray(x,float)
    if not len(x):return dict(n=0)
    need(np.isfinite(x).all(),"nonfinite values")
    return dict(n=len(x),mean=float(x.mean()),p50=float(np.quantile(x,.5)),p90=float(np.quantile(x,.9)),
                p99=float(np.quantile(x,.99)),max=float(x.max()))
def ks(a,b):
    a=np.sort(np.asarray(a,float));b=np.sort(np.asarray(b,float))
    if not len(a) or not len(b):return None
    x=np.r_[a,b]
    return float(np.max(np.abs(np.searchsorted(a,x,"right")/len(a)-np.searchsorted(b,x,"right")/len(b))))
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    ap.add_argument("--tag",default="v1")
    a=ap.parse_args();R=a.root.resolve();out=R/("muon_spatial_template_audit_"+a.tag)
    need(not out.exists(),"refusing overwrite")
    ld=R/"lut_20261130T190842Z";d=R/"muon_ionization_calibration_native_v1"
    cand=R/"muon_rate_candidate_v1";ma=R/"muon_multiplicity_audit_v1"
    seal=json.loads((R/"fast10k_pilot100_v1/manifest.json").read_text())
    for k,n in (("lut_json_sha256","lut.json"),("lut_npz_sha256","lut.npz"),("ionization_npz_sha256","ionization.npz")):
        need(sha(ld/n)==seal[k],"frozen LUT mismatch")
    old=PL.LUT(ld,"cell").ion
    m=json.loads((ma/"summary.json").read_text())
    need(m["status"]=="MULTIPLICITY_COMPARISON_DIAGNOSTIC_NO_FREEZE","multiplicity status")
    for f,h in m["sha256"].items():need(sha(f)==h,"multiplicity input changed "+f)
    # Report by-bin and group-resolved mean/variance scores, not just cancellation-prone aggregate.
    tab=pd.read_csv(ma/"per_group.csv")
    need(len(tab)==3*(34+32+128),"multiplicity group census")
    need(not tab.duplicated(["dataset","cohort","bg","model"]).any(),"duplicate group")
    mult={}
    for ds,b in m["by_bg_bin"].items():
        mult[ds]={}
        for model in ("HISTORICAL_POOL","NEW_GLOBAL_POOL","NEW_MOMENTUM_MIXTURE"):
            g=tab[(tab.dataset==ds)&(tab.model==model)]
            mu=g.observed_electrons_mean.to_numpy();v=g.observed_electrons_var.to_numpy()
            delta=g.expected_electrons_mean.to_numpy()/np.where(mu>0,mu,np.nan)-1
            vard=g.expected_electrons_var.to_numpy()/np.where(v>0,v,np.nan)-1
            bins=[(int(i),z[model]["mean_delta"],z[model]["within_group_variance_delta"]) for i,z in b.items()]
            mult[ds][model]=dict(equal_bin_rms_mean=float(np.sqrt(np.mean([x[1]**2 for x in bins]))),
                equal_bin_rms_variance=float(np.sqrt(np.mean([x[2]**2 for x in bins]))),
                group_rms_mean=float(np.sqrt(np.nanmean(delta**2))),
                group_median_abs_variance_delta=float(np.nanmedian(np.abs(vard))),
                bins=[dict(bg_bin=i,mean_delta=x,variance_delta=y) for i,x,y in sorted(bins)])
    q,plan=load_scan(d,ld)
    need(len(q)==3840 and plan["candidate_sha256"]==sha(cand/"model.json"),"native census/model")
    panel=pd.read_csv(d/"panel.csv")
    need(sha(d/"panel.csv")==plan["panel_sha256"] and len(panel)==128,"panel identity")
    cl=pd.read_csv(d/"heed/clusters.csv",float_precision="round_trip")
    pr=pd.read_csv(d/"heed/primaries.csv",float_precision="round_trip")
    need(not cl.duplicated(["id","cluster"]).any() and not pr.duplicated(["id","primary"]).any(),"cluster/primary duplication")
    need(set(cl.id).issubset(q.id) and set(pr.id).issubset(q.id),"orphan records")
    cl=cl.merge(q[["id","cohort","bg"]],on="id",validate="many_to_one")
    cl=cl.merge(panel[["panel_id","length_class","event","bg_bin"]],left_on="cohort",right_on="panel_id",validate="many_to_one")
    cl=cl.sort_values(["id","cluster"]).reset_index(drop=True)
    key=pd.MultiIndex.from_frame(cl[["id","cluster"]])
    pr=pr.sort_values(["id","cluster","primary"]).reset_index(drop=True)
    idx=key.get_indexer(pd.MultiIndex.from_frame(pr[["id","cluster"]]))
    need((idx>=0).all(),"orphan cluster primary")
    nk=np.bincount(idx,minlength=len(cl));need(np.array_equal(nk,cl.n_kept.to_numpy()),"primary/cluster census")
    need(int(cl.n_original.sum())==int(q.reported_electrons.sum()) and int(nk.sum())==int(q.kept_electrons.sum()),"source totals")
    starts=np.r_[0,np.cumsum(nk)]
    need(np.array_equal(idx,np.repeat(np.arange(len(cl)),nk)),"primary ordering")
    center=cl[["u_mm","v_mm","w_mm"]].to_numpy(float)
    pos=pr[["du0_mm","v0_mm","w0_mm"]].to_numpy(float);pos[:,0]+=3.*pr.k0.to_numpy()
    tim=pr.t0_ns.to_numpy(float)
    need(np.isfinite(center).all() and np.isfinite(pos).all() and np.isfinite(tim).all(),"nonfinite reference")
    size=cl.n_original.to_numpy(int);need((size>=nk).all(),"invalid multiplicity")
    rng=PL.rng_for("muon-spatial-template-audit",20261204)
    stats=dict(template_subset=0,template_resampled_larger_than_any=0,template_none=0)
    rows=[];electron=[];t0=time.perf_counter()
    def add(model,i,x,t,offset):
        n=len(x);k=np.rint(x[:,0]/3.).astype(int);du=x[:,0]-3.*k
        r=np.hypot(du,x[:,1]);wire=int((r<=.015).sum())
        rows.append(dict(model=model,ci=i,id=cl.id.iat[i],panel_id=cl.panel_id.iat[i],bg_bin=int(cl.bg_bin.iat[i]),
            length_class=cl.length_class.iat[i],size=int(size[i]),kept=n,inside_wire=wire,
            wires=int(len(np.unique(k))),offset_max_mm=float(np.linalg.norm(offset,axis=1).max()) if n else 0.))
        if n:electron.append((model,i,np.column_stack([np.linalg.norm(offset,axis=1),np.abs(du),np.abs(x[:,1]),t,offset])))
    for i,n in enumerate(size):
        x=pos[starts[i]:starts[i+1]];t=tim[starts[i]:starts[i+1]]
        add("HEED",i,x,t,x-center[i])
        if n:
            o=old.offsets(int(n),rng,stats)
            need(o.shape==(n,3) and np.isfinite(o).all(),"template shape/values")
        else:o=np.zeros((0,3))
        x=center[i]+o;keep=np.abs(x[:,1])<3.
        add("HISTORICAL_TEMPLATE",i,x[keep],np.zeros(int(keep.sum())),o[keep])
        du=x[:,0]-3.*np.rint(x[:,0]/3.)
        keep=keep&(np.hypot(du,x[:,1])>.015)
        add("TEMPLATE_WITH_WIRE_CUT",i,x[keep],np.zeros(int(keep.sum())),o[keep])
    tr=pd.DataFrame(rows)
    # Pool electron observables, preserving cluster-size and geometry strata.
    ed={}
    for name in tr.model.unique():
        ii=[i for m,i,x in electron if m==name]
        xx=[x for m,i,x in electron if m==name]
        ed[name]=(np.repeat(ii,[len(x) for x in xx]),np.concatenate(xx,axis=0)) if xx else (np.zeros(0,int),np.zeros((0,7)))
    n0=cl.n_original.to_numpy(int)
    def compare(mask):
        h=ed["HEED"][1][mask[ed["HEED"][0]]]
        result={}
        for name,(idx,x) in ed.items():
            g=tr[(tr.model==name)&mask[tr.ci.to_numpy()]]
            xx=x[mask[idx]]
            result[name]=dict(clusters=len(g),generated=int(n0[mask].sum()),kept=int(g.kept.sum()),
                retention=float(g.kept.sum()/n0[mask].sum()) if n0[mask].sum()>0 else None,
                inside_wire=int(g.inside_wire.sum()),zero_kept_clusters=int((g.kept==0).sum()),
                multiwire_fraction_given_2_kept=float((g.loc[g.kept>=2,"wires"]>=2).mean()) if (g.kept>=2).any() else None,
                offset_mm=describe(xx[:,0]),abs_du_mm=describe(xx[:,1]),abs_v_mm=describe(xx[:,2]),t0_ns=describe(xx[:,3]),
                signed_offset_mean_mm=xx[:,4:].mean(axis=0).tolist() if len(xx) else None,
                offset_axis_rms_mm=np.sqrt(np.mean(xx[:,4:]**2,axis=0)).tolist() if len(xx) else None,
                ks_offset=ks(h[:,0],xx[:,0]),ks_abs_du=ks(h[:,1],xx[:,1]),ks_abs_v=ks(h[:,2],xx[:,2]))
        return result
    report=dict(status="CONDITIONAL_SPATIAL_TEMPLATE_DIAGNOSTIC",multiplicity_scores=mult,
        template_fallback_counts=stats,all=compare(np.ones(len(cl),bool)),by_size={},by_length={},by_bg_bin={},
        seconds=time.perf_counter()-t0,
        scope="One independent old offset template draw per true Heed cluster, at identical cluster center and original size. No new rate/mark draws; actual retained Heed positions/times compared to historical gas-only template and same template with extra wire cut. Complete template selection can bias tails, offsets not rotated. Electron-level KS descriptive only; not independent samples or p-values. No source model modification, no fit. Test panel already used for candidate selection.")
    for lo,hi in [(0,1),(1,2),(2,5),(5,10),(10,50),(50,100),(100,1e9)]:
        mask=(n0>=lo)&(n0<hi)
        if mask.any():report["by_size"][f"{lo}:{hi}"]=compare(mask)
    for k in sorted(cl.length_class.unique()):report["by_length"][k]=compare(cl.length_class.to_numpy()==k)
    for k in sorted(cl.bg_bin.unique()):report["by_bg_bin"][str(k)]=compare(cl.bg_bin.to_numpy()==k)
    report["sha256"]={str(f):sha(f) for f in (ma/"summary.json",ma/"per_group.csv",d/"heed/clusters.csv",d/"heed/primaries.csv",d/"panel.csv",ld/"ionization.npz",cand/"model.json")}
    out.mkdir();tr.to_csv(out/"per_cluster.csv",index=False)
    PL.jwrite(out/"summary.json",report)
    print(json.dumps(PL.jsafe(dict(status=report["status"],multiplicity_scores={ds:{md:{k:v for k,v in z.items() if k!="bins"} for md,z in y.items()} for ds,y in mult.items()},template_fallback_counts=stats,all=report["all"],seconds=report["seconds"])),indent=2))
    print("REPORT",out/"summary.json")
if __name__=="__main__":main()
