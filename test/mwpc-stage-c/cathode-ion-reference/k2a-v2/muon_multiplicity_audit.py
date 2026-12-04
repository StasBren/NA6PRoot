#!/usr/bin/env python3
"""Compare historical, new pooled, and momentum-conditioned cluster marks.
TRAIN_NORMAL only for model construction; all tests independent of fitting.
Analytic compound-Poisson expectations; no new sampling, no model freeze.
"""
import argparse,json,sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"primary-lut"))
import primary_lut as PL
from muon_rate_candidate import RateOnlyMuonSource,load_scan

THRESH=(10,20,50,100)
NAMES=["m1","m2"]+[f"p_ge{k}" for k in THRESH]+[f"e_ge{k}" for k in THRESH]
def need(ok,msg):
    if not ok:raise RuntimeError(msg)
def sha(p):return PL.sha256(p)
def marks(k):
    k=np.asarray(k,float)
    need(len(k)>0 and np.isfinite(k).all() and (k>=0).all(),"invalid cluster marks")
    return np.array([k.mean(),np.mean(k*k)]+[np.mean(k>=t) for t in THRESH]+[np.mean(k*(k>=t)) for t in THRESH])
def read(d,ld):
    q,plan=load_scan(d,ld)
    c=pd.read_csv(d/"heed/clusters.csv",usecols=["id","cluster","n_original","n_kept"])
    need(not c.duplicated(["id","cluster"]).any() and set(c.id).issubset(q.id),"cluster identity")
    agg=c.groupby("id").agg(clusters=("cluster","size"),reported_electrons=("n_original","sum"),kept_electrons=("n_kept","sum"))
    need(np.array_equal(agg.reindex(q.id,fill_value=0).to_numpy(),q[agg.columns].to_numpy()),"cluster count mismatch")
    return q,c.merge(q[["id","bg","cohort"]],on="id",validate="many_to_one"),plan
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    p.add_argument("--tag",default="v1")
    a=p.parse_args();R=a.root.resolve();out=R/("muon_multiplicity_audit_"+a.tag)
    need(not out.exists(),"refusing overwrite")
    ld=R/"lut_20261130T190842Z";cand=R/"muon_rate_candidate_v1"
    cal=R/"muon_ionization_calibration_v1";off=R/"muon_ionization_calibration_offgrid_v1";native=R/"muon_ionization_calibration_native_v1"
    seal=json.loads((R/"fast10k_pilot100_v1/manifest.json").read_text())
    for k,n in (("lut_json_sha256","lut.json"),("lut_npz_sha256","lut.npz"),("ionization_npz_sha256","ionization.npz")):
        need(sha(ld/n)==seal[k],"frozen LUT mismatch")
    model=json.loads((cand/"model.json").read_text())
    need(model["ionization_sha256"]==sha(ld/"ionization.npz") and model["training_scan_sha256"]==sha(cal/"audit/job_quality.csv"),"candidate provenance")
    old=PL.LUT(ld,"cell").ion;rate=RateOnlyMuonSource(old,model)
    q,c,_=read(cal,ld)
    train=c[c.cohort=="TRAIN_NORMAL"]
    need(len(q)==17000 and (q[q.cohort=="TRAIN_NORMAL"].groupby("bg").size()==500).all(),"training census")
    pools={float(bg):g.n_original.to_numpy(int) for bg,g in train.groupby("bg")}
    nodes=np.array(sorted(pools))
    need(np.array_equal(nodes,rate.nodes),"training grid")
    fixed=marks(old.sizes);pooled=marks(train.n_original);conditional=np.stack([marks(pools[x]) for x in nodes])
    def predict(bg):
        # Convex mixture of adjacent empirical PMFs, weights linear in log(bg).
        return np.stack([fixed,pooled,np.array([np.interp(np.log(bg),np.log(nodes),conditional[:,i]) for i in range(len(NAMES))])])
    modelnames=["HISTORICAL_POOL","NEW_GLOBAL_POOL","NEW_MOMENTUM_MIXTURE"]
    results=[]
    for label,j,k,plan in [("ON_GRID",q[q.cohort!="TRAIN_NORMAL"],c[c.cohort!="TRAIN_NORMAL"],None),
                           ("OFF_GRID",*read(off,ld)),("NATIVE",*read(native,ld))]:
        if plan is not None:need(plan["candidate_sha256"]==sha(cand/"model.json"),"test candidate changed")
        if label=="NATIVE":
            panel=pd.read_csv(native/"panel.csv")
            need(sha(native/"panel.csv")==plan["panel_sha256"] and len(panel)==128,"native panel changed")
            j=j.merge(panel[["panel_id","event","bg_bin","length_class"]],left_on="cohort",right_on="panel_id",validate="many_to_one")
        # Same chord replicates -> one row per geometry/momentum group.
        for (bg,cohort),g in j.groupby(["bg","cohort"],sort=True):
            cc=k[k.id.isin(g.id)]
            L=float(g.path_mm.mean());need(np.allclose(g.path_mm,L,rtol=0,atol=1e-10),"mixed chord lengths")
            h=marks(cc.n_original) if len(cc) else np.full(len(NAMES),np.nan)
            lam=rate.lam_for(bg);mu=lam*L
            for name,m in zip(modelnames,predict(bg)):
                d=dict(dataset=label,cohort=cohort,bg=float(bg),model=name,tracks=len(g),path_mm=L,
                    bg_bin=int(np.clip(np.searchsorted([.5,1,2,6,12,25,50,100,250],bg,side="right")-1,0,7)),
                    observed_clusters=int(g.clusters.sum()),expected_clusters=mu*len(g),
                    observed_electrons_mean=float(g.reported_electrons.mean()),
                    observed_electrons_var=float(g.reported_electrons.var(ddof=1)),
                    observed_electrons_sem=float(g.reported_electrons.std(ddof=1)/np.sqrt(len(g))),
                    expected_electrons_mean=mu*m[0],expected_electrons_var=mu*m[1],
                    retained_mean=float(g.kept_electrons.mean()))
                if label=="NATIVE":d.update(event=int(g.event.iloc[0]),length_class=g.length_class.iloc[0])
                for n,x,y in zip(NAMES,h,m):d["observed_"+n]=float(x);d["expected_"+n]=float(y)
                results.append(d)
    t=pd.DataFrame(results)
    def ratio(x,y):return float(x/y-1) if y>0 else None
    def summarize(g):
        # Group means weighted by their number of repeated tracks; group
        # variance comparison excludes between-chord/momentum variance.
        w=g.tracks.to_numpy(float);n=float(w.sum())
        o=float(np.dot(w,g.observed_electrons_mean));e=float(np.dot(w,g.expected_electrons_mean))
        ov=float(np.dot(w,g.observed_electrons_var));ev=float(np.dot(w,g.expected_electrons_var))
        hc=g.observed_clusters.to_numpy(float);ec=g.expected_clusters.to_numpy(float)
        z=dict(groups=len(g),tracks=int(n),observed_mean=o/n,expected_mean=e/n,mean_delta=ratio(e,o),
             reference_mean_sem=float(np.sqrt(np.sum((w*g.observed_electrons_sem)**2))/n),
             within_group_variance_delta=ratio(ev,ov),observed_cluster_count=int(hc.sum()),
             expected_cluster_count=float(ec.sum()))
        # Compare pooled mark moments conditional on actual/expected cluster numbers.
        H=np.array([np.dot(hc,g["observed_"+k].fillna(0))/hc.sum() for k in NAMES])
        E=np.array([np.dot(ec,g["expected_"+k])/ec.sum() for k in NAMES])
        z["mark_mean_delta"]=ratio(E[0],H[0]);z["mark_second_moment_delta"]=ratio(E[1],H[1])
        z["tails"]={str(k):dict(observed_probability=float(H[2+i]),expected_probability=float(E[2+i]),
            observed_electron_fraction=float(H[2+len(THRESH)+i]/H[0]),expected_electron_fraction=float(E[2+len(THRESH)+i]/E[0])) for i,k in enumerate(THRESH)}
        return z
    report=dict(status="MULTIPLICITY_COMPARISON_DIAGNOSTIC_NO_FREEZE",
        training=dict(clusters=len(train),historical_clusters=len(old.sizes),moments=dict(zip(NAMES,pooled.tolist())),
          nodes={str(x):dict(clusters=len(pools[x]),moments=dict(zip(NAMES,conditional[i].tolist()))) for i,x in enumerate(nodes)}),
        datasets={},scope="Same calibrated rate in all three models. Momentum model is convex interpolation of neighboring training-only empirical multiplicity distributions; no displacement/timing/retention changes or production sampler. Tests inspected to compare candidates, not future untouched holdouts. Mean/variance comparisons use analytical generated electron counts; rare tails and finite training uncertainty remain.")
    for (ds,md),g in t.groupby(["dataset","model"]):
        report["datasets"].setdefault(ds,{})[md]=summarize(g)
    report["by_bg_bin"]={ds:{str(b):{md:summarize(g) for md,g in v.groupby("model")} for b,v in u.groupby("bg_bin")} for ds,u in t.groupby("dataset")}
    report["sha256"]={str(f):sha(f) for f in [cand/"model.json",ld/"ionization.npz"]+[d/"heed/clusters.csv" for d in (cal,off,native)]+[d/"audit/job_quality.csv" for d in (cal,off,native)]}
    out.mkdir();t.to_csv(out/"per_group.csv",index=False)
    PL.jwrite(out/"summary.json",report)
    compact={ds:{md:{k:v[k] for k in ("mean_delta","within_group_variance_delta","mark_mean_delta","mark_second_moment_delta","reference_mean_sem")} for md,v in u.items()} for ds,u in report["datasets"].items()}
    print(json.dumps(compact,indent=2))
    print("REPORT",out/"summary.json")
if __name__=="__main__":main()
