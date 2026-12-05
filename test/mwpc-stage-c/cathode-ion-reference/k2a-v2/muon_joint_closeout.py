#!/usr/bin/env python3
"""Read-only closeout of joint muon holdout: analytic expectations, finite
source sampling, response distributions, momentum strata and domain refusals.
No fitting, simulation, or production integration.
"""
import argparse,json,sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"primary-lut"))
import primary_lut as PL
from muon_joint_source import frozen,load_joint
from muon_rate_candidate import load_scan

MODELS=["HEED","ORIGINAL","JOINT"]
KEY=["panel_id","heed_rep","aval_rep"]
FIELDS=["clusters","reported_electrons","n_primaries","birth_fC","Q_U_ion_100ns_fC","Q_V_ion_100ns_fC","Q_UV_ion_100ns_fC"]
UV=FIELDS[-1]
def need(ok,msg):
    if not ok:raise RuntimeError(msg)
def rel(a,b):
    return float(a/b-1) if b!=0 else None
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    a=p.parse_args();R=a.root.resolve();d=R/"muon_ionization_calibration_joint_v1"
    src=d/"response_audit";out=d/"closeout_audit";need(not out.exists(),"refusing overwrite")
    report=json.loads((src/"summary.json").read_text())
    need(report["status"]=="JOINT_SOURCE_HOLDOUT_DIAGNOSTIC_NOT_FROZEN","unexpected summary")
    for f,h in report["sha256"].items():need(PL.sha256(f)==h,"changed input "+f)
    ld=frozen(R);old=PL.LUT(ld,"cell").ion;joint=load_joint(R,old)
    q,plan=load_scan(d,ld)
    panel=pd.read_csv(d/"panel.csv",float_precision="round_trip").set_index("panel_id")
    t=pd.read_csv(src/"ledger.csv",float_precision="round_trip")
    need(len(t)==23040 and len(q)==3840 and len(panel)==128 and panel.index.is_unique,"census")
    need(t.id.is_unique and not t.duplicated(KEY+["model"]).any() and set(t.model)==set(MODELS),"ledger keys")
    need((t.groupby(KEY).size()==3).all() and (t.groupby(["panel_id","heed_rep","model"]).size()==2).all(),"replicate census")
    need(set(t.panel_id)==set(panel.index) and set(t.aval_rep)=={0,1},"panel/avalanche census")
    h=t[(t.model=="HEED")&(t.aval_rep==0)].merge(q,left_on=["panel_id","heed_rep"],right_on=["cohort","replicate"],suffixes=("_ledger","_ref"),validate="one_to_one")
    need(len(h)==3840 and (h.clusters_ledger==h.clusters_ref).all() and (h.reported_electrons_ledger==h.reported_electrons_ref).all() and (h.n_primaries==h.kept_electrons).all(),"Heed source identity")
    need((t.groupby(["panel_id","heed_rep","model"])[FIELDS[:3]+["inside_wire_starts"]].nunique()==1).all().all(),"source repeated draw changed")
    blocked=t[t.status=="K2A_BLOCKED_DOMAIN"]
    need(blocked[FIELDS[-3:]].isna().all().all(),"blocked response not unknown")
    need(t[~t.status.isin(["K2A_BLOCKED_DOMAIN","LUT_FAILED"])][FIELDS[-3:]].notna().all().all(),"unexpected missing response")
    need(pd.crosstab(t.model,t.status).to_dict("index")==report["statuses"],"status totals")
    def calc(g,k):
        # Match all three arms and both avalanche replicates. For variance
        # of a single draw, average the within-crossing variances of rep0
        # and rep1, not variance of the averaged two avalanche draws.
        wide=g.pivot(index=KEY,columns="model",values=k).reindex(columns=MODELS)
        ok=wide.notna().all(axis=1).groupby(level=[0,1]).all()
        valid=wide.loc[wide.index.droplevel(2).isin(ok[ok].index)]
        if not len(valid):return dict(pairs=0,crossings=0,excluded_pairs=int(len(ok)))
        means=valid.groupby(level=[0,1]).mean().groupby(level=0).mean()
        variances=valid.groupby(level=[0,2]).var(ddof=1).groupby(level=0).mean().dropna()
        hmean=float(means.HEED.mean());hvar=float(variances.HEED.mean()) if len(variances) else None
        z=dict(pairs=int(ok.sum()),excluded_pairs=int((~ok).sum()),crossings=len(means),variance_crossings=len(variances),models={})
        for name in MODELS:
            a=valid[name].to_numpy();m=float(means[name].mean())
            vv=float(variances[name].mean()) if len(variances) else None
            z["models"][name]=dict(mean=m,mean_delta=rel(m,hmean),within_crossing_var=vv,
              variance_delta=rel(vv,hvar) if vv is not None and hvar is not None else None,
              pooled_quantiles=np.quantile(a,[.1,.5,.9,.95,.99]).tolist(),zero_fraction=float(np.mean(a==0)))
        return z
    results={"all":{k:calc(t,k) for k in FIELDS},
      "ordinary":{k:calc(t[t.length_class=="ORDINARY_LENGTH"],k) for k in FIELDS},
      "by_bg_bin":{str(b):{k:calc(g,k) for k in FIELDS} for b,g in t.groupby("bg_bin")},
      "by_length":{str(b):{k:calc(g,k) for k in FIELDS} for b,g in t.groupby("length_class")}}
    for scope in ("all","ordinary"):
        for k in FIELDS:
            for name in MODELS:
                expected=report[scope][k]["heed_mean"] if name=="HEED" else report[scope][k][name]["mean"]
                need(np.isclose(results[scope][k]["models"][name]["mean"],expected,rtol=1e-12,atol=1e-10),"summary replay "+scope+" "+k)
    # Analytic generated-electron predictions, not retained electrons.
    rows=[]
    for ident,z in panel.iterrows():
        bg=float(z.bg);L=float(z.path_mm)
        mu=joint.lam_for(bg)*L
        m1=float(np.interp(np.log(bg),np.log(joint.nodes),[x.mean() for x in joint.pools]))
        m2=float(np.interp(np.log(bg),np.log(joint.nodes),[np.mean(x.astype(float)**2) for x in joint.pools]))
        prev=old.lam_for(bg)*L
        g=t[(t.panel_id==ident)&(t.aval_rep==0)].groupby("model")
        row=dict(panel_id=ident,event=int(z.event),bg=bg,bg_bin=int(z.bg_bin),length_class=z.length_class,path_mm=L,
                 original_expected_clusters=prev,joint_expected_clusters=mu,
                 original_expected_electrons=prev*float(old.sizes.mean()),joint_expected_electrons=mu*m1,
                 joint_expected_electron_variance=mu*m2)
        for name,v in g:
            row[name.lower()+"_sample_clusters"]=float(v.clusters.mean())
            row[name.lower()+"_sample_electrons"]=float(v.reported_electrons.mean())
        rows.append(row)
    x=pd.DataFrame(rows)
    def analytic(g):
        z={}
        for k in ("clusters","electrons"):
            h=g["heed_sample_"+k].sum()
            z[k]={name:dict(expected_delta=rel(g[name+"_expected_"+k].sum(),h),
              sampled_delta=rel(g[name+"_sample_"+k].sum(),h),
              sampled_vs_expectation=rel(g[name+"_sample_"+k].sum(),g[name+"_expected_"+k].sum()))
              for name in ("original","joint")}
        return z
    analytic_results=dict(all=analytic(x),ordinary=analytic(x[x.length_class=="ORDINARY_LENGTH"]),
       by_bg_bin={str(b):analytic(g) for b,g in x.groupby("bg_bin")})
    blockcols=["panel_id","event","track_id","station","pdg","bg","path_mm","u0","v0","w0","u1","v1","w1"]
    bp=panel.reset_index().loc[lambda v:v.panel_id.isin(blocked.panel_id),blockcols]
    blockinfo=dict(rows=len(blocked),crossings=len(bp),
       statuses=blocked.groupby(["model","k2a_status"],dropna=False).size().reset_index(name="rows").to_dict("records"),
       panels=bp.to_dict("records"))
    out.mkdir()
    x.to_csv(out/"analytic_per_crossing.csv",index=False)
    blocked.to_csv(out/"blocked_rows.csv",index=False)
    compact=dict(status="JOINT_CLOSEOUT_DIAGNOSTIC_NOT_FROZEN",analytic=analytic_results,blocked=blockinfo,
        response=results,scope="Analytic generation before cuts. Conditional complete triple indices per observable, equal crossing weight; single-draw variance averaged across avalanche replicate indices, descriptive pooled quantiles. Finite reference and training uncertainty remain. No new simulation or source tuning.",
        sha256={str(f):PL.sha256(f) for f in (src/"ledger.csv",src/"summary.json",d/"panel.csv",d/"plan.json",R/"muon_joint_source_v1/manifest.json")})
    PL.jwrite(out/"summary.json",compact)
    print(json.dumps(PL.jsafe(dict(status=compact["status"],analytic=analytic_results,blocked=blockinfo,
      response_all=results["all"],response_by_bg={b:{k:{m:v["models"][m]["mean_delta"] for m in MODELS} for k,v in z.items() if k in ("reported_electrons","n_primaries",UV) and v["pairs"]} for b,z in results["by_bg_bin"].items()})),indent=2))
    print("REPORT",out/"summary.json")
if __name__=="__main__":main()
