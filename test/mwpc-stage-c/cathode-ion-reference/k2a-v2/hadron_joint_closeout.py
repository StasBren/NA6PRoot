#!/usr/bin/env python3
"""Read-only closeout of completed hadron native response holdout.
No new stochastic draws, response evaluations, model fitting or correction.
"""
import argparse,json,sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"primary-lut"))
import primary_lut as PL

MODELS=["HEED","MUON_MARKS","HADRON_JOINT"]
Q="Q_UV_ion_100ns_fC"
def need(ok,msg):
    if not ok:raise RuntimeError(msg)
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    a=ap.parse_args();R=a.root.resolve()
    ref=R/"muon_ionization_calibration_hadron_native_v1";d=ref/"response_audit_v1";out=ref/"closeout_audit_v1"
    need(not out.exists(),"refusing overwrite")
    s=json.loads((d/"summary.json").read_text())
    need(s["status"]=="HADRON_NATIVE_RESPONSE_DIAGNOSTIC_NOT_FROZEN" and s["rows"]==29340 and s["crossings"]==163 and s["avalanche_repeats"]==2,"summary census")
    for f,h in s["sha256"].items():need(PL.sha256(f)==h,"input changed "+f)
    l=pd.read_csv(d/"ledger.csv",float_precision="round_trip")
    ac=pd.read_csv(d/"analytic_per_crossing.csv",float_precision="round_trip").set_index("panel_id")
    panel=pd.read_csv(ref/"panel.csv",float_precision="round_trip").set_index("panel_id")
    need(len(l)==29340 and l.id.is_unique and ac.index.is_unique and panel.index.is_unique and set(ac.index)==set(panel.index)==set(l.panel_id),"ledger census")
    need(not l.duplicated(["panel_id","heed_rep","aval_rep","model"]).any() and (l.groupby(["panel_id","heed_rep","aval_rep"]).size()==3).all(),"ledger identities")
    need(pd.crosstab(l.model,l.status).to_dict("index")==s["all"]["statuses"],"status census")
    x=l[l.aval_rep==0].copy()
    need(len(x)==14670,"source census")
    for name in MODELS:
        z=x[x.model==name]
        for k in ("clusters","reported_electrons","n_primaries"):
            g=z.groupby("panel_id")[k].mean().reindex(ac.index)
            need(np.allclose(g,ac["sample_"+k+"_"+name.lower()],rtol=1e-12,atol=1e-12),"sample replay "+name+k)
    rows=[]
    groups=[("ALL",l,s["all"]),("ORDINARY",l[l.length_class=="ORDINARY_LENGTH"],s["ordinary"])]
    for k,g in l.groupby("pdg"):groups.append(("PDG_"+str(k),g,s["by_pdg"][str(k)]))
    for k,g in l.groupby("bg_bin"):groups.append(("BG_"+str(k),g,s["by_bg_bin"][str(k)]))
    for k,g in l.groupby("length_class"):groups.append(("LENGTH_"+str(k),g,s["by_length"][str(k)]))
    for label,g,ss in groups:
        aa=ac.loc[sorted(g.panel_id.unique())]
        hcl=float(aa.sample_clusters_heed.mean());he=float(aa.sample_reported_electrons_heed.mean())
        for name,ec in (("HEED",None),("MUON_MARKS","muon_expected_electrons"),("HADRON_JOINT","joint_expected_electrons")):
            key=name.lower();sc=float(aa["sample_clusters_"+key].mean());se=float(aa["sample_reported_electrons_"+key].mean())
            kept=float(aa["sample_n_primaries_"+key].mean())
            birth=ss["birth_fC"]["models"][name]["mean"]
            qr=ss[Q]["models"][name];ci=qr["event_bootstrap95"]
            row=dict(scope=label,model=name,crossings=len(aa),events=int(g.event.nunique()),
                expected_cluster_bias=float(aa.expected_clusters.mean()/hcl-1) if ec and hcl>0 else None,
                expected_electron_bias=float(aa[ec].mean()/he-1) if ec and he>0 else None,
                sampled_electron_bias=se/he-1 if he>0 else None,
                sample_vs_own_expectation=se/float(aa[ec].mean())-1 if ec else None,
                retention=kept/se if se>0 else None,birth_per_retained_e_fC=birth/kept if kept>0 else None,
                UV_mean_fC=qr["mean"],UV_bias=qr["relative_delta"],UV_ci_low=ci[0] if ci else None,UV_ci_high=ci[1] if ci else None,
                UV_variance_bias=qr["variance_delta"],UV_pairs=ss[Q]["pairs"],UV_excluded_pairs=ss[Q]["excluded_pairs"])
            for q,v in zip((10,50,90,95,99),qr["pooled_quantiles"]):row["UV_p"+str(q)]=v
            row.update(ss["source_census"][name])
            rows.append(row)
    tab=pd.DataFrame(rows)
    bad=l[l.status.isin(["K2A_BLOCKED_DOMAIN","LUT_FAILED"])].copy()
    need(len(bad)==20 and bad[Q].isna().all() and bad.pdg.eq(211).all(),"blocked census")
    need(len(bad[["panel_id","heed_rep"]].drop_duplicates())==17,"excluded source indices")
    pos=panel.loc[bad.panel_id.unique()]
    # Ledger includes physical frame metadata in panel; keep exact source IDs.
    geom=pos.reset_index()[["panel_id","event","track_id","pdg","station","bg","path_mm","u0","v0","w0","u1","v1","w1"]]
    bad=bad.merge(geom[["panel_id","track_id","u0","v0","w0","u1","v1","w1"]],on="panel_id",validate="many_to_one")
    target=dict(cluster_abs_le3pct=abs(s["all"]["analytic"]["expected_cluster_delta"])<=.03,
        analytical_e_abs_le5pct=abs(s["all"]["analytic"]["joint_expected_electron_delta"])<=.05,
        retained_e_abs_le5pct=abs(s["all"]["n_primaries"]["models"]["HADRON_JOINT"]["relative_delta"])<=.05,
        birth_abs_le5pct=abs(s["all"]["birth_fC"]["models"]["HADRON_JOINT"]["relative_delta"])<=.05,
        UV_abs_le5pct=abs(s["all"][Q]["models"]["HADRON_JOINT"]["relative_delta"])<=.05,
        no_inside_wire=bool(x.loc[x.model=="HADRON_JOINT","inside_wire_starts"].sum()==0))
    out.mkdir();tab.to_csv(out/"diagnostics.csv",index=False);bad.to_csv(out/"blocked_rows.csv",index=False)
    geom.to_csv(out/"blocked_crossings.csv",index=False)
    report=dict(status="HADRON_CLOSEOUT_DIAGNOSTIC_NOT_FROZEN",point_targets=target,
        all=tab[tab.scope=="ALL"].to_dict("records"),ordinary=tab[tab.scope=="ORDINARY"].to_dict("records"),
        blocked_crossings=geom.to_dict("records"),blocked_status_counts=bad.k2a_status.value_counts().to_dict(),
        scope="Read-only saved holdout analysis. Analytical means conditional on trained source, bootstrap intervals conditional on selected native bank/models, not equivalence tests. Birth per retained electron is ratio of aggregate means; source counts complete. No fitting, no new draws, no physics validation.",
        sha256={str(f):PL.sha256(f) for f in (d/"summary.json",d/"ledger.csv",d/"analytic_per_crossing.csv",ref/"panel.csv")})
    PL.jwrite(out/"summary.json",report)
    cols=["scope","model","expected_electron_bias","sampled_electron_bias","sample_vs_own_expectation","retention","birth_per_retained_e_fC","UV_bias","UV_ci_low","UV_ci_high","UV_variance_bias"]
    print(tab[cols].to_string(index=False))
    print("ALL SOURCE CENSUS",json.dumps(PL.jsafe(s["all"]["source_census"]),indent=2))
    print("ALL UV DISTRIBUTIONS",json.dumps(PL.jsafe(s["all"][Q]),indent=2))
    print("POINT TARGETS",target)
    print("BLOCKED CROSSINGS",geom.to_string(index=False))
    print("BLOCKED STATUS COUNTS",report["blocked_status_counts"])
    print("REPORT",out/"summary.json")
if __name__=="__main__":main()
