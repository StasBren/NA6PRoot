#!/usr/bin/env python3
"""Separate muon cluster-rate candidate. Train on TRAIN_NORMAL only.
Reuse original multiplicity and displacement law. No extrapolation.
Prepare fresh off-grid jobs for the existing traced Heed scan runner.
"""
import argparse,hashlib,json,sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"primary-lut"))
import primary_lut as PL
from muon_ionization_calibration_scan import BG,COLS

def need(ok,msg):
    if not ok: raise RuntimeError(msg)
def sha(p): return PL.sha256(p)

class RateOnlyMuonSource(PL.ION.IonizationModel):
    """Opt-in source; frozen ionization.npz and LUT2 are never changed."""
    def __init__(self,original,model):
        super().__init__(original.lam_edges,original.lam,original.lam_clusters,
          original.lam_length,original.sizes,original.tpl_size,original.tpl_start,
          original.tpl_off,original.meta)
        self.nodes=np.asarray(model["bg_nodes"],float)
        self.rates=np.asarray(model["lambda_per_mm"],float)
        need(len(self.nodes)==len(self.rates) and np.all(np.diff(self.nodes)>0)
             and np.all(self.rates>0),"invalid candidate nodes")
    def lam_for(self,bg):
        if not np.isfinite(bg) or not self.nodes[0]<=bg<=self.nodes[-1]:
            raise PL.ION.DataError("MUON_RATE_OUTSIDE_CALIBRATED_DOMAIN: use validated Heed source or mark unknown")
        return float(np.interp(np.log(bg),np.log(self.nodes),self.rates))

def load_scan(d,ld):
    plan=json.loads((d/"plan.json").read_text())
    need(sha(d/"jobs.csv")==plan["jobs_sha256"] and sha(d/"index.csv")==plan["index_sha256"],"scan plan changed")
    need(sha(ld/"ionization.npz")==plan["frozen_ionization_sha256"],"frozen source changed")
    run=json.loads((d/"heed/run.json").read_text())
    for n,h in run["sha256"].items(): need(sha(d/"heed"/n)==h,"Heed output changed "+n)
    audit=json.loads((d/"audit/summary.json").read_text())
    need(audit["jobs"]==plan["jobs"] and audit["clean_jobs"]==plan["jobs"]
        and audit["warning_jobs"]==0 and audit["unattributed_warning_lines"]==0
        and audit["unattributed_other_lines"]==0,"scan not completely clean")
    q=pd.read_csv(d/"audit/job_quality.csv",float_precision="round_trip")
    st=pd.read_csv(d/"heed/status.csv")
    ix=pd.read_csv(d/"index.csv",float_precision="round_trip")
    need(q.id.is_unique and st.id.is_unique and ix.id.is_unique and len(q)==plan["jobs"]
        and set(q.id)==set(st.id)==set(ix.id) and q.clean.all(),"scan census")
    z=q.merge(st,on="id",suffixes=("","_raw"),validate="one_to_one").merge(ix,on="id",suffixes=("","_plan"),validate="one_to_one")
    for k in ("clusters","reported_electrons","kept_electrons","status"):
        need((z[k]==z[k+"_raw"]).all(),"audit/raw mismatch "+k)
    for k in ("bg","path_mm","cohort"):
        need((z[k]==z[k+"_plan"]).all(),"audit/plan mismatch "+k)
    return q,plan

def evaluate(q,source,old):
    rows=[]
    for (bg,cohort),g in q.groupby(["bg","cohort"],sort=True):
        L=float(g.path_mm.sum());h=float(g.clusters.sum()/L)
        sem=float(g.clusters.std(ddof=1)/np.sqrt(len(g))/g.path_mm.iloc[0])
        lam=source.lam_for(bg);prev=old.lam_for(bg)
        er=float(g.reported_electrons.mean());sem_e=float(g.reported_electrons.std(ddof=1)/np.sqrt(len(g)))
        expected_e=lam*float(g.path_mm.mean())*float(old.sizes.mean())
        rows.append(dict(bg=float(bg),cohort=cohort,n=len(g),heed_lambda=h,heed_lambda_sem=sem,
            candidate_lambda=lam,old_lambda=prev,candidate_relative_delta=lam/h-1,old_relative_delta=prev/h-1,
            heed_electrons_mean=er,heed_electrons_sem=sem_e,expected_electrons_rate_only=expected_e,
            electron_relative_delta=expected_e/er-1 if er else None))
    return pd.DataFrame(rows)
def summary(table):
    return {k:dict(nodes=len(g),max_abs_rate_delta=float(g.candidate_relative_delta.abs().max()),
       rms_rate_delta=float(np.sqrt(np.mean(g.candidate_relative_delta**2))),
       old_rms_rate_delta=float(np.sqrt(np.mean(g.old_relative_delta**2))),
       mean_rate_delta=float(g.candidate_relative_delta.mean()),
       max_abs_electron_delta=float(g.electron_relative_delta.abs().max()))
       for k,g in table.groupby("cohort")}
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=["build","prepare-offgrid","report-offgrid"])
    p.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    p.add_argument("--tag",default="v1")
    a=p.parse_args();R=a.root.resolve()
    ld=R/"lut_20261130T190842Z";cal=R/"muon_ionization_calibration_v1"
    out=R/("muon_rate_candidate_"+a.tag)
    off=R/("muon_ionization_calibration_offgrid_"+a.tag)
    seal=json.loads((R/"fast10k_pilot100_v1/manifest.json").read_text())
    for key,n in (("lut_json_sha256","lut.json"),("lut_npz_sha256","lut.npz"),("ionization_npz_sha256","ionization.npz")):
        need(sha(ld/n)==seal[key],"frozen LUT mismatch")
    old=PL.LUT(ld,"cell").ion
    if a.mode=="build":
        need(not out.exists(),"refusing overwrite")
        q,plan=load_scan(cal,ld)
        need(len(q)==17000 and set(q.cohort)=={"TRAIN_NORMAL","TEST_NORMAL","TEST_INCLINED"},"calibration census")
        tr=q[q.cohort=="TRAIN_NORMAL"].groupby("bg").agg(N=("id","size"),clusters=("clusters","sum"),L=("path_mm","sum"))
        need(len(tr)==17 and np.allclose(tr.index,BG,rtol=0,atol=1e-12) and (tr.N==500).all(),"training grid")
        model=dict(version="MUON_RATE_LOG_LINEAR_V1",status="CANDIDATE_NOT_FROZEN",
           bg_nodes=tr.index.tolist(),lambda_per_mm=(tr.clusters/tr.L).tolist(),
           domain=[float(tr.index.min()),float(tr.index.max())],interpolation="linear lambda in log(beta_gamma)",
           out_of_domain="REFUSE; explicit Heed fallback only after separate source-domain check",
           unchanged="frozen global cluster multiplicity and displacement templates; original t0=0 and retention policy",
           ionization_sha256=sha(ld/"ionization.npz"),training_scan_sha256=sha(cal/"audit/job_quality.csv"),
           training_only="TRAIN_NORMAL, 500 per node")
        candidate=RateOnlyMuonSource(old,model)
        test=q[q.cohort!="TRAIN_NORMAL"]
        need(len(test)==8500 and (test.groupby(["bg","cohort"]).size()==250).all(),"test census")
        tab=evaluate(test,candidate,old)
        out.mkdir();PL.jwrite(out/"model.json",model)
        tab.to_csv(out/"on_grid_test.csv",index=False)
        # The already inspected native panel is a diagnostic, not a new holdout.
        ref=R/"mixed_microscopic_panel_v1"
        n=pd.read_csv(ref/"muon_primary_bias_audit_v1/per_crossing.csv")
        need(len(n)==34 and n.panel_id.is_unique,"native diagnostic census")
        n["candidate_lambda"]=[candidate.lam_for(x) if candidate.nodes[0]<=x<=candidate.nodes[-1] else np.nan for x in n.bg]
        n["candidate_clusters"]=n.candidate_lambda*n.path_mm
        n["candidate_electrons"]=n.candidate_clusters*float(old.sizes.mean())
        n.to_csv(out/"native_diagnostic.csv",index=False)
        native={}
        for k,g in (("all",n),("ordinary",n[n.ordinary_random])):
            v=g[g.candidate_lambda.notna()]
            native[k]=dict(crossings=len(g),in_domain=len(v),
              cluster_delta=float(v.candidate_clusters.sum()/v.heed_clusters_mean.sum()-1),
              electron_delta=float(v.candidate_electrons.sum()/v.heed_electrons_mean.sum()-1),
              old_cluster_delta=float(v.analytic_clusters_mean.sum()/v.heed_clusters_mean.sum()-1),
              old_electron_delta=float(v.analytic_electrons_mean.sum()/v.heed_electrons_mean.sum()-1))
        report=dict(status="RATE_CANDIDATE_NOT_FROZEN",on_grid=summary(tab),native_diagnostic=native)
        PL.jwrite(out/"summary.json",report);print(json.dumps(report,indent=2));return
    model=json.loads((out/"model.json").read_text())
    need(model["ionization_sha256"]==sha(ld/"ionization.npz") and model["training_scan_sha256"]==sha(cal/"audit/job_quality.csv"),"candidate provenance")
    candidate=RateOnlyMuonSource(old,model)
    if a.mode=="prepare-offgrid":
        need(not off.exists(),"refusing overwrite")
        bg=np.sqrt(candidate.nodes[:-1]*candidate.nodes[1:])
        used=set(pd.read_csv(cal/"jobs.csv",usecols=["seed"]).seed.astype(int))
        used.update(pd.read_csv(R/"mixed_microscopic_panel_v1/heed_reference_jobs.csv",usecols=["seed"]).seed.astype(int))
        jobs=[];index=[]
        for i,x in enumerate(bg):
            for cohort,end in (("TEST_NORMAL",(.75,-3.,0.)),("TEST_INCLINED",(6.75,-3.,6.))):
                for j in range(250):
                    ident=f"mid{i:02d}_{cohort.lower()}_{j:04d}"
                    seed=1+int(hashlib.sha256(("muon-offgrid-20261204|"+ident).encode()).hexdigest()[:12],16)%2000000000
                    while seed in used: seed=seed%2000000000+1
                    used.add(seed)
                    start=(.75,3.,0.);pdg=13 if j%2==0 else -13
                    jobs.append(dict(zip(COLS,(ident,pdg,x*PL.ION.MU_MASS_GEV,*start,*end,seed))))
                    index.append(dict(id=ident,bg=x,cohort=cohort,replicate=j,path_mm=float(np.linalg.norm(np.array(end)-start))))
        off.mkdir()
        pd.DataFrame(jobs).sample(frac=1,random_state=20261205).to_csv(off/"jobs.csv",index=False,float_format="%.17g")
        pd.DataFrame(index).to_csv(off/"index.csv",index=False,float_format="%.17g")
        PL.jwrite(off/"plan.json",dict(status="PLANNED_OFFGRID_TEST",jobs=len(jobs),bg=bg.tolist(),
          frozen_ionization_sha256=sha(ld/"ionization.npz"),jobs_sha256=sha(off/"jobs.csv"),index_sha256=sha(off/"index.csv"),
          candidate_sha256=sha(out/"model.json"),scope="Fresh held-out geometric midpoints, 250 normal and 250 inclined tracks per node. No fit to these data."))
        print("PREPARED",len(jobs),"off-grid test jobs",off);return
    q,plan=load_scan(off,ld)
    need(plan["candidate_sha256"]==sha(out/"model.json"),"candidate changed after test planning")
    need(len(q)==8000 and set(q.cohort)=={"TEST_NORMAL","TEST_INCLINED"},"off-grid census")
    need(not (out/"offgrid_summary.json").exists() and not (out/"offgrid_test.csv").exists(),"refusing overwrite")
    tab=evaluate(q,candidate,old);tab.to_csv(out/"offgrid_test.csv",index=False)
    report=dict(status="OFFGRID_TEST_DIAGNOSTIC",summary=summary(tab),note="No automatic freeze; inspect rates, uncertainties, electron distributions and fresh native validation.")
    PL.jwrite(out/"offgrid_summary.json",report);print(json.dumps(report,indent=2))
if __name__=="__main__":main()
