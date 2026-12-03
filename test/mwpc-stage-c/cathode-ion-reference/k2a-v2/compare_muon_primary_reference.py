#!/usr/bin/env python3
"""Compare empirical muon source with 20 independent true-Heed realizations
per selected native chord. Warning-free references only; no fitting."""
import argparse,json,sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"primary-lut"))
import primary_lut as PL

def need(ok,msg):
    if not ok:raise RuntimeError(msg)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    p.add_argument("--tag",default="v1")
    a=p.parse_args();R=a.root.resolve();ref=R/"mixed_microscopic_panel_v1";audit=ref/"heed_warning_audit_v1"
    out=ref/("muon_primary_comparison_"+a.tag);need(not out.exists(),"no overwrite")
    gate=json.loads((audit/"summary.json").read_text())
    need(gate["replay_primaries_byte_identical"] and gate["replay_clusters_byte_identical"] and gate["replay_same_status_census"],"trace mismatch")
    q=pd.read_csv(audit/"reference_job_quality.csv")
    q=q[(q.pdg.abs()==13)&(q.reference_quality=="COMPLETE_NO_MATCHED_WARNING")]
    need(len(q)==680 and q.panel_id.nunique()==34 and (q.groupby("panel_id").size()==20).all(),"muon census")
    lutdir=R/"lut_20261130T190842Z"
    seal=json.loads((R/"fast10k_pilot100_v1/manifest.json").read_text())
    for key,name in (("lut_json_sha256","lut.json"),("lut_npz_sha256","lut.npz"),("ionization_npz_sha256","ionization.npz")):
        need(PL.sha256(lutdir/name)==seal[key],"LUT hash mismatch")
    lut=PL.LUT(lutdir,"cell");rows=[]
    for z in q.itertuples(index=False):
        p0=np.array([z.u0,z.v0,z.w0]);p1=np.array([z.u1,z.v1,z.w1])
        bg=z.p_GeV/PL.ION.MU_MASS_GEV
        x,s=lut.ion.generate(p0,p1,bg,PL.rng_for("muon-primary-reference",202612040,z.id),spread="empirical")
        common=dict(panel_id=z.panel_id,replicate=z.replicate,pdg=z.pdg,path_mm=float(np.linalg.norm(p1-p0)),momentum_GeV=z.p_GeV)
        rows.append(dict(**common,model="HEED",clusters=z.clusters,reported_electrons=z.reported_electrons,kept_electrons=z.kept_electrons))
        rows.append(dict(**common,model="EMPIRICAL",clusters=s["clusters"],reported_electrons=s["electrons_original"],kept_electrons=len(x)))
    d=pd.DataFrame(rows);out.mkdir()
    d.to_csv(out/"replicates.csv",index=False)
    measures=["clusters","reported_electrons","kept_electrons"]
    stats=d.groupby(["panel_id","model"])[measures].agg(["mean","std","median"])
    stats.to_csv(out/"per_crossing.csv")
    report=dict(status="DIAGNOSTIC_ONLY",crossings=34,replicates_per_crossing=20,observables={},
        scope="Equal weight to selected muon crossings; independent draws on same chord; no population efficiency estimate.")
    for k in measures:
        a=d.groupby(["panel_id","model"])[k].mean().unstack()
        h=a.HEED.to_numpy();f=a.EMPIRICAL.to_numpy()
        # Crossing-group bootstrap, not independent electron resampling.
        rng=PL.rng_for("muon-primary-bootstrap",k);indices=rng.integers(len(h),size=(2000,len(h)))
        ratios=f[indices].sum(axis=1)/h[indices].sum(axis=1)-1
        report["observables"][k]=dict(heed_mean=float(h.mean()),empirical_mean=float(f.mean()),
            relative_mean_delta=float(f.sum()/h.sum()-1),bootstrap_crossing_percentile95=np.quantile(ratios,[.025,.975]).tolist(),
            zero_fraction=d.groupby("model")[k].apply(lambda z:float((z==0).mean())).to_dict())
    PL.jwrite(out/"summary.json",report);print(json.dumps(report,indent=2))
if __name__=="__main__":main()
