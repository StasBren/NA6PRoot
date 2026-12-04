#!/usr/bin/env python3
"""Read-only diagnosis of frozen muon source vs independent clean Heed.
Analytic compound-Poisson expectations, momentum-bin residuals, multiplicity
tails and ordinary-vs-extreme sensitivity. No refit, no simulation.
"""
import argparse,json,sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"primary-lut"))
import primary_lut as PL

def need(ok,msg):
    if not ok:raise RuntimeError(msg)
def size_stats(a):
    a=np.asarray(a,dtype=float)
    need(len(a)>0 and np.all(np.isfinite(a)) and np.all(a>=0),"invalid cluster sizes")
    s=a.sum()
    return dict(clusters=len(a),mean=float(a.mean()),second_moment=float(np.mean(a*a)),
      compound_poisson_fano=float(np.sum(a*a)/s) if s else None,max=int(a.max()),
      pmf_0_to_6=[float(np.mean(a==k)) for k in range(7)],
      tail={str(k):dict(probability=float(np.mean(a>=k)),electron_fraction=float(a[a>=k].sum()/s) if s else None) for k in (10,20,50,100)})
def delta(a,b):
    return float(a/b-1) if b>0 else None
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    p.add_argument("--tag",default="v1")
    a=p.parse_args();R=a.root.resolve();ref=R/"mixed_microscopic_panel_v1"
    out=ref/("muon_primary_bias_audit_"+a.tag);need(not out.exists(),"no overwrite")
    audit=ref/"heed_warning_audit_v1";source=ref/"heed_reference";comp=ref/"muon_primary_comparison_v1"
    gate=json.loads((audit/"summary.json").read_text())
    need(gate["replay_same_status_census"] and gate["replay_primaries_byte_identical"] and gate["replay_clusters_byte_identical"],"Heed trace gate")
    for f,h in gate["sha256"].items():need(PL.sha256(f)==h,"reference changed "+f)
    panelgate=json.loads((ref/"summary.json").read_text())
    for f in [ref/"panel.csv",ref/"heed_reference_jobs.csv",ref/"heed_reference_index.csv"]:
        need(PL.sha256(f)==panelgate["sha256"][str(f)],"panel changed "+str(f))
    lutdir=R/"lut_20261130T190842Z"
    seal=json.loads((R/"fast10k_pilot100_v1/manifest.json").read_text())
    for key,name in (("lut_json_sha256","lut.json"),("lut_npz_sha256","lut.npz"),("ionization_npz_sha256","ionization.npz")):
        need(PL.sha256(lutdir/name)==seal[key],"LUT hash mismatch")
    ion=PL.LUT(lutdir,"cell").ion;need(ion is not None,"missing ion model")
    q=pd.read_csv(audit/"reference_job_quality.csv",float_precision="round_trip")
    q=q[(q.pdg.abs()==13)&(q.reference_quality=="COMPLETE_NO_MATCHED_WARNING")].copy()
    need(len(q)==680 and q.id.is_unique and q.panel_id.nunique()==34 and (q.groupby("panel_id").size()==20).all(),"muon census")
    q["path_mm"]=np.linalg.norm(q[["u1","v1","w1"]].to_numpy()-q[["u0","v0","w0"]].to_numpy(),axis=1)
    q["bg"]=q.p_GeV/PL.ION.MU_MASS_GEV
    q["bin"]=np.clip(np.searchsorted(ion.lam_edges,q.bg,side="right")-1,0,len(ion.lam)-1)
    q["expected_clusters"]=q.path_mm*ion.lam[q.bin.to_numpy(int)]
    q["expected_electrons"]=q.expected_clusters*float(np.mean(ion.sizes))
    panel=pd.read_csv(ref/"panel.csv")[["panel_id","event","track_id","station","ordinary_random","selection_reasons"]]
    q=q.merge(panel,on="panel_id",validate="many_to_one")
    need(len(q)==680 and q.ordinary_random.isin([True,False]).all(),"panel flags")
    cl=pd.read_csv(source/"clusters.csv")
    cl=cl[cl.id.isin(q.id)].merge(q[["id","panel_id","bin","ordinary_random"]],on="id",validate="many_to_one")
    need(not cl.duplicated(["id","cluster"]).any(),"cluster duplication")
    agg=cl.groupby("id").agg(clusters=("cluster","size"),reported_electrons=("n_original","sum"),kept_electrons=("n_kept","sum"))
    need(np.array_equal(agg.reindex(q.id,fill_value=0).to_numpy(),q[agg.columns].to_numpy()),"cluster census")
    old=pd.read_csv(comp/"replicates.csv")
    need(len(old)==1360 and not old.duplicated(["panel_id","replicate","model"]).any() and set(old.model)=={"HEED","EMPIRICAL"},"comparison census")
    cols=["clusters","reported_electrons","kept_electrons"]
    h=old[old.model=="HEED"].merge(q,on=["panel_id","replicate"],suffixes=("_old",""),validate="one_to_one")
    need(len(h)==680 and all((h[k]==h[k+"_old"]).all() for k in cols),"Heed comparison identity")
    e=old[old.model=="EMPIRICAL"][["panel_id","replicate"]+cols].rename(columns={k:"sample_"+k for k in cols})
    q=q.merge(e,on=["panel_id","replicate"],validate="one_to_one")
    need(len(q)==680,"empirical comparison identity")
    def describe(x,c):
        L=float(x.path_mm.sum());H=float(x.clusters.sum());M=float(x.expected_clusters.sum())
        E=float(x.reported_electrons.sum());F=float(x.expected_electrons.sum())
        # Within each fixed chord: remove between-geometry variance.
        group=x.groupby("panel_id")
        cv=group.clusters.var(ddof=1).sum()
        ev=group.reported_electrons.var(ddof=1).sum()
        cm=group.clusters.mean().sum();em=group.reported_electrons.mean().sum()
        return dict(crossings=x.panel_id.nunique(),jobs=len(x),distinct_tracks=x[["event","track_id"]].drop_duplicates().shape[0],
          p_GeV_range=[float(x.p_GeV.min()),float(x.p_GeV.max())],
          path_mm_range=[float(x.path_mm.min()),float(x.path_mm.max())],
          outside_lambda_bin_edges=int(x[(x.bg<ion.lam_edges[0])|(x.bg>=ion.lam_edges[-1])].panel_id.nunique()),
          heed_lambda_per_mm=H/L,model_lambda_per_mm=M/L,lambda_relative_delta=delta(M,H),
          heed_clusters_mean=H/len(x),analytic_clusters_mean=M/len(x),sample_clusters_mean=float(x.sample_clusters.mean()),
          heed_electrons_mean=E/len(x),analytic_electrons_mean=F/len(x),sample_electrons_mean=float(x.sample_reported_electrons.mean()),
          analytic_electron_relative_delta=delta(F,E),
          heed_cluster_size_mean=E/H if H else None,model_cluster_size_mean=float(np.mean(ion.sizes)),
          size_relative_delta=delta(float(np.mean(ion.sizes)),E/H) if H else None,
          heed_within_chord_cluster_fano=float(cv/cm) if cm else None,
          heed_within_chord_electron_fano=float(ev/em) if em else None,
          heed_cluster_size=size_stats(c.n_original) if len(c) else None)
    report=dict(status="DIAGNOSTIC_ONLY_NO_FIT",all=describe(q,cl),
      ordinary=describe(q[q.ordinary_random],cl[cl.ordinary_random]) if q.ordinary_random.any() else None,
      training_cluster_size=size_stats(ion.sizes),bins=[],
      scope="Analytic frozen model expectations on selected clean Heed chords; no simulation or fit. Within-chord Fano estimated from 20 realizations. Reference and historical Heed use different chord/entry direction and transverse source bounds; does not isolate generator configuration. Bin edges are lookup edges, not actual training momentum extrema.")
    for i in range(len(ion.lam)):
        x=q[q.bin==i]
        v=dict(bin=i,bg_lo=float(ion.lam_edges[i]),bg_hi=float(ion.lam_edges[i+1]),
          training_clusters=int(ion.lam_clusters[i]),training_length_mm=float(ion.lam_length[i]),training_lambda=float(ion.lam[i]))
        if len(x):v.update(describe(x,cl[cl.bin==i]))
        report["bins"].append(v)
    rows=[]
    for k,x in q.groupby("panel_id"):
        c=cl[cl.panel_id==k];v=describe(x,c)
        rows.append(dict(panel_id=k,pdg=int(x.pdg.iloc[0]),station=int(x.station.iloc[0]),
          event=int(x.event.iloc[0]),track_id=int(x.track_id.iloc[0]),ordinary_random=bool(x.ordinary_random.iloc[0]),
          p_GeV=float(x.p_GeV.iloc[0]),bg=float(x.bg.iloc[0]),path_mm=float(x.path_mm.iloc[0]),bin=int(x.bin.iloc[0]),
          **{n:v[n] for n in ("heed_lambda_per_mm","model_lambda_per_mm","lambda_relative_delta","heed_clusters_mean","analytic_clusters_mean","sample_clusters_mean","heed_electrons_mean","analytic_electrons_mean","sample_electrons_mean","analytic_electron_relative_delta","heed_cluster_size_mean","model_cluster_size_mean","size_relative_delta","heed_within_chord_cluster_fano","heed_within_chord_electron_fano")}))
    report["sha256"]={str(f):PL.sha256(f) for f in [audit/"reference_job_quality.csv",source/"clusters.csv",comp/"replicates.csv",lutdir/"ionization.npz",ref/"panel.csv"]}
    out.mkdir()
    pd.DataFrame(rows).to_csv(out/"per_crossing.csv",index=False)
    PL.jwrite(out/"summary.json",report)
    print(json.dumps(PL.jsafe({k:v for k,v in report.items() if k!="sha256"}),indent=2))
if __name__=="__main__":main()
