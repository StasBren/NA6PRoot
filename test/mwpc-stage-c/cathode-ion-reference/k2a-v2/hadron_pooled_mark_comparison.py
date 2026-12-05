#!/usr/bin/env python3
"""Training-only pooled mark moments versus muon and species candidates.
Reuses completed hadron calibration; no new physical simulations or model fit
to test. Common z^2 muon rate throughout. Alpha kept separate.
"""
import argparse,json,sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"primary-lut"))
import primary_lut as PL
from muon_joint_source import frozen,load_joint
from hadron_heed_calibration import BG,MID,TRAIN,TEST,EXPECTED,SPECIES

def need(ok,msg):
    if not ok:raise RuntimeError(msg)
def sha(p):return PL.sha256(p)
def interp(x,grid,y):
    need(grid[0]<=x<=grid[-1],"interpolation outside grid")
    return float(np.interp(np.log(x),np.log(grid),y))
def moments(p):
    a=np.asarray(p,float)
    return np.array([a.mean(),np.mean(a*a),np.mean(a>=10),np.mean(a>=100),
        np.mean(a*(a>=10)),np.mean(a*(a>=100))])
def rowmom(g):
    # tail electron fractions multiplied by E[K] give unnormalised first
    # moments; linear mixing applies to these, not to the fractions.
    return np.column_stack((g.size_mean,g.size_second_moment,g.tail_ge10,g.tail_ge100,
        g.size_mean*g.electron_fraction_ge10,g.size_mean*g.electron_fraction_ge100))
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    a=p.parse_args();R=a.root.resolve();d=R/"hadron_heed_calibration_v1";out=d/"pooled_mark_comparison"
    need(not out.exists(),"refusing overwrite")
    plan=json.loads((d/"plan.json").read_text());run=json.loads((d/"heed/run.json").read_text())
    need(plan["jobs"]==EXPECTED==60400 and run["binary_sha256"]==plan["reference_binary_sha256"],"plan/binary")
    for name,k in (("jobs.csv","jobs_sha256"),("index.csv","index_sha256")):
        need(sha(d/name)==plan[k],"plan changed")
    for name,h in run["sha256"].items():need(sha(d/"heed"/name)==h,"raw output changed")
    cm=json.loads((d/"comparison/summary.json").read_text())
    for f,h in cm["sha256"].items():need(sha(f)==h,"comparison input changed "+f)
    need(cm["status"]=="HADRON_CANDIDATE_COMPARISON_NOT_FROZEN" and cm["clean_jobs"]==60400 and cm["quarantined_nodes"]==0,"comparison census")
    audit=json.loads((d/"audit/summary.json").read_text());t=pd.DataFrame(audit["cohorts"])
    need(len(t)==328 and (t.node_status=="ALL_CLEAN_CALIBRATION_NODE").all() and not t.duplicated(["pdg","bg","cohort"]).any(),"node census")
    tr=t[t.cohort=="TRAIN_NORMAL"].copy();te=t[t.cohort!="TRAIN_NORMAL"].copy()
    need(len(tr)==112 and len(te)==216 and (tr.jobs==TRAIN).all() and (te.jobs==TEST).all(),"train/test census")
    ld=frozen(R);mu=load_joint(R,PL.LUT(ld,"cell").ion)
    mm=np.array([moments(v) for v in mu.pools]);counts=np.array([len(v) for v in mu.pools])
    mi=[int(np.flatnonzero(mu.nodes==x)[0]) for x in BG]
    grid=np.array(BG);mcommon=mm[mi];mcount=counts[mi]
    # A pooled empirical PMF is exactly a cluster-count-weighted mixture.
    # No alpha marks are pooled with unit-charge particles.
    def pool(exclude=None,include_mu=True):
        out=[];nn=[]
        for i,b in enumerate(grid):
            g=tr[(tr.bg==b)&(tr.pdg!=1000020040)]
            if exclude is not None:g=g[g.pdg!=exclude]
            c=g.clusters.to_numpy(float);z=rowmom(g)
            if include_mu:c=np.r_[c,mcount[i]];z=np.vstack([z,mcommon[i]])
            need(len(c)>0 and np.isfinite(z).all() and (c>0).all(),"pool moments")
            nn.append(int(c.sum()));out.append(np.average(z,axis=0,weights=c))
        return np.asarray(out),nn
    pooled,poolcounts=pool()
    hadron_only,hadroncounts=pool(include_mu=False)
    rows=[]
    def calc(g,x,L,lam,ref,m,model):
        ne=lam*L*m[0];var=lam*L*m[1];rv=float(g.electron_sem)**2*g.clean_jobs
        return dict(pdg=int(g.pdg),bg=x,cohort=g.cohort,model=model,
            expected_electrons=ne,reference_electrons=g.electrons_mean,
            reference_electron_sem=g.electron_sem,electron_delta=ne/g.electrons_mean-1,
            expected_variance=var,reference_variance=rv,variance_delta=var/rv-1 if rv>0 else None,
            mark_mean_delta=m[0]/ref[0]-1,mark_second_moment_delta=m[1]/ref[1]-1,
            tail_ge10=m[2],reference_tail_ge10=ref[2],tail_ge100=m[3],reference_tail_ge100=ref[3],
            electron_fraction_ge10=m[4]/m[0],reference_electron_fraction_ge10=ref[4]/ref[0],
            electron_fraction_ge100=m[5]/m[0],reference_electron_fraction_ge100=ref[5]/ref[0])
    def evaluate(x,g,z):
        return np.array([interp(x,g,z[:,i]) for i in range(z.shape[1])])
    for pdg,g in te.groupby("pdg"):
        train=tr[tr.pdg==pdg].sort_values("bg")
        need(np.array_equal(train.bg.to_numpy(),grid),"species grid")
        spec=rowmom(train);loo,_=pool(exclude=pdg) if pdg!=1000020040 else (None,None)
        for z in g.itertuples(index=False):
            x=float(z.bg);L=float(z.path_mm);lam=mu.lam_for(x)*(4 if pdg==1000020040 else 1)
            ref=np.array([z.size_mean,z.size_second_moment,z.tail_ge10,z.tail_ge100,
                z.size_mean*z.electron_fraction_ge10,z.size_mean*z.electron_fraction_ge100])
            opts={"MUON_ORIGINAL_GRID":evaluate(x,mu.nodes,mm),"MUON_COMMON_GRID":evaluate(x,grid,mcommon),
                  "SPECIES":evaluate(x,grid,spec)}
            if pdg!=1000020040:
                opts.update(POOLED_UNIT_CHARGE=evaluate(x,grid,pooled),HADRON_ONLY_POOL=evaluate(x,grid,hadron_only),
                            LEAVE_SPECIES_OUT=evaluate(x,grid,loo))
            for name,m in opts.items():rows.append(calc(z,x,L,lam,ref,m,name))
    x=pd.DataFrame(rows)
    # Replay the two corresponding prior comparison columns before interpreting new results.
    prev=pd.read_csv(d/"comparison/per_node.csv",float_precision="round_trip")
    prev=prev[prev.rate_model=="SCALED_MUON"].copy()
    prev["model"]=prev.mark_model.map({"MUON":"MUON_ORIGINAL_GRID","SPECIES":"SPECIES"})
    prev["bg_key"]=prev.bg.round(10)
    q=x[x.model.isin(prev.model)].assign(bg_key=lambda v:v.bg.round(10)).merge(prev,on=["pdg","bg_key","cohort","model"],suffixes=("_new","_old"),validate="one_to_one")
    need(len(q)==432,"comparison replay census")
    for k in ("electron_delta","variance_delta","mark_mean_delta","mark_second_moment_delta"):
        need(np.allclose(q[k+"_new"],q[k+"_old"],rtol=1e-10,atol=1e-12,equal_nan=True),"replay "+k)
    def stats(g):
        v=dict(nodes=len(g),aggregate_electron_delta=float(g.expected_electrons.sum()/g.reference_electrons.sum()-1))
        for k in ("electron_delta","variance_delta","mark_mean_delta","mark_second_moment_delta"):
            a=g[k].dropna().to_numpy(float)
            v[k+"_rms"]=float(np.sqrt(np.mean(a*a))) if len(a) else None
        for k in ("tail_ge10","tail_ge100","electron_fraction_ge10","electron_fraction_ge100"):
            a=g[k]-g["reference_"+k]
            v[k+"_mean_abs_delta"]=float(np.abs(a).mean())
        return v
    allscores=[]
    for (charge,cohort,name),g in x.assign(charge=np.where(x.pdg==1000020040,"ALPHA","UNIT")).groupby(["charge","cohort","model"]):
        allscores.append(dict(charge=charge,cohort=cohort,model=name,**stats(g)))
    species_scores=[dict(pdg=int(pdg),cohort=cohort,model=name,**stats(g)) for (pdg,cohort,name),g in x.groupby(["pdg","cohort","model"])]
    report=dict(status="POOLED_MARK_COMPARISON_NOT_FROZEN",training_hadron_tracks=28000,training_muon_tracks=8500,
       common_grid=BG,unit_pool_clusters_per_node=poolcounts,hadron_only_clusters_per_node=hadroncounts,
       total_scores=allscores,by_species=species_scores,
       scope="Pooled moment predictions exactly correspond to empirical cluster-count-weighted PMF mixtures, all inputs training-only. Same fixed charge-scaled muon rate. Common-grid muon arm isolates grid change. Leave-species-out uses other training hadrons plus muons. Alpha only compares own marks and muon marks. Existing synthetic tests already inspected; this is candidate selection, not fresh validation. No new source sampler, signal validation, or formal equivalence claim.",
       sha256={str(f):sha(f) for f in (d/"plan.json",d/"audit/summary.json",d/"comparison/summary.json",d/"comparison/per_node.csv",R/"muon_joint_source_v1/manifest.json")})
    out.mkdir();x.to_csv(out/"per_node.csv",index=False)
    pd.DataFrame(species_scores).to_csv(out/"by_species.csv",index=False)
    pd.DataFrame(allscores).to_csv(out/"scores.csv",index=False);PL.jwrite(out/"summary.json",report)
    print(pd.DataFrame(allscores)[["charge","cohort","model","nodes","aggregate_electron_delta","electron_delta_rms","variance_delta_rms","mark_mean_delta_rms","mark_second_moment_delta_rms"]].to_string(index=False))
    print("REPORT",out/"summary.json")
if __name__=="__main__":main()
