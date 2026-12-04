#!/usr/bin/env python3
"""Exact frozen LUT pool probabilities versus microscopic zero-ion outcomes.
Optional independent continuation on the SAME 48 positions; no model fitting.
Preserves original pilot, distinguishes a zero-ion success from a failed run.
"""
import argparse,hashlib,json,sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"primary-lut"))
import primary_lut as PL
EF=1.602176634e-4

def need(ok,msg):
    if not ok:raise RuntimeError(msg)
def sha(p):return PL.sha256(p)

def read_micro(folder,jobs):
    st=pd.read_csv(folder/"status.csv")
    cl=pd.read_csv(folder/"clouds.csv")
    rs=pd.read_csv(folder/"reservoir.csv")
    need(st.id.is_unique and set(st.id)==set(jobs.id),"microscopic job census")
    need((st.ok==1).all(),"failed microscopic run; inspect before analysis")
    need(not cl.duplicated(["id","dk"]).any() and set(cl.id).issubset(st.id),"cloud census")
    need(np.array_equal(cl.groupby("id").size().reindex(st.id,fill_value=0).to_numpy(),st.n_clouds.to_numpy()),"cloud counts")
    need(np.allclose(cl.groupby("id").N_fC.sum().reindex(st.id,fill_value=0).to_numpy(),st.callback_births.to_numpy()*EF,rtol=1e-12,atol=1e-12),"ion census")
    c=cl.set_index(["id","dk"]).N_fC/EF
    r=rs.groupby(["id","dk"]).birth_weight.sum()
    need(set(r.index)==set(c.index) and np.allclose(r.reindex(c.index),c,rtol=1e-12,atol=1e-8),"reservoir census")
    st["start_id"]=st.id.str.split("_r").str[0]
    st["Q_fC"]=st.callback_births*EF
    st["zero"]=st.callback_births==0
    return st

def summary(d,m):
    # Exact convolution of Bernoulli variables under fixed frozen LUT pool
    # probabilities at the selected start positions. No fitted parameters.
    prob=np.repeat(d.p_zero_pool.to_numpy(),d.n_micro.to_numpy(int))
    dist=np.array([1.])
    for p in prob:dist=np.convolve(dist,[1-p,p])
    cdf=np.cumsum(dist);k=int(d.n_zero_micro.sum())
    q=lambda x:int(np.searchsorted(cdf,x))
    total=int(d.n_micro.sum())
    # Equal numbers of repetitions per position.
    micro=m.Q_fC.mean();pool=d.mean_Q_pool_fC.mean()
    z=float(m.zero.mean());zp=float(d.p_zero_pool.mean())
    return dict(starts=len(d),microscopic_jobs=total,zero_micro=k,zero_fraction_micro=z,
        exact_LUT_pool_zero_fraction=zp,expected_zero_count=float(prob.sum()),
        expected_zero_count_percentile95=[q(.025),q(.975)],
        probability_at_least_observed_zeros_under_frozen_LUT=float(dist[k:].sum()),
        mean_Q_micro_fC=float(micro),mean_Q_exact_LUT_pool_fC=float(pool),
        positive_mean_Q_micro_fC=float(micro/(1-z)) if z<1 else None,
        positive_mean_Q_exact_LUT_pool_fC=float(pool/(1-zp)) if zp<1 else None,
        zero_micro_with_collected_endpoint=int((m.zero&(m.collected>0)).sum()),
        zero_micro_without_collected_endpoint=int((m.zero&(m.collected==0)).sum()),
        micro_compute_s=float(m.compute_ms.sum()/1000),
        scope="Fixed-start conditional diagnostic; assumes independent avalanches and model configuration equivalence. Not population weighted, not a universal validation gate.")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=("prepare","report"))
    p.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    p.add_argument("--tag",default="v1")
    p.add_argument("--additional",type=int,default=12)
    a=p.parse_args();R=a.root.resolve()
    base=R/"mixed_microscopic_panel_v1/matched_start_v1"
    out=base/("survival_audit_"+a.tag)
    lutdir=R/"lut_20261130T190842Z"
    old=json.loads((base/"plan.json").read_text())
    for f,h in old["sha256"].items():need(sha(f)==h,"input changed: "+f)
    starts=pd.read_csv(base/"starts.csv",float_precision="round_trip")
    jobs=pd.read_csv(base/"jobs.csv",float_precision="round_trip")
    need(len(starts)==48 and starts.start_id.is_unique and len(jobs)==192,"pilot census")
    m=read_micro(base/"microscopic",jobs)
    need(len(m)==192 and int(m.zero.sum())==51,"observed pilot census mismatch")
    lut=PL.LUT(lutdir,"cell")
    z=lut.z
    # A LUT record contains a joint cloud list, or no cloud (zero ions).
    qrec=np.zeros(len(z["rec_n"]),float)
    indices=np.repeat(np.arange(len(qrec)),z["rec_n"].astype(int))
    need(len(indices)==len(z["cl_N_fC"]),"LUT cloud census")
    np.add.at(qrec,indices,z["cl_N_fC"])
    need(np.array_equal(qrec==0,z["rec_n"]==0),"zero-charge LUT record ambiguity")
    # Older frozen LUT2 schemas do not carry per-record provenance.
    # Do not infer provenance from aggregate metadata or record ordering.
    provenance=z.get("rec_extra")
    if provenance is not None:
        need(provenance.shape==qrec.shape and np.isin(provenance,[0,1]).all(),"invalid rec_extra array")
        provenance=provenance.astype(bool)
    provenance_status="AVAILABLE" if provenance is not None else "UNAVAILABLE_NO_REC_EXTRA"
    split_cols=["p_zero_extra","p_zero_archive"] if provenance is not None else []
    if provenance is None:
        print("NOTE: frozen LUT lacks rec_extra; archive/extra split unavailable. Exact full-pool audit unchanged.")
    rows=[]
    for s in starts.itertuples():
        su,sv=PL.fold_signs(np.array([s.du0_mm]),np.array([s.v0_mm]),lut.grid.fold)
        u=float(su[0]*s.du0_mm);v=float(sv[0]*s.v0_mm)
        cell=int(lut.grid.cell(np.array([u]),np.array([v]))[0])
        pool=z["pool_idx"][z["pool_start"][cell]:z["pool_start"][cell+1]]
        need(len(pool)>0,"empty pool")
        x=dict(start_id=s.start_id,panel_id=s.panel_id,pdg=int(s.pdg),du0_mm=s.du0_mm,v0_mm=s.v0_mm,
               u_bin=int(s.u_bin),v_bin=int(s.v_bin),lut_cell=cell,pool_records=len(pool),
               p_zero_pool=float((qrec[pool]==0).mean()),mean_Q_pool_fC=float(qrec[pool].mean()))
        for name,flag in (("extra",True),("archive",False)):
            sub=pool[provenance[pool]==flag] if provenance is not None else None
            x["n_"+name]=len(sub) if sub is not None else None
            x["p_zero_"+name]=float((qrec[sub]==0).mean()) if sub is not None and len(sub) else None
            x["mean_Q_"+name+"_fC"]=float(qrec[sub].mean()) if sub is not None and len(sub) else None
        rows.append(x)
    pool=pd.DataFrame(rows)
    def compare(m):
        g=m.groupby("start_id").agg(n_micro=("id","size"),n_zero_micro=("zero","sum"),mean_Q_micro_fC=("Q_fC","mean"))
        d=pool.merge(g,on="start_id",validate="one_to_one")
        need(len(d)==48 and d.n_micro.nunique()==1,"unbalanced or missing starts")
        d["p_zero_micro"]=d.n_zero_micro/d.n_micro
        d["delta_p_zero"]=d.p_zero_micro-d.p_zero_pool
        return d
    if a.mode=="prepare":
        need(not out.exists(),"refusing overwrite")
        need(1<=a.additional<=64,"additional repeats must be 1..64")
        d=compare(m)
        r=summary(d,m);r["status"]="SURVIVAL_DIAGNOSTIC_NOT_PHYSICS_PASS"
        r["record_provenance_status"]=provenance_status
        new=[];used=set(jobs.seed.astype(int))
        for s in starts.itertuples():
            for rep in range(4,4+a.additional):
                ident=f"{s.start_id}_r{rep:02d}"
                seed=1+int(hashlib.sha256(("matched-start-survival-202612041|"+ident).encode()).hexdigest()[:12],16)%2000000000
                need(seed not in used,"seed collision");used.add(seed)
                new.append(dict(id=ident,du0_mm=s.du0_mm,v0_mm=s.v0_mm,seed=seed))
        out.mkdir()
        d.to_csv(out/"pilot_per_start.csv",index=False)
        pd.DataFrame(new).to_csv(out/"jobs.csv",index=False)
        r["additional_jobs"]=len(new)
        PL.jwrite(out/"pilot_summary.json",r)
        seal={str(f):sha(f) for f in [base/"starts.csv",base/"jobs.csv",base/"plan.json",base/"microscopic/status.csv",base/"microscopic/clouds.csv",base/"microscopic/reservoir.csv",out/"jobs.csv",out/"pilot_per_start.csv",lutdir/"lut.json",lutdir/"lut.npz"]}
        PL.jwrite(out/"plan.json",dict(status="CONTINUATION_PREPARED_NOT_EXECUTED",additional_per_start=a.additional,sha256=seal))
        print(json.dumps(PL.jsafe(r),indent=2))
        print("\nBy folded position bin (mean over selected starts):")
        print(d.groupby(["u_bin","v_bin"])[(["p_zero_micro","p_zero_pool"]+split_cols)].mean().to_string())
        return
    plan=json.loads((out/"plan.json").read_text())
    for f,h in plan["sha256"].items():need(sha(f)==h,"continuation input changed: "+f)
    newjobs=pd.read_csv(out/"jobs.csv",float_precision="round_trip")
    n=read_micro(out/"microscopic",newjobs)
    need(len(n)==48*plan["additional_per_start"] and not set(n.id)&set(m.id),"continuation census")
    dest=out/"combined";need(not dest.exists(),"no overwrite")
    combined=pd.concat([m,n],ignore_index=True)
    d=compare(combined)
    # Report continuation separately to avoid confusing post-pilot selection
    # with a predeclared independent confirmation experiment.
    r=dict(status="DIAGNOSTIC_ONLY",record_provenance_status=provenance_status,original=summary(compare(m),m),
        continuation_only=summary(compare(n),n),combined=summary(d,combined))
    dest.mkdir()
    d.to_csv(dest/"per_start.csv",index=False)
    combined.to_csv(dest/"microscopic_status.csv",index=False)
    PL.jwrite(dest/"summary.json",r)
    print(json.dumps(PL.jsafe(r),indent=2))
    print("\nCombined by folded position bin:")
    print(d.groupby(["u_bin","v_bin"])[(["p_zero_micro","p_zero_pool"]+split_cols)].mean().to_string())
if __name__=="__main__":main()
