#!/usr/bin/env python3
"""Conditional single-electron LUT2 vs Garfield++ pilot. Independent seeds,
same local thermalized start; not a pointwise stochastic equality test."""
import argparse,hashlib,json,math,sys,time
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"primary-lut"))
import primary_lut as PL
EF=1.602176634e-4
def need(ok,msg):
    if not ok:raise RuntimeError(msg)
def sha(p):return PL.sha256(p)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=("prepare","compare"))
    p.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    p.add_argument("--tag",default="v1")
    a=p.parse_args();R=a.root.resolve();ref=R/"mixed_microscopic_panel_v1"
    audit=ref/"heed_warning_audit_v1";out=ref/("matched_start_"+a.tag)
    lutdir=R/"lut_20261130T190842Z"
    q=json.loads((audit/"summary.json").read_text())
    need(q["n_jobs"]==3840 and q["warned_jobs"]==240 and q["warned_distinct_crossings"]==12 and all(q[k] for k in ("replay_same_status_census","replay_primaries_byte_identical","replay_clusters_byte_identical")),"warning audit gate")
    pilot=json.loads((R/"fast10k_pilot100_v1/manifest.json").read_text())
    for k,n in (("lut_json_sha256","lut.json"),("lut_npz_sha256","lut.npz"),("ionization_npz_sha256","ionization.npz")):
        need(sha(lutdir/n)==pilot[k],"LUT hash mismatch")
    lut=PL.LUT(lutdir,"cell")
    if a.mode=="prepare":
        need(not out.exists(),"refusing overwrite")
        qual=pd.read_csv(audit/"reference_job_quality.csv")
        need(qual.id.is_unique and len(qual)==3840,"quality census")
        clean=qual[qual.reference_quality=="COMPLETE_NO_MATCHED_WARNING"]
        need(len(clean)==3600 and clean.panel_id.nunique()==180,"clean census")
        prpath=ref/"heed_reference/primaries.csv"
        need(sha(prpath)==q["sha256"][str(prpath)],"reference primary hash")
        # One reference realization per crossing, chosen deterministically (replicate 0).
        good=clean[clean.replicate==0][["id","panel_id","pdg"]]
        starts=pd.read_csv(prpath,float_precision="round_trip").merge(good,on="id",validate="many_to_one")
        need(len(starts)>0 and not starts.duplicated(["id","primary"]).any(),"primary identity")
        starts=starts[np.isfinite(starts.du0_mm)&np.isfinite(starts.v0_mm)&(starts.du0_mm.abs()<=1.5)&(starts.v0_mm.abs()<3)&(np.hypot(starts.du0_mm,starts.v0_mm)>.015)].copy()
        # Equal quotas across broad folded start-position bins, not native population weighting.
        starts["u_bin"]=pd.cut(starts.du0_mm.abs(),[-1e-12,.5,1.,1.50000001],labels=False)
        starts["v_bin"]=pd.cut(starts.v0_mm.abs(),[-1e-12,.25,1.,2.,3.],labels=False)
        rng=PL.rng_for("matched_start_panel",202612040)
        seen=set();pick=[]
        for (u,v),g in starts.groupby(["u_bin","v_bin"],sort=True):
            taken=0
            for i in rng.permutation(g.index.to_numpy()):
                row=g.loc[i]
                if row.panel_id in seen:continue
                seen.add(row.panel_id);z=row.to_dict();z["start_id"]=f"s{len(pick):03d}";pick.append(z);taken+=1
                if taken==4:break
        need(len(pick)>0,"no pilot starts")
        selected=pd.DataFrame(pick)
        jobs=[];seeds=set()
        for z in pick:
            for rep in range(4):
                ident=f'{z["start_id"]}_r{rep:02d}'
                seed=1+int(hashlib.sha256(("matched-start-202612040|"+ident).encode()).hexdigest()[:12],16)%2000000000
                need(seed not in seeds,"duplicate seed");seeds.add(seed)
                jobs.append(dict(id=ident,du0_mm=z["du0_mm"],v0_mm=z["v0_mm"],seed=seed))
        out.mkdir();selected.to_csv(out/"starts.csv",index=False)
        pd.DataFrame(jobs).to_csv(out/"jobs.csv",index=False)
        report=dict(status="PREPARED_NOT_SIMULATED",starts=len(selected),microscopic_jobs=len(jobs),microscopic_repeats=4,lut_repeats=128,
            clean_crossings=180,scope="position-stratified pilot, one start per native crossing, local wire0 w=t=0, fixed field; not population weighted",
            sha256={str(f):sha(f) for f in (out/"starts.csv",out/"jobs.csv",audit/"summary.json",audit/"reference_job_quality.csv",lutdir/"lut.json",lutdir/"lut.npz",prpath)})
        PL.jwrite(out/"plan.json",report);print(json.dumps(report,indent=2));return
    plan=json.loads((out/"plan.json").read_text())
    for f,h in plan["sha256"].items():need(sha(f)==h,"plan hash mismatch "+f)
    m=out/"microscopic";dest=out/"comparison"
    need(not dest.exists(),"refusing overwrite")
    starts=pd.read_csv(out/"starts.csv",float_precision="round_trip")
    jobs=pd.read_csv(out/"jobs.csv")
    st=pd.read_csv(m/"status.csv");clouds=pd.read_csv(m/"clouds.csv");reservoir=pd.read_csv(m/"reservoir.csv")
    need(st.id.is_unique and set(st.id)==set(jobs.id),"microscopic census")
    need(not clouds.duplicated(["id","dk"]).any() and set(clouds.id).issubset(st.id),"cloud identity")
    need(set(reservoir.id).issubset(clouds.id),"reservoir identity")
    good=st[st.ok==1]
    need(set(clouds.id).issubset(good.id),"failed avalanche published data")
    cq=clouds.groupby("id").N_fC.sum().reindex(good.id,fill_value=0).to_numpy()
    need(np.allclose(cq,good.callback_births.to_numpy()*EF,rtol=1e-12,atol=1e-12),"ion charge census")
    need(np.array_equal(clouds.groupby("id").size().reindex(good.id,fill_value=0).to_numpy(),good.n_clouds.to_numpy()),"cloud count mismatch")
    res=reservoir.groupby(["id","dk"]).birth_weight.sum()
    counts=clouds.set_index(["id","dk"]).N_fC/EF
    need(set(res.index)==set(counts.index) and np.allclose(res.reindex(counts.index),counts,rtol=1e-12,atol=1e-8),"reservoir census")
    def aggregate(cs):
        if not len(cs):return dict(ion_fC=0.,n_clouds=0,delay_ns=None,r_eff_um=None,A=None,dw_mm=None,off_wire_fraction=None)
        c=pd.DataFrame(cs);q=c.N_fC.to_numpy();total=q.sum()
        z=dict(ion_fC=float(total),n_clouds=len(c),off_wire_fraction=float(q[c.dk.to_numpy()!=0].sum()/total))
        for k in ("delay_ns","r_eff_um","A","dw_mm"):
            z[k]=float(np.dot(q,c[k].to_numpy())/total)
        return z
    by={k:g.to_dict("records") for k,g in clouds.groupby("id")}
    rows=[];lcloud=[];t0=time.perf_counter()
    for z in starts.itertuples():
        for rep in range(4):
            ident=f"{z.start_id}_r{rep:02d}"
            rr=st[st.id==ident].iloc[0]
            if rr.ok==1:rows.append(dict(start_id=z.start_id,model="MICROSCOPIC",replicate=rep,**aggregate(by.get(ident,[]))))
        for rep in range(128):
            rng=PL.rng_for("matched-start-lut",202612040,z.start_id,rep)
            cs=lut.draw(z.du0_mm,z.v0_mm,rng)
            rows.append(dict(start_id=z.start_id,model="LUT2",replicate=rep,**aggregate(cs)))
            for c in cs:lcloud.append(dict(start_id=z.start_id,replicate=rep,**c))
    d=pd.DataFrame(rows)
    dest.mkdir();d.to_csv(dest/"samples.csv",index=False)
    pd.DataFrame(lcloud).to_csv(dest/"lut_clouds.csv",index=False)
    measures=["ion_fC","n_clouds","delay_ns","r_eff_um","A","dw_mm","off_wire_fraction"]
    g=d.groupby(["start_id","model"])[measures].agg(["count","mean","std","median"])
    g.to_csv(dest/"per_start.csv")
    # Equal-start means on the common support, not significance or physical accuracy gate.
    both=d.groupby(["start_id","model"])[measures].mean().unstack("model")
    report=dict(status="DIAGNOSTIC_ONLY",n_starts=len(starts),microscopic_jobs=len(st),microscopic_failed=int((st.ok!=1).sum()),
                microscopic_compute_s=float(st.compute_ms.sum()/1000),lut_and_aggregation_wall_s=time.perf_counter()-t0,
                zero_ion_fraction=d.groupby("model").ion_fC.apply(lambda z:float((z==0).mean())).to_dict(),observables={})
    for k in measures:
        z=both[k].dropna()
        if set(z.columns)!={"LUT2","MICROSCOPIC"} or not len(z):continue
        mic=z.MICROSCOPIC.to_numpy();fast=z.LUT2.to_numpy()
        report["observables"][k]=dict(n_common_starts=len(z),microscopic_equal_start_mean=float(mic.mean()),lut_equal_start_mean=float(fast.mean()),
            mean_delta=float((fast-mic).mean()),rms_start_mean_delta=float(np.sqrt(np.mean((fast-mic)**2))))
    PL.jwrite(dest/"summary.json",report);print(json.dumps(PL.jsafe(report),indent=2))
if __name__=="__main__":main()
