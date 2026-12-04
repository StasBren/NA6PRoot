#!/usr/bin/env python3
"""Opt-in muon joint source candidate; immutable separate rate/mark library.
Historical spatial templates with explicit wire rejection, zero primary time.
No edits to frozen ionization.npz or production chain.
"""
import argparse,json,sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"primary-lut"))
import primary_lut as PL
from muon_rate_candidate import RateOnlyMuonSource,load_scan

def need(ok,msg):
    if not ok:raise RuntimeError(msg)
def sha(p):return PL.sha256(p)
def frozen(R):
    ld=R/"lut_20261130T190842Z"
    seal=json.loads((R/"fast10k_pilot100_v1/manifest.json").read_text())
    for k,n in (("lut_json_sha256","lut.json"),("lut_npz_sha256","lut.npz"),("ionization_npz_sha256","ionization.npz")):
        need(sha(ld/n)==seal[k],"frozen LUT mismatch")
    return ld
class JointMuonSource(RateOnlyMuonSource):
    def __init__(self,old,model,nodes,starts,sizes):
        super().__init__(old,model)
        need(np.array_equal(nodes,self.nodes) and len(starts)==len(nodes)+1 and starts[0]==0 and starts[-1]==len(sizes)
             and np.all(np.diff(starts)>0) and np.all(sizes>=0),"invalid mark library")
        self.pools=[sizes[starts[i]:starts[i+1]] for i in range(len(nodes))]
    def marks(self,bg,n,rng):
        self.lam_for(bg)
        x=np.log(bg);g=np.log(self.nodes)
        i=int(np.clip(np.searchsorted(g,x,side="right")-1,0,len(g)-2))
        alpha=float(np.clip((x-g[i])/(g[i+1]-g[i]),0,1))
        sel=rng.random(n)<alpha
        sizes=np.empty(n,dtype=int)
        for j,mask in ((i,~sel),(i+1,sel)):
            pool=self.pools[j];sizes[mask]=pool[rng.integers(len(pool),size=int(mask.sum()))]
        return sizes
    def generate(self,p0,p1,bg,rng,spread="empirical"):
        need(spread=="empirical","joint source requires empirical templates")
        p0=np.asarray(p0,float);p1=np.asarray(p1,float)
        L=float(np.linalg.norm(p1-p0))
        need(np.isfinite(L) and .05<L<100. and max(abs(p0[1]),abs(p1[1]))<=3.00001,"joint source chord domain")
        lam=self.lam_for(bg);ncl=int(rng.poisson(lam*L))
        sizes=self.marks(bg,ncl,rng)
        pts=p0+rng.random(ncl)[:,None]*(p1-p0)
        stats=dict(lambda_per_mm=lam,chord_mm=L,clusters=ncl,electrons_original=int(sizes.sum()),
            electrons_dropped_outside_gas=0,electrons_dropped_inside_wire=0,template_subset=0,
            template_resampled_larger_than_any=0,template_none=0)
        pos=[];cid=[]
        for j,n in enumerate(sizes):
            if not n:continue
            o=self.offsets(int(n),rng,stats);x=pts[j]+o
            gas=np.abs(x[:,1])<3.
            du=x[:,0]-3.*np.rint(x[:,0]/3.)
            wire=np.hypot(du,x[:,1])<=.015
            keep=gas&~wire
            stats["electrons_dropped_outside_gas"]+=int((~gas).sum())
            stats["electrons_dropped_inside_wire"]+=int((gas&wire).sum())
            pos.append(x[keep]);cid.append(np.full(int(keep.sum()),j))
        X=np.concatenate(pos) if pos else np.zeros((0,3));cidx=np.concatenate(cid) if cid else np.zeros(0,int)
        k=np.rint(X[:,0]/3.).astype(int)
        df=pd.DataFrame(dict(primary=np.arange(len(X)),cluster=cidx,k0=k,du0_mm=X[:,0]-3.*k,
             v0_mm=X[:,1],w0_mm=X[:,2],t0_ns=np.zeros(len(X))))
        stats.update(electrons_kept=len(X),cluster_sizes_kept=np.bincount(cidx,minlength=ncl),cluster_sizes_original=sizes)
        need(stats["electrons_original"]==len(X)+stats["electrons_dropped_outside_gas"]+stats["electrons_dropped_inside_wire"],"retention census")
        return df,stats

def load_joint(R,old):
    d=R/"muon_joint_source_v1"
    m=json.loads((d/"manifest.json").read_text())
    for f,h in m["sha256"].items():need(sha(f)==h,"joint source provenance "+f)
    model=json.loads((d/"rate.json").read_text())
    with np.load(d/"marks.npz",allow_pickle=False) as z:
        return JointMuonSource(old,model,z["nodes"],z["starts"],z["sizes"])

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    a=p.parse_args();R=a.root.resolve();out=R/"muon_joint_source_v1"
    need(not out.exists(),"refusing overwrite")
    ld=frozen(R);old=PL.LUT(ld,"cell").ion
    cal=R/"muon_ionization_calibration_v1";rate=R/"muon_rate_candidate_v1/model.json"
    model=json.loads(rate.read_text())
    need(sha(rate)=="ff72bc335d56bd73557fed1400250ae81694a9706179cb6bd92ff8688f40fbbf","rate candidate changed")
    q,_=load_scan(cal,ld)
    tr=q[q.cohort=="TRAIN_NORMAL"]
    need(len(tr)==8500,"training census")
    c=pd.read_csv(cal/"heed/clusters.csv",usecols=["id","cluster","n_original","n_kept"])
    c=c[c.id.isin(tr.id)]
    need(not c.duplicated(["id","cluster"]).any(),"duplicate training cluster")
    agg=c.groupby("id").agg(clusters=("cluster","size"),reported_electrons=("n_original","sum"),kept_electrons=("n_kept","sum"))
    need(np.array_equal(agg.reindex(tr.id,fill_value=0).to_numpy(),tr[agg.columns].to_numpy()),"training totals")
    c=c.merge(tr[["id","bg"]],on="id",validate="many_to_one")
    pools=[g.n_original.to_numpy(np.int32) for _,g in c.groupby("bg",sort=True)]
    nodes=np.array(sorted(c.bg.unique()));starts=np.r_[0,np.cumsum([len(x) for x in pools],dtype=np.int64)]
    sizes=np.concatenate(pools)
    need(len(sizes)==205216 and int(sizes.sum())==536591,"training mark census")
    joint=JointMuonSource(old,model,nodes,starts,sizes)
    # Sampler smoke: exact endpoint PMFs, interpolated means and strict wire/gas cut.
    checks=[]
    for bg in (nodes[0],np.sqrt(nodes[0]*nodes[1]),nodes[-1]):
        rng=PL.rng_for("joint-source-smoke",float(bg))
        marks=joint.marks(bg,100000,rng)
        expected=float(np.interp(np.log(bg),np.log(nodes),[x.mean() for x in pools]))
        checks.append(dict(bg=float(bg),expected_mark_mean=expected,sampled_mark_mean=float(marks.mean())))
        for _ in range(20):
            df,st=joint.generate([.75,3.,0.],[.75,-3.,0.],bg,rng)
            need((np.abs(df.v0_mm)<3.).all() and (np.hypot(df.du0_mm,df.v0_mm)>.015).all(),"geometry smoke")
    out.mkdir()
    PL.jwrite(out/"rate.json",model)
    np.savez_compressed(out/"marks.npz",nodes=nodes,starts=starts,sizes=sizes)
    paths=[out/"rate.json",out/"marks.npz",rate,ld/"ionization.npz",cal/"heed/clusters.csv",cal/"audit/job_quality.csv"]
    PL.jwrite(out/"manifest.json",dict(status="JOINT_SOURCE_CANDIDATE_NOT_FROZEN",version="MUON_JOINT_V1",
        training_tracks=8500,training_clusters=len(sizes),training_electrons=int(sizes.sum()),
        spatial="historical complete templates and existing fallback, no rotation; explicit gas and anode-volume cuts",
        marks="convex adjacent-node empirical mixture in log(bg)",t0_ns=0.,domain=[.5,250.],checks=checks,
        sha256={str(f):sha(f) for f in paths}))
    print((out/"manifest.json").read_text())
if __name__=="__main__":main()
