#!/usr/bin/env python3
"""Separate opt-in heavy-hadron candidate. Reuse muon rate and historical
spatial placement. Pooled unit-charge marks; alpha-specific marks.
No modification of the validated muon candidate or frozen LUTs.
"""
import argparse,json,sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"primary-lut"))
import primary_lut as PL
from muon_joint_source import JointMuonSource,frozen,load_joint
from muon_rate_candidate import RateOnlyMuonSource,load_scan
from hadron_heed_calibration import BG,TRAIN,SPECIES
from hadron_pooled_mark_comparison import moments,interp

def need(ok,msg):
    if not ok:raise RuntimeError(msg)
def sha(p):return PL.sha256(p)
class HeavySource(JointMuonSource):
    # One fixed charge class per object, no mutable particle switch.
    def __init__(self,old,model,grid,pools,z2):
        RateOnlyMuonSource.__init__(self,old,model)
        self.mark_grid=np.asarray(grid,float)
        self.pools=[np.asarray(p,dtype=np.int32) for p in pools]
        self.z2=z2
        need(z2 in (1,4) and np.array_equal(self.mark_grid,np.asarray(BG))
            and len(self.pools)==len(BG) and all(len(p)>0 and (p>=0).all() for p in self.pools),"invalid mark library")
    def lam_for(self,bg):
        return self.z2*super().lam_for(bg)
    def marks(self,bg,n,rng):
        self.lam_for(bg)
        x=np.log(bg);g=np.log(self.mark_grid)
        i=int(np.clip(np.searchsorted(g,x,side="right")-1,0,len(g)-2))
        alpha=float(np.clip((x-g[i])/(g[i+1]-g[i]),0,1))
        sel=rng.random(n)<alpha
        sizes=np.empty(n,dtype=int)
        for j,mask in ((i,~sel),(i+1,sel)):
            pool=self.pools[j];sizes[mask]=pool[rng.integers(len(pool),size=int(mask.sum()))]
        return sizes
    def expected(self,bg,L):
        rate=self.lam_for(bg)
        m=np.array([moments(p) for p in self.pools])
        return rate*L,rate*L*interp(bg,self.mark_grid,m[:,0]),rate*L*interp(bg,self.mark_grid,m[:,1])

def load_heavy(R,old):
    d=R/"hadron_joint_source_v1"
    m=json.loads((d/"manifest.json").read_text())
    need(m["status"]=="HADRON_JOINT_CANDIDATE_NOT_FROZEN","unexpected manifest")
    for f,h in m["sha256"].items():need(sha(f)==h,"heavy source provenance "+f)
    model=json.loads((d/"rate.json").read_text())
    sources={}
    with np.load(d/"marks.npz",allow_pickle=False) as z:
        for label,z2 in (("unit",1),("alpha",4)):
            starts=z[label+"_starts"];sizes=z[label+"_sizes"]
            need(len(starts)==len(BG)+1 and starts[0]==0 and starts[-1]==len(sizes) and (np.diff(starts)>0).all(),"mark index")
            sources[z2]=HeavySource(old,model,z["nodes"],[sizes[starts[i]:starts[i+1]] for i in range(len(BG))],z2)
    return {pdg:sources[4 if pdg==1000020040 else 1] for pdg in SPECIES}

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    a=ap.parse_args();R=a.root.resolve();out=R/"hadron_joint_source_v1"
    need(not out.exists(),"refusing overwrite")
    ld=frozen(R);old=PL.LUT(ld,"cell").ion;mu=load_joint(R,old)
    d=R/"hadron_heed_calibration_v1";pc=d/"pooled_mark_comparison"
    report=json.loads((pc/"summary.json").read_text())
    need(report["status"]=="POOLED_MARK_COMPARISON_NOT_FROZEN","pooled comparison missing")
    for f,h in report["sha256"].items():need(sha(f)==h,"pooled input changed "+f)
    q,plan=load_scan(d,ld)
    need(len(q)==60400,"calibration census")
    tr=q[q.cohort=="TRAIN_NORMAL"]
    need(len(tr)==28000 and (tr.groupby(["pdg","bg"]).size()==TRAIN).all(),"training census")
    c=pd.read_csv(d/"heed/clusters.csv",usecols=["id","cluster","n_original","n_kept"])
    c=c[c.id.isin(tr.id)]
    need(not c.duplicated(["id","cluster"]).any(),"duplicate clusters")
    agg=c.groupby("id").agg(clusters=("cluster","size"),reported_electrons=("n_original","sum"),kept_electrons=("n_kept","sum"))
    need(np.array_equal(agg.reindex(tr.id,fill_value=0).to_numpy(),tr[agg.columns].to_numpy()),"training census")
    c=c.merge(tr[["id","pdg","bg"]],on="id",validate="many_to_one")
    unit=[];alpha=[]
    for bg in BG:
        g=c[c.bg==bg]
        j=int(np.flatnonzero(mu.nodes==bg)[0])
        unit.append(np.concatenate([mu.pools[j],g.loc[g.pdg!=1000020040,"n_original"].to_numpy(np.int32)]))
        alpha.append(g.loc[g.pdg==1000020040,"n_original"].to_numpy(np.int32))
    need([len(p) for p in unit]==report["unit_pool_clusters_per_node"],"pooled counts differ")
    rate=R/"muon_joint_source_v1/rate.json";model=json.loads(rate.read_text())
    sources={1:HeavySource(old,model,BG,unit,1),4:HeavySource(old,model,BG,alpha,4)}
    # Replay selected analytic predictions at every synthetic test node.
    t=pd.read_csv(pc/"per_node.csv",float_precision="round_trip")
    t=t[((t.pdg==1000020040)&(t.model=="SPECIES"))|((t.pdg!=1000020040)&(t.model=="POOLED_UNIT_CHARGE"))]
    need(len(t)==216,"selected prediction census")
    for z in t.itertuples(index=False):
        L=np.sqrt(108.) if z.cohort=="TEST_INCLINED" else 6.
        _,e,v=sources[4 if z.pdg==1000020040 else 1].expected(z.bg,L)
        need(np.isclose(e,z.expected_electrons,rtol=1e-10) and np.isclose(v,z.expected_variance,rtol=1e-10),"selected analytic prediction mismatch")
    checks=[]
    for z2,src in sources.items():
        for bg in (.5,np.sqrt(.5*.65),3.,250.):
            rng=PL.rng_for("heavy-source-smoke",z2,bg)
            n=src.marks(bg,100000,rng)
            checks.append(dict(charge_squared=z2,bg=bg,mark_mean=float(n.mean()),expected_mark_mean=src.expected(bg,6.)[1]/(src.lam_for(bg)*6.)))
            for _ in range(10):
                df,st=src.generate([.75,3.,0.],[.75,-3.,0.],bg,rng)
                need((np.abs(df.v0_mm)<3.).all() and (np.hypot(df.du0_mm,df.v0_mm)>.015).all(),"geometry smoke")
        for bg in (.49,251.):
            try:src.lam_for(bg)
            except PL.ION.DataError:pass
            else:raise RuntimeError("out-of-domain accepted")
    out.mkdir();PL.jwrite(out/"rate.json",model)
    arrays={"nodes":np.asarray(BG)}
    for label,pools in (("unit",unit),("alpha",alpha)):
        arrays[label+"_starts"]=np.r_[0,np.cumsum([len(p) for p in pools],dtype=np.int64)]
        arrays[label+"_sizes"]=np.concatenate(pools)
    np.savez_compressed(out/"marks.npz",**arrays)
    paths=[out/"rate.json",out/"marks.npz",R/"muon_joint_source_v1/manifest.json",rate,ld/"ionization.npz",
           d/"heed/clusters.csv",d/"audit/job_quality.csv",pc/"summary.json",pc/"per_node.csv"]
    m=dict(status="HADRON_JOINT_CANDIDATE_NOT_FROZEN",version="HADRON_JOINT_V1",
        domain=[.5,250.],pdgs=list(SPECIES),rate="fixed z^2 times original 17-node muon rate; no refit",
        marks="14 shared nodes; seven signed singly charged hadron TRAIN_NORMAL pools plus original muon TRAIN_NORMAL counts; alpha own TRAIN_NORMAL marks; convex log-bg interpolation",
        unit_pool_clusters=sum(len(p) for p in unit),alpha_pool_clusters=sum(len(p) for p in alpha),
        spatial="historical muon complete-cluster offsets, unrotated, explicit gas/wire cuts, t0=0; hadron transfer not yet validated",
        geometry_reference=dict(gas="Ar/CO2 70:30",temperature_K=293.15,pressure_Torr=760.,half_gap_mm=3.,wire_pitch_mm=3.,wire_radius_mm=.015),
        dependency_contract="GEOMETRY_CHANGE_REVALIDATION_20261205.md",checks=checks,
        sha256={str(p):sha(p) for p in paths})
    PL.jwrite(out/"manifest.json",m);print((out/"manifest.json").read_text())
if __name__=="__main__":main()
