#!/usr/bin/env python3
"""Read-only benchmark input, fresh outputs, original vs exact sparse time."""
import argparse,csv,json,subprocess,time
from pathlib import Path
import numpy as np
import pandas as pd

def need(ok,msg):
    if not ok:raise RuntimeError(msg)
def main():
    p=argparse.ArgumentParser()
    p.add_argument("--build",type=Path,required=True)
    p.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    p.add_argument("--tag",default="v1")
    a=p.parse_args()
    root=a.root.resolve();out=root/("k2a_sparse_parity_"+a.tag)
    src=root/"mixed_fast_10000_v1";kernel=root/"k2a_v2b_green_kernel_v2/kernel"
    need(not out.exists(),"refusing overwrite")
    jobs=pd.read_csv(src/"k2a_jobs.csv")
    ledger=pd.read_csv(src/"crossing_ledger.csv")
    need(len(jobs)==4297 and jobs.id.is_unique,"unexpected native jobs census")
    expected=ledger[ledger.id.isin(jobs.id)].set_index("id")
    need(expected.status.value_counts().to_dict()=={"K2A_COMPUTED":4286,"K2A_BLOCKED_DOMAIN":11},"unexpected baseline outcomes")
    for name in ("reference","sparse"):
        need((a.build/("k2a_benchmark_"+name)).is_file(),"missing benchmark executable")
    out.mkdir()
    def run(name,job,window,endpoint=False):
        dest=out/(name+"_"+str(window)+("_endpoint" if endpoint else "")+".csv")
        cmd=[str(a.build/("k2a_benchmark_"+name)),str(kernel),str(job),str(dest),str(window)]
        if endpoint:cmd.append("endpoint")
        t=time.perf_counter()
        with dest.with_suffix(".log").open("w") as f:
            subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True)
        elapsed=time.perf_counter()-t
        x=pd.read_csv(dest)
        return x,elapsed
    def status(x):
        y=x.drop_duplicates("id").set_index("id").sort_index()
        return y[["status","usable","birth_fC","blocked_fC"]],float(y.eval_ms.sum())
    def compare(x,y,endpoint=False):
        sx,tx=status(x);sy,ty=status(y)
        need(sx.equals(sy),"status/charge census mismatch")
        cols=["ion_fC_per_ns","prompt_fC_per_ns"]
        keys=["id","plane","strip","bin"]
        aa=x[x.usable==1].set_index(keys)[cols].sort_index()
        bb=y[y.usable==1].set_index(keys)[cols].sort_index()
        need(aa.index.is_unique and bb.index.is_unique,"duplicate signal row")
        if endpoint:
            aa=aa[aa.index.get_level_values("bin")<10].groupby(level=[0,1,2]).sum()*10.
            bb=bb.groupby(level=[0,1,2]).sum()*100.
            aa=aa[["ion_fC_per_ns"]];bb=bb[["ion_fC_per_ns"]]
        need(aa.index.equals(bb.index),"physical channel/time index mismatch")
        av=aa.to_numpy();bv=bb.to_numpy()
        need(np.isfinite(av).all() and np.isfinite(bv).all(),"nonfinite output")
        delta=np.abs(av-bv)
        need(np.allclose(av,bv,rtol=1e-10,atol=1e-9),"waveform parity failed")
        return dict(max_abs_delta=float(delta.max()),relative_L2=float(np.linalg.norm(av-bv)/np.linalg.norm(av)),
                    reference_eval_s=tx/1000,sparse_eval_s=ty/1000,speedup=tx/ty)
    # Full 100 ns, plus endpoint on identical sample; retain 11 blocked cases.
    x,wx=run("reference",src/"k2a_jobs.csv",150)
    y,wy=run("sparse",src/"k2a_jobs.csv",150)
    sx,_=status(x)
    need(set(sx.index)==set(jobs.id),"output census")
    need((sx.usable==1).sum()==4286,"baseline accepted census")
    need(sx.status.equals(expected.k2a_status.sort_index()),"baseline status mismatch")
    z,wz=run("sparse",src/"k2a_jobs.csv",100,True)
    # Endpoint changes the informational T_AFTER_WINDOW status only.
    # Compare blocking/status after removing this clock-dependent bit.
    for v in (x,z):
        v["status"]=v.status.map(lambda s:"|".join(k for k in s.split("|") if k!="T_AFTER_WINDOW") or "OK")
    report={"150ns_waveform":dict(compare(x,y.assign(status=y.status.map(lambda s:"|".join(k for k in s.split("|") if k!="T_AFTER_WINDOW") or "OK"))),reference_wall_s=wx,sparse_wall_s=wy),
            "100ns_endpoint":dict(compare(x,z,True),reference_wall_s=wx,sparse_wall_s=wz)}
    # Small full-waveform regression: extreme proton + other species, plus all refusals.
    accepted=ledger[ledger.status=="K2A_COMPUTED"]
    ids=set(accepted.sort_values("n_clouds",ascending=False).head(10).id)
    for _,g in accepted.groupby("pdg"):
        ids.update(g.head(2).id)
    ids.update(expected[expected.status=="K2A_BLOCKED_DOMAIN"].index)
    subset=out/"long_jobs.csv";jobs[jobs.id.isin(ids)].to_csv(subset,index=False)
    x,wx=run("reference",subset,7000);y,wy=run("sparse",subset,7000)
    report["7000ns_waveform"]=dict(compare(x,y),reference_wall_s=wx,sparse_wall_s=wy,n_crossings=len(ids))
    report["status"]="PASS_NUMERICAL_PARITY"
    (out/"summary.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report,indent=2))
if __name__=="__main__":main()
