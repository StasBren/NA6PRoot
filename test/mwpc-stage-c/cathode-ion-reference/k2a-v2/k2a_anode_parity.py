#!/usr/bin/env python3
"""Experimental exact anode-node aggregation vs validated sparse evaluator."""
import argparse,json,subprocess,time,hashlib
from pathlib import Path
import numpy as np
import pandas as pd

def need(ok,msg):
    if not ok:raise RuntimeError(msg)
def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1<<20),b""):h.update(b)
    return h.hexdigest()
def main():
    p=argparse.ArgumentParser()
    p.add_argument("--build",type=Path,required=True)
    p.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    p.add_argument("--tag",default="v1")
    p.add_argument("--long",action="store_true",help="also compare 37 selected 7us jobs")
    a=p.parse_args()
    root=a.root.resolve();src=root/"mixed_fast_10000_v1";prior=root/"k2a_sparse_parity_v1"
    out=root/("k2a_anode_parity_"+a.tag);k=root/"k2a_v2b_green_kernel_v2/kernel"
    need(not out.exists(),"refusing overwrite")
    need(json.loads((prior/"summary.json").read_text())["status"]=="PASS_NUMERICAL_PARITY","sparse parity gate missing")
    jobs=src/"k2a_jobs.csv"
    ledger=pd.read_csv(src/"crossing_ledger.csv").set_index("id")
    jj=pd.read_csv(jobs)
    need(len(jj)==4297 and jj.id.is_unique,"job census mismatch")
    need(ledger.loc[jj.id,"status"].value_counts().to_dict()=={"K2A_COMPUTED":4286,"K2A_BLOCKED_DOMAIN":11},"baseline census")
    exe={n:a.build/("k2a_benchmark_"+n) for n in ("sparse","anode")}
    for f in exe.values():need(f.is_file(),"missing "+str(f))
    out.mkdir()
    def run(name,manifest,window,endpoint,label):
        dest=out/(label+"_"+name+".csv")
        cmd=[str(exe[name]),str(k),str(manifest),str(dest),str(window)]
        if endpoint:cmd.append("endpoint")
        t=time.perf_counter()
        with dest.with_suffix(".log").open("w") as f:
            subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True)
        elapsed=time.perf_counter()-t
        return pd.read_csv(dest),elapsed
    def compare(manifest,window,endpoint,label):
        x,wx=run("sparse",manifest,window,endpoint,label)
        y,wy=run("anode",manifest,window,endpoint,label)
        keys=["id","status","usable","birth_fC","blocked_fC","plane","strip","bin"]
        need(x[keys].equals(y[keys]),"status/charge/physical channel order differs")
        ids=pd.read_csv(manifest).id
        ux=x.drop_duplicates("id").set_index("id")
        uy=y.drop_duplicates("id").set_index("id")
        need(set(ux.index)==set(ids),"result census")
        expected=ledger.loc[ids,"status"].eq("K2A_COMPUTED")
        need(ux.loc[ids,"usable"].eq(expected.astype(int)).all(),"baseline usability differs")
        cols=["ion_fC_per_ns","prompt_fC_per_ns"]
        report={}
        for c in cols:
            av=x.loc[x.usable==1,c].to_numpy()
            bv=y.loc[y.usable==1,c].to_numpy()
            need(np.isfinite(av).all() and np.isfinite(bv).all(),"nonfinite output")
            need(np.allclose(av,bv,rtol=1e-10,atol=1e-9),"signal parity failed "+c)
            d=av-bv;norm=np.linalg.norm(av)
            report[c]={"max_abs_delta":float(np.max(np.abs(d))),"relative_L2":float(np.linalg.norm(d)/norm) if norm else None}
        tx=float(ux.eval_ms.sum())/1000;ty=float(uy.eval_ms.sum())/1000
        heavy="crossing_00005514"
        report.update(n_jobs=len(ids),sparse_eval_s=tx,anode_eval_s=ty,
                      speedup_vs_sparse=tx/ty,sparse_wall_s=wx,anode_wall_s=wy)
        if heavy in ux.index:
            v=float(ux.loc[heavy,"eval_ms"]);w=float(uy.loc[heavy,"eval_ms"])
            report["heavy_proton"]={"id":heavy,"sparse_ms":v,"anode_ms":w,"speedup":v/w}
        print(label,json.dumps(report),flush=True)
        return report
    report={"scope":"Numerical parity with unchanged sparse-time evaluator, no radial omission or wire translation",
            "job_manifest_sha256":sha(jobs),"binary_sha256":{n:sha(f) for n,f in exe.items()},
            "endpoint_100ns":compare(jobs,100,True,"endpoint100"),
            "waveform_150ns":compare(jobs,150,False,"waveform150")}
    if a.long:report["waveform_7000ns"]=compare(prior/"long_jobs.csv",7000,False,"waveform7000")
    report["status"]="PASS_ANODE_NUMERICAL_PARITY"
    (out/"summary.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report,indent=2))
if __name__=="__main__":main()
