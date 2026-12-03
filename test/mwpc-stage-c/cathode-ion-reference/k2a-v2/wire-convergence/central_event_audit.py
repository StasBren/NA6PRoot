#!/usr/bin/env python3
"""Compare new central33 candidate on saved native sources. Old out-of-domain
events have no old reference; report recovery separately, never as accuracy."""
import argparse,hashlib,json,subprocess,time
from pathlib import Path
import numpy as np
import pandas as pd

def need(ok,msg):
    if not ok:raise RuntimeError(msg)
def sha(p):
    h=hashlib.sha256()
    with Path(p).open("rb") as f:
        for b in iter(lambda:f.read(1<<20),b""):h.update(b)
    return h.hexdigest()
def stats(v):
    z=np.asarray(v,dtype=float);z=z[np.isfinite(z)]
    return dict(n=len(z),median=float(np.median(z)),p95=float(np.quantile(z,.95)),max=float(z.max())) if len(z) else dict(n=0)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--build",type=Path,required=True)
    p.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    p.add_argument("--tag",default="v1")
    a=p.parse_args();r=a.root.resolve()
    src=r/"mixed_fast_10000_v1";prior=r/"k2a_sparse_parity_v1";new=r/"k2a_central33_v1";k=new/"kernel"
    out=r/("k2a_central33_event_audit_"+a.tag);need(not out.exists(),"refusing overwrite")
    build=json.loads((new/"summary.json").read_text())
    need(build["status"]=="BUILT_NOT_VALIDATED","wrong build state")
    for f in (k/"K.npy",k/"KPHI0.npy",k/"kernel.json"):
        need(sha(f)==build["sha256"][str(f)],"central kernel hash mismatch")
    need(json.loads((prior/"summary.json").read_text())["status"]=="PASS_NUMERICAL_PARITY","old parity missing")
    exe=a.build/"k2a_benchmark_central33";need(exe.is_file(),"missing executable")
    ledger=pd.read_csv(src/"crossing_ledger.csv").set_index("id")
    jobs=pd.read_csv(src/"k2a_jobs.csv")
    need(len(jobs)==4297 and jobs.id.is_unique,"job census")
    out.mkdir()
    report={"status":"DIAGNOSTIC_ONLY","scope":"same LUT2 moments, new interior field and translation vs old strict K2A; recovered crossings not independent validation",
            "kernel_sha256":build["sha256"][str(k/"kernel.json")],"binary_sha256":sha(exe),"windows":{}}
    # Include all eight wide cases and eight D refusals in long window.
    oldblocked=ledger.loc[jobs.id]
    ids=set(oldblocked[oldblocked.status=="K2A_BLOCKED_DOMAIN"].index)
    tr=json.loads((r/"k2a_wire_event_audit_v1/summary.json").read_text())
    ids.update(tr["windows"]["150"]["newly_blocked"])
    ids.update(pd.read_csv(prior/"long_jobs.csv").id)
    long=out/"long_jobs.csv";jobs[jobs.id.isin(ids)].to_csv(long,index=False)
    # Old reference for enlarged long subset, using validated exact sparse executable.
    oldexe=a.build/"k2a_benchmark_sparse";need(oldexe.is_file(),"missing sparse executable")
    oldkernel=r/"k2a_v2b_green_kernel_v2/kernel"
    def run(exe,ker,manifest,dest,ns):
        t=time.perf_counter()
        with dest.with_suffix(".log").open("w") as f:
            subprocess.run([str(exe),str(ker),str(manifest),str(dest),str(ns)],stdout=f,stderr=subprocess.STDOUT,check=True)
        elapsed=time.perf_counter()-t
        return pd.read_csv(dest),elapsed
    for ns,manifest in [(150,src/"k2a_jobs.csv"),(7000,long)]:
        if ns==150:
            x=pd.read_csv(prior/"sparse_150.csv");oldwall=None
        else:x,oldwall=run(oldexe,oldkernel,manifest,out/"old_7000.csv",ns)
        y,newwall=run(exe,k,manifest,out/f"central_{ns}.csv",ns)
        x0=x.drop_duplicates("id").set_index("id");y0=y.drop_duplicates("id").set_index("id")
        mm=pd.read_csv(manifest).set_index("id")
        need(set(x0.index)==set(y0.index)==set(mm.index),"result census")
        need(x0.birth_fC.sort_index().equals(y0.birth_fC.sort_index()),"source charge changed")
        xg={ident:g for ident,g in x[x.usable==1].groupby("id",sort=False)}
        yg={ident:g for ident,g in y[y.usable==1].groupby("id",sort=False)}
        rows=[]
        for ident in mm.index:
            m=pd.read_csv(mm.loc[ident,"moments_path"])
            row=dict(id=ident,pdg=int(ledger.loc[ident,"pdg"]),max_abs_wire=int(m.wire.abs().max()),n_clouds=len(m),
                     original_status=x0.loc[ident,"status"],central_status=y0.loc[ident,"status"],
                     birth_fC=float(y0.loc[ident,"birth_fC"]),central_eval_ms=float(y0.loc[ident,"eval_ms"]))
            if ident not in yg:
                row["status"]="NEWLY_BLOCKED" if ident in xg else "STILL_BLOCKED"
            elif ident not in xg:
                row["status"]="RECOVERED_NOT_VALIDATED"
            else:
                row["status"]="COMPARED"
                keys=["plane","strip","bin"]
                g=xg[ident].set_index(keys).sort_index();h=yg[ident].set_index(keys).sort_index()
                need(g.index.equals(h.index),"physical channel/time mismatch")
                for c in ("ion_fC_per_ns","prompt_fC_per_ns"):
                    v=g[c].to_numpy();w=h[c].to_numpy()
                    need(np.isfinite(v).all() and np.isfinite(w).all(),"nonfinite output")
                    norm=np.linalg.norm(v)
                    row[c+"_L2"]=float(np.linalg.norm(w-v)/norm) if norm else None
                for plane in ("U","V"):
                    for stop in (100,500,7000):
                        if stop>ns:continue
                        v=g.xs(plane,level="plane");w=h.xs(plane,level="plane")
                        v=v[v.index.get_level_values("bin")<stop//10].groupby(level="strip").ion_fC_per_ns.sum()*10
                        w=w[w.index.get_level_values("bin")<stop//10].groupby(level="strip").ion_fC_per_ns.sum()*10
                        vv=v.to_numpy();ww=w.to_numpy();peak=np.abs(vv).max();den=vv.sum()
                        key=f"{plane}_Q{stop}"
                        row[key+"_max_over_peak"]=float(np.max(np.abs(ww-vv))/peak) if peak else None
                        row[key+"_signed_rel"]=float((ww.sum()-den)/den) if den else None
                        row[key+"_leading_change"]=bool(v.abs().idxmax()!=w.abs().idxmax()) if peak else None
                        row[key+"_centroid_delta_strips"]=float(np.dot(v.index,np.abs(ww))/np.abs(ww).sum()-np.dot(v.index,np.abs(vv))/np.abs(vv).sum()) if np.abs(vv).sum() and np.abs(ww).sum() else None
            if ident in yg:
                h=yg[ident]
                need(np.isfinite(h[["ion_fC_per_ns","prompt_fC_per_ns"]]).all().all(),"nonfinite candidate output")
                need(not h.duplicated(["plane","strip","bin"]).any(),"duplicate physical channels")
                # Independently reconstruct original primary shift windows.
                for plane in ("U","V"):
                    labels=set()
                    for _,z in m.groupby("primary",sort=False):
                        q=z.N_fC.to_numpy();D=z[f"D_{plane}_mm"].to_numpy()
                        s=int(np.floor(np.sum(q/q.sum()*D)/1.7+.5))
                        base=int(z[f"base_{plane}"].iloc[0])
                        labels.update(range(base+s-5,base+s+6))
                    need(labels==set(h[h.plane==plane].strip.astype(int)),"original strip windows not preserved")
            rows.append(row)
        df=pd.DataFrame(rows);df.to_csv(out/f"metrics_{ns}.csv",index=False)
        good=df[df.status=="COMPARED"]
        agg={}
        for w,g in good.groupby("max_abs_wire"):
            z={"n":len(g),"ion_L2":stats(g.ion_fC_per_ns_L2),"prompt_L2":stats(g.prompt_fC_per_ns_L2)}
            for plane in ("U","V"):
                for stop in (100,500,7000):
                    if stop>ns:continue
                    key=f"{plane}_Q{stop}"
                    z[key]={"max_over_peak":stats(g[key+"_max_over_peak"]),
                            "abs_signed_relative":stats(g[key+"_signed_rel"].abs()),
                            "centroid_abs_strips":stats(g[key+"_centroid_delta_strips"].abs()),
                            "leading_changes":int(g[key+"_leading_change"].fillna(False).sum())}
            agg[str(w)]=z
        report["windows"][str(ns)]={"n_jobs":len(df),"outcomes":df.status.value_counts().to_dict(),
           "by_max_abs_wire":agg,"old_eval_s":float(x0.eval_ms.sum())/1000,
           "central_eval_s":float(y0.eval_ms.sum())/1000,"old_wall_s":oldwall,"central_wall_s":newwall,
           "recovered":df[df.status=="RECOVERED_NOT_VALIDATED"].id.tolist(),
           "newly_blocked":df[df.status=="NEWLY_BLOCKED"].id.tolist(),
           "still_blocked":df[df.status=="STILL_BLOCKED"][["id","central_status"]].to_dict("records")}
        print(ns,report["windows"][str(ns)]["outcomes"],flush=True)
    (out/"summary.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(json.dumps({n:{k:z for k,z in v.items() if k!="by_max_abs_wire"} for n,v in report["windows"].items()},indent=2))
    print("COMPLETE DIAGNOSTIC",out/"summary.json")
if __name__=="__main__":main()
