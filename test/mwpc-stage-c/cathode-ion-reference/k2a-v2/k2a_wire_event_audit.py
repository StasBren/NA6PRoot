#!/usr/bin/env python3
"""Diagnostic only: translate supported wires to central kernel, preserving
physical strip IDs and original primary shifts. No recovery or acceptance gate."""
import argparse,json,subprocess
from pathlib import Path
import numpy as np
import pandas as pd

def need(ok,msg):
    if not ok:raise RuntimeError(msg)
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--build",type=Path,required=True)
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    ap.add_argument("--tag",default="v1")
    a=ap.parse_args()
    r=a.root;src=r/"mixed_fast_10000_v1";prior=r/"k2a_sparse_parity_v1"
    out=r/("k2a_wire_event_audit_"+a.tag)
    exe=a.build/"k2a_benchmark_translated";kernel=r/"k2a_v2b_green_kernel_v2/kernel"
    need(not out.exists(),"refusing overwrite")
    need(exe.is_file(),"missing executable")
    need(json.loads((prior/"summary.json").read_text())["status"]=="PASS_NUMERICAL_PARITY","prior parity missing")
    out.mkdir()
    report={"status":"DIAGNOSTIC_ONLY","scope":"actual supported native cloud sources, central translation only, no independent S0 or extension","windows":{}}
    for ns,jobs in [(150,src/"k2a_jobs.csv"),(7000,prior/"long_jobs.csv")]:
        dest=out/f"translated_{ns}.csv"
        with dest.with_suffix(".log").open("w") as f:
            subprocess.run([str(exe),str(kernel),str(jobs),str(dest),str(ns)],stdout=f,stderr=subprocess.STDOUT,check=True)
        x=pd.read_csv(prior/f"sparse_{ns}.csv");y=pd.read_csv(dest)
        a0=x.drop_duplicates("id").set_index("id");b0=y.drop_duplicates("id").set_index("id")
        need(set(a0.index)==set(b0.index)==set(pd.read_csv(jobs).id),"job census mismatch")
        need(not ((a0.usable==0)&(b0.loc[a0.index].usable==1)).any(),"unexpected recovery")
        rows=[]
        manifest=pd.read_csv(jobs).set_index("id")
        yg={k:g for k,g in y[y.usable==1].groupby("id",sort=False)}
        for ident,g in x[x.usable==1].groupby("id",sort=False):
            m=pd.read_csv(manifest.loc[ident,"moments_path"])
            row={"id":ident,"max_abs_wire":int(m.wire.abs().max()),"n_clouds":len(m),
                 "pdg":int(manifest.loc[ident,"pdg"]) if "pdg" in manifest else None}
            if ident not in yg:
                row["status"]="TRANSLATED_BLOCKED";row["reason"]=b0.loc[ident,"status"];rows.append(row);continue
            h=yg[ident];keys=["plane","strip","bin"]
            g=g.set_index(keys).sort_index();h=h.set_index(keys).sort_index()
            need(g.index.equals(h.index),"physical strip/time index mismatch")
            row["status"]="COMPARED"
            for name in ("ion_fC_per_ns","prompt_fC_per_ns"):
                z=g[name].to_numpy();v=h[name].to_numpy();den=np.linalg.norm(z)
                need(np.isfinite(z).all() and np.isfinite(v).all(),"nonfinite waveform")
                row[name+"_L2"]=float(np.linalg.norm(v-z)/den) if den else None
            for plane in ("U","V"):
                for stop in (100,500,7000):
                    if stop>ns:continue
                    z=g.xs(plane,level="plane");v=h.xs(plane,level="plane")
                    z=z[z.index.get_level_values("bin")<stop//10].groupby(level="strip").ion_fC_per_ns.sum()*10
                    v=v[v.index.get_level_values("bin")<stop//10].groupby(level="strip").ion_fC_per_ns.sum()*10
                    zz=z.to_numpy();vv=v.to_numpy();p=np.abs(zz).max()
                    base=f"{plane}_Q{stop}"
                    row[base+"_max_abs_fC"]=float(np.max(np.abs(vv-zz)))
                    row[base+"_max_over_peak"]=float(np.max(np.abs(vv-zz))/p) if p else None
                    row[base+"_leading_change"]=bool(z.abs().idxmax()!=v.abs().idxmax()) if p else None
                    row[base+"_centroid_delta_strips"]=float(np.dot(z.index,np.abs(vv))/np.abs(vv).sum()-np.dot(z.index,np.abs(zz))/np.abs(zz).sum()) if np.abs(vv).sum() and np.abs(zz).sum() else None
            rows.append(row)
        df=pd.DataFrame(rows);df.to_csv(out/f"event_metrics_{ns}.csv",index=False)
        good=df[df.status=="COMPARED"]
        agg={}
        for w,g in good.groupby("max_abs_wire"):
            l=g.ion_fC_per_ns_L2.dropna()
            agg[str(w)]={"n":len(g),"ion_L2_median":float(l.median()) if len(l) else None,
                         "ion_L2_p95":float(l.quantile(.95)) if len(l) else None,
                         "ion_L2_max":float(l.max()) if len(l) else None}
            for plane in ("U","V"):
                key=f"{plane}_Q100"
                q=g[key+"_max_over_peak"].dropna()
                c=g[key+"_centroid_delta_strips"].dropna().abs()
                agg[str(w)][key+"_max_over_peak_max"]=float(q.max()) if len(q) else None
                agg[str(w)][key+"_leading_changes"]=int(g[key+"_leading_change"].fillna(False).sum())
                agg[str(w)][key+"_centroid_abs_max_strips"]=float(c.max()) if len(c) else None
        report["windows"][str(ns)]={"original_accepted":int(a0.usable.sum()),
             "translated_accepted":int(b0.usable.sum()),"by_max_abs_wire":agg,
             "newly_blocked":df.loc[df.status!="COMPARED","id"].tolist()}
    (out/"summary.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(json.dumps(report,indent=2))
if __name__=="__main__":main()
