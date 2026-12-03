#!/usr/bin/env python3
"""Summarize independent ion trajectory width convergence; no signal acceptance."""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory",type=Path)
    a=p.parse_args();d=a.directory
    if (d/"complete.txt").read_text().strip()!="paths=1024":raise RuntimeError("incomplete paths")
    x=pd.read_csv(d/"paths.csv")
    if len(x)!=1024*701:raise RuntimeError("wrong row count")
    keys=["r_um","theta_index","t_ns"]
    def get(n,k):
        z=x[(x.n_wires==n)&(x.wire==k)].set_index(keys).sort_index()
        if len(z)!=64*701 or not z.index.is_unique or not np.isfinite(z[["u_local_mm","v_mm","end_ns"]]).all().all():raise RuntimeError("bad path census")
        return z
    def compare(a,b):
        if not a.index.equals(b.index):raise RuntimeError("mismatched starts/time")
        delta=a[["u_local_mm","v_mm"]].to_numpy()-b[["u_local_mm","v_mm"]].to_numpy()
        e=np.linalg.norm(delta,axis=1)*1000
        dt=(a.end_ns-b.end_ns).abs()
        return dict(max_path_delta_um=float(e.max()),rms_path_delta_um=float(np.sqrt(np.mean(e*e))),
                    max_end_time_delta_ns=float(dt.max()),max_relative_end_time_delta=float((dt/b.end_ns).max()))
    report={"scope":"fixed-field Ar+ trajectories only, sampled at 10 ns through 7 us, not weighting or avalanche validation",
            "central_width_convergence":{},"off_center_periodicity":{}}
    for n,m in [(9,17),(17,33),(33,65),(9,65)]:
        report["central_width_convergence"][f"{n}_vs_{m}"]=compare(get(n,0),get(m,0))
    for n in (9,17,33,65):
        report["off_center_periodicity"][str(n)]={str(k):compare(get(n,k),get(n,0)) for k in ([-3,3] if n<33 else [-8,-3,3,8])}
    f=d/"summary.json"
    with f.open("x") as out:json.dump(report,out,indent=2,allow_nan=False)
    print(json.dumps(report,indent=2))
if __name__=="__main__":main()
