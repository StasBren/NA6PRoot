#!/usr/bin/env python3
"""Read-only final central33 domain audit and archived radial pilot census.
No new simulation, no output mutation, no acceptance of out-of-domain queries.
"""
import argparse,json,math
from pathlib import Path
import numpy as np
import pandas as pd

def need(ok,msg):
    if not ok: raise RuntimeError(msg)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    a=p.parse_args();R=a.root
    audit=R/"k2a_central33_event_audit_v1"
    metrics=pd.read_csv(audit/"metrics_150.csv")
    report=json.loads((audit/"summary.json").read_text())
    need(report["windows"]["150"]["outcomes"]=={"COMPARED":4286,"RECOVERED_NOT_VALIDATED":7,"STILL_BLOCKED":4},"unexpected audit census")
    ax=json.loads((R/"k2a_central33_v1/kernel/kernel.json").read_text())["green_axes"]
    D=np.asarray(ax["D_mm"]);P=ax["pitch_mm"];A=ax["stereo_tan"];dd=ax["dD_mm"];ds=ax["d_sub"]
    need(np.allclose(np.diff(D),dd,rtol=0,atol=1e-12),"D grid")
    jobs=pd.read_csv(R/"mixed_fast_10000_v1/k2a_jobs.csv").set_index("id")
    ledger=pd.read_csv(R/"mixed_fast_10000_v1/crossing_ledger.csv").set_index("id")
    ident="crossing_00001459"
    m=pd.read_csv(jobs.loc[ident,"moments_path"],float_precision="round_trip")
    offs=np.arange(-5,6)
    print("LONGITUDINAL REFUSAL",ident)
    print(ledger.loc[ident,["pdg","station","path_mm","momentum_GeV","n_clouds","birth_fC"]].to_string())
    print("Kernel D:",D[0],D[-1],"spacing",dd)
    print("Spectral phase +/-12 mm; all-path conservative |D| limit:",12-A*ax["max_abs_u_mm"])
    bad=[]
    for plane,sign in (("U",-1),("V",1)):
        shifts={}
        for primary,g in m.groupby("primary",sort=False):
            q=g.N_fC.to_numpy();x=g[f"D_{plane}_mm"].to_numpy()
            shifts[primary]=int(np.floor(np.sum(q/q.sum()*x)/P+.5))
        s=m.primary.map(shifts).to_numpy()
        eta=m[f"D_{plane}_mm"].to_numpy()+sign*A*3*m.wire.to_numpy()-P*s
        x=(eta-D[0])/dd
        j=np.floor(x).astype(int)[:,None]-ds*offs[None,:]
        d=eta[:,None]-P*offs[None,:]
        blocked=(j<0)|(j+1>=len(D))
        cloud=blocked.any(axis=1)
        q=m.N_fC.to_numpy()
        print("\n",plane,"required D min/max",float(d.min()),float(d.max()))
        print("Required interpolation node min/max",float(D[0]+j.min()*dd),float(D[0]+(j.max()+1)*dd))
        print("Blocked queries",int(blocked.sum()),"affected clouds",int(cloud.sum()),
              "affected birth charge fC",float(q[cloud].sum()),
              "fraction",float(q[cloud].sum()/q.sum()))
        print("Affected birth charge is NOT the missing strip signal.")
        for i,b in zip(*np.nonzero(blocked)):
            row=m.iloc[i]
            near=int(np.floor((eta[i]+P*s[i])/P+.5))
            bad.append(dict(plane=plane,primary=int(row.primary),wire=int(row.wire),charge_fC=float(row.N_fC),
                 original_shift=int(s[i]),cloud_center_shift=near,strip=int(row[f"base_{plane}"]+s[i]+offs[b]),
                 offset=int(offs[b]),D_mm=float(d[i,b]),r_eff_um=float(row.r_eff_um)))
    need(bool(bad),"did not reproduce longitudinal refusal")
    print("\nOut-of-domain queries:")
    print(pd.DataFrame(bad).to_string(index=False,max_rows=60))
    print("\nACCURACY SUMMARY — old-supported central33 comparison")
    good=metrics[metrics.status=="COMPARED"]
    for plane in ("U","V"):
        key=f"{plane}_Q100"
        print(plane,"max per-strip error/peak",good[key+"_max_over_peak"].max(),
              "leading changes",int(good[key+"_leading_change"].fillna(False).sum()),
              "max abs centroid [um]",float(good[key+"_centroid_delta_strips"].abs().max()*P*1000))
    print("\nARCHIVED RADIAL PILOT")
    d=R/"k2a_bounded_pilot_v1"
    if not (d/"crossings.csv").is_file():
        print("Existing pilot output missing; do not assume PASS.")
        return
    c=pd.read_csv(d/"crossings.csv")
    recovered=c[(c.strict_usable==0)&(c.bounded_usable==1)]
    print("jobs",len(c),"strict accepted",int(c.strict_usable.sum()),
          "bounded accepted",int(c.bounded_usable.sum()))
    print(recovered.to_string(index=False))
    if (d/"omitted_clouds.csv").is_file():
        oc=pd.read_csv(d/"omitted_clouds.csv")
        print(oc.to_string(index=False))
    else:
        print("omitted cloud table missing; incomplete pilot")
        return
    ok=(len(c)==4297 and c.id.is_unique and c.strict_usable.sum()==4286 and
        c.bounded_usable.sum()==4289 and len(recovered)==3 and
        set(recovered.id)=={"crossing_00003462","crossing_00006254","crossing_00006891"} and
        (recovered.tight_abs_usable==0).all() and (recovered.tight_rel_usable==0).all() and
        (recovered.omitted_fC>0).all() and (recovered.omitted_fC<=.001).all() and
        (recovered.omitted_fraction<=1e-6).all() and len(oc)==4 and
        set(oc.id)==set(recovered.id))
    print("ARCHIVED_CENSUS_CONSISTENT" if ok else "ARCHIVED_CENSUS_INCOMPLETE_OR_FAILED",
          "(not proof of executable terminal PASS or central33 omission integration)")
if __name__=="__main__":main()
