#!/usr/bin/env python3
"""Read-only coverage and timing audit for the completed electron-capable pilot.
Native entrance momentum reconstructed even for geometry refusals.
No changed source threshold, geometry, LUT or kernel.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd

def need(ok,msg):
    if not ok: raise RuntimeError(msg)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    a=p.parse_args();r=a.root
    d=r/"mixed_fast_10000_v2"
    s=json.loads((d/"summary.json").read_text())
    x=pd.read_csv(d/"crossing_ledger.csv")
    t=pd.read_csv(r/"mixed_full_geometry_10000_v1/crossings.csv")
    need(len(x)==len(t)==8897 and x.id.is_unique,"native row census")
    keys=["event","hit_index","track_id","det_id","station","pdg"]
    need(np.array_equal(x[keys].to_numpy(),t[keys].to_numpy()),"native identity mismatch")
    need(x.status.value_counts().to_dict()==s["statuses"],"status census mismatch")
    x["p_in_MeV"]=1000*np.linalg.norm(t[["pu_in_GeV","pv_in_GeV","pw_in_GeV"]].to_numpy(),axis=1)
    x["p_out_MeV"]=1000*np.linalg.norm(t[["pu_out_GeV","pv_out_GeV","pw_out_GeV"]].to_numpy(),axis=1)
    x["p_bin_MeV"]=pd.cut(x.p_in_MeV,[-np.inf,.1,.3,1,3,10,30,100,1000,np.inf],right=False)
    x["L_bin_mm"]=pd.cut(x.path_mm,[-np.inf,.01,.05,.1,.5,1,3,6,10,100,np.inf],right=False)
    print("PDG x outcome")
    print(pd.crosstab(x.pdg,x.status).to_string())
    e=x[x.pdg.abs()==11]
    for pdg in (11,-11):
        y=e[e.pdg==pdg]
        print("\nPDG",pdg,"momentum bins [MeV/c]")
        print(pd.crosstab(y.p_bin_MeV,y.status).to_string())
        print("Chord length bins [mm]")
        print(pd.crosstab(y.L_bin_mm,y.status).to_string())
    print("\nGeometry refusal reasons by PDG")
    g=x[x.status=="GEOMETRY_BLOCKED"]
    print(g.groupby(["pdg","k2a_status"],dropna=False).size().to_string())
    print("\nHeed source refusals: candidate threshold/length/gas checks")
    h=x[x.status=="OUTSIDE_HEED_SOURCE_DOMAIN"].copy()
    raw=t.loc[h.index]
    h["p_below_guard"]=h.p_in_MeV<np.where(h.pdg.abs()==11,1.,30.)
    h["short_or_long_chord"]=~((h.path_mm>.05)&(h.path_mm<100.))
    h["gas_endpoint_outside"]=raw[["v_in_mm","v_out_mm"]].abs().max(axis=1) > 3.00001
    print(h.groupby(["pdg","p_below_guard","short_or_long_chord","gas_endpoint_outside"],dropna=False).size().to_string())
    print("These reconstructed flags can overlap; inspect precision-boundary cases.")
    print("\nK2A domain refusals by PDG/status")
    b=x[x.status=="K2A_BLOCKED_DOMAIN"]
    print(b.groupby(["pdg","k2a_status"],dropna=False).size().to_string())
    print(b[["id","pdg","station","p_in_MeV","path_mm","n_clouds","birth_fC","k2a_status"]].to_string(index=False))
    print("\nOld/new paired Q100 and stage wall time:")
    for k in ("old_accepted","common_accepted","bounded_accepted","U_common_Q100","V_common_Q100","seconds"):
        print(k,json.dumps(s.get(k),allow_nan=False))
    c=x[(x.status=="K2A_COMPUTED") & (x.old_k2a_usable.astype(str).str.lower()=="true")]
    print("Common accepted K2A compute seconds, old/new:",
          c.old_k2a_evaluate_ms.sum()/1000,c.k2a_evaluate_ms.sum()/1000)
    for pdg in (11,-11):
        y=e[(e.pdg==pdg)&(e.status=="K2A_COMPUTED")]
        print("\nPDG",pdg,"successful response timing",len(y))
        for k in ("source_compute_ms","lut_compute_ms","k2a_evaluate_ms","response_compute_ms"):
            v=y[k].dropna()
            if len(v): print(k,"n",len(v),"mean",v.mean(),"median",v.median(),"p95",v.quantile(.95))
    print("\nDIAGNOSTIC ONLY: thresholds unchanged, no physical validation inferred.")
if __name__=="__main__":
    main()
