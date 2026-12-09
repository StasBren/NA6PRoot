#!/usr/bin/env python3
"""Read-only P1 pilot closeout: archived CIs and source placement sensitivity."""
import argparse,json,time
from pathlib import Path
import numpy as np
import pandas as pd
from electron_heed_domain_scan import PL,need,sha
from electron_factorial_v2 import RUN_ARMS,NODES
from edep_source_screen import placements,keep,measures,statistics

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    a=ap.parse_args();R=a.root.resolve();src=R/"electron_factorial_pilot_v2";out=R/"electron_factorial_pilot_audit_v1"
    need(not out.exists(),"refusing overwrite")
    s=json.loads((src/"summary.json").read_text());p=json.loads((src/"plan.json").read_text())
    need(s["status"]=="P1_PILOT" and s["n"]==64 and s["contrast_count"]==896,"pilot census")
    need(sha(src/"plan.json")==s["plan_sha256"] and sha(src/"baseline_parity.json")==s["baseline_parity_sha256"]
         and sha(src/"smoke_report.json")==s["smoke_sha256"],"pilot provenance")
    for k in ("raw_sha256","outputs"):
        for f,h in s[k].items():need(sha(src/f)==h,"pilot output changed "+f)
    need(json.loads((src/"baseline_parity.json").read_text())["status"]=="PHYSICAL_BYTES_IDENTICAL","baseline")
    need(tuple(x["arm"] for x in s["performance"])==RUN_ARMS,"performance arms")
    e=pd.read_csv(src/"events.csv",float_precision="round_trip")
    c=pd.read_csv(src/"contrasts.csv",float_precision="round_trip")
    need(len(c)==896 and not c.duplicated(["node","metric","contrast"]).any(),"contrast census")
    n=64;t0=time.perf_counter();rows=[];steps=[]
    for arm in RUN_ARMS:
        st=pd.read_csv(src/arm/"g4_steps.csv",float_precision="round_trip")
        need(len(st)==next(x["detail"]["steps"] for x in s["performance"] if x["arm"]==arm),"step census")
        for node,(E,g,v,dv) in enumerate(NODES):
            q=st[(st.node==node)&(st.edep_eV>0)]
            old=e[(e.arm==arm)&(e.node==node)].sort_values("rep")
            need(old.rep.tolist()==list(range(n)),"event identity")
            d=q.edep_eV.to_numpy()-q.niel_eV.to_numpy()
            chord=np.linalg.norm(q[["u1","v1","w1"]].to_numpy()-q[["u0","v0","w0"]].to_numpy(),axis=1)
            need((d>=-1e-9).all() and np.maximum(d,0).sum()>0,"electronic deposit")
            steps.append(dict(arm=arm,node=node,E_eV=E,geometry=g,positive_steps=len(q),
                mean_chord_mm=float(chord.mean()),edep_weighted_chord_mm=float(np.average(chord,weights=np.maximum(d,0))),
                median_chord_mm=float(np.median(chord)),p95_chord_mm=float(np.quantile(chord,.95))))
            base=dict(arm=arm,node=node,E_eV=E,geometry=g)
            for method,k in (("MIDPOINT",1),("A1_SEGMENT",8),("A1_SEGMENT",32)):
                r,z,t,w=placements(q,n,method,quadrature=k);mask=keep(z)&(w>0)
                _,m,_=measures(r[mask],z[mask],t[mask],w[mask],n,cut=False)
                stats=statistics(m)
                if k==1:
                    for i,ax in enumerate("uvw"):
                        need(np.allclose(stats[:,3+i],old["rms_"+ax+"_mm"],rtol=1e-10,atol=1e-10,equal_nan=True),"midpoint RMS parity "+str((arm,node,ax)))
                    need(np.allclose(m[:,0],old.N_mean,rtol=1e-10,atol=1e-9),"midpoint N parity")
                for rep in range(n):
                    rows.append(dict(**base,rep=rep,method=method,quadrature=k,retained_expected_pairs=m[rep,0],
                                     **{"rms_"+ax+"_mm":stats[rep,3+i] for i,ax in enumerate("uvw")}))
        del st
    data=pd.DataFrame(rows);need(len(data)==5*8*n*3,"placement event census")
    means=[];comparisons=[]
    for (node,arm),g in data.groupby(["node","arm"]):
        b=dict(node=int(node),arm=arm,E_eV=int(g.E_eV.iloc[0]),geometry=g.geometry.iloc[0])
        for met in ("rms_u_mm","rms_v_mm","rms_w_mm","retained_expected_pairs"):
            x=g.pivot(index="rep",columns="quadrature",values=met)
            for k in (1,8,32):
                val=x[k].dropna();means.append(dict(**b,metric=met,quadrature=k,n=len(val),mean=float(val.mean())))
            for lo,hi in ((1,32),(8,32)):
                delta=(x[hi]-x[lo]).dropna().to_numpy()
                rng=PL.rng_for("P1_PLACEMENT",node,arm,met,lo,hi)
                ci=np.quantile(delta[rng.integers(len(delta),size=(4000,len(delta)))].mean(axis=1),[.025,.975]).tolist() if len(delta) else []
                comparisons.append(dict(**b,metric=met,quadrature_from=lo,quadrature_to=hi,n_paired=len(delta),difference=float(delta.mean()) if len(delta) else None,ci95=ci))
    m=pd.DataFrame(means);d=pd.DataFrame(comparisons);l=pd.DataFrame(steps)
    out.mkdir()
    for f,q in (("placement_events.csv",data),("placement_means.csv",m),("placement_differences.csv",d),("step_chords.csv",l)):
        q.to_csv(out/f,index=False)
    # Preserve original pointwise intervals; no significance-based filtering.
    focus=c[c.metric.isin(["rms_u_mm","avalanche_multiwire","edep_eV","contained"])&
            c.contrast.isin(["SS_at_MB","SS_at_PEN","PEN_at_URBAN","PEN_at_SS","interaction","I1896_at_URBAN_MB"])]
    focus.to_csv(out/"pilot_contrasts.csv",index=False)
    PL.jwrite(out/"summary.json",dict(status="READ_ONLY_PLACEMENT_SENSITIVITY_NOT_TRANSPORT_VALIDATION",
        input_summary_sha256=sha(src/"summary.json"),script_sha256=sha(Path(__file__).resolve()),
        placement_rows=len(data),contrast_rows=len(focus),seconds=time.perf_counter()-t0,
        output_sha256={f.name:sha(f) for f in out.iterdir() if f.is_file()},
        scope="Identical archived G4 events, midpoint vs uniform straight-chord deposition quadrature 8/32, same gas/wire acceptance. No new transport or avalanche, no claim of physical within-step energy distribution. Paired event-level placement differences; RMS conditional on positive retained weight. No LUT occupancy recalculation in this audit; retain original event count law and avoid confounding position quadrature with response changes. Original factorial CIs pointwise exploratory."))
    print("MIDPOINT vs SEGMENT mean RMS u (mm)")
    print(m[m.metric=="rms_u_mm"].pivot(index=["E_eV","geometry","arm"],columns="quadrature",values="mean").to_string())
    print("\nPlacement differences and 8->32 convergence (u RMS)")
    print(d[d.metric=="rms_u_mm"][["E_eV","geometry","arm","quadrature_from","quadrature_to","difference","ci95"]].to_string(index=False))
    print("\nPilot factorial contrasts: transverse RMS and multiwire")
    print(focus[focus.metric.isin(["rms_u_mm","avalanche_multiwire"])][["E_eV","geometry","metric","contrast","difference","ci95"]].to_string(index=False))
    print("\nPilot boundary Edep and containment contrasts")
    print(focus[focus.geometry.isin(["EDGE_OUT","NEAR_EXIT_OUTWARD"])&focus.metric.isin(["edep_eV","contained"])][["E_eV","geometry","metric","contrast","difference","ci95"]].to_string(index=False))
    print("REPORT",out/"summary.json")
if __name__=="__main__":main()
