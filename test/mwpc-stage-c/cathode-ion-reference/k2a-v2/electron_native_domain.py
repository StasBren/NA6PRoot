#!/usr/bin/env python3
"""Read-only diagnostic: how much native e± population could meet strict
endpoint/chord screening? Not a claim of validated microscopic trajectory."""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from electron_heed_domain_scan import PL,need,sha
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    a=ap.parse_args();R=a.root.resolve();out=R/"electron_native_domain_v1"
    need(not out.exists(),"refusing overwrite")
    cov=R/"native_response_coverage_v1";f=cov/"crossings.csv"
    s=json.loads((cov/"summary.json").read_text())
    for p,h in s["sha256"].items():need(sha(p)==h,"coverage input changed "+p)
    t=pd.read_csv(f,float_precision="round_trip")
    need(len(t)==93158 and t.id.is_unique,"coverage census")
    e=t[t.pdg.abs()==11].copy();need(len(e)==46174 and np.isclose(e.edep_eV.sum(),s["electron_positron"]["edep_eV"],rtol=1e-12),"electron census")
    e["p_MeV"]=e.p_in_GeV*1000
    e["momentum_band"]=pd.cut(e.p_MeV,[-np.inf,.3,1.,100.,np.inf],right=False,labels=["BELOW_03","NEW_03_TO_1","OLD_1_TO_100","AT_OR_ABOVE_100"]).astype(str)
    e["in_explored_interval"]=(e.p_MeV>=.3)&(e.p_MeV<=100.)
    e["chord_guard"]=(e.chord_mm>.05)&(e.chord_mm<100.)
    e["path_chord_agreement"]=(e.path_length_mm-e.chord_mm).abs()<=np.maximum(.02,.005*e.path_length_mm)
    e["small_energy_change"]=e.kinetic_loss_fraction.abs()<=.01
    e["small_endpoint_turn"]=e.turn_deg<=1.
    e["small_entry_chord_angle"]=e.entry_chord_angle_deg<=1.
    e["exit_in_explored_interval"]=e.p_out_GeV.between(.0003,.1)
    flags=["in_explored_interval","chord_guard","path_chord_agreement","small_energy_change","small_endpoint_turn","small_entry_chord_angle","exit_in_explored_interval"]
    e["all_endpoint_screen"]=e[flags].all(axis=1)
    def stats(g):
        k=g[g.all_endpoint_screen];E=float(g.edep_eV.sum())
        return dict(crossings=len(g),edep_eV=E,screened_crossings=len(k),screened_edep_eV=float(k.edep_eV.sum()),
                    screened_edep_fraction=float(k.edep_eV.sum()/E) if E else None)
    rows=[]
    for (pdg,band,outcome),g in e.groupby(["pdg","momentum_band","outcome"]):
        rows.append(dict(pdg=int(pdg),momentum_band=band,outcome=outcome,**stats(g)))
    flagstats={k:dict(failed_crossings=int((~e[k]).sum()),failed_edep_eV=float(e.loc[~e[k],"edep_eV"].sum())) for k in flags}
    report=dict(status="ELECTRON_ENDPOINT_SCREEN_NOT_VALIDATION",all=stats(e),unknown=stats(e[e.outcome=="UNKNOWN"]),
        by_pdg={str(k):stats(g) for k,g in e.groupby("pdg")},by_band={k:stats(g) for k,g in e.groupby("momentum_band")},
        failures_nonexclusive=flagstats,scope="Proposed conservative diagnostic cuts, not measured physical validity. Warning-free synthetic momentum nodes do not prove continuous interval. No gas entry/phase or local field gate, no internal path or secondary ownership verified. 100 MeV/c endpoint included in screen but grouped in >=100 table bin. Edep not signal.",
        sha256={str(p):sha(p) for p in (f,cov/"summary.json",Path(__file__).resolve())})
    out.mkdir();e.to_csv(out/"crossings.csv",index=False);pd.DataFrame(rows).to_csv(out/"by_band_status.csv",index=False)
    PL.jwrite(out/"summary.json",report)
    print(pd.DataFrame(rows).to_string(index=False));print(json.dumps(PL.jsafe(report),indent=2))
if __name__=="__main__":main()
