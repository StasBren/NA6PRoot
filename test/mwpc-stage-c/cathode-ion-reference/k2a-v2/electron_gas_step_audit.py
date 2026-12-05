#!/usr/bin/env python3
"""Compare event/chamber deposited-energy sums, never raw track IDs vs MCKine."""
import argparse,json,subprocess
from pathlib import Path
import numpy as np
import pandas as pd
from electron_heed_domain_scan import PL,need,sha
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    a=ap.parse_args();R=a.root.resolve();out=R/"electron_gas_step_audit_v1"
    need(not out.exists(),"refusing overwrite")
    bank=R/"mixed_crossings_100000_v1"
    f=bank/"crossings.csv";rootfile=Path((bank/"native_bank.txt").read_text().strip())/"HitsMuonSpec.root"
    need(rootfile.is_file() and sha(f)=="0436d081b1ec50106fee919d7304d9806300bd328dcbcaa26e9d222846824292","native identity")
    log=(bank/"transport.log").read_text(errors="replace")
    need("--workers 1" in log or "will run 1 processes" in log,"one-worker event numbering not established; inspect transport log")
    macro=Path(__file__).resolve().with_name("electron_gas_step_export.C")
    out.mkdir()
    p=out/"raw_track_groups.csv"
    with (out/"export.log").open("w") as l:
        subprocess.run(["root","-l","-b","-q",f'{macro}("{rootfile}","{p}")'],stdout=l,stderr=subprocess.STDOUT,check=True)
    need("GAS_STEP_EXPORT_COMPLETE" in (out/"export.log").read_text(),"ROOT export incomplete")
    s=pd.read_csv(p,float_precision="round_trip")
    n=pd.read_csv(f,float_precision="round_trip")
    need(len(n)==93158 and not s.duplicated(["event","det_id","raw_track_id"]).any(),"census")
    need((s.steps>0).all() and (s.edep_eV>0).all(),"step positivity")
    k=["event","det_id"]
    sg=s.groupby(k).agg(step_edep_eV=("edep_eV","sum"),step_rows=("steps","sum"),raw_track_groups=("raw_track_id","size"),outside_v_steps=("outside_v_steps","sum")).reset_index()
    hg=n.groupby(k).agg(hit_edep_eV=("edep_eV","sum"),crossings=("hit_index","size"),kept_track_groups=("track_id","nunique")).reset_index()
    t=sg.merge(hg,on=k,how="outer",indicator=True)
    t["step_minus_hit_eV"]=t.step_edep_eV.fillna(0)-t.hit_edep_eV.fillna(0)
    t["agreement_within_rounding"]=t.step_minus_hit_eV.abs()<=np.maximum(.01,1e-6*t.hit_edep_eV.fillna(0))
    total_step=float(s.edep_eV.sum());total_hit=float(n.edep_eV.sum())
    report=dict(status="GAS_STEP_EVENT_CHAMBER_CENSUS_NOT_TRACK_MAPPING",positive_step_rows=int(s.steps.sum()),raw_track_chamber_groups=len(s),
       hit_crossings=len(n),step_edep_eV=total_step,hit_edep_eV=total_hit,relative_step_minus_hit=total_step/total_hit-1,
       group_counts=t["_merge"].value_counts().to_dict(),groups_within_rounding=int(t.agreement_within_rounding.sum()),
       step_only_edep_eV=float(t.loc[t["_merge"]=="left_only","step_edep_eV"].sum()),
       hit_only_edep_eV=float(t.loc[t["_merge"]=="right_only","hit_edep_eV"].sum()),
       abs_group_discrepancy_eV=float(t.step_minus_hit_eV.abs().sum()),outside_v_steps=int(s.outside_v_steps.sum()),
       groups_one_positive_step=int((s.steps==1).sum()),groups_one_positive_step_edep_eV=float(s.loc[s.steps==1,"edep_eV"].sum()),
       scope="One worker archive. No raw ID to kept track ID association or PDG assignment. Positive Edep step endpoints only; first positive step is NOT necessarily the entry step. Multiple visits by same raw track/chamber aggregated. Native path_length_mm is endpoint chord, not integrated track length. Source code records Edep steps before hit start logic, hit accumulation excludes start steps and may have other differences; mismatch is diagnostic, not automatically a bug or assignable to specific particles. Edep is not ion pair count.",
       sha256={str(x):sha(x) for x in (rootfile,f,bank/"transport.log",macro,p,Path(__file__).resolve())})
    t.to_csv(out/"event_chamber_comparison.csv",index=False)
    PL.jwrite(out/"summary.json",report)
    print(json.dumps(PL.jsafe(report),indent=2))
    print("REPORT",out/"summary.json")
if __name__=="__main__":main()
