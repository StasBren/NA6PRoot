#!/usr/bin/env python3
"""Verify saved original-stack IDs and associate positive-deposit groups
with retained truth; no geometric matching, no inferred identities.
"""
import argparse,json,os,re,subprocess
from pathlib import Path
import numpy as np
import pandas as pd
from electron_heed_domain_scan import PL,need,sha
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    ap.add_argument("--tag",default="v2")
    a=ap.parse_args();R=a.root.resolve()
    need(re.fullmatch(r"v[0-9]+",a.tag) is not None,"invalid tag")
    out=R/("electron_gas_step_identity_"+a.tag)
    need(not out.exists(),"refusing overwrite")
    bank=R/"mixed_crossings_100000_v1";audit=R/"electron_gas_step_audit_v1"
    report=json.loads((audit/"summary.json").read_text())
    for p,h in report["sha256"].items():need(sha(p)==h,"archive changed "+p)
    need(report["positive_step_rows"]==114945 and report["raw_track_chamber_groups"]==84922 and report["groups_within_rounding"]==21139,"archive audit census")
    root=Path((bank/"native_bank.txt").read_text().strip())/"MCKine.root"
    need(root.is_file(),"missing matched MCKine")
    prefix=os.environ.get("NA6P_STAGEC_INSTALL_PREFIX")
    need(bool(prefix),"source activate_pi_stagec_env.sh first")
    simlib=Path(prefix).resolve()/"lib/libsimLib.so"
    need(simlib.is_file(),"missing selected simLib")
    ldd=subprocess.run(["ldd",str(simlib)],capture_output=True,text=True,check=True)
    need("not found" not in ldd.stdout+ldd.stderr,"unresolved simLib dependencies")
    macro=Path(__file__).resolve().with_name("electron_raw_track_map.C")
    out.mkdir();p=out/"track_map.csv"
    (out/"ldd.txt").write_text(ldd.stdout+ldd.stderr)
    with (out/"export.log").open("w") as l:
        subprocess.run(["root","-l","-b","-q",f'{macro}("{root}","{p}","{simlib}")'],stdout=l,stderr=subprocess.STDOUT,check=True)
    trace=(out/"export.log").read_text()
    need("RAW_TRACK_DICTIONARY_READY" in trace and "RAW_TRACK_MAP_COMPLETE" in trace,"map export incomplete")
    m=pd.read_csv(p);n=pd.read_csv(bank/"crossings.csv",float_precision="round_trip");s=pd.read_csv(audit/"raw_track_groups.csv",float_precision="round_trip")
    need(len(n)==93158 and len(s)==84922 and m.event.nunique()==147,"input census")
    need(not m.duplicated(["event","track_id"]).any() and not m.duplicated(["event","raw_track_id"]).any(),"mapping bijection")
    h=n.merge(m,on=["event","track_id"],how="left",validate="many_to_one",suffixes=("","_truth"),indicator=True)
    need(h["_merge"].eq("both").all() and h.pdg.eq(h.pdg_truth).all() and h.mother_track_id.eq(h.mother_track_id_truth).all(),"native truth mismatch")
    k=["event","det_id","raw_track_id"]
    hg=h.groupby(k).agg(hit_edep_eV=("edep_eV","sum"),crossings=("hit_index","size"),pdg=("pdg","first"),track_id=("track_id","first")).reset_index()
    t=s.merge(hg,on=k,how="outer",validate="one_to_one",indicator="match")
    t["step_minus_hit_eV"]=t.edep_eV.fillna(0)-t.hit_edep_eV.fillna(0)
    t["within_rounding"]=t.step_minus_hit_eV.abs()<=np.maximum(.01,1e-6*t.hit_edep_eV.fillna(0))
    # A raw group can lack a retained hit. Keep it and classify, never force a PDG.
    truth=m[["event","raw_track_id","track_id","pdg","is_primary","creator_process","vx_cm","vy_cm","vz_cm","birth_time_s"]]
    t=t.drop(columns=["pdg","track_id"]).merge(truth,on=["event","raw_track_id"],how="left",validate="many_to_one",indicator="truth_match")
    t["species"]=t.pdg.map(lambda x:str(int(x)) if pd.notna(x) else "UNKNOWN")
    def stats(g):
        E=float(g.edep_eV.sum())
        one=g[g.steps==1]
        return dict(groups=len(g),hit_crossings=int(g.crossings.sum()),positive_steps=int(g.steps.sum()),step_edep_eV=E,
            hit_edep_eV=float(g.hit_edep_eV.sum()),step_only_groups=int(g.match.eq("left_only").sum()),hit_only_groups=int(g.match.eq("right_only").sum()),
            mismatched_groups=int((~g.within_rounding).sum()),absolute_discrepancy_eV=float(g.step_minus_hit_eV.abs().sum()),
            one_positive_step_groups=len(one),one_positive_step_edep_eV=float(one.edep_eV.sum()),
            one_positive_step_edep_fraction=float(one.edep_eV.sum()/E) if E>0 else None,
            outside_v_steps=int(g.outside_v_steps.sum()),multiple_hit_groups=int((g.crossings>1).sum()))
    by={k:stats(g) for k,g in t.groupby("species")}
    e=t[t.pdg.abs()==11];ee=e[e.match.eq("both")&e.within_rounding]
    t.to_csv(out/"groups.csv",index=False);pd.DataFrame.from_dict(by,orient="index").rename_axis("pdg").to_csv(out/"by_pdg.csv")
    t[(~t.within_rounding)|t.match.eq("left_only")|t.truth_match.ne("both")].to_csv(out/"unresolved_groups.csv",index=False)
    result=dict(status="RAW_TRACK_IDENTITY_AUDIT_NOT_SOURCE_VALIDATION",saved_truth_tracks=len(m),all=stats(t),
        truth_match_counts=t.truth_match.value_counts().to_dict(),match_counts=t.match.value_counts().to_dict(),
        electron_positron=stats(e),electron_positron_matched=stats(ee),by_pdg=by,
        scope="Original raw ID from GetSecondMother, explicitly verified unique and joined against exported native PDG and first mother. Aggregated by event/chamber/track, not individual repeated crossings. Positive-deposit step endpoints only, no true step length/time, no full secondary ownership. No source sampling or detector response. Unknown groups preserved.",
        sha256={str(f):sha(f) for f in (root,p,simlib,bank/"crossings.csv",audit/"raw_track_groups.csv",audit/"summary.json",macro,Path(__file__).resolve(),out/"groups.csv")})
    PL.jwrite(out/"summary.json",result)
    print(pd.DataFrame.from_dict(by,orient="index").to_string());print(json.dumps(PL.jsafe({k:v for k,v in result.items() if k not in ("by_pdg","sha256")}),indent=2))
    print("REPORT",out/"summary.json")
if __name__=="__main__":main()
