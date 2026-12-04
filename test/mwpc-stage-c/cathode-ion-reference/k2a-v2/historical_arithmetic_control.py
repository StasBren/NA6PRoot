#!/usr/bin/env python3
"""Outcome-selected debugging only. Isolate field arithmetic and pre-init RNG."""
import argparse,json,subprocess,sys
from pathlib import Path
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"primary-lut"))
import primary_lut as PL

def need(ok,msg):
    if not ok:raise RuntimeError(msg)
def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    a.add_argument("--bin",type=Path,required=True)
    a.add_argument("--tag",default="v1")
    a=a.parse_args()
    base=a.root.resolve()/"mixed_microscopic_panel_v1/matched_start_v1"
    src=base/"historical_control_v2"
    out=base/("arithmetic_control_"+a.tag)
    need(not out.exists(),"refusing overwrite")
    plan=json.loads((src/"plan.json").read_text())
    for f,h in plan["sha256"].items():need(PL.sha256(f)==h,"historical control input changed: "+f)
    ref=pd.read_csv(src/"comparisons.csv")
    need(len(ref)==12 and ref.id.is_unique and ref.pilot_equals_fresh.all() and ref.fresh_equals_historical.sum()==5,"prior result mismatch")
    need(a.bin.is_file(),"missing diagnostic executable")
    out.mkdir()
    PL.jwrite(out/"plan.json",dict(status="DIAGNOSTIC_ONLY",binary=str(a.bin.resolve()),binary_sha256=PL.sha256(a.bin),prior_sha256=PL.sha256(src/"comparisons.csv"),
        modes=["baseline","geometry","init","both"],scope="Same 12 original outcome-selected seeds. No statistical inference."))
    rows=[]
    for z in ref.itertuples(index=False):
        job=src/z.id/"new_job.csv"
        j=pd.read_csv(job,float_precision="round_trip")
        need(len(j)==1 and j.iloc[0]["id"]==z.id and j.iloc[0]["seed"]==z.seed,"job mismatch")
        for mode in ("baseline","geometry","init","both"):
            d=out/(z.id+"_"+mode)
            with (out/(d.name+".log")).open("w") as log:
                subprocess.run([str(a.bin.resolve()),str(job),str(d),mode],stdout=log,stderr=subprocess.STDOUT,check=True)
            s=pd.read_csv(d/"status.csv")
            need(len(s)==1 and s.iloc[0]["id"]==z.id and s.iloc[0]["ok"]==1,"status mismatch")
            s=s.iloc[0];ions=int(s["callback_births"])
            need(int(s["other_endpoints"])==int(s["attached_noncollected"])+int(s["other_noncollected"]),"endpoint census")
            if mode=="baseline":need(ions==z.fresh_new_ions,"baseline diagnostic failed to reproduce existing new generator")
            rows.append(dict(id=z.id,mode=mode,ions=ions,reference_new=int(z.fresh_new_ions),reference_historical=int(z.historical_ions),
              equals_new=ions==z.fresh_new_ions,equals_historical=ions==z.historical_ions,
              collected=int(s["collected"]),attached_noncollected=int(s["attached_noncollected"]),other_noncollected=int(s["other_noncollected"])))
            pd.DataFrame(rows).to_csv(out/"comparisons.csv",index=False)
        print(z.id, "new/historical",z.fresh_new_ions,z.historical_ions, "modes",*[q["ions"] for q in rows[-4:]],flush=True)
    df=pd.DataFrame(rows)
    summary=df.groupby("mode")[["equals_new","equals_historical"]].sum().astype(int)
    print(summary.to_string())
    PL.jwrite(out/"summary.json",dict(status="DIAGNOSTIC_ONLY",jobs=48,exact_matches=summary.to_dict("index"),
      note="Pointwise agreement tests numerical/RNG equivalence only. Neither equivalence nor divergence establishes distribution-level bias."))
if __name__=="__main__":main()
