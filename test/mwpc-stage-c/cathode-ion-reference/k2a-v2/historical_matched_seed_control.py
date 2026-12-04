#!/usr/bin/env python3
"""Small diagnostic: original pilot vs fresh new and historical generator.
Use exact existing pilot starts/seeds, one process per electron. No fit.
Historical generator kept unchanged; synthetic crossing is NOT a real muon.
"""
import argparse,csv,hashlib,json,subprocess,sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"primary-lut"))
import extra_electrons as E
import primary_lut as PL

def need(ok,msg):
    if not ok:raise RuntimeError(msg)
def sha(p):return PL.sha256(p)
def run(args,log):
    with log.open("w") as f:
        subprocess.run([str(x) for x in args],stdout=f,stderr=subprocess.STDOUT,check=True)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    p.add_argument("--historical-bin",type=Path,required=True)
    p.add_argument("--new-bin",type=Path,required=True)
    p.add_argument("--tag",default="v1")
    a=p.parse_args();R=a.root.resolve()
    old=a.historical_bin.resolve();new=a.new_bin.resolve()
    need(old.is_file() and new.is_file(),"missing executable")
    base=R/"mixed_microscopic_panel_v1/matched_start_v1"
    out=base/("historical_control_"+a.tag)
    need(not out.exists(),"refusing overwrite")
    gate=json.loads((base/"plan.json").read_text())
    for f,h in gate["sha256"].items():need(sha(f)==h,"pilot hash mismatch "+f)
    j=pd.read_csv(base/"jobs.csv",float_precision="round_trip")
    s=pd.read_csv(base/"microscopic/status.csv")
    need(j.id.is_unique and s.id.is_unique and set(j.id)==set(s.id) and len(s)==192 and (s.ok==1).all(),"pilot census")
    x=j.merge(s,on="id",validate="one_to_one")
    need(int((x.callback_births==0).sum())==51,"pilot zero census")
    x["v_bin"]=pd.cut(x.v0_mm.abs(),[-1e-12,.25,1.,2.,3.],labels=False)
    # Distinct starts; cycle over gap bins for each outcome. No inferential p-value.
    rng=PL.rng_for("historical-matched-control",202612042)
    seen=set();selected=[]
    for zero in (True,False):
        sub=x[(x.callback_births==0)==zero]
        candidates={int(b):list(rng.permutation(g.index.to_numpy())) for b,g in sub.groupby("v_bin")}
        n=0
        while n<6:
            before=n
            for b in sorted(candidates):
                while candidates[b]:
                    z=x.loc[candidates[b].pop()]
                    start=z.id.split("_r")[0]
                    if start in seen:continue
                    seen.add(start);selected.append(z.to_dict());n+=1;break
                if n==6:break
            need(n>before,"insufficient distinct starts")
    out.mkdir();sel=pd.DataFrame(selected)
    sel.to_csv(out/"selected.csv",index=False)
    files=[base/"plan.json",base/"jobs.csv",base/"microscopic/status.csv",old,new,out/"selected.csv"]
    # Source/binary provenance: record local build metadata when available.
    buildinfo=old.parent/"primary_lut_build_info.txt"
    if buildinfo.is_file():files.append(buildinfo)
    PL.jwrite(out/"plan.json",dict(status="DIAGNOSTIC_NOT_PHYSICS_PASS",jobs=12,
        historical_bin=str(old),new_bin=str(new),sha256={str(f):sha(f) for f in files},
        scope="Outcome-selected same-seed debug panel, not a probability sample. Fresh process per generator/job; original pilot had shared gas/field state."))
    results=[]
    for z in sel.itertuples(index=False):
        d=out/z.id;d.mkdir()
        # Original per-electron seed rule for i=0. Crossing station1, entrance u=0 -> phase0.
        seed=int(z.seed);heed=(seed-1-104729)%2_000_000_000
        if heed==0:heed=2_000_000_000
        need(E.garfield_seed(heed,0)==seed,"seed inversion")
        row=E.crossing_row(0).rsplit(",",1)[0]+","+str(heed)
        (d/"input.csv").write_text(E.CROSSING_HEADER+"\n"+row+"\n")
        (d/"seeds.csv").write_text(E.SEED_HEADER+"\n"+f"0,0,{.1*z.du0_mm:.17g},{.1*z.v0_mm:.17g},0,0\n")
        with (d/"new_job.csv").open("w") as f:
            w=csv.writer(f,lineterminator="\n");w.writerow(["id","du0_mm","v0_mm","seed"])
            w.writerow([z.id,format(z.du0_mm,".17g"),format(z.v0_mm,".17g"),seed])
        # No change to the old source or original archive.
        run([old,"--seeded-cathode-ion-reference",d/"input.csv",d/"historical",2100,0,"weighted",256,d/"historical.root",d/"seeds.csv"],d/"historical.log")
        need((d/"historical.root").is_file(),"missing old archive")
        log=(d/"historical.log").read_text(errors="replace")
        need("SEEDED_PRIMARIES=" in log and "PASS CATHODE_ION_ARCHIVE_ROOT=" in log,"historical completion missing")
        h=pd.read_csv(d/"historical_seed.csv")
        need(len(h)==1 and int(h.iloc[0].primary_index)==0,"old row census")
        h=h.iloc[0]
        need(int(h.garfield_seed)==seed and int(h.successful)==1 and int(h.capped)==0 and h.configuration=="p3_noFW","historical seed/config/status mismatch")
        # Old CSV default precision is limited; exact input coordinates are retained separately.
        need(abs(h.seed_u_mm-z.du0_mm)<6e-6 and abs(h.seed_v_mm-z.v0_mm)<6e-6 and h.seed_w_mm==0 and h.seed_energy_eV==.1,"old start mismatch")
        run([new,d/"new_job.csv",d/"new"],d/"new.log")
        n=pd.read_csv(d/"new/status.csv")
        need(len(n)==1 and n.iloc[0].id==z.id and n.iloc[0].ok==1,"fresh new census")
        n=n.iloc[0]
        counts=[int(z.callback_births),int(n.callback_births),int(h.ion_births)]
        results.append(dict(id=z.id,seed=seed,du0_mm=z.du0_mm,v0_mm=z.v0_mm,
          pilot_ions=counts[0],fresh_new_ions=counts[1],historical_ions=counts[2],
          pilot_collected=int(z.collected),fresh_new_collected=int(n.collected),historical_collected=int(h.collected_e),
          historical_attached=int(h.attached),historical_other=int(h.other),
          historical_ne=int(h.garfield_ne),historical_ni=int(h.garfield_ni),
          fresh_new_ne=int(n["ne"]),fresh_new_ni=int(n["ni"]),
          pilot_equals_fresh=counts[0]==counts[1],fresh_equals_historical=counts[1]==counts[2],
          pilot_equals_historical=counts[0]==counts[2]))
        pd.DataFrame(results).to_csv(out/"comparisons.csv",index=False)
        print(z.id, "pilot/fresh_new/historical ions",*counts,flush=True)
    d=pd.DataFrame(results)
    report=dict(status="DIAGNOSTIC_ONLY",jobs=len(d),
      pilot_equals_fresh=int(d.pilot_equals_fresh.sum()),
      fresh_equals_historical=int(d.fresh_equals_historical.sum()),
      pilot_equals_historical=int(d.pilot_equals_historical.sum()),
      zero_counts={k:int((d[k]==0).sum()) for k in ("pilot_ions","fresh_new_ions","historical_ions")},
      note="Outcome-selected panel. Exact agreement is strong replay evidence; disagreement can reflect RNG consumption/initialization or physics, not proof of LUT defect. Fresh process experiment does not reproduce historic multi-electron chunk state.")
    PL.jwrite(out/"summary.json",report);print(json.dumps(report,indent=2))
if __name__=="__main__":main()
