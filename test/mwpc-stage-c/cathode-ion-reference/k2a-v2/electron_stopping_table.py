#!/usr/bin/env python3
"""P0d first stage: deterministic Geant4 EM tables and local Heed source evidence."""
import argparse,json,subprocess,time,math,re
from pathlib import Path
import numpy as np
import pandas as pd
from electron_heed_domain_scan import PL,need,sha
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    ap.add_argument("--geant4-dir",type=Path,required=True,help="installed directory containing Geant4Config.cmake")
    ap.add_argument("--heed-src",type=Path,help="optional installed source checkout root (contains Heed/heed++/code)")
    a=ap.parse_args();R=a.root.resolve();out=R/"electron_stopping_table_v1"
    need(not out.exists(),"refusing overwrite")
    prior=R/"edep_strip_replay_v1";s=json.loads((prior/"summary.json").read_text())
    need(s["status"]=="STRIP_RELEVANCE_REPLAY_NOT_DETECTOR_VALIDATION" and s["rows"]==15360,"prior replay census")
    need(sha(prior/"plan.json")==s["plan_sha256"],"prior plan hash")
    for f,h in s["outputs"].items():need(sha(prior/f)==h,"prior replay output changed "+f)
    need((a.geant4_dir/"Geant4Config.cmake").is_file(),"Geant4Config.cmake not found")
    here=Path(__file__).resolve().parent/"stopping-power-benchmark"
    if a.heed_src:
        for name in ("HeedDeltaElectronCS.cpp","HeedDeltaElectronCS.h","HeedDeltaElectron.cpp","HeedDeltaElectron.h"):
            need((a.heed_src/"Heed/heed++/code"/name).is_file(),"missing local Heed source "+name)
    t0=time.perf_counter();out.mkdir();build=out/"build"
    with (out/"build.log").open("w") as log:
        subprocess.run(["cmake","-S",str(here),"-B",str(build),"-DGeant4_DIR="+str(a.geant4_dir.resolve()),"-DCMAKE_BUILD_TYPE=Release"],stdout=log,stderr=subprocess.STDOUT,check=True)
        subprocess.run(["cmake","--build",str(build),"-j2"],stdout=log,stderr=subprocess.STDOUT,check=True)
    exe=build/"mwpc_g4_stopping_table"
    tables=[]
    for model in ("OPT0","OPT4"):
        f=out/(model+".csv");log=out/(model+".log")
        with log.open("w") as l:subprocess.run([str(exe),model,str(f)],stdout=l,stderr=subprocess.STDOUT,check=True)
        tr=log.read_text();need("TABLE_COMPLETE 16" in tr and "geant4-11-04-patch-02" in tr.lower(),"table completion/version; inspect "+str(log))
        d=pd.read_csv(f,float_precision="round_trip")
        need(len(d)==16 and d.model.eq(model).all() and d.E_eV.tolist()==[100,200,300,500,750,1000,2000,3000,5000,8000,10000,20000,30000,60000,99999,100000],"table grid")
        need(np.isfinite(d.select_dtypes(include=[np.number])).all().all(),"nonfinite tables")
        # Retain the actual model log for audit; do not infer the ionisation model
        # merely from the constructor label.
        lines=tr.splitlines();matches=[i for i,l in enumerate(lines) if re.search(r"\beIoni\b",l)]
        excerpt=[]
        for i in matches:excerpt.extend(lines[max(i-2,0):i+14])
        (out/(model+"_eioni_excerpt.txt")).write_text("\n".join(excerpt)+"\n")
        tables.append(d)
    d=pd.concat(tables,ignore_index=True);d.to_csv(out/"tables.csv",index=False)
    x,y=[q.set_index("E_eV") for q in tables]
    need(np.allclose(x.rho_g_cm3,y.rho_g_cm3,rtol=1e-12,atol=0),"material density changed")
    cols=["restricted_table_eV_mm","collision_unrestricted_eV_mm","radiative_unrestricted_eV_mm","restricted_range_mm","csda_range_mm"]
    comp=pd.DataFrame({"E_eV":x.index})
    for col in cols:
        comp["OPT0_"+col]=x[col].to_numpy();comp["OPT4_"+col]=y[col].to_numpy()
        comp["ratio_OPT4_OPT0_"+col]=np.divide(y[col].to_numpy(),x[col].to_numpy(),out=np.full(len(x),np.nan),where=x[col].to_numpy()>0)
    # Bragg logarithmic estimate from NIST molecular/component I-values:
    # Ar 188 eV, CO2 85 eV. Contrast elemental C 81 eV, O 95 eV.
    # This is not an ESTAR stopping-power table.
    I_molecular=math.exp((12.6*math.log(188)+6.6*math.log(85))/19.2)
    I_elemental=math.exp((12.6*math.log(188)+1.8*math.log(81)+4.8*math.log(95))/19.2)
    I_heed_hyp=15.8*(19.2/1.6)
    comp["log_only_Heed_hyp_over_elemental"]=np.log(1.166*comp.E_eV/I_heed_hyp)/np.log(1.166*comp.E_eV/I_elemental)
    comp.loc[comp.E_eV<1000,"log_only_Heed_hyp_over_elemental"]=np.nan
    comp.to_csv(out/"comparison.csv",index=False)
    heed={}
    if a.heed_src:
        base=a.heed_src.resolve()/"Heed/heed++/code"
        for name in ("HeedDeltaElectronCS.cpp","HeedDeltaElectronCS.h","HeedDeltaElectron.cpp","HeedDeltaElectron.h"):
            f=base/name;need(f.is_file(),"missing Heed source "+str(f))
            heed[str(f)]=sha(f)
            lines=f.read_text(errors="replace").splitlines()
            ids=set()
            for i,l in enumerate(lines):
                if re.search(r"e_cont_enloss|eLoss|15\.8|physics_mrange|physics_after_new_speed|Z_mean|Zmean",l):
                    ids.update(range(max(0,i-7),min(len(lines),i+10)))
            (out/(name+".excerpt.txt")).write_text("\n".join(f"{i+1}: {lines[i]}" for i in sorted(ids))+"\n")
    PL.jwrite(out/"summary.json",dict(status="G4_TABLES_FIRST_STAGE_NOT_TRANSPORT_VALIDATION",inputs={str(f):sha(f) for f in (prior/"summary.json",here/"g4_stopping_table.cc",here/"CMakeLists.txt",Path(__file__).resolve(),exe,a.geant4_dir/"Geant4Config.cmake")},
        heed_source_sha256=heed,material=dict(rho_g_cm3=float(x.rho_g_cm3.iloc[0]),OPT0_I_eV=float(x.I_eV.iloc[0]),OPT4_I_eV=float(y.I_eV.iloc[0]),
        bragg_molecular_I_eV=I_molecular,bragg_elemental_I_eV=I_elemental,heed_formula_hypothesis_I_eV=I_heed_hyp),
        seconds=time.perf_counter()-t0,outputs={f.name:sha(f) for f in out.iterdir() if f.is_file()},
        scope="Option constructors differ in more than ionisation; deterministic tables only, one neutral geantino per arm for run initialization. GetDEDX restricted table, unrestricted eIoni/eBrem model computations, restricted range and CSDA range, not projected range. No Heed numerical stopping table yet; 15.8*Zbar is review hypothesis, local source excerpts optional. NIST I-values only, no ESTAR numeric stopping/range data yet. No causal or physical validation."))
    print("Material",json.loads((out/"summary.json").read_text())["material"])
    print("\n",comp[comp.E_eV>=1000][["E_eV","OPT0_collision_unrestricted_eV_mm","OPT4_collision_unrestricted_eV_mm","ratio_OPT4_OPT0_collision_unrestricted_eV_mm","OPT0_csda_range_mm","OPT4_csda_range_mm","ratio_OPT4_OPT0_csda_range_mm","log_only_Heed_hyp_over_elemental"]].to_string(index=False))
    for model in ("OPT0","OPT4"):
        print("\n",model,"eIoni log excerpt")
        print((out/(model+"_eioni_excerpt.txt")).read_text()[:12000])
    if heed:
        print("\nInstalled Heed source excerpts (for numerical reproduction, not yet a stopping table)")
        for f in sorted(out.glob("Heed*.excerpt.txt")):
            print("\n",f.name,"\n",f.read_text())
    print("REPORT",out/"summary.json")
if __name__=="__main__":main()
