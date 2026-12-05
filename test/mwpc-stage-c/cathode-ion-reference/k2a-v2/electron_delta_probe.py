#!/usr/bin/env python3
"""Independent, finite-box injected electron test; not a Geant4 handoff."""
import argparse,hashlib,json,re,subprocess,time
from pathlib import Path
import numpy as np
import pandas as pd
from electron_heed_domain_scan import PL,need,sha

ENERGIES=[0,10,30,100,300,1000,3000,10000,30000,60000,100000]
GEOM=[("CENTER_PARALLEL",0.,0.),("CENTER_NORMAL",0.,1.),("NEAR_EXIT_OUTWARD",2.9,1.)]
N=32
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    ap.add_argument("--bin",type=Path,required=True)
    a=ap.parse_args();R=a.root.resolve();binary=a.bin.resolve();out=R/"electron_delta_probe_v1"
    need(not out.exists(),"refusing overwrite")
    need(binary.is_file() and binary.name=="mwpc_heed_delta_electron_probe_v1","wrong binary")
    ldd=subprocess.run(["ldd",str(binary)],capture_output=True,text=True,check=True)
    need("not found" not in ldd.stdout+ldd.stderr,"unresolved shared library")
    old=R/"electron_heed_isolated_v1/summary.json";summary=json.loads(old.read_text())
    need(summary["clean_nodes"]==54 and summary["planned_jobs"]==864,"electron scan census")
    used=set(pd.read_csv(R/"electron_heed_domain_scan_v1/jobs.csv",usecols=["seed"]).seed.astype(int))
    for f in [R/"hadron_heed_domain_scan_v1/jobs.csv",R/"hadron_heed_calibration_v1/jobs.csv",R/"muon_ionization_calibration_hadron_native_v1/jobs.csv",R/"mixed_fast_crossings_100000_v1/heed_jobs.csv",R/"mixed_microscopic_panel_v1/heed_reference_jobs.csv"]+[R/("muon_ionization_calibration_"+t)/"jobs.csv" for t in ("v1","offgrid_v1","native_v1","joint_v1")]:
        used.update(pd.read_csv(f,usecols=["seed"]).seed.astype(int))
    jobs=[]
    for E in ENERGIES:
        for geom,v,dv in GEOM:
            ident=f"E{E:06d}_{geom}"
            s=1+int(hashlib.sha256(("delta-probe-20261205|"+ident).encode()).hexdigest()[:12],16)%1999000000
            while any(j in used for j in range(s,s+N)):s=s%1999000000+1
            used.update(range(s,s+N))
            jobs.append(dict(id=ident,E_eV=E,geometry=geom,v_mm=v,dv=dv,seed=s,repeats=N))
    out.mkdir();PL.jwrite(out/"plan.json",dict(jobs=jobs,source_scan_sha256=sha(old),binary_sha256=sha(binary),
        scope="Single injected electron in 20x6x20 mm finite gas box, nominal constant 1 V/cm component, no wire field or avalanche. Separate muon reference initialization, no NewTrack. No Geant4 transport ownership; e- only. Electron/ion counts include escaping/retained population distinction only as reported by API; no complete energy balance."))
    rows=[];allstats=[];raw={};t0=time.perf_counter()
    warning=re.compile(r"warning|error|failed|unknown|not implemented|not supported|not recogni[sz]ed|not found|problem|inaccurate|invalid|cannot|could not|out of range|negative values",re.I)
    for j in jobs:
        d=out/j["id"];d.mkdir()
        files=[d/x for x in ("status.csv","electrons.csv","ions.csv")]
        try:
            with (d/"run.log").open("w") as f:
                rc=subprocess.run([str(binary),str(j["E_eV"]),str(j["v_mm"]),str(j["dv"]),str(N),str(j["seed"]),*map(str,files)],stdout=f,stderr=subprocess.STDOUT,timeout=180).returncode
        except subprocess.TimeoutExpired:rc="TIMEOUT"
        lines=(d/"run.log").read_text(errors="replace").splitlines()
        diags=[l for l in lines if warning.search(l)]
        v=dict(**j,returncode=rc,started=sum(l.startswith("DELTA_BEGIN ") for l in lines),diagnostic_lines=len(diags),status="QUARANTINED_PROCESS")
        if rc==0:
            need(f"DELTA_END_ALL {N}" in lines and v["started"]==N,"trace census")
            s,e,i=[pd.read_csv(f,float_precision="round_trip") for f in files]
            need(s.rep.tolist()==list(range(N)) and s.seed.tolist()==list(range(j["seed"],j["seed"]+N)),"replicate census")
            need(not e.duplicated(["rep","primary"]).any() and not i.duplicated(["rep","ion"]).any() and set(e.rep).issubset(s.rep) and set(i.rep).issubset(s.rep),"coordinate census")
            need(np.array_equal(e.groupby("rep").size().reindex(s.rep,fill_value=0).to_numpy(),s.reported_electrons.to_numpy()),"electron count")
            need(np.array_equal(i.groupby("rep").size().reindex(s.rep,fill_value=0).to_numpy(),s.reported_ions.to_numpy()),"ion count")
            need(np.array_equal(e.groupby("rep").retained.sum().reindex(s.rep,fill_value=0).to_numpy(),s.kept_electrons.to_numpy()),"kept count")
            need((s.reported_electrons==s.kept_electrons+s.outside_gas+s.inside_wire).all(),"retention accounting")
            if j["E_eV"]==0 and not diags:
                need((s.reported_electrons==1).all() and (s.reported_ions==0).all() and (s.kept_electrons==1).all(),"zero energy API control")
            v["status"]="QUARANTINED_DIAGNOSTICS" if diags else "CLEAN_API_PROBE_ONLY"
            if not diags:
                ne=s.reported_electrons.to_numpy(float);ni=s.reported_ions.to_numpy(float)
                v.update(electrons_mean=float(ne.mean()),ions_mean=float(ni.mean()),kept_mean=float(s.kept_electrons.mean()),
                         electron_sem=float(ne.std(ddof=1)/np.sqrt(N)),zero_electron_fraction=float((ne==0).mean()),
                         net_e_minus_i_mean=float((ne-ni).mean()),input_energy_per_ion_eV=float(j["E_eV"]/ni.mean()) if ni.mean()>0 else None,
                         max_electron_displacement_mm=float(np.linalg.norm(e[["u_mm","v_mm","w_mm"]].to_numpy()-[.75,j["v_mm"],0],axis=1).max()) if len(e) else None,
                         max_time_ns=float(e.t_ns.max()) if len(e) else None)
                allstats.append(s.assign(node=j["id"]))
        rows.append(v)
        for f in d.iterdir():
            if f.is_file():raw[str(f.relative_to(out))]=sha(f)
        print(j["id"],v["status"],"rc",rc,"N_e",v.get("electrons_mean"),"N_i",v.get("ions_mean"),flush=True)
        pd.DataFrame(rows).to_csv(out/"nodes_progress.csv",index=False)
    tab=pd.DataFrame(rows);tab.to_csv(out/"nodes.csv",index=False)
    if allstats:pd.concat(allstats).to_csv(out/"clean_replicates.csv",index=False)
    PL.jwrite(out/"summary.json",dict(status="DELTA_ELECTRON_API_DIAGNOSTIC_NOT_VALIDATED",nodes=len(rows),planned_draws=len(rows)*N,
        node_status_counts=tab.status.value_counts().to_dict(),seconds=time.perf_counter()-t0,raw_sha256=raw,nodes_data=rows,plan_sha256=sha(out/"plan.json")))
    print("REPORT",out/"summary.json")
if __name__=="__main__":main()
