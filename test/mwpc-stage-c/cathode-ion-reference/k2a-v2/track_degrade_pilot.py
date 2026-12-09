#!/usr/bin/env python3
"""P2 API/cost pilot. No new Geant4, avalanches or production model selection."""
import argparse,hashlib,json,re,signal,subprocess,time
from pathlib import Path
import numpy as np
import pandas as pd
from electron_heed_domain_scan import PL,need,sha
from g4_pai_box_recover import run_wait4
SRC_HASH={
    "Include/Garfield/TrackDegrade.hh":"f6db37d7a720878121316d91c2b603c380103839fd7d536bc046ff77fc489be5",
    "Source/TrackDegrade.cc":"32af8cc9140f20830481b05c8b2c3d5d3e43032d0676693d22dee93847a5d784",
    "Include/Garfield/Track.hh":"1a8f563ff2a6a37c858956af680ba6598c5c692cd65218cd79454868a748736c"}
COMMIT="22147afd2b8e5f9778eb1ce74fa54876f3d50caf"
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    ap.add_argument("--garfield-src",type=Path,default=Path.home()/"na6p/src/garfieldpp")
    ap.add_argument("--garfield-install",type=Path,default=Path.home()/"na6p/install/garfieldpp")
    ap.add_argument("--tag",default="pilot_v1")
    ap.add_argument("--n",type=int,default=8)
    a=ap.parse_args();R=a.root.resolve();G=a.garfield_src.resolve();I=a.garfield_install.resolve()
    need(1<=a.n<=64 and re.fullmatch(r"[A-Za-z0-9_-]+",a.tag),"pilot tag/count")
    out=R/("track_degrade_"+a.tag);need(not out.exists(),"refusing overwrite")
    need(subprocess.check_output(["git","-C",str(G),"rev-parse","HEAD"],text=True).strip()==COMMIT,"Garfield commit changed")
    need(not subprocess.check_output(["git","-C",str(G),"status","--porcelain"],text=True).strip(),"dirty Garfield checkout")
    for f,h in SRC_HASH.items():need(sha(G/f)==h,"source mismatch "+f)
    for f in ("TrackDegrade.hh","Track.hh"):
        need(sha(I/"include/Garfield"/f)==sha(G/"Include/Garfield"/f),"installed header mismatch "+f)
    lib=(I/"lib/libGarfield.so").resolve();need(lib.is_file(),"missing installed library")
    panel=R/"electron_factorial_pilot_v2";audit=R/"electron_factorial_pilot_audit_v1"
    ps=json.loads((panel/"summary.json").read_text());ss=json.loads((audit/"summary.json").read_text())
    need(ps["status"]=="P1_PILOT" and ps["contrast_count"]==896 and ss["status"]=="READ_ONLY_PLACEMENT_SENSITIVITY_NOT_TRANSPORT_VALIDATION","P1 provenance")
    need(sha(panel/"summary.json")==ss["input_summary_sha256"],"P1 summary hash")
    for f,h in ss["output_sha256"].items():need(sha(audit/f)==h,"placement output hash")
    used={202612037,202612039}
    hs=R/"edep_source_holdout_v1";off=R/"edep_offgrid_domain_v1"
    for f in (R/"g4_pai_box_v2/jobs.csv",R/"g4_electron_box_v2/jobs.csv",hs/"jobs.csv",off/"jobs.csv",
              R/"electron_heed_domain_scan_v1/jobs.csv",R/"hadron_heed_domain_scan_v1/jobs.csv",
              R/"hadron_heed_calibration_v1/jobs.csv",R/"muon_ionization_calibration_hadron_native_v1/jobs.csv",
              R/"mixed_fast_crossings_100000_v1/heed_jobs.csv",R/"mixed_microscopic_panel_v1/heed_reference_jobs.csv",
              *[R/("muon_ionization_calibration_"+t)/"jobs.csv" for t in ("v1","offgrid_v1","native_v1","joint_v1")],
              *R.glob("electron_factorial_*/*/jobs.csv"),*R.glob("electron_factorial_*/smoke/*/jobs.csv")):
        used.update(pd.read_csv(f,usecols=["seed"]).seed.astype(int))
    for d,k in ((R/"electron_delta_probe_v1","jobs"),(hs,"heed_jobs"),(off,"heed_jobs")):
        for j in json.loads((d/"plan.json").read_text())[k]:used.update(range(j["seed"],j["seed"]+j["repeats"]))
    for f in R.glob("track_degrade_*/plan.json"):
        for j in json.loads(f.read_text())["jobs"]:used.update(range(j["seed"],j["seed"]+j["n"]))
    # Same P1 injection coordinates. Complete baseline cost pair first.
    jobs=[]
    for thr,pen in ((2,0),(2,1),(12,0),(12,1)):
        for E,geom,dv in ((1000,"CENTER_NORMAL",1.),(10000,"CENTER_PARALLEL",0.)):
            ident=f"E{E}_T{thr}_P{pen}"
            seed=1+int(hashlib.sha256(f"P2|{a.tag}|{ident}".encode()).hexdigest()[:12],16)%1990000000
            while any(x in used for x in range(seed,seed+a.n)):seed=seed%1990000000+1
            used.update(range(seed,seed+a.n))
            jobs.append(dict(id=ident,E_eV=E,geometry=geom,v_mm=0.,dv=dv,threshold_eV=thr,penning=pen,n=a.n,seed=seed,init_E_eV=10000))
    here=Path(__file__).resolve().parent/"track-degrade-probe";out.mkdir()
    PL.jwrite(out/"plan.json",dict(jobs=jobs,garfield_commit=COMMIT,garfield_source_sha256=SRC_HASH,library=str(lib),library_sha256=sha(lib),
       inputs={str(f):sha(f) for f in (panel/"summary.json",audit/"summary.json",here/"track_degrade_probe.cc",here/"CMakeLists.txt",Path(__file__).resolve())},
       scope="API/cost pilot, no field effect, full cascade and brems on, finite gas box 20x6x20mm, nominal wire exclusion only after transport. Same 10keV initialization for both E values; sampled getie indices/rates are sanity only. Threshold 12eV endpoints not fully thermalized; Penning .57 Ar only zero distance diagnostic. No actual ion-birth/attachment/energy escape ledger. No physical W/F measurement."))
    with (out/"build.log").open("w") as l:
        try:
            subprocess.run(["cmake","-S",str(here),"-B",str(out/"build"),"-DCMAKE_PREFIX_PATH="+str(I),"-DCMAKE_BUILD_TYPE=Release"],stdout=l,stderr=subprocess.STDOUT,check=True)
            subprocess.run(["cmake","--build",str(out/"build"),"-j2"],stdout=l,stderr=subprocess.STDOUT,check=True)
        except subprocess.CalledProcessError:
            print((out/"build.log").read_text(errors="replace")[-10000:]);raise
    exe=out/"build/mwpc_track_degrade_probe_v1"
    ldd=subprocess.check_output(["ldd",str(exe)],text=True);(out/"ldd.txt").write_text(ldd)
    need("not found" not in ldd and any(str(lib.parent) in l and "libGarfield" in l for l in ldd.splitlines()),"runtime library gate")
    def execute(j,d):
        d.mkdir();prefix=d/"probe"
        args=[str(exe),*map(str,[j[k] for k in ("E_eV","v_mm","dv","threshold_eV","penning","n","seed")]),str(prefix),str(j["init_E_eV"])]
        try:r=run_wait4(args,d/"run.log",timeout=600)
        except Exception:
            print((d/"run.log").read_text(errors="replace")[-8000:]);raise
        if r["returncode"]<0:r["signal"]=signal.Signals(-r["returncode"]).name
        PL.jwrite(d/"process_time.json",r)
        tr=(d/"run.log").read_text(errors="replace")
        if r["returncode"] or not re.search(r"^DEGRADE_COMPLETE "+str(j["n"])+r"$",tr,re.M):
            print("\n".join(tr.splitlines()[-80:]));raise RuntimeError("probe failed "+str(r))
        m=re.findall(r"^DEGRADE_PENNING (\d+) ([0-9.eE+-]+) ([0-9.eE+-]+)$",tr,re.M)
        need(len(m)==2 and np.allclose(np.array([[float(x[1]),float(x[2])] for x in m]),[[.57 if j["penning"] else 0,0],[0,0]],atol=1e-8),"effective Penning values")
        grid=re.findall(r"^DEGRADE_GRID ([0-9.eE+-]+) (\d+) ([0-9.eE+-]+)$",tr,re.M);need(len(grid)==6,"grid sanity census")
        st,el,ex=[pd.read_csv(str(prefix)+"_"+k+".csv",float_precision="round_trip") for k in ("status","electrons","excitations")]
        need(st.rep.tolist()==list(range(j["n"])) and st.seed.tolist()==list(range(j["seed"],j["seed"]+j["n"])),"event census")
        for q,c,key in ((el,"returned","primary"),(ex,"excitations","excitation")):
            need(not q.duplicated(["rep",key]).any() and set(q.rep).issubset(st.rep) and np.isfinite(q.to_numpy(float)).all(),"coordinate census")
            need(np.array_equal(q.groupby("rep").size().reindex(st.rep,fill_value=0),st[c]),"population census")
        for c in ("low_energy","retained"):
            need(np.array_equal(el.groupby("rep")[c].sum().reindex(st.rep,fill_value=0),st[c]),"retention census")
        need((st.returned==st.low_energy+st.above_threshold).all() and (st.low_energy==st.retained+st.outside_low_energy+st.inside_wire_low_energy).all(),"partition")
        need(np.isfinite(st.to_numpy(float)).all() and (st.to_numpy(float)>=0).all(),"invalid status")
        need((el.low_energy==(el.energy_eV<=j["threshold_eV"]+1e-9)).all(),"threshold classification")
        xyz=el[["u_mm","v_mm","w_mm"]].to_numpy(float);du=xyz[:,0]-3*np.rint(xyz[:,0]/3)
        keep=(el.low_energy==1)&(np.abs(xyz[:,1])<3)&(np.abs(xyz[:,0])<=10)&(np.abs(xyz[:,2])<=10)&(np.hypot(du,xyz[:,1])>.015)
        need((el.retained==keep).all(),"spatial selection")
        diags=[l for l in tr.splitlines() if re.search(r"warning|error|failed|not implemented|out of range|could not|invalid",l,re.I)]
        return st,el,ex,dict(**r,grid=grid,diagnostics=diags)
    results=[];raw={}
    for j in jobs:
        d=out/j["id"];st,el,ex,r=execute(j,d)
        # Independent-process repeat of the first injection for RNG reproducibility.
        if not results:
            rep=out/"replay_first";st2,el2,ex2,r2=execute({**j,"n":1},rep)
            cols=[c for c in st if c not in ("transport_cpu_ms","transport_wall_ms")]
            parity=st.iloc[:1][cols].reset_index(drop=True).equals(st2[cols]) and el[el.rep==0].reset_index(drop=True).equals(el2) and ex[ex.rep==0].reset_index(drop=True).equals(ex2)
            PL.jwrite(out/"replay.json",dict(physical_rows_equal=parity,scope="Same initialization and first C++ RNG seed in separate processes; Fortran RNG state not independently verified"))
            need(parity,"first-event reproducibility failed; inspect replay")
        retained=el[el.retained==1]
        rms=retained.groupby("rep")[["u_mm","v_mm","w_mm"]].std(ddof=0)
        nn=st.retained.to_numpy(float)
        v=dict(**j,**r,mean_returned=float(st.returned.mean()),mean_retained=float(nn.mean()),sd_retained=float(nn.std(ddof=1)) if len(nn)>1 else None,
               mean_above_threshold=float(st.above_threshold.mean()),zero_retained_fraction=float((nn==0).mean()),
               mean_rms_u_mm=float(rms.u_mm.mean()) if len(rms) else None,mean_rms_v_mm=float(rms.v_mm.mean()) if len(rms) else None,mean_rms_w_mm=float(rms.w_mm.mean()) if len(rms) else None,
               mean_cpu_ms=float(st.transport_cpu_ms.mean()),max_cpu_ms=float(st.transport_cpu_ms.max()),
               retained_endpoint_energy_eV=float(retained.energy_eV.sum()/len(st)),
               input_E_per_retained_minus_one_eV=float(j["E_eV"]/(nn.mean()-1)) if nn.mean()>1 else None,
               endpoint_count_variance_over_mean=float(nn.var(ddof=1)/nn.mean()) if len(nn)>1 and nn.mean()>0 else None)
        results.append(v)
        for f in d.iterdir():
            if f.is_file():raw[str(f.relative_to(out))]=sha(f)
        PL.jwrite(out/"progress.json",dict(results=results,raw_sha256=raw))
        print(j["id"],"Nret",v["mean_retained"],"above threshold",v["mean_above_threshold"],"RMSu mm",v["mean_rms_u_mm"],"CPU ms",v["mean_cpu_ms"],"diagnostic lines",len(r["diagnostics"]),flush=True)
    tab=pd.DataFrame(results);tab.to_csv(out/"nodes.csv",index=False)
    PL.jwrite(out/"summary.json",dict(status="DEGRADE_API_COST_PILOT_NOT_PHYSICAL_VALIDATION",nodes=len(results),draws=len(results)*a.n,
        plan_sha256=sha(out/"plan.json"),binary_sha256=sha(exe),raw_sha256=raw,results=results,
        outputs={f.name:sha(f) for f in out.iterdir() if f.is_file()},
        scope="Endpoint populations only. Energy-per-retained-minus-one and count variance/mean are diagnostic proxies, not W or F. No ion creation/attachment/escape ledger, no absolute geometry or model validation. Grid sanity not full cross-section support proof; inspect diagnostics before expanding."))
    print("REPORT",out/"summary.json")
if __name__=="__main__":main()
