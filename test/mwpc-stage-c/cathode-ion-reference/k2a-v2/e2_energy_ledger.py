#!/usr/bin/env python3
"""G2 isolated simple e- energy accounting; no scattering/model comparison."""
import argparse,hashlib,json,re,subprocess
from pathlib import Path
import numpy as np
import pandas as pd
from electron_heed_domain_scan import PL,need,sha
from g4_pai_box_recover import run_wait4

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    ap.add_argument("--geant4-dir",type=Path,required=True)
    ap.add_argument("--tag",default="v1")
    a=ap.parse_args();R=a.root.resolve();out=R/("e2_energy_ledger_"+a.tag)
    need(re.fullmatch(r"[A-Za-z0-9_-]+",a.tag) and not out.exists(),"tag/overwrite")
    need((a.geant4_dir/"Geant4Config.cmake").is_file(),"Geant4 config missing")
    prev=R/"e2_archive_audit_v1";s=json.loads((prev/"summary.json").read_text())
    need(s["status"]=="A0_TRANSFER_ARCHIVE_VERIFIED_G1A_POSITIVE_ONLY" and s["archive"]["positive_rows"]==114945 and s["archive"]["hit_agreement_events"]==147,"A0/G1a result")
    for f,h in s["outputs"].items():need(sha(prev/f)==h,"A0 output "+f)
    cutlog=R/"native_gas_cut_direct_v1/run.log"
    trace=cutlog.read_text(errors="replace")
    need("electron_cut_eV=990" in trace and "NATIVE_GAS_CUT_COMPLETE" in trace,"native threshold evidence")
    used={202612037,202612038,202612039}
    # Disjoint from named prior CSV job lists and per-arm seed blocks.
    for f in (R/"g4_pai_box_v2/jobs.csv",R/"g4_electron_box_v2/jobs.csv",R/"edep_source_holdout_v1/jobs.csv",
              R/"edep_offgrid_domain_v1/jobs.csv",R/"electron_heed_domain_scan_v1/jobs.csv",
              R/"hadron_heed_domain_scan_v1/jobs.csv",R/"hadron_heed_calibration_v1/jobs.csv",
              R/"muon_ionization_calibration_hadron_native_v1/jobs.csv",
              R/"mixed_fast_crossings_100000_v1/heed_jobs.csv",R/"mixed_microscopic_panel_v1/heed_reference_jobs.csv",
              *[R/("muon_ionization_calibration_"+t)/"jobs.csv" for t in ("v1","offgrid_v1","native_v1","joint_v1")],
              *R.glob("electron_factorial_*/*/jobs.csv"),*R.glob("electron_factorial_*/smoke/*/jobs.csv"),
              *R.glob("heed_thin_layer_*/jobs.csv"),*R.glob("e2_energy_ledger_*/jobs.csv")):
        used.update(pd.read_csv(f,usecols=["seed"]).seed.astype(int))
    for d,k in (("electron_delta_probe_v1","jobs"),("edep_source_holdout_v1","heed_jobs"),("edep_offgrid_domain_v1","heed_jobs")):
        for j in json.loads((R/d/"plan.json").read_text())[k]:used.update(range(j["seed"],j["seed"]+j["repeats"]))
    for f in R.glob("track_degrade_*/plan.json"):
        for j in json.loads(f.read_text())["jobs"]:used.update(range(j["seed"],j["seed"]+j["n"]))
    jobs=[]
    for node,(E,v) in enumerate((E,v) for E in (1000,10000,100000) for v in (0.,2.9)):
        for rep in range(16):
            seed=1+int(hashlib.sha256(f"E2G2|{a.tag}|{node}|{rep}".encode()).hexdigest()[:12],16)%1990000000
            while seed in used:seed=seed%1990000000+1
            used.add(seed);jobs.append((node,rep,seed,E,v,1.))
    j=pd.DataFrame(jobs,columns=["node","rep","seed","E_eV","v_mm","dv"]);j.insert(0,"event",np.arange(len(j)))
    here=Path(__file__).resolve().parent/"e2-energy-ledger";out.mkdir()
    j.to_csv(out/"jobs.csv",index=False);j.iloc[:,1:].to_csv(out/"jobs.txt",sep=" ",index=False,header=False)
    PL.jwrite(out/"plan.json",dict(events=len(j),scope="Standalone standard EM defaults, 20x6x20mm gas world, no field or imposed step limit, nominal 1mm cuts, no override of production energy range or tracking floor; actual 990eV electron cut required. Not full native VMC parity. 16 per energy/geometry, no physics discrimination.",
       inputs={str(f):sha(f) for f in (prev/"summary.json",cutlog,out/"jobs.csv",out/"jobs.txt",here/"g4_e2_energy_ledger.cc",here/"CMakeLists.txt",Path(__file__).resolve())}))
    try:
        with (out/"build.log").open("w") as l:
            subprocess.run(["cmake","-S",str(here),"-B",str(out/"build"),"-DGeant4_DIR="+str(a.geant4_dir.resolve()),"-DCMAKE_BUILD_TYPE=Release"],stdout=l,stderr=subprocess.STDOUT,check=True)
            subprocess.run(["cmake","--build",str(out/"build"),"-j2"],stdout=l,stderr=subprocess.STDOUT,check=True)
    except subprocess.CalledProcessError:
        print((out/"build.log").read_text(errors="replace")[-8000:]);raise
    exe=out/"build/mwpc_g4_e2_energy_ledger_v1"
    r=run_wait4([str(exe),str(out/"jobs.txt"),str(out/"g4")],out/"run.log",timeout=600)
    PL.jwrite(out/"process_time.json",r)
    tr=(out/"run.log").read_text(errors="replace")
    if r["returncode"] or f"G4_BOX_COMPLETE {len(j)}" not in tr:
        print(tr[-10000:]);raise RuntimeError("G2 transport failed")
    need("geant4-11-04-patch-02" in tr.lower() and "UrbanMsc" in tr and "MollerBhabha" in tr,"standard model/version evidence")
    cuts=re.findall(r"^BOX_CUTS_EV gamma=([0-9.eE+-]+) electron=([0-9.eE+-]+) positron=([0-9.eE+-]+)$",tr,re.M)
    ranges=re.findall(r"^BOX_RANGE_CUTS_MM gamma=([0-9.eE+-]+) electron=([0-9.eE+-]+) positron=([0-9.eE+-]+)$",tr,re.M)
    floor=re.findall(r"LOWEST_ELECTRON_EV ([0-9.eE+-]+)",tr)
    need(len(cuts)==len(ranges)==len(floor)==1 and np.allclose(np.asarray(cuts,float),990,rtol=0,atol=1e-6) and np.allclose(np.asarray(ranges,float),1),"actual cut table")
    ev,st,sec=[pd.read_csv(out/("g4_"+k+".csv"),float_precision="round_trip") for k in ("events","steps","secondaries")]
    need(len(ev)==len(j) and all(np.array_equal(ev[k],j[k]) for k in ("event","node","rep","E_eV")),"event identity")
    need(set(st.event)==set(j.event) and not st.duplicated(["event","track","step"]).any(),"step identity")
    need(not sec.duplicated(["event","parent_track","parent_step","ordinal"]).any(),"secondary identity")
    for q in (ev,st,sec):need(np.isfinite(q.select_dtypes("number")).all().all(),"nonfinite transport")
    need((st[["T0_eV","T1_eV","edep_eV","niel_eV","length_mm","secondary_KE_eV"]]>=0).all().all() and (st.niel_eV<=st.edep_eV+1e-8).all() and (sec.kinetic_eV>=0).all(),"energy fields")
    need(st.pdg.isin([11,22]).all() and sec.pdg.isin([11,22]).all(),"unsupported species/process ledger")
    need((st.t1_ns>=st.t0_ns).all(),"time order")
    st=st.sort_values(["event","track","step"]).reset_index(drop=True)
    ix=st.set_index(["event","track","step"])
    ss=sec.groupby(["event","parent_track","parent_step"]).agg(n=("ordinal","size"),E=("kinetic_eV","sum"))
    need(ss.index.isin(ix.index).all(),"orphan birth")
    need(np.array_equal(ss.n.reindex(ix.index,fill_value=0),ix.n_secondary) and np.allclose(ss.E.reindex(ix.index,fill_value=0),ix.secondary_KE_eV,rtol=1e-12,atol=1e-8),"secondary birth sum")
    g=st.groupby(["event","track"],sort=False)
    need(np.array_equal(g.cumcount().to_numpy()+1,st.step),"nonconsecutive steps")
    first=g.head(1);last=g.tail(1)
    p=first[first.track==1].sort_values("event")
    need(len(p)==len(j) and (p.parent==0).all() and (p.pdg==11).all() and np.allclose(p.T0_eV,j.E_eV,rtol=1e-12,atol=1e-7),"primary identity")
    born=first[first.track!=1].groupby(["event","parent","pdg"]).T0_eV.agg(["size","sum"]).sort_index()
    made=sec.groupby(["event","parent_track","pdg"]).kinetic_eV.agg(["size","sum"]).sort_index()
    need(born.index.equals(made.index) and np.array_equal(born["size"],made["size"]) and np.allclose(born["sum"],made["sum"],rtol=1e-9,atol=1e-6),"child tracking census")
    nxt=g.T0_eV.shift(-1);continuity=(st.T1_eV-nxt).abs()
    need((continuity.dropna()<=1e-6+1e-9*st.loc[continuity.notna(),"T1_eV"]).all(),"track kinetic continuity")
    st["residual_eV"]=st.T0_eV-st.T1_eV-st.edep_eV-st.secondary_KE_eV
    st["tolerance_eV"]=1e-6+1e-9*st.T0_eV
    st["pass"]=st.residual_eV.abs()<=st.tolerance_eV
    tl=g.agg(pdg=("pdg","first"),parent=("parent","first"),steps=("step","size"),T_start_eV=("T0_eV","first"),T_final_eV=("T1_eV","last"),
         edep_eV=("edep_eV","sum"),secondary_KE_eV=("secondary_KE_eV","sum"),world_exit=("world_exit","last"),termination=("track_status","last")).reset_index()
    tl["residual_eV"]=tl.T_start_eV-tl.T_final_eV-tl.edep_eV-tl.secondary_KE_eV
    tl["pass"]=tl.residual_eV.abs()<=1e-6+1e-9*tl.T_start_eV
    tl["escape_eV"]=tl.T_final_eV.where(tl.world_exit.eq(1),0.)
    tl["nonexit_final_eV"]=tl.T_final_eV.where(tl.world_exit.eq(0),0.)
    e=ev.merge(tl.groupby("event").agg(reconstructed_edep_eV=("edep_eV","sum"),reconstructed_escape_eV=("escape_eV","sum"),nonexit_final_eV=("nonexit_final_eV","sum")),on="event",validate="one_to_one")
    need(np.allclose(e.edep_eV,e.reconstructed_edep_eV,rtol=1e-11,atol=1e-7) and np.allclose(e.escape_eV,e.reconstructed_escape_eV,rtol=1e-11,atol=1e-7),"event transport totals")
    e["residual_eV"]=e.E_eV-e.reconstructed_edep_eV-e.reconstructed_escape_eV
    e["pass"]=(e.residual_eV.abs()<=1e-6+1e-9*e.E_eV)&(e.nonexit_final_eV<=1e-6)
    st.to_csv(out/"step_ledger.csv",index=False);tl.to_csv(out/"track_ledger.csv",index=False);e.to_csv(out/"event_ledger.csv",index=False)
    counts=dict(events=len(e),steps=len(st),tracks=len(tl),secondary_births=len(sec),escaped_tracks=int(tl.world_exit.sum()),
        stopped_primary_tracks=int(((tl.parent==0)&(tl.world_exit==0)).sum()),failed_steps=int((~st["pass"]).sum()),failed_tracks=int((~tl["pass"]).sum()),failed_events=int((~e["pass"]).sum()),
        max_step_residual_eV=float(st.residual_eV.abs().max()),max_track_residual_eV=float(tl.residual_eV.abs().max()),max_event_residual_eV=float(e.residual_eV.abs().max()))
    ok=not any(counts[k] for k in ("failed_steps","failed_tracks","failed_events"))
    PL.jwrite(out/"summary.json",dict(status="G2_SIMPLE_ELECTRON_LEDGER_PASS" if ok else "G2_SIMPLE_ELECTRON_LEDGER_FAIL",counts=counts,
        actual_cuts_eV=list(map(float,cuts[0])),lowest_electron_eV=float(floor[0]),process=r,binary_sha256=sha(exe),
        outputs={f.name:sha(f) for f in out.iterdir() if f.is_file()},scope="Standalone standard EM gas world at reproduced native cut; no full native VMC parity, no positron/reaction or multivisit ledger, no G1b or closure claim. No correction or renormalization."))
    print(json.dumps(counts,indent=2));print("REPORT",out/"summary.json",flush=True)
    need(ok,"energy ledger failed; preserve output")
if __name__=="__main__":main()
