#!/usr/bin/env python3
"""Recover v2 PAI pilot without touching completed raw runs; repeat only SUMMARY."""
import argparse, json, os, platform, re, subprocess, time
from pathlib import Path
import numpy as np
import pandas as pd
from electron_heed_domain_scan import PL, need, sha
from g4_pai_box_benchmark import (MODELS, CFG, PHYS, ENERGIES, GEOMS, W,
                                  effective_ionisation_models, audit_detail, timing)

def read_run(d, model, mode, jobs):
    trace=(d/"run.log").read_text(errors="replace")
    need(f"BOX_G4_COMPLETE {len(jobs)}" in trace or
         f"G4_BOX_COMPLETE {len(jobs)}" in trace,"missing completion "+str(d))
    need(f"BOX_REQUESTED_MODEL {model} MODE {mode}" in trace,"wrong model/mode")
    need("ActivatePAI::GetRegion fails" not in trace and "ActivatePAI::FindParticle fails" not in trace,"activation failed")
    effective=effective_ionisation_models(trace,model)
    setting=re.findall(r"^BOX_VERSION (.*?) LOWEST_ELECTRON_EV ([0-9.eE+-]+)$",trace,re.M)
    cuts=re.findall(r"^BOX_CUTS_EV gamma=([0-9.eE+-]+) electron=([0-9.eE+-]+) positron=([0-9.eE+-]+)$",trace,re.M)
    ranges=re.findall(r"^BOX_RANGE_CUTS_MM gamma=([0-9.eE+-]+) electron=([0-9.eE+-]+) positron=([0-9.eE+-]+)$",trace,re.M)
    ts=re.findall(r"^BOX_TIMING ([0-9.eE+-]+) ([0-9.eE+-]+) ([0-9.eE+-]+) ([0-9.eE+-]+)$",trace,re.M)
    need(len(setting)==len(cuts)==len(ranges)==len(ts)==1,"effective settings missing")
    need(np.isclose(float(setting[0][1]),CFG[3]) and np.allclose(np.asarray(ranges,float),CFG[1])
         and np.allclose(np.asarray(cuts,float),100.,rtol=1e-6),"actual settings mismatch")
    ev=pd.read_csv(d/"g4_events.csv",float_precision="round_trip")
    need(list(ev.columns)==PHYS+["wall_ms","cpu_ms"] and len(ev)==len(jobs)
         and np.isfinite(ev.to_numpy(float)).all(),"event schema/count/finiteness")
    for k in ("event","node","rep","E_eV"):
        need(np.array_equal(ev[k],jobs[k]),"job mismatch "+k)
    nonnegative=["edep_eV","escape_eV","niel_eV","primary_length_mm","steps","secondaries","e_secondaries","wall_ms","cpu_ms"]
    need((ev[nonnegative]>=0).all().all(),"negative event quantities")
    residual=ev.E_eV-ev.edep_eV-ev.escape_eV
    failures=int(((residual.abs()>np.maximum(.1,1e-6*ev.E_eV))|(ev.non_e_gamma!=0)).sum())
    limitbad=int(ev.limit_violations.sum())
    need(failures==limitbad==0,"energy or step-limit failure "+str(d))
    initwall,initcpu,beamwall,beamcpu=map(float,ts[0])
    return ev,dict(version=setting[0][0],effective_ionisation_models=effective,events=len(ev),
        energy_failures=failures,limit_violations=limitbad,max_abs_residual_eV=float(residual.abs().max()),
        init_wall_s=initwall,init_cpu_s=initcpu,beam_wall_s=beamwall,beam_cpu_s=beamcpu,
        event_wall_ms=timing(ev.wall_ms),event_cpu_ms=timing(ev.cpu_ms))

def run_wait4(cmd, log_path, timeout=1800):
    # Linux wait4 supplies per-child CPU and max RSS without parsing GNU time.
    # Polling adds up to ~1 ms to wall time, apart from scheduling latency.
    t0=time.perf_counter()
    with log_path.open("w") as log:
        child=subprocess.Popen(cmd,stdout=log,stderr=subprocess.STDOUT,
                               env={**os.environ,"LC_ALL":"C"})
        while True:
            pid,status,usage=os.wait4(child.pid,os.WNOHANG)
            if pid: break
            if time.perf_counter()-t0>timeout:
                child.kill()
                _,status,usage=os.wait4(child.pid,0)
                child.returncode=os.waitstatus_to_exitcode(status)
                raise RuntimeError("timeout; preserved "+str(log_path))
            time.sleep(.001)
        child.returncode=os.waitstatus_to_exitcode(status)
    return dict(returncode=child.returncode,process_wall_s=time.perf_counter()-t0,
                user_s=usage.ru_utime,sys_s=usage.ru_stime,peak_rss_kb=usage.ru_maxrss)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    ap.add_argument("--bin",type=Path,required=True)
    ap.add_argument("--tag",default="v1")
    a=ap.parse_args()
    need(platform.system()=="Linux" and hasattr(os,"wait4"),"Linux wait4 required")
    need(re.fullmatch(r"[A-Za-z0-9_-]+",a.tag) is not None,"invalid tag")
    R=a.root.resolve();src=R/"g4_pai_box_v2";out=R/("g4_pai_box_v2_recovery_"+a.tag)
    binary=a.bin.resolve()
    need(not out.exists(),"refusing overwrite")
    need(not (src/"summary.json").exists(),"original v2 already complete")
    plan=json.loads((src/"plan.json").read_text());progress=json.loads((src/"progress.json").read_text())
    need(tuple(plan["models"])==MODELS and tuple(plan["settings"])==CFG and plan["jobs"]==1152,"wrong v2 plan")
    for f in (binary,src/"jobs.csv",src/"jobs.txt"):
        need(sha(f)==plan["source_sha256"][str(f)],"v2 input/binary hash "+str(f))
    expected=[(m,repeat) for repeat in ("s1","d1") for m in MODELS]
    oldperf=progress["performance"]
    need([(p["model"],p["repeat"]) for p in oldperf]==expected,"expected exactly six audited runs")
    for rel,digest in progress["raw_sha256"].items():
        need(sha(src/rel)==digest,"original raw hash mismatch "+rel)
    jobs=pd.read_csv(src/"jobs.csv",float_precision="round_trip")
    need(len(jobs)==1152 and jobs.event.tolist()==list(range(1152)),"job census")
    refs={}; archived={}; perf=[]; rows=[]
    for p in oldperf:
        model=p["model"];repeat=p["repeat"];mode=p["mode"];d=src/f"{model}_{repeat}"
        for name in ("run.log","g4_events.csv","process_time.txt"):
            need(str((d/name).relative_to(src)) in progress["raw_sha256"],"unhashed original output "+name)
        ev,report=read_run(d,model,mode,jobs)
        need(p["energy_failures"]==p["limit_violations"]==0 and p["output_mode_exact_parity"],"old gate failed")
        need(report["effective_ionisation_models"]==p["effective_ionisation_models"],"old effective model mismatch")
        if repeat=="s1":refs[model]=ev
        else:
            need(ev[PHYS].equals(refs[model][PHYS]),"old SUMMARY/DETAIL parity mismatch")
            for name in ("g4_steps.csv","g4_secondaries.csv"):
                need(str((d/name).relative_to(src)) in progress["raw_sha256"],"unhashed detail")
            need(audit_detail(d,ev,jobs)==p["detail_audit"],"old detail reconstruction mismatch")
        if model=="STANDARD" and repeat=="s1":
            need(p["prior_standard_exact_parity"] is True,"v1 standard replay not established")
        perf.append({**p,"source":"original_v2_GNU_time"})
        archived[f"{model}_{repeat}"]=str(d)
    out.mkdir()
    stopped=src/"PAIphoton_s2"
    partial={f.name:sha(f) for f in stopped.iterdir() if f.is_file()} if stopped.is_dir() else {}
    partial_resource=(stopped/"process_time.txt").read_text(errors="replace") if (stopped/"process_time.txt").is_file() else None
    PL.jwrite(out/"plan.json",dict(source_plan_sha256=sha(src/"plan.json"),source_progress_sha256=sha(src/"progress.json"),
        source_raw_sha256=progress["raw_sha256"],source_binary_sha256=sha(binary),source_jobs_sha256=sha(src/"jobs.txt"),
        source_runner_sha256=sha(Path(__file__).resolve().with_name("g4_pai_box_benchmark.py")),
        recovery_runner_sha256=sha(Path(__file__).resolve()),archived=archived,
        partial_original_s2_sha256=partial,partial_original_s2_resource_text=partial_resource,
        timing="Linux wait4 for repeat 2; original GNU time for repeat 1; callback and BeamOn clocks unchanged",
        scope="reuse six audited runs, rerun three SUMMARY arms only, exact input and binary; not physical ionisation validation"))
    print("Original stopped resource file:",repr(partial_resource),flush=True)
    raw={}
    for model in reversed(MODELS):
        d=out/f"{model}_s2";d.mkdir()
        cmd=[str(binary),str(src/"jobs.txt"),*map(str,CFG),str(d/"g4"),model,"SUMMARY"]
        resource=run_wait4(cmd,d/"run.log")
        PL.jwrite(d/"process_time.json",resource)
        need(resource["returncode"]==0,"repeat process failed "+model)
        ev,report=read_run(d,model,"SUMMARY",jobs)
        need(ev[PHYS].equals(refs[model][PHYS]),"repeat physics parity failed "+model)
        perf.append(dict(model=model,mode="SUMMARY",repeat="s2",source="recovery_wait4",
                         output_mode_exact_parity=True,**report,**resource))
        for f in d.iterdir():
            if f.is_file():raw[str(f.relative_to(out))]=sha(f)
        PL.jwrite(out/"progress.json",dict(performance=perf,raw_sha256=raw))
        print(model,"s2 PASS","mean event us",1000*report["event_wall_ms"]["mean"],
              "BeamOn CPU s",report["beam_cpu_s"],"RSS KiB",resource["peak_rss_kb"],flush=True)
    # Physics distributions use each independent job only once, not repeated executions.
    for model,ev in refs.items():
        for node,g in ev.groupby("node"):
            E=ENERGIES[int(node)//len(GEOMS)];geom=GEOMS[int(node)%len(GEOMS)][0]
            dep=g.edep_eV.sum()
            mu=[float(g["sum_"+c].sum()/dep) for c in "uvw"] if dep else [None]*3
            rms=[float(np.sqrt(max(0.,g["sum_"+c+"2"].sum()/dep-mu[i]**2))) for i,c in enumerate("uvw")] if dep else [None]*3
            rows.append(dict(model=model,node=int(node),E_eV=E,geometry=geom,n=len(g),
                edep_mean_eV=float(g.edep_eV.mean()),edep_sem_eV=float(g.edep_eV.sem()),
                edep_sd_eV=float(g.edep_eV.std()),escape_mean_eV=float(g.escape_eV.mean()),
                proxy_mean=float(g.edep_eV.mean()/W),zero_edep_fraction=float((g.edep_eV==0).mean()),
                full_deposit_fraction=float((g.escape_eV<=.1).mean()),mean_steps=float(g.steps.mean()),
                mean_e_secondaries=float(g.e_secondaries.mean()),midpoint_centroid_mm=mu,midpoint_rms_mm=rms))
    tab=pd.DataFrame(rows);tab.to_csv(out/"nodes.csv",index=False)
    PL.jwrite(out/"summary.json",dict(status="PAI_COST_PILOT_RECOVERED_NOT_SOURCE_VALIDATION",
        plan_sha256=sha(out/"plan.json"),performance=perf,raw_sha256=raw,nodes_sha256=sha(out/"nodes.csv"),
        unique_jobs_per_model=len(jobs),audited_event_executions=len(jobs)*len(perf)))
    print("\nMean event wall time (us); original / repeat / average")
    for model in MODELS:
        x=[1000*p["event_wall_ms"]["mean"] for p in perf if p["model"]==model and p["mode"]=="SUMMARY"]
        print(model,*[round(v,3) for v in (*x,np.mean(x))])
    print("\nMean energy deposit (eV) by node; not electron counts")
    print(tab.pivot(index=["E_eV","geometry"],columns="model",values="edep_mean_eV").round(3).to_string())
    print("\nMean explicitly produced electron secondaries (not conduction electrons)")
    print(tab.pivot(index=["E_eV","geometry"],columns="model",values="mean_e_secondaries").round(3).to_string())
    print("REPORT",out/"summary.json")
if __name__=="__main__":main()
