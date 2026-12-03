#!/usr/bin/env python3
"""Time-budgeted real archived S0 (not fast LUT) validation for K2A-v2b.

PLAN: original exact 977 NONSEALED archived micro-muon census, select radius
outliers; no Garfield/weighting transport. RUN: exactly pinned frozen 2100V
exporter/mobility/LUT/replay, independent S0 true-ion paths and waveforms,
seven-wire K2A on the SAME physical strips, with phase/D-domain preflights.

The already completed 0664 raw S0 optionally gets a cloud-time-aligned
control first. Each subsequent radius case is self-contained and nonsealed.
No Sealed holdout, new avalanche, altered frozen kernel or fabricated missing
strips. All partial results retained. Maximum job lifetime is 9h by default;
this is a limit, not a promise of a particular number of completed muons.

Usage:
 python v2b_overnight.py plan   --tag v1
 python v2b_overnight.py run    --tag v1 --hours 9
 python v2b_overnight.py status --tag v1
"""
from __future__ import annotations
import argparse
from datetime import datetime,timezone
import csv
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import time

HERE=Path(__file__).resolve().parent
SA=HERE.parent/"spatial-ablation"/"s_kernel.py"
R=Path.home()/"na6p/primary_lut_2100_runs"
PY=Path.home()/"na6p/venvs/mwpc-viz-isolated/bin/python"
MIP=R/"mip_chain_20261201T175528Z/mip_events.csv"
EXTRACT=R/"extract_20261129T205739Z/events"
SOURCE_PLAN=R/"k2a_v2b_S0_target_plan_v1/target_plan.json"
OLD=Path.home()/"na6p/wt-validation/test_runs/mwpc_stage_c/s_ladder_2100/run_20261124_124740/kernel_r14t72edge5"
PROV=OLD.parent/"provenance_prepare_0000.txt"
NEW=R/"k2a_v2b_green_kernel_v2/kernel"
S0_0664=R/"k2a_v2b_S0_muon0664_raw_v1"
SRC_0664=R/"k2a_v2b_S0_muon0664_export_v1/frozen_export"
PLAN_0664=R/"k2a_v2b_S0_muon0664_ROI_plan_v1/plan.json"
TIME_EPSILON=30
MIN_NEW_EVENT_GIB=15
MIN_0664_CLOUD_GIB=40  # preserve working space for higher-priority new-radius S0 cases

def stamp():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")

def sha(path):
    h=hashlib.sha256()
    with Path(path).open("rb") as f:
        for b in iter(lambda:f.read(1<<23),b""):h.update(b)
    return h.hexdigest()

def require(cond,message):
    if not cond:raise RuntimeError(message)

def load(p):
    return json.loads(Path(p).read_text())

def atomic(path,data):
    p=Path(path)
    t=p.with_name(p.name+".partial")
    t.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
    t.replace(p)

def rows(path,key):
    with Path(path).open(newline="") as f:
        d=list(csv.DictReader(f))
    require(d and key in d[0],"Missing "+key+" in "+str(path))
    o={x[key]:x for x in d}
    require(len(o)==len(d),"Duplicate "+key+" in "+str(path))
    return o

def check_sources():
    require(PY.is_file() and MIP.is_file() and
            (EXTRACT/"batch.json").is_file() and SOURCE_PLAN.is_file() and
            (OLD/"kernel.json").is_file() and (NEW/"kernel.json").is_file() and
            PROV.is_file(),"Missing pinned archived micro/physics inputs")
    original=rows(MIP,"event")
    batch=load(EXTRACT/"batch.json")
    require(len(original)==977 and batch["n_events"]==977 and
            batch["n_failed"]==0,"Not exact original 977 NONSEALED source")
    sources={x["id"]:x for x in batch["events"]}
    require(set(original)==set(sources),"Archive manifest/micro census mismatch")
    sealed=Path(batch["sealed_list"])
    si=rows(sealed,"index")
    blocked={int(x) for x in si}
    exact=load(SOURCE_PLAN)
    require(sha(MIP)==exact["source_mip_sha256"] and
            sha(EXTRACT/"batch.json")==exact["extract_batch_sha256"] and
            sha(sealed)==exact["sealed_list_sha256"],
            "Frozen original 977 development-source identities changed")
    axes=load(OLD/"kernel.json")["green_axes"]
    oldr=float(axes["r_um"][-1])
    newr=float(load(NEW/"kernel.json")["green_axes"]["r_um"][-1])
    require(newr>oldr and oldr>15,"Wrong frozen original/extended r axes")
    good={}
    for event,row in original.items():
        if row["k2a_usable"].lower()!="false" or row["k2a_status"]!="R_EFF_ABOVE_GRID":
            continue
        require(event.startswith("muon_") and event[5:].isdigit(),
                "Unexpected radius candidate ID")
        require(int(event[5:]) not in blocked,
                "Sealed ID selected by original micro status! "+event)
        source=sources[event]
        require(source["status"]=="OK","Non-OK archive status for "+event)
        arch=Path(source["archive"])
        moment=EXTRACT/(event+".moments.csv")
        require(arch.name=="ion_births.root" and arch.parent.name==event and
                arch.is_file() and (arch.parent/"SHA256SUMS").is_file() and
                moment.is_file(),"Original archived ROOT/moments missing "+event)
        cloud=list(csv.DictReader(moment.open(newline="")))
        require(bool(cloud),"Missing archived individual source clouds "+event)
        rvals=[float(x["r_eff_um"]) for x in cloud]
        qvals=[float(x["N_fC"]) for x in cloud]
        require(all(math.isfinite(x) for x in rvals+qvals) and min(qvals)>0,
                "Invalid frozen moments "+event)
        require(max(rvals)>oldr and max(rvals)<=newr,
                "Original radius-only event not represented by extended r grid: "+event)
        qoutside=sum(q for r,q in zip(rvals,qvals) if r>oldr)
        require(qoutside>0,"No original physical radius-limited cloud "+event)
        good[event]={
            "event":event,"archive":str(arch.resolve()),
            "moments":str(moment.resolve()),"original_status":"R_EFF_ABOVE_GRID",
            "r_max_um":max(rvals),"r_old_max_um":oldr,
            "r_new_max_um":newr,"outlier_clouds":sum(x>oldr for x in rvals),
            "outlier_Q_fC":qoutside,"total_Q_fC":sum(qvals),
            "outlier_Q_fraction":qoutside/sum(qvals),
            "clouds":len(cloud),"archive_size_bytes":arch.stat().st_size,
            "wire_values":sorted(set(int(x["wire"]) for x in cloud))
        }
    require(len(good)==46,
            "Expected exactly 46 radius-only previously blocked NONSEALED development events; got "+str(len(good)))
    return good

def choose_cases(all_cases):
    vals=list(all_cases.values())
    # Scientific diversity comes before throughput: extreme r_eff, highest
    # omitted-charge fraction, high total omitted charge, intermediate radius.
    # Lowest-Q events are interleaved to obtain references even under
    # variable per-ion RKF/replay time and limited disk space.
    ranks=[
        sorted(vals,key=lambda x:(-x["r_max_um"],x["event"])),
        sorted(vals,key=lambda x:(-x["outlier_Q_fraction"],x["event"])),
        sorted(vals,key=lambda x:(-x["outlier_Q_fC"],x["event"])),
        sorted(vals,key=lambda x:(x["total_Q_fC"],x["event"])),
        sorted(vals,key=lambda x:(x["r_max_um"],x["event"]))
    ]
    selected=[];used=set()
    while len(selected)<len(vals):
        progress=False
        for a in ranks:
            while a and a[0]["event"] in used:a.pop(0)
            if a:
                x=a.pop(0)
                selected.append(x["event"])
                used.add(x["event"]);progress=True
        if not progress:break
    require(len(selected)==46 and len(set(selected))==46,"Radius outlier deterministic selection broken")
    return selected

def make_plan(tag):
    path=R/("k2a_v2b_overnight_"+tag)
    require(not path.exists(),"Refusing to overwrite already planned overnight job: "+str(path))
    items=check_sources()
    require(sha(OLD/"kernel.json")!=sha(NEW/"kernel.json"),
            "The old and extended kernel metadata are unexpectedly identical")
    selection=choose_cases(items)
    # No archived data are hashed/rewritten during PLAN. The original
    # extraction batch SHA and source SHA256SUMS seal each future event.
    path.mkdir(parents=True)
    manifest={"status":"PLANNED_NOT_EXECUTED","created_utc":stamp(),
              "scope":"Original 977 archived NONSEALED 2100V ion births; 46 recovered radius-only events",
              "source_mip_sha256":sha(MIP),
              "source_extraction_sha256":sha(EXTRACT/"batch.json"),
              "kernel_meta_sha256":sha(NEW/"kernel.json"),
              "old_kernel_meta_sha256":sha(OLD/"kernel.json"),
              "code_path":str(HERE),"candidate_order":selection,
              "candidates":items,"source_green_closure_requires_no_birth_outliers":True,
              "target_hours_default":9,
              "s0_0664_time_control":True,
              "new_events_reuse_exact_archived_avalanche_ion_births":True,
              "no_sealed_holdout":True,"no_electronics":True}
    atomic(path/"plan.json",manifest)
    text=["# Nine-hour K2A-v2b REAL S0 overnight validation PLAN","",
          "No microscopic avalanche regeneration. Source is the original",
          "**977 nonsealed** extracted 2100V muon sample (46 radius-domain rejects).",
          "One already completed full-strip \`muon_0664\` source can first be",
          "replayed with cloud-mean timing; then radius-outlier events are",
          "processed in diverse descending interest with source integrity gates.",
          "All individual S0 export files, spectral replays, K2A outputs and",
          "reports are versioned and preserved; no full-ion Green extrapolation.",
          "",
          "| Priority | Muon | Maximum r_eff [µm] | Q beyond original r [fC] | Fraction of Q beyond old r | Clouds |",
          "|---|---|---:|---:|---:|---:|"]
    for i,e in enumerate(selection,1):
        c=items[e]
        text.append(f"| {i} | {e} | {c['r_max_um']:.4f} | {c['outlier_Q_fC']:.6g} | "+
                    f"{100*c['outlier_Q_fraction']:.5g}% | {c['clouds']} |")
    text+=["","The **nine-hour limit is a wall-clock budget**, not a promised",
           "duration for completing a particular set of cases. Long RKF or",
           "spectral steps may consume the remaining budget. Incomplete",
           "event files are preserved and explicitly marked. No auto-deletion.",
           "The laptop must remain powered and awake."]
    (path/"plan.md").write_text("\n".join(text)+"\n")
    print("PASS 46 nonsealed original radius-outlier micro events selected and frozen")
    print("PLAN",path/"plan.md")
    print("First 12:",", ".join(selection[:12]))
    print("NEXT: run overnight --hours 9")

def runtime_env():
    script=r'''
set -euo pipefail
source "$HOME/t_ladder_deps.env"
if ! command -v root-config >/dev/null 2>&1;then
 source "$HOME/na6p/install/root/bin/thisroot.sh"
fi
export MWPC_EXPORT_BIN MWPC_ION_MOBILITY MWPC_SPECTRAL_LUT MWPC_NUMW_DIR
export LD_LIBRARY_PATH="$HOME/na6p/install/garfieldpp/lib:$LD_LIBRARY_PATH"
env -0
'''
    # In set -u, LD_LIBRARY_PATH might not exist. Supply a harmless empty
    # variable to preserve the pinned source environment contract.
    e=dict(os.environ);e.setdefault("LD_LIBRARY_PATH","")
    output=subprocess.check_output(["bash","-c",script],env=e,timeout=60)
    out=dict(e)
    for raw in output.split(b"\0"):
        if b"=" not in raw:continue
        k,v=raw.split(b"=",1)
        try:out[k.decode()]=v.decode()
        except UnicodeDecodeError:pass
    pin=dict(line.split("=",1) for line in PROV.read_text().splitlines() if "=" in line)
    for name,key in (("MWPC_EXPORT_BIN","export_bin_sha256"),
                     ("MWPC_ION_MOBILITY","mobility_sha256"),
                     ("MWPC_SPECTRAL_LUT","lut_sha256")):
        f=Path(out.get(name,""))
        require(f.is_file() and sha(f)==pin[key],"Frozen export/LUT input changed: "+name)
    module=Path(out["MWPC_NUMW_DIR"])/"p3_replay_full_spectral_muon.py"
    require(module.is_file() and sha(module)==pin["replay_sha256"],
            "Frozen weighting replay module changed")
    require(Path.home().joinpath("na6p/install/garfieldpp/lib/libHeed.so").is_file(),
            "Original installed Garfield++ runtime is unavailable")
    return out

class TimeBudget(Exception):pass

class Runner:
    def __init__(self,tag,hours):
        self.root=R/("k2a_v2b_overnight_"+tag)
        self.plan=load(self.root/"plan.json")
        require(self.plan["status"]=="PLANNED_NOT_EXECUTED",
                "This versioned overnight plan has already been used")
        require(sha(MIP)==self.plan["source_mip_sha256"] and
                sha(EXTRACT/"batch.json")==self.plan["source_extraction_sha256"] and
                sha(NEW/"kernel.json")==self.plan["kernel_meta_sha256"],
                "Plan source SHA256 differs; replan under new tag")
        self.deadline=time.monotonic()+hours*3600
        self.hours=hours
        self.env=runtime_env()
        self.started=time.time()
        self.state={"status":"RUNNING","started_utc":stamp(),
                    "hours_budget":hours,"completed_radius_events":[],
                    "skipped_radius_events":{},"failed_event":None,
                    "0664_cloud_control":"NOT_ATTEMPTED",
                    "radius_candidates":len(self.plan["candidate_order"]),
                    "last_stage":"preflight","running_pid":os.getpid()}
        atomic(self.root/"status.json",self.state)
        self.done=0
        self.tag=tag
        self.active_pid=None
        signal.signal(signal.SIGTERM,self.stop_signal)
        signal.signal(signal.SIGINT,self.stop_signal)

    def stop_signal(self,signum,frame):
        if self.active_pid is not None:
            try:os.killpg(self.active_pid,signal.SIGTERM)
            except ProcessLookupError:pass
        raise TimeBudget("Operator requested graceful stop via signal "+str(signum))

    def remaining(self):
        return max(0.,self.deadline-time.monotonic())

    def record(self,**kw):
        # Keep both historical and newer names synchronized. The original
        # overnight v1 run populated s0_0664_cloud_control while its summary
        # consumed 0664_cloud_control, producing a false NOT_ATTEMPTED label.
        if "s0_0664_cloud_control" in kw:
            kw["0664_cloud_control"]=kw["s0_0664_cloud_control"]
        self.state.update(kw)
        self.state["updated_utc"]=stamp()
        self.state["elapsed_hours"]=(time.time()-self.started)/3600
        self.state["remaining_hours"]=self.remaining()/3600
        atomic(self.root/"status.json",self.state)

    def note(self,text):
        print(stamp(),text,flush=True)
        self.record(last_stage=text)

    def step(self,folder,name,cmd,*,cwd=None,verify=None,minimum_minutes=0):
        require(folder.is_dir(),"Stage output directory absent "+str(folder))
        ok=folder/(name+".ok.json")
        log=folder/(name+".log")
        if ok.exists():
            require(verify is not None and verify(),"Stamped stage output is absent "+str(ok))
            self.note("REUSE "+str(ok))
            return
        require(not log.exists(),"Incomplete previous stage preserved; do not overwrite "+str(log))
        if self.remaining()<max(TIME_EPSILON,minimum_minutes*60):
            raise TimeBudget("Not enough remaining runtime for another stage "+name)
        self.note("START "+str(folder.name)+"/"+name)
        with log.open("w") as f:
            f.write("Started UTC "+stamp()+"\nCOMMAND "+repr(cmd)+"\n")
            f.flush()
            proc=subprocess.Popen([str(v) for v in cmd],stdout=f,stderr=subprocess.STDOUT,
                                  cwd=str(cwd) if cwd else None,
                                  env=self.env,start_new_session=True)
            self.active_pid=proc.pid
            try:
                rc=proc.wait(timeout=max(1,self.remaining()-TIME_EPSILON))
            except subprocess.TimeoutExpired:
                # Kill all subprocesses from this stage without touching
                # other running WSL programs or earlier completed physics.
                try:os.killpg(proc.pid,signal.SIGTERM)
                except ProcessLookupError:pass
                try:proc.wait(timeout=15)
                except subprocess.TimeoutExpired:
                    try:os.killpg(proc.pid,signal.SIGKILL)
                    except ProcessLookupError:pass
                    proc.wait()
                self.active_pid=None
                raise TimeBudget("Nine-hour budget expired mid-stage "+str(log))
            self.active_pid=None
            if rc!=0:
                raise RuntimeError("Subprocess stage "+name+" returned "+str(rc)+
                                   "; preserve log "+str(log))
        require(verify is None or verify(),"Stage produced no valid sealed output "+str(log))
        atomic(ok,{"finished_utc":stamp(),"log":str(log.resolve()),
                   "command":list(map(str,cmd)),
                   "returncode":0,"physically_completed":True})
        self.note("PASS "+str(folder.name)+"/"+name)

    def space(self,gib):
        return shutil.disk_usage(R).free/(1024**3)>=gib

    def verify_replay(self,p):
        return (p/"waveforms.csv").is_file() and (p/"waveforms.csv").stat().st_size>1000

    def do_0664(self):
        name="0664_cloud_time_control"
        base=self.root/name
        if not SRC_0664.is_dir() or not PLAN_0664.is_file() or not S0_0664.is_dir():
            self.record(s0_0664_cloud_control="SKIPPED_MISSING_REFERENCE",
                        s0_0664_detail="Original muon_0664 reference not found")
            return
        if self.remaining()<3600:
            self.record(s0_0664_cloud_control="SKIPPED_TIME_PRIORITY",
                        s0_0664_detail="Skipped: preserve the remaining overnight time for radius-S0 tests")
            return
        if not self.space(MIN_0664_CLOUD_GIB):
            self.record(s0_0664_cloud_control="SKIPPED_DISK_PRIORITY",
                        s0_0664_detail="Skipped: preserve disk for higher-priority new-radius S0 cases; 268M-vertex second copy not created")
            return
        base.mkdir()
        mom=EXTRACT/"muon_0664.moments.csv"
        source=base/"S0_cloud/export"
        self.step(base,"cloud_export",[
            PY,HERE/"v2b_cloud_time_reference.py",
            "--frozen-export",SRC_0664,"--moments",mom,"--out",source],
            verify=lambda:(source/"cloud_time_provenance.json").is_file(),
            minimum_minutes=30)
        made=base/"S0_cloud_moments.csv"
        self.step(base,"source_moments",[PY,SA,"moments",source,made],
                  verify=made.is_file)
        parity=base/"moment_parity.json"
        self.step(base,"cloud_moment_gate",[
            PY,HERE/"v2b_target_moment_gate.py","--original",mom,
            "--independent-s0",made,"--out",parity],
            verify=lambda:parity.is_file() and load(parity)["status"]=="PASS")
        dest=base/"S0_cloud/replay"
        self.step(base,"cloud_weighting",[
            PY,Path(self.env["MWPC_NUMW_DIR"])/"p3_replay_full_spectral_muon.py",
            self.env["MWPC_SPECTRAL_LUT"],source,dest,"--half-strips","5"],
            cwd=Path(self.env["MWPC_NUMW_DIR"]),
            verify=lambda:self.verify_replay(dest),minimum_minutes=30)
        report=base/"ROI_comparison"
        self.step(base,"cloud_reference_report",[
            PY,HERE/"v2b_s0_roi_compare.py",
            "--plan",PLAN_0664,"--s0-raw",S0_0664/"S0_raw",
            "--s0-cloud",base/"S0_cloud",
            "--k2a",S0_0664/"K2Akern_0664_v1","--out",report],
            verify=lambda:(report/"comparison.json").is_file())
        self.record(s0_0664_cloud_control="PASS",
                    s0_0664_report=str((report/"comparison.md").resolve()))

    def one_radius(self,item):
        event=item["event"]
        home=self.root/"radius"/event
        home.mkdir(parents=True)
        archive=Path(item["archive"]);mom=Path(item["moments"])
        require(archive.is_file() and mom.is_file(),"Original archive source missing")
        # The SHA256SUMS is from original original archived ion-birth exporter,
        # not a synthesized source or generated fast-model event.
        self.step(home,"source_integrity",[
            "sha256sum","-c","SHA256SUMS"],
            cwd=archive.parent,verify=lambda:archive.is_file())
        export=home/"frozen_export"
        self.step(home,"ion_transport",[
            self.env["MWPC_EXPORT_BIN"],archive,self.env["MWPC_ION_MOBILITY"],
            export],verify=lambda:
                (export/"complete.txt").is_file() and
                (export/"ions.csv").is_file() and
                (export/"vertices.f64").is_file() and
                (export/"vertices.f64").stat().st_size==
                    40*int(dict(v.split("=",1) for v in
                          (export/"complete.txt").read_text().split() if "=" in v)["vertices"]),
            minimum_minutes=30)
        phase=home/"phase.json"
        self.step(home,"phase_check",[
            PY,HERE/"v2b_s0_phase_audit.py",
            "--export",export,"--lut",self.env["MWPC_SPECTRAL_LUT"],
            "--out",phase,"--max-shift","4"],
            verify=phase.is_file)
        domain=home/"domain.json"
        self.step(home,"physical_ion_domain",[
            PY,HERE/"v2b_target_s0.py","audit",
            "--export",export,"--old",OLD,"--new",NEW,"--out",domain],
            verify=domain.is_file)
        phys=load(domain)
        if phys["new_kernel_unsupported_wire_ions"]:
            self.state["skipped_radius_events"][event]="True-ion collecting wires outside frozen K2A kernel"
            self.record()
            return
        safe=load(phase)["safe_11_strip_candidates"]
        if not safe:
            self.state["skipped_radius_events"][event]="No phase-safe complete 11-strip physical readout window"
            self.record()
            return
        safe.sort(key=lambda d:(abs(d["shift_U"])+abs(d["shift_V"]),
                                abs(d["shift_U"]),abs(d["shift_V"])))
        # Choose the simplest already physically audited reference frame,
        # without altering the frozen potential or dropping any landed ions.
        shift=safe[0]
        su,sv=shift["shift_U"],shift["shift_V"]
        plan=home/"ROI_plan"
        self.step(home,"D_grid_ROI",[
            PY,HERE/"v2b_s0_recenter.py","plan",
            "--phase",phase,"--moments",mom,"--kernel",NEW,"--export",export,
            "--shift-u",str(su),"--shift-v",str(sv),"--out",plan],
            verify=lambda:(plan/"plan.json").is_file())
        pd=load(plan/"plan.json")
        require(min(pd["shared_roi_counts"].values())>=7,
                "No physically supported common ROI")
        ref_export=export
        if su or sv:
            ref_export=home/"S0_reframed_export"
            self.step(home,"physical_strip_reframe",[
                PY,HERE/"v2b_s0_recenter.py","reframe",
                "--plan",plan/"plan.json","--out",ref_export],
                verify=lambda:(ref_export/"frame_provenance.json").is_file())
        header=home/"K2A_absolute_header_ONLY.csv"
        k2a=home/"K2Akern_overnight"
        if not header.exists():
            c=pd["K2A_evaluated_roi_labels"]
            header.write_text("time_center_ns,"+",".join(c["U"]+c["V"])+"\n")
        self.step(home,"k2a_700bins",[
            PY,SA,"apply",NEW,mom,header,home,"--model","K2A",
            "--suffix","_overnight","--window-ns","7000","--repeat","1"],
            verify=lambda:self.verify_replay(k2a/"replay"))
        dest=home/"S0_raw/replay"
        self.step(home,"true_ion_weighting",[
            PY,Path(self.env["MWPC_NUMW_DIR"])/"p3_replay_full_spectral_muon.py",
            self.env["MWPC_SPECTRAL_LUT"],ref_export,dest,"--half-strips","5"],
            cwd=Path(self.env["MWPC_NUMW_DIR"]),
            verify=lambda:self.verify_replay(dest),minimum_minutes=30)
        report=home/"raw_ROI_comparison"
        self.step(home,"raw_vs_k2a_report",[
            PY,HERE/"v2b_s0_raw_roi_compare.py",
            "--plan",plan/"plan.json",
            "--s0-raw",home/"S0_raw","--k2a",k2a,
            "--domain",domain,"--out",report],
            verify=lambda:(report/"comparison.json").is_file())
        self.state["completed_radius_events"].append({
            "id":event,"plan":str(plan/"plan.json"),
            "report":str(report/"comparison.md"),
            "actual_ion_starts":phys["ion_starts"],
            "full_ion_new_green_domain":phys["new_kernel_G_full_ion_domain_covered"],
            "common_U_strips":pd["shared_roi_counts"]["U"],
            "common_V_strips":pd["shared_roi_counts"]["V"]})
        self.record()
        self.done+=1

    def execute(self):
        self.note("OVERNIGHT START nine-hour budget; 46 verified nonsealed radius candidates")
        # Finish known important extended-wire reference timing control.
        try:
            self.do_0664()
        except TimeBudget:
            raise
        except Exception as e:
            self.record(s0_0664_cloud_control="FAILED",s0_0664_detail=str(e))
            self.note("0664 CLOUD FAILED safely; preserve inputs and continue with new radius outliers")
        for event in self.plan["candidate_order"]:
            if self.remaining()<1800:
                raise TimeBudget("Less than 30 minutes in overnight wall-clock budget; no new muon started")
            if not self.space(MIN_NEW_EVENT_GIB):
                raise TimeBudget("Disk headroom below "+str(MIN_NEW_EVENT_GIB)+"GiB; originals/finished cases preserved")
            c=self.plan["candidates"][event]
            try:
                self.one_radius(c)
            except TimeBudget:
                raise
            except Exception as e:
                self.state["skipped_radius_events"][event]=str(e)
                self.record(failed_event=event)
                self.note("ERROR radius "+event+": "+str(e)+"; preserved logs, continue")
        self.note("All selected 46 nonsealed radius-only development events attempted")

def run(tag,hours):
    root=R/("k2a_v2b_overnight_"+tag)
    require(root.is_dir() and (root/"plan.json").is_file(),
            "No immutable PLAN for "+tag+"; run plan first")
    with (root/"lock").open("w") as lock:
        try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:raise RuntimeError("Another overnight job has lock: "+str(root))
        require(not (root/"status.json").exists(),
                "An overnight RUN already started for this tag; preserve results, choose new tag")
        job=Runner(tag,hours)
        try:
            job.execute()
        except TimeBudget as e:
            job.record(status="STOPPED_AT_BUDGET",budget_reason=str(e),
                       finished_utc=stamp())
            job.note("STOPPED AT BUDGET: "+str(e))
        except Exception as e:
            job.record(status="FAILED",failure=str(e),finished_utc=stamp())
            job.note("FAILED safely: "+str(e))
            raise
        else:
            job.record(status="ALL_CANDIDATES_ATTEMPTED",finished_utc=stamp())
        status=load(root/"status.json")
        lines=[
            "# K2A-v2b REAL archived S0 overnight result",
            "",
            "**Status:** "+status["status"],
            "**Started:** "+status["started_utc"],
            "**Recorded duration:** "+f"{status.get('elapsed_hours',0):.3f} h",
            "**Completed radius-only S0 references:** "+str(len(status["completed_radius_events"])),
            "**Skipped/failed radius candidates:** "+str(len(status["skipped_radius_events"])),
            "**0664 independent cloud-time control:** "+status.get("s0_0664_cloud_control",status["0664_cloud_control"]),
            "",
            "This is real nonsealed archived S0, NOT a detector efficiency or",
            "sealed holdout. Full-ion Green closure is reported separately.",
            "No electronics simulation was run.",
            "",
            "| Radius muon | Source true ions | Shared U | Shared V | Complete physical Green domain |",
            "|---|---:|---:|---:|---|"]
        for item in status["completed_radius_events"]:
            lines.append(f"| {item['id']} | {item['actual_ion_starts']} | "+
                         f"{item['common_U_strips']} | {item['common_V_strips']} | "+
                         f"{item['full_ion_new_green_domain']} |")
        lines+=["","## Incomplete, unsuitable or failed candidates"]
        for name,why in status["skipped_radius_events"].items():
            lines.append("- "+name+": "+why)
        lines+=["","See per-event \`raw_ROI_comparison/comparison.md\` for signed U/V charge,",
                "0–7000ns waveform L2, leading-strip and centroid differences.",
                "All expensive originals and incomplete stage logs are preserved."]
        (root/"summary.md").write_text("\n".join(lines)+"\n")
        print((root/"summary.md").read_text(),flush=True)

def status(tag):
    root=R/("k2a_v2b_overnight_"+tag)
    require(root.is_dir(),"No overnight plan "+str(root))
    if (root/"status.json").is_file():
        d=load(root/"status.json")
        print("STATUS",d["status"],"elapsed_hours",d.get("elapsed_hours","?"),
              "remaining_hours",d.get("remaining_hours","?"))
        print("LAST",d.get("last_stage","?"))
        print("RADIUS_COMPLETED",len(d["completed_radius_events"]),
              "RADIUS_SKIPPED",len(d["skipped_radius_events"]))
        print("0664",d.get("s0_0664_cloud_control",d["0664_cloud_control"]))
        print("SUMMARY",root/"summary.md")
    else:
        print("PLANNED, NOT STARTED",root/"plan.md")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=("plan","run","status"))
    p.add_argument("--tag",default="v1")
    p.add_argument("--hours",type=float,default=9.)
    a=p.parse_args()
    require(a.tag.startswith("v") and a.tag[1:].isdigit(),"Only version tags v1/v2 etc")
    require(a.mode!="run" or 8<=a.hours<=10,
            "Overnight wall-clock budget must be within requested 8–10 h")
    if a.mode=="plan":make_plan(a.tag)
    elif a.mode=="run":run(a.tag,a.hours)
    else:status(a.tag)

if __name__=="__main__":
    try:main()
    except Exception as e:
        print("K2A-v2b OVERNIGHT ERROR:",str(e),file=sys.stderr,flush=True)
        sys.exit(2)
