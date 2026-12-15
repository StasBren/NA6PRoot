#!/usr/bin/env python3
"""Two-phase, allowlisted cleanup of completed legacy S0 derived trajectory files.
Default is a dry-run plan. No transport, process signalling or automatic cleanup.
Apply requires the exact reviewed plan digest and an explicit idle confirmation.
"""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import stat
import sys
from collections import Counter

H=Path.home()
R=H/"na6p/primary_lut_2100_runs"
OLD=H/"na6p/k2a_validation/overnight_800"
RAD=R/"k2a_v2b_overnight_v1"
ARC=H/"na6p/cathode-overnight-2100/test_runs/mwpc_stage_c/overnight_2100_weighted_k256_v1"
INPUT=H/"na6p/storage_cleanup_20261215"
BATCH=R/"extract_20261129T205739Z/events/batch.json"
PIN=R/"k2a_v2b_S0_target_plan_v1/target_plan.json"
RELEVANT=re.compile(r"run_800_muons|run_k2a_validation|k2a_recenter_experiment|k2a_timing_ladder|v2b_overnight|run_v2b|p3_.*(?:export|paths|replay)|s0_.*(?:runner|regression|reservoir)|full_crossing_lut2_validation|e2_energy_ledger|e1_event",re.I)

def require(ok,msg):
    if not ok:
        raise ValueError(msg)

def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(8*1024*1024),b""):
            h.update(b)
    return h.hexdigest()

def js(p):
    regular(p)
    return json.loads(p.read_text())

def regular(p):
    require(p.is_absolute() and p.resolve(strict=True)==p,"noncanonical path or symlink: "+str(p))
    s=p.lstat()
    require(stat.S_ISREG(s.st_mode),"not regular file: "+str(p))
    return s

def within(p,root):
    return p.is_relative_to(root)

def stamp(s):
    return [s.st_dev,s.st_ino,s.st_size,s.st_mtime_ns,s.st_ctime_ns,s.st_nlink]

def hash_entries(f,base=None):
    d={}
    for line in f.read_text().splitlines():
        m=re.fullmatch(r"([0-9a-fA-F]{64}) [ *](.+)",line)
        require(m is not None,"unsupported SHA256SUMS line: "+str(f))
        p=Path(m[2])
        if not p.is_absolute():
            require(base is not None,"relative candidate hash path")
            p=base/p
        p=Path(os.path.normpath(p))
        require(p not in d,"duplicate hash path: "+str(p))
        d[p]=m[1].lower()
    return d

def inputs():
    cf=INPUT/"vertices_candidates.tsv"; hf=INPUT/"vertices_sha256.txt"
    regular(cf);regular(hf)
    d={}
    for line in cf.read_text().splitlines():
        parts=line.split("\t")
        require(len(parts)==2 and parts[0].isdigit(),"invalid candidate TSV row")
        p=Path(parts[1])
        require(p.is_absolute() and p not in d,"relative or duplicate candidate")
        d[p]=int(parts[0])
    hs=hash_entries(hf)
    require(d and set(d)==set(hs),"candidate/hash path sets differ")
    return d,hs,{str(f):sha(f) for f in (cf,hf)}

def source_index():
    b=js(BATCH);pin=js(PIN)
    require(sha(BATCH)==pin["extract_batch_sha256"],"source batch hash changed")
    sealed=Path(b["sealed_list"])
    regular(sealed)
    require(sha(sealed)==pin["sealed_list_sha256"],"sealed list hash changed")
    with sealed.open(newline="") as f:
        excluded={int(r["index"]) for r in csv.DictReader(f)}
    src={x["id"]:x for x in b["events"]}
    require(len(excluded)==20 and len(src)==b["n_events"]==977 and b["n_failed"]==0,"archive census")
    require(all(re.fullmatch(r"muon_\d{4}",m) and int(m[5:]) not in excluded and x["status"]=="OK" for m,x in src.items()),"source identity/ sealed overlap")
    return src

def verify_archive(m,src,evidence):
    require(m in src,"not in verified 977 nonsealed inventory")
    p=ARC/m/"ion_births.root"
    require(Path(src[m]["archive"])==p,"archive path differs from pinned inventory")
    regular(p)
    sums=p.parent/"SHA256SUMS"
    regular(sums)
    expected=hash_entries(sums,p.parent).get(p)
    require(expected and sha(p)==expected,"archive hash not verified")
    evidence[str(p)]=expected
    evidence[str(sums)]=sha(sums)

def record(evidence,*files):
    for p in files:
        regular(p)
        evidence[str(p)]=sha(p)

def wave(p,bins,dt=10.):
    regular(p)
    with p.open(newline="") as f:
        reader=csv.reader(f); head=next(reader)
        require(len(head)>2 and len(set(head))==len(head),"bad waveform header")
        require(all(re.fullmatch(r"[UV]_-?\d+",s) for s in head[1:]) and
                {s[0] for s in head[1:]}=={"U","V"},"nonphysical waveform labels")
        n=0
        for i,row in enumerate(reader):
            require(len(row)==len(head),"truncated waveform row")
            z=[float(x) for x in row]
            require(all(map(math.isfinite,z)) and abs(z[0]-(i+.5)*dt)<1e-7,"waveform time/value failure")
            n=i+1
        require(n==bins,"incomplete waveform: "+str(p))
    return head

def legacy_reference(run,m,src):
    v=run/"muons"/m
    out=v/"outcome.json"
    o=js(out)
    require(o["label"]=="REAL" and str(o["muon"]).zfill(4)==m[5:],"legacy outcome identity")
    require(o["outcome"] in ("VALID","VALID_T1_ONLY") and o["accuracy"]["status"]=="PASS" and o["s0_t1"]["available"] is True,"legacy validation not VALID/PASS")
    e=Path(o["far_dir"])
    far=run/"far"/m
    rel=e.relative_to(far).parts
    require(len(rel)==2 and rel[0].startswith("recenter_experiment_") and rel[1]==m and e.resolve(strict=True)==e,"legacy far path mismatch")
    ptr=v/"far_dir.txt";regular(ptr)
    require(Path(ptr.read_text().strip())==e,"far pointer disagrees with outcome")
    ev={}
    record(ev,out,ptr,run/"provenance.txt",v/"archive_sha256_before.txt",v/"archive_sha256_after.txt")
    verify_archive(m,src,ev)
    for n in ("archive_sha256_before.txt","archive_sha256_after.txt"):
        require(hash_entries(v/n).get(ARC/m/"ion_births.root")==ev[str(ARC/m/"ion_births.root")],"legacy archive hash mismatch")
    def summed(d):
        cs=d/"local_sum.json"; c=js(cs)
        bins=int(c["output_bins"]);dt=float(c["output_dt_ns"])
        require(bins>=700 and dt==10.,"legacy reference clock")
        w=d/"replay/waveforms.csv";p=d/"prompt/prompt_waveforms.csv"
        require(wave(w,bins,dt)==wave(p,bins,dt),"legacy prompt/ion labels mismatch")
        record(ev,cs,w,p,d/"replay/channels.csv")
    summed(e/"S0_local")
    if o["s0_t0"]["enabled"]:
        require(o["s0_t0"]["status"]=="OK" and o["outcome"]=="VALID","requested raw-time S0 incomplete")
        summed(v/"T0/S0_local")
    kw=v/"K2A_prod/replay/waveforms.csv"
    wave(kw,700)
    record(ev,kw)
    require("S0T1_vs_K2A" in o["comparisons"],"legacy comparison missing")
    return e,v,ev

def radius_reference(m,src):
    home=RAD/"radius"/m
    st=js(RAD/"status.json")
    require(st["status"] in ("ALL_CANDIDATES_ATTEMPTED","STOPPED_AT_BUDGET"),"radius campaign not terminal")
    done=[x for x in st["completed_radius_events"] if x["id"]==m]
    require(len(done)==1 and m not in st["skipped_radius_events"],"radius event not completed")
    plan=js(RAD/"plan.json")
    require(m in plan["candidates"] and Path(plan["candidates"][m]["archive"])==ARC/m/"ion_births.root","radius source mapping")
    evidence={}
    verify_archive(m,src,evidence)
    rpt=home/"raw_ROI_comparison/comparison.json"
    c=js(rpt)
    s0=home/"S0_raw/replay/waveforms.csv"
    k2=home/"K2Akern_overnight/replay/waveforms.csv"
    require(c["source_timing"]=="ORIGINAL_MICROSCOPIC_ION_BIRTH_TIMES" and Path(c["source_S0_waveform"])==s0 and Path(c["source_K2A_waveform"])==k2,"radius comparison source mismatch")
    q=c["common_roi_comparison"]
    require(q["time_bins"]==700 and q["dt_ns"]==10. and q["comparison_window_ns"]==[0.,7000.],"radius comparison clock")
    labels=wave(s0,10000)
    require(len(labels)==23,"radius S0 is not full 11+11 reference")
    wave(k2,700)
    for n in ("source_integrity","ion_transport","true_ion_weighting","raw_vs_k2a_report"):
        f=home/(n+".ok.json");j=js(f)
        require(j["returncode"]==0 and j["physically_completed"] is True,"radius stage not sealed: "+n)
        record(evidence,f)
    record(evidence,RAD/"status.json",RAD/"plan.json",rpt,home/"ROI_plan/plan.json",s0,k2)
    return home,evidence

def eligibility(p,size,h,src,cache):
    require(p.name=="vertices.f64","not vertices.f64")
    require(str(p)==os.path.normpath(p),"noncanonical path spelling")
    # The only two permitted roots. Everything else, including kernels and controls,
    # is protected without needing an ever-growing exclusion list.
    if within(p,OLD):
        rel=p.relative_to(OLD).parts
        require(len(rel)>=2 and re.fullmatch(r"muon_\d{4}",rel[0]),"legacy path not per-slot")
        m=rel[0];run=OLD/m;key=("legacy",m)
        if key not in cache:cache[key]=legacy_reference(run,m,src)
        e,v,evidence=cache[key]
        allowed=(p==e/"prepared/frozen_export/vertices.f64" or
                 p==e/"prepared/T1_export/vertices.f64" or
                 (p.parent.name.startswith("g_") and p.parent.parent==e/"groups") or
                 (p.parent.name.startswith("g_") and p.parent.parent==v/"T0/groups"))
        require(allowed,"not an allowlisted legacy trajectory copy")
    elif within(p,RAD/"radius"):
        rel=p.relative_to(RAD/"radius").parts
        require(len(rel)==3 and re.fullmatch(r"muon_\d{4}",rel[0]) and
                rel[1] in ("frozen_export","S0_reframed_export"),"not an allowlisted radius trajectory")
        m=rel[0];key=("radius",m)
        if key not in cache:cache[key]=radius_reference(m,src)
        home,evidence=cache[key]
        if rel[1]=="S0_reframed_export":
            f=home/"physical_strip_reframe.ok.json";j=js(f)
            require(j["returncode"]==0 and j["physically_completed"] is True,"reframe stage not sealed")
            evidence=dict(evidence);record(evidence,f,p.parent/"frame_provenance.json")
    else:
        raise ValueError("protected/not allowlisted")
    s=regular(p)
    require(s.st_size==size and size>0 and s.st_nlink==1,"size changed, empty or hard-linked")
    complete=p.parent/"complete.txt"; regular(complete)
    kv=dict(v.split("=",1) for v in complete.read_text().split() if "=" in v)
    require(int(kv["vertices"])*40==size,"trajectory byte census mismatch")
    evidence=dict(evidence);record(evidence,complete,p.parent/"ions.csv")
    return dict(path=str(p),size=size,sha256=h,stat=stamp(s),campaign=key[0],muon=m,evidence=evidence)

def active():
    """Conservative WSL process/FD check; cannot inspect Windows or other WSL instances."""
    found=[]
    for proc in Path("/proc").iterdir():
        if not proc.name.isdigit() or int(proc.name)==os.getpid():continue
        try:
            cmd=(proc/"cmdline").read_bytes().replace(b"\0",b" ").decode(errors="replace")
            if not cmd:continue
            if RELEVANT.search(cmd) or str(OLD) in cmd or str(RAD) in cmd:
                found.append((proc.name,cmd[:250]));continue
            for fd in (proc/"fd").iterdir():
                try:target=os.readlink(fd)
                except (FileNotFoundError,PermissionError):continue
                if target.startswith(str(OLD)+"/") or target.startswith(str(RAD)+"/"):
                    found.append((proc.name,"open file: "+target));break
        except (FileNotFoundError,ProcessLookupError,PermissionError):
            continue
    return found

def build_plan():
    candidates,hashes,ih=inputs()
    src=source_index(); cache={};eligible=[];kept=[]
    for p,size in candidates.items():
        try:
            eligible.append(eligibility(p,size,hashes[p],src,cache))
        except (ValueError,KeyError,TypeError,OSError,StopIteration,OverflowError) as exc:
            kept.append(dict(path=str(p),size=size,reason=str(exc)))
    return dict(version=1,script_sha256=sha(Path(__file__).resolve()),input_sha256=ih,
                eligible=eligible,kept=kept)

def durable(f,entry):
    f.write(json.dumps(entry,sort_keys=True)+"\n");f.flush();os.fsync(f.fileno())

def remove_verified(row,journal):
    p=Path(row["path"])
    require(stamp(regular(p))==row["stat"],"trajectory changed since dry run")
    # Hold an open, no-follow FD while verifying the actual bytes.
    fd=os.open(p,os.O_RDONLY|os.O_NOFOLLOW)
    with os.fdopen(fd,"rb") as f:
        require(stamp(os.fstat(f.fileno()))==row["stat"],"file replaced")
        h=hashlib.sha256()
        for b in iter(lambda:f.read(8*1024*1024),b""):h.update(b)
        require(h.hexdigest()==row["sha256"],"trajectory SHA-256 mismatch: "+str(p))
        require(stamp(os.fstat(f.fileno()))==row["stat"] and stamp(regular(p))==row["stat"],"file changed while hashing")
        # Recheck retained evidence immediately before removing this specific file.
        for n,digest in row["evidence"].items():
            q=Path(n);regular(q)
            require(sha(q)==digest,"retained evidence changed: "+n)
        require(not active(),"relevant process detected before unlink")
        require(stamp(regular(p))==row["stat"],"trajectory changed before unlink")
        durable(journal,dict(action="INTENT",path=str(p),size=row["size"],sha256=row["sha256"]))
        p.unlink()
        durable(journal,dict(action="DELETED",path=str(p),size=row["size"],sha256=row["sha256"]))

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tag",default="v1")
    ap.add_argument("--apply",metavar="REVIEWED_PLAN_SHA256")
    ap.add_argument("--confirm-idle",action="store_true")
    a=ap.parse_args()
    require(re.fullmatch(r"v[0-9]+",a.tag),"invalid tag")
    out=H/"na6p"/("storage_cleanup_20261215_review_"+a.tag)
    planfile=out/"plan.json"
    if a.apply is None:
        require(not out.exists(),"review folder exists; use a fresh tag")
        plan=build_plan()
        out.mkdir()
        planfile.write_text(json.dumps(plan,indent=2,sort_keys=True)+"\n")
        with (out/"eligible.tsv").open("w",newline="") as f:
            w=csv.writer(f,delimiter="\t");w.writerow(["bytes","campaign","muon","path"])
            for x in plan["eligible"]:w.writerow([x["size"],x["campaign"],x["muon"],x["path"]])
        with (out/"kept.tsv").open("w",newline="") as f:
            w=csv.writer(f,delimiter="\t");w.writerow(["bytes","path","reason"])
            for x in plan["kept"]:w.writerow([x["size"],x["path"],x["reason"]])
        for k in ("legacy","radius"):
            rows=[x for x in plan["eligible"] if x["campaign"]==k]
            print(k,len(rows),"files",len({x["muon"] for x in rows}),"muons",round(sum(x["size"] for x in rows)/1e9,3),"GB")
        print("KEPT",len(plan["kept"]),"files")
        print("ACTIVE/SUSPENDED PROCESS CHECK",active())
        print("PLAN",planfile)
        print("PLAN_SHA256",sha(planfile))
        print("DRY RUN ONLY. Candidate trajectory hashes will be rechecked at apply, before unlink. No deletion.")
        return
    require(a.confirm_idle,"apply requires --confirm-idle after stopping all related jobs and other WSL/Windows access")
    require(re.fullmatch(r"[0-9a-f]{64}",a.apply) and sha(planfile)==a.apply,"reviewed plan SHA-256 mismatch")
    require(not active(),"relevant running or suspended process detected: "+str(active()))
    plan=js(planfile)
    require(plan==build_plan(),"candidate list, source evidence, eligible set or file identities changed; fresh review required")
    require(plan["eligible"],"nothing eligible")
    with (out/"apply_journal.jsonl").open("x") as j:
        for row in plan["eligible"]:
            remove_verified(row,j)
            print("DELETED",row["path"],flush=True)
    print("COMPLETE",len(plan["eligible"]),"files",sum(x["size"] for x in plan["eligible"])/1e9,"GB")
    print("JOURNAL",out/"apply_journal.jsonl")
if __name__=="__main__":
    try:main()
    except Exception as e:
        print("STOP:",e,file=sys.stderr)
        sys.exit(1)
