#!/usr/bin/env python3
"""Apply frozen seven-wire K2A to weighted direct-gas inclined source pilot.

Local readout: U_0 and V_0 have w=0 intercept at u=0. Thus D_U=D_V=w
(mean birth longitudinal coordinate); frozen Green handles opposite stereo
signs eta_U=D_U-0.1*u, eta_V=D_V+0.1*u. No detector-global strip IDs.
N_fC already includes primary sampling weight. No S0 validation here.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import numpy as np

CASES=("muon_0","deuteron_0","muon_60","deuteron_60","alpha_70")
EFC=1.602176634e-4
FIELDS=("primary","wire","t_ns","t_rms_ns","N_fC","r_eff_um",
        "D_U_mm","D_V_mm","C1","S1","C2","S2","A",
        "min_clearance_um","base_U","base_V")

def need(ok,msg):
    if not ok:
        raise RuntimeError(msg)

def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1<<20),b""):
            h.update(b)
    return h.hexdigest()

def rows(p):
    with p.open(newline="") as f:
        return list(csv.DictReader(f))

def close(a,b):
    return math.isclose(a,b,rel_tol=1e-10,abs_tol=1e-9)

def source_case(path,ax,half):
    kv=dict(l.split("=",1) for l in (path/"summary.txt").read_text().splitlines() if "=" in l)
    need(kv["status"]=="COMPLETE_SAMPLED_SOURCE" and int(kv["failed_avalanches"])==0,
         "incomplete source "+str(path))
    src=rows(path/"birth_moments.csv")
    aval=rows(path/"sampled_avalanches.csv")
    need(src and len(aval)==int(kv["sampled_avalanches"]), "empty or incomplete source")
    amap={int(x["primary"]):x for x in aval}
    need(len(amap)==len(aval) and all(int(x["ok"])==1 for x in aval),
         "duplicate or failed avalanche")
    need(close(sum(float(x["primary_weight"]) for x in aval),int(kv["eligible_electrons"])),
         "primary weight census mismatch")
    keys=set();birth={i:0 for i in amap}; qwire={}; mom=[];bad=[]
    for x in src:
        i,k=int(x["primary"]),int(x["wire"])
        need(i in amap and (i,k) not in keys,"bad primary/wire identity")
        keys.add((i,k))
        n=int(x["births_exact"]);weight=float(x["primary_weight"]);q=float(x["N_fC"])
        need(n>0 and weight>0 and close(weight,float(amap[i]["primary_weight"]))
             and close(q,n*weight*EFC),"invalid weighted ion charge")
        birth[i]+=n;qwire[k]=qwire.get(k,0.)+q
        m={j:float(x[j]) for j in ("t_ns","t_rms_ns","N_fC","r_eff_um","C1","S1","C2","S2","A")}
        w=float(x["w_mean_mm"])
        m.update(primary=i,wire=k,D_U_mm=w,D_V_mm=w,base_U=0,base_V=0,
                 min_clearance_um=float(x["r_min_um"])-15.)
        need(all(math.isfinite(v) for v in m.values()) and m["t_ns"]>=0
             and m["t_rms_ns"]>=0 and all(abs(m[j])<=1+1e-9 for j in ("C1","S1","C2","S2","A")),
             "nonfinite or invalid cloud moments")
        if k not in ax["wires"]:
            bad.append({"primary":i,"wire":k,"reason":"WIRE_NOT_IN_KERNEL","charge_fC":q})
        if not ax["r_um"][0]<=m["r_eff_um"]<=ax["r_um"][-1]:
            bad.append({"primary":i,"wire":k,"reason":"R_EFF_OUTSIDE_KERNEL",
                        "r_eff_um":m["r_eff_um"],"charge_fC":q})
        mom.append(m)
    need(all(birth[i]==int(x["callback_births"]) for i,x in amap.items()),
         "exact callback birth count mismatch")
    expect={int(k.removeprefix("birth_wire_").removesuffix("_weighted_ions")):float(v)*EFC
            for k,v in kv.items() if k.startswith("birth_wire_") and k.endswith("_weighted_ions")}
    need(set(expect)==set(qwire) and all(close(expect[k],qwire[k]) for k in expect),
         "source summary weighted charge mismatch")
    requested=list(range(-half,half+1))
    supported=[]; dbad={}
    for j in requested:
        fail=[]
        for m in mom:
            c=math.floor((m["D_U_mm"]-ax["D_mm"][0])/ax["dD_mm"])-ax["d_sub"]*j
            if c<0 or c+1>=len(ax["D_mm"]):
                fail.append(m["primary"])
        if not fail:supported.append(j)
        else:dbad[j]=fail
    # Do not silently reduce the requested readout: only explicitly report
    # full requested window as runnable, or block this case with diagnostics.
    status="READY" if not bad and not dbad else "BLOCKED_DOMAIN"
    res={"status":status,"source":str(path),"clouds":len(mom),
         "eligible_electrons":int(kv["eligible_electrons"]),
         "sampled_avalanches":len(aval),"wire_birth_charge_fC":qwire,
         "total_birth_charge_fC":sum(qwire.values()),"active_wires":sorted(qwire),
         "r_eff_range_um":[min(m["r_eff_um"] for m in mom),max(m["r_eff_um"] for m in mom)],
         "D_range_mm":[min(m["D_U_mm"] for m in mom),max(m["D_U_mm"] for m in mom)],
         "mean_birth_time_range_ns":[min(m["t_ns"] for m in mom),max(m["t_ns"] for m in mom)],
         "cloud_domain_failures":bad,"D_unsupported_strips":dbad,
         "D_supported_strips":supported,"requested_strips":requested,
         "input_hashes":{n:sha(path/n) for n in ("summary.txt","birth_moments.csv","sampled_avalanches.csv")}}
    return mom,res

def read_wave(p,labels):
    with p.open() as f:
        need(f.readline().strip().split(",")==["time_center_ns"]+labels,
             "waveform physical channel order changed")
    w=np.loadtxt(p,delimiter=",",skiprows=1,ndmin=2)
    need(w.shape==(700,1+len(labels)) and np.isfinite(w).all()
         and np.allclose(w[:,0],np.arange(700)*10+5,rtol=0,atol=1e-8),
         "invalid waveform/time grid")
    return w[:,1:]

def metrics(w,offsets):
    n=len(offsets);result={}
    for p,start in (("U",0),("V",n)):
        x=w[:,start:start+n]
        times={}
        for t in (100,500,7000):
            q=x[:t//10].sum(axis=0)*10
            aq=np.abs(q);den=aq.sum()
            times[str(t)]={"signed_charge_fC":float(q.sum()),"absolute_channel_charge_fC":float(den),
                           "leading_strip":p+"_"+str(offsets[int(aq.argmax())]) if den else None,
                           "abs_charge_centroid_strip":float(np.dot(offsets,aq)/den) if den else None,
                           "per_strip_signed_charge_fC":q.tolist()}
        result[p]=times
    return result

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=("check","run"))
    p.add_argument("--tag",default="v1")
    p.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    p.add_argument("--source",type=Path)
    p.add_argument("--half-strips",type=int,default=5,choices=range(1,6))
    a=p.parse_args()
    need(a.tag.startswith("v") and a.tag[1:].isdigit(),"invalid output tag")
    root=a.root.resolve()
    src=(a.source or root/"k2a_hadron_angle_pilot_v1").resolve()
    out=root/("k2a_hadron_angle_response_"+a.tag)
    need(not out.exists(),"no overwrite "+str(out))
    kernel=root/"k2a_v2b_green_kernel_v2/kernel"
    regression=kernel.parent/"kernel_regression/kernel_overlap.json"
    solver=Path(__file__).resolve().parent.parent/"spatial-ablation/s_kernel.py"
    meta=json.loads((kernel/"kernel.json").read_text());ax=meta["green_axes"]
    need(json.loads(regression.read_text())["status"]=="PASS_NUMERICAL_OVERLAP",
         "kernel overlap not passed")
    need(ax["wires"]==list(range(-3,4)) and len(ax["r_um"])==23
         and close(ax["pitch_mm"],1.7) and close(ax["stereo_tan"],.1)
         and close(ax["dD_mm"]*ax["d_sub"],1.7)
         and np.allclose(np.diff(ax["D_mm"]),ax["dD_mm"],rtol=0,atol=1e-8),
         "unexpected frozen kernel axes")
    for f in (solver,kernel/"K.npy",kernel/"KPHI0.npy"):
        need(f.is_file(),"missing "+str(f))
    prepared={}
    for c in CASES:
        m,res=source_case(src/c,ax,a.half_strips);prepared[c]=(m,res)
        print(c,res["status"],"wires",res["active_wires"],"r_eff",res["r_eff_range_um"],
              "D",res["D_range_mm"],"D bad strips",list(res["D_unsupported_strips"]),
              "bad clouds",len(res["cloud_domain_failures"]),flush=True)
    if a.mode=="check":
        print("CHECK ONLY; no output or waveform calculation")
        return
    out.mkdir()
    offsets=list(range(-a.half_strips,a.half_strips+1))
    labels=[p+"_"+str(j) for p in ("U","V") for j in offsets]
    ref=out/"local_channel_header.csv"
    ref.write_text("time_center_ns,"+",".join(labels)+"\n")
    report={"scope":"K2A only, weighted source; local zero-phase strips; no independent S0",
            "frame":{"base_U":0,"base_V":0,"D_U":"w_mean_mm","D_V":"w_mean_mm",
                     "pitch_mm":1.7,"stereo_tan":.1,"labels":labels},
            "kernel":str(kernel),"kernel_metadata_sha256":sha(kernel/"kernel.json"),
            "kernel_overlap_sha256":sha(regression),"solver_sha256":sha(solver),"cases":{}}
    def save():
        (out/"summary.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    for name,(mom,res) in prepared.items():
        d=out/name;d.mkdir()
        report["cases"][name]=res
        mp=d/"moments.csv"
        with mp.open("w",newline="") as f:
            wr=csv.DictWriter(f,fieldnames=FIELDS);wr.writeheader();wr.writerows(mom)
        if res["status"]=="READY":
            cmd=[sys.executable,str(solver),"apply",str(kernel),str(mp),str(ref),
                 str(d),"--model","K2A","--repeat","1","--window-ns","7000"]
            try:
                with (d/"run.log").open("w") as f:
                    subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True)
                w=read_wave(d/"K2Akern/replay/waveforms.csv",labels)
                prompt=read_wave(d/"K2Akern/prompt/prompt_waveforms.csv",labels)
                res["ion_metrics"]=metrics(w,offsets)
                res["prompt_kernel_metrics"]=metrics(prompt,offsets)
                res["status"]="K2A_COMPUTED"
            except Exception as e:
                res["status"]="K2A_FAILED";res["error"]=str(e)
        print(name,res["status"],flush=True)
        save()
    lines=["# Inclined charged-particle K2A-v2b response","",
           "Weighted microscopic sources; local strip indices; unshaped ion currents.",
           "No independent S0 comparison, no physical accuracy claim.","",
           "| Case | Status | Active anodes | Birth Q (fC) | r_eff range (um) | U Q100 (fC) | V Q100 (fC) | Leading U/V (100ns) |",
           "|---|---|---|---:|---|---:|---:|---|"]
    for name,res in report["cases"].items():
        m=res.get("ion_metrics")
        vals=(f"{m['U']['100']['signed_charge_fC']:.6g} | {m['V']['100']['signed_charge_fC']:.6g} | "
              f"{m['U']['100']['leading_strip']}/{m['V']['100']['leading_strip']}" if m else "UNKNOWN | UNKNOWN | UNKNOWN")
        lines.append(f"| {name} | {res['status']} | {res['active_wires']} | {res['total_birth_charge_fC']:.6g} | "
                     f"{res['r_eff_range_um'][0]:.4g}--{res['r_eff_range_um'][1]:.4g} | {vals} |")
    lines+=["","All requested channels outside domain are UNKNOWN, not zero.",
            "Prompt kernel component saved separately; not a complete microscopic electron waveform.",
            "Full per-strip charge, centroids and domain failures: summary.json."]
    report["status"]="ALL_K2A_COMPUTED" if all(x["status"]=="K2A_COMPUTED" for x in report["cases"].values()) else "PARTIAL_OR_BLOCKED"
    save()
    (out/"summary.md").write_text("\n".join(lines)+"\n")
    print((out/"summary.md").read_text())
    need(report["status"]=="ALL_K2A_COMPUTED","one or more cases blocked or failed; see summary")

if __name__=="__main__":
    main()
