#!/usr/bin/env python3
"""Controlled high-charge / multiwire K2A linearity test; not new S0 physics.

Reuse nonsealed muon_0664 with its already validated 11+11 physical channels.
No cloud positions, times, radii, moments or wire assignments are changed.
Only N_fC is scaled. Wire subsets retain original physical strip frames.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import numpy as np

def require(condition, message):
    if not condition:
        raise RuntimeError(message)

def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()

def read_wave(path):
    with path.open() as f:
        header = f.readline().strip().split(",")
    arr = np.loadtxt(path, delimiter=",", skiprows=1, ndmin=2)
    require(arr.shape == (700, 23), f"unexpected waveform shape {path}: {arr.shape}")
    require(np.isfinite(arr).all(), f"nonfinite waveform {path}")
    require(np.allclose(arr[:, 0], np.arange(700)*10+5, rtol=0, atol=1e-7),
            f"unexpected time grid {path}")
    return header, arr[:, 1:]

def errors(got, expected):
    d = got - expected
    den = np.linalg.norm(expected)
    peak = np.max(np.abs(expected))
    require(den > 0 and peak > 0, "zero reference signal")
    return {"relative_L2": float(np.linalg.norm(d)/den),
            "peak_normalized_max_abs": float(np.max(np.abs(d))/peak)}

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=["check", "run"])
    p.add_argument("--tag", default="v1")
    p.add_argument("--root", type=Path, default=Path.home()/"na6p/primary_lut_2100_runs")
    a = p.parse_args()
    require(a.tag.startswith("v") and a.tag[1:].isdigit(), "invalid version")
    r = a.root.resolve()
    here = Path(__file__).resolve().parent
    solver = here.parent/"spatial-ablation/s_kernel.py"
    kernel = r/"k2a_v2b_green_kernel_v2/kernel"
    regression = kernel.parent/"kernel_regression/kernel_overlap.json"
    mom = r/"extract_20261129T205739Z/events/muon_0664.moments.csv"
    old = r/"k2a_v2b_S0_muon0664_raw_v1/K2Akern_0664_v1/replay/waveforms.csv"
    mip = r/"mip_chain_20261201T175528Z/mip_events.csv"
    out = r/("k2a_charge_multiwire_stress_"+a.tag)
    require(not out.exists(), f"no overwrite: {out}")
    require(json.loads(regression.read_text())["status"]=="PASS_NUMERICAL_OVERLAP",
            "kernel overlap regression not passed")
    meta = json.loads((kernel/"kernel.json").read_text())
    ax = meta["green_axes"]
    require(ax["wires"]==list(range(-3,4)) and len(ax["r_um"])==23,
            "expected frozen 7-wire 23-radius kernel")
    for f in [solver,kernel/"K.npy",kernel/"KPHI0.npy",mom,old,mip]:
        require(f.is_file(), f"missing {f}")
    with mip.open(newline="") as f:
        ids = [x["event"] for x in csv.DictReader(f)]
    require(len(ids)==977 and len(set(ids))==977 and "muon_0664" in ids,
            "expected original nonsealed 977-event manifest")
    with mom.open(newline="") as f:
        reader = csv.DictReader(f)
        fields = reader.fieldnames
        rows = list(reader)
    required = {"primary","wire","N_fC","r_eff_um","t_ns","base_U","base_V",
                "D_U_mm","D_V_mm","C1","S1","C2","S2","A"}
    require(rows and required <= set(fields), "missing cloud fields")
    require(all(np.isfinite(float(x[k])) for x in rows for k in required),
            "nonfinite cloud value")
    require(all(float(x["N_fC"])>=0 and float(x["t_ns"])>=0 for x in rows),
            "negative birth charge or time")
    require(len({(x["primary"],x["wire"]) for x in rows})==len(rows),
            "duplicate primary/wire")
    wires = sorted({int(x["wire"]) for x in rows})
    require(wires==[0,1,2,3], f"unexpected original wires: {wires}")
    header, archived = read_wave(old)
    require(len(header)==23 and all(s.startswith("U_") for s in header[1:12])
            and all(s.startswith("V_") for s in header[12:]),
            "expected archived full 11U+11V frame")
    for plane in ["U","V"]:
        bases = {int(x["base_"+plane]) for x in rows}
        require(len(bases)==1, "inconsistent strip base")
        off = np.array([int(x.split("_")[1])-next(iter(bases))
                        for x in header[1:] if x.startswith(plane+"_")])
        require(len(set(off))==11, "duplicate strips")
        jd = np.floor((np.array([float(x["D_"+plane+"_mm"]) for x in rows])
                       -ax["D_mm"][0])/ax["dD_mm"]).astype(int)
        require((jd-ax["d_sub"]*off.max()).min()>=0 and
                (jd+1-ax["d_sub"]*off.min()).max()<len(ax["D_mm"]),
                "D domain not supported")
    require(all(ax["r_um"][0]<=float(x["r_eff_um"])<=ax["r_um"][-1] for x in rows),
            "radius domain not supported")
    groups = {k:[x for x in rows if int(x["wire"])==k] for k in wires}
    q = {k:sum(float(x["N_fC"]) for x in v) for k,v in groups.items()}
    dominant = max(q,key=q.get)
    print("PASS read-only preflight; source muon_0664, full 11+11 strips")
    print("wire charge fC:",q,"dominant:",dominant,"cloud rows:",len(rows))
    if a.mode=="check":
        return
    out.mkdir()
    inputs = {"moments_sha256":sha(mom),"archived_waveform_sha256":sha(old),
              "solver_sha256":sha(solver),"kernel_metadata_sha256":sha(kernel/"kernel.json"),
              "kernel_overlap_sha256":sha(regression),
              "kernel_arrays":{name:{"path":str(kernel/name),"bytes":(kernel/name).stat().st_size}
                              for name in ("K.npy","KPHI0.npy")},
              "source":str(mom),"kernel":str(kernel),"archived_waveform":str(old)}
    (out/"inputs.json").write_text(json.dumps(inputs,indent=2)+"\n")
    ref = out/"physical_channels.csv"
    ref.write_text(",".join(header)+"\n")
    def solve(name, subset, scale=1):
        d=out/name
        d.mkdir()
        mp=d/"moments.csv"
        with mp.open("w",newline="") as f:
            writer=csv.DictWriter(f,fieldnames=fields)
            writer.writeheader()
            for x in subset:
                x=dict(x)
                if scale!=1:
                    x["N_fC"]=format(float(x["N_fC"])*scale,".17g")
                writer.writerow(x)
        cmd=[sys.executable,str(solver),"apply",str(kernel),str(mp),str(ref),
             str(d),"--model","K2A","--window-ns","7000","--repeat","1"]
        with (d/"run.log").open("w") as f:
            subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True)
        h,w=read_wave(d/"K2Akern/replay/waveforms.csv")
        hp,prompt=read_wave(d/"K2Akern/prompt/prompt_waveforms.csv")
        require(h==header and hp==header,"physical channel order changed")
        print("DONE",name,flush=True)
        return w,prompt
    full=solve("all_wires_x1",rows)
    one={k:solve("wire_"+str(k)+"_x1",groups[k]) for k in wires}
    def total(parts):
        return tuple(sum((x[i] for x in parts),np.zeros_like(full[i])) for i in range(2))
    checks=[]
    def compare(name,got,expected):
        for i,kind in enumerate(("ion_waveform","prompt_kernel_component")):
            if not np.any(expected[i]):
                require(not np.any(got[i]),"nonzero signal for zero reference")
                e={"relative_L2":0.0,"peak_normalized_max_abs":0.0}
            else:
                e=errors(got[i],expected[i])
            checks.append({"test":name,"component":kind,**e})
    checks.append({"test":"archived_full_replay","component":"ion_waveform",
                   **errors(full[0],archived)})
    compare("four_wire_superposition",full,total(list(one.values())))
    for scale in (10,100):
        got=solve("dominant_wire_x"+str(scale),groups[dominant],scale)
        compare("dominant_wire_scaling_x"+str(scale),got,
                tuple(scale*x for x in one[dominant]))
    # One new physical-input mixture: amplify ONLY the dominant wire by 10.
    mixed=solve("four_wires_dominant_x10",
                [{**x,"N_fC":format(float(x["N_fC"])*(10 if int(x["wire"])==dominant else 1),".17g")}
                 for x in rows])
    expected=tuple(full[i]+9*one[dominant][i] for i in range(2))
    compare("four_wires_unequal_charge",mixed,expected)
    def charge100(w):
        return {"U_fC":float(w[:10,:11].sum()*10),
                "V_fC":float(w[:10,11:].sum()*10)}
    tol=1e-9
    passed=all(max(x["relative_L2"],x["peak_normalized_max_abs"])<=tol for x in checks)
    result={"status":"PASS_NUMERICAL_LINEARITY" if passed else "FAIL_NUMERICAL_LINEARITY",
            "tolerance":tol,"wire_charge_fC":q,"dominant_wire":dominant,
            "cloud_rows_per_wire":{k:len(v) for k,v in groups.items()},
            "checks":checks,"Q100_full":charge100(full[0]),
            "Q100_mixed":charge100(mixed[0]),
            "scope":"numerical fixed-cloud scaling and superposition only; not new S0 or angled hadron physics"}
    (out/"summary.json").write_text(json.dumps(result,indent=2)+"\n")
    lines=["# High charge and multiple anodes: controlled K2A smoke",result["status"],
           "",f"Original wire birth charge [fC]: {q}",f"Dominant wire: {dominant}",
           "", "| Test | Component | Relative L2 | Peak-normalized max error |",
           "|---|---|---:|---:|"]
    lines += [f"| {x['test']} | {x['component']} | {x['relative_L2']:.3g} | {x['peak_normalized_max_abs']:.3g} |" for x in checks]
    lines += ["",f"100 ns integrated signed ion charge original: {result['Q100_full']}",
              f"100 ns integrated signed ion charge mixed: {result['Q100_mixed']}",
              "",result["scope"]]
    (out/"summary.md").write_text("\n".join(lines)+"\n")
    print((out/"summary.md").read_text())
    require(passed,"numerical linearity check failed")

if __name__=="__main__":
    main()
