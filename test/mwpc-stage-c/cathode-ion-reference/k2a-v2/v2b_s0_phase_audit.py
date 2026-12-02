#!/usr/bin/env python3
"""Exact read-only frozen S0 ion-path / weighting LUT strip-phase audit.

Frozen WeightingLUT.upper uses a strip phase eta with declared range ±12 mm.
For physical strip offset (shift + o), pitch P, transverse ion position u:
 U: eta = D_U - P * (shift_U + o) - A * u
 V: eta = D_V - P * (shift_V + o) + A * u.
The maximum absolute eta over a continuous linearly interpolated ion path
occurs at one of its u extrema. Auditing those extrema is equivalent to
testing every interpolation point, without computing billions of phi queries.

A uniform integer shift is an exact relabeling ONLY if both strip names and
the frozen readout D coordinate are translated by the same integer pitch.
This script NEVER modifies physical data, drops channels or applies shifts.
It reports whether candidate complete fixed strip windows cover the full LUT
phase and each ion's actual cathode landing strip.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import sys

import numpy as np


def need(ok, msg):
    if not ok:
        raise RuntimeError(msg)


def audit(export, lut_file, output, max_shift):
    need(not output.exists(), "Output exists: "+str(output))
    with np.load(lut_file, allow_pickle=False) as z:
        meta = json.loads(z["meta"].item())
    pitch = float(meta["strip_mm"])
    A = float(meta["stereo_tan"])
    phase = float(meta["phase_max_mm"])
    need(meta["model"] == "P3_9wire_infinite_plates_ideal_contiguous_strips"
         and abs(pitch-1.7)<1e-9 and abs(A-.1)<1e-9 and abs(phase-12.)<1e-9,
         "Unexpected frozen LUT parameters or model")
    seal = dict(line.split("=",1) for line in
                (export/"complete.txt").read_text().splitlines() if "=" in line)
    with (export/"ions.csv").open(newline="") as f:
        rows=list(csv.DictReader(f))
    n=len(rows)
    nv=int(seal["vertices"])
    need(n>0 and n==int(seal["rows"]), "Wrong true-ion source census")
    need((export/"vertices.f64").stat().st_size == 40*nv,
         "Truncated original frozen ion vertices")
    V=np.memmap(export/"vertices.f64",mode="r",dtype="<f8",shape=(nv,5))
    first=np.array([int(r["first_vertex"]) for r in rows],dtype=np.int64)
    count=np.array([int(r["vertices"]) for r in rows],dtype=np.int64)
    need(first[0]==0 and np.all(first[1:]==first[:-1]+count[:-1])
         and np.all(count>=2) and first[-1]+count[-1]==nv,
         "Not continuous complete frozen ion paths")
    baseU=int(rows[0]["upper_index"])
    baseV=int(rows[0]["lower_index"])
    Q=np.empty(n,float)
    wire=np.empty(n,int)
    umin=np.empty(n,float);umax=np.empty(n,float)
    DU=np.empty(n,float);DV=np.empty(n,float)
    landing=np.empty(n,int);upperlanding=np.empty(n,bool)
    for i,(row,start,length) in enumerate(zip(rows,first,count)):
        need(int(row["upper_index"])==baseU and
             int(row["lower_index"])==baseV,
             "Readout strip bases not constant across event")
        path=V[start:start+length]
        need(np.all(np.isfinite(path)) and
             abs(float(path[0,0])-float(row["birth_ns"]))<1e-7 and
             abs(abs(float(path[-1,2]))-3.)<1e-10 and
             np.max(np.abs(path[:,3:5]-path[0,3:5]))<1e-7,
             "Invalid frozen S0 physical trajectory at row "+str(i))
        Q[i]=float(row["weight"])
        wire[i]=int(np.rint(path[0,1]/3.))
        umin[i]=float(path[:,1].min())
        umax[i]=float(path[:,1].max())
        DU[i]=float(path[0,3]);DV[i]=float(path[0,4])
        upperlanding[i]=bool(path[-1,2]>0)
        eta=(DU[i]-A*path[-1,1]) if upperlanding[i] else (DV[i]+A*path[-1,1])
        index=int(math.floor(eta/pitch+0.5))
        need(abs(abs(eta-index*pitch)-pitch/2)>1e-7,
             "Frozen true-ion landing exactly at strip boundary")
        landing[i]=index
    need(np.isfinite(Q).all() and (Q>0).all() and
         np.isclose(Q.sum(),int(seal["exact_ions"]),rtol=1e-9,atol=1e-6),
         "Invalid original true-ion charge census")
    qtot=float(Q.sum())
    bounds={"U":(DU-A*umax,DU-A*umin),
            "V":(DV+A*umin,DV+A*umax)}
    per={}
    for half in (5,4,3,2):
        for side in ("U","V"):
            lo,hi=bounds[side]
            for sh in range(-max_shift,max_shift+1):
                offs=np.arange(-half+sh,half+sh+1,dtype=float)
                mag=np.maximum(np.abs(lo[:,None]-pitch*offs[None,:]),
                               np.abs(hi[:,None]-pitch*offs[None,:]))
                failed=mag>phase+1e-10
                bad=np.any(failed,axis=1)
                ix=int(np.argmax(np.max(mag,axis=1)))
                per[(half,side,sh)]={
                    "plane":side,"shift_strips":sh,
                    "max_required_abs_phase_mm":float(mag.max()),
                    "phase_pass":not bool(bad.any()),
                    "invalid_ion_rows":int(bad.sum()),
                    "invalid_weight_fraction":float(Q[bad].sum()/qtot),
                    "invalid_physical_strip_offsets":
                         [int(j) for j in offs[np.any(failed,axis=0)]],
                    "worst_ion_row":ix,"worst_birth_wire":int(wire[ix])}
    candidates=[]
    for half in (5,4,3,2):
        for shU in range(-max_shift,max_shift+1):
            for shV in range(-max_shift,max_shift+1):
                a=per[(half,"U",shU)];b=per[(half,"V",shV)]
                missing=np.where(
                    upperlanding,
                    (landing<shU-half)|(landing>shU+half),
                    (landing<shV-half)|(landing>shV+half))
                good=bool(a["phase_pass"] and b["phase_pass"] and not missing.any())
                candidates.append({
                    "half_strips":half,"shift_U":shU,"shift_V":shV,
                    "phase_safe_both":bool(a["phase_pass"] and b["phase_pass"]),
                    "all_actual_landing_strips_included":not bool(missing.any()),
                    "missing_landing_ion_rows":int(missing.sum()),
                    "missing_landing_Q_fraction":float(Q[missing].sum()/qtot),
                    "safe_candidate":good,
                    "U":a,"V":b})
    orig=next(z for z in candidates if z["half_strips"]==5
              and z["shift_U"]==0 and z["shift_V"]==0)
    safe=[{"half_strips":z["half_strips"],"shift_U":z["shift_U"],
           "shift_V":z["shift_V"],
           "max_phase_U":z["U"]["max_required_abs_phase_mm"],
           "max_phase_V":z["V"]["max_required_abs_phase_mm"]}
          for z in candidates if z["safe_candidate"]]
    summary={
        "scope":"Full-ion read-only exact frozen LUT strip-phase support; no physics validation",
        "physical_ion_rows":n,
        "physical_ion_birth_charge_fC":qtot*1.602176634e-4,
        "original_base_strips":{"U":baseU,"V":baseV},
        "phase_limit_mm":phase,"strip_pitch_mm":pitch,"stereo_tan":A,
        "u_range_mm":[float(umin.min()),float(umax.max())],
        "D_U_range_mm":[float(DU.min()),float(DU.max())],
        "D_V_range_mm":[float(DV.min()),float(DV.max())],
        "collecting_wire_birth_indices":sorted(set(int(x) for x in wire)),
        "original_fixed_11_strip_window":orig,
        "all_window_candidates":candidates,
        "safe_candidates":safe,
        "safe_11_strip_candidates":[x for x in safe if x["half_strips"]==5],
        "restrictions":[
            "No original S0 paths, LUT, archives or K2A waveforms modified",
            "Every output strip must remain an absolute physical strip",
            "A safely recentered S0 strip window must also cover the union of K2A output strips before an apples-to-apples waveform test",
            "No clipping or extrapolation of weighting potential is permitted",
            "A safe candidate is only phase-and-landing coverage, NOT physics approval"]
    }
    output.parent.mkdir(parents=True,exist_ok=True)
    output.write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
    ranked=sorted(candidates,key=lambda x:
                  (x["half_strips"]!=5,not x["safe_candidate"],
                   x["U"]["invalid_weight_fraction"]+
                   x["V"]["invalid_weight_fraction"]+
                   x["missing_landing_Q_fraction"],
                   abs(x["shift_U"])+abs(x["shift_V"])))
    md=["# Original S0 ion paths: frozen LUT phase-domain audit","",
        f"**{n}** unchanged individual-ion trajectories.",
        f"Physical phase limit: **|eta| ≤ {phase:g} mm**.",
        "",
        "## Original 11-strip centered reference",
        f"- U max |eta|: {orig['U']['max_required_abs_phase_mm']:.9g} mm; "
        f"{orig['U']['invalid_ion_rows']} failing physical ions; "
        f"Q fraction {orig['U']['invalid_weight_fraction']:.8g}",
        f"- V max |eta|: {orig['V']['max_required_abs_phase_mm']:.9g} mm; "
        f"{orig['V']['invalid_ion_rows']} failing physical ions; "
        f"Q fraction {orig['V']['invalid_weight_fraction']:.8g}",
        "",
        "## Candidate strip-origin choices",
        "",
        "| Half-width | Shift U | Shift V | Phase safe | All ion landing strips included |",
        "|---|---:|---:|---|---|"]
    for x in ranked[:15]:
        md.append(f"| ±{x['half_strips']} | {x['shift_U']} | {x['shift_V']} | "
                  f"{x['phase_safe_both']} | {x['all_actual_landing_strips_included']} |")
    md.extend(["",f"Fully safe ±5 candidates: **{len(summary['safe_11_strip_candidates'])}**",
               f"Fully safe candidates (all half-widths): **{len(safe)}**",
               "","This audits exact phase and cathode-landing coverage only.",
               "Do not rerun the frozen 100 us S0 until the physical strip coverage has been reviewed."])
    output.with_suffix(".md").write_text("\n".join(md)+"\n")
    print("PASS read-only exact full-ion phase diagnostic (NOT S0 physics approval)")
    print((output.with_suffix(".md")).read_text())


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--export",type=Path,required=True)
    ap.add_argument("--lut",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    ap.add_argument("--max-shift",type=int,default=4)
    a=ap.parse_args()
    need(0<=a.max_shift<=10,"Unreasonable strip-origin shift search")
    audit(a.export,a.lut,a.out,a.max_shift)


if __name__=="__main__":
    try:main()
    except Exception as exc:
        print("K2A-v2b FROZEN S0 PHASE AUDIT ERROR:",str(exc),file=sys.stderr)
        sys.exit(2)
