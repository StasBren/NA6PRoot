#!/usr/bin/env python3
"""Independent S0 real-ion recovery from a safe, *physical* strip translation.

PLAN validates frozen S0 phase-audit candidates against original cloud moments,
new K2A kernel D domain, and physical strip channel identities. No ion work.

REFRAME writes a new source EXPORT whose readout origins and D coordinates
have been translated by the SAME integer number of physical strip pitches.
It does NOT alter time, spatial ion path, ion charge, mobility, potential LUT,
or the immutable frozen replay source. For each physical strip j:

old physical weighting request = D_old - pitch * (j - original_base)
new weighting request          = D_new - pitch * (j - new_base)
where new_base = original_base+shift, D_new = D_old-pitch*shift.

The old frozen replay, run unchanged with offsets [-5..5], will therefore
compute exactly those physical strips selected in the new readout origin,
without phase clipping or potential extrapolation. The user must still
compare against K2A on the SAME absolute physical strip identities. The
result may cover only a physically named ROI, not all 11 old K2A strips.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import shutil
import sys
import numpy as np


def fail(ok,message):
    if not ok: raise RuntimeError(message)


def sha(p):
    h=hashlib.sha256()
    with Path(p).open("rb") as f:
        for b in iter(lambda:f.read(1<<20),b""):
            h.update(b)
    return h.hexdigest()


def get_rows(path):
    with path.open(newline="") as f:
        rows=list(csv.DictReader(f))
    fail(bool(rows),"Empty CSV "+str(path))
    return rows


def make_plan(a):
    fail(not a.out.exists(),"Nonoverwriting plan already exists: "+str(a.out))
    audit=json.loads(a.phase.read_text())
    fail(audit["physical_ion_rows"]>0 and abs(audit["phase_limit_mm"]-12.)<1e-8,
         "Invalid frozen phase audit")
    safe=audit["safe_11_strip_candidates"]
    match=[x for x in safe if x["shift_U"]==a.shift_u and x["shift_V"]==a.shift_v]
    fail(len(match)==1,"Requested ±5-strip translation did NOT pass exact full-ion phase and landing tests")
    sx,sy=a.shift_u,a.shift_v
    mom=get_rows(a.moments)
    meta=json.loads((a.kernel/"kernel.json").read_text())
    ax=meta["green_axes"]
    D=np.asarray(ax["D_mm"],dtype=float)
    dD=float(ax["dD_mm"]);sub=int(ax["d_sub"])
    fail(len(D)>=3 and np.allclose(np.diff(D),dD,rtol=0,atol=1e-8)
         and sub>0 and abs(dD*sub-1.7)<1e-8,
         "Wrong D axis or strip pitch in seven-wire kernel")
    base={"U":int(mom[0]["base_U"]),"V":int(mom[0]["base_V"])}
    fail(base==audit["original_base_strips"],
         "Archived cloud physical strip origin is inconsistent with frozen ion-path audit")
    shifts={"U":sx,"V":sy}
    physical={}
    overlap={}
    outside={}
    D_bad={}
    for side in ("U","V"):
        b=base[side];s=shifts[side]
        physical[side]=[b+i+s for i in range(-5,6)]
        old=[b+i for i in range(-5,6)]
        overlap[side]=sorted(set(physical[side]) & set(old))
        outside[side]={
            "S0_only_physical_strips":sorted(set(physical[side])-set(old)),
            "K2A_only_physical_strips":sorted(set(old)-set(physical[side]))
        }
        # The seven-wire K2A is already defined on the ORIGINAL centered
        # physical strip set. Before heavy S0 replay, verify that it can
        # evaluate every common channel with no D extrapolation.
        bad=[]
        for row in mom:
            cloudD=float(row["D_"+side+"_mm"])
            x=(cloudD-D[0])/dD
            jd=math.floor(x)
            for physical_j in overlap[side]:
                offset=physical_j-b
                corner=jd-sub*offset
                if corner<0 or corner+1>=len(D):
                    bad.append({"primary":int(row["primary"]),
                                "collecting_wire":int(row["wire"]),
                                "physical_strip":physical_j,
                                "K2A_D_corner":corner,
                                "K2A_D_axis_nodes":len(D)})
                    if len(bad)>10:break
            if len(bad)>10:break
        D_bad[side]=bad
    fail(not any(D_bad.values()),
         "New kernel cannot represent common S0/K2A physical strip ROI: "+repr(D_bad))
    fail(all(len(overlap[x])>=7 for x in ("U","V")),
         "Physical strip ROI too narrow for defensible S0/K2A validation")
    export=a.export
    fail((export/"complete.txt").is_file() and (export/"ions.csv").is_file()
         and (export/"vertices.f64").is_file(),
         "Prior expensive true-ion exporter not intact")
    with (export/"ions.csv").open(newline="") as f:
        reader=csv.DictReader(f);source_fields=reader.fieldnames
        first=next(reader)
    fail(first["upper_index"]==str(base["U"]) and
         first["lower_index"]==str(base["V"]),
         "True-ion source strip origins disagree with cloud moments")
    plan={
        "status":"S0_REFERENCE_FRAME_SAFE; K2A_PHYSICAL_ROI_CHECKED; NO_NEW_PHYSICS_RUN",
        "reference":"immutable S0 2100V ion trajectories, exact frozen LUT and replay",
        "source_export":str(export.resolve()),
        "source_complete_sha256":sha(export/"complete.txt"),
        "source_ions_sha256":sha(export/"ions.csv"),
        "source_vertices_sha256":sha(export/"vertices.f64"),
        "source_moments":str(a.moments.resolve()),
        "source_moments_sha256":sha(a.moments),
        "source_phase_report":str(a.phase.resolve()),
        "source_phase_report_sha256":sha(a.phase),
        "source_seven_wire_kernel":str(a.kernel.resolve()),
        "source_kernel_meta_sha256":sha(a.kernel/"kernel.json"),
        "source_strip_base":base,"new_strip_base":{"U":base["U"]+sx,"V":base["V"]+sy},
        "shift":{"U":sx,"V":sy},
        "pitch_mm":1.7,"half_strips":5,
        "S0_physical_11_strip_labels":{p:[f"{p}_{x}" for x in physical[p]] for p in ("U","V")},
        "K2A_original_11_strip_labels":{p:[f"{p}_{base[p]+i}" for i in range(-5,6)]
                                         for p in ("U","V")},
        "shared_roi_labels":{p:[f"{p}_{x}" for x in overlap[p]] for p in ("U","V")},
        "shared_roi_counts":{p:len(overlap[p]) for p in ("U","V")},
        "noncommon_physical_channels":outside,
        "K2A_ROI_outside_precomputed_D_axis":D_bad,
        "S0_phase_margin_mm":{"U":12-match[0]["max_phase_U"],
                              "V":12-match[0]["max_phase_V"]},
        "scope_warning":"Only shared physical strip ROI can be compared with existing 11-channel K2A. S0-only and K2A-only edges are NOT compared and require explicit signal fraction reporting."
    }
    a.out.mkdir(parents=True)
    (a.out/"plan.json").write_text(json.dumps(plan,indent=2,allow_nan=False)+"\n")
    lines=["# Exact safe frozen S0 physical strip-frame translation — PLAN ONLY","",
           f"Shift U={sx:+d} strips, V={sy:+d} strips; 11 physical strips per side.",
           f"Remaining phase safety margin: U {plan['S0_phase_margin_mm']['U']:.7g} mm, V {plan['S0_phase_margin_mm']['V']:.7g} mm.",
           "All full-ion original cathode-landing strips are included (source audit).",
           "",
           "| Plane | Shared physical strips | S0-only edges | K2A-only edges |",
           "|---|---:|---|---|"]
    for p in ("U","V"):
        lines.append(f"| {p} | {len(overlap[p])}/11 | "+
                     repr(outside[p]["S0_only_physical_strips"])+" | "+
                     repr(outside[p]["K2A_only_physical_strips"])+" |")
    lines+=["","The original seven-wire kernel D domain covers every shared physical strip.",
            "**This is an explicitly ROI-limited future S0 comparison, NOT an 11-strip waveform closure.**",
            "Each excluded edge's S0/K2A signal must be quantified separately after waveforms exist.",
            "No frozen physics input, original export or numerical LUT was modified."]
    (a.out/"plan.md").write_text("\n".join(lines)+"\n")
    print("PASS read-only S0 phase-safe physical-frame and K2A ROI preflight")
    print((a.out/"plan.md").read_text())


def reframe(a):
    fail(not a.out.exists(),"Nonoverwriting S0 frame exists: "+str(a.out))
    plan=json.loads(a.plan.read_text())
    source=Path(plan["source_export"]) if a.export is None else a.export
    fail(sha(source/"complete.txt")==plan["source_complete_sha256"] and
         sha(source/"ions.csv")==plan["source_ions_sha256"] and
         sha(source/"vertices.f64")==plan["source_vertices_sha256"],
         "Original true-ion export changed since the read-only phase plan")
    fail(sha(plan["source_moments"])==plan["source_moments_sha256"] and
         sha(plan["source_phase_report"])==plan["source_phase_report_sha256"] and
         sha(Path(plan["source_seven_wire_kernel"])/"kernel.json")==plan["source_kernel_meta_sha256"],
         "Original moments / audit / new kernel changed")
    rows=get_rows(source/"ions.csv")
    seal=dict(x.split("=",1) for x in (source/"complete.txt").read_text().splitlines() if "=" in x)
    count=int(seal["vertices"])
    fail(len(rows)==int(seal["rows"]) and
         (source/"vertices.f64").stat().st_size==count*40,
         "Original true-ion census invalid")
    shifts=plan["shift"];old=plan["source_strip_base"];new=plan["new_strip_base"]
    for p in ("U","V"):
        fail(new[p]==old[p]+shifts[p],"Physical strip indices not invariant")
    for row in rows:
        fail(int(row["upper_index"])==old["U"] and
             int(row["lower_index"])==old["V"],
             "Original ion row unexpectedly changed its physical strip origin")
    a.out.mkdir(parents=True)
    shutil.copy2(source/"complete.txt",a.out/"complete.txt")
    with (source/"ions.csv").open(newline="") as inp, (a.out/"ions.csv").open("w",newline="") as outf:
        reader=csv.DictReader(inp)
        writer=csv.DictWriter(outf,fieldnames=reader.fieldnames)
        writer.writeheader()
        for row in reader:
            row["upper_index"]=str(new["U"])
            row["lower_index"]=str(new["V"])
            writer.writerow(row)
    arr=np.memmap(source/"vertices.f64",dtype="<f8",mode="r",shape=(count,5))
    with (a.out/"vertices.f64").open("wb") as outf:
        for start in range(0,count,100000):
            chunk=np.array(arr[start:min(count,start+100000)],copy=True)
            chunk[:,3]-=plan["pitch_mm"]*shifts["U"]
            chunk[:,4]-=plan["pitch_mm"]*shifts["V"]
            outf.write(chunk.tobytes(order="C"))
    fail((a.out/"vertices.f64").stat().st_size==count*40,
         "Translated readout frame truncated")
    V=np.memmap(a.out/"vertices.f64",dtype="<f8",mode="r",shape=(count,5))
    fail(np.array_equal(arr[:,0:3],V[:,0:3]),
         "Immutable ion position/timing unexpectedly changed")
    for p,col in (("U",3),("V",4)):
        err=float(np.max(np.abs(V[:,col]-(arr[:,col]-
                                plan["pitch_mm"]*shifts[p]))))
        fail(err<=1e-12,"Translated physical readout D not exactly consistent")
    provenance={
        "status":"FROZEN S0 ION KINEMATICS_UNCHANGED; ONLY ABSOLUTE PHYSICAL STRIP REFERENCE MOVED",
        "original_export":str(source.resolve()),
        "original_source_ions_sha256":sha(source/"ions.csv"),
        "original_source_vertices_sha256":sha(source/"vertices.f64"),
        "all_ion_xy_t_unchanged":True,"all_ion_weights_unchanged":True,
        "all_ion_collected_cathode_positions_unchanged":True,
        "new_frame":new,"shifts":shifts,
        "equation":"new(D)-pitch*offset = old(D)-pitch*(offset+shift)",
        "ion_rows":len(rows),"vertices":count,
        "new_ions_sha256":sha(a.out/"ions.csv"),
        "new_vertices_sha256":sha(a.out/"vertices.f64"),
        "phase_safe_original_full_ion_paths":True,
        "note":"This is the same physical ion transport, using an exactly translated strip-label coordinate origin."}
    (a.out/"frame_provenance.json").write_text(json.dumps(provenance,indent=2)+"\n")
    print("PASS exact no-clipping physical readout frame translation;",
          len(rows),"ion paths,",count,"original trajectory vertices preserved")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="mode",required=True)
    x=sub.add_parser("plan")
    x.add_argument("--phase",type=Path,required=True)
    x.add_argument("--moments",type=Path,required=True)
    x.add_argument("--kernel",type=Path,required=True)
    x.add_argument("--export",type=Path,required=True)
    x.add_argument("--shift-u",type=int,required=True)
    x.add_argument("--shift-v",type=int,required=True)
    x.add_argument("--out",type=Path,required=True)
    y=sub.add_parser("reframe")
    y.add_argument("--plan",type=Path,required=True)
    y.add_argument("--export",type=Path)
    y.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    if a.mode=="plan":make_plan(a)
    else:reframe(a)


if __name__=="__main__":
    try:main()
    except Exception as err:
        print("K2A-v2b S0 physical frame ERROR:",err,file=sys.stderr)
        sys.exit(2)
