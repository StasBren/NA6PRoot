#!/usr/bin/env python3
"""Read-only K2A-v2b Green-grid plan from actual 977/10k cloud moments.

Preserves EVERY original radial node and original D, theta and tau axes,
adds physical collecting wires -3..+3, and extends the radius nodes
only where observed r_eff or selected S0 per-ion starts demand it.
Nothing is generated (no Green paths), no original kernel is changed.
Fail closed on unsupported >1mm radial domain and incompatible axes.
"""
from __future__ import annotations
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import sys

def demand(b,msg):
    if not b: raise RuntimeError(msg)

def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for block in iter(lambda:f.read(1048576), b""): h.update(block)
    return h.hexdigest()

def ids(path,field,n,prefix):
    with path.open(newline="") as f: rows=list(csv.DictReader(f))
    values=[r[field] for r in rows]
    demand(len(values)==n and len(set(values))==n, "source event census mismatch: "+str(path))
    demand(all(q.startswith(prefix) and q[len(prefix):].isdigit() for q in values),
           "unrecognized nonsealed source event ID")
    return values

def inspect(root, names, suffix, summary):
    for name in names:
        p=root/(name+suffix)
        demand(p.is_file(), "Missing specified prior moments "+str(p))
        with p.open(newline="") as f:
            reader=csv.DictReader(f)
            demand({"N_fC","r_eff_um","wire"}.issubset(reader.fieldnames or []),
                   "Unexpected cloud moments schema: "+str(p))
            for row in reader:
                q=float(row["N_fC"]);radius=float(row["r_eff_um"]);wire=int(row["wire"])
                demand(math.isfinite(q) and q>0 and math.isfinite(radius) and radius>15.0,
                       "Invalid cloud ion birth: "+str(p))
                demand(abs(wire)<=3, "Collecting wire outside generator legal [-3,3]: "+str(p))
                summary["records"]+=1;summary["Q_fC"]+=q
                summary["min_r_um"]=min(summary["min_r_um"],radius)
                summary["max_r_um"]=max(summary["max_r_um"],radius)
                summary["wires"][str(wire)]=summary["wires"].get(str(wire),0)+1

def stats():
    return {"records":0,"Q_fC":0.0,"min_r_um":math.inf,"max_r_um":0.0,"wires":{}}

def s0_full_ion_bound(run):
    # Optional: use actual T1 per-ion birth points, not cloud r_eff,
    # whenever prepared nonsealed S0 development exports are available.
    try: import numpy as np
    except ImportError as e: raise RuntimeError("numpy required for --s0-run") from e
    results=[]
    for d in sorted(run.glob("muon_*/T1_export")):
        sealed=d/"complete.txt"
        ionfile=d/"ions.csv";vertices=d/"vertices.f64"
        if not all(p.is_file() for p in (sealed,ionfile,vertices)):continue
        kv=dict(x.split("=",1) for x in sealed.read_text().split() if "=" in x)
        with ionfile.open(newline="") as f: ions=list(csv.DictReader(f))
        n=int(kv["vertices"]);demand(vertices.stat().st_size==40*n,
                                    "S0 full ion path size mismatch "+str(d))
        V=np.memmap(vertices,mode="r",dtype="<f8",shape=(n,5))
        ix=np.array([int(r["first_vertex"]) for r in ions],dtype=int)
        demand(len(ix)>0 and ix.max()<n, "bad S0 ion vertex indexing "+str(d))
        p=np.asarray(V[ix,1:3],dtype=float)
        k=np.rint(p[:,0]/3.0)
        radius=1000.0*np.hypot(p[:,0]-3*k,p[:,1])
        demand(np.all(np.isfinite(radius)) and np.all(radius>15.),
               "S0 ions on wire or nonfinite "+str(d))
        results.append({"development_muon":d.parent.name,"ions":len(radius),
                        "r_min_um":float(radius.min()),
                        "r_max_um":float(radius.max()),
                        "wire_min":int(k.min()),"wire_max":int(k.max())})
    return results

def extend_original_radius_nodes(oldr,rlo,rhi):
    """Keep every frozen r node exactly, append physical domain coverage."""
    demand(len(oldr)>=3 and 15.<oldr[0]<oldr[-1] and rlo>15.,
           "Bad source/reference radius nodes")
    demand(rhi<995.,"Source exceeds 995 um; physical generator cannot cover it")
    demand(all(x<y for x,y in zip(oldr,oldr[1:])),
           "Frozen radius axis must be strictly increasing")
    below=[];above=[]
    if rlo<oldr[0]:
        newlo=rlo-min(0.005*rlo,0.5*(rlo-15.))
        demand(15.<newlo<rlo,"Cannot safely extend near-wire radius")
        below=[newlo]
    if rhi>oldr[-1]:
        target=1.005*rhi
        ratio=max(1.05,min(1.25,oldr[-1]/oldr[-2]))
        v=oldr[-1]
        while v<target:
            v=min(v*ratio,target)
            above.append(v)
            demand(len(above)<=24,
                   "Too many radial nodes: use targeted physics phase-space study")
    result=below+list(oldr)+above
    demand(all(x<y for x,y in zip(result,result[1:])),
           "Extended radial axis not strictly increasing")
    return result,below,above


def plan(a):
    demand(not a.out.exists(),"Refusing to overwrite "+str(a.out))
    meta=json.loads((a.kernel/"kernel.json").read_text())
    ax=meta["green_axes"];oldw=list(map(int,ax["wires"]))
    oldr=list(map(float,ax["r_um"]))
    demand(oldw==[-1,0,1],"Reference kernel must have frozen wire axis [-1,0,1]")
    demand(len(oldr)>2 and min(oldr)>15 and max(oldr)<1000,
           "Reference radius grid invalid")
    demand(all(x<y for x,y in zip(oldr,oldr[1:])),
           "Reference radii not strictly increasing")
    half=5
    demand(int(ax["d_sub"])==10 and abs(ax["pitch_mm"]-1.7)<1e-10,
           "Unexpected frozen strip grid")
    demand(len(ax["theta_deg"])==72,"Expected frozen 72 angular nodes")
    demand(len(ax["tau_ns"])==200,"Expected frozen 200 tau nodes")
    oldD=list(map(float,ax["D_mm"]))
    demand(len(oldD)>10 and oldD[0]<0<oldD[-1] and
           abs(oldD[0]+oldD[-1])<1e-8,"Unexpected reference D table")
    m=stats();f=stats()
    inspect(a.extract,ids(a.mip_events,"event",977,"muon_"),".moments.csv",m)
    inspect(a.fast_moments,ids(a.fast_events,"id",10000,"fast_"),".moments.csv",f)
    refs=s0_full_ion_bound(a.s0_run) if a.s0_run else []
    rlo=min([m["min_r_um"],f["min_r_um"]]+[x["r_min_um"] for x in refs])
    rhi=max([m["max_r_um"],f["max_r_um"]]+[x["r_max_um"] for x in refs])
    demand(rlo>15.,"Too-close-to-wire physical sample")
    demand(rhi<995.,"Source exceeds 995 um radius; current P3 generator cannot create this grid")
    wires=list(range(-3,4))
    rad, extrasbelow, extrasabove = extend_original_radius_nodes(oldr,rlo,rhi)
    # D stays frozen. A wider collecting-wire table changes transverse
    # paths, NOT the longitudinal strip-coordinate range.
    dD=float(ax["dD_mm"])
    dmax=float(oldD[-1])+0.1*dD
    expected_nd=int(math.floor(dmax/dD))
    demand(2*expected_nd+1==len(oldD),"Cannot reproduce original longitudinal D axis")
    maxu=9.+rad[-1]/1000.0+1.0 # conservative +1mm trajectory excursion estimate
    estimated_phase=abs(oldD[-1])+float(ax["stereo_tan"])*maxu
    if estimated_phase>=12.0:
        raise RuntimeError("Conservative phase-domain preflight fails; do not use old D grid with new wires")
    nw,nr,nt,nD,ntau=len(wires),len(rad),72,len(oldD),len(ax["tau_ns"])
    green=2*nw*nr*nt*nD*ntau*4
    kern=7*2*nw*nr*nD*ntau*4
    prompt=7*2*nw*nr*nD*8
    result={
      "scope":"PRELIMINARY 7-wire v2b grid PLAN ONLY; no Green paths or S0 physics validated",
      "original_kernel":str(a.kernel.resolve()),
      "original_kernel_json_sha256":sha(a.kernel/"kernel.json"),
      "source_sha256":{"mip":sha(a.mip_events),"fast":sha(a.fast_events)},
      "sources":{"microscopic":m,"fast_10k":f,"existing_S0_full_ion_bounds":refs},
      "grid":{"wires":wires,"r_um":rad,"old_r_um":oldr,
              "new_radii_below":extrasbelow,"new_radii_above":extrasabove,
              "n_theta":nt,"D_max_mm":dmax,"D_nodes":nD,"d_sub":10,
              "n_tau":ntau,"tau_max_ns":max(ax["tau_ns"])},
      "estimated":{"Green_G_GiB":green/2**30,
                   "harmonic_K_GiB":kern/2**30,
                   "harmonic_PHI0_GiB":prompt/2**30,
                   "total_G_plus_K_PHI0_GiB":(green+kern+prompt)/2**30,
                   "Green_ion_path_count":nw*nr*nt},
      "warning":"Full 7-wire Green/RKF generation can require substantial CPU/RAM/disk. "
                 "The old 9-wire local field is not an infinite detector. "
                 "K2A-v2b is NOT validated until S0 Green closure and waveform comparisons pass."
    }
    a.out.mkdir(parents=True)
    (a.out/"grid_plan.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    with (a.out/"radii.txt").open("w") as fp:
        fp.write(",".join(repr(z) for z in rad)+"\n")
    (a.out/"wires.txt").write_text(",".join(map(str,wires))+"\n")
    lines=["# K2A-v2b 7-wire kernel planning — NO PHYSICS RUN",
           "",f"Original K2A wires: {oldw}. Proposed: {wires}.",
           f"Original grid: {len(oldr)} radii; proposal: {len(rad)} radii.",
           f"Microscopic maximum r_eff: {m['max_r_um']:.6g} um.",
           f"Fast model maximum r_eff: {f['max_r_um']:.6g} um.",
           f"Actual prepared S0 development sources: {len(refs)} (FULL per-ion radius bounds).",
           f"Green ion trajectory starts: {nw*nr*nt:,}.",
           f"Estimated G + harmonic K + PHI0 disk: {(green+kern+prompt)/2**30:.3g} GiB.",
           f"Frozen longitudinal D axis retained: {nD} nodes, max |D|={oldD[-1]:.4g} mm.",
           "", "No model approval: perform Green-to-S0 closure and K2A-to-S0 waveform tests.",
           "A larger file does not imply a valid field near the outer wires."]
    (a.out/"grid_plan.md").write_text("\n".join(lines)+"\n")
    print("PASS read-only 7-wire K2A-v2b grid planning")
    print("\n".join(lines))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--kernel",type=Path,required=True)
    p.add_argument("--mip-events",type=Path,required=True)
    p.add_argument("--extract",type=Path,required=True)
    p.add_argument("--fast-events",type=Path,required=True)
    p.add_argument("--fast-moments",type=Path,required=True)
    p.add_argument("--s0-run",type=Path,default=None)
    p.add_argument("--out",type=Path,required=True)
    plan(p.parse_args())

if __name__=="__main__":
    try:main()
    except Exception as ex:
        print("K2A-V2B PLAN ERROR:",ex,file=sys.stderr)
        sys.exit(2)
