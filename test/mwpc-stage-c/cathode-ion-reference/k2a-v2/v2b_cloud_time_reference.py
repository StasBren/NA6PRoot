#!/usr/bin/env python3
"""Independent S0 cloud-time-aligned RKF paths, from EXISTING ion births.

The ion trajectory in a static field is time-translation invariant. Keep
EVERY frozen exporter ion position and weight, but shift its full trajectory
by t_cloud(mean) - t_birth to match K2A's one effective time per
(primary, collecting-wire) cloud. The cloud effective times/charges come
from the original unmodified 977-archive BirthMoments CSV; the original
microscopic (uncollapsed) time reference is also replayed independently.
This is not a new avalanche or a claim that actual electron arrival times
are known. No original archive or exporter output is changed.
"""
from __future__ import annotations
import argparse
from collections import defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import sys
import numpy as np

EFC=1.602176634e-4
PITCH_MM=3.0

def need(ok,msg):
    if not ok:raise RuntimeError(msg)

def sha(path):
    h=hashlib.sha256()
    with Path(path).open("rb") as f:
        for b in iter(lambda:f.read(1<<22),b""):h.update(b)
    return h.hexdigest()

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--frozen-export",type=Path,required=True)
    p.add_argument("--moments",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    need(not a.out.exists(),"Refusing overwrite: "+str(a.out))
    s=a.frozen_export
    seal=dict(l.split("=",1) for l in (s/"complete.txt").read_text().splitlines() if "=" in l)
    with (s/"ions.csv").open(newline="") as f:
        rd=csv.DictReader(f);head=rd.fieldnames;ions=list(rd)
    expected=["row","primary","weight","birth_ns","end_ns",
              "first_vertex","vertices","upper_index","lower_index"]
    need(head==expected and len(ions)==int(seal["rows"]) and ions,
         "Frozen exporter ion header/census mismatch")
    with a.moments.open(newline="") as f:
        cloud=list(csv.DictReader(f))
    need(bool(cloud),"No source original cloud moments")
    keys={(int(x["primary"]),int(x["wire"])):x for x in cloud}
    need(len(keys)==len(cloud),"Duplicate cloud keys in original source moments")
    nv=int(seal["vertices"])
    need((s/"vertices.f64").stat().st_size==40*nv,
         "Source frozen RKF vertices size disagrees with seal")
    V=np.memmap(s/"vertices.f64",dtype="<f8",mode="r",shape=(nv,5))
    first=np.array([int(x["first_vertex"]) for x in ions],dtype=np.int64)
    count=np.array([int(x["vertices"]) for x in ions],dtype=np.int64)
    need(first[0]==0 and np.all(first[1:]==first[:-1]+count[:-1]) and
         first[-1]+count[-1]==nv and np.all(count>=2),
         "Ion paths are not contiguous/nonempty")
    p0=np.asarray(V[first],float)
    q=np.array([float(x["weight"]) for x in ions],float)
    t=np.array([float(x["birth_ns"]) for x in ions],float)
    prim=np.array([int(x["primary"]) for x in ions],int)
    wire=np.rint(p0[:,1]/PITCH_MM).astype(int)
    need(np.all(q>0) and np.isfinite(q).all() and np.isfinite(p0).all() and
         np.max(np.abs(t-p0[:,0]))<1e-7,"Invalid source ion births")
    grouped=defaultdict(list)
    for i,k in enumerate(zip(prim,wire)):
        grouped[tuple(map(int,k))].append(i)
    need(set(grouped)==set(keys),"Original per-cloud moments and S0 ion birth keys differ")
    shift=np.zeros(len(ions),float)
    residual=[]
    for key,idx in grouped.items():
        ix=np.asarray(idx,dtype=np.int64)
        moment=keys[key]
        target=float(moment["t_ns"])
        expectq=float(moment["N_fC"])
        Q=float(q[ix].sum()*EFC)
        need(math.isfinite(target) and target>=0 and expectq>0,
             "Invalid original cloud mean time/charge "+str(key))
        need(abs(expectq-Q)<=max(1e-8*expectq,1e-9),
             "S0 ion-birth charge inconsistent with cloud moments for "+str(key)+
             ": "+repr((expectq,Q)))
        oldmean=float(np.sum(q[ix]*t[ix])/np.sum(q[ix]))
        residual.append(target-oldmean)
        need(abs(target-oldmean)<1e-3,
             "K2A source cloud time differs from true ion weighted birth time "+
             str(key)+": "+repr((target,oldmean)))
        shift[ix]=target-t[ix]
    need(np.all(np.isfinite(shift)) and np.all(t+shift>=0),
         "Cloud timing collapse produced nonfinite or negative ion times")
    a.out.mkdir(parents=True)
    with (a.out/"vertices.f64").open("wb") as out:
        for j,x in enumerate(ions):
            ix=first[j];n=count[j]
            block=np.array(V[ix:ix+n],dtype="<f8",copy=True)
            block[:,0]+=shift[j]
            need(np.all(block[:,0]>=0) and np.all(np.diff(block[:,0])>=-1e-8),
                 "Shifted ion time becomes non-monotonic")
            out.write(block.tobytes(order="C"))
    with (a.out/"ions.csv").open("w",newline="") as f:
        w=csv.writer(f)
        w.writerow(expected)
        for j,x in enumerate(ions):
            z=dict(x)
            z["birth_ns"]=repr(float(t[j]+shift[j]))
            z["end_ns"]=repr(float(float(x["end_ns"])+shift[j]))
            w.writerow([z[c] for c in expected])
    (a.out/"complete.txt").write_bytes((s/"complete.txt").read_bytes())
    need((a.out/"vertices.f64").stat().st_size==40*nv,
         "Generated cloud-time RKF file truncated")
    meta={"scope":"TIME-SHIFT ABALATION ONLY, same archived 2100V ion paths and ion weights",
          "timing_convention":"per (primary, collecting wire) t_ns from frozen BirthMoments",
          "physical_reference":"frozen_export retains ORIGINAL microscopic ion timing",
          "frozen_export":str(s.resolve()),"frozen_vertices_sha256":sha(s/"vertices.f64"),
          "frozen_ions_sha256":sha(s/"ions.csv"),
          "original_moments":str(a.moments.resolve()),"original_moments_sha256":sha(a.moments),
          "ion_rows":len(ions),"clouds":len(keys),"vertices":nv,
          "mean_abs_birth_shift_ns":float(np.mean(np.abs(shift))),
          "max_abs_birth_shift_ns":float(np.max(np.abs(shift))),
          "max_cloud_source_time_residual_ns":float(np.max(np.abs(residual))),
          "same_all_ion_positions_and_charges":True,
          "NOTE":"Cloud-time S0 is a controlled temporal ablation, not full unchanged raw Garfield timing."}
    (a.out/"cloud_time_provenance.json").write_text(json.dumps(meta,indent=2)+"\n")
    print("PASS time-aligned independent frozen S0 ion path export;",
          len(ions),"ion rows,",len(keys),"clouds;",nv,"unchanged spatial vertices")
    print("Max ion birth-time shift ns",meta["max_abs_birth_shift_ns"])

if __name__=="__main__":
    try:main()
    except Exception as e:
        print("K2A-V2B CLOUD TIME ERROR:",e,file=sys.stderr)
        sys.exit(2)
