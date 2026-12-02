#!/usr/bin/env python3
"""K2A-v2b NEW seven-wire harmonic kernel: numerical overlap checks against frozen K2A-v1.

Never changes either kernel or generates ions. Existing v1 wire/r/D/tau nodes
must be an exact subset of the new axes. On those SAME nodes, every basis row
must numerically agree with the old kernel. This is only a *regression* check:
it cannot validate the response for new wires or radii against physical S0.
"""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import numpy as np

def need(ok, reason):
    if not ok:raise RuntimeError(reason)

def checksum(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda:f.read(1048576),b""):h.update(block)
    return h.hexdigest()

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--original",type=Path,required=True)
    p.add_argument("--extended",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--max-relative-overlap-error",type=float,default=1e-4)
    a=p.parse_args()
    need(not a.out.exists(),"Refusing overwrite: "+str(a.out))
    need(0<a.max_relative_overlap_error<0.1,"Invalid regression tolerance")
    m0=json.loads((a.original/"kernel.json").read_text())
    m1=json.loads((a.extended/"kernel.json").read_text())
    x,y=m0["green_axes"],m1["green_axes"]
    need(x["wires"]==[-1,0,1] and y["wires"]==list(range(-3,4)),
         "Wrong original/new wire axes")
    need(m0["basis"]==m1["basis"],"Fourier/KA basis changed")
    for key in ("D_mm","theta_deg","tau_ns","dD_mm","d_sub","pitch_mm","stereo_tan"):
        need(np.allclose(np.asarray(x[key],float),np.asarray(y[key],float),
                         atol=1e-10,rtol=0),
             "Old/new fixed axis changed: "+key)
    r0=list(map(float,x["r_um"]));r1=list(map(float,y["r_um"]))
    rindices=[]
    for r in r0:
        indices=[i for i,t in enumerate(r1) if abs(r-t)<=2e-12*max(1.,abs(r))]
        need(len(indices)==1,"Missing/ambiguous frozen radius node: "+repr(r))
        rindices.append(indices[0])
    need(all(rindices[i]<rindices[i+1] for i in range(len(rindices)-1)),
         "Old radius order not preserved")
    K0=np.load(a.original/"K.npy",mmap_mode="r")
    K1=np.load(a.extended/"K.npy",mmap_mode="r")
    P0=np.load(a.original/"KPHI0.npy",mmap_mode="r")
    P1=np.load(a.extended/"KPHI0.npy",mmap_mode="r")
    nB,nP,nW,nR,nD,nT=K0.shape
    need(K1.shape==(nB,nP,7,len(r1),nD,nT),"Extended K.npy shape mismatch")
    need(P1.shape==(nB,nP,7,len(r1),nD),"Extended KPHI0.npy shape mismatch")
    rows=[];max_rel=0.
    for j in range(nW):
        ni=y["wires"].index(x["wires"][j])
        for i,oldr in enumerate(r0):
            ix=rindices[i]
            for label,F0,F1 in (("ion",K0[:, :, j,i],K1[:, :, ni,ix]),
                                ("prompt",P0[:, :, j,i],P1[:, :, ni,ix])):
                a0=np.asarray(F0,dtype=np.float64)
                a1=np.asarray(F1,dtype=np.float64)
                scale=float(np.max(np.abs(a0)))
                diff=float(np.max(np.abs(a1-a0)))
                rel=diff/max(scale,1e-12)
                max_rel=max(max_rel,rel)
                rows.append({"wire":x["wires"][j],"radius_um":oldr,
                             "term":label,"max_abs_difference":diff,
                             "max_relative_to_peak":rel})
    passed=max_rel<=a.max_relative_overlap_error
    a.out.mkdir(parents=True)
    report={
      "status":"PASS_NUMERICAL_OVERLAP" if passed else "FAIL_NUMERICAL_OVERLAP",
      "scope":"frozen common-wire/common-radius kernel grid rows only; not S0 physics",
      "original_kernel":str(a.original.resolve()),
      "extended_kernel":str(a.extended.resolve()),
      "original_kernel_json_sha256":checksum(a.original/"kernel.json"),
      "extended_kernel_json_sha256":checksum(a.extended/"kernel.json"),
      "common_radius_nodes":len(r0),
      "new_radius_nodes":len(r1),
      "common_wires":[-1,0,1],"new_wires":y["wires"],
      "max_relative_overlap_error":max_rel,
      "tolerance":a.max_relative_overlap_error,
      "rows":rows,
      "warning":"This does NOT validate new wires, new radii or KA signal vs S0."}
    (a.out/"kernel_overlap.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(report["status"],"max rel peak-normalized difference",max_rel,
          "old radii",len(r0),"new radii",len(r1))
    print("Report",a.out/"kernel_overlap.json")
    need(passed,"Numerical regression over original kernel nodes failed")

if __name__=="__main__":
    try:main()
    except Exception as e:
        print("K2A-V2B KERNEL AUDIT ERROR:",e,file=sys.stderr)
        sys.exit(2)
