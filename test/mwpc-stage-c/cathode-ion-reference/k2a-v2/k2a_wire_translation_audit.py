#!/usr/bin/env python3
"""Read-only audit of wire-centering hypothesis on the frozen K2A table.

G_k(D,tau) approximately G_0(D-sign(side)*A*p*k,tau).
No translation outside the supported wires is validated by this audit.
Basis-level errors are diagnostics, not physical waveform acceptance.
"""
import argparse,json,hashlib
from pathlib import Path
import numpy as np

def need(x,m):
    if not x:raise RuntimeError(m)
def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for block in iter(lambda:f.read(1<<20),b""):h.update(block)
    return h.hexdigest()
def score(ref,got):
    d=got-ref
    norm=float(np.linalg.norm(ref.ravel()))
    peak=float(np.max(np.abs(ref)))
    return {"relative_L2":float(np.linalg.norm(d.ravel())/norm) if norm else None,
            "peak_normalized_max":float(np.max(np.abs(d))/peak) if peak else None,
            "max_abs_delta":float(np.max(np.abs(d)))}
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    ap.add_argument("--tag",default="v1")
    a=ap.parse_args()
    k=a.root/"k2a_v2b_green_kernel_v2/kernel"
    out=a.root/("k2a_wire_translation_audit_"+a.tag)
    need(not out.exists(),"refusing overwrite")
    meta=json.loads((k/"kernel.json").read_text());ax=meta["green_axes"]
    wires=ax["wires"];r=np.asarray(ax["r_um"]);D=np.asarray(ax["D_mm"]);tau=np.asarray(ax["tau_ns"])
    need(wires==list(range(-3,4)) and len(r)==23,"unexpected frozen kernel")
    need(np.allclose(np.diff(D),ax["dD_mm"],rtol=0,atol=1e-12),"nonuniform D grid")
    names=["K0","Kc1","Ks1","Kc2","Ks2","KA2"]
    idx=[meta["basis"].index(n) for n in names]
    K=np.load(k/"K.npy",mmap_mode="r");P=np.load(k/"KPHI0.npy",mmap_mode="r")
    need(K.shape==(len(meta["basis"]),2,len(wires),len(r),len(D),len(tau)) and P.shape==K.shape[:-1],"kernel shape mismatch")
    report={"status":"DIAGNOSTIC_ONLY","scope":"frozen basis table comparison, no S0, no extension or approval",
            "kernel_json_sha256":sha(k/"kernel.json"),"anode_pitch_mm":3.,
            "stereo_tan":ax["stereo_tan"],"wire_results":[]}
    # D is longitudinal strip-relative coordinate before stereo shift;
    # eta_U=D-A*u, eta_V=D+A*u. On translating u to u-3*k,
    # D translates by -sign*A*3*k. Retain only common table support.
    for si,plane in enumerate(("U","V")):
        sign=1 if si==0 else -1
        for w in wires:
            if w==0:continue
            dd=-sign*ax["stereo_tan"]*3*w
            target=D+dd
            valid=np.flatnonzero((target>=D[0])&(target<=D[-1]))
            need(len(valid)>0,"empty overlap")
            x=(target[valid]-D[0])/ax["dD_mm"]
            j=np.clip(np.floor(x).astype(int),0,len(D)-2)
            f=x-j
            wi=wires.index(w);z=wires.index(0)
            row={"plane":plane,"wire":w,"D_shift_mm":dd,"n_D":len(valid),
                 "D_original_min_mm":float(D[valid[0]]),"D_original_max_mm":float(D[valid[-1]]),
                 "basis":{}}
            for name,b in zip(names,idx):
                ref=np.asarray(K[b,si,wi],dtype=np.float64)[:,valid,:]
                central=np.asarray(K[b,si,z],dtype=np.float64)
                got=central[:,j,:]*(1-f[None,:,None])+central[:,j+1,:]*f[None,:,None]
                pr=np.asarray(P[b,si,wi],dtype=np.float64)[:,valid]
                pc=np.asarray(P[b,si,z],dtype=np.float64)
                pg=pc[:,j]*(1-f[None,:])+pc[:,j+1]*f[None,:]
                row["basis"][name]={"cumulative_ion":score(ref,got),"prompt":score(pr,pg)}
            report["wire_results"].append(row)
            mono=row["basis"]["K0"]["cumulative_ion"]["relative_L2"]
            asym=row["basis"]["KA2"]["cumulative_ion"]["relative_L2"]
            print(plane,w,"D shift",dd,"K0 L2",mono,"KA2 L2",asym,flush=True)
    out.mkdir()
    (out/"summary.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print("COMPLETE DIAGNOSTIC ONLY; do not enable translation from this table test alone")
if __name__=="__main__":main()
