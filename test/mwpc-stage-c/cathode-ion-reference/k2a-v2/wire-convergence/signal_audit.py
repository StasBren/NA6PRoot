#!/usr/bin/env python3
"""Direct spectral weighting of the saved independent RKF path samples.
Compare identical local strip phases, no Green interpolation or new avalanches.
Tests transport-induced signal convergence with the SAME frozen weighting model.
Not a validation of physical finite-chamber weighting fields.
"""
import argparse,hashlib,json,sys,time
from pathlib import Path
import numpy as np
import pandas as pd

def need(x,m):
    if not x:raise RuntimeError(m)
def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1<<20),b""):h.update(b)
    return h.hexdigest()
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    ap.add_argument("--replay-dir",type=Path,default=None)
    ap.add_argument("--tag",default="v1")
    a=ap.parse_args()
    R=a.root.resolve();D=R/"wire_convergence_v1"
    out=R/("wire_signal_convergence_"+a.tag)
    need(not out.exists(),"refusing overwrite")
    need((D/"complete.txt").read_text().strip()=="paths=1024","incomplete path bank")
    ax=json.loads((R/"k2a_v2b_green_kernel_v2/kernel/kernel.json").read_text())["green_axes"]
    table=Path(ax["lut"]);need(table.is_file() and sha(table)==ax["lut_sha256"],"frozen LUT hash mismatch")
    old=json.loads((R/"k2a_hadron_s0_reservoir_v1/summary.json").read_text())
    matches=[(Path(p),h) for p,h in old["provenance"].items() if Path(p).name=="p3_spectral_weighting_lut.py"]
    need(len(matches)==1,"missing prior spectral source provenance")
    prior_source,expected_hash=matches[0]
    source=(a.replay_dir/prior_source.name) if a.replay_dir else prior_source
    need(source.is_file() and sha(source)==expected_hash,"spectral weighting module differs from prior S0; supply --replay-dir")
    sys.path.insert(0,str(source.parent))
    import p3_spectral_weighting_lut as mod
    need(Path(mod.__file__).resolve()==source.resolve(),"wrong imported weighting module")
    need(abs(mod.P-1.7)<1e-10 and abs(mod.A-.1)<1e-10,"geometry mismatch")
    lut=mod.WeightingLUT(table)
    data=pd.read_csv(D/"paths.csv")
    need(len(data)==1024*701,"path row census")
    offs=np.arange(-5,6);phase=.37
    # D' is relative to the anode-centred frame. In the original patch
    # D_U=D'+A*3*k and D_V=D'-A*3*k, so eta is unchanged.
    ds=phase-mod.P*offs
    signals={};t0=time.perf_counter()
    for (n,k),g in data.groupby(["n_wires","wire"]):
        g=g.sort_values(["r_um","theta_index","t_ns"])
        need(len(g)==64*701 and not g.duplicated(["r_um","theta_index","t_ns"]).any(),"bad group census")
        tt=g.t_ns.to_numpy().reshape(64,701)
        need(np.array_equal(tt,np.tile(np.arange(701)*10.,(64,1))),"time grid")
        xy=g[["u_local_mm","v_mm"]].to_numpy().reshape(64,701,2)
        need(np.isfinite(xy).all(),"nonfinite path")
        q=np.empty((64,701,2,11));p0=np.empty((64,2,11))
        # Keep query sizes small; original LUT upper() takes (u,v) and D in mm.
        for i in range(64):
            for si,sign in enumerate((1.,-1.)):
                local=sign*xy[i]
                need(np.max(np.abs(ds[None,:]-mod.A*local[:,0,None]))<12.-1e-9,"phase outside LUT")
                phi=lut.upper(np.repeat(local,11,axis=0),np.tile(ds,701)).reshape(701,11)
                need(np.isfinite(phi).all() and phi.min()>=-1e-5 and phi.max()<=1+1e-5,"weighting potential domain")
                q[i,:,si,:]=phi-phi[0];p0[i,si,:]=phi[0]
        signals[int(n),int(k)]=(q,p0)
        print("DIRECT WEIGHTING",n,k,"64 paths",flush=True)
    def stat(v):
        v=np.asarray(v,dtype=float);v=v[np.isfinite(v)]
        return dict(n=len(v),median=float(np.median(v)),p95=float(np.quantile(v,.95)),max=float(v.max())) if len(v) else dict(n=0)
    def compare(ref,got):
        a,ap=signals[ref];b,bp=signals[got]
        z={}
        for end in (100,500,7000):
            m=end//10
            # Unit-ion bin-integrated signal (equivalent L2 to current at fixed dt).
            x=np.diff(a[:,:m+1],axis=1).reshape(64,-1)
            y=np.diff(b[:,:m+1],axis=1).reshape(64,-1)
            den=np.linalg.norm(x,axis=1);num=np.linalg.norm(y-x,axis=1)
            rel=np.divide(num,den,out=np.full(64,np.nan),where=den>0)
            q=a[:,m];d=b[:,m]-q
            peak=np.abs(q).max(axis=(1,2))
            delta=np.abs(d).max(axis=(1,2))
            z[str(end)]={"ion_L2":stat(rel),"max_strip_delta_per_unit_charge":float(delta.max()),
                         "max_strip_delta_over_peak":stat(np.divide(delta,peak,out=np.full(64,np.nan),where=peak>0))}
        z["prompt_max_abs_delta"]=float(np.abs(bp-ap).max())
        return z
    report={"status":"DIAGNOSTIC_ONLY","scope":"direct frozen spectral weighting on translated local RKF paths, unit ion charge, same phase, not finite chamber weighting or full K2A validation",
            "phase_mm":phase,"strip_offsets":offs.tolist(),"path_count":1024,
            "weighting_lut_sha256":sha(table),"weighting_source_sha256":sha(source),
            "central_width_convergence":{},"off_center_periodicity":{}}
    for n,m in [(9,17),(17,33),(33,65),(9,65)]:
        report["central_width_convergence"][f"{n}_vs_{m}"]=compare((m,0),(n,0))
    for n in (9,17,33,65):
        report["off_center_periodicity"][str(n)]={str(k):compare((n,0),(n,k)) for k in ([-3,3] if n<33 else [-8,-3,3,8])}
    report["elapsed_s"]=time.perf_counter()-t0
    out.mkdir()
    (out/"summary.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print("\nCentral convergence: maximum unit-ion relative waveform L2 (100/500/7000 ns)")
    for k,v in report["central_width_convergence"].items():
        print(k,*[v[str(t)]["ion_L2"].get("max") for t in (100,500,7000)])
    print("\nOff-centre convergence:")
    for n,ws in report["off_center_periodicity"].items():
        for k,v in ws.items():print(n,k,*[v[str(t)]["ion_L2"].get("max") for t in (100,500,7000)])
    print("COMPLETE DIAGNOSTIC",out/"summary.json")
if __name__=="__main__":main()
