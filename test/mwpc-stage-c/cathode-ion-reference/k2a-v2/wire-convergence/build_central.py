#!/usr/bin/env python3
"""Build separate 33-wire central harmonic kernel on original r/theta/tau axes.
Uses full independent RKF vertices and original spectral weighting; no extrapolation.
"""
import argparse,csv,hashlib,json,math,subprocess,sys,time
from pathlib import Path
import numpy as np
import pandas as pd

def need(ok,msg):
    if not ok:raise RuntimeError(msg)
def sha(p):
    h=hashlib.sha256()
    with Path(p).open("rb") as f:
        for b in iter(lambda:f.read(1<<20),b""):h.update(b)
    return h.hexdigest()
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    p.add_argument("--grid-bin",type=Path,required=True)
    p.add_argument("--mobility",type=Path,required=True)
    p.add_argument("--tag",default="v1")
    p.add_argument("--replay-dir",type=Path)
    a=p.parse_args()
    R=a.root.resolve();old=R/"k2a_v2b_green_kernel_v2/kernel"
    out=R/("k2a_central33_"+a.tag)
    need(not out.exists(),"refusing overwrite")
    meta=json.loads((old/"kernel.json").read_text());ax=meta["green_axes"]
    need(ax["wires"]==list(range(-3,4)) and len(ax["r_um"])==23,"unexpected old axes")
    need(json.loads((R/"wire_signal_convergence_v1/summary.json").read_text())["status"]=="DIAGNOSTIC_ONLY","signal convergence missing")
    table=Path(ax["lut"]);need(table.is_file() and sha(table)==ax["lut_sha256"],"weighting LUT hash mismatch")
    prior=json.loads((R/"k2a_hadron_s0_reservoir_v1/summary.json").read_text())["provenance"]
    srcs=[(Path(p),h) for p,h in prior.items() if Path(p).name=="p3_spectral_weighting_lut.py"]
    need(len(srcs)==1,"missing spectral source")
    src,h=srcs[0];src=a.replay_dir/src.name if a.replay_dir else src
    need(src.is_file() and sha(src)==h,"weighting module hash mismatch")
    oldseal=dict(l.split("=",1) for l in (Path(ax["grid"])/"complete.txt").read_text().splitlines() if "=" in l)
    need(a.mobility.is_file() and sha(a.mobility)==sha(oldseal["mobility"]),"mobility hash mismatch")
    need(a.grid_bin.is_file(),"missing grid executable")
    sys.path.insert(0,str(src.parent))
    import p3_spectral_weighting_lut as mod
    need(Path(mod.__file__).resolve()==src.resolve() and abs(mod.P-1.7)<1e-10 and abs(mod.A-.1)<1e-10,"wrong weighting model")
    lut=mod.WeightingLUT(table)
    r=np.asarray(ax["r_um"]);theta=np.asarray(ax["theta_deg"]);tau=np.asarray(ax["tau_ns"])
    M=len(theta);nr=len(r);nt=len(tau);dd=ax["dD_mm"]
    need(np.allclose(theta,(np.arange(M)+.5)*360/M,rtol=0,atol=1e-8),"unexpected theta grid")
    # Widen D within existing spectral LUT phase support. No physical strip truncation.
    # Final safety check uses actual max local u from ALL vertices.
    half=int(math.floor(11.56/dd+1e-9));D=np.arange(-half,half+1)*dd
    need(len(D)>=len(ax["D_mm"]),"new D grid narrower")
    out.mkdir();starts=out/"starts.csv"
    with starts.open("w",newline="") as f:
        w=csv.writer(f);w.writerow(["r_um","theta_deg"])
        for rad in r:
            for th in theta:w.writerow([format(rad,".17g"),format(th,".17g")])
    grid=out/"paths"
    with (out/"transport.log").open("w") as f:
        subprocess.run([str(a.grid_bin.resolve()),str(a.mobility.resolve()),str(starts),str(grid)],stdout=f,stderr=subprocess.STDOUT,check=True)
    seal=dict(l.split("=",1) for l in (grid/"complete.txt").read_text().splitlines())
    need(int(seal["paths"])==nr*M and seal["n_wires"]=="33","grid census")
    nv=int(seal["vertices"])
    need((grid/"vertices.f64").stat().st_size==24*nv,"vertex size")
    V=np.memmap(grid/"vertices.f64",dtype="<f8",mode="r",shape=(nv,3))
    rows=pd.read_csv(grid/"grid.csv")
    need(len(rows)==nr*M and np.array_equal(rows.row,np.arange(nr*M)),"grid row identity")
    umax=float(np.max(np.abs(V[:,1])))
    need(np.max(np.abs(D))+mod.A*umax<12.-1e-6,"phase outside spectral LUT")
    # Same basis construction and intermediate float32 Green rounding as s_kernel.py.
    th=(np.arange(M)+.5)*2*np.pi/M
    sm=np.sign(np.sin(th));B=[np.full(M,1/M)]
    for n in (1,2):B.extend([2/M*np.cos(n*th),2/M*np.sin(n*th)])
    for n in (1,2):
        sp=sm-sm.mean()
        for j in range(1,n+1):
            for b in (np.cos(j*th),np.sin(j*th)):sp=sp-b*(sp@b)/(b@b)
        B.append(sp)
    B=np.asarray(B);names=["K0","Kc1","Ks1","Kc2","Ks2","KA1","KA2"]
    need(names==meta["basis"],"basis mismatch")
    dest=out/"kernel";dest.mkdir()
    shape=(len(names),2,1,nr,len(D),nt)
    K=np.lib.format.open_memmap(dest/"K.npy",mode="w+",dtype=np.float32,shape=shape)
    KP=np.zeros(shape[:-1],dtype=np.float64)
    offset=0;t0=time.perf_counter()
    for ir,rad in enumerate(r):
        G=np.empty((2,M,len(D),nt),dtype=np.float32);P0=np.empty((2,M,len(D)),dtype=np.float64)
        for it,angle in enumerate(theta):
            row=rows.iloc[ir*M+it];n=int(row.vertices)
            need(int(row.first_vertex)==offset and n>=2 and offset+n<=nv,"vertex offsets")
            need(math.isclose(row.r_um,rad,rel_tol=1e-13) and math.isclose(row.theta_deg,angle,rel_tol=1e-13),"grid start identity")
            v=np.asarray(V[offset:offset+n]);offset+=n
            need(np.isfinite(v).all() and np.all(np.diff(v[:,0])>0) and abs(v[0,0])<1e-8 and abs(abs(v[-1,2])-3)<1e-7,"invalid path")
            expected=rad/1000*np.array([np.cos(np.deg2rad(angle)),np.sin(np.deg2rad(angle))])
            need(np.allclose(v[0,1:],expected,rtol=0,atol=1e-9),"birth mismatch")
            x=np.column_stack([np.interp(tau,v[:,0],v[:,i]) for i in (1,2)])
            for si,sign in enumerate((1.,-1.)):
                phi=lut.upper(np.repeat(sign*x,len(D),axis=0),np.tile(D,nt)).reshape(nt,len(D))
                need(np.isfinite(phi).all() and phi.min()>=-1e-5 and phi.max()<=1+1e-5,"weighting potential violation")
                G[si,it]=(phi-phi[0]).T.astype(np.float32);P0[si,it]=phi[0]
        for si in range(2):
            K[:,si,0,ir]=np.tensordot(B,G[si].astype(np.float64),axes=(1,0)).astype(np.float32)
            KP[:,si,0,ir]=np.tensordot(B,P0[si],axes=(1,0))
        print("central kernel radius",ir+1,"/",nr,flush=True)
    need(offset==nv,"unconsumed vertices")
    K.flush();np.save(dest/"KPHI0.npy",KP)
    newax=dict(ax,wires=[0],D_mm=D.tolist(),shape=[2,1,nr,M,len(D),nt],
               grid=str(grid),grid_vertices_sha256=sha(grid/"vertices.f64"),grid_seal=(grid/"complete.txt").read_text(),
               max_abs_u_mm=umax,physical_wire_count=33,grid_format="central-grid-v1")
    newax.pop("grid_ions_sha256",None)
    newmeta=dict(basis=names,green_axes=newax,shape=list(shape),bytes=int(K.nbytes),
                 build_s=time.perf_counter()-t0,scope="experimental 33-wire interior central kernel")
    (dest/"kernel.json").write_text(json.dumps(newmeta,indent=2)+"\n")
    report={"status":"BUILT_NOT_VALIDATED","kernel":str(dest),"n_paths":nr*M,"n_vertices":nv,
            "D_range_mm":[float(D[0]),float(D[-1])],"max_local_u_mm":umax,"shape":list(shape),
            "sha256":{str(f):sha(f) for f in (dest/"K.npy",dest/"KPHI0.npy",dest/"kernel.json",a.grid_bin,a.mobility,src,table)}}
    (out/"summary.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report,indent=2))
if __name__=="__main__":main()
