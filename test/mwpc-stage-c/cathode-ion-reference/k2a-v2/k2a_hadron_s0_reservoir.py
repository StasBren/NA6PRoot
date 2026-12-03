#!/usr/bin/env python3
"""Independent S0-style weighted reservoir comparison, local U/V readout.

Each reservoir ion gets its OWN frozen RKF trajectory via p3_green_grid_paths
--points, not a Green interpolation. Evaluate frozen spectral LUT at 10 ns
edges with the same per-(primary,birth wire) mean time as reservoir K2A.
Compare to exact-moment K2A separately; no claim of full-ion microscopic S0.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import numpy as np

from k2a_hadron_angle_response import EFC,FIELDS,need,rows,read_wave,metrics,source_case

CASES=("deuteron_0","alpha_70")
EDGES=np.arange(701,dtype=float)*10.
OFF=np.arange(-5,6)
LABELS=[p+"_"+str(j) for p in ("U","V") for j in OFF]
PITCH=1.7

def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1<<20),b""):h.update(b)
    return h.hexdigest()

def write_mom(p,data):
    with p.open("w",newline="") as f:
        wr=csv.DictWriter(f,fieldnames=FIELDS)
        wr.writeheader();wr.writerows(data)

def load_source(src,response,ax):
    exact,report=source_case(src,ax,5)
    need(report["status"]=="READY","exact moments outside kernel")
    original={(int(m["primary"]),int(m["wire"])):m for m in exact}
    data=rows(src/"birth_reservoir.csv")
    groups={}
    for i,b in enumerate(data):
        key=(int(b["primary"]),int(b["wire"]))
        need(key in original,"unknown reservoir cloud")
        u,v,w,t,wi,wp=(float(b[k]) for k in
            ("u_mm","v_mm","w_mm","t_ns","birth_weight","primary_weight"))
        q=EFC*wi*wp
        need(all(math.isfinite(x) for x in (u,v,w,t,q,wi,wp))
             and t>=0 and wi>0 and wp>0 and q>0 and v!=0
             and math.hypot(u-3*key[1],v)>0.015
             and int(np.rint(u/3))==key[1],
             "invalid true reservoir ion start")
        groups.setdefault(key,[]).append((i,u,v,w,t,q))
    need(set(groups)==set(original),"missing reservoir cloud")
    reservoir=[];tmean=np.empty(len(data));weights=np.empty(len(data))
    pts=np.empty((len(data),3));longitudinal=np.empty(len(data))
    for key,g in sorted(groups.items()):
        need(1<=len(g)<=64,"reservoir size inconsistent")
        g=np.array(g,dtype=float)
        ix=g[:,0].astype(int);u,v,w,t,q=g[:,1:].T
        n=q.sum();r=1000*np.hypot(u-3*key[1],v)
        th=np.arctan2(v,u-3*key[1]);m=lambda x:float(np.dot(q,x)/n)
        tm=m(t)
        d=dict(primary=key[0],wire=key[1],t_ns=tm,t_rms_ns=math.sqrt(max(0.,m(t*t)-tm*tm)),
               N_fC=float(n),r_eff_um=math.exp(m(np.log(r))),D_U_mm=m(w),D_V_mm=m(w),
               C1=m(np.cos(th)),S1=m(np.sin(th)),C2=m(np.cos(2*th)),S2=m(np.sin(2*th)),
               A=m(np.sign(np.sin(th))),min_clearance_um=float(r.min()-15),base_U=0,base_V=0)
        need(math.isclose(n,original[key]["N_fC"],rel_tol=1e-10,abs_tol=1e-9),
             "reservoir charge differs from exact weighted cloud")
        need(ax["r_um"][0]<=d["r_eff_um"]<=ax["r_um"][-1],
             "reservoir r_eff outside frozen K2A domain")
        for j in OFF:
            c=math.floor((d["D_U_mm"]-ax["D_mm"][0])/ax["dD_mm"])-ax["d_sub"]*j
            need(0<=c and c+1<len(ax["D_mm"]),"reservoir D outside K2A domain")
        reservoir.append(d)
        pts[ix]=np.column_stack((u,v,np.zeros(len(ix))))
        tmean[ix]=tm;weights[ix]=q;longitudinal[ix]=w
    archived=read_wave(response/"K2Akern/replay/waveforms.csv",LABELS)
    saved=rows(response/"moments.csv")
    need(len(saved)==len(exact),"saved exact-moment row count differs")
    for a,b in zip(saved,exact):
        need(all(math.isclose(float(a[k]),float(b[k]),rel_tol=1e-12,abs_tol=1e-12)
                 for k in FIELDS),"saved exact-moment input changed")
    return dict(moments=reservoir,pts=pts,tmean=tmean,weights=weights,w=longitudinal,
                archived=archived,report=report)

def compare(got,ref):
    out={}
    for plane,s in (("U",slice(0,11)),("V",slice(11,22))):
        a,b=got[:,s],ref[:,s]
        norm=np.linalg.norm(b);peak=np.abs(b).max()
        need(norm>0 and peak>0,"zero reference")
        z={"relative_L2":float(np.linalg.norm(a-b)/norm),
           "peak_normalized_max":float(np.abs(a-b).max()/peak),"windows":{}}
        for ns in (100,500,7000):
            qa=a[:ns//10].sum(0)*10;qb=b[:ns//10].sum(0)*10
            scale=float(np.abs(qb).max());den=float(qb.sum())
            aa=np.abs(qa);ab=np.abs(qb)
            z["windows"][str(ns)]={"reference_fC":den,"candidate_fC":float(qa.sum()),
               "signed_delta_fC":float(qa.sum()-den),
               "relative_signed_delta":float((qa.sum()-den)/den) if den else None,
               "max_strip_error_over_peak":float(np.abs(qa-qb).max()/scale) if scale else None,
               "leading_reference":int(OFF[ab.argmax()]),"leading_candidate":int(OFF[aa.argmax()]),
               "centroid_delta_strips":float(np.dot(OFF,aa)/aa.sum()-np.dot(OFF,ab)/ab.sum())
                 if aa.sum() and ab.sum() else None}
        out[plane]=z
    return out

def direct_lut(export,d,lut):
    """S0-style direct weighting, no Green/harmonic table in this calculation."""
    seal=dict(l.split("=",1) for l in (export/"complete.txt").read_text().splitlines() if "=" in l)
    rr=rows(export/"ions.csv");n=len(d["pts"])
    need(len(rr)==int(seal["rows"])==n and int(seal["exact_ions"])==n
         and float(seal["weight_sum"])==n,"unit transport census mismatch")
    nv=int(seal["vertices"])
    need((export/"vertices.f64").stat().st_size==40*nv,"vertex file size mismatch")
    V=np.memmap(export/"vertices.f64",dtype="<f8",mode="r",shape=(nv,5))
    cum=np.zeros((701,22));offset=0;maxphase=0.
    for i,row in enumerate(rr):
        first,count=int(row["first_vertex"]),int(row["vertices"])
        need(int(row["row"])==i and int(row["primary"])==i
             and first==offset and count>=2 and first+count<=nv
             and float(row["weight"])==1.,"transport row mismatch")
        p=np.asarray(V[first:first+count]);offset+=count
        need(np.isfinite(p).all() and np.all(np.diff(p[:,0])>=0)
             and np.allclose(p[0,:3],d["pts"][i,[2,0,1]],rtol=0,atol=1e-8)
             and abs(abs(p[-1,2])-3.)<1e-7,"invalid individual ion path")
        # Absolute longitudinal strip coordinate, not u-dependent eta.
        D=d["w"][i]-PITCH*OFF
        for sign in (1.,-1.):
            phase=D[None,:]-.1*sign*p[:,1,None]
            maxphase=max(maxphase,float(np.abs(phase).max()))
        need(maxphase<=12.-1e-9,"S0 phase outside frozen LUT (no clipping)")
        elapsed=EDGES-d["tmean"][i]
        active=elapsed>=0
        if not active.any():
            continue
        xx=np.column_stack([np.interp(elapsed[active],p[:,0],p[:,k]) for k in (1,2)])
        for si,sign in enumerate((1.,-1.)):
            # Start potential is explicitly evaluated even when first live
            # time edge lies after birth. Ion current is d(phi-phi_birth)/dt.
            phi0=lut.upper(np.repeat(sign*p[0:1,1:3],11,axis=0),D)
            phi=lut.upper(np.repeat(sign*xx,11,axis=0),np.tile(D,len(xx))).reshape(len(xx),11)
            need(np.isfinite(phi).all() and np.isfinite(phi0).all(),"nonfinite LUT result")
            cum[active,si*11:(si+1)*11]+=d["weights"][i]*(phi-phi0)
        if (i+1)%256==0 or i+1==n:
            print("S0 weighted paths",i+1,"/",n,flush=True)
    need(offset==nv,"unconsumed path vertices")
    return np.diff(cum,axis=0)/10,maxphase

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=("check","run"))
    p.add_argument("--tag",default="v1")
    p.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    p.add_argument("--green-bin",type=Path,required=True)
    p.add_argument("--mobility",type=Path,required=True)
    p.add_argument("--lut",type=Path,required=True)
    p.add_argument("--replay-dir",type=Path,required=True)
    a=p.parse_args()
    need(a.tag.startswith("v") and a.tag[1:].isdigit(),"bad tag")
    r=a.root.resolve();src=r/"k2a_hadron_angle_pilot_v1";response=r/"k2a_hadron_angle_response_v1"
    out=r/("k2a_hadron_s0_reservoir_"+a.tag)
    need(not out.exists(),"no overwrite "+str(out))
    kernel=r/"k2a_v2b_green_kernel_v2/kernel"
    ax=json.loads((kernel/"kernel.json").read_text())["green_axes"]
    need(ax["wires"]==list(range(-3,4)) and len(ax["r_um"])==23
         and abs(ax["pitch_mm"]-1.7)<1e-10 and abs(ax["stereo_tan"]-.1)<1e-10,
         "wrong kernel axes")
    need(json.loads((response/"summary.json").read_text())["status"]=="ALL_K2A_COMPUTED","original K2A incomplete")
    need(json.loads((kernel.parent/"kernel_regression/kernel_overlap.json").read_text())["status"]=="PASS_NUMERICAL_OVERLAP","wrong kernel provenance")
    solver=Path(__file__).resolve().parent.parent/"spatial-ablation/s_kernel.py"
    for f in (a.green_bin,a.mobility,a.lut,a.replay_dir/"p3_spectral_weighting_lut.py",
              a.replay_dir/"p3_replay_full_spectral_muon.py",solver):
        need(f.is_file(),"missing "+str(f))
    need(sha(a.lut)==ax["lut_sha256"],"weighting LUT differs from kernel LUT")
    # Verify the actual original Green transport executable used for v2.
    provenance=(kernel.parent/"source_provenance.txt").read_text().splitlines()
    binary_hashes=[line.split()[0] for line in provenance
                   if Path(line.split(maxsplit=1)[1].strip().lstrip("*")).name=="p3_green_grid_paths"]
    need(len(binary_hashes)==1 and sha(a.green_bin)==binary_hashes[0],
         "transport binary differs from original v2 Green transport")
    pin=Path.home()/"na6p/wt-validation/test_runs/mwpc_stage_c/s_ladder_2100/run_20261124_124740/provenance_prepare_0000.txt"
    known=dict(l.split("=",1) for l in pin.read_text().splitlines() if "=" in l)
    need(sha(a.mobility)==known["mobility_sha256"],"mobility differs from original S0")
    need(sha(a.replay_dir/"p3_replay_full_spectral_muon.py")==known["replay_sha256"],"replay source differs")
    usage=subprocess.run([str(a.green_bin)],capture_output=True,text=True)
    need("usage: p3_green_grid_paths" in usage.stdout+usage.stderr,"wrong transport executable or runtime")
    sys.path.insert(0,str(a.replay_dir.resolve()))
    from p3_spectral_weighting_lut import WeightingLUT,P,A
    need(abs(P-1.7)<1e-10 and abs(A-.1)<1e-10,"wrong spectral LUT geometry")
    lut=WeightingLUT(a.lut)
    prepared={name:load_source(src/name,response/name,ax) for name in CASES}
    for name,d in prepared.items():
        print("READY",name,"paths",len(d["pts"]),"clouds",len(d["moments"]),
              "weighted birth fC",d["weights"].sum())
    need(shutil.disk_usage(r).free>=3*1024**3,"need at least 3 GiB free for paths")
    if a.mode=="check":
        print("CHECK ONLY; no ion drift, no output")
        return
    out.mkdir()
    ref=out/"local_channel_header.csv";ref.write_text("time_center_ns,"+",".join(LABELS)+"\n")
    report={"status":"RUNNING","scope":"S0-style direct frozen RKF + spectral LUT; same weighted reservoir, per-primary/birth-wire mean times",
            "provenance":{str(f):sha(f) for f in (a.green_bin,a.mobility,a.lut,
                    a.replay_dir/"p3_spectral_weighting_lut.py",solver,kernel/"kernel.json")},
            "cases":{}}
    def save():
        (out/"summary.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    save()
    for name,d in prepared.items():
        dest=out/name;dest.mkdir()
        report["cases"][name]={"status":"RUNNING","paths":len(d["pts"]),
                               "birth_charge_fC":float(d["weights"].sum()),
                               "source_sha256":{n:sha(src/name/n) for n in ("birth_reservoir.csv","birth_moments.csv","sampled_avalanches.csv","summary.txt")},
                               "original_waveform_sha256":sha(response/name/"K2Akern/replay/waveforms.csv")}
        save()
        mp=dest/"reservoir_moments.csv";write_mom(mp,d["moments"])
        pts=dest/"points.csv"
        np.savetxt(pts,d["pts"],delimiter=",",header="u_mm,v_mm,t_ns",comments="",fmt="%.17g")
        with (dest/"transport.log").open("w") as f:
            subprocess.run([str(a.green_bin),str(a.mobility),str(dest/"paths"),"--points",str(pts)],
                           stdout=f,stderr=subprocess.STDOUT,check=True)
        s0,maxphase=direct_lut(dest/"paths",d,lut)
        np.savetxt(dest/"S0_reservoir_ion_waveforms.csv",np.column_stack((EDGES[:-1]+5,s0)),
                   delimiter=",",header="time_center_ns,"+",".join(LABELS),comments="")
        with (dest/"k2a.log").open("w") as f:
            subprocess.run([sys.executable,str(solver),"apply",str(kernel),str(mp),str(ref),
                            str(dest),"--model","K2A","--repeat","1","--window-ns","7000"],
                           stdout=f,stderr=subprocess.STDOUT,check=True)
        k2=read_wave(dest/"K2Akern/replay/waveforms.csv",LABELS)
        report["cases"][name].update(status="COMPARED",max_abs_S0_phase_mm=maxphase,
             reservoir_K2A_vs_S0=compare(k2,s0),
             exact_moment_K2A_vs_reservoir_K2A=compare(d["archived"],k2))
        save()
    report["status"]="COMPARISONS_COMPLETE_NOT_ACCEPTANCE";save()
    lines=["# Independent weighted reservoir S0-style comparison",
           "Same reservoir ions and cloud mean birth times. No new avalanches.",
           "Exact-moment vs reservoir discrepancy is a separate sampling diagnostic.",
           "", "| Case | Plane | K2A/S0 relative L2 (%) | Q100 signed error (%) | Leading S0/K2A | Exact-vs-reservoir L2 (%) |",
           "|---|---|---:|---:|---|---:|"]
    for name,z in report["cases"].items():
        for plane in ("U","V"):
            k=z["reservoir_K2A_vs_S0"][plane];q=k["windows"]["100"]
            e=z["exact_moment_K2A_vs_reservoir_K2A"][plane]
            delta=q["relative_signed_delta"]
            percent=f"{100*delta:.5g}" if delta is not None else "UNDEFINED"
            lines.append(f"| {name} | {plane} | {100*k['relative_L2']:.5g} | {percent} | "
                         f"{q['leading_reference']}/{q['leading_candidate']} | {100*e['relative_L2']:.5g} |")
    lines+=["","No physical acceptance gate claimed; inspect summary.json for all windows and centroid errors."]
    (out/"summary.md").write_text("\n".join(lines)+"\n")
    print((out/"summary.md").read_text())

if __name__=="__main__":
    main()
