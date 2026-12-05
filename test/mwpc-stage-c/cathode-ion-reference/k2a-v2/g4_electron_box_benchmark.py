#!/usr/bin/env python3
"""Standalone electron gas-box transport sensitivity, not ionisation validation."""
import argparse,hashlib,json,re,subprocess,time
from pathlib import Path
import numpy as np
import pandas as pd
from electron_heed_domain_scan import PL,need,sha
ENERGIES=[1000,3000,10000,30000,60000,100000]
GEOMS=[("CENTER_PARALLEL",0.,0.),("CENTER_NORMAL",0.,1.),("NEAR_EXIT_OUTWARD",2.9,1.)]
# Step limit mm, range cut mm, production threshold floor eV, lowest e kinetic eV.
CONFIGS={"BASELINE":(0.,.7,1000.,1000.),"STEP_005":(.05,.7,1000.,1000.),
         "LOWEST_100":(.05,.7,1000.,100.),"CUT_REFINED":(.05,.01,100.,100.)}
N=128
W=28.4 # diagnostic only; not a calibrated W-value or ionization-only Edep.
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    ap.add_argument("--bin",type=Path,required=True)
    a=ap.parse_args();R=a.root.resolve();out=R/"g4_electron_box_v2";binary=a.bin.resolve()
    need(not out.exists(),"refusing overwrite")
    need(binary.is_file() and binary.name=="mwpc_g4_electron_box_v1","wrong executable")
    h=R/"electron_delta_probe_v1";ref=json.loads((h/"summary.json").read_text())
    need(ref["nodes"]==33 and ref["node_status_counts"]=={"CLEAN_API_PROBE_ONLY":33},"Heed reference census")
    need(sha(h/"plan.json")==ref["plan_sha256"],"Heed plan identity")
    spatial=R/"native_deposition_spatial_audit_v1/summary.json";s=json.loads(spatial.read_text())
    need(s["all"]["crossings"]==93158 and s["single_visit_electron_steps"]==42499,"archive census")
    ldd=subprocess.run(["ldd",str(binary)],capture_output=True,text=True,check=True)
    need("not found" not in ldd.stdout+ldd.stderr,"missing runtime libraries")
    jobs=[];refs={};used=set()
    for E in ENERGIES:
        for geom,v,dv in GEOMS:
            ident=f"E{E:06d}_{geom}";d=h/ident;node=len(refs)
            for name in ("status.csv","ions.csv","electrons.csv"):
                f=d/name;need(sha(f)==ref["raw_sha256"][str(f.relative_to(h))],"Heed reference hash "+ident)
            stat=pd.read_csv(d/"status.csv");ions=pd.read_csv(d/"ions.csv")
            need(len(stat)==32 and len(ions)==stat.reported_ions.sum(),"Heed reference count")
            ni=stat.reported_ions.to_numpy(float)
            coords=ions[["u_mm","v_mm","w_mm"]].to_numpy(float)
            refs[node]=dict(E_eV=E,geometry=geom,v_mm=v,dv=dv,heed_N=len(ni),
                heed_ions_mean=float(ni.mean()),heed_ions_sem=float(ni.std(ddof=1)/np.sqrt(len(ni))),
                heed_reported_e_mean=float(stat.reported_electrons.mean()),heed_kept_mean=float(stat.kept_electrons.mean()),
                heed_zero_ion_fraction=float((ni==0).mean()),heed_ion_centroid_mm=coords.mean(axis=0).tolist() if len(coords) else None,
                heed_ion_rms_mm=coords.std(axis=0).tolist() if len(coords) else None)
            for rep in range(N):
                seed=1+int(hashlib.sha256(f"g4-electron-box-20261205|{ident}|{rep}".encode()).hexdigest()[:12],16)%1999000000
                while seed in used:seed=seed%1999000000+1
                used.add(seed);jobs.append(dict(node=node,rep=rep,seed=seed,E_eV=E,v_mm=v,dv=dv))
    js=pd.DataFrame(jobs);js.insert(0,"event",np.arange(len(js)))
    old=R/"g4_electron_box_v1"
    previous=json.loads((old/"plan.json").read_text())
    need(previous["configs"]=={k:list(v) for k,v in CONFIGS.items()} and previous["N"]==N,"v1 config mismatch")
    prior_jobs=pd.read_csv(old/"jobs.csv",float_precision="round_trip")
    need(js.equals(prior_jobs),"v1 job list mismatch")
    need(sha(old/"jobs.txt")==previous["source_sha256"][str(old/"jobs.txt")],"v1 job hash mismatch")
    prior_log=(old/"BASELINE/run.log").read_text()
    need("G4_BOX_COMPLETE 2304" in prior_log and "LOWEST_ELECTRON_EV 1000" in prior_log and "BOX_CUTS_EV" not in prior_log,"v1 expected provenance failure")
    prior_files={name:sha(old/"BASELINE"/name) for name in ("g4_steps.csv","g4_secondaries.csv","run.log")}
    out.mkdir();(out/"ldd.txt").write_text(ldd.stdout+ldd.stderr)
    js.to_csv(out/"jobs.csv",index=False)
    js[["node","rep","seed","E_eV","v_mm","dv"]].to_csv(out/"jobs.txt",sep=" ",header=False,index=False)
    need(sha(out/"jobs.txt")==sha(old/"jobs.txt"),"job text changed")
    PL.jwrite(out/"plan.json",dict(status="DIAGNOSTIC_PLAN",prior_baseline_sha256=prior_files,prior_plan_sha256=sha(old/"plan.json"),configs=CONFIGS,energies_eV=ENERGIES,geometries=GEOMS,N=N,
        proxy_W_eV=W,reference=refs,source_sha256={str(f):sha(f) for f in (binary,h/"summary.json",spatial,out/"jobs.txt",Path(__file__).resolve())},
        gates="All events, every track consecutive steps, complete secondary census, finite/nonnegative quantities, initial state agreement; electron/gamma energy balance abs residual <=max(.1eV,1e-6 E) on every event reported. No physical equivalence gate. Same seed list across settings for sensitivity, not matched microscopic trajectories. Electron-only gas-world box, no E/B, no physical walls, no PAI or VMC special cuts. Compare total gas Edep/28.4 eV (diagnostic proxy, not ion count) vs existing Heed reported ion mean; pooled Edep-weighted midpoint/endpoint/straight-segment moments vs Heed ion positions. Independently sampled reference; 32 Heed draws per node."))
    rows=[];raw={};effective_settings={};baseline_replay={};t0=time.perf_counter()
    for name,cfg in CONFIGS.items():
        d=out/name;d.mkdir();prefix=d/"g4"
        with (d/"run.log").open("w") as log:
            rc=subprocess.run([str(binary),str(out/"jobs.txt"),*map(str,cfg),str(prefix)],stdout=log,stderr=subprocess.STDOUT,timeout=1800).returncode
        trace=(d/"run.log").read_text(errors="replace")
        need(rc==0 and f"G4_BOX_COMPLETE {len(js)}" in trace,"transport failed: "+str(d/"run.log"))
        setting=re.findall(r"^BOX_VERSION (.*?) LOWEST_ELECTRON_EV ([0-9.eE+-]+)$",trace,re.M)
        cuts=re.findall(r"^BOX_CUTS_EV gamma=([0-9.eE+-]+) electron=([0-9.eE+-]+) positron=([0-9.eE+-]+)$",trace,re.M)
        ranges=re.findall(r"^BOX_RANGE_CUTS_MM gamma=([0-9.eE+-]+) electron=([0-9.eE+-]+) positron=([0-9.eE+-]+)$",trace,re.M)
        need(len(setting)==1 and len(cuts)==len(ranges)==1 and np.isclose(float(setting[0][1]),cfg[3],rtol=1e-6),"actual EM settings not confirmed")
        actual_cuts=np.asarray(cuts,dtype=float);actual_ranges=np.asarray(ranges,dtype=float)
        need(np.isfinite(actual_cuts).all() and (actual_cuts>0).all() and np.allclose(actual_ranges,cfg[1],rtol=1e-9,atol=1e-12),"gas cut table invalid")
        effective_settings[name]=dict(version=setting[0][0],lowest_electron_eV=float(setting[0][1]),gas_cut_energies_eV=actual_cuts.tolist(),gas_range_cuts_mm=actual_ranges.tolist())
        if name=="BASELINE":
            baseline_replay={f:dict(v1_sha256=prior_files[f],v2_sha256=sha(d/f),byte_identical=prior_files[f]==sha(d/f)) for f in ("g4_steps.csv","g4_secondaries.csv")}
            PL.jwrite(out/"baseline_replay.json",baseline_replay)
            print("BASELINE replay parity",json.dumps(baseline_replay),flush=True)
        p=d/"g4_steps.csv";q=d/"g4_secondaries.csv"
        st=pd.read_csv(p,float_precision="round_trip");sec=pd.read_csv(q,float_precision="round_trip")
        need(set(st.event)==set(js.event) and not st.duplicated(["event","track","step"]).any(),"event/step census")
        need(np.isfinite(st.select_dtypes(include=[np.number])).all().all(),"nonfinite steps")
        need((st[["T0_eV","T1_eV","length_mm","edep_eV","niel_eV","n_secondary","secondary_KE_eV"]]>=0).all().all(),"negative step values")
        need((st.t1_ns>=st.t0_ns).all(),"time ordering")
        track=st.groupby(["event","track"],sort=False).step.agg(["min","max","count"])
        need((track["min"]==1).all() and (track["max"]==track["count"]).all(),"nonconsecutive steps")
        prim=st[(st.track==1)&(st.step==1)].sort_values("event")
        need(len(prim)==len(js) and (prim.parent==0).all() and (prim.pdg==11).all() and np.allclose(prim.T0_eV,js.E_eV,atol=1e-7,rtol=1e-12),"primary energy/identity")
        need(np.allclose(prim.u0,.75,atol=1e-8) and np.allclose(prim.v0,js.v_mm,atol=1e-8) and np.allclose(prim.w0,0,atol=1e-8),"primary coordinates")
        need(np.array_equal(prim.node,js.node) and np.array_equal(prim.rep,js.rep),"job identity")
        need(not sec.duplicated(["event","parent_track","parent_step","ordinal"]).any(),"secondary identity")
        ss=sec.groupby(["event","parent_track","parent_step"]).agg(n=("ordinal","size"),E=("kinetic_eV","sum"))
        ix=st.set_index(["event","track","step"])
        need(ss.index.isin(ix.index).all(),"orphan secondary births")
        need(np.array_equal(ss.n.reindex(ix.index,fill_value=0),ix.n_secondary) and np.allclose(ss.E.reindex(ix.index,fill_value=0).to_numpy(float),ix.secondary_KE_eV,rtol=1e-12,atol=1e-8),"secondary census")
        st["escape_eV"]=st.T1_eV.where(st.world_exit==1,0.)
        st["primary_length_mm"]=st.length_mm.where(st.track==1,0.)
        st["non_e_gamma"]=~st.pdg.isin([11,22])
        st["step_limit_exceeded"]=(st.pdg==11)&(cfg[0]>0)&(st.length_mm>cfg[0]+1e-6)
        ev=st.groupby("event").agg(edep_eV=("edep_eV","sum"),niel_eV=("niel_eV","sum"),escape_eV=("escape_eV","sum"),steps=("step","size"),primary_length_mm=("primary_length_mm","sum"),non_e_gamma=("non_e_gamma","sum"),step_limit_exceeded=("step_limit_exceeded","sum")).reset_index().merge(js,on="event",validate="one_to_one")
        ev["energy_residual_eV"]=ev.E_eV-ev.edep_eV-ev.escape_eV
        ev["balance_ok"]=(ev.non_e_gamma==0)&(ev.energy_residual_eV.abs()<=np.maximum(.1,1e-6*ev.E_eV))
        ev["ion_proxy"]=ev.edep_eV/W
        ev.to_csv(d/"events.csv",index=False)
        for node,g in ev.groupby("node"):
            hnode=refs[int(node)];x=st[(st.node==node)&(st.edep_eV>0)]
            wt=x.edep_eV.to_numpy(float);E=float(wt.sum())
            a0=x[["u0","v0","w0"]].to_numpy(float);a1=x[["u1","v1","w1"]].to_numpy(float)
            mid=(a0+a1)/2
            def moments(coords,extra=None):
                if not E:return None,None
                mu=np.average(coords,weights=wt,axis=0)
                v=np.average((coords-mu)**2,weights=wt,axis=0)
                if extra is not None:v+=np.average(extra,weights=wt,axis=0)
                return mu.tolist(),np.sqrt(v).tolist()
            mc,mr=moments(mid);pc,pr=moments(a1);lc,lr=moments(mid,(a1-a0)**2/12)
            v=dict(config=name,node=int(node),**hnode,g4_N=len(g),edep_mean_eV=float(g.edep_eV.mean()),
                edep_sem_eV=float(g.edep_eV.sem()),escape_mean_eV=float(g.escape_eV.mean()),niel_mean_eV=float(g.niel_eV.mean()),
                edep_zero_fraction=float((g.edep_eV==0).mean()),proxy_mean=float(g.ion_proxy.mean()),proxy_sem=float(g.ion_proxy.sem()),
                primary_length_mean_mm=float(g.primary_length_mm.mean()),mean_steps=float(g.steps.mean()),
                energy_balance_failed=int((~g.balance_ok).sum()),max_abs_residual_eV=float(g.energy_residual_eV.abs().max()),
                step_limit_exceeded=int(g.step_limit_exceeded.sum()),midpoint_centroid_mm=mc,midpoint_rms_mm=mr,
                endpoint_centroid_mm=pc,endpoint_rms_mm=pr,segment_centroid_mm=lc,segment_rms_mm=lr)
            v["proxy_over_heed_ion_mean"]=v["proxy_mean"]/v["heed_ions_mean"] if v["heed_ions_mean"] else None
            rows.append(v)
        for f in d.iterdir():
            if f.is_file():raw[str(f.relative_to(out))]=sha(f)
        print(name,"events",len(ev),"balance_failed",int((~ev.balance_ok).sum()),"step_limit_exceeded",int(ev.step_limit_exceeded.sum()),flush=True)
        print("\n".join(l for l in trace.splitlines() if l.startswith("BOX_")),flush=True)
        pd.DataFrame(rows).to_csv(out/"nodes_progress.csv",index=False)
    tab=pd.DataFrame(rows);tab.to_csv(out/"nodes.csv",index=False)
    PL.jwrite(out/"summary.json",dict(status="G4_HEED_BOX_TRANSPORT_DIAGNOSTIC_NOT_SOURCE_VALIDATION",configs=CONFIGS,
        effective_settings=effective_settings,baseline_replay=baseline_replay,events=len(js)*len(CONFIGS),nodes=len(rows),seconds=time.perf_counter()-t0,energy_balance_failed=int(tab.energy_balance_failed.sum()),
        step_limit_exceeded=int(tab.step_limit_exceeded.sum()),plan_sha256=sha(out/"plan.json"),raw_sha256=raw,nodes_data=rows))
    print(tab[["config","E_eV","geometry","edep_mean_eV","escape_mean_eV","proxy_mean","heed_ions_mean","proxy_over_heed_ion_mean","energy_balance_failed"]].to_string(index=False))
    print("REPORT",out/"summary.json")
if __name__=="__main__":main()
