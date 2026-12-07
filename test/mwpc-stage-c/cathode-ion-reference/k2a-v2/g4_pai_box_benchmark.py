#!/usr/bin/env python3
"""Gas-only PAI/PAIphoton transport and cost pilot. Not a Heed handoff or ion-pair model."""
import argparse, hashlib, json, platform, re, subprocess, time
from pathlib import Path
import numpy as np
import pandas as pd
from electron_heed_domain_scan import PL, need, sha
from g4_electron_box_benchmark import ENERGIES, GEOMS, CONFIGS, W

MODELS = ("STANDARD", "PAI", "PAIphoton")
CFG = CONFIGS["CUT_REFINED"]
PHYS = ["event","node","rep","E_eV","edep_eV","escape_eV","niel_eV",
        "primary_length_mm","steps","secondaries","e_secondaries","non_e_gamma",
        "limit_violations","sum_u","sum_v","sum_w","sum_u2","sum_v2","sum_w2"]

def timing(x):
    return dict(mean=float(x.mean()),p50=float(x.quantile(.5)),p95=float(x.quantile(.95)),
                p99=float(x.quantile(.99)),maximum=float(x.max()),sum=float(x.sum()))

def effective_ionisation_models(trace, model):
    """Verify the built e-/e+ eIoni tables, not the configuration request."""
    result={}
    units={"eV":1.,"keV":1e3,"MeV":1e6,"GeV":1e9,"TeV":1e12}
    for particle in ("e-","e+"):
        blocks=re.findall(r"^eIoni:\s+for "+re.escape(particle)+r"\s+[^\n]*\n(.*?)^### G4VEnergyLossProcess::BuildPhysicsTable\(\) done for eIoni and particle "+re.escape(particle)+r"(?:\s|$)",trace,re.M|re.S)
        need(len(blocks)==1,"missing or ambiguous built eIoni table for "+particle)
        block=blocks[0]
        need(re.search(r"EM models for the G4Region\s+DefaultRegionForTheWorld\s+=",block) is not None,"missing gas-world model table")
        rows=re.findall(r"^\s*([A-Za-z0-9_]+)\s*:\s*Emin=\s*([0-9.eE+-]+)\s*(eV|keV|MeV|GeV|TeV)\s+Emax=\s*([0-9.eE+-]+)\s*(eV|keV|MeV|GeV|TeV)",block,re.M)
        need(bool(rows),"missing effective model ranges "+particle)
        models=[dict(name=n,emin_eV=float(lo)*units[lu],emax_eV=float(hi)*units[hu]) for n,lo,lu,hi,hu in rows]
        expected={"STANDARD":"MollerBhabha","PAI":"PAIModel","PAIphoton":"PAIPhotModel"}[model] if particle=="e-" else "MollerBhabha"
        found=[m for m in models if m["name"]==expected]
        need(len(found)==1 and found[0]["emin_eV"]<=min(ENERGIES) and found[0]["emax_eV"]>=max(ENERGIES),"expected model does not cover injection energies: "+particle+" "+str(models))
        if expected!="MollerBhabha":
            need(np.isclose(found[0]["emin_eV"],110.,rtol=.01),"PAI effective lower boundary differs from 110 eV: "+str(models))
            base=[m for m in models if m["name"]=="MollerBhabha"]
            need(len(base)==1 and base[0]["emin_eV"]<=100. and np.isclose(base[0]["emax_eV"],110.,rtol=.01),"standard low-energy fallback not established: "+str(models))
            need(not any(m["name"] in ("PAIModel","PAIPhotModel") and m["name"]!=expected for m in models),"unexpected alternative PAI model")
        else:
            need(not any(m["name"] in ("PAIModel","PAIPhotModel") for m in models),"unexpected PAI in "+particle)
        result[particle]=models
    return result

def audit_detail(d, ev, jobs):
    st=pd.read_csv(d/"g4_steps.csv",float_precision="round_trip")
    sec=pd.read_csv(d/"g4_secondaries.csv",float_precision="round_trip")
    need(set(st.event)==set(jobs.event) and not st.duplicated(["event","track","step"]).any(),"detail step census")
    need(np.isfinite(st.select_dtypes(include=[np.number])).all().all(),"nonfinite steps")
    need((st[["T0_eV","T1_eV","length_mm","edep_eV","niel_eV","n_secondary","secondary_KE_eV"]]>=0).all().all(),"negative steps")
    need((st.t1_ns>=st.t0_ns).all(),"step time ordering")
    counts=st.groupby(["event","track"]).step.agg(["min","max","count"])
    need((counts["min"]==1).all() and (counts["max"]==counts["count"]).all(),"nonconsecutive steps")
    prim=st[(st.track==1)&(st.step==1)].sort_values("event")
    need(len(prim)==len(jobs) and (prim.parent==0).all() and (prim.pdg==11).all(),"primary census")
    for field in ("event","node","rep"):
        need(np.array_equal(prim[field],jobs[field]),"primary identity "+field)
    need(np.allclose(prim.T0_eV,jobs.E_eV,rtol=1e-12,atol=1e-7),"primary energy")
    need(np.allclose(prim.u0,.75,atol=1e-8) and np.allclose(prim.v0,jobs.v_mm,atol=1e-8) and np.allclose(prim.w0,0,atol=1e-8),"primary position")
    need(not sec.duplicated(["event","parent_track","parent_step","ordinal"]).any(),"secondary duplicate")
    need(np.isfinite(sec.select_dtypes(include=[np.number])).all().all() and (sec.kinetic_eV>=0).all(),"secondary values")
    ix=st.set_index(["event","track","step"])
    ss=sec.groupby(["event","parent_track","parent_step"]).agg(n=("ordinal","size"),E=("kinetic_eV","sum"))
    need(ss.index.isin(ix.index).all(),"orphan secondary")
    need(np.array_equal(ss.n.reindex(ix.index,fill_value=0),ix.n_secondary),"secondary count")
    need(np.allclose(ss.E.reindex(ix.index,fill_value=0).to_numpy(float),ix.secondary_KE_eV,rtol=1e-12,atol=1e-8),"secondary energy")
    st["escape"]=st.T1_eV.where(st.world_exit==1,0.)
    st["path"]=st.length_mm.where(st.track==1,0.)
    st["bad"]=~st.pdg.isin([11,22])
    st["limitbad"]=(st.pdg==11)&(st.length_mm>CFG[0]+1e-6)
    for c in "uvw":
        mid=(st[c+"0"]+st[c+"1"])/2
        st["sum_"+c]=st.edep_eV*mid
        st["sum_"+c+"2"]=st.edep_eV*mid**2
    g=st.groupby("event").agg(edep_eV=("edep_eV","sum"),escape_eV=("escape","sum"),niel_eV=("niel_eV","sum"),
        primary_length_mm=("path","sum"),steps=("step","size"),secondaries=("n_secondary","sum"),
        non_e_gamma=("bad","sum"),limit_violations=("limitbad","sum"),
        **{c:(c,"sum") for c in ("sum_u","sum_v","sum_w","sum_u2","sum_v2","sum_w2")})
    g["e_secondaries"]=sec[sec.pdg==11].groupby("event").size().reindex(g.index,fill_value=0)
    ref=ev.set_index("event").loc[g.index]
    for c in g:
        need(np.allclose(g[c],ref[c],rtol=1e-11,atol=1e-7),"detail aggregate mismatch "+c)
    return dict(steps=len(st),secondary_births=len(sec),reconstructed_event_aggregates=True)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    ap.add_argument("--bin",type=Path,required=True)
    ap.add_argument("--n",type=int,default=64,help="fresh draws per energy/geometry")
    ap.add_argument("--tag",default="v2")
    ap.add_argument("--replay-tag",help="reuse the exact hash-verified jobs of an earlier pilot")
    a=ap.parse_args()
    need(re.fullmatch(r"[A-Za-z0-9_-]+",a.tag) is not None and 8<=a.n<=2048,"invalid tag or sample size")
    R=a.root.resolve();binary=a.bin.resolve();out=R/("g4_pai_box_"+a.tag)
    need(not out.exists(),"refusing overwrite")
    need(binary.is_file() and binary.name=="mwpc_g4_pai_box_v1","wrong executable")
    need(Path("/usr/bin/time").is_file(),"GNU time required")
    old=R/"g4_electron_box_v2";summary=json.loads((old/"summary.json").read_text())
    need(summary["events"]==9216 and summary["energy_balance_failed"]==0 and summary["step_limit_exceeded"]==0,"historical control not passed")
    need(sha(old/"plan.json")==summary["plan_sha256"],"historical plan hash")
    oldplan=json.loads((old/"plan.json").read_text())
    need(sha(old/"jobs.txt")==oldplan["source_sha256"][str(old/"jobs.txt")],"historical jobs hash")
    oldseeds=set(pd.read_csv(old/"jobs.txt",sep=r"\s+",header=None)[2])
    if a.replay_tag:
        need(re.fullmatch(r"[A-Za-z0-9_-]+",a.replay_tag) is not None and a.replay_tag!=a.tag,"invalid replay tag")
    seed_tag=a.replay_tag or a.tag
    jobs=[]; nodes={}; seeds=set()
    for E in ENERGIES:
        for geom,v,dv in GEOMS:
            node=len(nodes);nodes[node]=(E,geom)
            for rep in range(a.n):
                seed=1+int(hashlib.sha256(f"g4-pai-box-20261207|{seed_tag}|{E}|{geom}|{rep}".encode()).hexdigest()[:12],16)%1999000000
                while seed in seeds or seed in oldseeds:seed=seed%1999000000+1
                seeds.add(seed);jobs.append((node,rep,seed,E,v,dv))
    js=pd.DataFrame(jobs,columns=["node","rep","seed","E_eV","v_mm","dv"])
    js.insert(0,"event",np.arange(len(js)))
    replay=None
    if a.replay_tag:
        previous=R/("g4_pai_box_"+a.replay_tag)
        pp=json.loads((previous/"plan.json").read_text())
        need(pp["draws_per_node"]==a.n and pp["jobs"]==len(js),"replay job count mismatch")
        for name in ("jobs.csv","jobs.txt"):
            q=previous/name
            need(sha(q)==pp["source_sha256"][str(q)],"replay input hash "+name)
        prior_jobs=pd.read_csv(previous/"jobs.csv",float_precision="round_trip")
        need(js.equals(prior_jobs),"replay jobs mismatch")
        replay=dict(tag=a.replay_tag,plan_sha256=sha(previous/"plan.json"),jobs_sha256=sha(previous/"jobs.txt"))
    ldd=subprocess.run(["ldd",str(binary)],capture_output=True,text=True,check=True)
    need("not found" not in ldd.stdout+ldd.stderr,"missing libraries")
    out.mkdir();(out/"ldd.txt").write_text(ldd.stdout+ldd.stderr)
    js.to_csv(out/"jobs.csv",index=False)
    js.iloc[:,1:].to_csv(out/"jobs.txt",sep=" ",header=False,index=False)
    if replay:
        need(sha(out/"jobs.txt")==replay["jobs_sha256"],"replay job text mismatch")
    src=Path(__file__).resolve()
    plan=dict(status="PAI_TRANSPORT_COST_PILOT",models=MODELS,settings=CFG,draws_per_node=a.n,
        order="SUMMARY repeat1 all models; DETAIL all models; SUMMARY repeat2 reversed models",
        jobs=len(js),unique_seed_count=len(seeds),historical_seed_overlap=len(seeds&oldseeds),replay=replay,
        machine=platform.uname()._asdict(),source_sha256={str(f):sha(f) for f in
        (binary,src,src.parent/"pai-transport-benchmark/g4_pai_box.cc",src.parent/"pai-transport-benchmark/CMakeLists.txt",
         old/"summary.json",old/"plan.json",out/"jobs.csv",out/"jobs.txt")},
        caveat="G4 gas world, e- only, no Heed, no W/Fano or primary-electron prediction. Same G4 jobs across arms for cost and output-mode parity; not matched microscopic trajectories. Edep/28.4 eV is diagnostic only.")
    PL.jwrite(out/"plan.json",plan)
    rows=[]; perf=[]; raw={}; refs={}
    schedule=[(m,"SUMMARY","s1") for m in MODELS]+[(m,"DETAIL","d1") for m in MODELS]+[(m,"SUMMARY","s2") for m in reversed(MODELS)]
    for model,mode,repeat in schedule:
        d=out/f"{model}_{repeat}";d.mkdir()
        with (d/"run.log").open("w") as log:
            cmd=["/usr/bin/time","-f","elapsed_s=%e user_s=%U sys_s=%S peak_rss_kb=%M","-o",str(d/"process_time.txt"),
                 str(binary),str(out/"jobs.txt"),*map(str,CFG),str(d/"g4"),model,mode]
            t0=time.perf_counter()
            rc=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,timeout=1800).returncode
            wall=time.perf_counter()-t0
        trace=(d/"run.log").read_text(errors="replace")
        need(rc==0 and f"G4_BOX_COMPLETE {len(js)}" in trace,"run failed "+str(d))
        need(f"BOX_REQUESTED_MODEL {model} MODE {mode}" in trace,"model request missing")
        need("ActivatePAI::GetRegion fails" not in trace and "ActivatePAI::FindParticle fails" not in trace,"PAI activation failure")
        activations=effective_ionisation_models(trace,model)
        setting=re.findall(r"^BOX_VERSION (.*?) LOWEST_ELECTRON_EV ([0-9.eE+-]+)$",trace,re.M)
        cuts=re.findall(r"^BOX_CUTS_EV gamma=([0-9.eE+-]+) electron=([0-9.eE+-]+) positron=([0-9.eE+-]+)$",trace,re.M)
        ranges=re.findall(r"^BOX_RANGE_CUTS_MM gamma=([0-9.eE+-]+) electron=([0-9.eE+-]+) positron=([0-9.eE+-]+)$",trace,re.M)
        ts=re.findall(r"^BOX_TIMING ([0-9.eE+-]+) ([0-9.eE+-]+) ([0-9.eE+-]+) ([0-9.eE+-]+)$",trace,re.M)
        need(len(setting)==len(cuts)==len(ranges)==len(ts)==1,"effective settings/timing missing")
        need(np.isclose(float(setting[0][1]),CFG[3]) and np.allclose(np.asarray(ranges,float),CFG[1]),"requested/effective config mismatch")
        need(np.allclose(np.asarray(cuts,float),100.,rtol=1e-6),"converted gas cut differs from historical refined control")
        ev=pd.read_csv(d/"g4_events.csv",float_precision="round_trip")
        need(list(ev.columns)==PHYS+["wall_ms","cpu_ms"],"event schema")
        need(len(ev)==len(js) and np.isfinite(ev.to_numpy(float)).all(),"event census/finiteness")
        for k in ("event","node","rep","E_eV"):
            need(np.array_equal(ev[k],js[k]),"job mismatch "+k)
        need((ev[["edep_eV","escape_eV","niel_eV","primary_length_mm","steps","secondaries","e_secondaries","wall_ms","cpu_ms"]]>=0).all().all(),"negative event values")
        residual=ev.E_eV-ev.edep_eV-ev.escape_eV
        failures=int(((residual.abs()>np.maximum(.1,1e-6*ev.E_eV))|(ev.non_e_gamma!=0)).sum())
        limitbad=int(ev.limit_violations.sum())
        detail=audit_detail(d,ev,js) if mode=="DETAIL" else None
        if repeat=="s1":refs[model]=ev[PHYS].copy()
        prior_parity=None
        if replay and repeat=="s1" and model=="STANDARD":
            prev=pd.read_csv(previous/"STANDARD_s1/g4_events.csv",float_precision="round_trip")
            progress=json.loads((previous/"progress.json").read_text())
            need(sha(previous/"STANDARD_s1/g4_events.csv")==progress["raw_sha256"]["STANDARD_s1/g4_events.csv"],"old standard raw hash")
            prior_parity=ev[PHYS].equals(prev[PHYS])
            need(prior_parity,"STANDARD physics changed from prior pilot")
        parity=ev[PHYS].equals(refs[model])
        resource={k:float(v) for k,v in re.findall(r"(\w+)=([0-9.]+)",(d/"process_time.txt").read_text())}
        need(set(resource)=={"elapsed_s","user_s","sys_s","peak_rss_kb"},"process resource timing missing")
        initwall,initcpu,beamwall,beamcpu=map(float,ts[0])
        perf.append(dict(model=model,mode=mode,repeat=repeat,events=len(ev),energy_failures=failures,
            max_abs_residual_eV=float(residual.abs().max()),limit_violations=limitbad,output_mode_exact_parity=parity,
            detail_audit=detail,prior_standard_exact_parity=prior_parity,version=setting[0][0],effective_ionisation_models=activations,init_wall_s=initwall,init_cpu_s=initcpu,
            beam_wall_s=beamwall,beam_cpu_s=beamcpu,process_wall_s=wall,**resource,
            event_wall_ms=timing(ev.wall_ms),event_cpu_ms=timing(ev.cpu_ms),
            bytes=sum(f.stat().st_size for f in d.iterdir())))
        for node,g in ev.groupby("node"):
            E,geom=nodes[int(node)];dep=g.edep_eV.sum()
            mu=[float(g["sum_"+c].sum()/dep) for c in "uvw"] if dep else [None]*3
            rms=[float(np.sqrt(max(0.,g["sum_"+c+"2"].sum()/dep-mu[i]**2))) for i,c in enumerate("uvw")] if dep else [None]*3
            rows.append(dict(model=model,mode=mode,repeat=repeat,node=int(node),E_eV=E,geometry=geom,n=len(g),
                edep_mean_eV=float(g.edep_eV.mean()),edep_sem_eV=float(g.edep_eV.sem()),escape_mean_eV=float(g.escape_eV.mean()),
                proxy_mean=float(g.edep_eV.mean()/W),zero_edep_fraction=float((g.edep_eV==0).mean()),
                full_deposit_fraction=float((g.escape_eV<=.1).mean()),mean_steps=float(g.steps.mean()),
                mean_e_secondaries=float(g.e_secondaries.mean()),midpoint_centroid_mm=mu,midpoint_rms_mm=rms,
                event_wall_ms=timing(g.wall_ms),event_cpu_ms=timing(g.cpu_ms)))
        for f in d.iterdir():
            if f.is_file():raw[str(f.relative_to(out))]=sha(f)
        PL.jwrite(out/"progress.json",dict(performance=perf,raw_sha256=raw))
        print(model,repeat,"balance failures",failures,"limit failures",limitbad,"parity",parity,
              "beam CPU s",beamcpu,"event wall ms",timing(ev.wall_ms),"RSS kB",resource["peak_rss_kb"],flush=True)
        need(failures==limitbad==0 and parity,"physical accounting or replay gate failed; preserve outputs")
    tab=pd.DataFrame(rows);tab.to_csv(out/"nodes.csv",index=False)
    PL.jwrite(out/"summary.json",dict(status="PAI_TRANSPORT_COST_DIAGNOSTIC_COMPLETE_NOT_IONISATION_VALIDATION",
        plan_sha256=sha(out/"plan.json"),performance=perf,raw_sha256=raw,nodes_sha256=sha(out/"nodes.csv")))
    print(tab[tab.repeat=="s1"][["model","E_eV","geometry","edep_mean_eV","edep_sem_eV","mean_e_secondaries"]].to_string(index=False))
    print("REPORT",out/"summary.json")
if __name__=="__main__":main()
