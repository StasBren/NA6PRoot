#!/usr/bin/env python3
"""P1 v2 gated recovery, fixed gas box; preserve all v1 artifacts."""
import argparse,json,re,subprocess,time,hashlib,signal,shutil
from pathlib import Path
import numpy as np
import pandas as pd
from electron_heed_domain_scan import PL,need,sha
from g4_pai_box_benchmark import CFG,PHYS,audit_detail,timing
from g4_pai_box_recover import run_wait4
from edep_source_screen import placements,keep,measures,statistics
from edep_wire_diagnostic import pools,evaluate
from edep_lut2_birth_screen import pool_arrays,aggregates,candidate,reference
from full_crossing_lut2_validation import lut_paths
ARMS=("URBAN_MB","URBAN_PEN","SS_MB","SS_PEN")
NODES=((3000,"NEAR_EXIT_OUTWARD",2.9,1.),(5000,"EDGE_OUT",2.7,1.),
       (8000,"EDGE_OUT",2.7,1.),(8000,"CENTER_OBLIQUE",0.,.5),
       (8000,"MIDGAP_OBLIQUE_OUT",1.5,2**-.5),(10000,"CENTER_PARALLEL",0.,0.),
       (1000,"CENTER_NORMAL",0.,1.),(3000,"CENTER_NORMAL",0.,1.))
METRICS=("edep_eV","contained","escape_eV","primary_length_mm","N_mean","birth_mean","zero_birth_prob",
         "nearest_multiwire","avalanche_multiwire","rms_u_mm","rms_v_mm","rms_w_mm")
B=4000
CONTROL="URBAN_MB_I1896"
RUN_ARMS=(*ARMS,CONTROL)
RAW=("g4_events.csv","g4_steps.csv","g4_secondaries.csv")
def execute(exe,d,arm,js):
    try:
        r=run_wait4([str(exe),str(d/"jobs.txt"),*map(str,CFG),str(d/"g4"),arm,"DETAIL"],d/"run.log",timeout=3600)
    except Exception:
        if (d/"run.log").is_file():print("\n".join((d/"run.log").read_text(errors="replace").splitlines()[-60:]),flush=True)
        raise
    rc=r["returncode"]
    if rc<0:
        try:r["signal"]=signal.Signals(-rc).name
        except ValueError:r["signal"]="UNKNOWN_SIGNAL_"+str(-rc)
    PL.jwrite(d/"process_time.json",r)
    if rc:
        print("\n".join((d/"run.log").read_text(errors="replace").splitlines()[-60:]),flush=True)
        raise RuntimeError(f"transport failed {arm}: rc={rc} {r.get('signal','')} log={d/'run.log'}")
    try:ev,st,report=verify(d,arm,js)
    except Exception:
        print("\n".join((d/"run.log").read_text(errors="replace").splitlines()[-60:]),flush=True)
        raise
    return ev,st,dict(arm=arm,**r,**report)
def write_jobs(d,js):
    d.mkdir();js.to_csv(d/"jobs.csv",index=False);js.iloc[:,1:].to_csv(d/"jobs.txt",sep=" ",header=False,index=False)
def physical_event_bytes(f):
    # Do not parse/reformat archived decimal strings. Remove only measured timing.
    lines=f.read_bytes().splitlines()
    need(lines and lines[0].split(b",")[-2:]==[b"wall_ms",b"cpu_ms"],"event timing schema")
    need(all(len(l.split(b","))==len(PHYS)+2 for l in lines),"event column count")
    return b"\n".join(l.rsplit(b",",2)[0] for l in lines)+b"\n"
def baseline_parity(old,new):
    checks={f:dict(v1_sha256=sha(old/f),v2_sha256=sha(new/f),byte_equal=sha(old/f)==sha(new/f)) for f in RAW}
    checks["g4_events.csv"]["physics_bytes_equal"]=physical_event_bytes(old/"g4_events.csv")==physical_event_bytes(new/"g4_events.csv")
    return checks
def verify(d,arm,jobs):
    tr=(d/"run.log").read_text(errors="replace")
    need(f"G4_BOX_COMPLETE {len(jobs)}" in tr and f"BOX_REQUESTED_MODEL {arm} MODE DETAIL" in tr,"run census")
    need("geant4-11-04-patch-02" in tr.lower(),"version")
    inv=re.findall(r"^P1_PROCESS_INVENTORY (.*)$",tr,re.M)
    need(len(inv)==1,"e- process inventory missing")
    names=inv[0].split();single=arm.startswith("SS_")
    need(names.count("eIoni")==1 and names.count("CoulombScat")==1 and names.count("msc")==int(not single),"e- process inventory "+str(names))
    blocks=re.findall(r"^eIoni:\s+for e-\s+[^\n]*\n(.*?)^### G4VEnergyLossProcess::BuildPhysicsTable\(\) done for eIoni and particle e-(?:\s|$)",tr,re.M|re.S)
    need(len(blocks)==1,"missing e- effective ionisation table")
    block=blocks[0]
    need("DefaultRegionForTheWorld" in block and "MollerBhabha" in block,"missing MB")
    need(("PenIoni" in block)==arm.endswith("_PEN"),"effective Penelope mismatch")
    # Other particles retain MSC; only e- must have no MSC table in SS.
    need(names==(["Transportation","eIoni","eBrem","CoulombScat"] if single else ["Transportation","msc","eIoni","eBrem","CoulombScat"]),"unexpected electron process order/inventory")
    msc_lines=[l for l in tr.splitlines() if re.search(r"(?:msc|G4VMultipleScattering).*?(?:particle\s+|for\s+)(?:e-)(?=\s|$|[,;:])",l,re.I)]
    if single:
        need(not msc_lines,"e- MSC table preparation in SS: "+str(msc_lines))
        need(re.search("DPWA",tr,re.I) is not None,"DPWA model not logged")
    else:need("UrbanMsc" in tr,"Urban model not logged")
    iv=re.findall(r"^P1_GAS_I_EV ([0-9.eE+-]+)$",tr,re.M)
    need(len(iv)==1 and np.isclose(float(iv[0]),189.6 if arm==CONTROL else 146.4767259946801,rtol=1e-8,atol=1e-8),"gas I mismatch")
    ranges_model=re.findall(r"^\s*(PenIoni|MollerBhabha)\s*:\s*Emin=\s*([0-9.eE+-]+)\s*(eV|keV|MeV|GeV|TeV)\s+Emax=\s*([0-9.eE+-]+)\s*(eV|keV|MeV|GeV|TeV)",block,re.M)
    unit={"eV":1,"keV":1e3,"MeV":1e6,"GeV":1e9,"TeV":1e12}
    bounds={k:(float(lo)*unit[lu],float(hi)*unit[hu]) for k,lo,lu,hi,hu in ranges_model}
    need(len(bounds)==len(ranges_model),"ambiguous ionisation model ranges")
    if arm.endswith("_PEN"):
        need(set(bounds)=={"PenIoni","MollerBhabha"} and bounds["PenIoni"][0]<=100 and np.isclose(bounds["PenIoni"][1],1e5) and np.isclose(bounds["MollerBhabha"][0],1e5) and bounds["MollerBhabha"][1]>1e5,"Penelope/MB fallback bounds")
    else:need(set(bounds)=={"MollerBhabha"} and bounds["MollerBhabha"][0]<=100 and bounds["MollerBhabha"][1]>=1e5,"MB bounds")
    settings=re.findall(r"^BOX_VERSION (.*?) LOWEST_ELECTRON_EV ([0-9.eE+-]+)$",tr,re.M)
    cuts=re.findall(r"^BOX_CUTS_EV gamma=([0-9.eE+-]+) electron=([0-9.eE+-]+) positron=([0-9.eE+-]+)$",tr,re.M)
    ranges=re.findall(r"^BOX_RANGE_CUTS_MM gamma=([0-9.eE+-]+) electron=([0-9.eE+-]+) positron=([0-9.eE+-]+)$",tr,re.M)
    ts=re.findall(r"^BOX_TIMING ([0-9.eE+-]+) ([0-9.eE+-]+) ([0-9.eE+-]+) ([0-9.eE+-]+)$",tr,re.M)
    need(len(settings)==len(cuts)==len(ranges)==len(ts)==1 and np.isclose(float(settings[0][1]),100)
         and np.allclose(np.asarray(cuts,float),100) and np.allclose(np.asarray(ranges,float),.01),"actual cuts")
    ev=pd.read_csv(d/"g4_events.csv",float_precision="round_trip")
    need(list(ev.columns)==PHYS+["wall_ms","cpu_ms"] and len(ev)==len(jobs) and np.isfinite(ev.to_numpy(float)).all(),"event census")
    for k in ("event","node","rep","E_eV"):need(np.array_equal(ev[k],jobs[k]),"event identity "+k)
    residual=ev.E_eV-ev.edep_eV-ev.escape_eV
    need((residual.abs()<=np.maximum(.1,1e-6*ev.E_eV)).all() and (ev.non_e_gamma==0).all() and (ev.limit_violations==0).all(),"energy/step gate")
    need((ev[["edep_eV","escape_eV","niel_eV","primary_length_mm","steps","wall_ms","cpu_ms"]]>=0).all().all(),"negative event")
    detail=audit_detail(d,ev,jobs)
    st=pd.read_csv(d/"g4_steps.csv",float_precision="round_trip")
    if single:need((st.loc[st.pdg==11,"process"]=="CoulombScat").any(),"no single scattering steps")
    return ev,st,dict(process_inventory=names,ionisation_table=block,ionisation_bounds_eV=bounds,I_eV=float(iv[0]),electron_msc_log_lines=msc_lines,coulomb_steps=int((st.loc[st.pdg==11,"process"]=="CoulombScat").sum()),detail=detail,max_energy_residual_eV=float(residual.abs().max()),
                      beam_cpu_s=float(ts[0][3]),beam_wall_s=float(ts[0][2]),event_cpu_ms=timing(ev.cpu_ms),event_wall_ms=timing(ev.wall_ms))
def source(lut,table,arr,r,z,t,w,n,is_candidate):
    _,m,_=measures(r,z,t,w,n,cut=False)
    v=evaluate(lut,table,r,z,w,n,is_candidate)
    ag=aggregates(lut,r,z,w,n,arr)
    c=candidate(ag,"BINOMIAL_F02") if is_candidate else reference(ag)
    ss=statistics(m)
    return pd.DataFrame(dict(N_mean=c["N_mean"],N_var=c["N_var"],birth_mean=c["birth_mean"],birth_var=c["birth_var"],
        zero_birth_prob=c["zero_birth_prob"],nearest_multiwire=np.where(v[:,4]<1e-12,0,v[:,4]),
        avalanche_multiwire=np.where(v[:,1]<1e-12,0,v[:,1]),expected_wires=v[:,2],
        **{"rms_"+a+"_mm":ss[:,3+i] for i,a in enumerate("uvw")}))
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    ap.add_argument("--geant4-dir",type=Path,required=True)
    ap.add_argument("--n",type=int,default=64)
    ap.add_argument("--tag",default="pilot_v2")
    ap.add_argument("--seed-namespace",help="defaults to tag; pilot_v1 replays original jobs exactly")
    a=ap.parse_args();n=a.n;R=a.root.resolve();need(16<=n<=512 and re.fullmatch(r"[A-Za-z0-9_-]+",a.tag),"tag/sample size")
    ns=a.seed_namespace or a.tag;need(re.fullmatch(r"[A-Za-z0-9_-]+",ns),"invalid seed namespace")
    replay=ns=="pilot_v1";old=R/"electron_factorial_pilot_v1"
    need(not replay or n==64,"v1 namespace requires original n=64")
    out=R/("electron_factorial_"+a.tag);need(not out.exists(),"refusing overwrite")
    prior=json.loads((old/"plan.json").read_text());progress=json.loads((old/"progress.json").read_text())
    need(prior["n"]==64 and tuple(prior["arms"])==ARMS and prior["nodes"]==[list(x) for x in NODES],"v1 plan identity")
    need(len(progress["performance"])==1 and progress["performance"][0]["arm"]=="URBAN_MB","v1 baseline progress")
    for f,h in {**prior["seedfiles"],**progress["raw_sha256"]}.items():need(sha(old/f)==h,"v1 sealed input changed "+f)
    # No new namespace may silently reuse another run namespace.
    if not replay:
        for q in R.glob("electron_factorial_*/plan.json"):
            oldp=json.loads(q.read_text());need(oldp.get("seed_namespace",q.parent.name.removeprefix("electron_factorial_"))!=ns,"namespace already used")
    need((a.geant4_dir/"Geant4Config.cmake").is_file(),"G4 config missing")
    hs=R/"edep_source_holdout_v1";off=R/"edep_offgrid_domain_v1";stop=R/"heed_effective_stopping_v1"
    ds=json.loads((stop/"summary.json").read_text());need(ds["status"]=="DEFAULT_MESH_MATCHED_MATERIAL_RECONSTRUCTION","stopping reconstruction")
    for f,h in ds["outputs"].items():need(sha(stop/f)==h,"stopping output hash")
    panels={}
    for d in (hs,off):
        s=json.loads((d/"summary.json").read_text());p=json.loads((d/"plan.json").read_text())
        need(sha(d/"plan.json")==s["plan_sha256"],"panel plan")
        panels[d]=(s,p)
    # Verify all archived reference conditions and file hashes before any transport.
    for E,g,v,dv in NODES:
        matches=[(d,j) for d in (off,hs) for j in panels[d][1]["heed_jobs"] if (j["E_eV"],j["geometry"],j["v_mm"],j["dv"])==(E,g,v,dv)]
        need(bool(matches),"archived Heed condition missing "+str((E,g,v,dv)))
        d,j=matches[0]
        for f in ("electrons.csv","status.csv"):
            name=j["id"]+"/"+f;need(sha(d/name)==panels[d][0]["raw_sha256"][name],"Heed hash "+name)
    ld,kd=lut_paths(R);lut=PL.LUT(ld,"cell");table=pools(lut);arr=pool_arrays(lut)
    used={202612037}
    for f in (R/"g4_pai_box_v2/jobs.csv",R/"g4_electron_box_v2/jobs.csv",hs/"jobs.csv",off/"jobs.csv",
              R/"electron_heed_domain_scan_v1/jobs.csv",R/"hadron_heed_domain_scan_v1/jobs.csv",
              R/"hadron_heed_calibration_v1/jobs.csv",R/"muon_ionization_calibration_hadron_native_v1/jobs.csv",
              R/"mixed_fast_crossings_100000_v1/heed_jobs.csv",R/"mixed_microscopic_panel_v1/heed_reference_jobs.csv",
              *[R/("muon_ionization_calibration_"+t)/"jobs.csv" for t in ("v1","offgrid_v1","native_v1","joint_v1")],
              *([] if replay else sorted([*R.glob("electron_factorial_*/*/jobs.csv"),*R.glob("electron_factorial_*/smoke/*/jobs.csv")]))):
        used.update(pd.read_csv(f,usecols=["seed"]).seed.astype(int))
    for j in json.loads((R/"electron_delta_probe_v1/plan.json").read_text())["jobs"]+panels[hs][1]["heed_jobs"]+panels[off][1]["heed_jobs"]:
        used.update(range(j["seed"],j["seed"]+j["repeats"]))
    here=Path(__file__).resolve().parent/"electron-factorial-v2";out.mkdir();build=out/"build"
    with (out/"build.log").open("w") as l:
        subprocess.run(["cmake","-S",str(here),"-B",str(build),"-DGeant4_DIR="+str(a.geant4_dir.resolve()),"-DCMAKE_BUILD_TYPE=Release"],stdout=l,stderr=subprocess.STDOUT,check=True)
        subprocess.run(["cmake","--build",str(build),"-j2"],stdout=l,stderr=subprocess.STDOUT,check=True)
    exe=build/"mwpc_g4_electron_factorial_v2";seedfiles={};plans={}
    for arm in RUN_ARMS:
        jobs=[]
        for node,(E,g,v,dv) in enumerate(NODES):
            for rep in range(n):
                seed=1+int(hashlib.sha256(f"P1|{ns}|{arm}|{node}|{rep}".encode()).hexdigest()[:12],16)%1990000000
                while seed in used:seed=seed%1990000000+1
                used.add(seed);jobs.append((node,rep,seed,E,v,dv))
        js=pd.DataFrame(jobs,columns=["node","rep","seed","E_eV","v_mm","dv"]);js.insert(0,"event",np.arange(len(js)))
        d=out/arm;write_jobs(d,js)
        for f in (d/"jobs.csv",d/"jobs.txt"):seedfiles[str(f.relative_to(out))]=sha(f)
        plans[arm]=js
        if replay and arm in ARMS:
            for name in ("jobs.csv","jobs.txt"):need(sha(d/name)==prior["seedfiles"][arm+"/"+name],"reconstructed v1 job bytes differ "+arm+"/"+name)
    PL.jwrite(out/"plan.json",dict(status="FIXED_P1_TRANSPORT_FACTORIAL",nodes=NODES,arms=ARMS,diagnostic_control=CONTROL,n=n,settings=CFG,seedfiles=seedfiles,seed_namespace=ns,v1_job_replay=replay,
        inputs={str(f):sha(f) for f in (hs/"summary.json",off/"summary.json",stop/"summary.json",ld/"lut.npz",ld/"lut.json",kd/"kernel.json",exe,old/"plan.json",old/"progress.json",here/"g4_electron_factorial_v2.cc",here/"CMakeLists.txt",Path(__file__).resolve())},
        metrics=METRICS,scope="V1 namespace replays all original planned seeds; other namespaces use fresh seeds. Independent arm samples, no refitting W/Fano. I1896 control outside factorial. Smoke and physical-byte parity required before full pilot. Same opt0 configuration except e- scattering or added Penelope ionisation, unchanged photon physics/fluorescence defaults. Gas-only box, no walls/fields. Archived Heed comparator only, no new Heed or K2A. Pilot n<512 for activation, disk and timing, no setting selection. Pointwise 4000-bootstrap differences and factorial contrasts, not detector validation."))
    rows=[];perf=[];raw={};t0=time.perf_counter()
    # Smoke draws are disjoint from all planned full-arm jobs and archive seeds.
    smoke=out/"smoke";smoke.mkdir();smoke_report=[]
    for arm in RUN_ARMS:
        j=[]
        for node,(E,g,v,dv) in enumerate(NODES):
            sd=1+int(hashlib.sha256(f"P1_SMOKE|{a.tag}|{arm}|{node}".encode()).hexdigest()[:12],16)%1990000000
            while sd in used:sd=sd%1990000000+1
            used.add(sd);j.append((node,0,sd,E,v,dv))
        js=pd.DataFrame(j,columns=["node","rep","seed","E_eV","v_mm","dv"]);js.insert(0,"event",np.arange(len(js)))
        d=smoke/arm;write_jobs(d,js);ev,st,report=execute(exe,d,arm,js)
        sizes={name:(d/name).stat().st_size for name in RAW}
        smoke_report.append(dict(**report,detail_bytes=sizes,estimated_full_bytes=n*sum(sizes.values()),estimated_full_steps=n*len(st),hashes={f.name:sha(f) for f in d.iterdir() if f.is_file()}))
        PL.jwrite(out/"smoke_report.json",smoke_report)
        print("SMOKE",arm,"steps",len(st),"Coulomb steps",report["coulomb_steps"],"estimated DETAIL bytes",n*sum(sizes.values()),flush=True)
        del ev,st
    estimated=sum(x["estimated_full_bytes"] for x in smoke_report)
    if not replay:estimated+=sum((old/"URBAN_MB"/f).stat().st_size for f in RAW)
    base_steps=smoke_report[0]["detail"]["steps"]
    print("SS/Urban smoke step-row ratios", {x["arm"]:x["detail"]["steps"]/base_steps for x in smoke_report if x["arm"].startswith("SS_")},flush=True)
    free=shutil.disk_usage(out).free
    # Threefold headroom for one-event-per-node variation, minimum 1 GiB free reserve.
    need(free>=3*estimated+2**30,"insufficient free disk for DETAIL (3x estimate + 1GiB)")
    PL.jwrite(out/"disk_gate.json",dict(estimated_detail_bytes=estimated,available_bytes=free,headroom_factor=3,reserve_bytes=2**30,smoke_step_ratios={x["arm"]:x["detail"]["steps"]/base_steps for x in smoke_report},passed=True))
    print("DISK estimated bytes",estimated,"free",free,flush=True)
    # Baseline replay always uses the v1 jobs, even for a new namespace.
    if not replay:
        d=out/"parity_baseline";js=pd.read_csv(old/"URBAN_MB/jobs.csv",float_precision="round_trip");write_jobs(d,js)
        need(sha(d/"jobs.txt")==prior["seedfiles"]["URBAN_MB/jobs.txt"],"parity jobs")
    else:d=out/"URBAN_MB";js=plans["URBAN_MB"]
    ev,st,report=execute(exe,d,"URBAN_MB",js)
    parity=baseline_parity(old/"URBAN_MB",d)
    passed=parity["g4_steps.csv"]["byte_equal"] and parity["g4_secondaries.csv"]["byte_equal"] and parity["g4_events.csv"]["physics_bytes_equal"]
    PL.jwrite(out/"baseline_parity.json",dict(status="PHYSICAL_BYTES_IDENTICAL" if passed else "PHYSICAL_BYTE_PARITY_FAILED",files=parity,source_plan_sha256=sha(old/"plan.json"),replay_dir=str(d),timing_excluded_only_from_event_csv=True))
    need(passed,"URBAN_MB baseline physical byte parity; inspect baseline_parity.json")
    print("BASELINE PASS: step/secondary bytes and event physics bytes identical",flush=True)
    if replay:baseline=(ev,st,report)
    else:del ev,st
    for arm in RUN_ARMS:
        d=out/arm;js=plans[arm]
        if replay and arm=="URBAN_MB":ev,st,report=baseline;del baseline
        else:ev,st,report=execute(exe,d,arm,js)
        perf.append(report)
        for node,(E,g,v,dv) in enumerate(NODES):
            a1=ev[ev.node==node].sort_values("rep").reset_index(drop=True)
            r,z,t,w=placements(st[(st.node==node)&(st.edep_eV>0)],n,"MIDPOINT");ok=keep(z)&(w>0)
            q=source(lut,table,arr,r[ok],z[ok],t[ok],w[ok],n,True)
            for c in ("edep_eV","escape_eV","primary_length_mm","steps","cpu_ms"):q[c]=a1[c]
            q["contained"]=(q.escape_eV<=.1).astype(float);q=q.assign(arm=arm,node=node,E_eV=E,geometry=g,rep=np.arange(n))
            rows.append(q)
        for f in d.iterdir():
            if f.is_file():raw[str(f.relative_to(out))]=sha(f)
        PL.jwrite(out/"progress.json",dict(performance=perf,raw_sha256=raw));print(arm,"PASS",len(ev),"steps",report["detail"]["steps"],"beam CPU",report["beam_cpu_s"],flush=True)
        del ev,st
    # Compare archived Heed at identical injection conditions, prefer fresh off-grid panel if present.
    for node,(E,g,v,dv) in enumerate(NODES):
        matches=[(d,j) for d in (off,hs) for j in panels[d][1]["heed_jobs"] if (j["E_eV"],j["geometry"],j["v_mm"],j["dv"])==(E,g,v,dv)]
        need(bool(matches),"archived Heed condition missing");d,j=matches[0];s=panels[d][0];nr=j["repeats"]
        for f in ("electrons.csv","status.csv"):
            name=j["id"]+"/"+f;need(sha(d/name)==s["raw_sha256"][name],"Heed hash "+name)
        el=pd.read_csv(d/j["id"]/"electrons.csv",float_precision="round_trip");el=el[el.retained==1]
        ht=pd.read_csv(d/j["id"]/"status.csv");need(ht.rep.tolist()==list(range(nr)) and np.array_equal(el.groupby("rep").size().reindex(ht.rep,fill_value=0),ht.kept_electrons),"Heed census")
        q=source(lut,table,arr,el.rep.to_numpy(int),el[["u_mm","v_mm","w_mm"]].to_numpy(float),el.t_ns.to_numpy(float),np.ones(len(el)),nr,False)
        rows.append(q.assign(arm="HEED_ARCHIVE",node=node,E_eV=E,geometry=g,rep=np.arange(nr),archive=str(d)))
    data=pd.concat(rows,ignore_index=True);data.to_csv(out/"events.csv",index=False)
    means=[];contrasts=[]
    effects={"SS_at_MB":[-1,0,1,0],"SS_at_PEN":[0,-1,0,1],"PEN_at_URBAN":[-1,1,0,0],"PEN_at_SS":[0,0,-1,1],"interaction":[1,-1,-1,1]}
    for node,g in data.groupby("node"):
        base=dict(node=int(node),E_eV=int(g.E_eV.iloc[0]),geometry=g.geometry.iloc[0])
        for met in METRICS:
            vals={arm:g.loc[g.arm==arm,met].dropna().to_numpy(float) for arm in (*RUN_ARMS,"HEED_ARCHIVE")}
            for arm,x in vals.items():
                if len(x):means.append(dict(**base,arm=arm,metric=met,n=len(x),mean=float(x.mean()),sd=float(x.std()),p0=float((x==0).mean()),p95=float(np.quantile(x,.95))))
            if any(not len(vals[a]) for a in ARMS):continue
            rng=PL.rng_for("P1",a.tag,int(node),met)
            samples={k:x[rng.integers(len(x),size=(B,len(x)))].mean(axis=1) for k,x in vals.items() if len(x)}
            for name,w in effects.items():
                bs=sum(wi*samples[k] for wi,k in zip(w,ARMS));point=sum(wi*vals[k].mean() for wi,k in zip(w,ARMS))
                contrasts.append(dict(**base,metric=met,contrast=name,difference=float(point),ci95=np.quantile(bs,[.025,.975]).tolist()))
            if CONTROL in samples:
                bs=samples[CONTROL]-samples["URBAN_MB"]
                contrasts.append(dict(**base,metric=met,contrast="I1896_at_URBAN_MB",difference=float(vals[CONTROL].mean()-vals["URBAN_MB"].mean()),ci95=np.quantile(bs,[.025,.975]).tolist()))
            if "HEED_ARCHIVE" in samples:
                for arm in RUN_ARMS:
                    bs=samples[arm]-samples["HEED_ARCHIVE"]
                    contrasts.append(dict(**base,metric=met,contrast=arm+"-HEED_ARCHIVE",difference=float(vals[arm].mean()-vals["HEED_ARCHIVE"].mean()),ci95=np.quantile(bs,[.025,.975]).tolist()))
    tab=pd.DataFrame(means);ct=pd.DataFrame(contrasts);tab.to_csv(out/"means.csv",index=False);ct.to_csv(out/"contrasts.csv",index=False)
    PL.jwrite(out/"summary.json",dict(status="P1_PILOT" if n<512 else "P1_FACTORIAL_DIAGNOSTIC",n=n,rows=len(data),contrast_count=len(ct),
        plan_sha256=sha(out/"plan.json"),smoke_sha256=sha(out/"smoke_report.json"),baseline_parity_sha256=sha(out/"baseline_parity.json"),performance=perf,raw_sha256=raw,seconds=time.perf_counter()-t0,
        outputs={f.name:sha(f) for f in out.iterdir() if f.is_file()},
        scope="All pointwise contrasts exploratory; report family size, no acceptance, no selecting by Heed agreement. Exact conditional source/avalanche moments, not new avalanches or strip signal. Heed escape/edep unknown. Detailed output timings include I/O, not native overhead."))
    print(tab[tab.metric.isin(["edep_eV","contained","nearest_multiwire","avalanche_multiwire","rms_u_mm"])].pivot(index=["E_eV","geometry","metric"],columns="arm",values="mean").to_string())
    print("POINTWISE CONTRASTS",len(ct),"REPORT",out/"summary.json")
if __name__=="__main__":main()
