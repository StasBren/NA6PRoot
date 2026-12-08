#!/usr/bin/env python3
"""P1 transport factorial, fixed gas box, no model selection or new avalanches."""
import argparse,json,re,subprocess,time,hashlib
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
    if single:need(re.search("DPWA",tr,re.I) is not None,"DPWA model not logged")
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
    return ev,st,dict(process_inventory=names,ionisation_table=block,detail=detail,max_energy_residual_eV=float(residual.abs().max()),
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
    ap.add_argument("--tag",default="pilot_v1")
    a=ap.parse_args();n=a.n;R=a.root.resolve();need(16<=n<=512 and re.fullmatch(r"[A-Za-z0-9_-]+",a.tag),"tag/sample size")
    out=R/("electron_factorial_"+a.tag);need(not out.exists(),"refusing overwrite")
    need((a.geant4_dir/"Geant4Config.cmake").is_file(),"G4 config missing")
    hs=R/"edep_source_holdout_v1";off=R/"edep_offgrid_domain_v1";stop=R/"heed_effective_stopping_v1"
    ds=json.loads((stop/"summary.json").read_text());need(ds["status"]=="DEFAULT_MESH_MATCHED_MATERIAL_RECONSTRUCTION","stopping reconstruction")
    for f,h in ds["outputs"].items():need(sha(stop/f)==h,"stopping output hash")
    panels={}
    for d in (hs,off):
        s=json.loads((d/"summary.json").read_text());p=json.loads((d/"plan.json").read_text())
        need(sha(d/"plan.json")==s["plan_sha256"],"panel plan")
        panels[d]=(s,p)
    ld,kd=lut_paths(R);lut=PL.LUT(ld,"cell");table=pools(lut);arr=pool_arrays(lut)
    used={202612037}
    for f in (R/"g4_pai_box_v2/jobs.csv",R/"g4_electron_box_v2/jobs.csv",hs/"jobs.csv",off/"jobs.csv",
              R/"electron_heed_domain_scan_v1/jobs.csv",R/"hadron_heed_domain_scan_v1/jobs.csv",
              R/"hadron_heed_calibration_v1/jobs.csv",R/"muon_ionization_calibration_hadron_native_v1/jobs.csv",
              R/"mixed_fast_crossings_100000_v1/heed_jobs.csv",R/"mixed_microscopic_panel_v1/heed_reference_jobs.csv",
              *[R/("muon_ionization_calibration_"+t)/"jobs.csv" for t in ("v1","offgrid_v1","native_v1","joint_v1")],
              *R.glob("electron_factorial_*/*/jobs.csv")):
        used.update(pd.read_csv(f,usecols=["seed"]).seed.astype(int))
    for j in json.loads((R/"electron_delta_probe_v1/plan.json").read_text())["jobs"]+panels[hs][1]["heed_jobs"]+panels[off][1]["heed_jobs"]:
        used.update(range(j["seed"],j["seed"]+j["repeats"]))
    here=Path(__file__).resolve().parent/"electron-factorial";out.mkdir();build=out/"build"
    with (out/"build.log").open("w") as l:
        subprocess.run(["cmake","-S",str(here),"-B",str(build),"-DGeant4_DIR="+str(a.geant4_dir.resolve()),"-DCMAKE_BUILD_TYPE=Release"],stdout=l,stderr=subprocess.STDOUT,check=True)
        subprocess.run(["cmake","--build",str(build),"-j2"],stdout=l,stderr=subprocess.STDOUT,check=True)
    exe=build/"mwpc_g4_electron_factorial";seedfiles={};plans={}
    for arm in ARMS:
        jobs=[]
        for node,(E,g,v,dv) in enumerate(NODES):
            for rep in range(n):
                seed=1+int(hashlib.sha256(f"P1|{a.tag}|{arm}|{node}|{rep}".encode()).hexdigest()[:12],16)%1990000000
                while seed in used:seed=seed%1990000000+1
                used.add(seed);jobs.append((node,rep,seed,E,v,dv))
        js=pd.DataFrame(jobs,columns=["node","rep","seed","E_eV","v_mm","dv"]);js.insert(0,"event",np.arange(len(js)))
        d=out/arm;d.mkdir();js.to_csv(d/"jobs.csv",index=False);js.iloc[:,1:].to_csv(d/"jobs.txt",sep=" ",header=False,index=False)
        for f in (d/"jobs.csv",d/"jobs.txt"):seedfiles[str(f.relative_to(out))]=sha(f)
        plans[arm]=js
    PL.jwrite(out/"plan.json",dict(status="FIXED_P1_TRANSPORT_FACTORIAL",nodes=NODES,arms=ARMS,n=n,settings=CFG,seedfiles=seedfiles,
        inputs={str(f):sha(f) for f in (hs/"summary.json",off/"summary.json",stop/"summary.json",ld/"lut.npz",ld/"lut.json",kd/"kernel.json",exe,here/"g4_electron_factorial.cc",here/"CMakeLists.txt",Path(__file__).resolve())},
        metrics=METRICS,scope="Independent fresh G4 seeds per arm/node, no refitting W/Fano. Same opt0 configuration except e- scattering or added Penelope ionisation, unchanged photon physics/fluorescence defaults. Gas-only box, no walls/fields. Archived Heed comparator only, no new Heed or K2A. Pilot n<512 for activation, disk and timing, no setting selection. Pointwise 4000-bootstrap differences and factorial contrasts, not detector validation."))
    rows=[];perf=[];raw={};t0=time.perf_counter()
    for arm in ARMS:
        d=out/arm;js=plans[arm];r=run_wait4([str(exe),str(d/"jobs.txt"),*map(str,CFG),str(d/"g4"),arm,"DETAIL"],d/"run.log",timeout=3600)
        PL.jwrite(d/"process_time.json",r);need(r["returncode"]==0,"transport failed "+arm)
        ev,st,report=verify(d,arm,js);perf.append(dict(arm=arm,**r,**report))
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
            vals={arm:g.loc[g.arm==arm,met].dropna().to_numpy(float) for arm in (*ARMS,"HEED_ARCHIVE")}
            for arm,x in vals.items():
                if len(x):means.append(dict(**base,arm=arm,metric=met,n=len(x),mean=float(x.mean()),sd=float(x.std()),p0=float((x==0).mean()),p95=float(np.quantile(x,.95))))
            if any(not len(vals[a]) for a in ARMS):continue
            rng=PL.rng_for("P1",a.tag,int(node),met)
            samples={k:x[rng.integers(len(x),size=(B,len(x)))].mean(axis=1) for k,x in vals.items() if len(x)}
            for name,w in effects.items():
                bs=sum(wi*samples[k] for wi,k in zip(w,ARMS));point=sum(wi*vals[k].mean() for wi,k in zip(w,ARMS))
                contrasts.append(dict(**base,metric=met,contrast=name,difference=float(point),ci95=np.quantile(bs,[.025,.975]).tolist()))
            if "HEED_ARCHIVE" in samples:
                for arm in ARMS:
                    bs=samples[arm]-samples["HEED_ARCHIVE"]
                    contrasts.append(dict(**base,metric=met,contrast=arm+"-HEED_ARCHIVE",difference=float(vals[arm].mean()-vals["HEED_ARCHIVE"].mean()),ci95=np.quantile(bs,[.025,.975]).tolist()))
    tab=pd.DataFrame(means);ct=pd.DataFrame(contrasts);tab.to_csv(out/"means.csv",index=False);ct.to_csv(out/"contrasts.csv",index=False)
    PL.jwrite(out/"summary.json",dict(status="P1_PILOT" if n<512 else "P1_FACTORIAL_DIAGNOSTIC",n=n,rows=len(data),contrast_count=len(ct),
        plan_sha256=sha(out/"plan.json"),performance=perf,raw_sha256=raw,seconds=time.perf_counter()-t0,
        outputs={f.name:sha(f) for f in out.iterdir() if f.is_file()},
        scope="All pointwise contrasts exploratory; report family size, no acceptance, no selecting by Heed agreement. Exact conditional source/avalanche moments, not new avalanches or strip signal. Heed escape/edep unknown. Detailed output timings include I/O, not native overhead."))
    print(tab[tab.metric.isin(["edep_eV","contained","nearest_multiwire","avalanche_multiwire","rms_u_mm"])].pivot(index=["E_eV","geometry","metric"],columns="arm",values="mean").to_string())
    print("POINTWISE CONTRASTS",len(ct),"REPORT",out/"summary.json")
if __name__=="__main__":main()
