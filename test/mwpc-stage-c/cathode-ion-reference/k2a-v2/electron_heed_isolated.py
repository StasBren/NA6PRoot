#!/usr/bin/env python3
"""Fault-isolated replay of the original electron guard plan.
One process per signed momentum/chord node. Failed nodes are wholly
quarantined; no partial CSV is treated as a completed sample.
"""
import argparse,csv,json,re,subprocess,sys,time
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd
from electron_heed_domain_scan import PL,need,sha,MOMENTUM,SPECIES,COLS

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    ap.add_argument("--heed-bin",type=Path,required=True)
    ap.add_argument("--tag",default="v1")
    a=ap.parse_args();R=a.root.resolve()
    src=R/"electron_heed_domain_scan_v1";out=R/("electron_heed_isolated_"+a.tag)
    binary=a.heed_bin.resolve()
    need(not out.exists(),"refusing overwrite")
    need(binary.is_file() and binary.name=="mwpc_heed_electron_guard_probe_v1","wrong executable")
    plan=json.loads((src/"plan.json").read_text())
    need(plan["jobs"]==864 and plan["momentum_MeV"]==MOMENTUM and plan["repeats_per_node_geometry"]==12,"original plan census")
    for name,key in (("jobs.csv","jobs_sha256"),("index.csv","index_sha256")):
        need(sha(src/name)==plan[key],"original plan changed")
    need(sha(R/"lut_20261130T190842Z/ionization.npz")==plan["frozen_ionization_sha256"],"frozen source changed")
    need((src/"heed/heed.log").is_file(),"missing failed run")
    # Read job fields as strings to preserve all original input numbers.
    with (src/"jobs.csv").open(newline="") as f:
        reader=csv.DictReader(f);need(reader.fieldnames==COLS,"job schema");raw=list(reader)
    ix=pd.read_csv(src/"index.csv",float_precision="round_trip")
    need(len(raw)==len(ix)==864 and ix.id.is_unique and len({j["id"] for j in raw})==864 and len({j["seed"] for j in raw})==864,"job census")
    q=pd.DataFrame(raw);q["pdg"]=q.pdg.astype(int)
    q=q.merge(ix,on="id",validate="one_to_one")
    groups=list(q.groupby(["pdg","p_MeV","cohort"],sort=True))
    need(len(groups)==72 and all(len(g)==12 for _,g in groups),"node census")
    # Do not launch 72 processes if the loader is broken.
    ldd=subprocess.run(["ldd",str(binary)],capture_output=True,text=True,check=True)
    need("not found" not in ldd.stdout+ldd.stderr,"missing runtime library")
    out.mkdir();(out/"ldd.txt").write_text(ldd.stdout+ldd.stderr)
    cross=re.compile(r"differential cross.section table",re.I)
    broad=re.compile(r"warning|error|failed|unknown|not implemented|not supported|not recogni[sz]ed|not found|problem|inaccurate|invalid|cannot|could not|out of range",re.I)
    rows=[];quality=[];diagnostics=[];files={};total=time.perf_counter()
    for i,((pdg,p,cohort),g) in enumerate(groups):
        d=out/f"node_{i:03d}";d.mkdir()
        selected=set(g.id)
        jobs=[j for j in raw if j["id"] in selected]
        with (d/"jobs.csv").open("w",newline="") as f:
            w=csv.DictWriter(f,COLS);w.writeheader();w.writerows(jobs)
        t=time.perf_counter()
        try:
            with (d/"heed.log").open("w") as log:
                rc=subprocess.run([str(binary),str(d/"jobs.csv"),str(d/"primaries.csv"),str(d/"status.csv"),str(d/"clusters.csv")],
                    stdout=log,stderr=subprocess.STDOUT,timeout=120).returncode
        except subprocess.TimeoutExpired:
            rc="TIMEOUT"
        seconds=time.perf_counter()-t
        seen=[];warn=Counter();other=Counter();cur=None;end=False;passed=False
        with (d/"heed.log").open(errors="replace") as f:
            for ln,line in enumerate(f,1):
                line=line.strip()
                if line.startswith("HEED_JOB_BEGIN "):
                    _,cur,sp,pm=line.split();seen.append((cur,int(sp),float(pm)));continue
                if line=="HEED_JOB_END_ALL":end=True;cur=None;continue
                if line.startswith("PASS native mixed Heed source"):passed=True;continue
                kind="CROSS_SECTION_WARNING" if cross.search(line) else "OTHER_DIAGNOSTIC" if broad.search(line) else None
                if kind:
                    (warn if kind=="CROSS_SECTION_WARNING" else other)[cur]+=1
                    diagnostics.append(dict(node=i,id=cur,line=ln,kind=kind,text=line))
        need(len(seen)<=12 and all(s[0]==j["id"] and s[1]==int(j["pdg"]) and np.isclose(s[2],float(j["p_GeV"]),rtol=1e-13,atol=0) for s,j in zip(seen,jobs)),"trace identity")
        v=dict(node=i,pdg=int(pdg),p_MeV=float(p),kinetic_eV=float(g.kinetic_eV.iloc[0]),cohort=cohort,path_mm=float(g.path_mm.iloc[0]),jobs=12,
            launched_jobs=len(seen),returncode=rc,seconds=seconds,warning_jobs=sum(k is not None for k in warn),
            other_diagnostic_jobs=sum(k is not None for k in other),last_started=seen[-1][0] if seen else None,
            unattributed_diagnostics=warn[None]+other[None],node_status="QUARANTINED_PROCESS_FAILURE",clean_jobs=0)
        if rc==0:
            need(end and passed and len(seen)==12,"successful process missing trace")
            st=pd.read_csv(d/"status.csv");cl=pd.read_csv(d/"clusters.csv");pr=pd.read_csv(d/"primaries.csv")
            need(st.id.is_unique and set(st.id)==selected,"status census")
            good=st[st.status=="HEED_COMPLETE"].set_index("id")
            need(not cl.duplicated(["id","cluster"]).any() and not pr.duplicated(["id","primary"]).any() and set(cl.id).issubset(good.index) and set(pr.id).issubset(good.index),"raw census")
            agg=cl.groupby("id").agg(clusters=("cluster","size"),reported_electrons=("n_original","sum"),kept_electrons=("n_kept","sum"))
            need(np.array_equal(agg.reindex(good.index,fill_value=0).to_numpy(),good[agg.columns].to_numpy()),"cluster accounting")
            need((good.reported_electrons==good.kept_electrons+good.outside_gas+good.inside_wire).all(),"retention accounting")
            need(np.array_equal(pr.groupby("id").size().reindex(good.index,fill_value=0).to_numpy(),good.kept_electrons.to_numpy()),"primary counts")
            qq=g.merge(st,on="id",validate="one_to_one")
            qq["cross_section_warnings"]=qq.id.map(warn).fillna(0).astype(int)
            qq["other_diagnostics"]=qq.id.map(other).fillna(0).astype(int)
            qq["clean"]=(qq.status=="HEED_COMPLETE")&(qq.cross_section_warnings==0)&(qq.other_diagnostics==0)
            qq["node"]=i
            transfer=cl.groupby("id").energy_transfer_eV.sum()
            qq["transfer_sum_eV"]=qq.id.map(transfer).fillna(0.).where(qq.status=="HEED_COMPLETE")
            qq["transfer_over_kinetic"]=qq.transfer_sum_eV/qq.kinetic_eV
            quality.append(qq)
            v.update(clean_jobs=int(qq.clean.sum()),failed_jobs=int((qq.status!="HEED_COMPLETE").sum()),node_status="QUARANTINED_DIAGNOSTICS_OR_REFUSALS")
            if qq.clean.all() and not v["unattributed_diagnostics"]:
                v["node_status"]="ALL_CLEAN_PILOT_ONLY"
                K=cl.n_original.to_numpy(float);N=len(K)
                v.update(lambda_per_mm=float(N/qq.path_mm.sum()),electrons_mean=float(qq.reported_electrons.mean()),
                    electron_sem=float(qq.reported_electrons.std(ddof=1)/np.sqrt(len(qq))),kept_mean=float(qq.kept_electrons.mean()),
                    mark_mean=float(K.mean()) if N else None,mark_second_moment=float(np.mean(K*K)) if N else None,
                    transfer_over_kinetic_max=float(qq.transfer_over_kinetic.max()),transfer_over_kinetic_gt1=int((qq.transfer_over_kinetic>1).sum()))
        rows.append(v)
        for f in d.iterdir():
            if f.is_file():files[str(f.relative_to(out))]=sha(f)
        # Save a progress table even if a later audit gate raises.
        pd.DataFrame(rows).to_csv(out/"momentum_scan_progress.csv",index=False)
        print(f"{i+1:02d}/72 PDG={pdg:+d} p={p:g} {cohort} {v['node_status']} rc={rc} started={len(seen)}",flush=True)
    tab=pd.DataFrame(rows);tab.to_csv(out/"momentum_scan.csv",index=False)
    if quality:pd.concat(quality,ignore_index=True).to_csv(out/"completed_process_job_quality.csv",index=False)
    pd.DataFrame(diagnostics,columns=["node","id","line","kind","text"]).to_csv(out/"diagnostics.csv",index=False)
    report=dict(status="ELECTRON_ISOLATED_DOMAIN_DIAGNOSTIC_NOT_CALIBRATED",planned_jobs=864,nodes=72,seconds=time.perf_counter()-total,
        node_status_counts=tab.node_status.value_counts().to_dict(),clean_nodes=int((tab.node_status=="ALL_CLEAN_PILOT_ONLY").sum()),
        clean_jobs_in_clean_nodes=int(tab.loc[tab.node_status=="ALL_CLEAN_PILOT_ONLY","clean_jobs"].sum()),
        original_plan_sha256=sha(src/"plan.json"),binary_sha256=sha(binary),failed_log_sha256=sha(src/"heed/heed.log"),
        scope="Original job IDs/seeds/coordinates preserved, separate process per node changes process history. Failed process wholly quarantined; started != completed. No clean inference from partial CSV. Clean node means no detected warnings/refusals only. Transfer sum diagnostic, not deposited energy, conservation validation or stopping-electron model. No interpolation or production changes.",
        nodes_data=rows,raw_sha256=files)
    PL.jwrite(out/"summary.json",report)
    print(tab.reindex(columns=["pdg","p_MeV","cohort","returncode","clean_jobs","warning_jobs","node_status","electrons_mean","transfer_over_kinetic_max","transfer_over_kinetic_gt1"]).to_string(index=False))
    print("REPORT",out/"summary.json")
if __name__=="__main__":main()
