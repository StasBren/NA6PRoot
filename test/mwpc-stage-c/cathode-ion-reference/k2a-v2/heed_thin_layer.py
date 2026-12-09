#!/usr/bin/env python3
"""P2b: Heed discrete-cluster thin-gas diagnostic, using the existing guard binary."""
import argparse,hashlib,json,re
from pathlib import Path
import numpy as np
import pandas as pd
from electron_heed_domain_scan import PL,need,sha,COLS
from g4_pai_box_recover import run_wait4
from electron_factorial_v2 import source,lut_paths,pools,pool_arrays
from edep_source_screen import keep

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    ap.add_argument("--n",type=int,default=512)
    ap.add_argument("--tag",default="v1")
    a=ap.parse_args();R=a.root.resolve();n=a.n;out=R/("heed_thin_layer_"+a.tag)
    need(64<=n<=2000 and re.fullmatch(r"[A-Za-z0-9_-]+",a.tag) and not out.exists(),"invalid n/tag or existing output")
    binary=R/"electron_domain_probe_build_v1/mwpc_heed_electron_guard_probe_v1"
    iso=R/"electron_heed_isolated_v1";isum=json.loads((iso/"summary.json").read_text())
    need(isum["clean_nodes"]==54 and sha(binary)==isum["binary_sha256"],"guard binary identity")
    d=R/"edep_lut2_birth_screen_v1";s=json.loads((d/"summary.json").read_text())
    need(s["status"]=="EXACT_FROZEN_LUT2_BIRTH_MOMENTS_DIAGNOSTIC","reference identity")
    for f,h in s["output_sha256"].items():need(sha(d/f)==h,"reference hash "+f)
    q=pd.read_csv(d/"nodes.csv");q=q[(q.E_eV==100000)&(q.geometry=="NEAR_EXIT_OUTWARD")&(q.law=="BINOMIAL_F02")]
    need(len(q)==1,"reference node");node=int(q.node.iloc[0])
    e=pd.read_csv(d/"events.csv");e=e[(e.node==node)&(e.law=="BINOMIAL_F02")].sort_values("rep")
    need(e.rep.tolist()==list(range(512)),"reference census")
    ld,kd=lut_paths(R);lut=PL.LUT(ld,"cell");table=pools(lut);arr=pool_arrays(lut)
    used={202612037,202612039}
    hs=R/"edep_source_holdout_v1";off=R/"edep_offgrid_domain_v1"
    for f in (R/"g4_pai_box_v2/jobs.csv",R/"g4_electron_box_v2/jobs.csv",hs/"jobs.csv",off/"jobs.csv",
              R/"electron_heed_domain_scan_v1/jobs.csv",R/"hadron_heed_domain_scan_v1/jobs.csv",
              R/"hadron_heed_calibration_v1/jobs.csv",R/"muon_ionization_calibration_hadron_native_v1/jobs.csv",
              R/"mixed_fast_crossings_100000_v1/heed_jobs.csv",R/"mixed_microscopic_panel_v1/heed_reference_jobs.csv",
              *[R/("muon_ionization_calibration_"+t)/"jobs.csv" for t in ("v1","offgrid_v1","native_v1","joint_v1")],
              *R.glob("electron_factorial_*/*/jobs.csv"),*R.glob("electron_factorial_*/smoke/*/jobs.csv"),
              *R.glob("heed_thin_layer_*/jobs.csv")):
        used.update(pd.read_csv(f,usecols=["seed"]).seed.astype(int))
    for d0,k in ((R/"electron_delta_probe_v1","jobs"),(hs,"heed_jobs"),(off,"heed_jobs")):
        for j in json.loads((d0/"plan.json").read_text())[k]:used.update(range(j["seed"],j["seed"]+j["repeats"]))
    for f in R.glob("track_degrade_*/plan.json"):
        for j in json.loads(f.read_text())["jobs"]:used.update(range(j["seed"],j["seed"]+j["n"]))
    E=100000.;p=np.sqrt(E*(E+2*510998.95))/1e9
    jobs=[]
    for i in range(n):
        sd=1+int(hashlib.sha256(f"P2b|{a.tag}|{i}".encode()).hexdigest()[:12],16)%1990000000
        while sd in used:sd=sd%1990000000+1
        used.add(sd);jobs.append((f"thin_{i:05d}",11,p,.75,2.9,0.,.75,3.,0.,sd))
    jobs=pd.DataFrame(jobs,columns=COLS)
    out.mkdir();jobs.to_csv(out/"jobs.csv",index=False,float_format="%.17g")
    PL.jwrite(out/"plan.json",dict(n=n,E_eV=E,p_GeV=p,nominal_chord_mm=.1,actual_start_v_mm=2.901,
        inputs={str(f):sha(f) for f in (binary,iso/"summary.json",d/"summary.json",out/"jobs.csv",Path(__file__).resolve())},
        scope="Existing guard binary, 100keV e-, outward v2.9->3mm at u=.75,w=0; existing 1um inset shortens chord to .099mm. TrackHeed NewTrack collision/cluster source, not TransportDeltaElectron. No transport ownership change."))
    r=run_wait4([str(binary),str(out/"jobs.csv"),str(out/"primaries.csv"),str(out/"status.csv"),str(out/"clusters.csv")],out/"run.log",timeout=600)
    PL.jwrite(out/"process_time.json",r)
    log=(out/"run.log").read_text(errors="replace")
    diag=[l for l in log.splitlines() if re.search(r"warning|error|failed|unknown|not implemented|not supported|not recogni[sz]ed|not found|problem|inaccurate|invalid|cannot|could not|out of range",l,re.I)]
    if r["returncode"] or diag:print("\n".join(log.splitlines()[-60:]));raise RuntimeError("thin-layer guard process/diagnostics failed")
    need("HEED_JOB_END_ALL" in log and sum(l.startswith("HEED_JOB_BEGIN ") for l in log.splitlines())==n,"job markers")
    st,cl,pr=[pd.read_csv(out/f,float_precision="round_trip") for f in ("status.csv","clusters.csv","primaries.csv")]
    need(st.id.tolist()==jobs.id.tolist() and (st.status=="HEED_COMPLETE").all(),"completed census")
    need(not cl.duplicated(["id","cluster"]).any() and not pr.duplicated(["id","primary"]).any(),"unique records")
    need(set(cl.id).issubset(st.id) and set(pr.id).issubset(st.id),"orphan")
    agg=cl.groupby("id").agg(clusters=("cluster","size"),reported_electrons=("n_original","sum"),kept_electrons=("n_kept","sum"))
    need(np.array_equal(agg.reindex(st.id,fill_value=0),st[agg.columns]),"cluster census")
    need((st.reported_electrons==st.kept_electrons+st.outside_gas+st.inside_wire).all(),"retention census")
    need(np.array_equal(pr.groupby("id").size().reindex(st.id,fill_value=0),st.kept_electrons),"primary census")
    need(np.isfinite(cl.select_dtypes("number").to_numpy()).all() and np.isfinite(pr.select_dtypes("number").to_numpy()).all(),"finite coordinates")
    z=np.column_stack((3*pr.k0+pr.du0_mm,pr.v0_mm,pr.w0_mm));mask=keep(z)
    rr=pr.id.map(dict(zip(st.id,range(n)))).to_numpy(int)
    q=source(lut,table,arr,rr[mask],z[mask],pr.t0_ns.to_numpy(float)[mask],np.ones(mask.sum()),n,False)
    q=q.assign(id=st.id,clusters=st.clusters,reported_electrons=st.reported_electrons,guard_kept=st.kept_electrons)
    q.to_csv(out/"events.csv",index=False)
    rng=PL.rng_for("P2b",a.tag)
    metrics={"newtrack_no_cluster":(q.clusters==0).to_numpy(float),"newtrack_no_retained_electron":(q.N_mean==0).to_numpy(float),
             "newtrack_zero_birth":q.zero_birth_prob.to_numpy(float),
             "G4_zero_birth":e.candidate_zero_birth_prob.to_numpy(float),"heed_delta_zero_birth":e.heed_zero_birth_prob.to_numpy(float),
             "newtrack_N_mean":q.N_mean.to_numpy(float),"G4_N_mean":e.candidate_N_mean.to_numpy(float),"heed_delta_N_mean":e.heed_N_mean.to_numpy(float)}
    results={}
    for name,x in metrics.items():
        results[name]=dict(n=len(x),mean=float(x.mean()),ci95=np.quantile(x[rng.integers(len(x),size=(4000,len(x)))].mean(axis=1),[.025,.975]).tolist())
        print(name,results[name],flush=True)
    PL.jwrite(out/"summary.json",dict(status="THIN_LAYER_CLUSTER_DIAGNOSTIC_NOT_PHYSICAL_VALIDATION",results=results,
        mean_clusters=float(q.clusters.mean()),lambda_per_mm=float(q.clusters.mean()/.099),
        additional_box_rejected=int((~mask).sum()),process=r,plan_sha256=sha(out/"plan.json"),
        outputs={f.name:sha(f) for f in out.iterdir() if f.is_file()},
        scope="No-cluster, no-retained-electron and zero-avalanche-birth are different observables. Compare zero-birth only to zero-birth; 1um inset and finite-box postfilter, no exact path/energy matching or experimental validation. Existing G4 and Heed delta archived n512. Bootstrap pointwise."))
    print("REPORT",out/"summary.json")
if __name__=="__main__":main()
