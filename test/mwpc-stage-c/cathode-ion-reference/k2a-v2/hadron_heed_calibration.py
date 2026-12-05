#!/usr/bin/env python3
"""Independent hadron rate/mark calibration and test campaign.
Train on normal-incidence nodes only; test inclined nodes and normal
geometric midpoints. Fixed charge-scaled muon baseline vs fitted species
rates and mark moments. No production change or physical validation claim.
"""
import argparse,hashlib,json,re,subprocess,sys,time
from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"primary-lut"))
import primary_lut as PL

BG=[.5,.65,.85,1.,1.5,2.,3.,4.5,6.,12.,25.,50.,100.,250.]
MID=np.sqrt(np.array(BG[:-1])*np.array(BG[1:])).tolist()
TRAIN=250
TEST=150
EXPECTED=8*(len(BG)*(TRAIN+TEST)+len(MID)*TEST)
# Nominal masses in GeV/c^2 for requested momentum grid, not inferred
# Garfield particle identity. Verify installed Track::SetParticle aliases.
SPECIES={211:("pi_plus",.13957039),-211:("pi_minus",.13957039),
  321:("K_plus",.493677),-321:("K_minus",.493677),
  2212:("proton",.938272088),-2212:("antiproton",.938272088),
  1000010020:("deuteron",1.875612943),1000020040:("alpha",3.727379406)}
COLS=["id","pdg","p_GeV","u0","v0","w0","u1","v1","w1","seed"]
def need(ok,msg):
    if not ok:raise RuntimeError(msg)
def sha(p):return PL.sha256(p)
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("mode",choices=["prepare","run","report","compare"])
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    ap.add_argument("--tag",default="v1")
    ap.add_argument("--heed-bin",type=Path)
    a=ap.parse_args();R=a.root.resolve();out=R/("hadron_heed_calibration_"+a.tag)
    ld=R/"lut_20261130T190842Z"
    if a.mode=="prepare":
        need(not out.exists(),"refusing overwrite")
        cov=R/"hadron_native_coverage_v1"
        cs=json.loads((cov/"summary.json").read_text())
        need(cs["status"]=="HADRON_NATIVE_COVERAGE_DIAGNOSTIC_NOT_PHYSICS_PASS" and cs["hadron_crossings"]==11149 and cs["all"]["candidate_range_and_guard"]==10145,"native census gate")
        for f,h in cs["sha256"].items():need(sha(f)==h,"coverage input changed "+f)
        pilot=R/"hadron_heed_domain_scan_v1"
        ps=json.loads((pilot/"audit/summary.json").read_text())
        pn=pd.DataFrame(ps["cohorts"])
        for pdg in SPECIES:
            for bg in BG:
                v=pn[(pn.pdg==pdg)&(pn.bg==bg)]
                need(len(v)==2 and (v.node_status=="ALL_CLEAN_PILOT_ONLY").all(),"pilot node not clean")
        seal=json.loads((R/"fast10k_pilot100_v1/manifest.json").read_text())
        for k,n in (("lut_json_sha256","lut.json"),("lut_npz_sha256","lut.npz"),("ionization_npz_sha256","ionization.npz")):
            need(sha(ld/n)==seal[k],"frozen LUT mismatch")
        used=set()
        for f in [R/"mixed_microscopic_panel_v1/heed_reference_jobs.csv"]+[R/("muon_ionization_calibration_"+t)/"jobs.csv" for t in ("v1","offgrid_v1","native_v1","joint_v1")]:
            used.update(pd.read_csv(f,usecols=["seed"]).seed.astype(int))
        used.update(pd.read_csv(pilot/"jobs.csv",usecols=["seed"]).seed.astype(int))
        jobs=[];idx=[]
        for pdg,(name,mass) in SPECIES.items():
            for cohort,grid,nrep,end in (("TRAIN_NORMAL",BG,TRAIN,(.75,-3.,0.)),
                ("TEST_INCLINED",BG,TEST,(6.75,-3.,6.)),
                ("TEST_OFFGRID_NORMAL",MID,TEST,(.75,-3.,0.))):
                for ib,bg in enumerate(grid):
                    for i in range(nrep):
                        ident=f"{name}_bg{ib:02d}_{cohort.lower()}_{i:03d}"
                        seed=1+int(hashlib.sha256(("hadron-calibration-20261205|"+ident).encode()).hexdigest()[:12],16)%2000000000
                        while seed in used:seed=seed%2000000000+1
                        used.add(seed)
                        start=(.75,3.,0.)
                        jobs.append(dict(zip(COLS,(ident,pdg,bg*mass,*start,*end,seed))))
                        idx.append(dict(id=ident,bg=bg,cohort=cohort,replicate=i,path_mm=float(np.linalg.norm(np.array(end)-start)),
                            species=name,nominal_mass_GeV=mass))
        need(len(jobs)==EXPECTED,"planned job count")
        # Interleave momenta, signs and cohorts in deterministic random order.
        j=pd.DataFrame(jobs).sample(frac=1,random_state=20261205).reset_index(drop=True)
        out.mkdir();j.to_csv(out/"jobs.csv",index=False,float_format="%.17g")
        pd.DataFrame(idx).to_csv(out/"index.csv",index=False,float_format="%.17g")
        PL.jwrite(out/"plan.json",dict(status="HADRON_CALIBRATION_PLANNED",jobs=len(j),bg=BG,midpoints=MID,train=TRAIN,test=TEST,species=SPECIES,
          pilot_summary_sha256=sha(pilot/"audit/summary.json"),coverage_summary_sha256=sha(cov/"summary.json"),
          reference_binary_sha256=json.loads((pilot/"heed/run.json").read_text())["binary_sha256"],
          muon_manifest_sha256=sha(R/"muon_joint_source_v1/manifest.json"),
          frozen_ionization_sha256=sha(ld/"ionization.npz"),jobs_sha256=sha(out/"jobs.csv"),index_sha256=sha(out/"index.csv"),
          scope="Independent seeds, signed species separate, normal training only; inclined on-grid and normal off-grid tests. Existing pilot brackets range only. Fixed momentum and finite Heed source volume; no calibration of slow region, no extrapolation or experimental accuracy."))
        print("PREPARED",len(j),"jobs",out);return
    plan=json.loads((out/"plan.json").read_text())
    need(sha(out/"jobs.csv")==plan["jobs_sha256"] and sha(out/"index.csv")==plan["index_sha256"],"plan changed")
    need(sha(ld/"ionization.npz")==plan["frozen_ionization_sha256"],"frozen source changed")
    d=out/"heed"
    if a.mode=="compare":
        compare(R,out,plan,ld);return
    if a.mode=="run":
        need(a.heed_bin is not None and a.heed_bin.is_file(),"missing trace executable")
        need(sha(a.heed_bin)==plan["reference_binary_sha256"],"reference binary changed since pilot")
        need(not d.exists(),"refusing overwrite Heed output")
        d.mkdir();t=time.perf_counter()
        with (d/"heed.log").open("w") as log:
            subprocess.run([str(a.heed_bin.resolve()),str(out/"jobs.csv"),str(d/"primaries.csv"),str(d/"status.csv"),str(d/"clusters.csv")],stdout=log,stderr=subprocess.STDOUT,check=True)
        PL.jwrite(d/"run.json",dict(seconds=time.perf_counter()-t,binary=str(a.heed_bin.resolve()),binary_sha256=sha(a.heed_bin),sha256={n:sha(d/n) for n in ("primaries.csv","status.csv","clusters.csv","heed.log")}))
    reportdir=out/"audit";need(not reportdir.exists(),"refusing overwrite audit")
    run=json.loads((d/"run.json").read_text())
    for n,h in run["sha256"].items():need(sha(d/n)==h,"Heed output changed")
    jobs=pd.read_csv(out/"jobs.csv",float_precision="round_trip")
    ix=pd.read_csv(out/"index.csv",float_precision="round_trip")
    st=pd.read_csv(d/"status.csv");cl=pd.read_csv(d/"clusters.csv",usecols=["id","cluster","n_original","n_kept"])
    need(len(jobs)==plan["jobs"] and all(x.id.is_unique for x in (jobs,ix,st)) and set(jobs.id)==set(ix.id)==set(st.id),"job census")
    need(not cl.duplicated(["id","cluster"]).any() and set(cl.id).issubset(st.id),"cluster census")
    good=st[st.status=="HEED_COMPLETE"].set_index("id")
    need(set(cl.id).issubset(good.index),"failed job has clusters")
    agg=cl.groupby("id").agg(clusters=("cluster","size"),reported_electrons=("n_original","sum"),kept_electrons=("n_kept","sum"))
    need(np.array_equal(agg.reindex(good.index,fill_value=0).to_numpy(),good[agg.columns].to_numpy()),"cluster totals")
    need((good.reported_electrons==good.kept_electrons+good.outside_gas+good.inside_wire).all(),"retention accounting")
    # Validate primary identities/counts without reading all coordinates into memory.
    counts=Counter()
    for pr in pd.read_csv(d/"primaries.csv",usecols=["id"],chunksize=200000):
        counts.update(pr.id.value_counts().to_dict())
    need(set(counts).issubset(good.index) and all(counts.get(k,0)==n for k,n in good.kept_electrons.items()),"primary counts")
    cross=re.compile(r"differential cross.section table",re.I)
    broad=re.compile(r"warning|error|failed|unknown|not implemented|not supported|not recogni[sz]ed|not found|problem|inaccurate|invalid|cannot|could not|out of range",re.I)
    seen=[];warn=Counter();other=Counter();diag=[];cur=None;end=False;passed=False
    with (d/"heed.log").open(errors="replace") as f:
        for ln,line in enumerate(f,1):
            line=line.strip()
            if line.startswith("HEED_JOB_BEGIN "):
                _,cur,pdg,p=line.split();seen.append((cur,int(pdg),float(p)));continue
            if line=="HEED_JOB_END_ALL":end=True;cur=None;continue
            if line.startswith("PASS native mixed Heed source"):passed=True;continue
            kind="CROSS_SECTION_WARNING" if cross.search(line) else "OTHER_DIAGNOSTIC" if broad.search(line) else None
            if kind:
                (warn if kind=="CROSS_SECTION_WARNING" else other)[cur]+=1
                diag.append(dict(id=cur,line=ln,kind=kind,text=line))
    need(end and passed and len(seen)==len(jobs),"trace incomplete")
    for s,j in zip(seen,jobs.itertuples(index=False)):
        need(s[0]==j.id and s[1]==j.pdg and np.isclose(s[2],j.p_GeV,rtol=1e-13,atol=0),"trace identity")
    q=jobs.merge(ix,on="id",validate="one_to_one").merge(st,on="id",validate="one_to_one")
    q["cross_section_warnings"]=q.id.map(warn).fillna(0).astype(int)
    q["other_diagnostics"]=q.id.map(other).fillna(0).astype(int)
    q["clean"]=(q.status=="HEED_COMPLETE")&(q.cross_section_warnings==0)&(q.other_diagnostics==0)
    rows=[]
    mark_groups=cl[["id","n_original"]].merge(q[["id","pdg","bg","cohort"]],on="id",validate="many_to_one").groupby(["pdg","bg","cohort"],sort=False).n_original
    mark_arrays={k:v.to_numpy(float) for k,v in mark_groups}
    for (pdg,bg,cohort),x in q.groupby(["pdg","bg","cohort"],sort=True):
        g=x[x.clean]
        v=dict(pdg=int(pdg),species=SPECIES[int(pdg)][0],bg=float(bg),p_GeV=float(x.p_GeV.iloc[0]),cohort=cohort,jobs=len(x),clean_jobs=len(g),warned_jobs=int((x.cross_section_warnings>0).sum()),
          other_diagnostic_jobs=int((x.other_diagnostics>0).sum()),failed_jobs=int((x.status!="HEED_COMPLETE").sum()),
          path_mm=float(x.path_mm.iloc[0]),status_counts=x.status.value_counts().to_dict(),
          node_status="ALL_CLEAN_CALIBRATION_NODE" if len(g)==len(x) and not warn[None] and not other[None] else "QUARANTINED")
        if v["node_status"]=="ALL_CLEAN_CALIBRATION_NODE":
            N=int(g.clusters.sum());L=float(g.path_mm.sum());K=mark_arrays.get((pdg,bg,cohort),np.zeros(0));E=float(K.sum())
            need(len(K)==N and E==g.reported_electrons.sum(),"node mark census")
            lam=N/L;mu=float(g.clusters.mean());sem=float(g.clusters.std(ddof=1)/np.sqrt(len(g))/v["path_mm"]) if len(g)>1 else None
            v.update(clusters=N,lambda_per_mm=lam,lambda_sem=sem,
              clusters_mean=mu,cluster_fano=float(g.clusters.var(ddof=1)/mu) if mu and len(g)>1 else None,
              electrons_mean=float(g.reported_electrons.mean()),electrons_kept_mean=float(g.kept_electrons.mean()),
              electron_sem=float(g.reported_electrons.std(ddof=1)/np.sqrt(len(g))) if len(g)>1 else None,
              size_mean=float(K.mean()) if N else None,size_second_moment=float(np.mean(K*K)) if N else None,
              size_max=int(K.max()) if N else None,tail_ge10=float(np.mean(K>=10)) if N else None,
              tail_ge100=float(np.mean(K>=100)) if N else None,
              electron_fraction_ge10=float(K[K>=10].sum()/E) if E else None,
              electron_fraction_ge100=float(K[K>=100].sum()/E) if E else None)
        rows.append(v)
    reportdir.mkdir()
    q.to_csv(reportdir/"job_quality.csv",index=False)
    pd.DataFrame(diag,columns=["id","line","kind","text"]).to_csv(reportdir/"diagnostics.csv",index=False)
    table=pd.DataFrame(rows);table.to_csv(reportdir/"momentum_scan.csv",index=False)
    PL.jwrite(reportdir/"summary.json",dict(status="HADRON_CALIBRATION_MEASURED_NOT_FROZEN",jobs=len(q),clean_jobs=int(q.clean.sum()),
        warning_jobs=int((q.cross_section_warnings>0).sum()),unattributed_warning_lines=int(warn[None]),unattributed_other_lines=int(other[None]),
        seconds=run["seconds"],cohorts=rows,scope=plan["scope"]+" Entire failed/warned cohort nodes quarantined. No fit in raw audit."))
    print("jobs",len(q),"clean",int(q.clean.sum()),"warning jobs",int((q.cross_section_warnings>0).sum()),"seconds",run["seconds"])
    print(table.groupby(["pdg","cohort","node_status"]).size().to_string())
    print("REPORT",reportdir)

def compare(R,out,plan,ld):
    from muon_joint_source import load_joint
    reportdir=out/"comparison";need(not reportdir.exists(),"refusing overwrite comparison")
    need(sha(R/"muon_joint_source_v1/manifest.json")==plan["muon_manifest_sha256"],"muon baseline changed")
    old=PL.LUT(ld,"cell").ion;mu=load_joint(R,old)
    audit=json.loads((out/"audit/summary.json").read_text())
    run=json.loads((out/"heed/run.json").read_text())
    need(run["binary_sha256"]==plan["reference_binary_sha256"],"binary provenance")
    for f,h in run["sha256"].items():need(sha(out/"heed"/f)==h,"raw output changed")
    need(audit["status"]=="HADRON_CALIBRATION_MEASURED_NOT_FROZEN" and audit["jobs"]==EXPECTED,"audit census")
    need(audit["unattributed_warning_lines"]==audit["unattributed_other_lines"]==0,"unattributed diagnostics")
    t=pd.DataFrame(audit["cohorts"])
    need(len(t)==8*(2*len(BG)+len(MID)) and not t.duplicated(["pdg","bg","cohort"]).any(),"node census")
    clean=t[t.node_status=="ALL_CLEAN_CALIBRATION_NODE"]
    rows=[];skipped=[]
    m1=np.array([p.mean() for p in mu.pools]);m2=np.array([np.mean(p.astype(float)**2) for p in mu.pools])
    def interp(x,grid,y):return float(np.interp(np.log(x),np.log(grid),y))
    for pdg,g in t.groupby("pdg"):
        tr=g[g.cohort=="TRAIN_NORMAL"].sort_values("bg")
        need(len(tr)==len(BG) and np.allclose(tr.bg,BG,rtol=0,atol=1e-12) and (tr.jobs==TRAIN).all(),"training grid")
        train_ok=(tr.node_status=="ALL_CLEAN_CALIBRATION_NODE").all()
        if not train_ok:skipped.append(int(pdg))
        z2=4 if pdg==1000020040 else 1
        for v in g[g.cohort!="TRAIN_NORMAL"].itertuples(index=False):
            need(v.jobs==TEST,"test exposure")
            if v.node_status!="ALL_CLEAN_CALIBRATION_NODE":continue
            x=float(v.bg);L=float(v.path_mm)
            lam_mu=z2*mu.lam_for(x)
            mm=interp(x,mu.nodes,m1);mm2=interp(x,mu.nodes,m2)
            rates={"SCALED_MUON":lam_mu}
            marks={"MUON":(mm,mm2)}
            if train_ok:
                rates["SPECIES"]=interp(x,tr.bg,tr.lambda_per_mm)
                marks["SPECIES"]=(interp(x,tr.bg,tr.size_mean),interp(x,tr.bg,tr.size_second_moment))
            for rn,lam in rates.items():
                for mn,(a,b) in marks.items():
                    ne=lam*L*a
                    var=lam*L*b
                    # reference electron-count variance from track-level SEM.
                    rv=float(v.electron_sem)**2*v.clean_jobs
                    rows.append(dict(pdg=int(pdg),bg=x,cohort=v.cohort,rate_model=rn,mark_model=mn,
                      rate=lam,reference_rate=v.lambda_per_mm,reference_rate_sem=v.lambda_sem,
                      rate_delta=lam/v.lambda_per_mm-1,expected_electrons=ne,
                      reference_electrons=v.electrons_mean,reference_electron_sem=v.electron_sem,
                      electron_delta=ne/v.electrons_mean-1,expected_variance=var,reference_variance=rv,
                      variance_delta=var/rv-1 if rv>0 else None,mark_mean_delta=a/v.size_mean-1,
                      mark_second_moment_delta=b/v.size_second_moment-1))
    x=pd.DataFrame(rows)
    need(len(x)>0,"no clean tests")
    z=[]
    for (pdg,c,r,m),g in x.groupby(["pdg","cohort","rate_model","mark_model"]):
        v=dict(pdg=int(pdg),cohort=c,rate_model=r,mark_model=m,nodes=len(g))
        for k in ("rate_delta","electron_delta","variance_delta","mark_mean_delta","mark_second_moment_delta"):
            q=g[k].dropna().to_numpy(float)
            v[k+"_rms"]=float(np.sqrt(np.mean(q*q))) if len(q) else None
            v[k+"_mean"]=float(q.mean()) if len(q) else None
            v[k+"_max_abs"]=float(np.max(np.abs(q))) if len(q) else None
        z.append(v)
    reportdir.mkdir();x.to_csv(reportdir/"per_node.csv",index=False)
    compact=pd.DataFrame(z)
    compact.to_csv(reportdir/"scores.csv",index=False)
    PL.jwrite(reportdir/"summary.json",dict(status="HADRON_CANDIDATE_COMPARISON_NOT_FROZEN",clean_jobs=audit["clean_jobs"],total_jobs=audit["jobs"],
        quarantined_nodes=int(len(t)-len(clean)),species_training_grid_incomplete=skipped,scores=z,
        scope="All rates and first/second mark moments constructed using TRAIN_NORMAL only or prior fixed muon library. Convex log-bg interpolation of moments corresponds to neighboring empirical PMF mixture. No empirical draws, spatial model or response validation. Species fit refused if any training node quarantined; test nodes separately excluded. Equal-node residual RMS descriptive, no uncertainty on fitted predictions and no formal equivalence claim. Test used for candidate choice, later fresh native holdout required.",
        sha256={str(f):sha(f) for f in (out/"plan.json",out/"audit/summary.json",out/"heed/run.json",R/"muon_joint_source_v1/manifest.json")}))
    cols=["pdg","cohort","rate_model","mark_model","nodes","rate_delta_rms","rate_delta_max_abs","electron_delta_rms","variance_delta_rms"]
    print(compact[cols].to_string(index=False))
    print("INCOMPLETE SPECIES TRAINING GRIDS",skipped)
    print("REPORT",reportdir/"summary.json")
if __name__=="__main__":main()
