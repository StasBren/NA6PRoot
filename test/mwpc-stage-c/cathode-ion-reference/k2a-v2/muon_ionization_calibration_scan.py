#!/usr/bin/env python3
"""Independent synthetic muon chord calibration of the TrackHeed source.
No avalanches, Geant4, fit or change to frozen model. Keep independent
normal-incidence training, normal repeat and inclined geometry test populations.
"""
import argparse,hashlib,json,re,subprocess,sys,time
from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"primary-lut"))
import primary_lut as PL

BG=[.5,.65,.85,1.,1.5,2.,3.,4.5,6.,9.,12.,18.,25.,50.,100.,160.,250.]
COLS=["id","pdg","p_GeV","u0","v0","w0","u1","v1","w1","seed"]
def need(ok,msg):
    if not ok:raise RuntimeError(msg)
def sha(p):return PL.sha256(p)
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("mode",choices=["prepare","run","report"])
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    ap.add_argument("--tag",default="v1")
    ap.add_argument("--heed-bin",type=Path)
    ap.add_argument("--train",type=int,default=500)
    ap.add_argument("--test",type=int,default=250)
    a=ap.parse_args();R=a.root.resolve();out=R/("muon_ionization_calibration_"+a.tag)
    ld=R/"lut_20261130T190842Z"
    if a.mode=="prepare":
        need(not out.exists(),"refusing overwrite")
        need(a.train>=20 and a.test>=20 and a.train%2==0 and a.test%2==0,"even train/test counts >=20")
        seal=json.loads((R/"fast10k_pilot100_v1/manifest.json").read_text())
        for k,n in (("lut_json_sha256","lut.json"),("lut_npz_sha256","lut.npz"),("ionization_npz_sha256","ionization.npz")):
            need(sha(ld/n)==seal[k],"frozen LUT mismatch")
        prior=pd.read_csv(R/"mixed_microscopic_panel_v1/heed_reference_jobs.csv",usecols=["seed"])
        used=set(prior.seed.astype(int));jobs=[];idx=[]
        for ib,bg in enumerate(BG):
            for cohort,N,end in (("TRAIN_NORMAL",a.train,(.75,-3.,0.)),("TEST_NORMAL",a.test,(.75,-3.,0.)),("TEST_INCLINED",a.test,(6.75,-3.,6.))):
                for i in range(N):
                    ident=f"bg{ib:02d}_{cohort.lower()}_{i:04d}"
                    seed=1+int(hashlib.sha256(("muon-calibration-20261204|"+ident).encode()).hexdigest()[:12],16)%2000000000
                    need(seed not in used,"seed collision; refuse")
                    used.add(seed);pdg=13 if i%2==0 else -13
                    start=(.75,3.,0.);p=bg*PL.ION.MU_MASS_GEV
                    jobs.append(dict(zip(COLS,(ident,pdg,p,*start,*end,seed))))
                    idx.append(dict(id=ident,bg=bg,cohort=cohort,replicate=i,path_mm=float(np.linalg.norm(np.array(end)-start))))
        # Interleave momenta, signs and cohorts in deterministic random order.
        j=pd.DataFrame(jobs).sample(frac=1,random_state=20261204).reset_index(drop=True)
        out.mkdir();j.to_csv(out/"jobs.csv",index=False,float_format="%.17g")
        pd.DataFrame(idx).to_csv(out/"index.csv",index=False,float_format="%.17g")
        PL.jwrite(out/"plan.json",dict(status="PLANNED_NOT_SIMULATED",jobs=len(j),bg=BG,train_per_node=a.train,test_per_node_per_geometry=a.test,
          frozen_ionization_sha256=sha(ld/"ionization.npz"),jobs_sha256=sha(out/"jobs.csv"),index_sha256=sha(out/"index.csv"),
          scope="Synthetic fixed-momentum straight chords, 6 mm normal and sqrt(108) mm inclined, balanced muon signs; not a native population or experimental calibration. Independent RNG seeds; training and test cohorts separated before generation."))
        print("PREPARED",len(j),"jobs",out);return
    plan=json.loads((out/"plan.json").read_text())
    need(sha(out/"jobs.csv")==plan["jobs_sha256"] and sha(out/"index.csv")==plan["index_sha256"],"plan changed")
    need(sha(ld/"ionization.npz")==plan["frozen_ionization_sha256"],"frozen source changed")
    d=out/"heed"
    if a.mode=="run":
        need(a.heed_bin is not None and a.heed_bin.is_file(),"missing trace executable")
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
    st=pd.read_csv(d/"status.csv");cl=pd.read_csv(d/"clusters.csv")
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
    ion=PL.LUT(ld,"cell").ion
    rows=[]
    for (bg,cohort),x in q.groupby(["bg","cohort"],sort=True):
        g=x[x.clean];c=cl[cl.id.isin(g.id)]
        v=dict(bg=float(bg),cohort=cohort,jobs=len(x),clean_jobs=len(g),warned_jobs=int((x.cross_section_warnings>0).sum()),
          other_diagnostic_jobs=int((x.other_diagnostics>0).sum()),failed_jobs=int((x.status!="HEED_COMPLETE").sum()),
          frozen_lambda=ion.lam_for(bg),path_mm=float(x.path_mm.iloc[0]))
        if len(g):
            N=int(g.clusters.sum());L=float(g.path_mm.sum());K=c.n_original.to_numpy(float);E=float(K.sum())
            lam=N/L;mu=float(g.clusters.mean());sem=float(g.clusters.std(ddof=1)/np.sqrt(len(g))/v["path_mm"]) if len(g)>1 else None
            v.update(clusters=N,lambda_per_mm=lam,lambda_sem=sem,relative_frozen_lambda=ion.lam_for(bg)/lam-1 if lam else None,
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
    PL.jwrite(reportdir/"summary.json",dict(status="CALIBRATION_SCAN_NOT_FITTED",jobs=len(q),clean_jobs=int(q.clean.sum()),
        warning_jobs=int((q.cross_section_warnings>0).sum()),unattributed_warning_lines=int(warn[None]),unattributed_other_lines=int(other[None]),
        seconds=run["seconds"],cohorts=rows,scope=plan["scope"]+" No fit performed; do not fit to test cohorts. Warnings quarantined. No experimental accuracy claim."))
    print("jobs",len(q),"clean",int(q.clean.sum()),"warning jobs",int((q.cross_section_warnings>0).sum()),"seconds",run["seconds"])
    print(table.reindex(columns=["bg","cohort","clean_jobs","warned_jobs","lambda_per_mm","lambda_sem","frozen_lambda","relative_frozen_lambda","size_mean","cluster_fano"]).to_string(index=False))
    print("REPORT",reportdir)
if __name__=="__main__":main()
