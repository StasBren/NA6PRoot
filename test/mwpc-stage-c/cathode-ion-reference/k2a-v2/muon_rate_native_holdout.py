#!/usr/bin/env python3
"""Fresh native-muon chord test of the rate-only candidate.
No selection on avalanche charge or K2A success, no fit to test results.
Reuse the traced Heed scan runner, with one unique cohort per native chord.
"""
import argparse,hashlib,json,sys
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"primary-lut"))
import primary_lut as PL
import fast10k_prepare as F
from muon_rate_candidate import RateOnlyMuonSource,load_scan
from muon_ionization_calibration_scan import COLS

EDGES=np.array([.5,1.,2.,6.,12.,25.,50.,100.,250.])
def need(ok,msg):
    if not ok:raise RuntimeError(msg)
def sha(p):return PL.sha256(p)
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("mode",choices=["prepare","report"])
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    ap.add_argument("--tag",default="v1")
    a=ap.parse_args();R=a.root.resolve()
    d=R/("muon_ionization_calibration_native_"+a.tag)
    ld=R/"lut_20261130T190842Z"
    cand=R/"muon_rate_candidate_v1"
    off=R/"muon_ionization_calibration_offgrid_v1"
    cal=R/"muon_ionization_calibration_v1"
    ref=R/"mixed_microscopic_panel_v1"
    model=json.loads((cand/"model.json").read_text())
    seal=json.loads((R/"fast10k_pilot100_v1/manifest.json").read_text())
    for k,n in (("lut_json_sha256","lut.json"),("lut_npz_sha256","lut.npz"),("ionization_npz_sha256","ionization.npz")):
        need(sha(ld/n)==seal[k],"frozen LUT mismatch")
    need(model["ionization_sha256"]==sha(ld/"ionization.npz") and model["training_scan_sha256"]==sha(cal/"audit/job_quality.csv"),"candidate provenance")
    old=PL.LUT(ld,"cell").ion;new=RateOnlyMuonSource(old,model)
    offplan=json.loads((off/"plan.json").read_text())
    need(offplan["candidate_sha256"]==sha(cand/"model.json"),"off-grid model changed")
    check=json.loads((cand/"offgrid_summary.json").read_text())
    need(check["status"]=="OFFGRID_TEST_DIAGNOSTIC" and all(v["nodes"]==16 and v["max_abs_rate_delta"]<.05 for v in check["summary"].values()),"off-grid rate gate")
    native=R/"mixed_crossings_100000_v1/crossings.csv"
    prior=ref/"panel.csv"
    need(sha(native)=="0436d081b1ec50106fee919d7304d9806300bd328dcbcaa26e9d222846824292","native hash")
    need(sha(prior)==json.loads((ref/"summary.json").read_text())["sha256"][str(prior)],"prior panel hash")
    if a.mode=="prepare":
        need(not d.exists(),"refusing overwrite")
        n=pd.read_csv(native,float_precision="round_trip")
        need(len(n)==93158,"native census")
        prev=pd.read_csv(prior)
        seen=set(zip(prev.event.astype(int),prev.track_id.astype(int)))
        rng=PL.rng_for("fresh-native-muon-rate",202612042)
        candidates=[];reject=Counter()
        for i,z in n[n.pdg.abs()==13].iterrows():
            key=(int(z.event),int(z.track_id))
            if key in seen:reject["PRIOR_PANEL_TRACK"]+=1;continue
            p=float(np.linalg.norm(z[["pu_in_GeV","pv_in_GeV","pw_in_GeV"]].to_numpy(float)))
            bg=p/PL.ION.MU_MASS_GEV
            if not .5<=bg<=250.:reject["OUTSIDE_RATE_DOMAIN"]+=1;continue
            try:
                p0,p1,frame,_=F.geometry(dict(z.to_dict(),momentum_GeV=p))
                L=float(np.linalg.norm(p1-p0));delta=(p1-p0)/L
                need(max(abs(p0[1]),abs(p1[1]))<=3.00001 and abs(.1*p0[1]+min(1e-4,.01*L)*delta[1])<.3,"Heed gas entry")
            except Exception:
                reject["GEOMETRY_OR_HEED_ENTRY"]+=1;continue
            b=int(np.clip(np.searchsorted(EDGES,bg,side="right")-1,0,len(EDGES)-2))
            cat="SHORT" if L<5.9 else "LONG" if L>12. else "ORDINARY_LENGTH"
            candidates.append(dict(panel_id=f"crossing_{i:08d}",event=key[0],track_id=key[1],hit_index=int(z.hit_index),
                station=int(z.station),det_id=int(z.det_id),pdg=int(z.pdg),p_GeV=p,bg=bg,bg_bin=b,path_mm=L,length_class=cat,
                native_path_mm=float(z.path_length_mm),edep_eV=float(z.edep_eV),
                **dict(zip(COLS[3:9],[*p0,*p1])),**frame))
        c=pd.DataFrame(candidates)
        need(len(c)>0,"no eligible tracks")
        picked=[]
        # Prefer rare bins first. One crossing per native track in entire panel.
        def take(g,count):
            added=0
            # Round robin in sign/station groups, random within group.
            queues={k:list(rng.permutation(v.index.to_numpy())) for k,v in g.groupby(["pdg","station"])}
            while added<count and any(queues.values()):
                for k in sorted(queues):
                    while queues[k]:
                        i=int(queues[k].pop());z=c.loc[i];key=(int(z.event),int(z.track_id))
                        if key in seen:continue
                        seen.add(key);picked.append(i);added+=1;break
                    if added==count:break
            return added
        for b,g in sorted(c.groupby("bg_bin"),key=lambda x:len(x[1])):
            a0=take(g[g.length_class=="SHORT"],2)
            a1=take(g[g.length_class=="LONG"],2)
            a2=take(g[g.length_class=="ORDINARY_LENGTH"],12)
            take(g,16-a0-a1-a2)
        panel=c.loc[picked].sort_values(["bg_bin","panel_id"]).reset_index(drop=True)
        need(len(panel)>0 and not panel.duplicated(["event","track_id"]).any(),"selection failed")
        used=set()
        for f in (cal/"jobs.csv",off/"jobs.csv",ref/"heed_reference_jobs.csv"):
            used.update(pd.read_csv(f,usecols=["seed"]).seed.astype(int))
        jobs=[];ix=[]
        for z in panel.itertuples(index=False):
            for rep in range(30):
                ident=f"native_{z.panel_id}_r{rep:03d}"
                seed=1+int(hashlib.sha256(("native-muon-rate-20261204|"+ident).encode()).hexdigest()[:12],16)%2000000000
                while seed in used:seed=seed%2000000000+1
                used.add(seed)
                jobs.append(dict(zip(COLS,(ident,z.pdg,z.p_GeV,z.u0,z.v0,z.w0,z.u1,z.v1,z.w1,seed))))
                ix.append(dict(id=ident,bg=z.bg,cohort=z.panel_id,replicate=rep,path_mm=z.path_mm))
        d.mkdir()
        panel.to_csv(d/"panel.csv",index=False,float_format="%.17g")
        pd.DataFrame(jobs).sample(frac=1,random_state=20261206).to_csv(d/"jobs.csv",index=False,float_format="%.17g")
        pd.DataFrame(ix).to_csv(d/"index.csv",index=False,float_format="%.17g")
        plan=dict(status="NATIVE_TEST_PLANNED",jobs=len(jobs),crossings=len(panel),repeats=30,
            candidate_sha256=sha(cand/"model.json"),panel_sha256=sha(d/"panel.csv"),native_sha256=sha(native),
            prior_panel_sha256=sha(prior),frozen_ionization_sha256=sha(ld/"ionization.npz"),
            jobs_sha256=sha(d/"jobs.csv"),index_sha256=sha(d/"index.csv"),
            bg_edges=EDGES.tolist(),eligible_crossings=len(c),rejections=dict(reject),
            selected_by_bin=panel.bg_bin.value_counts().sort_index().to_dict(),
            selected_by_length=panel.length_class.value_counts().to_dict(),
            native_events=int(panel.event.nunique()),
            scope="New tracks from existing 147-collision native bank, excluding all prior microscopic-panel tracks. Stratified quotas, not population weighted. No selection on old response or K2A success. 30 independent Heed draws per selected straight chord; no fit. One cohort per chord.")
        PL.jwrite(d/"plan.json",plan)
        print(json.dumps(plan,indent=2));return
    out=d/"candidate_audit";need(not out.exists(),"refusing overwrite")
    q,plan=load_scan(d,ld)
    need(plan["candidate_sha256"]==sha(cand/"model.json") and plan["panel_sha256"]==sha(d/"panel.csv") and plan["native_sha256"]==sha(native),"test provenance")
    panel=pd.read_csv(d/"panel.csv",float_precision="round_trip")
    need(len(panel)==plan["crossings"] and panel.panel_id.is_unique and not panel.duplicated(["event","track_id"]).any(),"panel identity")
    need(set(q.cohort)==set(panel.panel_id) and (q.groupby("cohort").size()==30).all(),"reference census")
    rows=[]
    for z in panel.itertuples(index=False):
        g=q[q.cohort==z.panel_id]
        need(np.allclose(g.bg,z.bg,rtol=0,atol=1e-12) and np.allclose(g.path_mm,z.path_mm,rtol=0,atol=1e-12),"chord identity")
        nc=float(g.clusters.mean());ne=float(g.reported_electrons.mean())
        c0=old.lam_for(z.bg)*z.path_mm;c1=new.lam_for(z.bg)*z.path_mm
        m=float(old.sizes.mean());m2=float(np.mean(old.sizes.astype(float)**2))
        rows.append(dict(**z._asdict(),heed_clusters=nc,heed_electrons=ne,heed_kept=float(g.kept_electrons.mean()),
            heed_cluster_sem=float(g.clusters.std(ddof=1)/np.sqrt(len(g))),
            heed_electron_sem=float(g.reported_electrons.std(ddof=1)/np.sqrt(len(g))),
            heed_cluster_fano=float(g.clusters.var(ddof=1)/nc) if nc>0 else None,
            heed_electron_fano=float(g.reported_electrons.var(ddof=1)/ne) if ne>0 else None,
            old_clusters=c0,new_clusters=c1,old_electrons=c0*m,new_electrons=c1*m,
            new_electron_variance=c1*m2))
    t=pd.DataFrame(rows)
    def describe(x):
        result=dict(crossings=len(x),events=int(x.event.nunique()),path_mm_range=[float(x.path_mm.min()),float(x.path_mm.max())])
        # Resample native events, retaining their selected crossing groups.
        for k in ("clusters","electrons"):
            v=x.groupby("event")[["heed_"+k,"old_"+k,"new_"+k]].sum().to_numpy()
            total=v.sum(axis=0)
            rng=PL.rng_for("native-rate-event-bootstrap",k,len(x),int(x.event.min()))
            draws=v[rng.integers(len(v),size=(2000,len(v)))].sum(axis=1)
            valid=draws[:,0]>0
            ci=np.quantile(draws[valid,2]/draws[valid,0]-1,[.025,.975]).tolist() if valid.any() else None
            result[k]=dict(heed_mean=float(total[0]/len(x)),old_expected_mean=float(total[1]/len(x)),
                new_expected_mean=float(total[2]/len(x)),old_relative_delta=float(total[1]/total[0]-1) if total[0]>0 else None,
                new_relative_delta=float(total[2]/total[0]-1) if total[0]>0 else None,new_event_bootstrap95=ci,
                heed_reference_sem_equal_crossing=float(np.sqrt(np.sum(x["heed_"+("cluster" if k=="clusters" else "electron")+"_sem"]**2))/len(x)))
        return result
    report=dict(status="NATIVE_RATE_TEST_DIAGNOSTIC_NOT_FROZEN",all=describe(t),
        by_bg_bin={str(k):describe(g) for k,g in t.groupby("bg_bin")},
        by_length={str(k):describe(g) for k,g in t.groupby("length_class")},
        by_pdg={str(k):describe(g) for k,g in t.groupby("pdg")},
        scope="Analytic expected generated electrons, before retention, with frozen pooled size distribution. Event-group bootstrap describes this stratified panel, not calibration uncertainty or detector population. Reference sampling SEM separate. No fit or physical efficiency estimate.")
    out.mkdir();t.to_csv(out/"per_crossing.csv",index=False)
    PL.jwrite(out/"summary.json",report)
    print(json.dumps(report,indent=2))
if __name__=="__main__":main()
