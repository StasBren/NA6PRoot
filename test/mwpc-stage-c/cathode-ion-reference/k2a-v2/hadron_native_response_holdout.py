#!/usr/bin/env python3
"""Native unit-charge hadron holdout: direct Heed, charge-scaled muon marks,
and HADRON_JOINT_V1. Common frozen LUT2 and central33 endpoint, no refit.
Retain all refusals. Not independent avalanche or ion-transport validation.
"""
import argparse,json,sys,subprocess,time
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"primary-lut"))
import primary_lut as PL
import fast10k_prepare as F
from muon_rate_candidate import load_scan
from muon_joint_source import load_joint
from hadron_joint_source import load_heavy
from hadron_heed_calibration import SPECIES

MODELS=["HEED","MUON_MARKS","HADRON_JOINT"]

KID="44ffdfa79e026c9b737b27d036e9374ad05af82b1d3fd4d8553aaba8a4087a97"
PCOLS=["primary","cluster","k0","du0_mm","v0_mm","w0_mm","t0_ns"]
QCOLS=["Q_U_ion_100ns_fC","Q_V_ion_100ns_fC","Q_UV_ion_100ns_fC"]
def need(ok,msg):
    if not ok:raise RuntimeError(msg)
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    ap.add_argument("--central-bin",type=Path,required=True)
    ap.add_argument("--tag",default="v1")
    ap.add_argument("--avalanche-repeats",type=int,default=2)
    a=ap.parse_args();need(1<=a.avalanche_repeats<=20,"repeats 1..20")
    R=a.root.resolve();ref=R/"muon_ionization_calibration_hadron_native_v1";out=ref/("response_audit_"+a.tag)
    need(not out.exists(),"refusing overwrite")
    need(a.central_bin.is_file(),"missing central endpoint executable")
    src=ref/"heed";joint_manifest=R/"hadron_joint_source_v1/manifest.json"
    mu_manifest=R/"muon_joint_source_v1/manifest.json"
    ld=R/"lut_20261130T190842Z";seal=json.loads((R/"fast10k_pilot100_v1/manifest.json").read_text())
    for key,n in (("lut_json_sha256","lut.json"),("lut_npz_sha256","lut.npz"),("ionization_npz_sha256","ionization.npz")):
        need(PL.sha256(ld/n)==seal[key],"LUT hash mismatch")
    kd=R/"k2a_central33_v2/kernel";ext=json.loads((kd.parent/"summary.json").read_text())
    need(ext["old_nodes_bitwise_equal"] is True,"kernel extension gate")
    for n in ("K.npy","KPHI0.npy","kernel.json"):need(PL.sha256(kd/n)==ext["sha256"][str(kd/n)],"kernel hash mismatch")
    lut=PL.LUT(ld,"cell")
    mu=load_joint(R,lut.ion)
    heavy=load_heavy(R,lut.ion)
    q,plan=load_scan(ref,ld)
    need(plan["heavy_sha256"]==PL.sha256(joint_manifest)=="f37e0e7254552be042209c798a10cbd445aba7b75586ffbeb13c4584a983bed0" and plan["panel_sha256"]==PL.sha256(ref/"panel.csv")=="70683d6db6daa99020894ce99d332b0969bf67c71dfe754d907762291317fdb6","holdout provenance")
    need(plan["jobs"]==4890 and plan["crossings"]==163 and plan["repeats"]==30,"fixed holdout census")
    run=json.loads((src/"run.json").read_text())
    calrun=json.loads((R/"hadron_heed_calibration_v1/heed/run.json").read_text())
    need(run["binary_sha256"]==calrun["binary_sha256"],"reference binary changed")
    panel=pd.read_csv(ref/"panel.csv",float_precision="round_trip").set_index("panel_id")
    need(panel.index.is_unique and len(panel)==plan["crossings"] and len(q)==plan["jobs"]
         and set(q.cohort)==set(panel.index) and (q.groupby("cohort").size()==plan["repeats"]).all(),"holdout census")
    need(not panel.duplicated(["event","track_id"]).any() and panel.event.nunique()==94,"distinct track/event census")
    need(panel.pdg.value_counts().to_dict()=={2212:64,211:32,-211:32,321:24,-321:7,1000010020:4},"species census")
    need(set(q.pdg)==set(panel.pdg),"reference species census")
    need(not q.duplicated(["cohort","replicate"]).any() and all(set(g.replicate)==set(range(30)) for _,g in q.groupby("cohort")),"reference replicate identities")
    q=q.rename(columns={"cohort":"panel_id"})
    analytic=[]
    mu_m1=np.array([p.mean() for p in mu.pools]);mu_m2=np.array([np.mean(p.astype(float)**2) for p in mu.pools])
    for ident,z in panel.iterrows():
        bg=float(z.bg);L=float(z.path_mm);pdg=int(z.pdg)
        need(.5<=bg<=250. and np.isclose(bg,z.p_GeV/SPECIES[pdg][1],rtol=1e-12),"native bg")
        h=heavy[pdg];nc,ne,var=h.expected(bg,L);mc=mu.lam_for(bg)*L
        need(np.isclose(nc,mc,rtol=1e-12),"rate arms differ")
        analytic.append(dict(panel_id=ident,event=int(z.event),pdg=pdg,bg=bg,bg_bin=int(z.bg_bin),length_class=z.length_class,
            expected_clusters=nc,muon_expected_electrons=mc*float(np.interp(np.log(bg),np.log(mu.nodes),mu_m1)),
            muon_expected_variance=mc*float(np.interp(np.log(bg),np.log(mu.nodes),mu_m2)),
            joint_expected_electrons=ne,joint_expected_variance=var))
    analytic=pd.DataFrame(analytic).set_index("panel_id")
    prim=pd.read_csv(src/"primaries.csv",float_precision="round_trip")
    prim=prim[prim.id.isin(q.id)]
    need(not prim.duplicated(["id","primary"]).any(),"duplicate primaries")
    groups={k:g[PCOLS].sort_values("primary").reset_index(drop=True) for k,g in prim.groupby("id")}
    out.mkdir();(out/"moments").mkdir()
    rows=[];jobs=[];start=time.perf_counter()
    for z in q.itertuples(index=False):
        native=panel.loc[z.panel_id]
        p0=np.array([native.u0,native.v0,native.w0]);p1=np.array([native.u1,native.v1,native.w1]);p=float(native.p_GeV)
        frame={k:native[k] for k in ("patch_shift_cm","u_in_mm","w_in_mm","base_U","base_V","stereo_tan","strip_pitch_mm")}
        frame["base_U"]=int(frame["base_U"]);frame["base_V"]=int(frame["base_V"])
        need(np.allclose(p0,[z.u0,z.v0,z.w0],rtol=0,atol=1e-9) and np.allclose(p1,[z.u1,z.v1,z.w1],rtol=0,atol=1e-9),"chord mismatch "+z.id)
        H=groups.get(z.id,pd.DataFrame(columns=PCOLS))
        pdg=int(native.pdg);bg=float(native.bg)
        need(int(z.pdg)==pdg and np.isclose(z.p_GeV,p,rtol=1e-12) and np.isclose(z.bg,bg,rtol=1e-12),"reference kinematics")
        E,st=mu.generate(p0,p1,bg,PL.rng_for("hadron-holdout-muon-marks",202612056,z.id))
        J,jst=heavy[pdg].generate(p0,p1,bg,PL.rng_for("hadron-holdout-pooled-marks",202612056,z.id))
        need(len(H)==z.kept_electrons,"Heed retained count mismatch")
        for name,P,cl,reported,ss in (("HEED",H,z.clusters,z.reported_electrons,{}),("MUON_MARKS",E,st["clusters"],st["electrons_original"],st),("HADRON_JOINT",J,jst["clusters"],jst["electrons_original"],jst)):
            # The two statistical arms use identical spatial placement and cuts; only mark library/grid differs.
            inside=int((np.hypot(P.du0_mm.to_numpy(float),P.v0_mm.to_numpy(float))<=.015).sum())
            for rep in range(a.avalanche_repeats):
                tag=f"{z.id}_{name.lower()}_a{rep:02d}"
                row=dict(id=tag,panel_id=z.panel_id,heed_rep=z.replicate,aval_rep=rep,model=name,
                    event=int(native.event),pdg=pdg,bg=bg,bg_bin=int(native.bg_bin),length_class=native.length_class,station=int(native.station),
                    momentum_GeV=p,path_mm=float(np.linalg.norm(p1-p0)),clusters=int(cl),
                    reported_electrons=int(reported),n_primaries=len(P),inside_wire_starts=inside,
                    template_subset=ss.get("template_subset"),template_resampled=ss.get("template_resampled_larger_than_any"),template_none=ss.get("template_none"),
                    dropped_gas=ss.get("electrons_dropped_outside_gas"),dropped_wire=ss.get("electrons_dropped_inside_wire"),
                    n_clouds=None,birth_fC=None,status="SOURCE_READY",k2a_status="",omitted_fC=None,
                    **{k:None for k in QCOLS})
                rows.append(row)
                if len(P)==0:
                    row.update(status="NO_PRIMARY_ELECTRONS",n_clouds=0,birth_fC=0.,omitted_fC=0.,**{k:0. for k in QCOLS});continue
                rng=PL.rng_for("hadron-holdout-avalanche",202612056,z.id,name,rep)
                try:
                    m=PL.moments_rows(P,frame,lambda x:lut.draw(x.du0_mm,x.v0_mm,rng))
                except Exception as e:
                    row.update(status="LUT_FAILED",k2a_status=str(e));continue
                row.update(n_clouds=len(m),birth_fC=float(m.N_fC.sum()))
                if not len(m):
                    row.update(status="NO_AVALANCHE_CLOUDS",omitted_fC=0.,**{k:0. for k in QCOLS});continue
                mp=out/"moments"/(tag+".csv");PL.write_moments(m,mp)
                row["status"]="K2A_READY"
                jobs.append(dict(zip(F.COLS,(tag,str(mp),native.edep_eV,len(P),name,int(native.station)))))
    need(len(rows)==3*len(q)*a.avalanche_repeats,"response job census")
    pd.DataFrame(rows).to_csv(out/"prepared_ledger.csv",index=False)
    pd.DataFrame(jobs,columns=F.COLS).to_csv(out/"jobs.csv",index=False)
    prep_s=time.perf_counter()-start;start=time.perf_counter()
    need(len(jobs)>0,"no K2A jobs")
    with (out/"batch.log").open("w") as log:
        subprocess.run([str(a.central_bin.resolve()),"--kernel",str(kd),"--kernel-id",KID,
          "--manifest",str(out/"jobs.csv"),"--out",str(out/"batch.csv")],stdout=log,stderr=subprocess.STDOUT,check=True)
    batch_s=time.perf_counter()-start
    batch=pd.read_csv(out/"batch.csv").set_index("id")
    need(batch.index.is_unique and set(batch.index)=={j["id"] for j in jobs},"batch census")
    for row in rows:
        if row["status"]!="K2A_READY":continue
        x=batch.loc[row["id"]]
        need(int(x.n_primaries)==row["n_primaries"] and int(x.n_clouds)==row["n_clouds"] and np.isclose(x.Q_avalanche_fC,row["birth_fC"],rtol=1e-9,atol=1e-8),"birth census")
        usable=str(x.k2a_usable).lower()=="true"
        row.update(k2a_status=x.k2a_status,omitted_fC=float(x.omitted_fC),status="K2A_COMPUTED" if usable else "K2A_BLOCKED_DOMAIN")
        need(row["omitted_fC"]>=0,"negative omitted")
        if row["omitted_fC"]:
            need(usable and row["omitted_fC"]<=.001 and row["omitted_fC"]/row["birth_fC"]<=1e-6,"omission policy")
        if usable:
            need(np.isfinite([float(x[k]) for k in QCOLS]).all(),"nonfinite usable response")
            row.update({k:float(x[k]) for k in QCOLS})
    d=pd.DataFrame(rows);d.to_csv(out/"ledger.csv",index=False)
    need(d.id.is_unique and not d.duplicated(["panel_id","heed_rep","aval_rep","model"]).any(),"ledger identity")
    need((d.groupby(["panel_id","heed_rep","aval_rep"]).size()==3).all(),"complete ledger")
    need(d.loc[d.status.isin(["LUT_FAILED","K2A_BLOCKED_DOMAIN"]),QCOLS].isna().all().all(),"unknown response was assigned charge")
    fields=["clusters","reported_electrons","n_primaries","birth_fC"]+QCOLS
    # Compare only complete triple indices, including both avalanche draws.
    # Equal crossing weights for means; event-cluster bootstrap, not iid rows.
    def compare(x,k):
        wide=x.pivot(index=["panel_id","heed_rep","aval_rep"],columns="model",values=k).reindex(columns=MODELS)
        ok=wide.notna().all(axis=1).groupby(level=[0,1]).all()
        v=wide.loc[wide.index.droplevel(2).isin(ok[ok].index)]
        g=v.groupby(level=[0,1]).mean().groupby(level=0).mean()
        result=dict(pairs=int(ok.sum()),excluded_pairs=int((~ok).sum()),crossings=len(g),models={})
        if not len(g):return result
        var=v.groupby(level=[0,2]).var(ddof=1).groupby(level=0).mean().dropna()
        ev=g.assign(event=[int(panel.loc[i,"event"]) for i in g.index]).groupby("event")[MODELS].sum().to_numpy()
        sums=ev.sum(axis=0)
        result.update(events=len(ev),variance_crossings=len(var))
        rng=PL.rng_for("hadron-holdout-bootstrap",k,len(x),int(panel.loc[g.index,"event"].min()))
        draws=ev[rng.integers(len(ev),size=(2000,len(ev)))].sum(axis=1)
        good=draws[:,0]>0
        for ii,name in enumerate(MODELS):
            vv=float(var[name].mean()) if len(var) else None
            hv=float(var.HEED.mean()) if len(var) else None
            result["models"][name]=dict(mean=float(sums[ii]/len(g)),relative_delta=float(sums[ii]/sums[0]-1) if sums[0]>0 else None,
                event_bootstrap95=np.quantile(draws[good,ii]/draws[good,0]-1,[.025,.975]).tolist() if good.any() and len(ev)>=5 else None,
                within_crossing_variance=vv,variance_delta=vv/hv-1 if vv is not None and hv is not None and hv>0 else None,
                pooled_quantiles=np.quantile(v[name],[.1,.5,.9,.95,.99]).tolist(),zero_fraction=float((v[name]==0).mean()))
        return result
    def group(x):
        res={k:compare(x,k) for k in fields}
        res["statuses"]=pd.crosstab(x.model,x.status).to_dict("index")
        srcs=x[x.aval_rep==0]
        res["source_census"]=srcs.groupby("model")[["inside_wire_starts","template_subset","template_resampled","template_none","dropped_gas","dropped_wire"]].sum(min_count=1).to_dict("index")
        # Analytic expectations before retention; compare same crossings,
        # not empirical sampling noise or selection on downstream success.
        ids=sorted(x.panel_id.unique())
        aa=analytic.loc[ids]
        means=srcs.groupby(["panel_id","model"])[["clusters","reported_electrons"]].mean()
        hc=means.xs("HEED",level=1).clusters.sum();he=means.xs("HEED",level=1).reported_electrons.sum()
        res["analytic"]=dict(expected_cluster_delta=float(aa.expected_clusters.sum()/hc-1) if hc>0 else None,
            muon_expected_electron_delta=float(aa.muon_expected_electrons.sum()/he-1) if he>0 else None,
            joint_expected_electron_delta=float(aa.joint_expected_electrons.sum()/he-1) if he>0 else None)
        return res
    # Record measured source means beside exact pre-retention expectations.
    srcmeans=d[d.aval_rep==0].groupby(["panel_id","model"])[["clusters","reported_electrons","n_primaries"]].mean().unstack("model")
    srcmeans.columns=["sample_"+k+"_"+name.lower() for k,name in srcmeans.columns]
    analytic.join(srcmeans,validate="one_to_one").to_csv(out/"analytic_per_crossing.csv")
    d[d.status.isin(["LUT_FAILED","K2A_BLOCKED_DOMAIN"])].to_csv(out/"blocked_rows.csv",index=False)
    report=dict(status="HADRON_NATIVE_RESPONSE_DIAGNOSTIC_NOT_FROZEN",crossings=len(panel),
        source_realizations_per_crossing=plan["repeats"],avalanche_repeats=a.avalanche_repeats,rows=len(d),
        all=group(d),ordinary=group(d[d.length_class=="ORDINARY_LENGTH"]),
        by_pdg={str(b):group(x) for b,x in d.groupby("pdg")},
        by_bg_bin={str(b):group(x) for b,x in d.groupby("bg_bin")},
        by_length={str(b):group(x) for b,x in d.groupby("length_class")},
        seconds=dict(prepare=prep_s,batch=batch_s),
        scope="163 unused native tracks, same collision bank; unit charge only, no native alpha or pbar evidence. Muon marks use original 17-node grid, pooled marks 14-node grid; both same rate, spatial templates, zero t0 and cuts. Heed uses actual source positions/times. Independent draws, matched geometry/replicate indices not paired microscopic collisions. Conditional complete triple indices and equal crossing weight, event bootstrap conditional on fitted models, suppressed for <5 events; descriptive pooled quantiles and within-crossing variances (single draw, averaged over avalanche replica indices). Stratified panel not population-weighted. No independent avalanche/ion transport, electronics, resolution or physical equivalence claim.",
        sha256={str(f):PL.sha256(f) for f in [ref/"plan.json",ref/"audit/job_quality.csv",src/"primaries.csv",src/"run.json",ref/"panel.csv",joint_manifest,mu_manifest,ld/"lut.npz",ld/"ionization.npz",a.central_bin,kd/"kernel.json",Path(__file__).resolve(),out/"ledger.csv",out/"analytic_per_crossing.csv"]})
    PL.jwrite(out/"summary.json",report)
    table=[]
    for name,g in [("ALL",report["all"]),("ORDINARY",report["ordinary"])]+list(report["by_pdg"].items())+[(("BG_"+k),v) for k,v in report["by_bg_bin"].items()]:
        for k in ("clusters","reported_electrons","n_primaries","birth_fC",QCOLS[-1]):
            v=g[k]
            if not v["crossings"]:continue
            table.append(dict(scope=name,observable=k,crossings=v["crossings"],pairs=v["pairs"],excluded=v["excluded_pairs"],
                heed_mean=v["models"]["HEED"]["mean"],muon_delta=v["models"]["MUON_MARKS"]["relative_delta"],
                joint_delta=v["models"]["HADRON_JOINT"]["relative_delta"],joint_var_delta=v["models"]["HADRON_JOINT"]["variance_delta"]))
    pd.DataFrame(table).to_csv(out/"comparison_table.csv",index=False)
    print(pd.DataFrame(table).to_string(index=False))
    print("STATUSES",json.dumps(report["all"]["statuses"]))
    print("ANALYTIC",json.dumps(report["all"]["analytic"]))
    print("SECONDS",report["seconds"])
    print("REPORT",out/"summary.json")
if __name__=="__main__":main()
