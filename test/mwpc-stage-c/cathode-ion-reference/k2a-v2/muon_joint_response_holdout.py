#!/usr/bin/env python3
"""Compare original, joint and Heed sources on fresh native chords with identical frozen downstream models.
Not an independent microscopic avalanche or K2A physical validation. No refit.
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
    R=a.root.resolve();ref=R/("muon_ionization_calibration_joint_"+a.tag);out=ref/"response_audit"
    need(not out.exists(),"refusing overwrite")
    need(a.central_bin.is_file(),"missing central endpoint executable")
    src=ref/"heed";joint_manifest=R/"muon_joint_source_v1/manifest.json"
    ld=R/"lut_20261130T190842Z";seal=json.loads((R/"fast10k_pilot100_v1/manifest.json").read_text())
    for key,n in (("lut_json_sha256","lut.json"),("lut_npz_sha256","lut.npz"),("ionization_npz_sha256","ionization.npz")):
        need(PL.sha256(ld/n)==seal[key],"LUT hash mismatch")
    kd=R/"k2a_central33_v2/kernel";ext=json.loads((kd.parent/"summary.json").read_text())
    need(ext["old_nodes_bitwise_equal"] is True,"kernel extension gate")
    for n in ("K.npy","KPHI0.npy","kernel.json"):need(PL.sha256(kd/n)==ext["sha256"][str(kd/n)],"kernel hash mismatch")
    lut=PL.LUT(ld,"cell")
    joint=load_joint(R,lut.ion)
    q,plan=load_scan(ref,ld)
    need(plan["joint_sha256"]==PL.sha256(joint_manifest) and plan["panel_sha256"]==PL.sha256(ref/"panel.csv"),"joint holdout provenance")
    panel=pd.read_csv(ref/"panel.csv",float_precision="round_trip").set_index("panel_id")
    need(panel.index.is_unique and len(panel)==plan["crossings"] and len(q)==plan["jobs"]
         and set(q.cohort)==set(panel.index) and (q.groupby("cohort").size()==plan["repeats"]).all(),"holdout census")
    q=q.rename(columns={"cohort":"panel_id"})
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
        E,st=lut.ion.generate(p0,p1,p/PL.ION.MU_MASS_GEV,PL.rng_for("joint-holdout-old",202612045,z.id),spread="empirical")
        J,jst=joint.generate(p0,p1,p/PL.ION.MU_MASS_GEV,PL.rng_for("joint-holdout-new",202612045,z.id))
        need(len(H)==z.kept_electrons,"Heed retained count mismatch")
        for name,P,cl,reported in (("HEED",H,z.clusters,z.reported_electrons),("ORIGINAL",E,st["clusters"],st["electrons_original"]),("JOINT",J,jst["clusters"],jst["electrons_original"])):
            # Preserve original source populations, including empirical wire-interior starts if any.
            inside=int((np.hypot(P.du0_mm.to_numpy(float),P.v0_mm.to_numpy(float))<=.015).sum())
            for rep in range(a.avalanche_repeats):
                tag=f"{z.id}_{name.lower()}_a{rep:02d}"
                row=dict(id=tag,panel_id=z.panel_id,heed_rep=z.replicate,aval_rep=rep,model=name,
                    event=int(native.event),bg_bin=int(native.bg_bin),length_class=native.length_class,station=int(native.station),
                    momentum_GeV=p,path_mm=float(np.linalg.norm(p1-p0)),clusters=int(cl),
                    reported_electrons=int(reported),n_primaries=len(P),inside_wire_starts=inside,
                    n_clouds=None,birth_fC=None,status="SOURCE_READY",k2a_status="",omitted_fC=None,
                    **{k:None for k in QCOLS})
                rows.append(row)
                if len(P)==0:
                    row.update(status="NO_PRIMARY_ELECTRONS",n_clouds=0,birth_fC=0.,omitted_fC=0.,**{k:0. for k in QCOLS});continue
                rng=PL.rng_for("joint-holdout-avalanche",202612045,z.id,name,rep)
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
        if usable:row.update({k:float(x[k]) for k in QCOLS})
    d=pd.DataFrame(rows);d.to_csv(out/"ledger.csv",index=False)
    # All three arms must be available for a matched source index. Keep
    # genuine zeros; unknown response is never zero. Equal crossing weights.
    def compare(x,k):
        keys=["panel_id","heed_rep","model"]
        p=x.groupby(keys)[k].mean().unstack()
        valid=x.groupby(keys)[k].count().unstack()
        ok=(valid[["HEED","ORIGINAL","JOINT"]]==a.avalanche_repeats).all(axis=1)
        p=p.reindex(valid.index).loc[ok].dropna()
        g=p.groupby(level=0).mean()
        if not len(g):return dict(pairs=0,crossings=0,excluded_pairs=len(valid))
        g["event"]=[int(panel.loc[i,"event"]) for i in g.index]
        v=g.groupby("event")[["HEED","ORIGINAL","JOINT"]].sum().to_numpy()
        sums=v.sum(axis=0)
        rng=PL.rng_for("joint-holdout-bootstrap",k,len(x),int(g.event.min()))
        draws=v[rng.integers(len(v),size=(2000,len(v)))].sum(axis=1)
        good=draws[:,0]>0
        result=dict(pairs=len(p),excluded_pairs=len(valid)-len(p),crossings=len(g),events=len(v),
                    heed_mean=float(sums[0]/len(g)))
        for i,name in enumerate(("ORIGINAL","JOINT"),1):
            result[name]=dict(mean=float(sums[i]/len(g)),relative_delta=float(sums[i]/sums[0]-1) if sums[0]>0 else None,
               event_bootstrap95=np.quantile(draws[good,i]/draws[good,0]-1,[.025,.975]).tolist() if good.any() else None)
        return result
    fields=["clusters","reported_electrons","n_primaries","birth_fC"]+QCOLS
    report=dict(status="JOINT_SOURCE_HOLDOUT_DIAGNOSTIC_NOT_FROZEN",crossings=len(panel),
        source_realizations_per_crossing=plan["repeats"],avalanche_repeats=a.avalanche_repeats,rows=len(d),
        statuses=pd.crosstab(d.model,d.status).to_dict("index"),
        inside_wire_source_realizations=d[d.aval_rep==0].groupby("model").inside_wire_starts.sum().to_dict(),
        all={k:compare(d,k) for k in fields},
        ordinary={k:compare(d[d.length_class=="ORDINARY_LENGTH"],k) for k in fields},
        by_bg_bin={str(b):{k:compare(x,k) for k in fields} for b,x in d.groupby("bg_bin")},
        seconds=dict(prepare=prep_s,batch=batch_s),
        scope="Fresh tracks, same native collision bank. Original, joint and Heed independent primary draws, same frozen LUT2 and central33 Q100 endpoint. Only complete triple source indices per observable; event-group bootstrap conditional on models. No microscopic avalanche or K2A physical validation. No strip-level resolution validation, fit, or electronics.",
        sha256={str(f):PL.sha256(f) for f in [ref/"plan.json",ref/"audit/job_quality.csv",src/"primaries.csv",ref/"panel.csv",joint_manifest,ld/"lut.npz",ld/"ionization.npz",a.central_bin,kd/"kernel.json"]})
    PL.jwrite(out/"summary.json",report)
    print(json.dumps({k:v for k,v in report.items() if k not in ("sha256","by_bg_bin")},indent=2,default=lambda v:v.item()))
if __name__=="__main__":main()
