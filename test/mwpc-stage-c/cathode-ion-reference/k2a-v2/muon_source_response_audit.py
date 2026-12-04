#!/usr/bin/env python3
"""Propagate primary-source differences through identical frozen LUT2 + central33 Q100.
Not an independent microscopic avalanche or K2A physical validation. No refit.
"""
import argparse,json,sys,subprocess,time
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"primary-lut"))
import primary_lut as PL
import fast10k_prepare as F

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
    ap.add_argument("--avalanche-repeats",type=int,default=4)
    a=ap.parse_args();need(1<=a.avalanche_repeats<=20,"repeats 1..20")
    R=a.root.resolve();ref=R/"mixed_microscopic_panel_v1";out=ref/("muon_source_response_audit_"+a.tag)
    need(not out.exists(),"refusing overwrite")
    need(a.central_bin.is_file(),"missing central endpoint executable")
    audit=ref/"heed_warning_audit_v1";src=ref/"heed_reference";comp=ref/"muon_primary_comparison_v1"
    gate=json.loads((audit/"summary.json").read_text())
    need(gate["replay_same_status_census"] and gate["replay_primaries_byte_identical"] and gate["replay_clusters_byte_identical"],"Heed replay gate")
    for f,h in gate["sha256"].items():need(PL.sha256(f)==h,"reference hash mismatch "+f)
    pg=json.loads((ref/"summary.json").read_text())
    for f in [ref/"panel.csv",ref/"heed_reference_jobs.csv",ref/"heed_reference_index.csv"]:
        need(PL.sha256(f)==pg["sha256"][str(f)],"panel hash mismatch")
    ld=R/"lut_20261130T190842Z";seal=json.loads((R/"fast10k_pilot100_v1/manifest.json").read_text())
    for key,n in (("lut_json_sha256","lut.json"),("lut_npz_sha256","lut.npz"),("ionization_npz_sha256","ionization.npz")):
        need(PL.sha256(ld/n)==seal[key],"LUT hash mismatch")
    kd=R/"k2a_central33_v2/kernel";ext=json.loads((kd.parent/"summary.json").read_text())
    need(ext["old_nodes_bitwise_equal"] is True,"kernel extension gate")
    for n in ("K.npy","KPHI0.npy","kernel.json"):need(PL.sha256(kd/n)==ext["sha256"][str(kd/n)],"kernel hash mismatch")
    lut=PL.LUT(ld,"cell")
    q=pd.read_csv(audit/"reference_job_quality.csv",float_precision="round_trip")
    q=q[(q.pdg.abs()==13)&(q.reference_quality=="COMPLETE_NO_MATCHED_WARNING")].copy()
    need(len(q)==680 and q.id.is_unique and q.panel_id.nunique()==34 and (q.groupby("panel_id").size()==20).all(),"muon census")
    panel=pd.read_csv(ref/"panel.csv",float_precision="round_trip").set_index("panel_id")
    need(panel.index.is_unique,"panel duplication")
    old=pd.read_csv(comp/"replicates.csv")
    need(len(old)==1360 and not old.duplicated(["panel_id","replicate","model"]).any(),"previous comparison census")
    old=old.set_index(["panel_id","replicate","model"])
    prim=pd.read_csv(src/"primaries.csv",float_precision="round_trip")
    prim=prim[prim.id.isin(q.id)]
    need(not prim.duplicated(["id","primary"]).any(),"duplicate primaries")
    groups={k:g[PCOLS].sort_values("primary").reset_index(drop=True) for k,g in prim.groupby("id")}
    out.mkdir();(out/"moments").mkdir()
    rows=[];jobs=[];start=time.perf_counter()
    for z in q.itertuples(index=False):
        native=panel.loc[z.panel_id]
        p0,p1,frame,p=F.geometry(dict(native.to_dict(),pdg=z.pdg,momentum_GeV=z.p_GeV))
        need(np.allclose(p0,[z.u0,z.v0,z.w0],rtol=0,atol=1e-9) and np.allclose(p1,[z.u1,z.v1,z.w1],rtol=0,atol=1e-9),"chord mismatch "+z.id)
        H=groups.get(z.id,pd.DataFrame(columns=PCOLS))
        E,st=lut.ion.generate(p0,p1,p/PL.ION.MU_MASS_GEV,PL.rng_for("muon-primary-reference",202612040,z.id),spread="empirical")
        need(len(H)==z.kept_electrons,"Heed retained count mismatch")
        for name,P,cl,reported in (("HEED",H,z.clusters,z.reported_electrons),("EMPIRICAL",E,st["clusters"],st["electrons_original"])):
            o=old.loc[(z.panel_id,z.replicate,name)]
            need((int(o.clusters),int(o.reported_electrons),int(o.kept_electrons))==(int(cl),int(reported),len(P)),"previous primary comparison changed")
            # Preserve original source populations, including empirical wire-interior starts if any.
            inside=int((np.hypot(P.du0_mm.to_numpy(float),P.v0_mm.to_numpy(float))<=.015).sum())
            for rep in range(a.avalanche_repeats):
                tag=f"{z.id}_{name.lower()}_a{rep:02d}"
                row=dict(id=tag,panel_id=z.panel_id,heed_rep=z.replicate,aval_rep=rep,model=name,
                    ordinary_random=bool(native.ordinary_random),station=int(native.station),
                    momentum_GeV=p,path_mm=float(np.linalg.norm(p1-p0)),clusters=int(cl),
                    reported_electrons=int(reported),n_primaries=len(P),inside_wire_starts=inside,
                    n_clouds=None,birth_fC=None,status="SOURCE_READY",k2a_status="",omitted_fC=None,
                    **{k:None for k in QCOLS})
                rows.append(row)
                if len(P)==0:
                    row.update(status="NO_PRIMARY_ELECTRONS",n_clouds=0,birth_fC=0.,omitted_fC=0.,**{k:0. for k in QCOLS});continue
                rng=PL.rng_for("muon-source-response",202612041,z.id,name,rep)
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
    need(len(rows)==1360*a.avalanche_repeats,"response job census")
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
    # First average over repeat LUT draws within each source realization,
    # then over 20 primary realizations; crossing is the bootstrap unit.
    def compare(x,k):
        p=x.groupby(["panel_id","heed_rep","model"])[k].mean().unstack()
        # A missing/blocked waveform is not zero: only fully available paired
        # realizations count in comparison; report excluded source realizations.
        valid=x.groupby(["panel_id","heed_rep","model"])[k].count().unstack()
        ok=(valid.HEED==a.avalanche_repeats)&(valid.EMPIRICAL==a.avalanche_repeats)
        p=p.reindex(valid.index).loc[ok].dropna()
        g=p.groupby(level=0).mean()
        if not len(g):return dict(pairs=0,crossings=0)
        h=g.HEED.to_numpy();e=g.EMPIRICAL.to_numpy()
        rng=PL.rng_for("muon-source-response-bootstrap",k,len(x))
        idx=rng.integers(len(h),size=(2000,len(h)))
        den=h[idx].sum(axis=1);num=e[idx].sum(axis=1)
        ratio=num[den>0]/den[den>0]-1
        return dict(pairs=len(p),excluded_pairs=len(valid)-len(p),crossings=len(g),
          heed_mean=float(h.mean()),empirical_mean=float(e.mean()),
          relative_delta=float(e.sum()/h.sum()-1) if h.sum()>0 else None,
          bootstrap_crossing_percentile95=np.quantile(ratio,[.025,.975]).tolist() if len(ratio) else None)
    fields=["birth_fC"]+QCOLS
    report=dict(status="SOURCE_PROPAGATION_DIAGNOSTIC_NOT_PHYSICS_PASS",crossings=34,
        source_realizations_per_crossing=20,avalanche_repeats=a.avalanche_repeats,rows=len(d),
        statuses=pd.crosstab(d.model,d.status).to_dict("index"),
        inside_wire_source_realizations=d[d.aval_rep==0].groupby("model").inside_wire_starts.sum().to_dict(),
        all={k:compare(d,k) for k in fields},
        ordinary={k:compare(d[d.ordinary_random],k) for k in fields},
        seconds=dict(prepare=prep_s,batch=batch_s),
        scope="Existing Heed vs unchanged empirical source, independent LUT2 draws in both arms, same central33 ion Q100 endpoint. Zero source/avalanche known zero; blocked unknown. Complete paired source realizations only, equal crossing weights. Not a microscopic avalanche validation, no fit/electronics. Primary start times are retained from each original model.",
        sha256={str(f):PL.sha256(f) for f in [audit/"reference_job_quality.csv",src/"primaries.csv",comp/"replicates.csv",ref/"panel.csv",ld/"lut.npz",ld/"ionization.npz",a.central_bin,kd/"kernel.json"]})
    PL.jwrite(out/"summary.json",report)
    print(json.dumps({k:v for k,v in report.items() if k!="sha256"},indent=2,default=lambda v:v.item()))
if __name__=="__main__":main()
