#!/usr/bin/env python3
"""Read-only all-species native coverage and Geant4 Edep census.
Edep is a transport observable, not predicted primary count or strip charge.
Separate genuine source/avalanche zeros from unknown numerical responses.
"""
import argparse,json,sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"primary-lut"))
import primary_lut as PL
from hadron_heed_domain_scan import SPECIES
KEY=["event","hit_index","track_id","det_id","station","pdg"]
P_EDGES=[0,.0001,.0003,.001,.003,.01,.03,.1,.3,1,3,10,30,100,np.inf]
def need(ok,msg):
    if not ok:raise RuntimeError(msg)
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    ap.add_argument("--tag",default="v1")
    a=ap.parse_args();R=a.root.resolve();out=R/("native_response_coverage_"+a.tag)
    need(not out.exists(),"refusing overwrite")
    bank=R/"mixed_crossings_100000_v1";resp=R/"mixed_fast_crossings_100000_v1"
    nf=bank/"crossings.csv";lf=resp/"crossing_ledger.csv";sf=resp/"summary.json"
    ns=json.loads((bank/"transport_summary.json").read_text());rs=json.loads(sf.read_text())
    need(PL.sha256(nf)==ns["crossings_sha256"]=="0436d081b1ec50106fee919d7304d9806300bd328dcbcaa26e9d222846824292","native hash")
    n=pd.read_csv(nf,float_precision="round_trip");l=pd.read_csv(lf,float_precision="round_trip")
    need(len(n)==len(l)==93158 and l.id.is_unique and np.array_equal(n[KEY].to_numpy(),l[KEY].to_numpy()),"native ledger census")
    need(list(l.id)==[f"crossing_{i:08d}" for i in range(len(n))] and l.status.value_counts().to_dict()==rs["statuses"],"ledger ordering/status")
    need(np.allclose(n.edep_eV,l.edep_eV,rtol=1e-12,atol=1e-9),"Edep identity")
    p0=n[["pu_in_GeV","pv_in_GeV","pw_in_GeV"]].to_numpy(float)
    p1=n[["pu_out_GeV","pv_out_GeV","pw_out_GeV"]].to_numpy(float)
    chord=n[["u_out_mm","v_out_mm","w_out_mm"]].to_numpy(float)-n[["u_in_mm","v_in_mm","w_in_mm"]].to_numpy(float)
    pin=np.linalg.norm(p0,axis=1);pout=np.linalg.norm(p1,axis=1);L=np.linalg.norm(chord,axis=1)
    def angle(u,v):
        w=np.full(len(u),np.nan);ok=(np.linalg.norm(u,axis=1)>0)&(np.linalg.norm(v,axis=1)>0)
        w[ok]=np.degrees(np.arctan2(np.linalg.norm(np.cross(u[ok],v[ok]),axis=1),np.einsum("ij,ij->i",u[ok],v[ok])))
        return w
    t=n[KEY+["edep_eV","path_length_mm"]].copy()
    t["id"]=l.id;t["status"]=l.status;t["source_model"]=l.source_model;t["reason"]=l.k2a_status
    t["p_in_GeV"]=pin;t["p_out_GeV"]=pout;t["chord_mm"]=L
    t["turn_deg"]=angle(p0,p1);t["entry_chord_angle_deg"]=angle(p0,chord)
    need(np.isfinite(t[["edep_eV","path_length_mm","p_in_GeV","p_out_GeV","chord_mm"]]).all().all() and (t[["edep_eV","path_length_mm","p_in_GeV","p_out_GeV","chord_mm"]]>=0).all().all(),"nonfinite/negative transport")
    masses={k:v[1] for k,v in SPECIES.items()};masses.update({11:.00051099895,-11:.00051099895,13:.1056583755,-13:.1056583755})
    m=t.pdg.map(masses).to_numpy(float);t["bg"]=pin/m
    T=pin**2/(np.hypot(m,pin)+m);Tout=pout**2/(np.hypot(m,pout)+m)
    t["kinetic_in_eV"]=T*1e9;t["kinetic_loss_fraction"]=np.divide(T-Tout,T,out=np.full(len(t),np.nan),where=T>0)
    t["edep_over_kinetic_in"]=np.divide(t.edep_eV,T*1e9,out=np.full(len(t),np.nan),where=T>0)
    t["category"]=np.where(t.pdg.abs()==11,"ELECTRON_POSITRON",np.where(t.pdg.abs()==13,"MUON",np.where(t.pdg.isin(SPECIES),np.where(t.bg<.5,"HADRON_BG_BELOW_05",np.where(t.bg<=250,"HADRON_BG_05_TO_250","HADRON_BG_ABOVE_250")),"OTHER")))
    t["outcome"]=np.where(t.status=="K2A_COMPUTED","COMPUTED",np.where(t.status.isin(["NO_PRIMARY_ELECTRONS","NO_AVALANCHE_CLOUDS"]),"MODEL_ZERO","UNKNOWN"))
    t["p_bin_GeV"]=pd.cut(t.p_in_GeV,P_EDGES,right=False).astype(str)
    t["length_class"]=np.where(L<.05,"BELOW_005CM_GUARD",np.where(L<5.9,"SHORT",np.where(L<=12,"ORDINARY","LONG")))
    et=float(t.edep_eV.sum());need(et>0,"zero total Edep")
    def stats(g):
        u=g[g.outcome=="UNKNOWN"];z=g[g.outcome=="MODEL_ZERO"];c=g[g.outcome=="COMPUTED"]
        e=float(g.edep_eV.sum())
        return dict(crossings=len(g),tracks=len(g[["event","track_id"]].drop_duplicates()),
          computed=len(c),model_zero=len(z),unknown=len(u),edep_eV=e,edep_fraction_all=e/et,
          unknown_edep_eV=float(u.edep_eV.sum()),unknown_edep_fraction_group=float(u.edep_eV.sum()/e) if e else None,
          model_zero_edep_eV=float(z.edep_eV.sum()),computed_edep_eV=float(c.edep_eV.sum()),
          stopped=int((g.p_out_GeV==0).sum()),loss_gt1pct=int((g.kinetic_loss_fraction>.01).sum()),
          loss_gt10pct=int((g.kinetic_loss_fraction>.1).sum()),turn_gt1deg=int((g.turn_deg>1).sum()),
          turn_gt5deg=int((g.turn_deg>5).sum()),unknown_turn=int(g.turn_deg.isna().sum()))
    def table(keys):
        rows=[]
        for k,g in t.groupby(keys,dropna=False,observed=True):
            k=k if isinstance(k,tuple) else (k,)
            rows.append(dict(zip(keys,k),**stats(g)))
        return pd.DataFrame(rows)
    cat=table(["category"]);pdg=table(["pdg"]);station=table(["station","category"])
    status=table(["pdg","status"]);momentum=table(["pdg","p_bin_GeV"])
    e=t[t.pdg.abs()==11]
    egeom=e.groupby(["pdg","p_bin_GeV","length_class","outcome"],observed=True).agg(crossings=("id","size"),edep_eV=("edep_eV","sum"),median_path_mm=("path_length_mm","median"),median_chord_mm=("chord_mm","median")).reset_index()
    h=t[t.pdg.isin(SPECIES)];slow=h[h.bg<.5]
    need(len(e)==46174 and len(h)==11149 and len(slow)==1004,"species/band census")
    report=dict(status="NATIVE_COVERAGE_AND_EDEP_DIAGNOSTIC_NOT_RESPONSE_VALIDATION",all=stats(t),electron_positron=stats(e),hadrons=stats(h),slow_hadrons=stats(slow),
        slow_hadron_edep_fraction_of_hadron=float(slow.edep_eV.sum()/h.edep_eV.sum()),
        slow_proton_edep_fraction_of_proton=float(slow.loc[slow.pdg==2212,"edep_eV"].sum()/h.loc[h.pdg==2212,"edep_eV"].sum()),
        noncomputed=int((t.outcome!="COMPUTED").sum()),electron_noncomputed=int((e.outcome!="COMPUTED").sum()),
        scope="Historical mixed v2 response ledger, not new candidate results. Direct species-specific TrackHeed used for e± and hadrons on native straight chords, empirical source for muons. MODEL_ZERO is a genuine zero of the numerical model, not experimental inefficiency. UNKNOWN excludes model zeros. No response assumed for refused rows. Geant4 Edep fractions are deposited energy only, not signal or occupancy fractions; secondary accounting and source validity remain open. Endpoint turn/loss not step replay. Parametric generator, not unbiased collision occupancy.",
        sha256={str(f):PL.sha256(f) for f in (nf,lf,sf,bank/"transport_summary.json",Path(__file__).resolve())})
    out.mkdir();t.to_csv(out/"crossings.csv",index=False)
    for name,df in (("by_category",cat),("by_pdg",pdg),("by_station_category",station),("by_pdg_status",status),("by_pdg_momentum",momentum),("electron_geometry",egeom)):
        df.to_csv(out/(name+".csv"),index=False)
    PL.jwrite(out/"summary.json",report)
    cols=["category","crossings","computed","model_zero","unknown","edep_fraction_all","unknown_edep_fraction_group","stopped","loss_gt10pct","turn_gt5deg"]
    print(cat[cols].to_string(index=False))
    print(status[["pdg","status","crossings","edep_eV"]].to_string(index=False))
    print(json.dumps(PL.jsafe({k:v for k,v in report.items() if k!="sha256"}),indent=2))
    print("REPORT",out/"summary.json")
if __name__=="__main__":main()
