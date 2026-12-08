#!/usr/bin/env python3
"""P0a/P0b: archived crossing exposure and direct-secondary ownership candidates."""
import argparse,json,subprocess,time
from pathlib import Path
import numpy as np
import pandas as pd
from electron_heed_domain_scan import PL,need,sha
KEY=["event","hit_index","track_id","det_id","station","pdg"]
K=["event","track_id","det_id"]
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    a=ap.parse_args();R=a.root.resolve();out=R/"native_electron_ownership_v1"
    need(not out.exists(),"refusing overwrite");t0=time.perf_counter()
    bank=R/"mixed_crossings_100000_v1";cov=R/"native_response_coverage_v1";ident=R/"electron_gas_step_identity_v2";sp=R/"native_deposition_spatial_audit_v1"
    files=[bank/"crossings.csv",cov/"crossings.csv",ident/"track_map.csv",ident/"groups.csv",sp/"steps_with_truth.csv"]
    for d in (cov,ident,sp):
        s=json.loads((d/"summary.json").read_text())
        for f,h in s["sha256"].items():need(sha(f)==h,"archived input changed "+f)
    n,c,m,g,steps=[pd.read_csv(f,float_precision="round_trip") for f in files]
    need(len(n)==len(c)==93158 and c.id.is_unique and np.array_equal(n[KEY],c[KEY])
        and np.allclose(n.edep_eV,c.edep_eV,rtol=1e-12,atol=1e-9),"crossing identity")
    need(not m.duplicated(["event","track_id"]).any() and not m.duplicated(["event","raw_track_id"]).any(),"truth identity")
    need(len(g)==84992 and len(steps)==114945,"step/group census")
    rawfile=sp/"positive_steps.csv";raw=pd.read_csv(rawfile,float_precision="round_trip")
    need(len(raw)==len(steps) and np.array_equal(raw.step_row,steps.step_row),"positive step order")
    need(all(raw[k].equals(steps[k]) or np.array_equal(raw[k],steps[k]) for k in raw.columns),"positive step bytes-to-values parity")
    gg=g[["event","det_id","raw_track_id","pdg"]].rename(columns={"pdg":"identity_pdg"})
    check=steps.merge(gg,on=["event","det_id","raw_track_id"],validate="many_to_one")
    need(len(check)==len(steps) and check.pdg.eq(check.identity_pdg).all(),"step PDG identity")
    ledfile=R/"mixed_fast_crossings_100000_v1/crossing_ledger.csv"
    led=pd.read_csv(ledfile,float_precision="round_trip")
    need(len(led)==len(c) and np.array_equal(led[KEY],c[KEY]) and led.id.equals(c.id)
         and led.status.equals(c.status) and led.source_model.equals(c.source_model),"historical ledger metadata identity")
    expected=np.where(led.status=="K2A_COMPUTED","COMPUTED",np.where(led.status.isin(["NO_PRIMARY_ELECTRONS","NO_AVALANCHE_CLOUDS"]),"MODEL_ZERO","UNKNOWN"))
    need(np.array_equal(expected,c.outcome),"coverage outcome reconstruction")
    files.extend([rawfile,ledfile])

    t=n.merge(c[KEY+["id","outcome","source_model","category","bg","kinetic_in_eV","p_in_GeV","p_out_GeV"]],on=KEY,validate="one_to_one")
    truth=m[["event","track_id","raw_track_id","pdg","mother_track_id","is_primary","creator_process","vx_cm","vy_cm","vz_cm","birth_time_s"]]
    t=t.merge(truth,on=["event","track_id","pdg","mother_track_id"],validate="many_to_one")
    need(len(t)==93158,"truth join")
    e=t[t.pdg.abs()==11].copy();need(len(e)==46174,"electron census")
    need(np.isclose(e.edep_eV.sum(),c.loc[c.pdg.abs()==11,"edep_eV"].sum()),"electron energy census")
    e["T_keV"]=e.kinetic_in_eV/1000.
    e["exit_T_keV"]=1e6*e.p_out_GeV**2/(np.hypot(e.p_out_GeV,.00051099895)+.00051099895)
    e["nominal_entry_depth_mm"]=3-e.v_in_mm.abs()
    e["dv_in"]=np.divide(e.pv_in_GeV,e.p_in_GeV,out=np.full(len(e),np.nan),where=e.p_in_GeV>0)
    e["outward"]=e.v_in_mm*e.dv_in>0
    near=e.nominal_entry_depth_mm.between(-.001,.3)
    interior=e.nominal_entry_depth_mm>.3
    e["entry_2_10keV_near_out"]=e.T_keV.between(2,10)&near&e.outward
    e["entry_8_10keV_interior"]=e.T_keV.between(8,10)&interior
    e["entry_ge30keV_near"]=e.T_keV.ge(30)&near
    e["entry_ge30keV_near_tangent"]=e.entry_ge30keV_near&e.dv_in.abs().le(.25)
    e["entry_ge30keV_near_out"]=e.entry_ge30keV_near&e.outward
    e["entry_1_10keV_any"]=e.T_keV.between(1,10)
    e["entry_outside_nominal"]=e.nominal_entry_depth_mm<-.001
    e["endpoint_crosses_below10keV"]=(e.T_keV>10)&(e.exit_T_keV<=10)
    e["endpoint_crosses_below30keV"]=(e.T_keV>30)&(e.exit_T_keV<=30)
    e["repeated_visit"]=e.groupby(K).id.transform("size")>1
    # No per-step pre-energy/direction in archive. These are entry flags only.
    flags=[x for x in e if x.startswith("entry_") or x.startswith("endpoint_crosses_")]+["repeated_visit"]
    flags=[x for x in flags if e[x].dtype==bool]
    # Birth vertices evaluated against actual archived geometry, not nominal v alone.
    v=e[K+["station","vx_cm","vy_cm","vz_cm"]].drop_duplicates()
    need(not v.duplicated(K).any(),"vertex ambiguity")
    geom=Path((bank/"native_bank.txt").read_text().strip())/"geometry.root"
    need(geom.is_file(),"archived geometry missing")
    out.mkdir();v.to_csv(out/"vertex_jobs.txt",sep=" ",index=False,header=False)
    macro=Path(__file__).resolve().with_name("native_source_vertex_audit.C")
    vf=out/"vertices.csv"
    with (out/"vertex.log").open("w") as log:
        subprocess.run(["root","-l","-b","-q",f'{macro}("{geom}","{out/"vertex_jobs.txt"}","{vf}")'],stdout=log,stderr=subprocess.STDOUT,check=True)
    need(f"NATIVE_VERTEX_COMPLETE {len(v)}" in (out/"vertex.log").read_text(),"vertex export incomplete")
    vs=pd.read_csv(vf,float_precision="round_trip");need(len(vs)==len(v) and not vs.duplicated(K).any(),"vertex census")
    e=e.merge(vs,on=K,validate="many_to_one")
    need(len(e)==46174,"vertex join")
    # Direct parent retained in MCKine (all hit-contributing ancestors saved).
    pm=m[["event","track_id","pdg","raw_track_id"]].rename(columns={"track_id":"mother_track_id","pdg":"parent_pdg","raw_track_id":"parent_raw_id"})
    e=e.merge(pm,on=["event","mother_track_id"],how="left",validate="many_to_one")
    need(e.loc[e.mother_track_id>=0,"parent_pdg"].notna().all(),"missing direct parent")
    # Historical coverage is not a validated production route. Keep separate
    # broad proposed fast-parent flag and historical non-UNKNOWN response flag.
    h=t[t.category.isin(["MUON","HADRON_BG_05_TO_250"])].copy()
    h["fast_proxy"]=h.bg.between(.5,250)
    h["historical_response"]=h.outcome.ne("UNKNOWN")
    h["historical_fast_proxy"]=h.fast_proxy&h.historical_response
    # Same chamber evidence only; a repeated parent visit cannot identify which
    # step generated the electron. Never exclude a particle automatically.
    parent=h.groupby(K).agg(parent_candidate_visits=("id","size"),parent_fast_proxy=("fast_proxy","any"),
        parent_historical_response=("historical_fast_proxy","any"),
        parent_source_labels=("source_model",lambda x:";".join(sorted(set(x.dropna().astype(str)))))).reset_index().rename(columns={"track_id":"mother_track_id"})
    e=e.merge(parent,on=["event","mother_track_id","det_id"],how="left",validate="many_to_one")
    e["born_inside_same_gas"]=e.vertex_class.eq("INSIDE_GAS")
    e["direct_fast_parent_candidate"]=e.born_inside_same_gas&e.parent_fast_proxy.eq(True)&e.pdg.eq(11)
    e["direct_historical_fast_parent_candidate"]=e.direct_fast_parent_candidate&e.parent_historical_response.eq(True)
    # Includes all deposits by direct daughter elsewhere if birth chamber
    # was identified in its recorded crossings; excludes descendants of daughter.
    keys=e.loc[e.direct_fast_parent_candidate,["event","track_id"]].drop_duplicates()
    keys["identified_fast_parent_birth"]=True
    e=e.merge(keys,on=["event","track_id"],how="left",validate="many_to_one")
    e["identified_fast_parent_birth"]=e.identified_fast_parent_birth.eq(True)
    flags+=["born_inside_same_gas","direct_fast_parent_candidate","direct_historical_fast_parent_candidate","identified_fast_parent_birth"]
    need(len(e)==46174 and e.id.is_unique,"final census")
    rows=[]
    for pop,sub in (("ALL_EP",e),("E_MINUS",e[e.pdg==11]),("E_PLUS",e[e.pdg==-11]),("UNKNOWN_EP",e[e.outcome=="UNKNOWN"]),
                    ("UNKNOWN_E_MINUS",e[(e.pdg==11)&(e.outcome=="UNKNOWN")]),("UNKNOWN_E_PLUS",e[(e.pdg==-11)&(e.outcome=="UNKNOWN")])):
        den=float(sub.edep_eV.sum())
        for flag in flags:
            q=sub[sub[flag]]
            rows.append(dict(population=pop,flag=flag,crossings=len(q),tracks=len(q[["event","track_id"]].drop_duplicates()),
                edep_eV=float(q.edep_eV.sum()),fraction_population_edep=float(q.edep_eV.sum()/den) if den else None,
                fraction_population_crossings=len(q)/len(sub) if len(sub) else None,denominator_edep_eV=den))
    # Step endpoints in nominal depth bands: no KE or direction, no visit assignment.
    se=steps[steps.pdg.abs()==11].copy()
    se["near_endpoint"]=se.v_mm.abs().between(2.7,3.001)
    se["outside_endpoint"]=se.v_mm.abs()>3.001
    ss=se.groupby(["pdg","outcome","near_endpoint","outside_endpoint"],dropna=False).agg(steps=("step_row","size"),edep_eV=("edep_eV","sum")).reset_index()
    owner=e[e.direct_fast_parent_candidate].groupby(["parent_pdg","creator_process","parent_source_labels","outcome"],dropna=False).agg(crossings=("id","size"),edep_eV=("edep_eV","sum")).reset_index()
    e.to_csv(out/"electron_crossings.csv",index=False);tab=pd.DataFrame(rows);tab.to_csv(out/"exposure.csv",index=False)
    ss.to_csv(out/"step_endpoint_bands.csv",index=False);owner.to_csv(out/"ownership_candidates.csv",index=False)
    PL.jwrite(out/"summary.json",dict(status="NATIVE_ENTRY_EXPOSURE_AND_POTENTIAL_OWNERSHIP_ONLY",rows=len(e),vertex_classes=e.vertex_class.value_counts().to_dict(),
        inputs={str(f):sha(f) for f in (*files,geom,macro,Path(__file__).resolve(),cov/"summary.json",ident/"summary.json",sp/"summary.json")},
        outputs={f.name:sha(f) for f in out.iterdir() if f.is_file()},seconds=time.perf_counter()-t0,
        scope="P0a: entrance KE and direction, nominal cathode depth, endpoint energy transitions; flags nonexclusive, full crossing deposit, not deposit at instantaneous KE/depth. Positive-step endpoint bands lack step KE/direction. Repeated visits not individually assigned. P0b: archived TGeo gas path navigation with 1um boundary ambiguity band; direct e- daughter with same-chamber fast parent proxy (bg .5–250, muon or supported hadron), historical coverage separate. Creator_process raw VMC enum, not interpreted as delta rays until verified. Not a measured double-counted energy; no exact parent step, branch history, descendant closure or source ownership rule. Native bank not representative of final occupancy; Edep not charge."))
    print("P0a/P0b native exposure (nonexclusive flags; percentages of population Edep)")
    x=tab[tab.population.isin(["ALL_EP","UNKNOWN_EP"])].copy();x["percent_edep"]=100*x.fraction_population_edep
    print(x[["population","flag","crossings","edep_eV","percent_edep"]].to_string(index=False))
    print("\nDirect fast-parent candidates by raw creator process")
    print(owner.to_string(index=False))
    print("\nStep endpoint bands (no instantaneous energy/direction)")
    print(ss.to_string(index=False))
    print("VERTEX CLASSES",e.vertex_class.value_counts().to_dict())
    print("REPORT",out/"summary.json")
if __name__=="__main__":main()
