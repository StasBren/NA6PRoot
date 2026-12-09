#!/usr/bin/env python3
"""E2 A0 and G1a: read-only archive checks, no source generation or full G1 claim."""
import argparse,json,re
from pathlib import Path
import numpy as np
import pandas as pd
from electron_heed_domain_scan import PL,need,sha
from muon_rate_candidate import load_scan
from hadron_heed_calibration import SPECIES

TC=990.
EXPECTED={
 "muon_ionization_calibration_v1":{
 "primaries.csv":"e1f2e62ea20abe1821b85ec347cdcdd60654beb0d1f1f7966161515b0903a5d0",
 "status.csv":"b023e2e3cc385426b4746e45ed28d1a4373820148e3b0ba8bf51b145303879f8",
 "clusters.csv":"54f48af659a25d50e5d123168124b4fd9fba8f554e0829411331c2dbfcc7fa42",
 "heed.log":"56c8a4120d4cbfd147d3c80c0e73431d778b1c4d06bedd56473d3b8c99fcc578"},
 "hadron_heed_calibration_v1":{
 "primaries.csv":"623495a288eb61dda9948345666578f7921537520c3fcb868385e70e97256b2d",
 "status.csv":"4d83a6c6b29096301e782c2cae1556bbdf52327d8ecabdac33322daf3302a3b1",
 "clusters.csv":"da16dd1c683ae0b251419d1c33df4bfda3cf574afcff0c0c82b7ec79f87e159e",
 "heed.log":"9fb0bb6224d94f5b0d600181fe5b088a6a1277c4cb772fdd27219b5ef20dd1cd"}}
BIN="ed969c4a5a16ee94833b3a96ad9896813a5b66335553bdd132ef204a471ba33d"
CL="id,cluster,n_original,n_kept,u_mm,v_mm,w_mm,t_ns,energy_transfer_eV,along_chord_mm".split(",")
PR="id,primary,cluster,k0,du0_mm,v0_mm,w0_mm,t0_ns".split(",")
ST="id,status,clusters,reported_electrons,kept_electrons,outside_gas,inside_wire,heed_compute_ms,heed_write_ms".split(",")
KEY=["event","hit_index","track_id","det_id","station","pdg"]
K=["event","det_id","raw_track_id"]
H=set(SPECIES)|{13,-13}
# Explicitly classified common PDGs only; other species remain unresolved.
NEUTRAL={12,14,16,18,22,111,130,310,311,421,511,531,2112,3122,3212,3322}
CHARGED={15,24,213,323,411,431,521,3222,3112,3312,3334}
def check_seal(path):
    s=json.loads(path.read_text())
    for f,h in s["sha256"].items():need(sha(f)==h,"archive hash "+f)
    return s
def calibration(R,d,ld):
    run=json.loads((d/"heed/run.json").read_text())
    need(run["sha256"]==EXPECTED[d.name] and run["binary_sha256"]==BIN,"recorded manifest differs from supplied WSL evidence")
    q,plan=load_scan(d,ld) # validates actual raw hashes, plan and clean audit
    c=pd.read_csv(d/"heed/clusters.csv",float_precision="round_trip")
    st=pd.read_csv(d/"heed/status.csv")
    need(c.columns.tolist()==CL and st.columns.tolist()==ST,"cluster/status header")
    need(not c.duplicated(["id","cluster"]).any() and set(c.id).issubset(q.id),"cluster identity")
    need(np.isfinite(c[CL[1:]].to_numpy(float)).all(),"nonfinite cluster fields")
    need((c[["cluster","n_original","n_kept","energy_transfer_eV"]]>=0).all().all() and (c.n_kept<=c.n_original).all(),"cluster marks")
    agg=c.groupby("id").agg(clusters=("cluster","size"),reported_electrons=("n_original","sum"),kept_electrons=("n_kept","sum"))
    need(np.array_equal(agg.reindex(st.id,fill_value=0),st[agg.columns]),"cluster totals")
    need((st.reported_electrons==st.kept_electrons+st.outside_gas+st.inside_wire).all(),"retention ledger")
    # Exact retained-primary count per cluster, not merely per job.
    prim=d/"heed/primaries.csv"
    need(pd.read_csv(prim,nrows=0).columns.tolist()==PR,"primary header")
    parts=[]
    for z in pd.read_csv(prim,usecols=["id","cluster"],chunksize=250000):
        parts.append(z.groupby(["id","cluster"]).size())
    actual=pd.concat(parts).groupby(level=[0,1]).sum() if parts else pd.Series(dtype=int,index=pd.MultiIndex.from_arrays([[],[]],names=["id","cluster"]))
    expected=c.set_index(["id","cluster"]).n_kept
    need(actual.index.isin(expected.index).all() and np.array_equal(actual.reindex(expected.index,fill_value=0),expected),"primary/cluster retention mismatch")
    c["restricted"]=c.energy_transfer_eV<TC
    c["above10"]=c.energy_transfer_eV>10000.
    c["restricted_eV"]=c.energy_transfer_eV.where(c.restricted,0.)
    c["restricted_N"]=c.n_original.where(c.restricted,0)
    c["restricted_kept"]=c.n_kept.where(c.restricted,0)
    by=c.groupby("id").agg(transfer_eV=("energy_transfer_eV","sum"),restricted_eV=("restricted_eV","sum"),restricted_clusters=("restricted","sum"),restricted_N=("restricted_N","sum"),restricted_kept=("restricted_kept","sum"),above10=("above10","sum"),max_transfer_eV=("energy_transfer_eV","max"))
    j=q[["id","pdg","bg","cohort","path_mm","clusters","reported_electrons","kept_electrons"]].merge(by,on="id",how="left",validate="one_to_one").fillna({k:0 for k in by.columns})
    need(len(j)==plan["jobs"] and (j.path_mm>0).all(),"exposure")
    j.insert(0,"archive",d.name)
    rows=[]
    for (pdg,bg,cohort),g in j.groupby(["pdg","bg","cohort"]):
        L=float(g.path_mm.sum());U=float(g.transfer_eV.sum());V=float(g.restricted_eV.sum());N=int(g.clusters.sum())
        rows.append(dict(archive=d.name,pdg=int(pdg),bg=float(bg),cohort=cohort,tracks=len(g),path_mm=L,
             clusters=N,restricted_clusters=int(g.restricted_clusters.sum()),lambda_all_mm_inv=N/L,lambda_restricted_mm_inv=float(g.restricted_clusters.sum()/L),
             mean_N_all=float(g.reported_electrons.mean()),mean_N_restricted=float(g.restricted_N.mean()),
             mean_kept_all=float(g.kept_electrons.mean()),mean_kept_restricted=float(g.restricted_kept.mean()),
             transfer_eV_cm=10*U/L,restricted_eV_cm=10*V/L,removed_transfer_fraction=(U-V)/U if U else None,
             n_above10keV=int(g.above10.sum()),rate_above10keV_cm=10*float(g.above10.sum())/L,
             max_transfer_eV=float(g.max_transfer_eV.max()),largest_track_transfer_fraction=float(g.transfer_eV.max()/U) if U else None))
    training=j.cohort.eq("TRAIN_NORMAL")
    need(int(training.sum())==(8500 if d.name.startswith("muon") else 28000),"training census")
    h={str(d/"heed"/f):v for f,v in run["sha256"].items()}
    h.update({str(d/f):sha(d/f) for f in ("plan.json","jobs.csv","index.csv","audit/job_quality.csv","audit/summary.json","heed/run.json")})
    return j,pd.DataFrame(rows),dict(tracks=len(j),train=int(training.sum()),clusters=len(c),retained_primaries=int(expected.sum()),
          zero_transfer_clusters=int(c.energy_transfer_eV.eq(0).sum()),min_transfer_eV=float(c.energy_transfer_eV.min()),max_transfer_eV=float(c.energy_transfer_eV.max()),
          restricted_clusters=int(c.restricted.sum()),above10keV=int(c.above10.sum()),transfer_eV=float(c.energy_transfer_eV.sum()),
          restricted_transfer_eV=float(c.restricted_eV.sum()),restricted_retained_primaries=int(c.restricted_kept.sum())),h
def native(R):
    bank=R/"mixed_crossings_100000_v1";ident=R/"electron_gas_step_identity_v2";sp=R/"native_deposition_spatial_audit_v1";cov=R/"native_response_coverage_v1";aud=R/"electron_gas_step_audit_v1"
    for d in (ident,sp,cov,aud):check_seal(d/"summary.json")
    nf=bank/"crossings.csv";need(sha(nf)=="0436d081b1ec50106fee919d7304d9806300bd328dcbcaa26e9d222846824292","native crossing hash")
    files=[nf,cov/"crossings.csv",ident/"track_map.csv",ident/"groups.csv",sp/"positive_steps.csv",sp/"steps_with_truth.csv"]
    n,c,m,g,s,truth=[pd.read_csv(f,float_precision="round_trip") for f in files]
    need(len(n)==len(c)==93158 and np.array_equal(n[KEY],c[KEY]),"crossing census")
    need(np.allclose(n.edep_eV,c.edep_eV,rtol=1e-12,atol=1e-9),"crossing deposition parity")
    need(not m.duplicated(["event","track_id"]).any() and not m.duplicated(["event","raw_track_id"]).any(),"raw map uniqueness")
    need(len(g)==84992 and len(s)==len(truth)==114945 and s.step_row.tolist()==list(range(len(s))),"step census")
    need(all(np.array_equal(s[k],truth[k]) for k in s.columns),"positive step export parity")
    need(np.isfinite(s.select_dtypes("number")).all().all() and (s.edep_eV>0).all(),"positive step values")
    q=s.merge(m[["event","raw_track_id","track_id","pdg"]],on=["event","raw_track_id"],how="left",validate="many_to_one",indicator=True)
    need(q._merge.eq("both").all() and np.array_equal(q.pdg,truth.pdg),"truth mapping")
    q=q.drop(columns="_merge")
    cross=c.merge(m[["event","track_id","raw_track_id","pdg"]],on=["event","track_id","pdg"],validate="many_to_one")
    need(len(cross)==len(c),"crossing mapping")
    cross["bg_in_domain"]=cross.bg.between(.5,250)&cross.pdg.isin(H)
    # Derive a crossing-entry proxy only. No pre-state reconstruction.
    cg=cross.groupby(K).agg(visits=("hit_index","size"),bg_min_entry=("bg","min"),bg_max_entry=("bg","max"),all_entry_in_domain=("bg_in_domain","all"),any_entry_in_domain=("bg_in_domain","any")).reset_index()
    q=q.merge(cg,on=K,how="left",validate="many_to_one")
    need(q.visits.notna().all(),"missing crossing group")
    need(np.array_equal(q.visits,truth.visits),"visit census")
    q["owner_proxy"]="UNRESOLVED_SPECIES"
    pdg=q.pdg.abs()
    q.loc[pdg.eq(11),"owner_proxy"]="E"
    supported=q.pdg.isin(H)
    q.loc[supported&q.all_entry_in_domain,"owner_proxy"]="H_CANDIDATE_ENTRY"
    q.loc[supported&~q.any_entry_in_domain,"owner_proxy"]="G_CANDIDATE_ENTRY"
    q.loc[supported&q.any_entry_in_domain&~q.all_entry_in_domain,"owner_proxy"]="AMBIGUOUS_ENTRY_DOMAIN"
    q.loc[pdg.isin(NEUTRAL),"owner_proxy"]="G_NEUTRAL_BOOKKEEPING"
    ion=(pdg>=1000000000)&(pdg<1100000000)&((pdg//10000)%1000>0)
    q.loc[~supported&(pdg.isin(CHARGED)|ion),"owner_proxy"]="G_OTHER_CHARGED"
    # Independently reconcile raw positive-step grouping with previously ROOT-exported sums.
    sg=q.groupby(K).agg(rows=("step_row","size"),E=("edep_eV","sum")).reset_index()
    gg=g[g.steps.notna()].merge(sg,on=K,validate="one_to_one")
    need(len(gg)==len(sg)==84922 and np.array_equal(gg.steps,gg.rows) and np.allclose(gg.edep_eV,gg.E,rtol=1e-12,atol=1e-8),"ROOT group parity")
    ev=pd.DataFrame(index=pd.Index(range(147),name="event"))
    ev["raw_step_eV"]=s.groupby("event").edep_eV.sum()
    ev["hit_eV"]=n.groupby("event").edep_eV.sum()
    ev["assigned_eV"]=q.groupby("event").edep_eV.sum()
    ev=ev.fillna(0)
    ev["assigned_minus_raw_eV"]=ev.assigned_eV-ev.raw_step_eV
    ev["raw_minus_hit_eV"]=ev.raw_step_eV-ev.hit_eV
    ev["assigned_pass"]=ev.assigned_minus_raw_eV.abs()<=np.maximum(1e-6,1e-6*ev.raw_step_eV)
    ev["hit_agreement"]=ev.raw_minus_hit_eV.abs()<=np.maximum(1e-6,1e-6*ev.hit_eV)
    total=float(s.edep_eV.sum());hit=float(n.edep_eV.sum())
    ow=q.groupby("owner_proxy").agg(steps=("step_row","size"),edep_eV=("edep_eV","sum")).reset_index()
    ow["energy_fraction"]=ow.edep_eV/total
    need(len(q)==len(s) and q.step_row.is_unique and ev.assigned_pass.all() and abs(ow.edep_eV.sum()-total)<=1e-6*total,"exclusive archive census")
    return q,ev.reset_index(),ow,dict(positive_rows=len(q),raw_step_eV=total,hit_eV=hit,raw_minus_hit_relative=total/hit-1,
       hit_agreement_global=bool(abs(total-hit)<=1e-6*hit),hit_agreement_events=int(ev.hit_agreement.sum()),events=len(ev),
       pre_state_unresolved_supported_steps=int(supported.sum()),pre_state_unresolved_supported_edep_eV=float(q.loc[supported,"edep_eV"].sum()),
       unresolved_species_steps=int(q.owner_proxy.eq("UNRESOLVED_SPECIES").sum()),
       repeat_visit_steps=int(q.visits.gt(1).sum()),full_G1="NOT_TESTABLE_FROM_ARCHIVE"),{str(f):sha(f) for f in files}
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    ap.add_argument("--tag",default="v1")
    a=ap.parse_args();R=a.root.resolve();out=R/("e2_archive_audit_"+a.tag)
    need(re.fullmatch(r"[A-Za-z0-9_-]+",a.tag) and not out.exists(),"tag/overwrite")
    ld=R/"lut_20261130T190842Z";seal=json.loads((R/"fast10k_pilot100_v1/manifest.json").read_text())
    for k,n in (("lut_json_sha256","lut.json"),("lut_npz_sha256","lut.npz"),("ionization_npz_sha256","ionization.npz")):need(sha(ld/n)==seal[k],"frozen input "+n)
    reports={};inputs={str(Path(__file__).resolve()):sha(Path(__file__).resolve())};rows=[];jobs=[]
    for name in EXPECTED:
        j,t,r,h=calibration(R,R/name,ld);reports[name]=r;inputs.update(h);rows.append(t);jobs.append(j)
        print(name,json.dumps(r),flush=True)
    c=pd.concat(rows,ignore_index=True);j=pd.concat(jobs,ignore_index=True)
    q,ev,ow,nr,h=native(R);inputs.update(h)
    off=R/"muon_ionization_calibration_offgrid_v1/index.csv"
    of=pd.read_csv(off,usecols=["bg"]);nodes=sorted(of.bg.unique());inputs[str(off)]=sha(off)
    print("offgrid closest to bg30:",min(nodes,key=lambda x:abs(x-30)),flush=True)
    out.mkdir()
    c.to_csv(out/"calibration_nodes.csv",index=False);j.to_csv(out/"calibration_tracks.csv",index=False)
    q.to_csv(out/"archive_owner_proxy.csv",index=False);ev.to_csv(out/"archive_event_energy.csv",index=False);ow.to_csv(out/"archive_owner_totals.csv",index=False)
    print("MUON bg3 (separate signs/cohorts)")
    print(c[(c.pdg.abs()==13)&np.isclose(c.bg,3)][["pdg","cohort","tracks","lambda_all_mm_inv","lambda_restricted_mm_inv","transfer_eV_cm","restricted_eV_cm","n_above10keV","max_transfer_eV"]].to_string(index=False))
    print("ARCHIVE OWNERSHIP PROXIES");print(ow.to_string(index=False));print(json.dumps(nr,indent=2))
    PL.jwrite(out/"summary.json",dict(status="A0_TRANSFER_ARCHIVE_VERIFIED_G1A_POSITIVE_ONLY",Tc_eV=TC,calibration=reports,archive=nr,
        offgrid_closest_bg30=float(min(nodes,key=lambda x:abs(x-30))),input_sha256=inputs,outputs={f.name:sha(f) for f in out.glob("*.csv")},
        scope="Raw transfer field from GetCluster en; omega<Tc filter diagnostic only, no source fit, no shell or kinetic-energy identification. Nominal chord exposures, not true integrated path; no assumption of common transfer support. Owner proxy uses crossing-entry bg, NOT pre-step bg. Positive-only raw steps, no zero-deposition exposure, no full G1. Unknown species kept. Raw step vs hit agreement separately measured, not forced. No simulations or E1 changes."))
    print("REPORT",out/"summary.json")
if __name__=="__main__":main()
