#!/usr/bin/env python3
"""Read-only step endpoint / crossing association and boundary diagnostic.
Never assigns individual steps to repeated visits; no ionisation generation."""
import argparse,json,subprocess
from pathlib import Path
import numpy as np
import pandas as pd
from electron_heed_domain_scan import PL,need,sha
K=["event","det_id","raw_track_id"]
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs")
    a=ap.parse_args();R=a.root.resolve();out=R/"native_deposition_spatial_audit_v1"
    need(not out.exists(),"refusing overwrite")
    identity=R/"electron_gas_step_identity_v2";audit=R/"electron_gas_step_audit_v1"
    bank=R/"mixed_crossings_100000_v1";coverage=R/"native_response_coverage_v1"
    j=json.loads((identity/"summary.json").read_text())
    for p,h in j["sha256"].items():need(sha(p)==h,"identity input changed "+p)
    old=json.loads((audit/"summary.json").read_text())
    root=Path((bank/"native_bank.txt").read_text().strip())/"HitsMuonSpec.root"
    need(sha(root)==old["sha256"][str(root)],"step root changed")
    need(j["all"]["groups"]==84992 and j["all"]["mismatched_groups"]==0 and j["truth_match_counts"]["both"]==84992,"identity census")
    g=pd.read_csv(identity/"groups.csv",float_precision="round_trip")
    m=pd.read_csv(identity/"track_map.csv")
    n=pd.read_csv(bank/"crossings.csv",float_precision="round_trip")
    c=pd.read_csv(coverage/"crossings.csv",float_precision="round_trip")
    k=["event","hit_index","track_id","det_id","station","pdg"]
    need(len(n)==len(c)==93158 and np.array_equal(n[k].to_numpy(),c[k].to_numpy()) and np.allclose(n.edep_eV,c.edep_eV,rtol=1e-12,atol=1e-9),"crossing census")
    n=n.merge(m[["event","track_id","raw_track_id"]],on=["event","track_id"],validate="many_to_one")
    # Attach coverage metadata by the verified native row identity.
    n=n.merge(c[k+["id","category","outcome","p_in_GeV"]],on=k,validate="one_to_one")
    n["unknown_hit_edep_eV"]=n.edep_eV.where(n.outcome.eq("UNKNOWN"),0.)
    meta=n.groupby(K).agg(visits=("id","size"),outcomes=("outcome","nunique"),outcome=("outcome","first"),
                            categories=("category","nunique"),category=("category","first"),
                            unknown_hit_edep_eV=("unknown_hit_edep_eV","sum"),
                            hit_edep_eV_check=("edep_eV","sum")).reset_index()
    meta.loc[meta.outcomes!=1,"outcome"]="MIXED"
    meta.loc[meta.categories!=1,"category"]="MIXED"
    g=g.merge(meta,on=K,validate="one_to_one")
    need(len(g)==84992 and np.array_equal(g.visits,g.crossings) and np.allclose(g.hit_edep_eV,g.hit_edep_eV_check,rtol=1e-12,atol=1e-8),"group identity")
    macro=Path(__file__).resolve().with_name("electron_positive_steps.C")
    out.mkdir();p=out/"positive_steps.csv"
    with (out/"export.log").open("w") as f:
        subprocess.run(["root","-l","-b","-q",f'{macro}("{root}","{p}")'],stdout=f,stderr=subprocess.STDOUT,check=True)
    need("POSITIVE_STEPS_COMPLETE 114945" in (out/"export.log").read_text(),"export incomplete")
    s=pd.read_csv(p,float_precision="round_trip")
    need(len(s)==114945 and s.step_row.tolist()==list(range(114945)),"step census")
    sg=s.groupby(K).agg(n=("step_row","size"),E=("edep_eV","sum")).reset_index()
    gg=g[g.steps.notna()].merge(sg,on=K,validate="one_to_one")
    need(len(gg)==len(sg)==84922 and np.array_equal(gg.steps,gg.n) and np.allclose(gg.edep_eV,gg.E,rtol=1e-12,atol=1e-8),"raw step group parity")
    s=s.merge(g[K+["pdg","category","outcome","visits"]],on=K,validate="many_to_one")
    # Absolute local v relative to nominal half-gap, NOT actual material classification.
    v=s.v_mm.abs()
    s["v_band"]=np.select([v>3.001,v>=3.,v>=2.999],["OUTSIDE_GT_1UM","AT_OR_OUTSIDE_LE_1UM","INSIDE_WITHIN_1UM"],default="INTERIOR")
    need(int(s.v_band.eq("OUTSIDE_GT_1UM").sum())==252,"boundary census")
    one=n[n.groupby(K).id.transform("size")==1].copy()
    cols=["u_in_mm","v_in_mm","w_in_mm","u_out_mm","v_out_mm","w_out_mm"]
    z=s[s.visits==1].merge(one[K+["id"]+cols],on=K,validate="many_to_one")
    a0=z[cols[:3]].to_numpy(float);a1=z[cols[3:]].to_numpy(float);x=z[["u_mm","v_mm","w_mm"]].to_numpy(float)
    d=a1-a0;L2=np.einsum("ij,ij->i",d,d)
    frac=np.divide(np.einsum("ij,ij->i",x-a0,d),L2,out=np.full(len(z),np.nan),where=L2>0)
    z["chord_fraction"]=frac
    z["distance_to_chord_segment_mm"]=np.linalg.norm(x-(a0+np.clip(np.nan_to_num(frac,nan=0.),0,1)[:,None]*d),axis=1)
    z["distance_to_exit_mm"]=np.linalg.norm(x-a1,axis=1)
    z["distance_to_entry_mm"]=np.linalg.norm(x-a0,axis=1)
    def gs(q):
        E=float(q.hit_edep_eV.sum());u=float(q.unknown_hit_edep_eV.sum());single=q.visits==1
        return dict(groups=len(q),crossings=int(q.visits.sum()),hit_edep_eV=E,unknown_hit_edep_eV=u,
            single_visit_groups=int(single.sum()),single_visit_edep_eV=float(q.loc[single,"hit_edep_eV"].sum()),
            single_visit_unknown_edep_eV=float(q.loc[single,"unknown_hit_edep_eV"].sum()),
            single_visit_one_positive_step_unknown_edep_eV=float(q.loc[single&q.steps.eq(1),"unknown_hit_edep_eV"].sum()),
            repeated_visit_unknown_edep_eV=float(q.loc[~single,"unknown_hit_edep_eV"].sum()))
    def ss(q):
        E=float(q.edep_eV.sum())
        return dict(steps=len(q),edep_eV=E,groups=len(q[K].drop_duplicates()))
    b=s.groupby(["pdg","v_band"],observed=True).agg(steps=("step_row","size"),edep_eV=("edep_eV","sum")).reset_index()
    rows=[]
    for (pdg,category,outcome),q in g.groupby(["pdg","category","outcome"],observed=True):
        rows.append(dict(pdg=int(pdg),category=category,outcome=outcome,**gs(q)))
    ze=z[z.pdg.abs()==11]
    result=dict(status="NATIVE_DEPOSITION_SPATIAL_AUDIT_NOT_SOURCE_VALIDATION",all=gs(g),
        electron_positron=gs(g[g.pdg.abs()==11]),by_category={k:gs(q) for k,q in g.groupby("category")},
        boundary={k:ss(q) for k,q in s.groupby("v_band")},boundary_electrons={k:ss(q) for k,q in s[s.pdg.abs()==11].groupby("v_band")},
        single_visit_electron_steps=len(ze),single_visit_electron_steps_within_1um_of_exit=ss(ze[ze.distance_to_exit_mm<=.001]),
        single_visit_electron_steps_gt_1mm_from_chord=ss(ze[ze.distance_to_chord_segment_mm>1.]),
        scope="Positive-deposit step endpoints, not microscopic ionization. No clipping, no allocation to repeated visits, no inferred material classification. Chord-distance only for exact single-visit groups, not actual trajectory length. UNKNOWN refers to historical numerical coverage. Edep not charge or occupancy. No source sampling or new transport.",
        sha256={str(x):sha(x) for x in (root,identity/"summary.json",identity/"groups.csv",identity/"track_map.csv",bank/"crossings.csv",coverage/"crossings.csv",macro,p,Path(__file__).resolve())})
    g.to_csv(out/"groups_with_coverage.csv",index=False);s.to_csv(out/"steps_with_truth.csv",index=False)
    z.to_csv(out/"single_visit_steps.csv",index=False)
    s[s.v_band.ne("INTERIOR")].to_csv(out/"boundary_steps.csv",index=False)
    b.to_csv(out/"boundary_by_pdg.csv",index=False);pd.DataFrame(rows).to_csv(out/"by_species_category_outcome.csv",index=False)
    PL.jwrite(out/"summary.json",result)
    print(b.to_string(index=False));print(json.dumps(PL.jsafe({k:v for k,v in result.items() if k!="sha256"}),indent=2))
    print("REPORT",out/"summary.json")
if __name__=="__main__":main()
