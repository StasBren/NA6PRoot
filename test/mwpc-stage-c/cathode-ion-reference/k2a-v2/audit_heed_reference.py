#!/usr/bin/env python3
"""Audit the reference census and attribute warnings using the tagged replay.
Neither a terminal PASS nor HEED_COMPLETE establishes physical accuracy.
Keep original reference and trace outputs separate; no changes to source data.
"""
import argparse,hashlib,json,re
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd

def need(ok,msg):
    if not ok:raise RuntimeError(msg)
def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1<<20),b""):h.update(b)
    return h.hexdigest()
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--panel",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs/mixed_microscopic_panel_v1")
    p.add_argument("--trace",default="heed_reference_trace_v1")
    p.add_argument("--tag",default="v1")
    a=p.parse_args();R=a.panel.resolve();orig=R/"heed_reference";trace=R/a.trace
    out=R/("heed_warning_audit_"+a.tag);need(not out.exists(),"refusing overwrite")
    meta=json.loads((R/"summary.json").read_text())
    for name in ("panel.csv","heed_reference_jobs.csv","heed_reference_index.csv"):
        need(sha(R/name)==meta["sha256"][str(R/name)],"panel hash mismatch: "+name)
    jobs=pd.read_csv(R/"heed_reference_jobs.csv",float_precision="round_trip")
    ix=pd.read_csv(R/"heed_reference_index.csv")
    panel=pd.read_csv(R/"panel.csv")
    need(len(jobs)==meta["heed_jobs"] and jobs.id.is_unique and ix.id.is_unique and set(jobs.id)==set(ix.id),"job census")
    jj=jobs.merge(ix,on=["id","pdg","seed"],validate="one_to_one")
    need(len(jj)==len(jobs) and panel.panel_id.is_unique and set(jj.panel_id).issubset(panel.panel_id),"panel identity")
    def validate(d):
        st=pd.read_csv(d/"status.csv")
        cl=pd.read_csv(d/"clusters.csv")
        pr=pd.read_csv(d/"primaries.csv")
        need(st.id.is_unique and set(st.id)==set(jobs.id),"status census: "+str(d))
        need(not cl.duplicated(["id","cluster"]).any() and not pr.duplicated(["id","primary"]).any(),"duplicate rows")
        need(set(cl.id).issubset(st.id) and set(pr.id).issubset(st.id),"orphan rows")
        good=st[st.status=="HEED_COMPLETE"].set_index("id")
        need(set(cl.id).issubset(good.index) and set(pr.id).issubset(good.index),"incomplete job published data")
        c=cl.groupby("id").agg(clusters=("cluster","size"),reported_electrons=("n_original","sum"),kept_electrons=("n_kept","sum"))
        c=c.reindex(good.index,fill_value=0)
        need(np.array_equal(c.to_numpy(),good[c.columns].to_numpy()),"cluster census mismatch")
        need(np.array_equal(pr.groupby("id").size().reindex(good.index,fill_value=0).to_numpy(),good.kept_electrons.to_numpy()),"primary census mismatch")
        need((good.reported_electrons==good.kept_electrons+good.outside_gas+good.inside_wire).all(),"reported-electron accounting")
        need("PASS native mixed Heed source" in (d/"heed.log").read_text(errors="replace"),"terminal completion missing")
        return st
    st0=validate(orig);st=validate(trace)
    cols=[c for c in st.columns if not c.endswith("_ms")]
    same_status=st0[cols].sort_values("id").reset_index(drop=True).equals(st[cols].sort_values("id").reset_index(drop=True))
    same_prim=sha(orig/"primaries.csv")==sha(trace/"primaries.csv")
    same_cl=sha(orig/"clusters.csv")==sha(trace/"clusters.csv")
    broad=re.compile(r"warning|error|failed|unknown|not implemented|not supported|not recogni[sz]ed|not found|problem|inaccurate|invalid|cannot|could not|out of range",re.I)
    cross=re.compile(r"differential cross.section table",re.I)
    byjob=Counter();other=Counter();seen=[];details=[];cur=None;end=False
    with (trace/"heed.log").open(errors="replace") as f:
        for ln,line in enumerate(f,1):
            line=line.strip()
            if line.startswith("HEED_JOB_BEGIN "):
                fields=line.split()
                need(len(fields)==4,"bad trace marker")
                cur=fields[1];seen.append((cur,int(fields[2]),float(fields[3])));continue
            if line=="HEED_JOB_END_ALL":
                end=True;cur=None;continue
            if cross.search(line):
                byjob[cur]+=1;details.append(dict(id=cur,line=ln,kind="DIFFERENTIAL_CROSS_SECTION",text=line))
            elif broad.search(line):
                other[cur]+=1;details.append(dict(id=cur,line=ln,kind="OTHER_DIAGNOSTIC_REVIEW",text=line))
    need(end and len(seen)==len(jobs),"incomplete trace markers")
    for got,expected in zip(seen,jobs[["id","pdg","p_GeV"]].itertuples(index=False,name=None)):
        need(got[:2]==expected[:2] and abs(got[2]-expected[2])<=1e-14*max(1.,abs(expected[2])),"trace identity mismatch")
    v=jj.merge(st,on="id",validate="one_to_one")
    v["cross_section_warnings"]=v.id.map(byjob).fillna(0).astype(int)
    v["other_diagnostic_lines"]=v.id.map(other).fillna(0).astype(int)
    v["p_MeV"]=v.p_GeV*1000
    v["warning_flag"]=v.cross_section_warnings>0
    v["reference_quality"]=np.where(v.warning_flag,"CROSS_SECTION_WARNING",np.where(v.other_diagnostic_lines>0,"OTHER_DIAGNOSTIC_REVIEW",np.where(v.status=="HEED_COMPLETE","COMPLETE_NO_MATCHED_WARNING","SOURCE_REFUSED")))
    w=v[v.warning_flag]
    out.mkdir()
    v.to_csv(out/"reference_job_quality.csv",index=False)
    pd.DataFrame(details,columns=["id","line","kind","text"]).to_csv(out/"log_diagnostics.csv",index=False)
    if len(w):
        ww=w.groupby(["pdg","panel_id"]).agg(warned_replicates=("id","size"),p_MeV=("p_MeV","first"),warning_count=("cross_section_warnings","sum")).reset_index()
    else:ww=pd.DataFrame(columns=["pdg","panel_id","warned_replicates","p_MeV","warning_count"])
    ww.to_csv(out/"warned_crossings.csv",index=False)
    orig_log=(orig/"heed.log").read_text(errors="replace")
    orig_count=len(cross.findall(orig_log))
    report=dict(status="WARNING_AUDIT_COMPLETE_NOT_PHYSICS_PASS",n_jobs=len(v),source_status=st.status.value_counts().to_dict(),
        replay_same_status_census=same_status,replay_primaries_byte_identical=same_prim,replay_clusters_byte_identical=same_cl,
        original_cross_section_warning_lines=orig_count,trace_cross_section_warning_lines=int(sum(byjob.values())),
        unattributed_cross_section_warning_lines=int(byjob[None]),unattributed_other_diagnostics=int(other[None]),
        warned_jobs=len(w),warned_distinct_crossings=int(w.panel_id.nunique()),
        warned_jobs_by_pdg=w.pdg.value_counts().to_dict(),quality_counts=v.reference_quality.value_counts().to_dict(),
        note="No matched warning does not prove physical validity. Broad diagnostic pattern requires review. Original untagged jobs may only be assigned replay warning flags conditionally on identical replay physics and warning counts.",
        sha256={str(f):sha(f) for d in (orig,trace) for f in (d/"status.csv",d/"primaries.csv",d/"clusters.csv",d/"heed.log")})
    (out/"summary.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps({k:z for k,z in report.items() if k!="sha256"},indent=2))
    print("\nWARNED CROSSINGS")
    print(ww.to_string(index=False))
    print("\nReference statuses by species")
    print(pd.crosstab(v.pdg,v.reference_quality).to_string())
    print("\nReview",out/"log_diagnostics.csv")
if __name__=="__main__":main()
