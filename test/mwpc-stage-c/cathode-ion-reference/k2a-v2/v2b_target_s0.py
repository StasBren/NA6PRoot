#!/usr/bin/env python3
"""Independent real-archive S0 validation of K2A-v2b *new-domain* muons.

PLAN uses the original 977-sample MIP and archived ROOT source manifest;
AUDIT reads full true-ion T1 starts (not cloud means) and asks whether G's
seven-wire radial/wire grid actually covers each archived microscopic ion;
REPORT compares existing K2A/G against independent frozen replay of those ions.
No sealed holdout, no Garfield avalanche, no generated physics in this script.
"""
from __future__ import annotations
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import sys
import numpy as np

EFC=1.602176634e-4

def need(pred,msg):
    if not pred:raise RuntimeError(msg)

def digest(path):
    h=hashlib.sha256()
    with Path(path).open("rb") as f:
        for b in iter(lambda:f.read(1<<22),b""):h.update(b)
    return h.hexdigest()

def read_rows(p,key):
    with Path(p).open(newline="") as f:
        r=list(csv.DictReader(f))
    need(r and key in r[0],"Missing "+key+" in "+str(p))
    d={x[key]:x for x in r}
    need(len(d)==len(r),"Duplicate "+key+" in "+str(p))
    return d

def plan(a):
    need(not a.out.exists(),"Refusing plan overwrite "+str(a.out))
    mip=read_rows(a.mip,"event")
    need(len(mip)==977,"Not exactly the 977 original nonsealed MIP events")
    source=json.loads((a.extract/"batch.json").read_text())
    need(source["n_events"]==977 and source["n_failed"]==0,
         "Original 977 extraction census not verified")
    records={r["id"]:r for r in source["events"]}
    need(len(records)==977 and set(records)==set(mip),
         "MIP/extraction sets disagree; refuse unrelated or sealed inputs")
    sealed=Path(source["sealed_list"])
    ss=read_rows(sealed,"index")
    sealed_ids={int(k) for k in ss}
    ids=a.ids.split(",")
    need(len(ids)==2 and len(set(ids))==2,
         "First physics gate requires precisely two independent wire-outlier muons")
    want={"muon_0599","muon_0664"}
    need(set(ids)==want,
         "Do not substitute events without separately reviewing nonsealed provenance")
    rr=[]
    for k in ids:
        need(k.startswith("muon_") and k[5:].isdigit() and int(k[5:]) not in sealed_ids,
             "STOP selected event belongs to sealed set or has invalid identity: "+k)
        row=mip[k];rec=records[k]
        need(rec["status"]=="OK" and row["k2a_usable"].lower()=="false" and
             row["k2a_status"]=="WIRE_NOT_IN_KERNEL",
             "STOP selected event is not original wire-only domain failure: "+k)
        archive=Path(rec["archive"])
        need(archive.name=="ion_births.root" and archive.parent.name==k and archive.is_file(),
             "Archive path provenance invalid: "+str(archive))
        seal=archive.parent/"SHA256SUMS"
        need(seal.is_file(),"Original ROOT archive lacks integrity SHA256SUMS: "+k)
        moments=a.extract/(k+".moments.csv")
        need(moments.is_file(),"Original unmodified moments missing: "+k)
        clouds=list(csv.DictReader(moments.open(newline="")))
        need(bool(clouds),"Empty original source moments: "+k)
        qtot=sum(float(c["N_fC"]) for c in clouds)
        qextra=sum(float(c["N_fC"]) for c in clouds if abs(int(c["wire"]))>1)
        need(qtot>0 and qextra>0,"STOP no substantive unsupported-wire cloud for "+k)
        rr.append({"id":k,"old_status":row["k2a_status"],
                   "archive":str(archive.resolve()),
                   "archive_sha256":digest(archive),
                   "archive_SHA256SUMS":str(seal.resolve()),
                   "moments":str(moments.resolve()),
                   "moments_sha256":digest(moments),
                   "clouds":len(clouds),
                   "source_wires":sorted(set(int(c["wire"]) for c in clouds)),
                   "cloud_r_max_um":max(float(c["r_eff_um"]) for c in clouds),
                   "Q_birth_fC":qtot,
                   "Q_outside_original_wires_fC":qextra,
                   "fraction_Q_outside_original_wires":qextra/qtot})
    meta={"scope":"EXPLICIT NONSEALED 2100V TWO WIRE-OUTLIER S0; no sealed validation",
          "source_mip":str(a.mip.resolve()),
          "source_mip_sha256":digest(a.mip),
          "extract_batch":str((a.extract/"batch.json").resolve()),
          "extract_batch_sha256":digest(a.extract/"batch.json"),
          "sealed_list":str(sealed.resolve()),
          "sealed_list_sha256":digest(sealed),
          "samples":rr}
    a.out.mkdir(parents=True)
    (a.out/"target_plan.json").write_text(json.dumps(meta,indent=2)+"\n")
    lines=["# K2A-v2b first extended-domain S0 reference — PREPARE PLAN",
           "","Targets are the only two previously unsupported-wire microscopic muons.",
           "All inputs are from the verified 977 NONSEALED ROOT archive extraction.",
           "NO sealed slots opened or copied; existing avalanches and ion births reused.",
           "","| muon | collecting wires | clouds | outside-±1 Q fraction | max r_eff [um] |",
           "|---|---|---:|---:|---:|"]
    for r in rr:
        lines.append("| "+r["id"]+" | "+str(r["source_wires"])+" | "+
                     str(r["clouds"])+" | "+f"{r['fraction_Q_outside_original_wires']:.6g}"+
                     " | "+f"{r['cloud_r_max_um']:.6g}"+" |")
    lines+=["","A full microscopic S0 reference is still needed, despite 100% K2A domain access.",
            "The S0 reference re-transports EXISTING archived ion births; no new Heed/Garfield avalanche.",
            "Check full-ion birth grid separately; r_eff cloud coverage does not imply per-ion Green coverage."]
    (a.out/"target_plan.md").write_text("\n".join(lines)+"\n")
    print("PASS planned two source-verified NONSEALED extended-wire S0 cases")
    print((a.out/"target_plan.md").read_text())

def verify_plan_source(p):
    data=json.loads(p.read_text())
    need(len(data["samples"])==2 and
         {r["id"] for r in data["samples"]}=={"muon_0599","muon_0664"},
         "Unexpected prepared target IDs")
    for path,key in ((data["source_mip"],data["source_mip_sha256"]),
                     (data["extract_batch"],data["extract_batch_sha256"]),
                     (data["sealed_list"],data["sealed_list_sha256"])):
        need(digest(path)==key,"Source provenance changed: "+str(path))
    for x in data["samples"]:
        need(digest(x["archive"])==x["archive_sha256"],"Archived ROOT changed: "+x["id"])
        need(digest(x["moments"])==x["moments_sha256"],"Cloud moments changed: "+x["id"])
    return data

def audit(a):
    need(not a.out.exists(),"Refusing audit overwrite "+str(a.out))
    old=json.loads((a.old/"kernel.json").read_text())["green_axes"]
    new=json.loads((a.new/"kernel.json").read_text())["green_axes"]
    need(old["wires"]==[-1,0,1] and new["wires"]==list(range(-3,4)),
         "Wrong original/extended kernel identity")
    seal=dict(l.split("=",1) for l in (a.export/"complete.txt").read_text().splitlines() if "=" in l)
    with (a.export/"ions.csv").open(newline="") as f: ion=list(csv.DictReader(f))
    need(ion and len(ion)==int(seal["rows"]),"Wrong S0 transport ion census")
    count=int(seal["vertices"])
    V=np.memmap(a.export/"vertices.f64",mode="r",dtype="<f8",shape=(count,5))
    ix=np.array([int(r["first_vertex"]) for r in ion],dtype=int)
    need(np.min(ix)>=0 and np.max(ix)<count and
         (a.export/"vertices.f64").stat().st_size==40*count,
         "Broken or truncated S0 ion path")
    t=np.asarray(V[ix,0],dtype=float)
    u=np.asarray(V[ix,1],dtype=float)
    v=np.asarray(V[ix,2],dtype=float)
    k=np.rint(u/3.).astype(int)
    r=1000.*np.hypot(u-3.*k,v)
    q=np.array([float(z["weight"]) for z in ion])*EFC
    need(np.all(np.isfinite(r)) and np.all(r>15.) and np.isfinite(q).all() and np.all(q>0),
         "Impossible physical ion starting locations")
    ow=set(int(x) for x in old["wires"]); nw=set(int(x) for x in new["wires"])
    r_old=np.array(old["r_um"],float);r_new=np.array(new["r_um"],float)
    oldwire=np.array([int(x) not in ow for x in k],bool)
    newwire=np.array([int(x) not in nw for x in k],bool)
    oldrad=(r<r_old[0])|(r>r_old[-1])
    newrad=(r<r_new[0])|(r>r_new[-1])
    result={"ion_starts":len(ion),"Q_ion_birth_fC":float(q.sum()),
            "observed_ion_birth_wires":sorted(set(int(x) for x in k)),
            "r_birth_min_um":float(r.min()),"r_birth_max_um":float(r.max()),
            "original_wire_outlier_ions":int(oldwire.sum()),
            "original_radial_outlier_ions":int(oldrad.sum()),
            "original_wire_outlier_Q_fraction":float(q[oldwire].sum()/q.sum()),
            "original_radial_outlier_Q_fraction":float(q[oldrad].sum()/q.sum()),
            "new_kernel_unsupported_wire_ions":int(newwire.sum()),
            "new_kernel_outside_r_ions":int(newrad.sum()),
            "new_kernel_G_full_ion_domain_covered":bool(not(newwire|newrad).any()),
            "new_kernel_G_absent_reason":
                "Full microscopic ion birth domain exceeds Green table; G S0 closure MUST NOT extrapolate"
                if (newwire|newrad).any() else "",
            "new_wire_charge_by_index_fC":{
                str(w):float(q[k==w].sum()) for w in sorted(set(int(x) for x in k))}}
    a.out.write_text(json.dumps(result,indent=2)+"\n")
    print("PASS independent S0 ion-domain audit (not S0 waveform approval)")
    print(json.dumps(result,indent=2))
    return result

def report(a):
    need(not a.out.exists(),"Refusing report overwrite "+str(a.out))
    plan=json.loads(a.plan.read_text())
    sys.path.insert(0,str(Path(__file__).resolve().parent))
    from v2b_waveform_compare import analyze
    cases=[]
    for x in plan["samples"]:
        e=x["id"]
        ref=a.prepared/e/"S0_cloud"
        raw=a.prepared/e/"S0_raw"
        modelroot=a.analysis/e
        domain=json.loads((modelroot/"domain.json").read_text())
        K=modelroot/("K2Akern_target_"+a.tag)
        need((K/"replay/waveforms.csv").is_file(),"Missing true K2A prediction for "+e)
        km=analyze(ref,K)
        gg=None
        if domain["new_kernel_G_full_ion_domain_covered"]:
            G=modelroot/("G_target_"+a.tag)
            need((G/"replay/waveforms.csv").is_file(),
                 "Green coverage claimed but Green closure waveform missing "+e)
            gg=analyze(ref,G)
        # The actual (uncollapsed) S0 ion timing is a distinct physics
        # reference; K2A's cloud-time collapse must not be conflated with
        # an error of the spatial/harmonic response approximation.
        raw_vs_cloud=analyze(raw,ref)
        cases.append({"muon":e,"original_K2A_status":x["old_status"],
                      "Q_fraction_on_old_unsupported_wires":x["fraction_Q_outside_original_wires"],
                      "full_ion_domain":domain,
                      "K2A_vs_S0_cloud_time":km,
                      "G_vs_S0_cloud_time":gg,
                      "S0_cloud_time_vs_original_S0_raw":raw_vs_cloud})
    a.out.mkdir(parents=True)
    (a.out/"results.json").write_text(json.dumps({"scope":
        "Independent real archived S0 with per-cloud aligned ion timing versus seven-wire G/K2A; ion-only 0–7000ns; no final VMM transfer",
        "cases":cases},indent=2,allow_nan=False)+"\n")
    md=["# K2A-v2b independent S0 reference on newly supported collecting wires",
        "","**Two previously blocked nonsealed 2100 V microscopic muons.**",
        "Same original ROOT ion births; independent full RKF S0 transport and",
        "frozen spectral weighting LUT. No avalanche regenerated.",
        "The comparison reference S0_cloud uses the K2A (primary,wire) mean",
        "birth time PER CLOUD, with every ion's spatial trajectory unchanged;",
        "S0_raw preserves the ORIGINAL uncollapsed microscopic ion birth times.",
        "First 700 model bins versus the same S0 0–7000ns bins; no extrapolation.",
        "",
        "| event | method | U L2 | V L2 | U ΔQ100 [fC] | V ΔQ100 [fC] | U ΔQ100 % | V ΔQ100 % |",
        "|---|---|---:|---:|---:|---:|---:|---:|"]
    for x in cases:
        for name,key in (("G (full ion)","G_vs_S0_cloud_time"),("K2A (cloud)","K2A_vs_S0_cloud_time")):
            res=x[key]
            if res is None:
                md.append("| "+x["muon"]+" | G OMITTED (full-ion outside grid) | - | - | - | - | - | - |")
                continue
            u=res["planes"]["U"];v=res["planes"]["V"]
            def pct(obj):
                r=obj["charge"]["100"]["relative_difference_sum"]
                return "undef" if r is None else f"{100*r:+.5g}"
            md.append("| "+x["muon"]+" | "+name+" | "+
                      f"{u['full_waveform_relative_L2']:.6g} | {v['full_waveform_relative_L2']:.6g} | "+
                      f"{u['charge']['100']['difference_sum_fC']:+.7g} | "+
                      f"{v['charge']['100']['difference_sum_fC']:+.7g} | "+
                      pct(u)+" | "+pct(v)+" |")
    md.extend(["","## Temporal ablation: raw microscopic time vs cloud-aligned time",
               "","This is a physics approximation distinct from spatial K2A."])
    for case in cases:
        t=case["S0_cloud_time_vs_original_S0_raw"]["planes"]
        md.append("- "+case["muon"]+": raw S0 versus cloud-time S0 L2 U="+
                  f"{t['U']['full_waveform_relative_L2']:.5g}"+", V="+
                  f"{t['V']['full_waveform_relative_L2']:.5g}")
    md+=["","## Physical-domain provenance"]
    for x in cases:
        d=x["full_ion_domain"]
        md+=["",
              "**"+x["muon"]+"**: actual ion births "+str(d["ion_starts"])+
              ", old-wire-outlier Q fraction "+f"{d['original_wire_outlier_Q_fraction']:.6g}"+
              ", old radial-outlier Q fraction "+f"{d['original_radial_outlier_Q_fraction']:.6g}"+
              ", full-ion Green supported="+str(d["new_kernel_G_full_ion_domain_covered"]),
              "Supported collecting wires: "+repr(d["observed_ion_birth_wires"])]
        if d["new_kernel_G_absent_reason"]:md.append(d["new_kernel_G_absent_reason"])
        for name,key in (("G","G_vs_S0_cloud_time"),("K2A","K2A_vs_S0_cloud_time")):
            if x[key] is None:continue
            for plane in ("U","V"):
                q=x[key]["planes"][plane]["charge"]["100"]
                q500=x[key]["planes"][plane]["charge"]["500"]
                md.append(name+"/"+plane+": 100ns max per-strip ΔQ "+
                          f"{q['max_per_strip_difference_fC']:.6g} fC; "+
                          "lead S0→model "+q["leading_strip_abs_S0"]+"→"+
                          q["leading_strip_abs_candidate"]+
                          "; Δcentroid "+str(q["centroid_difference_strips"])+" strips; "+
                          "500ns ΔQ="+f"{q500['difference_sum_fC']:.6g}"+" fC")
    md+=["","**RESEARCH DIAGNOSTIC, not final detector approval.**",
         "No realistic VMM3a threshold, gain, peaking-time, noise or deadtime applied.",
         "The separate raw-S0 versus cloud-time S0 contrast measures the timing-collapse approximation.",
         "A fail-closed 7-wire ion domain is not the same as a validated finite-chamber geometry."]
    (a.out/"results.md").write_text("\n".join(md)+"\n")
    print("PASS descriptive NEW-DOMAIN independent S0 comparison on 2 real muons")
    print((a.out/"results.md").read_text())

def main():
    p=argparse.ArgumentParser(description=__doc__)
    sp=p.add_subparsers(dest="mode",required=True)
    a=sp.add_parser("plan")
    a.add_argument("--mip",type=Path,required=True)
    a.add_argument("--extract",type=Path,required=True)
    a.add_argument("--ids",default="muon_0599,muon_0664")
    a.add_argument("--out",type=Path,required=True)
    check=sp.add_parser("check")
    check.add_argument("--plan",type=Path,required=True)
    b=sp.add_parser("audit")
    b.add_argument("--export",type=Path,required=True)
    b.add_argument("--old",type=Path,required=True)
    b.add_argument("--new",type=Path,required=True)
    b.add_argument("--out",type=Path,required=True)
    c=sp.add_parser("report")
    c.add_argument("--plan",type=Path,required=True)
    c.add_argument("--prepared",type=Path,required=True)
    c.add_argument("--analysis",type=Path,required=True)
    c.add_argument("--tag",required=True)
    c.add_argument("--out",type=Path,required=True)
    cfg=p.parse_args()
    if cfg.mode=="plan":plan(cfg)
    elif cfg.mode=="check":
        data=verify_plan_source(cfg.plan)
        print("PASS all two nonsealed archived ROOT files, source moments, selection and sealed-list hashes")
        print("Targets",",".join(x["id"] for x in data["samples"]))
    elif cfg.mode=="audit":audit(cfg)
    else:report(cfg)

if __name__=="__main__":
    try:main()
    except Exception as e:
        print("K2A-v2b TARGET S0 ERROR:",str(e),file=sys.stderr)
        sys.exit(2)
