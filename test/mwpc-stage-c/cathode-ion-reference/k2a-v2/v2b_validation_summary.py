#!/usr/bin/env python3
"""K2A-v2b descriptive physics/coverage report. READ ONLY on all source files.

Stage s0: five nonsealed S0 development runs, G vs S0, K2A vs S0,
and exact ion-birth domain coverage of new wires and extended radius.
Stage micro: new 977-muon K2A batch vs original 929/48 reference, and the
             46 explicitly unvalidated v2a tiny-radius omissions.
Stage fast: new 10k fast-muon K2A batch vs frozen 9549/451 numerical domain.
Outputs mean and population RMS (never conflates with errors of means).
No prediction is "validated" for new wires/radii on coverage alone.
"""
import argparse
from collections import Counter
import csv
import json
import math
from pathlib import Path
import statistics
import sys


def need(ok,why):
    if not ok:raise RuntimeError(why)


def read_csv(path,key):
    with path.open(newline="") as f:
        reader=csv.DictReader(f)
        need(key in (reader.fieldnames or []),"Missing ID "+key+" in "+str(path))
        raw=list(reader)
    out={x[key]:x for x in raw}
    need(len(raw)==len(out),"Duplicate ID in "+str(path))
    return out


def val(row,key):
    t=float(row[key])
    need(math.isfinite(t),"Nonfinite "+key)
    return t


def stat(values):
    a=list(values)
    if not a:return None
    m=statistics.fmean(a)
    rms=math.sqrt(sum((x-m)**2 for x in a)/len(a))
    return {"N":len(a),"mean":m,"RMS":rms,"min":min(a),"max":max(a)}


def comparable_moments(existing,new,source_key):
    need(set(existing)==set(new),"Different event ID sets for "+source_key)
    tab={"attempted":len(existing),"old_accepted":0,"new_accepted":0,
         "old_rejected":0,"new_rejected":0,
         "newly_domain_covered":0,"lost_coverage":0,
         "still_rejected":0,"newly_accepted_ids":[],
         "lost_coverage_ids":[], "status_newly_covered":Counter()}
    common=[]
    newonly=[]
    for k in sorted(existing):
        a,b=existing[k],new[k]
        good=a["k2a_usable"].lower()=="true"
        now=b["k2a_usable"].lower()=="true"
        need(a["k2a_usable"].lower() in ("true","false"),"Bad old status "+k)
        need(b["k2a_usable"].lower() in ("true","false"),"Bad new status "+k)
        if good:tab["old_accepted"]+=1
        else:tab["old_rejected"]+=1
        if now:tab["new_accepted"]+=1
        else:tab["new_rejected"]+=1
        if good and not now:
            tab["lost_coverage"]+=1;tab["lost_coverage_ids"].append(k)
        elif not good and now:
            tab["newly_domain_covered"]+=1
            tab["newly_accepted_ids"].append(k)
            tab["status_newly_covered"][a["k2a_status"]]+=1
            newonly.append((k,b))
        elif not good and not now:tab["still_rejected"]+=1
        if good and now:common.append((k,a,b))
    need(tab["lost_coverage"]==0,
         "New kernel regressed original numerical domain: "+repr(tab["lost_coverage_ids"][:8]))
    tab["status_newly_covered"]=dict(tab["status_newly_covered"])
    differences={}
    for plane in ("U","V","UV"):
        key="Q_"+plane+"_ion_100ns_fC"
        diff=[val(b,key)-val(a,key) for _,a,b in common]
        oldcharge=[val(a,key) for _,a,b in common]
        differences[plane]={
            "delta_fC":stat(diff),
            "max_abs_delta_fC":max(map(abs,diff),default=0.),
            "RMS_delta_fC":math.sqrt(sum(d*d for d in diff)/len(diff)) if diff else None,
            "ratio_of_means_new_over_old":
                (statistics.fmean(val(b,key) for _,_,b in common)/statistics.fmean(oldcharge)
                 if oldcharge and statistics.fmean(oldcharge)!=0 else None)}
    tab["common_accepted"]=len(common)
    tab["common_charge_changes"]=differences
    tab["newly_covered_Q_UV_100ns_fC"]=stat(
        val(b,"Q_UV_ion_100ns_fC") for _,b in newonly)
    tab["newly_covered_Q_birth_fC"]=stat(
        val(b,"Q_avalanche_fC") for _,b in newonly)
    return tab


def micro_original(source):
    keys=read_csv(source,"event")
    need(len(keys)==977,"Expected exactly 977 nonsealed reference muons")
    need(all(k.startswith("muon_") and k[5:].isdigit() for k in keys),
         "Non-muon or sealed reference event ID encountered")
    old={}
    for k,row in keys.items():
        need(row["k2a_usable"].lower() in ("true","false"),"Bad reference status")
        old[k]={
            "k2a_usable":row["k2a_usable"],
            "k2a_status":row["k2a_status"],
            "Q_U_ion_100ns_fC":row.get("U_ion_fC_t100","") or "0",
            "Q_V_ion_100ns_fC":row.get("V_ion_fC_t100","") or "0"}
        if row["k2a_usable"].lower()=="true":
            old[k]["Q_UV_ion_100ns_fC"]=str(
                val(row,"U_ion_fC_t100")+val(row,"V_ion_fC_t100"))
        else:old[k]["Q_UV_ion_100ns_fC"]="0"
    need(sum(x["k2a_usable"].lower()=="true" for x in old.values())==929,
         "Frozen 929/48 reference sample does not match")
    return old


def s0_study(a):
    G=json.loads((a.green_s0/"waveform_comparison.json").read_text())
    K=json.loads((a.k2a_s0/"waveform_comparison.json").read_text())
    plan=json.loads(a.plan.read_text())
    need(len(G)==len(K)==5,"Five nonsealed S0 cases required")
    gmap={x["event"]:x for x in G}
    kmap={x["event"]:x for x in K}
    need(len(gmap)==len(kmap)==5 and set(gmap)==set(kmap),
         "G and K2A S0 cases mismatched")
    cases={}
    for e in sorted(gmap):
        rr={}
        for name,source in (("G",gmap[e]),("K2A",kmap[e])):
            per={}
            for p in ("U","V"):
                d=source["planes"][p]
                q100=d["charge"]["100"]
                q500=d["charge"]["500"]
                per[p]={
                    "L2_0_7000ns":d["full_waveform_relative_L2"],
                    "deltaQ_100ns_fC":q100["difference_sum_fC"],
                    "relative_deltaQ_100ns":q100["relative_difference_sum"],
                    "deltaQ_500ns_fC":q500["difference_sum_fC"],
                    "relative_deltaQ_500ns":q500["relative_difference_sum"],
                    "max_per_strip_deltaQ_100ns_fC":q100["max_per_strip_difference_fC"],
                    "max_per_strip_relative_largest_S0_strip_100ns":
                        q100["max_per_strip_difference_over_S0_largest_strip"],
                    "leading_strip_UV_100ns_equal":
                        q100["leading_strip_abs_S0"]==q100["leading_strip_abs_candidate"],
                    "centroid_diff_strips_100ns":q100["centroid_difference_strips"]}
            rr[name]=per
        cases[e]=rr
    S=plan["sources"].get("existing_S0_full_ion_bounds",[])
    need(len(S)==5,"Missing five individual-ion S0 source-domain records in plan")
    previous=plan["grid"]["old_r_um"]
    oldrmin,oldrmax=min(previous),max(previous)
    coverage=[]
    for x in S:
        outsideWire=x["wire_min"] < -1 or x["wire_max"] > 1
        outsideRadius=x["r_min_um"] < oldrmin or x["r_max_um"] > oldrmax
        coverage.append({**x,"old_grid_wire_extended":outsideWire,
                         "old_grid_radius_extended":outsideRadius})
    all_l2={name:[cases[e][name][p]["L2_0_7000ns"] for e in cases for p in ("U","V")]
             for name in ("G","K2A")}
    stats={}
    for name,entries in all_l2.items():
        qdiff=[cases[e][name][p]["deltaQ_100ns_fC"]
               for e in cases for p in ("U","V")]
        mismatches=[
            e+"/"+p for e in cases for p in ("U","V")
            if not cases[e][name][p]["leading_strip_UV_100ns_equal"]]
        rel=[abs(cases[e][name][p]["relative_deltaQ_100ns"])
             for e in cases for p in ("U","V")
             if cases[e][name][p]["relative_deltaQ_100ns"] is not None]
        rel500=[abs(cases[e][name][p]["relative_deltaQ_500ns"])
                for e in cases for p in ("U","V")
                if cases[e][name][p]["relative_deltaQ_500ns"] is not None]
        cent=[abs(cases[e][name][p]["centroid_diff_strips_100ns"])
              for e in cases for p in ("U","V")
              if cases[e][name][p]["centroid_diff_strips_100ns"] is not None]
        maxStrip=[cases[e][name][p]["max_per_strip_relative_largest_S0_strip_100ns"]
                  for e in cases for p in ("U","V")
                  if cases[e][name][p]["max_per_strip_relative_largest_S0_strip_100ns"] is not None]
        stats[name]={
            "L2":stat(entries),
            "max_abs_deltaQ_100ns_fC":max(map(abs,qdiff)),
            "mean_signed_deltaQ_100ns_fC":statistics.fmean(qdiff),
            "all_10_plane_100ns_bias_negative":all(q<0 for q in qdiff),
            "max_abs_relative_deltaQ_100ns":max(rel) if rel else None,
            "max_abs_relative_deltaQ_500ns":max(rel500) if rel500 else None,
            "max_abs_centroid_difference_strips_100ns":max(cent) if cent else None,
            "max_per_strip_difference_over_largest_S0_strip_100ns":
                max(maxStrip) if maxStrip else None,
            "leading_strip_mismatches_100ns":mismatches,
        }
    return {"five_case_S0_coverage":coverage,
            "n_case_with_extended_wire":sum(x["old_grid_wire_extended"] for x in coverage),
            "n_case_with_extended_radius":sum(x["old_grid_radius_extended"] for x in coverage),
            "source_scope_warning":
                "Only five development S0 muons; no large-angle/particle-species claim",
            "stats":stats,"per_case":cases}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="mode",required=True)
    for name in ("s0","micro","fast"):
        sp=sub.add_parser(name)
        sp.add_argument("--out",type=Path,required=True)
        if name=="s0":
            sp.add_argument("--green-s0",type=Path,required=True)
            sp.add_argument("--k2a-s0",type=Path,required=True)
            sp.add_argument("--plan",type=Path,required=True)
        if name=="micro":
            sp.add_argument("--original-mip",type=Path,required=True)
            sp.add_argument("--new-batch",type=Path,required=True)
            sp.add_argument("--v2a-proposal",type=Path)
        if name=="fast":
            sp.add_argument("--original-batch",type=Path,required=True)
            sp.add_argument("--new-batch",type=Path,required=True)
    a=p.parse_args()
    need(not a.out.exists(),"Output directory exists: "+str(a.out))
    if a.mode=="s0":
        result=s0_study(a)
        lines=[
            "# Seven-wire physical S0 diagnostic: G interpolation versus K2A harmonic approximation",
            "",
            "Five nonsealed development muons, 0–7000 ns on the exact S0 prefix;",
            "not a validated arbitrary new-wire/radius phase-space sample.",
            "",
            "| Comparison | Max relative waveform L2 | Max |ΔQ100| per plane [fC] |",
            "|---|---:|---:|"]
        for n in ("G","K2A"):
            x=result["stats"][n]
            lines.append(f"| {n} vs S0 | {x['L2']['max']:.6g} | {x['max_abs_deltaQ_100ns_fC']:.6g} |")
        lines.extend(["",
            f"Development S0 cases with ion births outside old wire range ±1: **{result['n_case_with_extended_wire']}/5**.",
            f"Development S0 cases with ion births outside old radial grid: **{result['n_case_with_extended_radius']}/5**.",
            "",
            "These domain coverage counts determine whether excellent waveform agreement",
            "actually tests the added wires and radii. It is not a universal physics PASS.",
            "",
            "## Charge-sharing and timing diagnostics (descriptive only)",
            ""])
        for name in ("G","K2A"):
            v=result["stats"][name]
            lines.append(
                f"- {name}: max |relative ΔQ100| = "+
                (f"{100*v['max_abs_relative_deltaQ_100ns']:.4g}%" if v["max_abs_relative_deltaQ_100ns"] is not None else "undefined")+
                "; max |relative ΔQ500| = "+
                (f"{100*v['max_abs_relative_deltaQ_500ns']:.4g}%" if v["max_abs_relative_deltaQ_500ns"] is not None else "undefined"))
            lines.append(
                f"- {name}: max |Δcentroid| at 100ns = "+
                (f"{v['max_abs_centroid_difference_strips_100ns']:.5g} strip units"
                 if v["max_abs_centroid_difference_strips_100ns"] is not None else "undefined")+
                "; leading strip mismatches: "+repr(v["leading_strip_mismatches_100ns"]))
        lines.extend([
            "",
            "**K2A signed mean ΔQ100 per plane:** "+
            f"{result['stats']['K2A']['mean_signed_deltaQ_100ns_fC']:.6g} fC.",
            "Electronics shaping, threshold timing, high-angle hadrons and multi-track space charge not validated."
        ])
    else:
        if a.mode=="micro":
            old=micro_original(a.original_mip)
            new=read_csv(a.new_batch,"id")
            result=comparable_moments(old,new,"977 microscopic")
            need(result["old_accepted"]==929 and result["old_rejected"]==48,
                 "Original reference accepted count mismatch")
            if a.v2a_proposal:
                prop=read_csv(a.v2a_proposal,"event")
                need(set(prop)==set(old),"v2a experiment event ID mismatch")
                cand=[k for k in prop if prop[k]["decision"]=="EXPERIMENTAL_RADIUS_NOT_VALIDATED"]
                need(len(cand)==46,"Expected 46 experimental radius-only proposals")
                rec=[]
                for k in cand:
                    if new[k]["k2a_usable"].lower()=="true":
                        rec.append(val(new[k],"Q_UV_ion_100ns_fC")-
                                   val(prop[k],"Q_UV_ion_100ns_fC"))
                result["v2a_46_candidates_comparison"]={
                    "num_recomputed_by_physically_extended_kernel":len(rec),
                    "new_full_kernel_minus_experimental_omission_UV100_fC":stat(rec),
                    "note":"This compares two approximations; is NOT a new S0 validation."}
        else:
            old=read_csv(a.original_batch,"id")
            new=read_csv(a.new_batch,"id")
            need(len(old)==len(new)==10000,"Original/new 10k fast batches expected")
            result=comparable_moments(old,new,"10k preliminary fast")
            need(result["old_accepted"]==9549 and result["old_rejected"]==451,
                 "Expected original 9549/451 baseline")
        lines=[
            "# Seven-wire K2A numerical-domain study: "+a.mode,
            "",
            "**Not a new 2100V microscopic Garfield/S0 validation**.",
            "Newly supported event numbers represent numerical-domain access, not detector efficiency.",
            "",
            "| Quantity | Count |","|---|---:|",
            f"| Attempted | {result['attempted']} |",
            f"| Original kernel accepted | {result['old_accepted']} |",
            f"| New kernel accepted | {result['new_accepted']} |",
            f"| Newly supported | {result['newly_domain_covered']} |",
            f"| Original accepted events lost | {result['lost_coverage']} |",
            f"| Still rejected | {result['still_rejected']} |",
            "",
            "Former numerical-domain blocking statuses recovered:",
        ]
        for st,n in sorted(result["status_newly_covered"].items()):
            lines.append(f"- {st}: {n}")
        lines.append("")
        for plane in ("U","V","UV"):
            d=result["common_charge_changes"][plane]
            lines.append(f"Common accepted {plane}: max absolute change 100ns = "+
                         f"{d['max_abs_delta_fC']:.6g} fC, "+
                         f"RMS change {d['RMS_delta_fC']:.6g} fC.")
        q=result["newly_covered_Q_UV_100ns_fC"]
        if q:lines.append(f"Newly covered U+V Q100: mean={q['mean']:.6g} fC, RMS={q['RMS']:.6g} fC.")
        if "v2a_46_candidates_comparison" in result:
            d=result["v2a_46_candidates_comparison"]
            lines.append(
                "Former v2a 46 tiny-radius proposed events now represented by full kernel: "+
                str(d["num_recomputed_by_physically_extended_kernel"])+" of 46.")
        lines.extend(["",
           "**No new-wire or extended-radius S0 waveform validation follows from this census.**",
           "Do not equate original K2A domain acceptance or the new domain with detector efficiency."])
    a.out.mkdir(parents=True)
    (a.out/"summary.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    (a.out/"summary.md").write_text("\n".join(lines)+"\n")
    print("PASS DESCRIPTIVE "+a.mode+" study (no new physics approval)")
    print("REPORT",a.out/"summary.md")


if __name__=="__main__":
    try:main()
    except Exception as e:
        print("K2A-V2B VALIDATION SUMMARY ERROR:",e,file=sys.stderr)
        sys.exit(2)
