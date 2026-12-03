#!/usr/bin/env python3
"""Read-only, fail-closed postmortem of the REAL archived overnight S0 ensemble.

Uses the original frozen 46-event nonsealed development plan and independent
raw-S0 vs seven-wire K2A JSON reports. No Garfield, weighting LUT queries,
new physics simulation, electronics, sealed holdout or source modifications.
Writes a NEW aggregate directory. No auto-approval based on any statistic.
"""
from __future__ import annotations
import argparse
import csv
import json
import math
from pathlib import Path
import statistics as st
import sys

PITCH_UM=1700.0

def need(ok,why):
    if not ok:raise RuntimeError(why)

def load(p):
    return json.loads(p.read_text())

def val(v,what,allow_null=False):
    if v is None and allow_null:return None
    need(isinstance(v,(int,float)) and not isinstance(v,bool) and math.isfinite(v),
         "Missing/nonfinite S0 observable "+what+": "+repr(v))
    return float(v)

def dist(seq):
    x=sorted(seq)
    if not x:return {"N":0,"median":None,"mean":None,"p95":None,"max":None}
    p=.95*(len(x)-1);a=math.floor(p);b=math.ceil(p)
    return {"N":len(x),"median":st.median(x),"mean":st.mean(x),
            "p95":x[a]*(b-p)+x[b]*(p-a) if b>a else x[a],"max":max(x)}

def f(x):
    return "undefined" if x is None else f"{x:.6g}"

def run(root,out):
    need(not out.exists(),"Refuse aggregate overwrite: "+str(out))
    plan=load(root/"plan.json")
    status=load(root/"status.json")
    need(status["status"] in ("ALL_CANDIDATES_ATTEMPTED","STOPPED_AT_BUDGET"),
         "Overnight run has no terminal status")
    selected=plan["candidate_order"]
    good=status["completed_radius_events"]
    skipped=status["skipped_radius_events"]
    ids={x["id"] for x in good}
    need(len(selected)==46 and len(set(selected))==46 and
         set(selected)==set(plan["candidates"]) and len(ids)==len(good) and
         not ids.intersection(skipped) and ids.union(skipped)==set(selected),
         "Frozen 46-event source census inconsistent with completion record")
    planes=[];events=[]
    for done in good:
        eid=done["id"]
        home=root/"radius"/eid
        report=load(home/"raw_ROI_comparison/comparison.json")
        physical=load(home/"ROI_plan/plan.json")
        domain=load(home/"domain.json")
        source=plan["candidates"][eid]
        need(report["source_timing"]=="ORIGINAL_MICROSCOPIC_ION_BIRTH_TIMES" and
             report["temporal_collapse_contribution_separated"] is False,
             "Not independent raw-ion S0 timing: "+eid)
        number=done["common_U_strips"]
        need(7<=number<=11 and number==done["common_V_strips"] and
             all(report["common_physical_ROI"][p]==physical["shared_roi_labels"][p] and
                 len(physical["shared_roi_labels"][p])==number for p in ("U","V")),
             "Wrong frozen physical strip ROI: "+eid)
        need(report["full_11x2_readout_compared"]==(number==11),
             "Unjustified full physical readout claim: "+eid)
        need(domain["new_kernel_unsupported_wire_ions"]==0 and
             bool(domain["new_kernel_G_full_ion_domain_covered"])==
             bool(done["full_ion_new_green_domain"]),
             "Original true-ion Green domain status changed: "+eid)
        compared=report["common_roi_comparison"]
        need(compared["time_bins"]==700 and compared["dt_ns"]==10.0 and
             compared["comparison_window_ns"]==[0.,7000.],
             "Waveform timing mismatch for "+eid)
        item={"event":eid,"strips_per_plane":number,"full_11x11":number==11,
              "full_green_ion_domain":bool(done["full_ion_new_green_domain"]),
              "source_true_ion_paths":int(done["actual_ion_starts"]),
              "max_r_eff_um":val(source["r_max_um"],eid+" r"),
              "Q_outside_original_radius_percent":
                   100*val(source["outlier_Q_fraction"],eid+" birth Q"),
              "true_ions_outside_new_green_r":int(domain["new_kernel_outside_r_ions"])}
        for p in ("U","V"):
            d=compared["planes"][p]
            q=d["charge"]["100"]
            q5=d["charge"]["500"]
            edge=report["excluded_physical_edges"][p]
            need(edge["100ns"]["K2A_unevaluated_abs_strip_charge_fC"] is None,
                 "Unevaluated K2A strip signal incorrectly filled: "+eid)
            if number==11:
                need(not edge["S0_excluded_physical_channels"] and
                     not edge["K2A_not_evaluated_physical_channels"],
                     "11+11 claims omitted physical strips: "+eid)
            cr=q["centroid_difference_strips"]
            rel=q["relative_difference_sum"]
            strip=q["max_per_strip_difference_over_S0_largest_strip"]
            excluded=edge["100ns"]["S0_excluded_fraction_of_total_abs_strip_charge"]
            r={"event":eid,"plane":p,"strips":number,
               "full_11x11":number==11,
               "full_green_ion_domain":item["full_green_ion_domain"],
               "max_r_eff_um":item["max_r_eff_um"],
               "Q_outside_original_radius_percent":item["Q_outside_original_radius_percent"],
               "waveform_L2_percent":100*val(d["full_waveform_relative_L2"],eid+p+" L2"),
               "signed_delta_Q100_fC":val(q["difference_sum_fC"],eid+p+" ΔQ100"),
               "relative_delta_Q100_percent":None if rel is None else 100*val(rel,eid+p+" rel ΔQ100"),
               "signed_delta_Q500_fC":val(q5["difference_sum_fC"],eid+p+" ΔQ500"),
               "max_per_strip_delta_Q100_fC":val(q["max_per_strip_difference_fC"],eid+p+" strip ΔQ100"),
               "max_per_strip_delta_over_largest_S0_percent":
                    None if strip is None else 100*val(strip,eid+p+" normalized ΔQ100"),
               "centroid_abs_delta_um":None if cr is None else PITCH_UM*abs(val(cr,eid+p+" centroid")),
               "leading_S0":q["leading_strip_abs_S0"],
               "leading_K2A":q["leading_strip_abs_candidate"],
               "leading_flip_100ns":q["leading_strip_abs_S0"]!=q["leading_strip_abs_candidate"],
               "leading_flip_500ns":q5["leading_strip_abs_S0"]!=q5["leading_strip_abs_candidate"],
               "S0_excluded_edge_abs_Q100_percent":
                    None if excluded is None else 100*val(excluded,eid+p+" omitted S0")}
            planes.append(r)
            item[p+"_L2_percent"]=r["waveform_L2_percent"]
            item[p+"_Q100_relative_percent"]=r["relative_delta_Q100_percent"]
            item[p+"_centroid_um"]=r["centroid_abs_delta_um"]
            item[p+"_leading_flip"]=r["leading_flip_100ns"]
        item["worst_UV_L2_percent"]=max(item["U_L2_percent"],item["V_L2_percent"])
        events.append(item)
    need(len(planes)==2*len(good),"One or more completed independent S0 comparisons missing")
    census={"completed":len(good),"attempted":46,"skipped":len(skipped),
            "full_11x11":sum(x["full_11x11"] for x in events),
            "ROI_limited":sum(not x["full_11x11"] for x in events),
            "complete_true_ion_green_domain":sum(x["full_green_ion_domain"] for x in events),
            "leading_mismatch_100ns_plane_events":sum(x["leading_flip_100ns"] for x in planes),
            "leading_mismatch_500ns_plane_events":sum(x["leading_flip_500ns"] for x in planes)}
    # Historical runner's 0664 status field is a known typo:
    # it updated s0_0664_cloud_control but summary read 0664_cloud_control.
    ref=root/"0664_cloud_time_control/ROI_comparison/comparison.json"
    timing={"legacy_summary_key":status.get("0664_cloud_control"),
            "actual_runner_key":status.get("s0_0664_cloud_control"),
            "source_true_timing_control_report_exists":ref.is_file(),
            "control_directory_exists":ref.parent.parent.is_dir()}
    unresolved=[]
    for eid,reason in sorted(skipped.items()):
        row={"event":eid,"reason":reason}
        phase=root/"radius"/eid/"phase.json"
        if phase.is_file():
            candidates=load(phase)["all_window_candidates"]
            row["phase_safe_and_landing_complete_by_half_width"]={
                str(n):sum(q["half_strips"]==n and q["safe_candidate"] for q in candidates)
                for n in (5,4,3,2)}
            row["narrower_candidates"]=[
                {"half":v["half_strips"],"shift_U":v["shift_U"],"shift_V":v["shift_V"]}
                for v in sorted((x for x in candidates if x["safe_candidate"]),
                                key=lambda a:(-a["half_strips"],abs(a["shift_U"])+abs(a["shift_V"])))[:5]]
        unresolved.append(row)
    metric={"waveform_L2_percent":"relative waveform L2 [%]",
            "relative_delta_Q100_percent":"|relative ΔQ100| [%]",
            "max_per_strip_delta_over_largest_S0_percent":"max |ΔQ100 strip| / largest S0 strip [%]",
            "centroid_abs_delta_um":"absolute centroid discrepancy [µm]",
            "S0_excluded_edge_abs_Q100_percent":"S0 excluded absolute strip charge [%]"}
    stats={}
    for p in ("U","V"):
        sample=[x for x in planes if x["plane"]==p]
        stats[p]={key:dist([abs(row[key]) for row in sample if row[key] is not None])
                  for key in metric}
        vals=[x["relative_delta_Q100_percent"] for x in sample if
              x["relative_delta_Q100_percent"] is not None]
        stats[p]["mean_signed_relative_Q100_percent"]=st.mean(vals) if vals else None
        stats[p]["negative_signed_delta_Q100_count"]=sum(x["signed_delta_Q100_fC"]<0 for x in sample)
        stats[p]["positive_signed_delta_Q100_count"]=sum(x["signed_delta_Q100_fC"]>0 for x in sample)
    out.mkdir(parents=True)
    result={"scope":"Descriptive 46-original-nonsealed radius-outlier events, independent real-S0 true ion time vs seven-wire K2A 700x10ns common physical strip ROI",
            "census":census,"statistics":stats,"0664_timing_control":timing,
            "skipped_phase_limited":unresolved,"events":events,"planes":planes,
            "no_electronics":True,"no_accuracy_approval":True,
            "temporal_collapse_error_not_separated":True}
    (out/"summary.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    for name,data in (("event_metrics.csv",events),("plane_metrics.csv",planes)):
        with (out/name).open("w",newline="") as fp:
            writer=csv.DictWriter(fp,fieldnames=list(data[0]))
            writer.writeheader();writer.writerows(data)
    md=["# Independent archived radius-domain S0 ensemble — descriptive results","",
        "Original real-ion microscopic timing versus K2A mean cloud birth times.",
        "Signed ion-only waveforms, exact physical-strip ROI and complete 0–7000ns (700 bins).",
        "**No physics approval, VMM3a electronics, threshold, efficiency or sealed holdout claim.**",
        "",
        f"Completed **{census['completed']}/46**; full physical 11U+11V **{census['full_11x11']}**;",
        f"ROI-limited **{census['ROI_limited']}**; complete true-ion Green domain **{census['complete_true_ion_green_domain']}**.",
        f"Leading-strip flips: 100ns **{census['leading_mismatch_100ns_plane_events']}** plane-events;",
        f"500ns **{census['leading_mismatch_500ns_plane_events']}** plane-events.",
        "",
        "## Absolute errors: median / 95th percentile / maximum across completed events",
        "","| Observable | U median | U p95 | U max | V median | V p95 | V max |",
        "|---|---:|---:|---:|---:|---:|---:|"]
    for key,label in metric.items():
        v=[f(stats[p][key][k]) for p in ("U","V") for k in ("median","p95","max")]
        md.append("| "+label+" | "+" | ".join(v)+" |")
    md+=["","## Signed charge bias",
         "","| Plane | Mean signed relative ΔQ100 | Negative ΔQ100 events | Positive ΔQ100 events |",
         "|---|---:|---:|---:|"]
    for p in ("U","V"):
        md.append(f"| {p} | {f(stats[p]['mean_signed_relative_Q100_percent'])}% | "+
                  f"{stats[p]['negative_signed_delta_Q100_count']} | {stats[p]['positive_signed_delta_Q100_count']} |")
    md+=["","## Ten largest 0–7µs waveform residual events","",
         "| Event | Worst U/V L2 [%] | U L2 [%] | V L2 [%] | r_eff max [µm] | Q outside old radius [%] | Strips/plane |",
         "|---|---:|---:|---:|---:|---:|---:|"]
    for x in sorted(events,key=lambda a:-a["worst_UV_L2_percent"])[:10]:
        md.append(f"| {x['event']} | {f(x['worst_UV_L2_percent'])} | {f(x['U_L2_percent'])} | "+
                  f"{f(x['V_L2_percent'])} | {f(x['max_r_eff_um'])} | "+
                  f"{f(x['Q_outside_original_radius_percent'])} | {x['strips_per_plane']} |")
    md+=["","## Ten worst relative 100ns charge errors","",
         "| Event | Plane | Absolute relative ΔQ100 [%] | L2 [%] |",
         "|---|---|---:|---:|"]
    top=[a for a in planes if a["relative_delta_Q100_percent"] is not None]
    top.sort(key=lambda a:-abs(a["relative_delta_Q100_percent"]))
    for x in top[:10]:
        md.append(f"| {x['event']} | {x['plane']} | {f(abs(x['relative_delta_Q100_percent']))} | "+
                  f"{f(x['waveform_L2_percent'])} |")
    md+=["","## Muon 0664 timing control: historical summary-key bug",
          f"Summary field: **{timing['legacy_summary_key']}**; actual runner field: "+
          f"**{timing['actual_runner_key']}**; completed control report exists: "+
          f"**{timing['source_true_timing_control_report_exists']}**.",
          "Trust the underlying stage logs and report over the original status field.",
          "","## Two phase-limited cases"]
    for row in unresolved:
        md+=["",f"**{row['event']}**: {row['reason']}"]
        if "phase_safe_and_landing_complete_by_half_width" in row:
            md.append("Safe narrower readout counts: "+repr(row["phase_safe_and_landing_complete_by_half_width"]))
            if row["narrower_candidates"]:
                md.append("Potential smaller readouts to inspect: "+repr(row["narrower_candidates"]))
    md+=["","## Scientific limits",
         "- Each L2 and charge value covers only the exact common physical strips; no uncomputed channel is treated as zero.",
         "- This is raw original S0 birth timing versus cloud-mean K2A: temporal collapse and spatial/radial approximation are not separated.",
         "- Real true-ion Green-domain completeness is NOT the same as physical K2A accuracy.",
         "- Inspect worst outliers and edge-charge fractions before freezing the 23-radius response.",
         "- Entire analysis is read-only on existing S0, archived ion births, and both kernels; electronics remains deferred."]
    (out/"summary.md").write_text("\n".join(md)+"\n")
    print((out/"summary.md").read_text())
    print("PASS descriptive 44-event ensemble; REPORT",out/"summary.md")

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path,default=Path.home()/"na6p/primary_lut_2100_runs/k2a_v2b_overnight_v1")
    parser.add_argument("--out",type=Path)
    a=parser.parse_args()
    run(a.root,a.out or (a.root/"ensemble_analysis_v1"))

if __name__=="__main__":
    try:main()
    except Exception as exc:
        print("K2A-v2b ENSEMBLE ERROR:",exc,file=sys.stderr)
        sys.exit(2)
