#!/usr/bin/env python3
"""Independent archived-true-timing S0 vs 7-wire K2A on exact physical strips.

This is deliberately ONLY ONE expensive S0 weighting replay, preserving
every original microscopic ion birth time. K2A uses per-cloud mean time,
so temporal-collapse and spatial harmonic error are not separated here.
Use a second cloud-time S0 reference ONLY if warranted.

No clipping, extrapolation, channel reindexing, synthetic zero channels,
or K2A missing-edge charge imputation is allowed. The original 11-strip
physical S0 reference is compared to an explicitly planned D-supported
equal-width U/V ROI of the unchanged seven-wire K2A kernel.
"""
import argparse
import json
from pathlib import Path
import sys
import numpy as np
from v2b_waveform_compare import wave,analyze

def need(ok,msg):
    if not ok:raise RuntimeError(msg)

def get_100ns_charge(A,h,labels,nb):
    if not labels:return 0.0,0.0
    cols=[h.index(c) for c in labels]
    q=(A[:nb,cols].sum(axis=0)*10.)
    return float(np.sum(q)),float(np.sum(np.abs(q)))

def make_comparison(plan_path,s0_path,k2a_path,out_path,domain_path=None):
    need(not out_path.exists(),"No overwrite: "+str(out_path))
    plan=json.loads(plan_path.read_text())
    need(plan["status"].startswith("S0_REFERENCE_FRAME_SAFE;"),
         "No source-verified phase and D-axis physical ROI plan")
    shift=plan["shift"]
    need(set(shift)=={"U","V"} and all(isinstance(v,int) and abs(v)<=4 for v in shift.values()),
         "Unexpected source physical strip shift")
    # For phase-safe shifted readout the original ion positions/weights remain
    # unchanged, but the S0 replay uses an explicitly relabeled physical
    # strip base. Refuse such a comparison without the exact nonoverwriting
    # reframe provenance produced by v2b_s0_recenter.py.
    if shift!={"U":0,"V":0}:
        proof=s0_path.parent/"S0_reframed_export/frame_provenance.json"
        need(proof.is_file(),"Shifted S0 physical strip frame has no immutable source provenance")
        f=json.loads(proof.read_text())
        need(f["shifts"]==shift and
             f["new_frame"]==plan["new_strip_base"] and
             f["original_source_vertices_sha256"]==plan["source_vertices_sha256"] and
             f["original_source_ions_sha256"]==plan["source_ions_sha256"] and
             f["all_ion_xy_t_unchanged"] and f["all_ion_weights_unchanged"],
             "Physical strip-frame translation provenance changed")
    S0=plan["S0_physical_11_strip_labels"]
    Klabels=plan["K2A_evaluated_roi_labels"]
    shared=plan["shared_roi_labels"]
    counts=plan["shared_roi_counts"]
    need(all(Klabels[p]==shared[p] and len(Klabels[p])==counts[p]
             and 7<=counts[p]<=11 for p in ("U","V"))
         and counts["U"]==counts["V"],"Invalid equal-width K2A D-supported ROI")
    a=s0_path/"replay/waveforms.csv"
    b=k2a_path/"replay/waveforms.csv"
    ha,A=wave(a);hb,B=wave(b)
    need(A.shape[0]>=700 and B.shape[0]==700,
         "Expected complete model 700 bins and original S0 >=700 bins")
    need(np.allclose(A[:700,0],B[:,0],rtol=0,atol=1e-10),
         "Original S0 and K2A time-bin centres differ; no adjustment permitted")
    for plane in ("U","V"):
        s=[v for v in ha[1:] if v.startswith(plane+"_")]
        k=[v for v in hb[1:] if v.startswith(plane+"_")]
        need(s==S0[plane],"Original S0 strips are not exact source-verified channels "+plane)
        need(k==Klabels[plane],"K2A strips are not D-supported planned physical channels "+plane)
        need(set(k)==set(s)&set(k),"K2A predicted strip not present in independent physical S0")
        need(len(s)==11,"Source S0 is not the full original 11 physical strips")
    sourceDomain=None
    if domain_path is not None:
        sourceDomain=json.loads(domain_path.read_text())
        need(sourceDomain["new_kernel_unsupported_wire_ions"]==0,
             "Source out of seven-wire collecting-wire domain")
    excluded={}
    for plane in ("U","V"):
        uncomputedS=sorted(set(S0[plane])-set(shared[plane]))
        uncomputedK=sorted(set(plan["K2A_original_11_strip_labels"][plane])
                           -set(shared[plane]))
        d={"S0_excluded_physical_channels":uncomputedS,
           "K2A_not_evaluated_physical_channels":uncomputedK,
           "K2A_excluded_edge_charge_unknown":bool(uncomputedK)}
        for ns in (10,50,700):
            _,qFull=get_100ns_charge(A,ha,S0[plane],ns)
            _,qEx=get_100ns_charge(A,ha,uncomputedS,ns)
            d[str(10*ns)+"ns"]={
                "S0_excluded_abs_strip_charge_fC":qEx,
                "S0_excluded_fraction_of_total_abs_strip_charge":
                   (qEx/qFull if qFull>0 else None),
                "K2A_unevaluated_abs_strip_charge_fC":None}
        excluded[plane]=d
    # Analysis products, NOT a new claimed S0 source: retain absolute names
    # and actual S0 signed currents, crop only in time to model's 7us.
    out_path.mkdir(parents=True)
    for name,h,data in (("S0_raw",ha,A),("K2A",hb,B)):
        pp=out_path/name/"replay";pp.mkdir(parents=True)
        labels=shared["U"]+shared["V"]
        ix=[h.index(label) for label in labels]
        matrix=np.column_stack([data[:700,0],data[:700,ix]])
        np.savetxt(pp/"waveforms.csv",matrix,delimiter=",",
                   header="time_center_ns,"+",".join(labels),comments="")
    cmp=analyze(out_path/"S0_raw",out_path/"K2A")
    full=all(counts[p]==11 for p in ("U","V"))
    result={
        "scope":"real independent original T1 ion times; K2A per-cloud time; exact common physical-strip ROI",
        "source_timing":"ORIGINAL_MICROSCOPIC_ION_BIRTH_TIMES",
        "model_timing":"PER_(PRIMARY,WIRE)_CLOUD_MEAN",
        "temporal_collapse_contribution_separated":False,
        "temporal_collapse_warning":"This is raw S0 versus K2A; measured differences include temporal collapse and K2A spatial/harmonic interpolation. Do not attribute entire error to spatial kernel.",
        "source_S0_waveform":str(a.resolve()),
        "source_K2A_waveform":str(b.resolve()),
        "source_physical_ROI_plan":str(plan_path.resolve()),
        "source_full_ion_domain":sourceDomain,
        "S0_full_11x2_channels":S0,
        "physical_readout_strip_shift":shift,
        "shifted_source_verified_from_original_full_true_ion_export":bool(shift!={"U":0,"V":0}),
        "K2A_computed_physical_channels":Klabels,
        "common_physical_ROI":shared,
        "full_11x2_readout_compared":full,
        "K2A_uncomputed_edge_charge_never_assumed_zero":True,
        "excluded_physical_edges":excluded,
        "common_roi_comparison":cmp
    }
    (out_path/"comparison.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    text=["# First independent S0 versus seven-wire K2A — original ion times",
          "",
          "**Full microscopic ion paths and original ion birth times used.**",
          "K2A uses each cloud's mean birth time: the quoted errors include",
          "both its time-collapse approximation and spatial/harmonic kernel error.",
          "A separate S0_cloud replay is needed to partition these errors.",
          "Weighting LUT and K2A kernel were neither changed nor extrapolated.",
          "",
          f"Exactly **{counts['U']} U + {counts['V']} V** shared absolute physical strips.",
          "**Full 11+11 comparison:** "+("YES" if full else "NO — physical ROI only"),
          "",
          "| Observable | U | V |",
          "|---|---:|---:|"]
    for title,fn in (
       ("Waveform relative L2 (0–7us)",lambda d:d["full_waveform_relative_L2"]),
       ("Signed ΔQ100 [fC]",lambda d:d["charge"]["100"]["difference_sum_fC"]),
       ("Relative ΔQ100 (%)",lambda d:100*d["charge"]["100"]["relative_difference_sum"] if d["charge"]["100"]["relative_difference_sum"] is not None else None),
       ("Signed ΔQ500 [fC]",lambda d:d["charge"]["500"]["difference_sum_fC"]),
       ("Max per-strip |ΔQ100| [fC]",lambda d:d["charge"]["100"]["max_per_strip_difference_fC"]),
       ("Max per-strip 100ns error / largest S0 strip (%)",lambda d:100*d["charge"]["100"]["max_per_strip_difference_over_S0_largest_strip"] if d["charge"]["100"]["max_per_strip_difference_over_S0_largest_strip"] is not None else None),
       ("Centroid difference at 100ns [strips]",lambda d:d["charge"]["100"]["centroid_difference_strips"]),
    ):
        vals=[fn(cmp["planes"][p]) for p in ("U","V")]
        fmt=lambda x:("undefined" if x is None else f"{x:+.7g}")
        text.append("| "+title+" | "+fmt(vals[0])+" | "+fmt(vals[1])+" |")
    text.extend(["",
       "## Leading strips and excluded-channel budget", ""])
    for plane in ("U","V"):
        d=cmp["planes"][plane]["charge"]["100"]
        ex=excluded[plane];f=ex["100ns"]["S0_excluded_fraction_of_total_abs_strip_charge"]
        text.append(f"- **{plane}:** leading physical strip S0 {d['leading_strip_abs_S0']} → K2A {d['leading_strip_abs_candidate']}; "+
                    f"S0 excluded channels {ex['S0_excluded_physical_channels']} "+
                    ("(none)" if not ex["S0_excluded_physical_channels"] else
                     "(100ns abs-strip charge "+(f"{100*f:.6g}%" if f is not None else "undefined")+")")+
                    "; K2A uncomputed physical channels "+repr(ex["K2A_not_evaluated_physical_channels"]))
    if sourceDomain is not None:
        text.extend(["","## Individual-ion Green-grid domain provenance",
            "","Full-ion births outside expanded radial grid: "+
             str(sourceDomain["new_kernel_outside_r_ions"])+
             "; outside expanded wire grid: "+str(sourceDomain["new_kernel_unsupported_wire_ions"])+
             ". Green-vs-S0 full-ion closure is NOT claimed."])
    text.extend(["",
       "**A 7-wire K2A numerical acceptance result is not S0 accuracy across the full physical detector.**",
       "**No VMM3a electronics, hit threshold, induced prompt-electron step or occupancy study is included.**"])
    (out_path/"comparison.md").write_text("\n".join(text)+"\n")
    print("PASS physical-strip raw S0/K2A descriptive comparison; timing collapse NOT isolated")
    print((out_path/"comparison.md").read_text())
    return result

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--plan",required=True,type=Path)
    p.add_argument("--s0-raw",required=True,type=Path)
    p.add_argument("--k2a",required=True,type=Path)
    p.add_argument("--domain",type=Path)
    p.add_argument("--out",required=True,type=Path)
    a=p.parse_args()
    make_comparison(a.plan,a.s0_raw,a.k2a,a.out,a.domain)

if __name__=="__main__":
    try:main()
    except Exception as ex:
        print("K2A-v2b RAW S0 COMPARE ERROR:",str(ex),file=sys.stderr)
        sys.exit(2)
