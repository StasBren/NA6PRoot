#!/usr/bin/env python3
"""S0-vs-K2A independent target comparison on EXACT shared physical strips.

S0 11-strip frame is intentionally recentered to satisfy the finite ±12mm
frozen weighting LUT phase range. K2A kernel retains ORIGINAL physical strip
labels (because its precomputed D axis is frozen). Consequently the U windows
may overlap on only 9/11 strips. Explicitly compare ONLY that precisely
identified physical ROI and quantify excluded S0-only / K2A-only edge signals.
Never equate ROI agreement with full 11-strip detector validation.
"""
import argparse
import json
from pathlib import Path
import sys
import numpy as np
from v2b_waveform_compare import analyze, wave


def require(ok,msg):
    if not ok:raise RuntimeError(msg)


def physical_columns(header,labels):
    require(set(labels)<=set(header[1:]),"Required physical strip not present")
    return np.asarray([header.index(x) for x in labels],dtype=int)


def channel_q(A,header,labels,ns):
    if not labels:return 0.,0.
    col=physical_columns(header,labels)
    q=np.sum(A[:ns,col],axis=0)*10.
    return float(q.sum()),float(np.abs(q).sum())


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--plan",required=True,type=Path)
    ap.add_argument("--s0-raw",required=True,type=Path)
    ap.add_argument("--s0-cloud",required=True,type=Path)
    ap.add_argument("--k2a",required=True,type=Path)
    ap.add_argument("--out",required=True,type=Path)
    a=ap.parse_args()
    require(not a.out.exists(),"Refusing overwrite "+str(a.out))
    p=json.loads(a.plan.read_text())
    require(p["status"].startswith("S0_REFERENCE_FRAME_SAFE;"),
            "Unapproved source phase/frame")
    rpath=a.s0_raw/"replay/waveforms.csv"
    cpath=a.s0_cloud/"replay/waveforms.csv"
    kpath=a.k2a/"replay/waveforms.csv"
    rh,R=wave(rpath);ch,C=wave(cpath);kh,K=wave(kpath)
    require(rh==ch and R.shape==C.shape and
            np.array_equal(R[:,0],C[:,0]),
            "Raw S0 and same physical-path cloud-time S0 have mismatched strips or times")
    require(len(R)>=700 and len(K)==700 and
            np.allclose(R[:700,0],K[:,0],rtol=0,atol=1e-10),
            "S0 and K2A full model 0-7000ns numerical time grids differ")
    expectedS0=p["S0_physical_11_strip_labels"]
    expectedK=p["K2A_evaluated_roi_labels"]
    originalK=p["K2A_original_11_strip_labels"]
    require(len(expectedK["U"])==len(expectedK["V"])>=7 and all(
        len(expectedK[side])==p["shared_roi_counts"][side] for side in ("U","V")),
        "S0/K2A common physical ROI must be equal-width and at least seven strips")
    for side in ("U","V"):
        source=[s for s in ch[1:] if s.startswith(side+"_")]
        model=[s for s in kh[1:] if s.startswith(side+"_")]
        require(source==expectedS0[side],
                "S0 output physical channel identity differs from audited recentered source")
        require(model==expectedK[side],
                "K2A output physical channel identity differs from planned supported D-axis ROI")
        shared=p["shared_roi_labels"][side]
        require(set(source)&set(model)==set(shared),
                "S0 and K2A actual physical strip union/intersection changed")
        require(len(shared)>=7,"Too few common strips to validate waveform")
    labels=[*p["shared_roi_labels"]["U"],*p["shared_roi_labels"]["V"]]
    ndt=min(len(C),len(K))
    require(ndt==700,"Not exactly the K2A 7us model window")

    result={"scope":"S0 vs K2A common absolute physical strip ROI ONLY, 0-7us",
            "source_plan":str(a.plan.resolve()),
            "source_S0_raw":str(rpath.resolve()),
            "source_S0_cloud":str(cpath.resolve()),
            "source_K2A":str(kpath.resolve()),
            "full_S0_strips":expectedS0,
            "evaluated_K2A_strips":expectedK,
            "nominal_original_K2A_strips":originalK,
            "common_physical_ROI":p["shared_roi_labels"],
            "S0_and_K2A_edge_channels_differ":True,
            "ROI_scope_not_full_readout":True,
            "excluded_edge_charge":{}}
    for side in ("U","V"):
        uniqueS=sorted(set(expectedS0[side])-set(p["shared_roi_labels"][side]))
        uniqueK=sorted(set(originalK[side])-set(p["shared_roi_labels"][side]))
        d={"S0_not_compared_channel_names":uniqueS,
           "K2A_not_evaluated_physical_channel_names":uniqueK,
           "K2A_unevaluated_edge_charge_is_unknown":True}
        for ns in (10,50,700):
            _,fullS=channel_q(C,ch,expectedS0[side],ns)
            _,edgeS=channel_q(C,ch,uniqueS,ns)
            d[str(10*ns)+"ns"]={
                "S0_excluded_edge_abs_charge_fC":edgeS,
                "S0_excluded_edge_fraction_of_S0_abs_channel_charge":
                     edgeS/fullS if fullS>0 else None,
                "K2A_excluded_edge_abs_charge_fC":None,
                "K2A_excluded_edge_fraction":None,
                "EXPLICITLY_NOT_COMPARED":"K2A outside selected D-supported ROI was NOT COMPUTED"}
        result["excluded_edge_charge"][side]=d
    a.out.mkdir(parents=True)
    # Cropped waveforms are NEW analysis products only; original S0/K2A
    # waveform files remain completely unchanged. Preserve exact absolute
    # physical strip labels; no time shifting or zero padding.
    for name,header,data in (("S0_cloud",ch,C),
                              ("K2A",kh,K)):
        out=a.out/name/"replay";out.mkdir(parents=True)
        indices=physical_columns(header,labels)
        matrix=np.column_stack((data[:ndt,0],data[:ndt,indices]))
        np.savetxt(out/"waveforms.csv",matrix,delimiter=",",
                   header="time_center_ns,"+",".join(labels),comments="")
    result["common_roi_comparison"]=analyze(a.out/"S0_cloud",a.out/"K2A")
    result["raw_S0_vs_cloud_time_S0"]=analyze(a.s0_raw,a.s0_cloud)
    (a.out/"comparison.json").write_text(
        json.dumps(result,indent=2,allow_nan=False)+"\n")
    lines=["# Independent S0 2100V versus seven-wire K2A on EXACT physical-strip ROI",
           "",
           "**This is NOT full readout closure.** The frozen ±12mm phase LUT",
           "requires a safe recentered S0 11-strip window. Frozen K2A D",
           "interpolation is unavailable on certain original edge channels.",
           "Only its verified common physical ROI is evaluated: 700 bins (0–7000ns).",
           "No channel is renamed, extrapolated, interpolated or replaced by zero.",
           "",
           "| Plane | Shared strips | L2 on shared 7us | ΔQ100 (fC) | rel ΔQ100 | ΔQ500 (fC) |",
           "|---|---|---:|---:|---:|---:|"]
    for side in ("U","V"):
        x=result["common_roi_comparison"]["planes"][side]
        q=x["charge"]["100"];q5=x["charge"]["500"]
        r=q["relative_difference_sum"]
        lines.append("| "+side+" | "+str(len(p["shared_roi_labels"][side]))+"/11 | "+
                     f"{x['full_waveform_relative_L2']:.6g} | "+
                     f"{q['difference_sum_fC']:+.7g} | "+
                     ("undefined" if r is None else f"{100*r:+.5g}%")+" | "+
                     f"{q5['difference_sum_fC']:+.7g} |")
    lines+=["","## Physical strip signals excluded from the ROI (absolute 100ns charge)",
            "",
            "| Plane | Excluded S0 physical channels | S0 excluded 100ns charge fraction | K2A unevaluated physical channels | K2A excluded charge |",
            "|---|---|---:|---|---|"]
    for side in ("U","V"):
        x=result["excluded_edge_charge"][side]
        z=x["100ns"]
        frac=z["S0_excluded_edge_fraction_of_S0_abs_channel_charge"]
        lines.append("| "+side+" | "+repr(x["S0_not_compared_channel_names"])+
                     " | "+("undefined" if frac is None else f"{100*frac:.6g}%")+
                     " | "+repr(x["K2A_not_evaluated_physical_channel_names"])+
                     " | **not calculated (outside supported ROI)** |")
    lines+=["","## Independent raw-ion timing versus cloud-time S0",
            "","This difference measures the timing approximation, not the K2A spatial interpolation."]
    for side in ("U","V"):
        x=result["raw_S0_vs_cloud_time_S0"]["planes"][side]
        lines.append("- "+side+": whole original 100us raw-vs-cloud-time waveform L2 "+
                     f"{x['full_waveform_relative_L2']:.6g}")
    lines+=["","**No detector hit-efficiency or VMM3a electronics simulation has been performed.**",
            "Even excellent ROI accuracy cannot establish full 11-strip closure if the excluded edge",
            "channels carry significant signal; that must be investigated independently.",
            "K2A excluded-edge charge is UNKNOWN and cannot be inferred to be zero."]
    (a.out/"comparison.md").write_text("\n".join(lines)+"\n")
    print("PASS ROI-only source-true K2A/S0 diagnostic, separate edge fractions and S0 timing ablation")
    print((a.out/"comparison.md").read_text())


if __name__=="__main__":
    try:main()
    except Exception as err:
        print("K2A-v2b S0 ROI COMPARISON ERROR:",err,file=sys.stderr)
        sys.exit(2)
