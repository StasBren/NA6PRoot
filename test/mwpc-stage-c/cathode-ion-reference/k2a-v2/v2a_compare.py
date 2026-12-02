#!/usr/bin/env python3
"""Compare v1 and K2A-v2a proposals without approving experimental signals.

Read-only on the two 977-slot replay CSVs. Writes a NEW report folder.
No sealed events, no kernel edits, no full waveform "physics validation".
"""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import math
import sys

def require(x,s):
    if not x: raise RuntimeError(s)

def digest(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda:f.read(1048576),b""):h.update(b)
    return h.hexdigest()

def load(path):
    with path.open(newline="") as f: raw=list(csv.DictReader(f))
    d={r["event"]:r for r in raw}
    require(len(raw)==977 and len(d)==977, "wrong 977 nonsealed MIP census: "+str(path))
    require(all(k.startswith("muon_") and k[5:].isdigit() for k in d),
            "bad event ID")
    return d

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--exact",type=Path,required=True)
    p.add_argument("--proposal",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--max-UV-bound-fC",type=float,default=0.01)
    p.add_argument("--max-invalid-fraction",type=float,default=1e-5)
    a=p.parse_args()
    require(not a.out.exists(),"refusing to overwrite report: "+str(a.out))
    E=load(a.exact);P=load(a.proposal)
    require(set(E)==set(P),"exact/proposal changed event IDs")
    allowed=("EXACT_V1","EXPERIMENTAL_RADIUS_NOT_VALIDATED",
             "BLOCKED_CHARGE_BUDGET","BLOCKED_OTHER_DOMAIN",
             "BLOCKED_SHIFT_CHANGED","BLOCKED_NO_RETAINED",
             "BLOCKED_EVAL_FAILURE","BLOCKED_POLICY_OFF")
    counts=Counter()
    rows=[]
    for key in sorted(E):
        e,p=E[key],P[key]
        require(e["decision"] in allowed and p["decision"] in allowed,
                key+" unexpected decision")
        for field in ("reference_usable","reference_status",
                      "original_150ns_status","n_clouds","Q_birth_fC"):
            require(e[field]==p[field],key+" v1 provenance changed: "+field)
        wasgood=e["reference_usable"]=="true"
        if wasgood:
            require(e["decision"]==p["decision"]=="EXACT_V1",
                    key+" v1 accepted event no longer exact")
            for charge in ("Q_U_ion_100ns_fC","Q_V_ion_100ns_fC","Q_UV_ion_100ns_fC"):
                require(e[charge]==p[charge],key+" exact v1 charge changed "+charge)
        else:
            require(e["decision"]=="BLOCKED_POLICY_OFF",
                    key+" original block not correctly preserved")
            require(p["decision"]!="EXACT_V1",
                    key+" original block improperly relabeled exact")
        if p["decision"]=="EXPERIMENTAL_RADIUS_NOT_VALIDATED":
            require(not wasgood, "proposal on already accepted event")
            require(p["PROPOSAL_ONLY_NOT_VALIDATED"]=="true"
                    and p["validated_v1_signal"]=="false"
                    and p["has_signal"]=="true",key+" lost proposal warning")
            require("WIRE_NOT_IN_KERNEL" not in p["original_150ns_status"],
                    key+" attempted to rescue unsupported wire")
            require(float(p["fraction_missing"])<=a.max_invalid_fraction and
                    float(p["conservative_UV_integrated_charge_bound_fC"])<=a.max_UV_bound_fC,
                    key+" violated conservative charge budgets")
            require(int(p["changed_shifts_if_recomputed"])==0,
                    key+" omitted cloud changed original readout shift")
        counts[p["decision"]]+=1
        if not wasgood:
            rows.append({
                "event":key,"reference_status":p["reference_status"],
                "decision":p["decision"],"Q_birth_fC":float(p["Q_birth_fC"]),
                "Q_missing_fC":float(p["Q_missing_fC"]),
                "fraction_missing":float(p["fraction_missing"]),
                "conditional_UV_integrated_charge_bound_fC":
                    float(p["conservative_UV_integrated_charge_bound_fC"]),
                "candidate_UV_ion_100ns_fC":
                    float(p["Q_UV_ion_100ns_fC"])
                    if p["PROPOSAL_ONLY_NOT_VALIDATED"]=="true" else None
            })
    require(counts["EXACT_V1"]==929,"original accepted sample changed")
    require(sum(counts.values())==977,"incomplete census")
    a.out.mkdir(parents=True)
    report={
        "scope":"K2A-v2a RESEARCH ONLY; no detector readout model approval",
        "original_977":977,"v1_exact_usable":929,"v1_blocked":48,
        "decisions":dict(counts),
        "experimental_radius_proposals_NOT_VALIDATED":
            counts["EXPERIMENTAL_RADIUS_NOT_VALIDATED"],
        "still_rejected_in_proposal":
            48-counts["EXPERIMENTAL_RADIUS_NOT_VALIDATED"],
        "study_budget": {"max_invalid_fraction":a.max_invalid_fraction,
                         "max_two_plane_integrated_Q_bound_fC":a.max_UV_bound_fC},
        "exact_sha256":digest(a.exact),
        "proposal_sha256":digest(a.proposal),
        "critical_note":"This proposal CANNOT establish exact S0 per-strip response, current shape, "
            "pulse timing or hit efficiency for out-of-grid radius clouds. "
            "Do not replace production K2A before independent S0/extended-r kernel validation."}
    (a.out/"summary.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    with (a.out/"blocked_event_census.csv").open("w",newline="") as f:
        wr=csv.DictWriter(f,fieldnames=list(rows[0]))
        wr.writeheader();wr.writerows(rows)
    lines=[
        "# K2A-v2a radius-only research proposal — NOT PHYSICS VALIDATED",
        "",
        "**Baseline 977 nonsealed muons; 929 bit-identical original K2A accepted signals.**",
        "",
        "| Decision | Number of muons |",
        "|---|---:|",
    ]
    for k,v in sorted(counts.items()):
        lines.append(f"| {k} | {v} |")
    lines.extend([
        "",
        "The new 'experimental' signals are NOT validated S0/physical detector signals.",
        "They represent a conditional, bounded omission of tiny out-of-radius positive-ion clouds.",
        "No unsupported-wire cloud is ever allowed to be omitted or rescued.",
        "For proposed events, original full-primary U/V strip shifts are preserved; changed shifts block the proposal.",
        "",
        f"Study budget: missing Q/Qbirth <= {a.max_invalid_fraction:g}; "
        f"conditional U+V integrated charge bound <= {a.max_UV_bound_fC:g} fC.",
        "",
        "**Next mandatory physics gate:** compare original and extended-radius S0/reference waveforms on",
        "the actual out-of-domain clouds, including individual-strip 0–100ns charge, centroid",
        "and electronics threshold/timing. Until then keep production coverage at 929/977.",
    ])
    (a.out/"summary.md").write_text("\n".join(lines)+"\n")
    print("PASS K2A-v2a exact/proposal census:",dict(counts))
    print("STILL UNVALIDATED; do not claim events physically recovered.")
    print("REPORT",a.out/"summary.md")

if __name__=="__main__":
    try:main()
    except Exception as exc:
        print("K2A-V2A COMPARE ERROR:",exc,file=sys.stderr)
        sys.exit(2)
