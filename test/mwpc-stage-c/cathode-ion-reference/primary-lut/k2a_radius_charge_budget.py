#!/usr/bin/env python3
"""Diagnostic only: absolute signal-charge bound for radius-only K2A rejections.

Reads the prior 977-event read-only audit. It does NOT change any kernel,
recover any event, clip any radius or validate a 100 ns waveform.

Conservative physical bound used: for a positive-ion cloud of birth charge q,
the absolute induced charge over a time interval on *one complete electrode
collection* cannot exceed q if relevant weighting potentials remain in [0,1].
Summing U and V gives a worst-case 2*q, before any restrictions on actual
signal polarity, electronics shaping or peak current.
This is a charge-amplitude budget, NOT a valid bound on peak current,
leading-strip time, specific-strip relative error, or threshold crossing.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import sys


def load(path):
    with path.open(newline="") as f:
        rows=list(csv.DictReader(f))
    if not rows: raise RuntimeError("Empty "+str(path))
    return rows


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--audit",type=Path,required=True,
                    help="Existing read-only k2a_domain_audit_v1 folder")
    ap.add_argument("--out",type=Path,required=True)
    ap.add_argument("--max-bound-UV-fC",type=float,default=.01)
    ap.add_argument("--max-charge-fraction",type=float,default=1e-5)
    args=ap.parse_args()
    if args.out.exists():raise RuntimeError("Output exists; refusing overwrite")
    if not all(math.isfinite(x) and x>0 for x in
               (args.max_bound_UV_fC,args.max_charge_fraction)):
        raise RuntimeError("Positive finite study budgets required")
    original=json.loads((args.audit/"audit.json").read_text())
    ev=load(args.audit/"events.csv")
    bad=load(args.audit/"outside_clouds.csv")
    if len(ev)!=original["n_events"] or len(bad)!=original["invalid_wire_radius_clouds"]:
        raise RuntimeError("Existing audit census mismatch")
    flagged={}
    for c in bad:
        flagged.setdefault(c["event"],[]).append(c)
    outrows=[]
    for r in ev:
        if r["k2a_usable"]=="True":continue
        if r["k2a_usable"]=="true":continue
        eid=r["event"]
        clouds=flagged.get(eid,[])
        if not clouds:raise RuntimeError("Blocked event without invalid cloud rows "+eid)
        total=float(r["Q_event_fC"])
        if total<=0:raise RuntimeError("Nonpositive total avalanche charge in "+eid)
        radius=[c for c in clouds if "R_EFF_ABOVE_GRID" in c["reason"] or
                "R_EFF_BELOW_GRID" in c["reason"]]
        unsupported=[c for c in clouds if "WIRE_NOT_IN_KERNEL" in c["reason"]]
        q_bad=float(r["Q_outside_wire_radius_fC"])
        q_sum=sum(float(c["charge_fC"]) for c in clouds)
        if abs(q_bad-q_sum)>max(1e-8,1e-8*total):
            raise RuntimeError("Blocked-cloud charge mismatch "+eid)
        radius_only=bool(radius) and not unsupported and all(
            c["reason"] in ("R_EFF_ABOVE_GRID","R_EFF_BELOW_GRID") for c in clouds)
        uv_bound_fC=2.*q_bad
        frac=q_bad/total
        candidate=(radius_only and uv_bound_fC <= args.max_bound_UV_fC
                   and frac <= args.max_charge_fraction)
        outrows.append({"event":eid,"status":r["status"],"Q_event_fC":total,
                         "Q_invalid_fC":q_bad,"Q_invalid_over_event":frac,
                         "conservative_abs_UV_charge_bound_fC":uv_bound_fC,
                         "n_radius_clouds":len(radius),"n_unsupported_wire_clouds":len(unsupported),
                         "radius_only":radius_only,"budget_candidate":candidate})
    if len(outrows)!=original["blocked"]:
        raise RuntimeError("Block count mismatch")
    eligible=[r for r in outrows if r["budget_candidate"]]
    out=args.out
    out.mkdir(parents=True)
    with (out/"blocked_budget.csv").open("w",newline="") as f:
        wr=csv.DictWriter(f,fieldnames=list(outrows[0]))
        wr.writeheader()
        wr.writerows(outrows)
    diag={"scope":"numerical feasibility ONLY; no physics model modification or recovery",
          "audit":str(args.audit.resolve()),"blocked_events":len(outrows),
          "radius_only":sum(r["radius_only"] for r in outrows),
          "multiwire_or_other":sum(not r["radius_only"] for r in outrows),
          "study_max_abs_UV_charge_bound_fC":args.max_bound_UV_fC,
          "study_max_invalid_charge_fraction":args.max_charge_fraction,
          "charge_bound_candidates":len(eligible),
          "max_candidate_UV_charge_bound_fC":max(
              (r["conservative_abs_UV_charge_bound_fC"] for r in eligible),default=None),
          "note":"2q is a conservative bound for cumulative total-electrode ion charge "
                 "under ideal weighting-potential assumptions; NOT for electronics shaping, "
                 "individual-strip relative response, instantaneous current or hit efficiency. "
                 "Requires S0/extended-kernel verification before any new event can be accepted."}
    (out/"budget.json").write_text(json.dumps(diag,indent=2,allow_nan=False)+"\n")
    lines=[
        "# K2A-v2a preliminary invalid-radius charge budget",
        "",
        f"Blocked events: {len(outrows)}, radius-only: {diag['radius_only']}, multiwire/other: {diag['multiwire_or_other']}.",
        f"Study budget: 2 Q_invalid <= {args.max_bound_UV_fC:g} fC and Q_invalid/Q_event <= {args.max_charge_fraction:g}.",
        f"Radius-only candidates meeting both numerical budgets: **{len(eligible)}**.",
        "",
        "**This is not a valid response correction and does not recover these events.**",
        "A conservative total-ion-induced-charge bound does not constrain waveform slopes,",
        "individual-strip relative errors, shaped peak voltages, threshold timing or edge fields.",
        "Versioned S0/extended-radius evaluation and prespecified waveform acceptance limits are required.",
    ]
    (out/"budget.md").write_text("\n".join(lines)+"\n")
    print("PASS read-only radius-charge budget:",len(outrows),"blocked events;",
          len(eligible),"numerical candidates (NOT recovered)")
    print("REPORT:",out/"budget.md")


if __name__=="__main__":
    try:main()
    except Exception as e:
        print("K2A RADIUS CHARGE BUDGET ERROR:",e,file=sys.stderr)
        sys.exit(2)
