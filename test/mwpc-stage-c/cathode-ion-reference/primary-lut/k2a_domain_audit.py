#!/usr/bin/env python3
"""Read-only K2A coverage audit, before proposing ANY expanded-domain physics.

Only nonsealed muon ids enumerated in existing mip_events.csv are opened.
This is NOT a K2A fix: it identifies numerical domain misses and the
charge/positions of affected microscopic clouds to design a v2 evaluator.
No editing, clipping, extrapolating, dropping or opening sealed events.
"""
import argparse
from collections import Counter,defaultdict
import csv
import json
import math
from pathlib import Path
import statistics
import sys

def req(x,msg):
    if not x:raise RuntimeError(msg)

def num(x):
    v=float(x)
    req(math.isfinite(v),"nonfinite numeric field")
    return v

def summary(xs):
    if not xs:return None
    a=sorted(xs)
    return {"n":len(a),"mean":statistics.fmean(a),
            "rms":math.sqrt(statistics.fmean((v-statistics.fmean(a))**2 for v in a)),
            "max":a[-1],"p90":a[min(len(a)-1,int(.90*(len(a)-1)))],
            "p99":a[min(len(a)-1,int(.99*(len(a)-1)))]}

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mip-events",required=True,type=Path)
    ap.add_argument("--extract",required=True,type=Path)
    ap.add_argument("--kernel-dir",required=True,type=Path)
    ap.add_argument("--out",required=True,type=Path)
    a=ap.parse_args()
    req(not a.out.exists(),"Refusing existing audit output: "+str(a.out))
    with a.mip_events.open(newline="") as f:
        rd=csv.DictReader(f)
        req({"event","ion_charge_fC","k2a_usable","k2a_status"}.issubset(rd.fieldnames or []),
            "MIP events header mismatch")
        events=list(rd)
    kernel=json.loads((a.kernel_dir/"kernel.json").read_text())
    axes=kernel["green_axes"]
    valid_wires={int(x) for x in axes["wires"]}
    rlo,rhi=float(axes["r_um"][0]),float(axes["r_um"][-1])
    req(len(events)>0 and len({r["event"] for r in events})==len(events),
        "Empty or duplicate MIP slots")
    rows=[];bad=[];causes=Counter();totals=Counter();multiplicity=[];angles=[]
    cand_threshold=(1e-6,1e-5,1e-4,1e-3,1e-2)
    candidate={p:0 for p in cand_threshold}
    for m in events:
        eid=m["event"]
        req(eid.startswith("muon_") and eid[5:].isdigit(),
            "Unexpected slot (refusing to read any archive data): "+eid)
        file=a.extract/f"{eid}.moments.csv"
        req(file.is_file(),"Missing previously extracted nonsealed moments "+str(file))
        with file.open(newline="") as f:
            cr=list(csv.DictReader(f))
        q_event=sum(num(r["N_fC"]) for r in cr)
        q_ref=num(m["ion_charge_fC"])
        req(abs(q_event-q_ref)<=max(1e-6,1e-8*abs(q_ref)),
            eid+" charge census differs from unchanged MIP summary")
        invalid=[]
        wire_hits=set()
        blocked_q=0.
        for r in cr:
            wire=int(r["wire"]);wire_hits.add(wire)
            radius=num(r["r_eff_um"])
            q=num(r["N_fC"])
            reasons=[]
            if wire not in valid_wires: reasons.append("WIRE_NOT_IN_KERNEL")
            if radius<rlo:reasons.append("R_EFF_BELOW_GRID")
            if radius>rhi:reasons.append("R_EFF_ABOVE_GRID")
            if reasons:
                blocked_q+=q
                for reason in reasons:causes[reason]+=1
                invalid.append({"primary":int(r["primary"]),"wire":wire,
                                "r_eff_um":radius,"charge_fC":q,
                                "reason":"|".join(reasons),
                                "fraction_of_event_charge":q/q_event if q_event>0 else None})
        mismatch=bool(invalid) and str(m["k2a_usable"]).lower()=="true"
        req(not mismatch,eid+": moments out of documented domain but evaluator marked usable")
        angle=None
        meta=a.extract/f"{eid}.event.json"
        if meta.exists():
            ev=json.loads(meta.read_text())
            angle=ev.get("theta_u_deg")
        if angle is not None:
            angle=num(angle)
            angles.append(angle)
        ok=str(m["k2a_usable"]).lower()=="true"
        if not ok:
            totals["blocked_events"]+=1
            totals["total_blocked_Q_fC"]+=q_event
        else:totals["usable_events"]+=1
        totals["total_Q_fC"]+=q_event
        totals["total_clouds"]+=len(cr)
        totals["total_outside_wire_radius_clouds"]+=len(invalid)
        frac=blocked_q/q_event if q_event>0 else 0.
        if not ok:
            for p in cand_threshold:
                if frac<=p and invalid:candidate[p]+=1
        if invalid:
            for r in invalid:
                bad.append({"event":eid,"status":m["k2a_status"],
                            "Q_event_fC":q_event,**r})
        rows.append({"event":eid,"k2a_usable":ok,"status":m["k2a_status"],
                     "Q_event_fC":q_event,"n_clouds":len(cr),
                     "n_wires_hit":len(wire_hits),"n_outside_wire_radius":len(invalid),
                     "Q_outside_wire_radius_fC":blocked_q,
                     "fraction_outside_wire_radius":frac,
                     "theta_u_deg":angle})
        multiplicity.append(len(cr))
    req(len(rows)==len(events),"Census mismatch")
    a.out.mkdir(parents=True)
    with (a.out/"events.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    if bad:
        with (a.out/"outside_clouds.csv").open("w",newline="") as f:
            w=csv.DictWriter(f,fieldnames=bad[0]);w.writeheader();w.writerows(bad)
    blocked=[r for r in rows if not r["k2a_usable"]]
    accepted=[r for r in rows if r["k2a_usable"]]
    diag={"scope":"READ ONLY: existing nonsealed source moments and frozen MIP summaries",
          "model":"current K2A kernel domain; no waveform values extrapolated",
          "n_events":len(rows),"usable":len(accepted),"blocked":len(blocked),
          "kernel":str(a.kernel_dir),"wires":sorted(valid_wires),
          "radius_grid_um":[rlo,rhi],"blocking_status_counts":dict(Counter(r["status"] for r in blocked)),
          "invalid_wire_radius_clouds":len(bad),
          "cloud_status_reasons":dict(causes),"total_event_charge_fC":totals["total_Q_fC"],
          "blocked_event_charge_fC":totals["total_blocked_Q_fC"],
          "mean_Q_event_usable":summary([r["Q_event_fC"] for r in accepted]),
          "mean_Q_event_blocked":summary([r["Q_event_fC"] for r in blocked]),
          "clouds_per_event":summary(multiplicity),
          "blocked_event_bad_charge_fraction":summary([r["fraction_outside_wire_radius"] for r in blocked]),
          "potential_tiny_cloud_candidates_NOT_VALIDATED":{
              str(k):int(v) for k,v in candidate.items()},
          "NOTE":"A tiny invalid Q is not proof it is safe to drop: any new v2 policy needs unchanged shifted strip labels, waveform and 100ns charge parity versus S0 on nonsealed events. Other domain failures (D grid, input blocked) are not reconstructed by this report."}
    (a.out/"audit.json").write_text(json.dumps(diag,indent=2,allow_nan=False)+"\n")
    report=[
        "# K2A numerical-domain audit (unchanged microscopic moments)",
        f"Events: {len(rows)}; usable: {len(accepted)}; blocked: {len(blocked)}.",
        f"Available wire indices: {sorted(valid_wires)}; r_eff grid: [{rlo:g},{rhi:g}] µm.",
        f"Invalid cloud rows (wire or radial domain): {len(bad)}; reasons: {dict(causes)}.",
        f"Mean event ion charge: accepted {diag['mean_Q_event_usable']['mean']:.3f} fC, blocked {diag['mean_Q_event_blocked']['mean']:.3f} fC.",
        f"Blocked statuses: {diag['blocking_status_counts']}",
        "### Candidate negligible-charge fractions (NOT a drop rule)",
    ]
    report.extend(f"- outside-wire/radius Q_event_fraction <= {p:g}: {candidate[p]} blocked events"
                  for p in cand_threshold)
    report.extend([
        "No automatic clipping, interpolation, event recovery or relaxation was performed.",
        "A future physical boundary/stereo/wire-v2 model requires direct S0 parity, both charge and timing.",
        "The current kernel can superpose many clouds if every cloud is inside its validated lookup domain.",
        "## Representative largest invalid clouds",
    ])
    for r in sorted(bad,key=lambda z:z["charge_fC"],reverse=True)[:12]:
        report.append(f"- {r['event']}: {r['reason']}, wire={r['wire']}, r_eff={r['r_eff_um']:.3g} um, Q={r['charge_fC']:.6g} fC")
    (a.out/"audit.md").write_text("\n\n".join(report)+"\n")
    print("PASS read-only K2A domain audit:",len(rows),"events,",len(blocked),"blocked")
    print("INVALID cloud reasons",dict(causes))
    print("REPORT",a.out/"audit.md")

if __name__=="__main__":
    try:main()
    except Exception as exc:
        print("K2A AUDIT ERROR:",exc,file=sys.stderr)
        sys.exit(2)
