#!/usr/bin/env python3
"""10k vs 100-muon pilot: exact shared-event provenance and deterministic gate.

The first 100 SHA-ranked crossings are a subset of the 10k selected source,
so their identical per-event RNG seeds mean their primary-LUT outcomes and
K2A signals must be reproducible. No external data, no sealed events and no
physics execution. Read-only. Does not modify either run.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys


def check(cond, reason):
    if not cond:raise RuntimeError(reason)


def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda:f.read(1048576),b""):
            h.update(chunk)
    return h.hexdigest()


def rows(path):
    with path.open(newline="") as f:
        out=list(csv.DictReader(f))
    ids=[r["id"] for r in out]
    check(len(set(ids))==len(ids), "Duplicate IDs in "+str(path))
    return {r["id"]:r for r in out}


def compare(prepared_pilot, prepared_full, mode):
    m0=json.loads((prepared_pilot/"manifest.json").read_text())
    m1=json.loads((prepared_full/"manifest.json").read_text())
    check(m0["events_generated"]==100 and m1["events_generated"]==10000,
          "Wrong pilot/full census")
    for key in ("source_sha256","lut_json_sha256","lut_npz_sha256",
                "ionization_npz_sha256","seed","draw","geometry","source_channel"):
        check(m0[key]==m1[key], "Different baseline setup: "+key)
    pilot=rows(prepared_pilot/"events.csv")
    full=rows(prepared_full/"events.csv")
    check(len(pilot)==100 and len(full)==10000, "Row count mismatch")
    check(set(pilot).issubset(full),"Pilot events not subset of 10k campaign")
    for eid,r in pilot.items():
        check(full[eid]==r,"Changed pilot row in full campaign: "+eid)
        f0=prepared_pilot/"moments"/(eid+".moments.csv")
        f1=prepared_full/"moments"/(eid+".moments.csv")
        check(f0.is_file() and f1.is_file(),"Missing moment file: "+eid)
        check(sha(f0)==sha(f1),"Nonidentical same-seed primary moments: "+eid)
    print("PASS shared 100 event rows and all moment SHA hashes in full 10k")

    if mode=="batch":
        a=rows(prepared_pilot/"batch.csv")
        b=rows(prepared_full/"batch.csv")
        check(set(a)==set(pilot) and set(b)==set(full),
              "K2A batch event coverage mismatch")
        cols=("source","station","edep_eV","n_primaries","n_clouds",
              "Q_avalanche_fC","Q_U_ion_100ns_fC","Q_V_ion_100ns_fC",
              "Q_UV_ion_100ns_fC","k2a_usable","k2a_status","blocked_charge_fC")
        for eid,r in a.items():
            for col in cols:
                if col in ("Q_avalanche_fC","Q_U_ion_100ns_fC","Q_V_ion_100ns_fC",
                           "Q_UV_ion_100ns_fC","blocked_charge_fC"):
                    u,v=float(r[col]),float(b[eid][col])
                    check(abs(u-v)<=max(1e-10,1e-10*max(abs(u),abs(v))),
                          "Different same-event 100 ns K2A charge: "+eid+" "+col)
                else:
                    check(r[col]==b[eid][col],
                          "Different same-event K2A status/census: "+eid+" "+col)
        print("PASS 100/100 shared events: batch K2A Q100, status and cloud census")


if __name__=="__main__":
    try:
        p=argparse.ArgumentParser(description=__doc__)
        p.add_argument("--pilot",type=Path,required=True)
        p.add_argument("--full",type=Path,required=True)
        p.add_argument("--stage",choices=("prepared","batch"),required=True)
        a=p.parse_args()
        compare(a.pilot,a.full,a.stage)
    except Exception as exc:
        print("FAST10K REPRO GATE ERROR:",exc,file=sys.stderr)
        sys.exit(2)
