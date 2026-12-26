#!/usr/bin/env python3
"""Per-crossing anode sharing for ALL species of the existing mixed bank (read-only; no new simulation).

Inputs (existing, unchanged):
  BANK/crossings.csv                      Geant4 entry/exit points per gas crossing (93,158 rows)
  RESP/crossing_ledger.csv                status, pdg, momentum, n_primaries, birth_fC per crossing
  RESP/moments/<id>.moments.csv           one row per avalanche cloud: wire, N_fC (LUT2 draw used by K2A)
Output (new directory, refuses to overwrite):
  OUT/anodes.csv   id, pdg, status, station, momentum_GeV, path_mm, theta_u_deg, theta_w_deg, n_primaries, n_clouds,
                   Q_aval_fC, Q_wire1_fC >= Q_wire2_fC >= Q_wire3_fC (wires sorted by charge), n_wires_any, n_wires_5pct
  OUT/summary.json counts, input hashes, consistency checks

  python3 mixed_species_anodes.py --bank $R/mixed_crossings_100000_v1 --resp $R/mixed_fast_crossings_100000_v1 --out NEW_DIR
  python3 mixed_species_anodes.py selftest

theta_u = atan(du/dv) (tilt across the wires), theta_w = atan(dw/dv) (along the wires), from the Geant4 entry/exit
points, as for the muon studies. Q_aval = sum of the cloud charges, checked against the ledger's birth_fC.
"""
import argparse, csv, hashlib, json, math, sys, tempfile
from pathlib import Path

KEY = ("event", "hit_index", "track_id", "det_id", "station", "pdg")
WITH_MOMENTS = ("K2A_COMPUTED", "K2A_BLOCKED_DOMAIN")


def die(m):
    sys.exit("MIXED-SPECIES-ANODES FAILED: " + m)


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def wires(path):
    q = {}
    with open(path) as f:
        r = csv.DictReader(f)
        if not {"wire", "N_fC"} <= set(r.fieldnames or ()):
            die(f"{path}: no wire/N_fC columns")
        n = 0
        for row in r:
            k = int(row["wire"]); q[k] = q.get(k, 0.0) + float(row["N_fC"]); n += 1
    return q, n


def run(bank, resp, out):
    out = Path(out)
    if out.exists():
        die(f"{out} exists; refusing to overwrite")
    nat_p, led_p = Path(bank) / "crossings.csv", Path(resp) / "crossing_ledger.csv"
    nat = list(csv.DictReader(open(nat_p))); led = list(csv.DictReader(open(led_p)))
    if len(nat) != len(led):
        die(f"crossings {len(nat)} vs ledger {len(led)}")
    rows, counts, bad = [], {}, 0
    for i, (n, l) in enumerate(zip(nat, led)):
        if any(int(float(n[k])) != int(float(l[k])) for k in KEY) or l["id"] != f"crossing_{i:08d}":
            die(f"row {i}: crossing/ledger identity differs")
        st = l["status"]; counts[st] = counts.get(st, 0) + 1
        if st not in WITH_MOMENTS:
            continue
        mp = Path(resp) / "moments" / (l["id"] + ".moments.csv")
        if not mp.exists():
            die(f"missing {mp}")
        q, nc = wires(mp)
        tot = sum(q.values())
        if not math.isclose(tot, float(l["birth_fC"]), rel_tol=1e-9, abs_tol=1e-6) or nc != int(l["n_clouds"]):
            bad += 1
            continue
        s = sorted(q.values(), reverse=True) + [0.0, 0.0, 0.0]
        dv = float(n["v_out_mm"]) - float(n["v_in_mm"])
        du = float(n["u_out_mm"]) - float(n["u_in_mm"]); dw = float(n["w_out_mm"]) - float(n["w_in_mm"])
        rows.append(dict(id=l["id"], pdg=l["pdg"], status=st, station=l["station"], momentum_GeV=l["momentum_GeV"],
                         path_mm=l["path_mm"], theta_u_deg=f"{math.degrees(math.atan2(du, abs(dv))):.4f}",
                         theta_w_deg=f"{math.degrees(math.atan2(dw, abs(dv))):.4f}", n_primaries=l["n_primaries"],
                         n_clouds=nc, Q_aval_fC=f"{tot:.6f}", Q_wire1_fC=f"{s[0]:.6f}", Q_wire2_fC=f"{s[1]:.6f}",
                         Q_wire3_fC=f"{s[2]:.6f}", n_wires_any=sum(v > 0 for v in q.values()),
                         n_wires_5pct=sum(v > 0.05 * tot for v in q.values())))
        if len(rows) % 5000 == 0:
            print("crossings with moments read:", len(rows), flush=True)
    if bad:
        die(f"{bad} crossings: moments disagree with the ledger (charge or cloud count)")
    exp = sum(counts.get(s, 0) for s in WITH_MOMENTS)
    if len(rows) != exp:
        die(f"read {len(rows)} of {exp}")
    out.mkdir(parents=True)
    with open(out / "anodes.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    summ = dict(version="mixed-species-anodes v1", crossings=len(nat), statuses=counts, written=len(rows),
                crossings_sha256=sha(nat_p), ledger_sha256=sha(led_p), anodes_sha256=sha(out / "anodes.csv"),
                note="read-only; per-wire charge = sum of LUT2 cloud charges on that wire; no new simulation")
    (out / "summary.json").write_text(json.dumps(summ, indent=2) + "\n")
    print(json.dumps({k: summ[k] for k in ("crossings", "statuses", "written")}, indent=1))
    print("MIXED-SPECIES-ANODES PASS:", out / "anodes.csv")


def selftest():
    with tempfile.TemporaryDirectory() as t:
        t = Path(t); b, r = t / "bank", t / "resp"; (r / "moments").mkdir(parents=True); b.mkdir()
        nk = list(KEY) + ["u_in_mm", "v_in_mm", "w_in_mm", "u_out_mm", "v_out_mm", "w_out_mm"]
        with open(b / "crossings.csv", "w", newline="") as f:
            w = csv.writer(f); w.writerow(nk)
            w.writerow([1, 0, 5, 7, 2, 13, 0.0, -3.0, 0.0, 6 * math.tan(math.radians(20)), 3.0, 0.0])
            w.writerow([1, 1, 6, 7, 2, 2212, 0.0, -3.0, 0.0, 0.0, 3.0, 1.0])
        lk = ["id"] + list(KEY) + ["status", "momentum_GeV", "path_mm", "n_primaries", "n_clouds", "birth_fC"]
        with open(r / "crossing_ledger.csv", "w", newline="") as f:
            w = csv.writer(f); w.writerow(lk)
            w.writerow(["crossing_00000000", 1, 0, 5, 7, 2, 13, "K2A_COMPUTED", 1.0, 6.4, 3, 3, 10.0])
            w.writerow(["crossing_00000001", 1, 1, 6, 7, 2, 2212, "GEOMETRY_BLOCKED", 1.0, 6.1, "", "", ""])
        (r / "moments" / "crossing_00000000.moments.csv").write_text("primary,wire,N_fC\n0,0,6.0\n1,0,3.6\n2,1,0.4\n")
        run(b, r, t / "out")
        x = list(csv.DictReader(open(t / "out" / "anodes.csv")))
        assert len(x) == 1 and x[0]["n_wires_any"] == "2" and x[0]["n_wires_5pct"] == "1"
        assert abs(float(x[0]["Q_wire1_fC"]) - 9.6) < 1e-9 and abs(float(x[0]["theta_u_deg"]) - 20) < 1e-3
        try:
            run(b, r, t / "out"); raise AssertionError("overwrite not refused")
        except SystemExit:
            pass
    print("MIXED-SPECIES-ANODES SELFTEST PASS")


if __name__ == "__main__":
    if sys.argv[1:] == ["selftest"]:
        selftest(); sys.exit()
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bank", required=True); ap.add_argument("--resp", required=True); ap.add_argument("--out", required=True)
    a = ap.parse_args(); run(a.bank, a.resp, a.out)
