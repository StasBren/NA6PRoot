#!/usr/bin/env python3
"""central33 versus the EXISTING full-ion S0 references of archived 2100 V microscopic muons (Claude, 2026-12-15).

No simulation. Reads, never writes, the earlier validation outputs:
  $VAL/{pilot,extension_6,overnight_800}/**/muons/muon_NNNN   (frozen-K2A validation, VALID muons only)
      shaped_layout/muon_NNNN/S0T0/replay/waveforms.csv   S0, true per-ion birth times (all archived K256 ions)
      shaped_layout/muon_NNNN/S0T1/replay/waveforms.csv   S0, per-primary T1 birth time (K2A's own convention)
      K2A_prod/replay/waveforms.csv                       frozen K2A v1 (old kernel), same physical strip frame
  $R/k2a_v2b_overnight_v1/radius/muon_NNNN/S0_raw/replay/waveforms.csv and the 0599/0664 raw runs
      S0 for the old kernel's out-of-domain muons (descriptive group: no old-K2A frame check is available)
  $R/pi_c33_977_v1/run                                   central33 on the archived moments of all 977 muons
Comparisons, ion current, gates exactly as c33_s0_crossings.py (frozen 2026-12-15):
  model = central33 vs S0T1  (kernel only: same timing convention)   GATED
  total = central33 vs S0T0  (kernel + one birth time per primary)   reported with the same gates
  old   = frozen K2A v1 vs S0T1, for reference;  frame = central33 vs frozen K2A v1 (must agree, ~1e-5)
Strips: compared on the strips both sides computed (S0 ROI and central33 windows); the central33 charge outside the
S0 ROI is reported separately. The physical strip frame of central33 is verified against frozen K2A v1 muon by muon.

  python3 c33_s0_archived.py run [--tag v1]
"""
import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import c33_s0_crossings as C  # noqa: E402

LAB = re.compile(r"^([UV])_?(-?\d+)$")


def need(ok, msg):
    if not ok:
        raise RuntimeError(msg)


def read_wave(p):
    """replay waveforms.csv -> dict(labU, labV, U, V) on the first C.NB 10 ns bins (ion current fC/ns)."""
    w = pd.read_csv(p)
    t = w.iloc[:, 0].to_numpy()
    need(len(t) >= C.NB and np.allclose(t[:C.NB], np.arange(C.NB) * C.DT + C.DT / 2, atol=1e-6),
         f"{p}: unexpected time grid {t[:3]}")
    out = {"U": [], "V": []}
    for c in w.columns[1:]:
        m = LAB.match(c.strip())
        need(m is not None, f"{p}: unexpected column {c}")
        out[m.group(1)].append((int(m.group(2)), w[c].to_numpy()[:C.NB]))
    r = {}
    for pl in "UV":
        out[pl].sort()
        r["lab" + pl] = np.array([k for k, _ in out[pl]], dtype=int)
        r[pl] = np.column_stack([v for _, v in out[pl]]) if out[pl] else np.zeros((C.NB, 0))
    return r


def restrict(resp, lab_keep):
    out = {}
    for pl in "UV":
        keep = np.isin(resp["lab" + pl], lab_keep[pl])
        out["lab" + pl], out[pl] = resp["lab" + pl][keep], resp[pl][:, keep]
    return out


def shifted(resp, s):
    return {**resp, "labU": resp["labU"] + s[0], "labV": resp["labV"] + s[1]}


def frame_shift(c33, ref):
    """Strip offset per plane that makes central33 agree with frozen K2A v1 (expected 0)."""
    best = []
    for pl in "UV":
        scores = []
        for s in range(-8, 9):
            la, lb = c33["lab" + pl] + s, ref["lab" + pl]
            common = np.intersect1d(la, lb)
            if not len(common):
                continue
            a = c33[pl][:, np.isin(la, common)][:50]
            b = ref[pl][:, np.isin(lb, common)][:50]
            nb = np.linalg.norm(ref[pl][:50])
            if nb > 0:
                scores.append((np.linalg.norm(a - b) / nb, s))
        need(scores, "no common strips with the frozen K2A response")
        best.append(min(scores))
    return (best[0][1], best[1][1]), max(best[0][0], best[1][0])


def common_compare(cand, ref):
    keep = {pl: np.intersect1d(cand["lab" + pl], ref["lab" + pl]) for pl in "UV"}
    a, b = restrict(cand, keep), restrict(ref, keep)
    z = C.compare(dict(a=a, b=b), "a", "b")
    outside = {}
    for pl in "UV":
        tot = cand[pl][:50].sum() * C.DT
        out_ = cand[pl][:50][:, ~np.isin(cand["lab" + pl], keep[pl])].sum() * C.DT
        outside[pl] = float(out_ / tot) if tot else None
    return z, outside


def muon_id(s):
    m = re.search(r"(\d{4})(?!.*\d)", str(s))
    return int(m.group(1)) if m else None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=("run",))
    ap.add_argument("--tag", default="v1")
    ap.add_argument("--root", type=Path, default=Path.home() / "na6p/primary_lut_2100_runs")
    ap.add_argument("--val", type=Path, default=Path.home() / "na6p/k2a_validation")
    a = ap.parse_args()
    R, VAL = a.root.resolve(), a.val.resolve()
    out = R / ("c33_s0_archived_" + a.tag)
    need(not out.exists(), f"{out} exists; use a new --tag")
    c33 = C.read_c33(R / "pi_c33_977_v1/run")
    c33 = {muon_id(k): v for k, v in c33.items() if muon_id(k) is not None}
    print("central33 977 run:", len(c33), "muons,", sum(v["usable"] for v in c33.values()), "usable", flush=True)
    rows = []
    # ---- group A: frozen-K2A validation muons with S0T0/S0T1
    seen = set()
    for camp in ("pilot", "extension_6", "overnight_800"):
        for md in sorted((VAL / camp).rglob("muons/muon_[0-9][0-9][0-9][0-9]")):
            if not (md / "outcome.json").is_file():
                continue
            mid = int(md.name[-4:])
            rec = dict(muon=mid, group="A_validation", campaign=camp)
            oc = json.loads((md / "outcome.json").read_text())
            rec["outcome"] = str(oc.get("outcome"))
            if mid in seen:
                rec["status"] = "DUPLICATE"; rows.append(rec); continue
            seen.add(mid)
            if not rec["outcome"].startswith("VALID"):
                rec["status"] = "NOT_VALID_IN_VALIDATION"; rows.append(rec); continue
            if not c33.get(mid, {}).get("usable"):
                rec["status"] = "C33_NOT_USABLE"; rows.append(rec); continue
            try:
                sl = md / "shaped_layout" / md.name
                s0t1 = read_wave(sl / "S0T1/replay/waveforms.csv")
                s0t0 = read_wave(sl / "S0T0/replay/waveforms.csv") if (sl / "S0T0/replay/waveforms.csv").is_file() else None
                k2a = read_wave(md / "K2A_prod/replay/waveforms.csv")
                sh, l2 = frame_shift(c33[mid], k2a)
                rec.update(frame_shift_U=sh[0], frame_shift_V=sh[1], c33_vs_k2a_L2=l2)
                if l2 > 1e-3:
                    rec["status"] = "FRAME_UNRESOLVED"; rows.append(rec); continue
                cc = shifted(c33[mid], sh)
                for pair, (cand, ref) in dict(model=(cc, s0t1), total=(cc, s0t0), old=(k2a, s0t1)).items():
                    if ref is None:
                        continue
                    z, outside = common_compare(cand, ref)
                    v, fails = C.gate(z)
                    rec[pair] = v
                    rec[pair + "_fails"] = " ".join(fails)
                    rec[pair + "_outside_U"], rec[pair + "_outside_V"] = outside["U"], outside["V"]
                    for T in map(str, C.TIMES):
                        rec[f"{pair}_dw{T}"], rec[f"{pair}_du{T}"] = z[T]["dw_mm"], z[T]["du_mm"]
                        for pl in "UV":
                            m = z[pl][T]
                            rec[f"{pair}_{pl}_charge_rel{T}"] = m["charge_rel"]
                            rec[f"{pair}_{pl}_strip{T}"] = m["max_strip_over_peak"]
                            rec[f"{pair}_{pl}_centroid{T}"] = m["centroid_delta"]
                rec["status"] = "COMPARED"
            except Exception as e:  # noqa: BLE001
                rec["status"] = "READ_ERROR"; rec["error"] = repr(e)[:300]
            rows.append(rec)
    # ---- group B: S0 of the old kernel's out-of-domain muons (no frozen-K2A frame reference)
    cands = sorted((R / "k2a_v2b_overnight_v1/radius").glob("muon_[0-9]*/S0_raw/replay/waveforms.csv"))
    cands += [p for p in (R / "k2a_v2b_S0_muon0664_raw_v1/S0_raw/replay/waveforms.csv",
                          R / "k2a_v2b_S0_recenter_replay_v1/S0_raw/replay/waveforms.csv") if p.is_file()]
    for p in cands:
        mid = muon_id(p.parts[-4]) if "radius" in p.parts else (664 if "0664" in str(p) else 599)
        rec = dict(muon=mid, group="B_out_of_old_domain", campaign=p.parts[-5] if "radius" in p.parts else p.parts[-4])
        if not c33.get(mid, {}).get("usable"):
            rec["status"] = "C33_NOT_USABLE"; rows.append(rec); continue
        try:
            s0 = read_wave(p)
            # frame check against S0 itself: the best strip offset must be zero, otherwise the frames differ
            sh, l2 = frame_shift(c33[mid], s0)
            rec.update(frame_shift_U=sh[0], frame_shift_V=sh[1], c33_vs_s0_best_L2=l2)
            if sh != (0, 0):
                rec["status"] = "FRAME_UNRESOLVED"; rows.append(rec); continue
            z, outside = common_compare(c33[mid], s0)
            v, fails = C.gate(z)
            rec["total"], rec["total_fails"] = v, " ".join(fails)
            rec["total_outside_U"], rec["total_outside_V"] = outside["U"], outside["V"]
            for T in map(str, C.TIMES):
                rec[f"total_dw{T}"], rec[f"total_du{T}"] = z[T]["dw_mm"], z[T]["du_mm"]
                for pl in "UV":
                    m = z[pl][T]
                    rec[f"total_{pl}_charge_rel{T}"] = m["charge_rel"]
                    rec[f"total_{pl}_strip{T}"] = m["max_strip_over_peak"]
                    rec[f"total_{pl}_centroid{T}"] = m["centroid_delta"]
            rec["status"] = "COMPARED"
        except Exception as e:  # noqa: BLE001
            rec["status"] = "READ_ERROR"; rec["error"] = repr(e)[:300]
        rows.append(rec)
    out.mkdir()
    X = pd.DataFrame(rows)
    X.to_csv(out / "muons.csv", index=False)

    def q(s):
        s = pd.to_numeric(s, errors="coerce").dropna().abs()
        return dict(n=int(len(s)), median=float(s.median()), p95=float(s.quantile(.95)), max=float(s.max())) if len(s) else None
    summ = dict(counts=X.groupby(["group", "status"]).size().reset_index().values.tolist(), gates=C.GATES,
                limitations=C.LIMITATIONS[:1] + [
                    "Full archived K256 ion births, no 64-ion sampling; S0 strip ROI of 11 strips per plane, compared on "
                    "the strips both sides computed (central33 charge outside it is reported).",
                    "Muons only: signal-like J/psi, phi, omega crossings of one Geant4 sample; group B muons were selected "
                    "because their ion clouds were outside the old kernel's radius grid."] + C.LIMITATIONS[1:2] + C.LIMITATIONS[4:7],
                pairs={})
    L = [f"# central33 vs existing full-ion S0 of archived 2100 V muons ({a.tag})", "",
         "| Group | Status | Muons |", "|---|---|---:|"]
    L += [f"| {g} | {s} | {n} |" for g, s, n in summ["counts"]]
    L += ["", "| Group | Comparison | Pass / compared | |Δw| p95 / max 100 ns (mm) | |Δu| p95 / max 100 ns (mm) | "
          "|Δu| p95 / max 500 ns (mm) | U charge |rel| p95 100 ns | outside S0 ROI p95 |", "|---|---|---|---|---|---|---:|---:|"]
    for g, G in X[X.status == "COMPARED"].groupby("group"):
        for pair in ("model", "total", "old"):
            if pair not in G.columns or G[pair].isna().all():
                continue
            k = G[G[pair].isin(["PASS", "FAIL", "UNDEFINED"])]
            st = {c: q(k[c]) for c in (f"{pair}_dw100", f"{pair}_du100", f"{pair}_du500", f"{pair}_U_charge_rel100",
                                        f"{pair}_outside_U")}
            summ["pairs"][f"{g}:{pair}"] = dict(n=int(len(k)), passed=int((k[pair] == "PASS").sum()), stats=st,
                                                fail_reasons=pd.Series(" ".join(k[pair + "_fails"].fillna("")).split())
                                                .str.replace(r"\d+$", "", regex=True).value_counts().to_dict())
            f2 = lambda d: "—" if d is None else f"{d['p95']:.4f} / {d['max']:.4f}"  # noqa: E731
            fp = lambda d: "—" if d is None else f"{d['p95']:.2e}"  # noqa: E731
            L.append(f"| {g} | {pair} | {(k[pair] == 'PASS').sum()} / {len(k)} | {f2(st[f'{pair}_dw100'])} | "
                     f"{f2(st[f'{pair}_du100'])} | {f2(st[f'{pair}_du500'])} | {fp(st[f'{pair}_U_charge_rel100'])} | "
                     f"{fp(st[f'{pair}_outside_U'])} |")
    L += ["", "Fail reasons per comparison: " + json.dumps({k: v["fail_reasons"] for k, v in summ["pairs"].items()}), "",
          "## Limitations", ""] + ["- " + x for x in summ["limitations"]]
    (out / "summary.json").write_text(json.dumps(summ, indent=1, default=float) + "\n")
    (out / "summary.md").write_text("\n".join(L) + "\n")
    print((out / "summary.md").read_text())


if __name__ == "__main__":
    main()
