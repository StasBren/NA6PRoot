#!/usr/bin/env python3
"""Stages B-E on the validated linear VMM3a replay (Tp = 200 ns): gain/threshold scan, clusters and neighbour
recording, spatial reconstruction, parallax. Linear, noise-free front end; one channel per K2A strip label.
CR-RC^3 is retired here (never read). All outputs are simulation; no detector efficiency is measured.

  analyze REPLAY RUN EXTRACT OUT [--strips-ref PI_QUESTIONS/strips_per_muon.csv] [--sample-name micro977]
          [--nominal-gate | --no-nominal-gate]
      REPLAY: vmm_replay_c33.py replay output (channel_peaks.csv, plane_peaks.csv, manifest.json; rows filter=vmm,
      tp_ns=200, step_ns=1 are used). RUN: the archive it was made from (events.csv: avalanche charge, primaries;
      waveforms.f32: integrated-charge reference centroids at 100/500 ns). EXTRACT: per-muon event.json/frame.json
      (track truth, exact ion births). Validation gates first (exit 1 on failure), then:
        B  gas/electronics gain x threshold grid + continuous curves in Q_cut, minimum electronics gain
        C  clusters, independent strips only vs + immediate physical neighbours (non-recursive)
        D  amplitude-weighted centroids, residuals in u and w, on each accepted sample and on common subsets
        E  effective measurement depth v_eff per plane (parallax), cross-validated correction
  firstpeak RUN OUT [--events N]
      diagnostic on the actual waveforms: first qualifying local peak after the threshold crossing vs the global
      maximum, and threshold-crossing-time convergence 1 ns vs 0.25 ns (separate from peak-time convergence)
  occupancy BANK OUT
      realistic-environment check without simulation: in the 147-collision native bank (mixed_crossings_100000_v1/
      crossings.csv), for every muon crossing, the nearest other charged-particle crossing in the same collision and
      chamber, in U and V strip units
  selftest
      synthetic run + extract with known truth and known parallax: every stage end to end, all gates
"""
import argparse
import csv
import hashlib
import importlib.util
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PRIMARY = HERE.parent / "primary-lut"
VERSION = "vmm-performance-c33 v1"
E_FC = 1.602176634e-4                       # fC per elementary charge
TP, STEP = 200.0, 1.0
VMM_SETTINGS = (0.5, 1.0, 3.0, 4.5, 6.0, 9.0, 12.0, 16.0)
SCAN_GAINS = (1.0, 3.0, 4.5, 6.0, 9.0, 12.0, 16.0)
GAS_SCEN = ("native", 50000.0, 80000.0)
VTH = (40.0, 60.0, 80.0)
TARGETS = (0.90, 0.95, 0.98, 0.99)
NOMINAL_977 = {40.0: (299, 302, 319, 282), 60.0: (131, 126, 140, 117), 80.0: (72, 66, 74, 64)}
EPS_REL = 1e-6        # amplitudes <= EPS_REL x (largest |peak| in the plane) are numerical zeros, never hits
QGRID = np.round(np.geomspace(0.25, 60.0, 49), 6)     # continuous effective thresholds (fC-equivalent, native)
NBOOT = 300
SEED = 20261222


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


def die(msg, code=2):
    print("ERROR: " + msg, file=sys.stderr)
    sys.exit(code)


def fresh(p):
    p = Path(p).expanduser()
    if p.exists() and any(p.iterdir()):
        die(f"{p} exists and is not empty (outputs are never overwritten)")
    p.mkdir(parents=True, exist_ok=True)
    return p


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def wilson(k, n, z=1.0):
    """Wilson score interval (z = 1: 68.3%)."""
    if n == 0:
        return (float("nan"),) * 3
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return p, max(0.0, c - h), min(1.0, c + h)


def sig68(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) < 5:
        return float("nan")
    a, b = np.percentile(x, [15.865, 84.135])
    return float(0.5 * (b - a))


def rstats(x, rng=None):
    """bias, std, rms, central-68% half width, 95% interval, tail fraction beyond 3 sigma68 of the median."""
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    n = len(x)
    if n < 5:
        return dict(n=n)
    s68 = sig68(x)
    med = float(np.median(x))
    out = dict(n=n, mean=float(x.mean()), median=med, std=float(x.std(ddof=1)), rms=float(np.sqrt(np.mean(x ** 2))),
               sigma68=s68, q2p5=float(np.percentile(x, 2.5)), q97p5=float(np.percentile(x, 97.5)),
               tail3=float(np.mean(np.abs(x - med) > 3 * s68)) if s68 > 0 else float("nan"),
               mean_err=float(x.std(ddof=1) / math.sqrt(n)))
    if rng is not None and n >= 20:
        idx = rng.integers(0, n, (NBOOT, n))
        xb = x[idx]
        a, b = np.percentile(xb, [15.865, 84.135], axis=1)
        s = 0.5 * (b - a)
        r = np.sqrt(np.mean(xb ** 2, axis=1))
        out.update(sigma68_err=float(s.std(ddof=1)), rms_err=float(r.std(ddof=1)))
    return out


# ------------------------------------------------------------------------------------------------ truth & inputs
def fold_deg(t):
    t = float(t)
    return t - math.copysign(180.0, t) if abs(t) > 90.0 else t


def truth(ev, fr):
    """Track truth exactly as primary-lut/pi_questions.py strips: strip coordinate of the track at mid-gap in label
    units (U measures w - tan*u, V measures w + tan*u, pitch 1.7 mm), signed slopes per mm of v, parallax gains
    g = strip shift per mm of v, distance to the nearest anode at mid-gap, strip phase."""
    tan, pitch, ps = fr["stereo_tan"], fr["strip_pitch_mm"], fr["patch_shift_cm"]
    u_mid = 0.5 * (ev["u_in_mm"] + ev["u_out_mm"])
    w_mid = 0.5 * (ev["w_in_mm"] + ev["w_out_mm"])
    u_rel = u_mid - 10.0 * ps
    d_anode = u_rel - 3.0 * round(u_rel / 3.0)
    tu, tw = fold_deg(ev["theta_u_deg"]), fold_deg(ev["theta_w_deg"])
    if "v_in_mm" in ev and "v_out_mm" in ev and abs(ev["v_out_mm"] - ev["v_in_mm"]) > 1e-9:
        dv = ev["v_out_mm"] - ev["v_in_mm"]
        dw_dv, du_dv, src = (ev["w_out_mm"] - ev["w_in_mm"]) / dv, (ev["u_out_mm"] - ev["u_in_mm"]) / dv, "endpoints"
    else:
        dw_dv, du_dv, src = math.tan(math.radians(tw)), math.tan(math.radians(tu)), "folded_angles"
    xU, xV = (w_mid - tan * u_mid) / pitch, (w_mid + tan * u_mid) / pitch
    return dict(x_U=xU, x_V=xV, u_mid_mm=u_mid, w_mid_mm=w_mid, d_anode_mm=d_anode, abs_d_anode_mm=abs(d_anode),
                theta_u_deg=tu, theta_w_deg=tw, abs_theta_w_deg=abs(tw), dw_dv=dw_dv, du_dv=du_dv, slope_source=src,
                theta_w_signed_deg=math.degrees(math.atan(dw_dv)), g_U=(dw_dv - tan * du_dv) / pitch,
                g_V=(dw_dv + tan * du_dv) / pitch, phase_U=xU - math.floor(xU + 0.5), phase_V=xV - math.floor(xV + 0.5),
                tan=tan, pitch=pitch, momentum_GeV=ev.get("momentum_GeV", float("nan")),
                n_primaries_extract=ev.get("n_primaries", -1), n_primaries_zero_ions=ev.get("n_primaries_zero_ions", -1),
                ion_births_exact=ev.get("ion_births_exact", -1))


def read_channels(replay):
    import pandas as pd
    cp = pd.read_csv(Path(replay) / "channel_peaks.csv")
    cp = cp[(cp["filter"] == "vmm") & (cp.tp_ns == TP) & (cp.step_ns == STEP)].copy()
    pp = pd.read_csv(Path(replay) / "plane_peaks.csv")
    pp = pp[(pp["filter"] == "vmm") & (pp.tp_ns == TP) & (pp.step_ns == STEP)].copy()
    if cp.empty or pp.empty:
        die("replay has no VMM rows at Tp 200 ns, step 1 ns")
    return cp, pp


class Planes:
    """Padded per-(event, plane) arrays. Row 2i = U of event i, row 2i+1 = V of event i. Channels are contiguous
    strip labels (checked); padding has exists = False and amplitude 0 (never a hit)."""

    def __init__(self, cp, events):
        g = cp.sort_values(["event", "plane", "strip"]).groupby(["event", "plane"], sort=False)
        self.events = list(events)
        idx = {e: i for i, e in enumerate(self.events)}
        sizes = g.size()
        C = int(sizes.max())
        R = 2 * len(self.events)
        self.lab = np.zeros((R, C), int)
        self.A = np.zeros((R, C))
        self.ex = np.zeros((R, C), bool)
        self.gap = np.zeros((R, C), bool)       # True where label[c] != label[c-1] + 1 (cluster break)
        seen = np.zeros(R, int)
        for (e, p), d in g:
            r = 2 * idx[e] + (0 if p == "U" else 1)
            n = len(d)
            lab = d.strip.to_numpy(int)
            self.lab[r, :n] = lab
            self.lab[r, n:] = lab[-1] + 1 + np.arange(C - n)
            self.A[r, :n] = d.peak_fC_eq.to_numpy(float)
            self.ex[r, :n] = True
            self.gap[r, 1:n] = np.diff(lab) != 1
            seen[r] += 1
        self.seen = seen
        self.C = C
        amax = np.where(self.ex, np.abs(self.A), 0).max(axis=1)
        self.eps = EPS_REL * amax
        self.phys = self.ex & (self.A > self.eps[:, None])            # physically positive channels
        self.lead = np.where(self.ex, self.A, -np.inf).max(axis=1)
        self.leadc = np.where(self.ex, self.A, -np.inf).argmax(axis=1)

    def lead_uv(self):
        return self.lead[0::2], self.lead[1::2]


def clusters(P, q, neighbours):
    """Per row: triggered (A >= q), forced neighbours (immediate physical neighbours of triggered strips, not
    triggered themselves; non-recursive), cluster ids over physically positive recorded strips, the selected
    cluster (largest summed amplitude; an exact tie goes to the cluster holding the leading strip), its size and
    amplitude-weighted centroid. q may be scalar or per-row array."""
    q = np.broadcast_to(np.asarray(q, float).reshape(-1, 1) if np.ndim(q) else q, P.A.shape)
    trig = P.ex & (P.A >= q)
    forced = np.zeros_like(trig)
    outside = np.zeros(len(trig), int)
    if neighbours:
        left = np.zeros_like(trig)
        right = np.zeros_like(trig)
        left[:, :-1] = trig[:, 1:] & ~P.gap[:, 1:]      # channel c is left neighbour of triggered c+1
        right[:, 1:] = trig[:, :-1] & ~P.gap[:, 1:]     # channel c is right neighbour of triggered c-1
        forced = (left | right) & ~trig & P.ex
        n_ex = P.ex.sum(1)
        first = trig[:, 0]
        last = trig[np.arange(len(trig)), np.maximum(n_ex - 1, 0)]
        outside = first.astype(int) + last.astype(int)            # neighbours beyond the simulated strip window
    rec = trig | forced
    mem = rec & P.phys
    prev = np.zeros_like(mem)
    prev[:, 1:] = mem[:, :-1] & ~P.gap[:, 1:]
    start = mem & ~prev
    cid = np.cumsum(start, axis=1) * mem
    ncl = start.sum(1)
    K = int(ncl.max()) if len(ncl) else 0
    Apos = np.where(mem, P.A, 0.0)
    S = np.zeros((len(mem), max(K, 1)))
    N = np.zeros_like(S)
    M = np.zeros_like(S)
    for k in range(1, K + 1):
        m = cid == k
        S[:, k - 1] = (Apos * m).sum(1)
        N[:, k - 1] = m.sum(1)
        M[:, k - 1] = (Apos * P.lab * m).sum(1)
    lead_cid = cid[np.arange(len(cid)), P.leadc]
    score = S + 1e-12 * S.max(axis=1, keepdims=True) * (np.arange(1, S.shape[1] + 1)[None, :] == lead_cid[:, None])
    sel = np.argmax(score, axis=1)
    r = np.arange(len(sel))
    Ssel = S[r, sel]
    with np.errstate(invalid="ignore", divide="ignore"):
        cen = np.where(Ssel > 0, M[r, sel] / Ssel, np.nan)
    size = np.where(ncl > 0, N[r, sel], 0)
    tot_pos = np.where(P.phys, P.A, 0).sum(1)
    rec_pos = Apos.sum(1)
    forced_pos = np.where(forced & P.phys, P.A, 0).sum(1)
    sel_forced = np.where(forced & P.phys & (cid == (sel + 1)[:, None]), P.A, 0).sum(1)
    return dict(trig=trig, forced=forced, n_trig=trig.sum(1), n_forced=forced.sum(1),
                n_forced_empty=(forced & ~P.phys).sum(1), outside=outside, ncl=ncl, size=size, cen=cen,
                sel_sum=Ssel, rec_frac=np.where(tot_pos > 0, rec_pos / np.where(tot_pos > 0, tot_pos, 1), np.nan),
                nb_frac=np.where(rec_pos > 0, forced_pos / np.where(rec_pos > 0, rec_pos, 1), np.nan),
                nb_frac_sel=np.where(Ssel > 0, sel_forced / np.where(Ssel > 0, Ssel, 1), np.nan), rec_pos=rec_pos)


def unthresholded_centroid(P, eps_rel=EPS_REL):
    """Reference: all channels of the plane with a positive peak above eps_rel x the largest |peak|."""
    amax = np.where(P.ex, np.abs(P.A), 0).max(axis=1)
    m = P.ex & (P.A > eps_rel * amax[:, None])
    a = np.where(m, P.A, 0)
    s = a.sum(1)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(s > 0, (a * P.lab).sum(1) / s, np.nan), m.sum(1)


# ------------------------------------------------------------------------------------------------ analyze
def cmd_analyze(a):
    import pandas as pd
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    rep_dir, run, ext = Path(a.replay).expanduser(), Path(a.run).expanduser(), Path(a.extract).expanduser()
    out = fresh(a.out)
    gates, fails = {}, []

    def gate(name, ok, detail):
        gates[name] = dict(pass_=bool(ok), detail=detail)
        print(("PASS " if ok else "FAIL ") + f"[gate] {name}: {detail}", file=sys.stderr)
        if not ok:
            fails.append(name)

    man = json.loads((rep_dir / "manifest.json").read_text())
    ev = pd.read_csv(run / "events.csv", dtype={"id": str}, keep_default_na=False)
    ev = ev[ev.k2a_usable.astype(str).str.lower() == "true"].copy()
    cp, pp = read_channels(rep_dir)
    events = sorted(set(cp.event))
    # ---------------- gates on the inputs
    key_dup = int(cp.duplicated(["event", "plane", "strip"]).sum())
    gate("unique channel keys", key_dup == 0, f"{key_dup} duplicated (event, plane, strip) keys among {len(cp)} rows")
    gate("join replay = run accepted", set(events) == set(ev.id),
         f"{len(events)} replay events, {len(ev)} accepted in events.csv, "
         f"{len(set(events) ^ set(ev.id))} in only one of them")
    cnt = pp.groupby(["event", "plane"]).size()
    one = bool((cnt == 1).all()) and len(cnt) == 2 * len(events) and set(pp.plane) == {"U", "V"}
    gate("one U and one V plane record per event", one, f"{len(cnt)} (event, plane) records for {len(events)} events")
    P = Planes(cp, events)
    gate("every event has one channel set per plane", bool((P.seen == 1).all()), f"rows with != 1 set: {int((P.seen != 1).sum())}")
    ppi = pp.set_index(["event", "plane"])
    lead_pp = np.array([ppi.loc[(e, p), "lead_peak_fC_eq"] for e in events for p in "UV"], float)
    dl = float(np.max(np.abs(lead_pp - P.lead) / np.maximum(np.abs(lead_pp), 1e-30)))
    gate("plane lead = largest channel peak", dl < 1e-12, f"max relative difference {dl:.2e}")
    truths = {}
    missing = []
    for e in events:
        fe, ff = ext / f"{e}.event.json", ext / f"{e}.frame.json"
        if not (fe.is_file() and ff.is_file()):
            missing.append(e)
            continue
        truths[e] = truth(json.loads(fe.read_text()), json.loads(ff.read_text()))
    gate("truth for every event", not missing, f"{len(missing)} events without extract truth")
    if fails:
        (out / "gates.json").write_text(json.dumps(gates, indent=1))
        die("input gates failed: " + ", ".join(fails), 1)
    T = pd.DataFrame([dict(event=e, **truths[e]) for e in events]).set_index("event")
    evi = ev.set_index("id")
    import pandas as _pd
    T["charge_fC"] = _pd.to_numeric(evi.loc[events, "charge_fC"], errors="coerce").to_numpy()
    T["n_primaries"] = _pd.to_numeric(evi.loc[events, "n_primaries"], errors="coerce").to_numpy()   # may be empty in events.csv
    if a.strips_ref:
        ref = pd.read_csv(Path(a.strips_ref).expanduser()).set_index("event")
        com = [e for e in events if e in ref.index]
        d = max(float(np.max(np.abs(T.loc[com, f"x_{p}"].to_numpy() - ref.loc[com, f"x_track_{p}"].to_numpy()))) for p in "UV")
        gate("track truth = pi_questions strips_per_muon", d < 1e-9 and len(com) == len(events),
             f"{len(com)} common events, max |x_track difference| {d:.2e} strips")
    # ---------------- native gas gain
    births = T.ion_births_exact.to_numpy(float)
    npe = T.n_primaries_extract.to_numpy(float)
    have = np.isfinite(T.n_primaries.to_numpy()) & np.isfinite(T.charge_fC.to_numpy())
    gq = float(T.charge_fC[have].sum() / (E_FC * T.n_primaries[have].sum())) if have.any() else float("nan")
    if (births >= 0).all() and (npe > 0).all():
        g_native = float(births.sum() / npe.sum())
        g_src = "sum(ion_births_exact) / sum(n_primaries) over the extract, zero-ion primaries included"
        both_ = np.isfinite(T.n_primaries.to_numpy())
        gate("primary counts extract = events.csv (where events.csv has them)",
             bool(np.all(npe[both_] == T.n_primaries.to_numpy()[both_])),
             f"{int(both_.sum())} events compared, {int((~both_).sum())} with an empty n_primaries in events.csv")
    else:
        g_native = gq
        g_src = "sum(charge_fC) / (e sum(n_primaries)) from events.csv (no exact births in this extract)"
    gas = {}
    for gname in GAS_SCEN:
        gas[str(gname)] = 1.0 if gname == "native" else float(gname) / g_native
    zero_frac = float(T.n_primaries_zero_ions.clip(lower=0).sum() / max(npe.sum(), 1)) if (T.n_primaries_zero_ions >= 0).all() else float("nan")
    gain = dict(G_native=g_native, source=g_src, G_from_charge=gq, ratio_charge_over_births=gq / g_native,
                mean_of_per_muon_ratios=float(np.mean(births / npe)) if (births >= 0).all() else float("nan"),
                zero_ion_primary_fraction=zero_frac, scale=gas, events=len(events),
                scaling="A_scaled = A_native x G_gas / G_native (provisional linear scaling; see limitations)")
    print(f"native gas gain {g_native:.1f} ({g_src}); from charge {gq:.1f}", file=sys.stderr)
    # ---------------- Stage B
    LU, LV = P.lead_uv()
    n = len(events)

    def detection(q):
        u, v = LU >= q, LV >= q
        return u, v, u | v, u & v

    if a.nominal_gate:
        rows = []
        ok = True
        for vth, exp in NOMINAL_977.items():
            got = tuple(int(x.sum()) for x in detection(vth / 3.0))
            ok &= got == exp
            rows.append(f"{vth:g} mV {got} expected {exp}")
        gate("nominal VMM counts reproduced (977, native, 200 ns, 3 mV/fC)", ok and n == 977, "; ".join(rows))
    qs = np.concatenate([QGRID, [x / 3.0 for x in VTH]])
    mono = []
    for f in range(4):
        fr = np.array([detection(q)[f].mean() for q in np.sort(qs)])
        mono.append(bool(np.all(np.diff(fr) <= 1e-15)))
    gate("detection fraction never rises with threshold", all(mono), f"U, V, either, both monotone: {mono}")
    # discrete grid
    configs = []
    for gname in GAS_SCEN:
        s = gas[str(gname)]
        for gel in SCAN_GAINS:
            for vth in VTH:
                configs.append(dict(gas=str(gname), G_gas=g_native if gname == "native" else float(gname), scale=s,
                                    gain_mV_per_fC=gel, threshold_mV=vth, Q_cut_fC=vth / gel / s,
                                    experimental=(gname == "native" and gel == 3.0)))
    # Q_cut equivalence: explicit amplitude path vs effective-threshold path, and identical Q_cut -> identical counts
    mism = 0
    for c in configs:
        mv = P.A * c["scale"] * c["gain_mV_per_fC"]
        lead_mv = np.where(P.ex, mv, -np.inf).max(axis=1)
        explicit = (lead_mv[0::2] >= c["threshold_mV"]) & (lead_mv[1::2] >= c["threshold_mV"])
        eff = detection(c["Q_cut_fC"])[3]
        diff = explicit != eff
        if diff.any():   # only float ties within 1e-12 of the cut are tolerated
            near = np.minimum(np.abs(LU - c["Q_cut_fC"]), np.abs(LV - c["Q_cut_fC"])) < 1e-12 * max(c["Q_cut_fC"], 1e-30)
            mism += int((diff & ~near).sum())
    eq_groups = {}
    for c in configs:
        eq_groups.setdefault(round(c["Q_cut_fC"], 9), []).append(c)
    eq_bad = 0
    for qv, grp in eq_groups.items():
        r0 = tuple(int(x.sum()) for x in detection(grp[0]["Q_cut_fC"]))
        eq_bad += sum(tuple(int(x.sum()) for x in detection(g["Q_cut_fC"])) != r0 for g in grp[1:])
    gate("effective-threshold path = explicit amplitude scaling", mism == 0 and eq_bad == 0,
         f"{mism} event decisions differ; {sum(len(g) > 1 for g in eq_groups.values())} groups of configurations with "
         f"identical Q_cut, {eq_bad} disagreements")
    # neighbour recording must not change independent detection
    nb_bad = 0
    for q in qs:
        c0, c1 = clusters(P, q, False), clusters(P, q, True)
        nb_bad += int((c0["trig"] != c1["trig"]).any(axis=1).sum())
    gate("neighbour recording leaves independent detection unchanged", nb_bad == 0, f"{nb_bad} rows differ")
    if fails:
        (out / "gates.json").write_text(json.dumps(gates, indent=1))
        die("validation gates failed: " + ", ".join(fails), 1)

    # per-event paired table (the decision for ANY configuration follows from lead_U, lead_V and Q_cut)
    unt_cen, unt_n = unthresholded_centroid(P)
    unt_cen3, _ = unthresholded_centroid(P, 1e-3)
    T["lead_U_fC"], T["lead_V_fC"] = LU, LV
    T["lead_min_fC"], T["lead_max_fC"] = np.minimum(LU, LV), np.maximum(LU, LV)
    T["unthr_cen_U"], T["unthr_cen_V"] = unt_cen[0::2], unt_cen[1::2]
    T["unthr_nch_U"], T["unthr_nch_V"] = unt_n[0::2], unt_n[1::2]
    stab = float(np.nanmax(np.abs(unt_cen3 - unt_cen)))

    def residuals(cen):
        dU, dV = cen[0::2] - T.x_U.to_numpy(), cen[1::2] - T.x_V.to_numpy()
        return dU, dV, 0.85 * (dU + dV), 8.5 * (dV - dU)

    # integrated-charge references (100, 500 ns), same events, same truth
    M = load("mip_chain_c33", PRIMARY / "mip_chain_c33.py")
    R = M.Run(run)
    rows_by_id = {r.id: r for r in R.accepted().itertuples(index=False)}
    icen = {100: np.full(2 * n, np.nan), 500: np.full(2 * n, np.nan)}
    for i, e in enumerate(events):
        w = R.waves(rows_by_id[e])
        for j, p in enumerate("UV"):
            labels, I, E = w[p]
            for Tn in (100, 500):
                nb = int(math.floor(Tn / 10.0 + 1e-9))
                qq = np.clip((I[:, :nb] + E[:, :nb]).sum(1) * 10.0, 0, None)
                if qq.sum() > 0:
                    icen[Tn][2 * i + j] = float((labels * qq).sum() / qq.sum())

    # ---------------- Stage B/C/D/E on the discrete grid
    def evaluate(q, neighbours, subset=None):
        c = clusters(P, q, neighbours)
        u, v, e_, b = detection(q)
        acc = b if subset is None else (b & subset)
        dU, dV, dw, du = residuals(c["cen"])
        firing = np.concatenate([u, v])
        ntr = np.concatenate([c["n_trig"][0::2], c["n_trig"][1::2]])
        size = np.concatenate([c["size"][0::2], c["size"][1::2]])
        ncl = np.concatenate([c["ncl"][0::2], c["ncl"][1::2]])
        nbf = np.concatenate([c["nb_frac"][0::2], c["nb_frac"][1::2]])
        nbs = np.concatenate([c["nb_frac_sel"][0::2], c["nb_frac_sel"][1::2]])
        recf = np.concatenate([c["rec_frac"][0::2], c["rec_frac"][1::2]])
        sU, sV = c["rec_pos"][0::2], c["rec_pos"][1::2]
        asym = np.where(b, (sU - sV) / np.where(sU + sV > 0, sU + sV, 1), np.nan)
        res = dict(
            U=int(u.sum()), V=int(v.sum()), either=int(e_.sum()), both=int(b.sum()),
            mean_trig_per_plane=float(ntr.mean()), mean_trig_per_firing_plane=float(ntr[firing].mean()) if firing.any() else np.nan,
            single_trig_frac=float((ntr[firing] == 1).mean()) if firing.any() else np.nan,
            mean_cluster_size=float(size[firing].mean()) if firing.any() else np.nan,
            single_strip_cluster_frac=float((size[firing] == 1).mean()) if firing.any() else np.nan,
            mean_clusters_per_firing_plane=float(ncl[firing].mean()) if firing.any() else np.nan,
            multi_cluster_frac=float((ncl[firing] > 1).mean()) if firing.any() else np.nan,
            recorded_amp_frac=float(np.nanmean(recf[firing])) if firing.any() else np.nan,
            neighbour_amp_frac=float(np.nanmean(nbf[firing])) if firing.any() else np.nan,
            neighbour_amp_frac_selected=float(np.nanmean(nbs[firing])) if firing.any() else np.nan,
            forced_per_firing_plane=float(np.concatenate([c["n_forced"][0::2], c["n_forced"][1::2]])[firing].mean()) if firing.any() else np.nan,
            forced_empty_total=int(c["n_forced_empty"].sum()), neighbour_outside_window=int(c["outside"].sum()),
            UV_asym_mean=float(np.nanmean(asym[b])) if b.any() else np.nan,
            UV_asym_rms=float(np.nanstd(asym[b])) if b.any() else np.nan)
        res["size_hist"] = np.bincount(size[firing].astype(int), minlength=8)[:8].tolist() if firing.any() else []
        res["ntrig_hist"] = np.bincount(ntr[firing].astype(int), minlength=8)[:8].tolist() if firing.any() else []
        for nm, x in (("u", du), ("w", dw), ("dU", dU), ("dV", dV)):
            st = rstats(x[acc], rng if nm in ("u", "w") else None)
            for k, val in st.items():
                res[f"{nm}_{k}"] = val
        return res, c, acc, (dU, dV, dw, du)

    per_config = []
    keep = {}
    for c in configs:
        for nbm in (False, True):
            res, cl, acc, resid = evaluate(c["Q_cut_fC"], nbm)
            per_config.append(dict(c, neighbours=nbm, n_events=n, **{k: v for k, v in res.items() if not isinstance(v, list)},
                                   size_hist=" ".join(map(str, res["size_hist"])), ntrig_hist=" ".join(map(str, res["ntrig_hist"]))))
            if c["experimental"]:
                keep[(c["threshold_mV"], nbm)] = (res, cl, acc, resid)
    # unthresholded reference
    dUr, dVr, dwr, dur = residuals(unt_cen)
    accr = np.isfinite(dwr)
    ref = dict(gas="any", G_gas=np.nan, scale=np.nan, gain_mV_per_fC=np.nan, threshold_mV=0.0, Q_cut_fC=0.0,
               experimental=False, neighbours=None, n_events=n, both=int(accr.sum()),
               U=int(np.isfinite(dUr).sum()), V=int(np.isfinite(dVr).sum()))
    for nm, x in (("u", dur), ("w", dwr), ("dU", dUr), ("dV", dVr)):
        for k, val in rstats(x[accr], rng if nm in ("u", "w") else None).items():
            ref[f"{nm}_{k}"] = val
    ref["unthresholded_centroid_stability_eps1e-6_vs_1e-3_strips"] = stab
    PC = pd.DataFrame(per_config)
    for col in ("U", "V", "either", "both"):
        ci = [wilson(k, n) for k in PC[col]]
        PC[f"{col}_frac"] = [x[0] for x in ci]
        PC[f"{col}_lo68"] = [x[1] for x in ci]
        PC[f"{col}_hi68"] = [x[2] for x in ci]
    PC.to_csv(out / "per_config.csv", index=False)
    pd.DataFrame([ref]).to_csv(out / "reference_unthresholded.csv", index=False)

    # common subsets: (i) the strictest experimental setting's accepted events for every setting and mode;
    # (ii) events accepted with AND without neighbours (identical by construction, checked)
    common_rows = []
    strict = keep[(80.0, False)][2]
    for (vth, nbm), (res, cl, acc, resid) in sorted(keep.items(), key=lambda x: (x[0][0], x[0][1])):
        dU, dV, dw, du = resid
        for subset_name, sub in (("own_accepted", acc), ("common_80mV_3mVfC", acc & strict)):
            row = dict(threshold_mV=vth, gain_mV_per_fC=3.0, gas="native", neighbours=nbm, subset=subset_name, n=int(sub.sum()))
            for nm, x in (("u", du), ("w", dw)):
                for k, val in rstats(x[sub], rng).items():
                    row[f"{nm}_{k}"] = val
            common_rows.append(row)
    for subset_name, sub in (("own_accepted", accr), ("common_80mV_3mVfC", accr & strict)):
        row = dict(threshold_mV=0.0, gain_mV_per_fC=np.nan, gas="native", neighbours="unthresholded", subset=subset_name, n=int(sub.sum()))
        for nm, x in (("u", dur), ("w", dwr)):
            for k, val in rstats(x[sub], rng).items():
                row[f"{nm}_{k}"] = val
        common_rows.append(row)
    pd.DataFrame(common_rows).to_csv(out / "resolution_common_subsets.csv", index=False)

    # ---------------- continuous curves in Q_cut (native amplitudes)
    curve = []
    loose = None
    for q in QGRID:
        for nbm in (False, True):
            res, cl, acc, resid = evaluate(q, nbm)
            row = dict(Q_cut_fC=q, neighbours=nbm, **{k: v for k, v in res.items() if not isinstance(v, list)})
            for col in ("U", "V", "either", "both"):
                p, lo, hi = wilson(res[col], n)
                row.update({f"{col}_frac": p, f"{col}_lo68": lo, f"{col}_hi68": hi})
            # resolution on the events accepted at the strictest grid value reached by >= 50 events (common subset)
            curve.append(row)
    CU = pd.DataFrame(curve)
    qcommon = float(CU[(CU.both >= 50)].Q_cut_fC.max())
    sub_c = detection(qcommon)[3]
    for i, row in CU.iterrows():
        res, cl, acc, resid = evaluate(row.Q_cut_fC, bool(row.neighbours), subset=sub_c)
        CU.loc[i, "u_sigma68_common"] = res.get("u_sigma68", np.nan)
        CU.loc[i, "w_sigma68_common"] = res.get("w_sigma68", np.nan)
        CU.loc[i, "u_rms_common"] = res.get("u_rms", np.nan)
        CU.loc[i, "w_rms_common"] = res.get("w_rms", np.nan)
        CU.loc[i, "n_common"] = int(sub_c.sum())
    CU.to_csv(out / "curves_qcut.csv", index=False)

    # ---------------- minimum electronics gain for target both-plane fractions
    mmin = np.minimum(LU, LV)
    mg = []
    for gname in GAS_SCEN:
        s = gas[str(gname)]
        for vth in VTH:
            for f in TARGETS:
                k = int(math.ceil(f * n))          # need >= k events with min lead >= Q
                srt = np.sort(mmin)[::-1]
                Qf = float(srt[k - 1]) if k <= n else float("nan")
                bs = []
                for _ in range(NBOOT):
                    x = np.sort(mmin[rng.integers(0, n, n)])[::-1]
                    bs.append(x[k - 1])
                Qlo, Qhi = np.percentile(bs, [15.865, 84.135])
                gmin = vth / (s * Qf) if Qf > 0 else float("inf")
                nearest = next((g for g in VMM_SETTINGS if g >= gmin - 1e-12), None)
                mg.append(dict(gas=str(gname), threshold_mV=vth, target_both=f, Q_needed_fC_native=Qf,
                               Q_needed_lo68=float(Qlo), Q_needed_hi68=float(Qhi), min_gain_mV_per_fC=gmin,
                               min_gain_lo68=vth / (s * Qhi) if Qhi > 0 else float("inf"),
                               min_gain_hi68=vth / (s * Qlo) if Qlo > 0 else float("inf"),
                               nearest_VMM_setting=nearest if nearest is not None else "none<=16",
                               reachable_with_VMM=nearest is not None))
    MG = pd.DataFrame(mg)
    MG.to_csv(out / "min_gain.csv", index=False)

    # ---------------- Stage E: parallax v_eff per plane, cross-validated correction
    def veff(r, g):
        ok = np.isfinite(r) & np.isfinite(g)
        if ok.sum() < 10 or (g[ok] ** 2).sum() == 0:
            return float("nan"), float("nan"), int(ok.sum())
        v = float((r[ok] * g[ok]).sum() / (g[ok] ** 2).sum())
        se = float(math.sqrt(((r[ok] - v * g[ok]) ** 2).sum() / max(ok.sum() - 1, 1) / (g[ok] ** 2).sum()))
        return v, se, int(ok.sum())

    gU, gV = T.g_U.to_numpy(), T.g_V.to_numpy()
    half = np.array([int(hashlib.sha256(e.encode()).hexdigest(), 16) % 2 for e in events], bool)
    par = []

    def parallax_rows(label, dU, dV, acc, extra):
        rows = []
        for p, d, g in (("U", dU, gU), ("V", dV, gV)):
            v, se, nn = veff(np.where(acc, d, np.nan), g)
            rows.append(dict(label=label, plane=p, v_eff_mm=v, v_eff_err_mm=se, n=nn, **extra))
        # 2-fold cross-validated correction: fit on one half, apply to the other
        cU, cV = np.full(n, np.nan), np.full(n, np.nan)
        for h in (False, True):
            fitm, appm = acc & (half == h), acc & (half != h)
            vU, _, _ = veff(np.where(fitm, dU, np.nan), gU)
            vV, _, _ = veff(np.where(fitm, dV, np.nan), gV)
            cU[appm] = dU[appm] - vU * gU[appm]
            cV[appm] = dV[appm] - vV * gV[appm]
        before_w, before_u = 0.85 * (dU + dV), 8.5 * (dV - dU)
        after_w, after_u = 0.85 * (cU + cV), 8.5 * (cV - cU)
        corr = dict(label=label, plane="uw", n=int(acc.sum()), **extra)
        for nm, x in (("u_before", before_u[acc]), ("w_before", before_w[acc]),
                      ("u_after_cv", after_u[acc]), ("w_after_cv", after_w[acc])):
            st = rstats(x)
            corr[f"{nm}_sigma68"], corr[f"{nm}_rms"], corr[f"{nm}_mean"] = st.get("sigma68"), st.get("rms"), st.get("mean")
        rows.append(corr)
        return rows

    for Tn in (100, 500):
        dU, dV, _, _ = residuals(icen[Tn])
        par += parallax_rows(f"integrated_charge_{Tn}ns", dU, dV, np.isfinite(dU) & np.isfinite(dV),
                             dict(Q_cut_fC=0.0, neighbours="n/a", cluster_size="all", theta_w="all"))
    par += parallax_rows("vmm_peak_unthresholded", dUr, dVr, accr, dict(Q_cut_fC=0.0, neighbours="unthresholded",
                                                                       cluster_size="all", theta_w="all"))
    tw_edges = (0, 5, 10, 20, 90)
    for q in list(QGRID[::4]) + [x / 3.0 for x in VTH]:
        for nbm in (False, True):
            c = clusters(P, q, nbm)
            b = detection(q)[3]
            dU, dV, _, _ = residuals(c["cen"])
            extra = dict(Q_cut_fC=float(q), neighbours=nbm, cluster_size="all", theta_w="all")
            par += parallax_rows("vmm_peak", dU, dV, b, extra)
            if q in [x / 3.0 for x in VTH]:
                szU, szV = c["size"][0::2], c["size"][1::2]
                for lab, m in (("1", (szU == 1) & (szV == 1)), ("2", (szU == 2) & (szV == 2)), ("3", (szU == 3) & (szV == 3)),
                               (">=4", (szU >= 4) & (szV >= 4))):
                    par += parallax_rows("vmm_peak", dU, dV, b & m, dict(extra, cluster_size=lab))
                for lo, hi in zip(tw_edges[:-1], tw_edges[1:]):
                    m = (T.abs_theta_w_deg.to_numpy() >= lo) & (T.abs_theta_w_deg.to_numpy() < hi)
                    par += parallax_rows("vmm_peak", dU, dV, b & m, dict(extra, theta_w=f"{lo}-{hi}"))
    PA = pd.DataFrame(par)
    PA.to_csv(out / "parallax.csv", index=False)

    # ---------------- resolution versus cluster size / angle / anode distance / strip phase (experimental settings)
    dep = []
    for (vth, nbm), (res, cl, acc, resid) in keep.items():
        dU, dV, dw, du = resid
        szU, szV = cl["size"][0::2], cl["size"][1::2]
        bins = [("cluster_size_U_and_V", "1", (szU == 1) & (szV == 1)), ("cluster_size_U_and_V", "2", (szU == 2) & (szV == 2)),
                ("cluster_size_U_and_V", "3", (szU == 3) & (szV == 3)), ("cluster_size_U_and_V", ">=4", (szU >= 4) & (szV >= 4)),
                ("cluster_size_U_and_V", "mixed", szU != szV)]
        for lo, hi in zip(tw_edges[:-1], tw_edges[1:]):
            m = (T.abs_theta_w_deg.to_numpy() >= lo) & (T.abs_theta_w_deg.to_numpy() < hi)
            bins.append(("abs_theta_w_deg", f"{lo}-{hi}", m))
        for lo, hi in ((0, .5), (.5, 1.), (1., 1.51)):
            m = (T.abs_d_anode_mm.to_numpy() >= lo) & (T.abs_d_anode_mm.to_numpy() < hi)
            bins.append(("abs_d_anode_mm", f"{lo}-{hi}", m))
        for lo, hi in ((0, .125), (.125, .25), (.25, .375), (.375, .51)):
            m = (np.abs(T.phase_U.to_numpy()) >= lo) & (np.abs(T.phase_U.to_numpy()) < hi)
            bins.append(("abs_strip_phase_U", f"{lo}-{hi}", m))
        for var, lab, m in bins:
            sub = acc & m
            row = dict(threshold_mV=vth, gain_mV_per_fC=3.0, neighbours=nbm, variable=var, bin=lab, n=int(sub.sum()))
            for nm, x in (("u", du), ("w", dw)):
                st = rstats(x[sub])
                row[f"{nm}_sigma68"], row[f"{nm}_rms"], row[f"{nm}_mean"] = st.get("sigma68"), st.get("rms"), st.get("mean")
            dep.append(row)
    pd.DataFrame(dep).to_csv(out / "resolution_dependence.csv", index=False)

    # ---------------- per-event paired table (experimental settings, both modes) + leading amplitudes
    for (vth, nbm), (res, cl, acc, resid) in keep.items():
        tag = f"{int(vth)}mV_{'nb' if nbm else 'ind'}"
        dU, dV, dw, du = resid
        T[f"acc_{tag}"] = acc
        T[f"size_U_{tag}"], T[f"size_V_{tag}"] = cl["size"][0::2], cl["size"][1::2]
        T[f"ncl_U_{tag}"], T[f"ncl_V_{tag}"] = cl["ncl"][0::2], cl["ncl"][1::2]
        T[f"res_u_mm_{tag}"], T[f"res_w_mm_{tag}"] = np.where(acc, du, np.nan), np.where(acc, dw, np.nan)
    T["res_u_mm_unthr"], T["res_w_mm_unthr"] = dur, dwr
    for Tn in (100, 500):
        dU, dV, dw, du = residuals(icen[Tn])
        T[f"res_u_mm_Q{Tn}"], T[f"res_w_mm_Q{Tn}"] = du, dw
    T.to_csv(out / "per_event.csv")

    summary = dict(version=VERSION, sample=a.sample_name, replay=str(rep_dir), replay_manifest=man.get("inputs"),
                   replay_git_commit=man.get("git_commit"), run=str(run), extract=str(ext), events=n, gates=gates,
                   gas_gain=gain, q_common_curve_fC=qcommon, n_common_curve=int(sub_c.sum()),
                   eps_rel=EPS_REL, cluster_rule="contiguous recorded strips with amplitude > eps; selected cluster = "
                   "largest summed amplitude, exact tie -> the cluster holding the leading strip; no truth used",
                   neighbour_rule="immediate physical neighbours (label +-1, same contiguous window) of independently "
                   "triggered strips; non-recursive; forced strips never establish detection; forced strips with "
                   "amplitude <= eps are recorded-empty and excluded from clusters",
                   unthresholded_reference="all channels with peak > 1e-6 x the plane's largest |peak|; stability vs "
                   f"1e-3: max centroid change {stab:.3g} strips",
                   slope_sources=T.slope_source.value_counts().to_dict(),
                   wall_s=round(time.time() - t0, 1))
    (out / "summary.json").write_text(json.dumps(summary, indent=1, default=float))
    (out / "gates.json").write_text(json.dumps(gates, indent=1))
    write_root_inputs(out, T, PC, CU, MG, PA)
    plots(out, T, PC, CU, MG, PA, pd.DataFrame(common_rows), ref, gas, P, events, keep)
    print(f"ANALYZE done ({summary['wall_s']} s) -> {out}", file=sys.stderr)


def write_root_inputs(out, T, PC, CU, MG, PA):
    """Whitespace tables with a ROOT TTree::ReadFile descriptor line (all numeric) for vmm_performance_root.C."""
    import pandas as pd
    d = out / "root_inputs"
    d.mkdir()

    def num(df):
        df = df.copy()
        for c in df.columns:
            if df[c].dtype == bool:
                df[c] = df[c].astype(int)
            elif df[c].dtype == object:
                if c == "gas":
                    df[c] = df[c].map(lambda x: 0.0 if x in ("native", "any") else float(x))
                elif c == "neighbours":
                    df[c] = df[c].map(lambda x: 1.0 if x in (True, "True") else (0.0 if x in (False, "False") else -1.0))
                else:
                    df = df.drop(columns=c)
        return df.apply(pd.to_numeric, errors="coerce").fillna(-999.0)

    TE = T.reset_index(drop=True)
    TE.insert(0, "event_index", np.arange(len(TE)))
    for name, df in (("per_event", TE), ("per_config", PC), ("curves", CU), ("min_gain", MG)):
        x = num(df)
        x.columns = [c.replace(">", "ge").replace("-", "_").replace(".", "p") for c in x.columns]
        with open(d / f"{name}.txt", "w") as f:
            f.write(":".join(f"{c}/D" for c in x.columns) + "\n")
            x.to_csv(f, sep=" ", header=False, index=False, float_format="%.10g")


# ------------------------------------------------------------------------------------------------ plots
COL = dict(native="black", **{"50000.0": "#2E7D32", "80000.0": "#7B3FA0"})
PLANE = dict(U="#C62828", V="#1F5FBF")


def style(plt):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 12, "axes.edgecolor": "black", "axes.labelcolor": "black",
                         "axes.titlesize": 12, "axes.linewidth": 1.0, "xtick.direction": "in", "ytick.direction": "in",
                         "xtick.top": True, "ytick.right": True, "xtick.minor.visible": True, "ytick.minor.visible": True,
                         "legend.frameon": False, "legend.fontsize": 10, "savefig.dpi": 160, "figure.dpi": 100})


def tag(ax, text="NA60+ MWPC simulation", sub="977 muons, linear VMM3a, Tp = 200 ns, no noise", y=0.96):
    ax.text(0.03, y, text, transform=ax.transAxes, fontsize=11, fontweight="bold", va="top")
    ax.text(0.03, y - 0.055, sub, transform=ax.transAxes, fontsize=9, va="top")


def plots(out, T, PC, CU, MG, PA, CS, ref, gas, P, events, keep):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib missing: no figures", file=sys.stderr)
        return
    style(plt)
    fd = out / "figures"
    fd.mkdir()
    sub = f"{len(events)} muons, linear VMM3a, Tp = 200 ns, no noise"

    def save(fig, name):
        fig.tight_layout()
        fig.savefig(fd / f"{name}.png")
        fig.savefig(fd / f"{name}.pdf")
        plt.close(fig)

    # 1 leading-strip amplitude distributions at 3 mV/fC, three gas gains, thresholds marked
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.4), sharey=True)
    bins = np.geomspace(1, 2000, 60)
    for k, p in enumerate("UV"):
        L = T[f"lead_{p}_fC"].to_numpy()
        for gname, s in gas.items():
            ax[k].hist(3.0 * s * L, bins=bins, histtype="step", lw=1.6, color=COL[gname],
                       label=("native gain" if gname == "native" else f"gas gain {float(gname):,.0f}"))
        for v in (40, 60, 80):
            ax[k].axvline(v, color="0.4", ls="--", lw=1)
        ax[k].set_xscale("log")
        ax[k].set_xlabel(f"leading {p}-strip peak at 3 mV/fC (mV)")
        tag(ax[k], sub=sub)
        ax[k].legend(loc="center right")
    ax[0].set_ylabel("muons")
    ax[0].set_ylim(0, None)
    save(fig, "01_leading_strip_amplitude")
    # 2 detection fraction vs effective threshold
    c0 = CU[CU.neighbours == False]
    fig, ax = plt.subplots(figsize=(6.6, 4.6))
    for col, lab, cc in (("U", "U plane", PLANE["U"]), ("V", "V plane", PLANE["V"]), ("either", "either", "0.5"), ("both", "both", "black")):
        ax.plot(c0.Q_cut_fC, c0[f"{col}_frac"], color=cc, lw=1.8, label=lab)
        ax.fill_between(c0.Q_cut_fC, c0[f"{col}_lo68"], c0[f"{col}_hi68"], color=cc, alpha=0.18, lw=0)
    for v in (40, 60, 80):
        ax.axvline(v / 3.0, color="0.4", ls="--", lw=1)
        ax.text(v / 3.0 * 0.97, 0.62, f"{v} mV @ 3 mV/fC", fontsize=8, ha="right", va="center", rotation=90, color="0.3")
    ax.set_xscale("log")
    ax.set_xlabel(r"effective threshold $Q_{cut}$ on native channel peaks (fC-equivalent)")
    ax.set_ylabel("detection fraction")
    ax.set_ylim(0, 1.05)
    tag(ax, sub=sub, y=0.25)
    ax.legend(loc="lower left", bbox_to_anchor=(0.0, 0.28))
    save(fig, "02_detection_vs_qcut")
    # 3 both-plane fraction vs electronics gain, per gas gain and threshold
    fig, ax = plt.subplots(1, 3, figsize=(14, 4.4), sharey=True)
    pcs = PC[PC.neighbours == False]
    for k, vth in enumerate((40.0, 60.0, 80.0)):
        for gname in gas:
            d = pcs[(pcs.gas == gname) & (pcs.threshold_mV == vth)].sort_values("gain_mV_per_fC")
            ax[k].errorbar(d.gain_mV_per_fC, d.both_frac, yerr=[np.clip(d.both_frac - d.both_lo68, 0, None), np.clip(d.both_hi68 - d.both_frac, 0, None)],
                           marker="o", ms=4, color=COL[gname], lw=1.5, capsize=2,
                           label=("native" if gname == "native" else f"{float(gname):,.0f}"))
        for f in (0.9, 0.95, 0.99):
            ax[k].axhline(f, color="0.7", lw=0.8, ls=":")
        ax[k].axvline(3.0, color="0.4", ls="--", lw=1)
        ax[k].set_xscale("log")
        ax[k].set_xticks(SCAN_GAINS)
        ax[k].set_xticklabels([f"{g:g}" for g in SCAN_GAINS])
        ax[k].set_xlabel("electronics gain (mV/fC)")
        ax[k].set_title(f"threshold {vth:g} mV", loc="left")
        ax[k].legend(title="gas gain", loc="lower right")
    ax[0].set_ylabel("both-plane detection fraction")
    ax[0].set_ylim(0, 1.03)
    save(fig, "03_both_vs_electronics_gain")
    # 4 heatmaps
    fig, ax = plt.subplots(1, 3, figsize=(14, 3.8))
    for k, gname in enumerate(gas):
        d = pcs[pcs.gas == gname].pivot(index="threshold_mV", columns="gain_mV_per_fC", values="both_frac")
        im = ax[k].imshow(d.to_numpy(), origin="lower", aspect="auto", cmap="Greys", vmin=0, vmax=1)
        for i in range(d.shape[0]):
            for j in range(d.shape[1]):
                val = d.to_numpy()[i, j]
                ax[k].text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=8, color="white" if val > 0.6 else "black")
        ax[k].set_xticks(range(d.shape[1]))
        ax[k].set_xticklabels([f"{g:g}" for g in d.columns])
        ax[k].set_yticks(range(d.shape[0]))
        ax[k].set_yticklabels([f"{t:g}" for t in d.index])
        ax[k].set_xlabel("electronics gain (mV/fC)")
        ax[k].set_title("native gas gain" if gname == "native" else f"gas gain {float(gname):,.0f}", loc="left")
    ax[0].set_ylabel("threshold (mV)")
    fig.colorbar(im, ax=ax, shrink=0.8, label="both-plane fraction")
    fig.savefig(fd / "04_both_heatmaps.png")
    fig.savefig(fd / "04_both_heatmaps.pdf")
    plt.close(fig)
    # 5/6 cluster size and single-strip fraction vs Q_cut
    for name, col, ylab in (("05_cluster_size_vs_qcut", "mean_cluster_size", "mean selected cluster size (strips)"),
                            ("06_single_strip_vs_qcut", "single_strip_cluster_frac", "single-strip cluster fraction")):
        fig, ax = plt.subplots(figsize=(6.6, 4.6))
        for nbm, ls, lab in ((False, "-", "triggered strips only"), (True, "--", "+ immediate neighbours")):
            d = CU[CU.neighbours == nbm]
            ax.plot(d.Q_cut_fC, d[col], ls, color="black", lw=1.8, label=lab)
        for v in (40, 60, 80):
            ax.axvline(v / 3.0, color="0.4", ls="--", lw=1)
        ax.set_xscale("log")
        ax.set_xlabel(r"effective threshold $Q_{cut}$ (fC-equivalent)")
        ax.set_ylabel(ylab)
        tag(ax, sub=sub)
        ax.legend(loc="center right")
        save(fig, name)
    # 7 resolution in u, w vs Q_cut (own accepted and common subset)
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.4))
    for k, crd in enumerate(("u", "w")):
        for nbm, ls, lab in ((False, "-", "triggered only"), (True, "--", "+ neighbours")):
            d = CU[CU.neighbours == nbm]
            ax[k].plot(d.Q_cut_fC, d[f"{crd}_sigma68"], ls, color="black", lw=1.8, label=f"{lab}, own accepted")
            ax[k].plot(d.Q_cut_fC, d[f"{crd}_sigma68_common"], ls, color="#C62828", lw=1.4, label=f"{lab}, common subset")
        ax[k].axhline(ref[f"{crd}_sigma68"], color="0.5", lw=1, ls=":", label="unthresholded peaks")
        for v in (40, 60, 80):
            ax[k].axvline(v / 3.0, color="0.4", ls="--", lw=1)
        ax[k].set_xscale("log")
        ax[k].set_xlabel(r"effective threshold $Q_{cut}$ (fC-equivalent)")
        ax[k].set_ylabel(f"$\\sigma_{{68}}$ of {crd} residual (mm)")
        tag(ax[k], sub=sub)
        ax[k].legend(loc="center left", fontsize=8)
    save(fig, "07_resolution_vs_qcut")
    # 8 resolution vs detection fraction
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.4))
    for k, crd in enumerate(("u", "w")):
        for nbm, ls, lab in ((False, "-", "triggered only"), (True, "--", "+ neighbours")):
            d = CU[CU.neighbours == nbm]
            ax[k].plot(d.both_frac, d[f"{crd}_sigma68"], ls, color="black", lw=1.8, label=lab)
        ax[k].set_xlabel("both-plane detection fraction")
        ax[k].set_ylabel(f"$\\sigma_{{68}}$ of {crd} residual (mm)")
        tag(ax[k], sub=sub)
        ax[k].legend(loc="center right")
    save(fig, "08_resolution_vs_detection")
    # 9 residual distributions at the experimental settings, with and without neighbours
    fig, ax = plt.subplots(2, 3, figsize=(14, 7.2))
    for j, vth in enumerate((40, 60, 80)):
        for i, crd in enumerate(("u", "w")):
            rng_ = 3.0 if crd == "u" else 0.6
            b = np.linspace(-rng_, rng_, 61)
            for nbm, cc, lab in (("ind", "black", "triggered only"), ("nb", "#C62828", "+ neighbours")):
                x = T[f"res_{crd}_mm_{vth}mV_{nbm}"].dropna()
                ax[i, j].hist(np.clip(x, -rng_, rng_), bins=b, histtype="step", color=cc, lw=1.6, label=f"{lab} (N={len(x)})")
            ax[i, j].set_xlabel(f"{crd} residual (mm)")
            ax[i, j].set_title(f"{vth} mV at 3 mV/fC, native gain", loc="left")
            ax[i, j].legend(loc="upper right", fontsize=8)
    save(fig, "09_residuals_neighbours")
    # 10 effective depth vs Q_cut
    d = PA[(PA.label == "vmm_peak") & (PA.cluster_size == "all") & (PA.theta_w == "all") & (PA.plane.isin(["U", "V"]))]
    fig, ax = plt.subplots(figsize=(6.6, 4.6))
    for p in "UV":
        for nbm, ls, mk in ((False, "-", "o"), (True, "--", "s")):
            e = d[(d.plane == p) & (d.neighbours == nbm)].sort_values("Q_cut_fC")
            ax.errorbar(e.Q_cut_fC, e.v_eff_mm, yerr=e.v_eff_err_mm, color=PLANE[p], ls=ls, marker=mk, ms=4, capsize=2,
                        label=f"{p}, {'+ neighbours' if nbm else 'triggered only'}")
    for lab, ls in (("integrated_charge_100ns", ":"), ("integrated_charge_500ns", "-.")):
        for p in "UV":
            e = PA[(PA.label == lab) & (PA.plane == p)]
            if len(e):
                ax.axhline(float(e.v_eff_mm.iloc[0]), color=PLANE[p], ls=ls, lw=1)
    ax.axhline(0, color="0.6", lw=0.8)
    ax.set_xscale("log")
    ax.set_xlabel(r"effective threshold $Q_{cut}$ (fC-equivalent)")
    ax.set_ylabel(r"effective measurement depth $v_{eff}$ (mm)")
    tag(ax, sub=sub)
    ax.text(0.97, 0.04, "horizontal lines: integrated charge to 100 ns (dotted), 500 ns (dash-dot)", transform=ax.transAxes,
            fontsize=8, ha="right")
    ax.legend(loc="center", fontsize=8)
    save(fig, "10_veff_vs_qcut")
    # 11 example event: strip peaks, survivors and centroids
    ex = "muon_0587" if "muon_0587" in events else events[0]
    i = events.index(ex)
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.4))
    for k, p in enumerate("UV"):
        r = 2 * i + k
        m = P.ex[r]
        lab, A = P.lab[r][m], P.A[r][m] * 3.0
        ax[k].bar(lab, A, color="0.8", edgecolor="black", width=0.85, label="channel peak (3 mV/fC, native)")
        x_true = T.loc[ex, f"x_{p}"]
        ax[k].axvline(x_true, color="black", lw=1.5, label="track at mid-gap (truth)")
        cu = T.loc[ex, f"unthr_cen_{p}"]
        ax[k].axvline(cu, color="0.5", lw=1.2, ls=":", label=f"unthresholded centroid")
        for vth, cc in ((40, "#C62828"), (60, "#E67E22"), (80, "#7B3FA0")):
            ax[k].axhline(vth, color=cc, lw=1, ls="--")
            for nbm, ls in ((False, "-"), (True, "--")):
                cl = keep[(float(vth), nbm)][1]
                if np.isfinite(cl["cen"][r]):
                    ax[k].axvline(cl["cen"][r], color=cc, lw=1.2, ls=ls)
        ax[k].set_xlabel(f"{p} strip label")
        ax[k].set_ylabel("peak (mV)")
        ax[k].set_title(f"{ex}, {p} plane (dashed horizontals: 40/60/80 mV)", loc="left")
        ax[k].legend(loc="upper right", fontsize=8)
    save(fig, "11_example_event")


# ------------------------------------------------------------------------------------------------ first peak
def cmd_firstpeak(a):
    import pandas as pd
    V = load("vmm_replay_c33", HERE / "vmm_replay_c33.py")
    M = V.repo_reader()
    out = fresh(a.out)
    R = M.Run(Path(a.run).expanduser())
    acc = R.accepted()
    if a.events:
        acc = acc.iloc[: a.events]
    qset = (1.0, 2.0, 5.0, 40 / 6.0, 40 / 3.0, 20.0, 80 / 3.0)
    rows = []
    stats = {q: dict(n=0, amp_diff_gt_1pct=0, amp_diff_gt_0p1pct=0, time_diff_gt_5ns=0, max_rel=0.0) for q in qset}
    cross = {q: [] for q in qset}
    for row in acc.itertuples(index=False):
        w = R.waves(row)
        for p in "UV":
            labels, I, E = w[p]
            x = I + E
            t1, y1 = V.shape_binned(x, V.vmm_step, "vmm", TP, 1.0)
            t4, y4 = V.shape_binned(x, V.vmm_step, "vmm", TP, 0.25)
            for k in range(len(x)):
                y = y1[k]
                gmax = float(y.max())
                for q in qset:
                    if gmax < q:
                        continue
                    i0 = int(np.argmax(y >= q))
                    j = i0
                    while j + 1 < len(y) and y[j + 1] >= y[j]:
                        j += 1
                    first = float(y[j])
                    rel = (gmax - first) / gmax
                    st = stats[q]
                    st["n"] += 1
                    st["amp_diff_gt_1pct"] += rel > 0.01
                    st["amp_diff_gt_0p1pct"] += rel > 0.001
                    st["time_diff_gt_5ns"] += abs(t1[j] - t1[int(np.argmax(y))]) > 5.0
                    st["max_rel"] = max(st["max_rel"], rel)
                    # threshold-crossing time by linear interpolation, 1 ns vs 0.25 ns meshes (separate question)
                    def tcross(t, yy):
                        ii = int(np.argmax(yy >= q))
                        if ii == 0:
                            return float(t[0])
                        return float(t[ii - 1] + (q - yy[ii - 1]) * (t[ii] - t[ii - 1]) / (yy[ii] - yy[ii - 1]))
                    cross[q].append(tcross(t1, y) - tcross(t4, y4[k]))
                    if rel > 0.01:
                        rows.append(dict(event=row.id, plane=p, strip=int(labels[k]), Q_cut_fC=q, global_peak=gmax,
                                         first_peak=first, rel_diff=rel, t_global=float(t1[int(np.argmax(y))]), t_first=float(t1[j])))
    res = []
    for q in qset:
        st = stats[q]
        dtc = np.abs(np.array(cross[q])) if cross[q] else np.array([np.nan])
        res.append(dict(Q_cut_fC=q, channels_above=st["n"],
                        frac_first_peak_lower_gt_1pct=st["amp_diff_gt_1pct"] / max(st["n"], 1),
                        frac_first_peak_lower_gt_0p1pct=st["amp_diff_gt_0p1pct"] / max(st["n"], 1),
                        frac_peak_time_diff_gt_5ns=st["time_diff_gt_5ns"] / max(st["n"], 1), max_rel_diff=st["max_rel"],
                        crossing_time_1ns_vs_0p25ns_median_ns=float(np.median(dtc)),
                        crossing_time_1ns_vs_0p25ns_p99_ns=float(np.percentile(dtc, 99)),
                        crossing_time_1ns_vs_0p25ns_max_ns=float(np.max(dtc))))
    pd.DataFrame(res).to_csv(out / "firstpeak_summary.csv", index=False)
    pd.DataFrame(rows).to_csv(out / "firstpeak_differences.csv", index=False)
    print(pd.DataFrame(res).to_string(index=False), file=sys.stderr)


# ------------------------------------------------------------------------------------------------ occupancy
def cmd_occupancy(a):
    import pandas as pd
    out = fresh(a.out)
    bank = Path(a.bank).expanduser()
    cols = ["event", "track_id", "det_id", "station", "u_in_mm", "u_out_mm", "w_in_mm", "w_out_mm", "pdg", "edep_eV",
            "mother_track_id"]
    X = pd.read_csv(bank, usecols=cols)
    X = X[X.edep_eV > 0].copy()
    tan, pitch = 0.1, 1.7
    um, wm = 0.5 * (X.u_in_mm + X.u_out_mm), 0.5 * (X.w_in_mm + X.w_out_mm)
    X["xU"], X["xV"] = (wm - tan * um) / pitch, (wm + tan * um) / pitch
    # ancestry within each collision from every gas-crossing track (tracks that never reach gas are not in the bank,
    # so a chain broken by such a track is treated as independent: conservative for "own secondaries")
    mother = {(e, t): m for e, t, m in zip(X.event, X.track_id, X.mother_track_id)}

    def descends(e, t, anc, depth=50):
        while depth > 0:
            m = mother.get((e, t))
            if m is None or m < 0:
                return False
            if m == anc:
                return True
            t, depth = m, depth - 1
        return False

    rows = []
    for (ev, det), g in X.groupby(["event", "det_id"]):
        mu = g[g.pdg.abs() == 13]
        if mu.empty:
            continue
        for r in mu.itertuples(index=False):
            o = g[g.track_id != r.track_id]
            own = np.array([descends(ev, t, r.track_id) for t in o.track_id], bool) if len(o) else np.zeros(0, bool)
            rec = dict(event=ev, det_id=det, station=r.station, pdg=r.pdg, n_other=len(o), n_own_secondaries=int(own.sum()),
                       n_independent=int((~own).sum()))
            for nm, m in (("any", np.ones(len(o), bool)), ("indep", ~own), ("own", own)):
                if m.any():
                    oo = o[m]
                    dU, dV = np.abs(oo.xU.to_numpy() - r.xU), np.abs(oo.xV.to_numpy() - r.xV)
                    dm = np.maximum(dU, dV)
                    j = int(np.argmin(dm))
                    rec.update({f"dmax_{nm}": float(dm[j]), f"nearest_pdg_{nm}": int(oo.pdg.iloc[j])})
                else:
                    rec.update({f"dmax_{nm}": np.inf, f"nearest_pdg_{nm}": 0})
            rows.append(rec)
    D = pd.DataFrame(rows)
    D["dmax"], D["nearest_pdg"] = D.dmax_any, D.nearest_pdg_any
    D.to_csv(out / "muon_neighbours.csv", index=False)
    summ = []
    for st, g in [("all", D)] + [(str(s), d) for s, d in D.groupby("station")]:
        row = dict(station=st, muon_crossings=len(g), with_other_particle_in_chamber=float((g.n_other > 0).mean()),
                   with_independent_particle_in_chamber=float((g.n_independent > 0).mean()),
                   with_own_secondary_in_chamber=float((g.n_own_secondaries > 0).mean()))
        for k in (1, 2, 3, 5, 10):
            row[f"other_within_{k}_strips_both_planes"] = float((g.dmax_any <= k).mean())
            row[f"independent_within_{k}_strips_both_planes"] = float((g.dmax_indep <= k).mean())
            row[f"own_secondary_within_{k}_strips_both_planes"] = float((g.dmax_own <= k).mean())
        summ.append(row)
    S = pd.DataFrame(summ)
    S.to_csv(out / "occupancy_summary.csv", index=False)
    near = {"any": D[D.dmax_any <= 3].nearest_pdg_any.value_counts().head(8).to_dict(),
            "independent": D[D.dmax_indep <= 3].nearest_pdg_indep.value_counts().head(8).to_dict(),
            "own_secondaries": D[D.dmax_own <= 3].nearest_pdg_own.value_counts().head(8).to_dict()}
    (out / "occupancy.json").write_text(json.dumps(dict(
        bank=str(bank), bank_sha256=sha256(bank), note="147 complete parametric Pb-Pb collisions at 40 AGeV (pi, K, p cocktail"
        " + forced J/psi, FTFP_BERT transport); one collision per event, no pile-up from other collisions in the shaping "
        "window, not rate calibrated; geometric proximity at mid-gap only, no signal simulated. 'own secondaries' = tracks "
        "descending from the muon itself among gas-crossing tracks (e.g. Geant4 delta electrons above the production cut); "
        "Heed already generates the muon's delta electrons in the gas, so these overlap with the muon's own simulated signal",
        nearest_pdg_within_3_strips=near,
        summary=summ), indent=1, default=float))
    print(S.to_string(index=False), file=sys.stderr)


# ------------------------------------------------------------------------------------------------ self-test
def write_synthetic(d, rng, n=400, veff_true=(0.36, -0.36)):
    """Run + extract + replay folders with known truth: channel peaks follow a Gaussian strip profile centred on the
    track displaced by v_eff x g (parallax), amplitudes ~ exponential charge; waveforms consistent with the peaks."""
    import pandas as pd
    V = load("vmm_replay_c33", HERE / "vmm_replay_c33.py")
    run, ext = d / "run", d / "extract"
    ext.mkdir(parents=True)
    ids = V.write_synthetic_run(run, rng, n)
    ev = pd.read_csv(run / "events.csv", dtype={"id": str}, keep_default_na=False)
    # truth: put the track where the synthetic profile is centred (label centre c), with slopes and parallax
    M = V.repo_reader()
    R = M.Run(run)
    for r in R.accepted().itertuples(index=False):
        w = R.waves(r)
        q = {p: w[p][1].sum(1) for p in "UV"}
        cen = {p: float((w[p][0] * np.clip(q[p], 0, None)).sum() / np.clip(q[p], 0, None).sum()) for p in "UV"}
        dw_dv, du_dv = rng.normal(0, 0.25), rng.normal(0, 0.1)
        gU, gV = (dw_dv - 0.1 * du_dv) / 1.7, (dw_dv + 0.1 * du_dv) / 1.7
        xU, xV = cen["U"] - veff_true[0] * gU, cen["V"] - veff_true[1] * gV
        # invert x = (w -/+ tan u)/pitch
        w_mid, u_mid = 1.7 * (xU + xV) / 2, 1.7 * (xV - xU) / 0.2
        e = {"u_in_mm": u_mid - 3 * du_dv, "u_out_mm": u_mid + 3 * du_dv, "w_in_mm": w_mid - 3 * dw_dv, "w_out_mm": w_mid + 3 * dw_dv,
             "v_in_mm": -3.0, "v_out_mm": 3.0, "theta_u_deg": math.degrees(math.atan(du_dv)), "theta_w_deg": math.degrees(math.atan(dw_dv)),
             "momentum_GeV": 5.0, "n_primaries": int(ev.set_index("id").loc[r.id, "n_primaries"]), "n_primaries_zero_ions": 0,
             "ion_births_exact": int(round(float(ev.set_index("id").loc[r.id, "charge_fC"]) / E_FC))}
        f = {"patch_shift_cm": 0.0, "stereo_tan": 0.1, "strip_pitch_mm": 1.7}
        (ext / f"{r.id}.event.json").write_text(json.dumps(e))
        (ext / f"{r.id}.frame.json").write_text(json.dumps(f))
    rep = d / "replay"
    import argparse as ap_
    V.cmd_replay(ap_.Namespace(run=str(run), out=str(rep), tp="200", step=1.0, events=",".join(ids), filters="vmm",
                               expect_events=0, allow_bounded=False))
    return run, ext, rep, ids


def cmd_selftest(a):
    import tempfile
    import pandas as pd
    ok = True

    def check(c, msg):
        nonlocal ok
        print(("PASS " if c else "FAIL ") + msg, file=sys.stderr)
        ok &= bool(c)

    rng = np.random.default_rng(7)
    # unit tests of the cluster logic on a hand-made plane
    cp = pd.DataFrame(dict(event=["e"] * 9 + ["e"] * 3, plane=["U"] * 9 + ["V"] * 3,
                           strip=list(range(10, 19)) + [5, 6, 7],
                           peak_fC_eq=[0.0, 1.0, 9.0, 2.0, 0.0, 0.0, 6.0, 1e-9, 0.5] + [3.0, -0.1, 4.0],
                           filter="vmm", tp_ns=200.0, step_ns=1.0))
    P = Planes(cp, ["e"])
    c = clusters(P, 5.0, False)
    check(list(c["n_trig"]) == [2, 0] and c["ncl"][0] == 2 and c["size"][0] == 1 and abs(c["cen"][0] - 12) < 1e-12,
          "independent: two separated triggered strips -> two clusters, larger one selected (strip 12)")
    c = clusters(P, 5.0, True)
    check(c["n_forced"][0] == 4 and c["n_forced_empty"][0] == 2 and c["size"][0] == 3
          and abs(c["cen"][0] - (11 * 1 + 12 * 9 + 13 * 2) / 12) < 1e-12,
          "neighbours: 4 forced (2 empty: zero and 1e-9 below eps), selected cluster 11-13, centroid weighted")
    check(c["trig"][0].sum() == 2, "forced strips never trigger further neighbours (non-recursive)")
    c = clusters(P, 3.5, True)
    check(c["ncl"][1] == 1 and c["size"][1] == 1 and c["n_forced"][1] == 1 and c["n_forced_empty"][1] == 1,
          "negative neighbour is recorded-empty, not a hit")
    check(P.lead[0] == 9.0 and P.lead[1] == 4.0, "plane lead = largest channel")
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        run, ext, rep, ids = write_synthetic(td, rng, 300)
        o = td / "ana"
        cmd_analyze(argparse.Namespace(replay=str(rep), run=str(run), extract=str(ext), out=str(o), strips_ref="",
                                       sample_name="synthetic", nominal_gate=False))
        S = json.loads((o / "summary.json").read_text())
        check(all(g["pass_"] for g in S["gates"].values()), f"all {len(S['gates'])} gates pass on the synthetic sample")
        PA = pd.read_csv(o / "parallax.csv")
        pv = PA[(PA.label == "vmm_peak_unthresholded") & (PA.plane.isin(["U", "V"]))]
        vu, vv = float(pv[pv.plane == "U"].v_eff_mm.iloc[0]), float(pv[pv.plane == "V"].v_eff_mm.iloc[0])
        q1 = PA[(PA.label == "integrated_charge_100ns") & (PA.plane == "U")].v_eff_mm.iloc[0]
        check(abs(q1 - 0.36) < 0.05, f"integrated-charge v_eff U recovers the injected parallax: {q1:.3f} mm (0.36)")
        check(abs(vu - 0.36) < 0.1 and abs(vv + 0.36) < 0.1, f"VMM-peak v_eff U/V near injected +-0.36 mm: {vu:.3f} / {vv:.3f}")
        PC = pd.read_csv(o / "per_config.csv")
        check(len(PC) == 3 * 7 * 3 * 2, f"per_config has {len(PC)} rows (3 gas x 7 gains x 3 thresholds x 2 modes)")
        nb = PC.pivot_table(index=["gas", "gain_mV_per_fC", "threshold_mV"], columns="neighbours", values="both")
        check(bool((nb[False] == nb[True]).all()), "both-plane counts identical with and without neighbours")
        g = PC[PC.neighbours == False]
        a40 = g[(g.gas == "native") & (g.gain_mV_per_fC == 3) & (g.threshold_mV == 40)].both.iloc[0]
        b80 = g[(g.gas == "native") & (g.gain_mV_per_fC == 6) & (g.threshold_mV == 80)].both.iloc[0]
        check(a40 == b80, f"identical Q_cut (40 mV @3 = 80 mV @6) -> identical counts ({a40})")
        MG = pd.read_csv(o / "min_gain.csv")
        check(len(MG) == 3 * 3 * 4 and bool((MG.groupby(["gas", "threshold_mV"]).min_gain_mV_per_fC.apply(lambda s: s.is_monotonic_increasing)).all()),
              "minimum gain rises with the target fraction")
        figs = sorted(p.name for p in (o / "figures").glob("*.png"))
        check(len(figs) == 11, f"{len(figs)} figures written")
        o2 = td / "fp"
        cmd_firstpeak(argparse.Namespace(run=str(run), out=str(o2), events=40))
        F = pd.read_csv(o2 / "firstpeak_summary.csv")
        check(len(F) == 7 and F.channels_above.iloc[0] > 0, "first-peak diagnostic ran")
        # occupancy on a tiny synthetic bank
        bank = td / "crossings.csv"
        pd.DataFrame(dict(event=[0, 0, 0, 1, 2, 2], track_id=[1, 2, 3, 4, 10, 11], det_id=[5, 5, 6, 5, 7, 7], station=[0] * 6,
                          u_in_mm=[0, 0.5, 0, 0, 0, 0], u_out_mm=[0, 0.5, 0, 0, 0, 0], w_in_mm=[10, 11, 10, 50, 20, 20.5],
                          w_out_mm=[10, 11, 10, 50, 20, 20.5], pdg=[13, 211, -13, -13, 13, 11], edep_eV=[1] * 6,
                          mother_track_id=[-1, -1, -1, -1, -1, 10])).to_csv(bank, index=False)
        o3 = td / "occ"
        cmd_occupancy(argparse.Namespace(bank=str(bank), out=str(o3)))
        D = pd.read_csv(o3 / "muon_neighbours.csv")
        e2 = D[D.event == 2].iloc[0]
        check(int(e2.n_own_secondaries) == 1 and int(e2.n_independent) == 0 and abs(e2.dmax_own - 0.5 / 1.7) < 1e-9,
              "occupancy: a delta electron of the muon itself is an own secondary, not an independent particle")
        check(len(D) == 4 and int(D.n_other.iloc[0]) == 1 and abs(D.dmax.iloc[0] - max(abs(1 / 1.7 - .05 / 1.7), abs(1 / 1.7 + .05 / 1.7))) < 1e-9,
              "occupancy: nearest other particle in the same collision and chamber, in strip units")
        try:
            cmd_analyze(argparse.Namespace(replay=str(rep), run=str(run), extract=str(ext), out=str(o), strips_ref="",
                                           sample_name="synthetic", nominal_gate=False))
            check(False, "refuses to overwrite")
        except SystemExit:
            check(True, "refuses to overwrite an existing output directory")
        # a broken replay must fail a gate with exit code 1
        bad = td / "bad"
        bad.mkdir()
        for f in ("manifest.json", "plane_peaks.csv"):
            (bad / f).write_bytes((rep / f).read_bytes())
        x = pd.read_csv(rep / "channel_peaks.csv")
        pd.concat([x, x.iloc[:1]]).to_csv(bad / "channel_peaks.csv", index=False)
        try:
            cmd_analyze(argparse.Namespace(replay=str(bad), run=str(run), extract=str(ext), out=str(td / "ana_bad"),
                                           strips_ref="", sample_name="synthetic", nominal_gate=False))
            check(False, "duplicated channel key must fail")
        except SystemExit as e:
            check(e.code == 1, f"duplicated channel key fails a gate with exit code {e.code}")
    print("PASS selftest" if ok else "FAIL selftest", file=sys.stderr)
    sys.exit(0 if ok else 1)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    sp.add_parser("selftest")
    x = sp.add_parser("analyze")
    x.add_argument("replay")
    x.add_argument("run")
    x.add_argument("extract")
    x.add_argument("out")
    x.add_argument("--strips-ref", default="")
    x.add_argument("--sample-name", default="micro977")
    g = x.add_mutually_exclusive_group()
    g.add_argument("--nominal-gate", dest="nominal_gate", action="store_true", default=True)
    g.add_argument("--no-nominal-gate", dest="nominal_gate", action="store_false")
    f = sp.add_parser("firstpeak")
    f.add_argument("run")
    f.add_argument("out")
    f.add_argument("--events", type=int, default=0)
    o = sp.add_parser("occupancy")
    o.add_argument("bank")
    o.add_argument("out")
    a = ap.parse_args()
    {"selftest": cmd_selftest, "analyze": cmd_analyze, "firstpeak": cmd_firstpeak, "occupancy": cmd_occupancy}[a.cmd](a)


if __name__ == "__main__":
    main()
