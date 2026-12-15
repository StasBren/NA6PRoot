#!/usr/bin/env python3
"""central33 K2A versus S0 on the full-crossing microscopic ion samples (Claude, 2026-12-15).

Source (read only): $R/full_crossing_lut2_validation_v1, 117 native Geant4 crossings (hadrons and muons) whose
every retained primary electron had one independent microscopic avalanche; up to 64 sampled ion births per
(avalanche, birth wire) cloud are stored in micro/main_s*/reservoir.csv, exact all-ion cloud moments in clouds.csv.

Four responses per crossing, ion current only, 10 ns bins:
  S0_cloud   every sampled ion drifted individually (frozen RKF, frozen mobility) and its induced charge taken
             from the frozen spectral weighting LUT; all ions of a cloud start at the cloud's mean birth time
  S0_raw     the same paths, each ion at its own birth time
  C33_res    frozen central33 on the moments of the SAME sampled ions (same mean times)
  C33_exact  frozen central33 on the exact all-ion moments of clouds.csv
Comparisons (candidate vs reference):
  kernel   = C33_res   vs S0_cloud   central33 compression + interpolation only (GATED, criteria frozen below)
  timing   = S0_raw    vs S0_cloud   effect of one birth time per cloud
  sampling = C33_exact vs C33_res    effect of 64 sampled ions instead of all ions
  total    = C33_exact vs S0_raw     production model vs best available reference

Interior-wire translation: every ion is drifted around the CENTRAL wire of the frozen 9-wire field (u relative to
its own birth wire) and its strip phase is translated by -/+ 0.1 * 3 mm * wire for U/V, exactly the convention of
central33. This tests the kernel, not finite-chamber edges. S0 uses the same per-primary 11-strip windows as
central33 (m = floor(Dbar / 1.7 mm + 1/2)), so both see identical strips; no clipping: an ion whose strip phase
leaves the LUT domain (+-12 mm) refuses its whole crossing.

  python3 c33_s0_crossings.py check  ARGS            no output written; census, pins, conventions, timing probe
  python3 c33_s0_crossings.py run    ARGS [--workers N] [--resume]
  python3 c33_s0_crossings.py status [--tag v1]
  python3 c33_s0_crossings.py report [--tag v1] [--rtag v1]
ARGS: --green-bin --mobility --lut --replay-dir (as k2a_hadron_s0_reservoir.py) [--tag v1]
"""
import argparse
import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
import time
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "primary-lut"))
import primary_lut as PL  # noqa: E402
import fast10k_prepare as F  # noqa: E402

EFC = 1.602176634e-4
KID = "44ffdfa79e026c9b737b27d036e9374ad05af82b1d3fd4d8553aaba8a4087a97"
SALT = "c33-s0-crossings-20261215"
SOURCE = "full_crossing_lut2_validation_v1"
WIRE_R_MM, PITCH, TAN, HS = 0.015, 1.7, 0.1, 5
OFF = np.arange(-HS, HS + 1)
DT, NB, NB_C33 = 10.0, 100, 700          # S0 evaluated 0-1000 ns; central33 writes 0-7000 ns
EDGES = np.arange(NB + 1) * DT
TIMES = (100, 500)
PHASE_MAX = 12.0 - 1e-9
CHUNK = 256
MIN_FREE_GB = 20
# ---- frozen before the run (2026-12-15, agreed with the user); applied to the kernel comparison only
GATES = dict(plane_charge_rel=0.01, max_strip_over_peak=0.02, centroid_strips=0.01, dw_mm=0.020, du_mm=0.10,
             leading_strip_same=True, population_pass_fraction=0.95, times_ns=list(TIMES))
PAIRS = {"kernel": ("C33_res", "S0_cloud"), "timing": ("S0_raw", "S0_cloud"),
         "sampling": ("C33_exact", "C33_res"), "total": ("C33_exact", "S0_raw")}
LIMITATIONS = [
    "S0 is itself a model: frozen Garfield++ field of a 9-wire cell, frozen Ar+ mobility, frozen spectral weighting LUT. "
    "Agreement with S0 is agreement between two models, not with a real chamber.",
    "Ion component only. The approximate prompt-electron step of central33 is not compared; S0 has no microscopic "
    "electron current either.",
    "Up to 64 sampled ions per cloud, not every ion. The kernel test is exact for these ions; the sampling comparison "
    "estimates how far 64 ions are from the full avalanche.",
    "Interior wires only: every wire is treated as interior (translated central-wire field). Chamber edges and the "
    "frame are not modelled; central33 refuses wires beyond its domain (|wire| > 8).",
    "Static field, no space charge, no gain saturation, no avalanche-avalanche interaction (linear superposition).",
    "Fixed geometry: 2100 V, Ar/CO2 70:30, 3 mm wire pitch, 6 mm gap, 1.7 mm strips, stereo tan 0.1, no magnetic field.",
    "No electronics: charge integrated from 0 to 100 and 500 ns stands in for a shaper; no noise, threshold, "
    "digitisation or crosstalk.",
    "Avalanches and primary ionisation are taken as given from the full-crossing sample (Heed starts, microscopic "
    "Garfield++ avalanches); they are not tested here.",
    "117 crossings from one Geant4 sample; rare topologies (wide multi-wire spans) have few cases, so their verdicts "
    "are descriptive.",
]


def need(ok, msg):
    if not ok:
        raise RuntimeError(msg)


def sha(p):
    h = hashlib.sha256()
    with Path(p).open("rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def rcsv(p):
    return pd.read_csv(p, float_precision="round_trip")


def order_key(tag):
    return hashlib.sha256((SALT + "|" + tag).encode()).hexdigest()


def kv_file(p):
    return dict(l.split("=", 1) for l in Path(p).read_text().splitlines() if "=" in l)


# ------------------------------------------------------------------------------------------------ source
def load_source(R):
    D = R / SOURCE
    el = rcsv(D / "electrons.csv")
    sel = rcsv(D / "selection.csv")
    res = pd.concat([rcsv(p) for p in sorted((D / "micro").glob("main_s*/reservoir.csv"))], ignore_index=True)
    cl = pd.concat([rcsv(p) for p in sorted((D / "micro").glob("main_s*/clouds.csv"))], ignore_index=True)
    for name, df, cols in (("reservoir", res, ["id", "dk", "u_mm", "v_mm", "w_mm", "t_ns", "birth_weight"]),
                           ("clouds", cl, ["id", "dk", "dw_mm", "delay_ns", "N_fC", "r_eff_um", "C1", "S1", "C2", "S2",
                                           "A", "r_min_um", "t_rms_ns"]),
                           ("electrons", el, ["id", "source", "panel_id", "primary", "k0", "du0_mm", "v0_mm", "w0_mm", "t0_ns"]),
                           ("selection", sel, ["source", "panel_id", "pdg", "edep_eV", "station", "patch_shift_cm",
                                               "u_in_mm", "w_in_mm", "base_U", "base_V", "stereo_tan",
                                               "strip_pitch_mm"])):
        miss = [c for c in cols if c not in df.columns]
        need(not miss, f"{name}: missing columns {miss}")
    main_ids = set(cl.id) | set(res.id)
    el = el[el.id.isin(main_ids)].copy()
    need(not el.id.duplicated().any(), "duplicate main-arm electron ids")
    need(set(res.id) <= set(el.id) and set(cl.id) <= set(el.id), "reservoir/cloud ids without an electron row")
    need(not sel.duplicated(["source", "panel_id"]).any(), "duplicate crossings in selection.csv")
    # u convention: local to the initial wire k0, birth wire at u = 3*dk
    ok = np.rint(res.u_mm / 3.0).astype(int) == res.dk
    need(ok.all(), f"reservoir u not local to the initial wire for {int((~ok).sum())} of {len(res)} ions")
    r = np.hypot(res.u_mm - 3.0 * res.dk, res.v_mm)
    need((r > WIRE_R_MM).all() and np.isfinite(res[["u_mm", "v_mm", "w_mm", "t_ns"]]).all().all()
         and (res.birth_weight > 0).all() and (res.t_ns >= 0).all(), "invalid reservoir ion")
    # reservoir charge equals exact cloud charge
    qres = (EFC * res.birth_weight).groupby([res.id, res.dk]).sum()
    qex = cl.set_index(["id", "dk"]).N_fC
    need(not qex.index.duplicated().any(), "duplicate exact clouds")
    need(set(qres.index) == set(qex[qex > 0].index), "reservoir and exact cloud sets differ")
    rel = ((qres - qex.reindex(qres.index)).abs() / qex.reindex(qres.index)).max()
    need(rel <= 1e-6, f"reservoir charge differs from exact cloud charge (max relative {rel:.3g})")
    keys = sorted({(s, p) for s, p in zip(el.source, el.panel_id)})
    sel = sel.set_index(["source", "panel_id"]).loc[keys].reset_index()
    for c in ("stereo_tan", "strip_pitch_mm"):
        need(np.allclose(sel[c], TAN if c == "stereo_tan" else PITCH, rtol=0, atol=1e-12), "unexpected " + c)
    return dict(el=el, sel=sel, res=res, cl=cl, charge_rel_max=float(rel))


def frame_of(s):
    f = {k: s[k] for k in ("patch_shift_cm", "u_in_mm", "w_in_mm", "base_U", "base_V", "stereo_tan", "strip_pitch_mm")}
    f["base_U"], f["base_V"] = int(f["base_U"]), int(f["base_V"])
    return f


def res_clouds(g):
    """Moments of the sampled ions of one avalanche, same definitions as the birth-moment accumulator."""
    out = []
    for dk, c in g.groupby("dk", sort=True):
        q = EFC * c.birth_weight.to_numpy()
        n = q.sum()
        x, y = c.u_mm.to_numpy() - 3.0 * dk, c.v_mm.to_numpy()
        r, th = 1e3 * np.hypot(x, y), np.arctan2(y, x)
        m = lambda a: float(np.dot(q, a) / n)  # noqa: E731
        t = c.t_ns.to_numpy()
        tm = m(t)
        out.append(dict(dk=int(dk), dw_mm=m(c.w_mm.to_numpy()), delay_ns=tm, N_fC=float(n),
                        r_eff_um=math.exp(m(np.log(r))), C1=m(np.cos(th)), S1=m(np.sin(th)), C2=m(np.cos(2 * th)),
                        S2=m(np.sin(2 * th)), A=m(np.sign(np.sin(th))), min_clearance_um=float(r.min() - 1e3 * WIRE_R_MM),
                        t_rms_ns=0.0, t_raw_rms_ns=math.sqrt(max(0.0, m(t * t) - tm * tm)), rows=int(len(c))))
    return out


def exact_clouds(g):
    return [dict(dk=int(c.dk), dw_mm=c.dw_mm, delay_ns=c.delay_ns, N_fC=c.N_fC, r_eff_um=c.r_eff_um, C1=c.C1, S1=c.S1,
                 C2=c.C2, S2=c.S2, A=c.A, min_clearance_um=c.r_min_um - 1e3 * WIRE_R_MM, t_rms_ns=0.0,
                 t_raw_rms_ns=c.t_rms_ns, rows=int(min(64, round(c.N_fC / EFC))))
            for c in g.sort_values("dk").itertuples(index=False) if c.N_fC > 0]


def crossings(src):
    el, res, cl = src["el"], src["res"], src["cl"]
    rg, cg = dict(tuple(res.groupby("id"))), dict(tuple(cl.groupby("id")))
    out = []
    for s in src["sel"].itertuples(index=False):
        sd = s._asdict()
        g = el[(el.source == s.source) & (el.panel_id == s.panel_id)]
        need(not g.primary.duplicated().any(), f"{s.panel_id}: primary not unique per electron")
        P = g[["primary", "k0", "du0_mm", "v0_mm", "w0_mm", "t0_ns"]].assign(cluster=-1)
        idmap = dict(zip(g.primary, g.id))
        fr = frame_of(sd)
        rsrc = {i: res_clouds(rg[i]) for i in g.id if i in rg}
        esrc = {i: exact_clouds(cg[i]) for i in g.id if i in cg}
        m_res = PL.moments_rows(P, fr, lambda p: rsrc.get(idmap[int(p.primary)], []))
        m_ex = PL.moments_rows(P, fr, lambda p: esrc.get(idmap[int(p.primary)], []))
        ions = res[res.id.isin(g.id)].merge(g[["id", "primary", "k0", "w0_mm", "t0_ns"]], on="id", how="left")
        wires = ions.k0 + ions.dk
        out.append(dict(tag=f"{s.source}_{s.panel_id}", source=s.source, panel_id=s.panel_id, pdg=int(s.pdg),
                        station=s.station, edep_eV=s.edep_eV, frame=fr, P=P, m_res=m_res, m_ex=m_ex, ions=ions,
                        n_ions=len(ions), n_clouds=len(m_res), wire_min=int(wires.min()) if len(ions) else 0,
                        wire_max=int(wires.max()) if len(ions) else 0))
    return sorted(out, key=lambda c: order_key(c["tag"]))


def span_class(c):
    s = c["wire_max"] - c["wire_min"]
    return "0" if s == 0 else "1" if s == 1 else "2" if s == 2 else "3-4" if s <= 4 else ">=5"


# ------------------------------------------------------------------------------------- S0 input per crossing
def windows(m):
    """central33 per-primary strip shift: m = floor(Dbar / P + 1/2), Dbar charge-weighted over the primary's clouds."""
    out = {}
    for p, g in m.groupby("primary", sort=False):
        N = g.N_fC.to_numpy()
        Ns = float(np.sum(N))
        x = N / Ns
        du, dv = float(np.sum(x * g.D_U_mm.to_numpy())), float(np.sum(x * g.D_V_mm.to_numpy()))
        out[int(p)] = (int(math.floor(du / PITCH + 0.5)), int(math.floor(dv / PITCH + 0.5)),
                       abs(du / PITCH + 0.5 - round(du / PITCH + 0.5)), abs(dv / PITCH + 0.5 - round(dv / PITCH + 0.5)))
    return out


def s0_inputs(c):
    ions, fr = c["ions"], c["frame"]
    win = windows(c["m_res"])
    tan, pcm, wincm, ps = fr["stereo_tan"], 0.1 * fr["strip_pitch_mm"], 0.1 * fr["w_in_mm"], fr["patch_shift_cm"]
    bu, bv = fr["base_U"], fr["base_V"]
    wire = (ions.k0 + ions.dk).to_numpy()
    w_cm = 0.1 * ions.w0_mm.to_numpy() + 0.1 * ions.w_mm.to_numpy()
    DU0 = 10.0 * (w_cm + wincm - tan * ps - pcm * bu)
    DV0 = 10.0 * (w_cm + wincm + tan * ps - pcm * bv)
    prim = ions.primary.to_numpy().astype(int)
    mU = np.array([win[p][0] for p in prim]); mV = np.array([win[p][1] for p in prim])
    DU = DU0[:, None] - PITCH * (mU[:, None] + OFF[None, :]) - TAN * 3.0 * wire[:, None]
    DV = DV0[:, None] - PITCH * (mV[:, None] + OFF[None, :]) + TAN * 3.0 * wire[:, None]
    LU, LV = bu + mU[:, None] + OFF[None, :], bv + mV[:, None] + OFF[None, :]
    labU, labV = np.unique(LU), np.unique(LV)
    cols_U, cols_V = np.searchsorted(labU, LU), len(labU) + np.searchsorted(labV, LV)
    q = EFC * ions.birth_weight.to_numpy()
    key = ions.id.astype(str) + "|" + ions.dk.astype(str)
    tmean = (pd.Series(q * ions.t_ns.to_numpy()).groupby(key.values).transform("sum")
             / pd.Series(q).groupby(key.values).transform("sum")).to_numpy()
    t0 = ions.t0_ns.to_numpy()
    return dict(u=(ions.u_mm - 3.0 * ions.dk).to_numpy(), v=ions.v_mm.to_numpy(), q=q, wire=wire, DU=DU, DV=DV,
                cU=cols_U, cV=cols_V, labU=labU, labV=labV, t_cloud=t0 + tmean, t_raw=t0 + ions.t_ns.to_numpy(),
                min_window_margin=float(min([min(w[2], w[3]) for w in win.values()] or [0.5])))


# --------------------------------------------------------------------------------------------- S0 engine
_LUT = None


def _init(replay_dir, lut_path):
    global _LUT
    sys.path.insert(0, str(replay_dir))
    from p3_spectral_weighting_lut import WeightingLUT
    _LUT = WeightingLUT(lut_path)


def read_paths(export, d):
    seal = kv_file(export / "complete.txt")
    n = len(d["u"])
    rr = pd.read_csv(export / "ions.csv")
    need(len(rr) == int(seal["rows"]) == n and int(seal["exact_ions"]) == n and float(seal["weight_sum"]) == n,
         "transport census mismatch")
    nv = int(seal["vertices"])
    need((export / "vertices.f64").stat().st_size == 40 * nv, "vertex file size mismatch")
    first, count = rr.first_vertex.to_numpy(), rr.vertices.to_numpy()
    need((rr.row.to_numpy() == np.arange(n)).all() and (first == np.concatenate(([0], np.cumsum(count)[:-1]))).all()
         and (count >= 2).all() and first[-1] + count[-1] == nv and (rr.weight == 1.0).all(), "transport row mismatch")
    return np.memmap(export / "vertices.f64", dtype="<f8", mode="r", shape=(nv, 5)), first, count


def s0_accumulate(d, V, first, count, lut):
    """Cumulative induced charge (fC) at EDGES on the union labels, for [cloud-mean time, raw time]."""
    nl = len(d["labU"]) + len(d["labV"])
    cum = np.zeros(2 * (NB + 1) * nl)
    n, maxphase = len(d["u"]), 0.0
    for c0 in range(0, n, CHUNK):
        P0, D0, PA, DA, B, T, W = [], [], [], [], [], [], []
        nb0 = 0
        for i in range(c0, min(n, c0 + CHUNK)):
            p = np.asarray(V[first[i]:first[i] + count[i]])
            tt, uu, vv = p[:, 0], p[:, 1], p[:, 2]
            need(np.isfinite(p).all() and np.all(np.diff(tt) >= 0) and abs(tt[0]) < 1e-12
                 and abs(uu[0] - d["u"][i]) < 1e-8 and abs(vv[0] - d["v"][i]) < 1e-8 and abs(abs(vv[-1]) - 3.0) < 1e-7,
                 f"invalid ion path {i}")
            umin, umax = float(uu.min()), float(uu.max())
            for sgn, Dj, cols in ((1.0, d["DU"][i], d["cU"][i]), (-1.0, d["DV"][i], d["cV"][i])):
                ph = max(np.abs(Dj - TAN * sgn * umin).max(), np.abs(Dj - TAN * sgn * umax).max())
                maxphase = max(maxphase, float(ph))
                if ph > PHASE_MAX:
                    return None, maxphase
                P0.append(np.repeat([[sgn * uu[0], sgn * vv[0]]], len(Dj), axis=0)); D0.append(Dj)
                base = nb0; nb0 += len(Dj)
                for k, tb in enumerate((d["t_cloud"][i], d["t_raw"][i])):
                    el = EDGES - tb
                    act = np.nonzero(el >= 0)[0]
                    if not len(act):
                        continue
                    xs, ys = np.interp(el[act], tt, uu), np.interp(el[act], tt, vv)
                    PA.append(np.repeat(np.column_stack((sgn * xs, sgn * ys)), len(Dj), axis=0))
                    DA.append(np.tile(Dj, len(act)))
                    B.append(np.tile(base + np.arange(len(Dj)), len(act)))
                    T.append(((k * (NB + 1) + act)[:, None] * nl + cols[None, :]).ravel())
                    W.append(np.full(len(act) * len(Dj), d["q"][i]))
        phi0 = np.asarray(lut.upper(np.vstack(P0), np.concatenate(D0)), dtype=float)
        if PA:
            phi = np.asarray(lut.upper(np.vstack(PA), np.concatenate(DA)), dtype=float)
            need(np.isfinite(phi).all() and np.isfinite(phi0).all(), "nonfinite LUT value")
            cum += np.bincount(np.concatenate(T), weights=np.concatenate(W) * (phi - phi0[np.concatenate(B)]),
                               minlength=cum.size)
    return cum.reshape(2, NB + 1, nl), maxphase


def s0_worker(job):
    tag, d, cdir, green, mobility = job["tag"], job["d"], Path(job["dir"]), job["green"], job["mobility"]
    t_start = time.time()
    try:
        cdir.mkdir()
        pts = cdir / "points.csv"
        np.savetxt(pts, np.column_stack((d["u"], d["v"], np.zeros(len(d["u"])))), delimiter=",",
                   header="u_mm,v_mm,t_ns", comments="", fmt="%.17g")
        t0 = time.time()
        with (cdir / "transport.log").open("w") as f:
            subprocess.run([green, mobility, str(cdir / "paths"), "--points", str(pts)],
                           stdout=f, stderr=subprocess.STDOUT, check=True)
        t_tr = time.time() - t0
        V, first, count = read_paths(cdir / "paths", d)
        t0 = time.time()
        cum, maxphase = s0_accumulate(d, V, first, count, _LUT)
        t_ev = time.time() - t0
        del V
        vbytes = (cdir / "paths" / "vertices.f64").stat().st_size
        status = "S0_DONE" if cum is not None else "S0_PHASE_DOMAIN"
        if cum is not None:
            cur = np.diff(cum, axis=1) / DT                       # (2, NB, nl) current fC/ns
            np.savez_compressed(cdir / "s0.npz", labU=d["labU"], labV=d["labV"], S0_cloud=cur[0].astype(np.float64),
                                S0_raw=cur[1].astype(np.float64))
        (cdir / "paths" / "vertices.f64").unlink()                 # recomputable; size recorded below
        done = dict(tag=tag, status=status, n_ions=int(len(d["u"])), max_abs_phase_mm=maxphase,
                    transport_s=round(t_tr, 2), s0_eval_s=round(t_ev, 2), wall_s=round(time.time() - t_start, 2),
                    deleted_vertices_bytes=int(vbytes), min_window_margin=d["min_window_margin"])
        (cdir / "done.json").write_text(json.dumps(done, indent=1) + "\n")
        return done
    except Exception:
        if cdir.exists():
            (cdir / "failed.json").write_text(json.dumps(dict(tag=tag, traceback=traceback.format_exc())) + "\n")
        return dict(tag=tag, status="S0_FAILED", traceback=traceback.format_exc()[-2000:])


# ------------------------------------------------------------------------------------------- central33
def write_c33_inputs(cs, out, which):
    (out / "moments").mkdir(parents=True)
    jobs = []
    for c in cs:
        m = c["m_res"] if which == "res" else c["m_ex"]
        if not len(m):
            continue
        mp = out / "moments" / (c["tag"] + ".csv")
        PL.write_moments(m, mp)
        jobs.append(dict(zip(F.COLS, (c["tag"], str(mp), c["edep_eV"], len(c["P"]), which.upper(), c["station"]))))
    pd.DataFrame(jobs, columns=F.COLS).to_csv(out / "jobs.csv", index=False)


def run_c33(binary, R, jobs, out, log):
    with open(log, "w") as f:
        subprocess.run([str(binary), "--kernel", str(R / "k2a_central33_v2/kernel"), "--kernel-id", KID,
                        "--manifest", str(jobs), "--out", str(out)], stdout=f, stderr=subprocess.STDOUT, check=True)


def read_c33(run):
    ev = pd.read_csv(run / "events.csv").set_index("id")
    raw = np.memmap(run / "waveforms.f32", dtype=np.uint8, mode="r") if (run / "waveforms.f32").exists() else None
    out = {}
    for tag, r in ev.iterrows():
        usable = str(r.k2a_usable).lower() == "true"
        if not usable:
            out[tag] = dict(klass=r["class"], status=r.k2a_status, usable=False)
            continue
        nU, nV, o = int(r.nU), int(r.nV), int(r.wf_offset)
        ion = np.frombuffer(raw[o:o + 4 * NB_C33 * (nU + nV)].tobytes(), dtype="<f4").astype(float).reshape(nU + nV, NB_C33)
        lab = lambda s: np.array([int(x) for x in str(s).split()])  # noqa: E731
        out[tag] = dict(klass=r["class"], status=r.k2a_status, usable=True, labU=lab(r.U_strips), labV=lab(r.V_strips),
                        U=ion[:nU, :NB].T.copy(), V=ion[nU:, :NB].T.copy())
    return out


# ------------------------------------------------------------------------------------------------ metrics
def on_labels(lab_from, w, lab_to):
    out = np.zeros((w.shape[0], len(lab_to)))
    idx = np.searchsorted(lab_to, lab_from)
    need((lab_to[idx] == lab_from).all(), "label union error")
    out[:, idx] = w
    return out


def plane_metrics(a, b, lab):
    """a candidate, b reference: (NB, n_strips) current [fC/ns] on common labels."""
    z = {}
    nb = np.linalg.norm(b[:50])
    z["L2_0_500ns"] = float(np.linalg.norm(a[:50] - b[:50]) / nb) if nb > 0 else None
    for T in TIMES:
        qa, qb = a[:T // 10].sum(0) * DT, b[:T // 10].sum(0) * DT
        Qa, Qb = float(qa.sum()), float(qb.sum())
        aa, ab = np.abs(qa), np.abs(qb)
        ok = Qb > 0 and ab.sum() > 0 and aa.sum() > 0
        ca = float(np.dot(lab, aa) / aa.sum()) if aa.sum() > 0 else None
        cb = float(np.dot(lab, ab) / ab.sum()) if ab.sum() > 0 else None
        wa = math.sqrt(float(np.dot((lab - ca) ** 2, aa) / aa.sum())) if ca is not None else None
        wb = math.sqrt(float(np.dot((lab - cb) ** 2, ab) / ab.sum())) if cb is not None else None
        z[str(T)] = dict(Q_ref_fC=Qb, Q_cand_fC=Qa, charge_rel=(Qa - Qb) / Qb if ok else None,
                         max_strip_over_peak=float(np.abs(qa - qb).max() / ab.max()) if ok else None,
                         lead_ref=int(lab[ab.argmax()]) if ok else None, lead_cand=int(lab[aa.argmax()]) if ok else None,
                         centroid_ref=cb, centroid_delta=(ca - cb) if ok else None,
                         width_delta=(wa - wb) if ok else None)
    return z


def compare(resp, cand, ref):
    out = {}
    for pl in ("U", "V"):
        la, lb = resp[cand]["lab" + pl], resp[ref]["lab" + pl]
        lab = np.union1d(la, lb)
        out[pl] = plane_metrics(on_labels(la, resp[cand][pl], lab), on_labels(lb, resp[ref][pl], lab), lab)
        out[pl]["same_labels"] = bool(len(la) == len(lb) and (la == lb).all())
    for T in map(str, TIMES):
        dU, dV = out["U"][T]["centroid_delta"], out["V"][T]["centroid_delta"]
        out[T] = dict(dw_mm=0.85 * (dU + dV) if None not in (dU, dV) else None,
                      du_mm=8.5 * (dV - dU) if None not in (dU, dV) else None)
    return out


def gate(z):
    fails = []
    for T in map(str, TIMES):
        for pl in ("U", "V"):
            m = z[pl][T]
            if m["charge_rel"] is None:
                return "UNDEFINED", ["zero_reference_charge"]
            if abs(m["charge_rel"]) > GATES["plane_charge_rel"]: fails.append(f"charge_{pl}{T}")
            if m["max_strip_over_peak"] > GATES["max_strip_over_peak"]: fails.append(f"strip_{pl}{T}")
            if abs(m["centroid_delta"]) > GATES["centroid_strips"]: fails.append(f"centroid_{pl}{T}")
            if m["lead_ref"] != m["lead_cand"]: fails.append(f"leading_{pl}{T}")
        if abs(z[T]["dw_mm"]) > GATES["dw_mm"]: fails.append(f"dw{T}")
        if abs(z[T]["du_mm"]) > GATES["du_mm"]: fails.append(f"du{T}")
    if not (z["U"]["same_labels"] and z["V"]["same_labels"]):
        fails.append("strip_windows_differ")
    return ("PASS" if not fails else "FAIL"), fails


# ---------------------------------------------------------------------------------------------- commands
def pins(a, R):
    kv2 = R / "k2a_v2b_green_kernel_v2/kernel"
    ax = json.loads((kv2 / "kernel.json").read_text())["green_axes"]
    for f in (a.green_bin, a.mobility, a.lut, a.replay_dir / "p3_spectral_weighting_lut.py"):
        need(Path(f).is_file(), "missing " + str(f))
    need(sha(a.lut) == ax["lut_sha256"], "weighting LUT differs from the frozen kernel LUT")
    prov = (kv2.parent / "source_provenance.txt").read_text().splitlines()
    hb = [l.split()[0] for l in prov if l.split() and Path(l.split(maxsplit=1)[-1].strip().lstrip("*")).name == "p3_green_grid_paths"]
    need(len(hb) == 1 and sha(a.green_bin) == hb[0], "transport binary differs from the frozen S0 transport")
    known = kv_file(Path.home() / "na6p/wt-validation/test_runs/mwpc_stage_c/s_ladder_2100/run_20261124_124740/provenance_prepare_0000.txt")
    need(sha(a.mobility) == known["mobility_sha256"], "mobility differs from the original S0")
    kd = R / "k2a_central33_v2/kernel"
    ext = json.loads((kd.parent / "summary.json").read_text())
    need(ext["old_nodes_bitwise_equal"] is True, "central33 extension gate")
    for n in ("K.npy", "KPHI0.npy", "kernel.json"):
        need(sha(kd / n) == ext["sha256"][str(kd / n)], "central33 kernel hash mismatch " + n)
    c33 = R / "pi_c33_build_v1/k2a_waveforms_central33"
    need(c33.is_file(), "missing " + str(c33))
    usage = subprocess.run([str(a.green_bin)], capture_output=True, text=True)
    said = (usage.stdout + usage.stderr).strip()
    need("usage: p3_green_grid_paths" in said,
         f"transport executable did not start normally (exit {usage.returncode}); it printed:\n{said[-1500:]}\n"
         "Missing shared libraries usually mean ROOT or Garfield++ is not on LD_LIBRARY_PATH.")
    sys.path.insert(0, str(a.replay_dir))
    from p3_spectral_weighting_lut import P, A
    need(abs(P - PITCH) < 1e-10 and abs(A - TAN) < 1e-10, "wrong spectral LUT geometry")
    me = Path(__file__).resolve()
    return {str(f): sha(f) for f in (a.green_bin, a.mobility, a.lut, c33, kd / "K.npy", kd / "KPHI0.npy", kd / "kernel.json",
                                     a.replay_dir / "p3_spectral_weighting_lut.py", me,
                                     HERE.parent / "primary-lut/primary_lut.py")}


def census(cs, src):
    df = pd.DataFrame([dict(tag=c["tag"], source=c["source"], pdg=c["pdg"], ions=c["n_ions"], clouds=c["n_clouds"],
                            wires=f'{c["wire_min"]}..{c["wire_max"]}', span=span_class(c),
                            outside_c33=max(abs(c["wire_min"]), abs(c["wire_max"])) > 8) for c in cs])
    print(f"crossings {len(df)}  ions {int(df.ions.sum())}  reservoir/exact charge max relative difference "
          f"{src['charge_rel_max']:.2e}")
    print(df.groupby(["span", "source"]).size().unstack(fill_value=0).to_string())
    print("outside central33 wire domain (|wire| > 8):", list(df.tag[df.outside_c33]))
    return df


def probe(a, cs, R):
    c = next(c for c in cs if c["n_ions"] >= 200)
    d = s0_inputs(c)
    sub = {k: (v[:200] if isinstance(v, np.ndarray) and v.ndim and len(v) == len(d["u"]) else v) for k, v in d.items()}
    tmp = Path(tempfile.mkdtemp(prefix="c33s0_probe_", dir="/tmp"))
    try:
        _init(a.replay_dir, a.lut)
        r = s0_worker(dict(tag=c["tag"], d=sub, dir=str(tmp / "x"), green=str(a.green_bin), mobility=str(a.mobility)))
        print("probe on 200 ions of", c["tag"], json.dumps(r))
        if r["status"] == "S0_DONE":
            per = r["wall_s"] / 200
            tot = sum(x["n_ions"] for x in cs)
            print(f"estimated S0 time: {per * tot / 3600:.1f} h on one worker, {per * tot / 3600 / 6:.1f} h on 6 workers")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def cmd_check(a, R):
    h = pins(a, R)
    print("pins OK:", len(h), "files hashed")
    src = load_source(R)
    cs = crossings(src)
    census(cs, src)
    print("window margins (distance of Dbar/P+1/2 from an integer), smallest:",
          min(s0_inputs(c)["min_window_margin"] for c in cs[:20]))
    probe(a, cs, R)
    print("CHECK ONLY: nothing written under", R)


def cmd_run(a, R):
    out = R / ("c33_s0_crossings_" + a.tag)
    h = pins(a, R)
    src = load_source(R)
    cs = crossings(src)
    cen = census(cs, src)
    if out.exists():
        need(a.resume, f"{out} exists; use --resume to continue it")
        plan = json.loads((out / "plan.json").read_text())
        need(plan["hashes"] == h and plan["order"] == [c["tag"] for c in cs] and plan["gates"] == GATES,
             "inputs, order or gates changed since the run started; start a new tag")
    else:
        out.mkdir()
        plan = dict(created=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), gates=GATES, pairs=PAIRS,
                    limitations=LIMITATIONS, hashes=h, order=[c["tag"] for c in cs], workers=a.workers,
                    s0_window_ns=[0, NB * DT], c33_kernel_id=KID, source=str(R / SOURCE))
        (out / "plan.json").write_text(json.dumps(plan, indent=1) + "\n")
        cen.to_csv(out / "census.csv", index=False)
    c33 = R / "pi_c33_build_v1/k2a_waveforms_central33"
    for which in ("res", "exact"):
        d = out / ("c33_" + which)
        if not (d / "run" / "events.csv").exists():
            need(not d.exists(), f"incomplete {d}; move it aside and resume")
            write_c33_inputs(cs, d, which)
            run_c33(c33, R, d / "jobs.csv", d / "run", d / "run.log")
            print("central33", which, "done", flush=True)
    c33res = read_c33(out / "c33_res" / "run")
    todo = []
    for c in cs:
        cdir = out / "crossings" / c["tag"]
        if (cdir / "done.json").exists():
            continue
        if cdir.exists():
            cdir.rename(cdir.with_name(c["tag"] + ".failed_" + time.strftime("%Y%m%dT%H%M%S")))
        if not c33res.get(c["tag"], {}).get("usable", False):
            continue
        todo.append(c)
    (out / "crossings").mkdir(exist_ok=True)
    print(f"S0 to compute: {len(todo)} crossings, {sum(c['n_ions'] for c in todo)} ions, {a.workers} workers", flush=True)
    with ProcessPoolExecutor(max_workers=a.workers, initializer=_init, initargs=(a.replay_dir, a.lut)) as ex:
        futs, it = {}, iter(todo)
        def submit():
            c = next(it, None)
            if c is None:
                return False
            if shutil.disk_usage(out).free < MIN_FREE_GB * 1e9:
                print("free disk below", MIN_FREE_GB, "GB: not starting", c["tag"], flush=True)
                return False
            job = dict(tag=c["tag"], d=s0_inputs(c), dir=str(out / "crossings" / c["tag"]),
                       green=str(a.green_bin), mobility=str(a.mobility))
            futs[ex.submit(s0_worker, job)] = c["tag"]
            return True
        for _ in range(a.workers):
            if not submit():
                break
        n = 0
        while futs:
            f = next(as_completed(futs))
            futs.pop(f)
            r = f.result()
            n += 1
            print(time.strftime("%H:%M:%S"), f"{n}/{len(todo)}", r["tag"], r["status"],
                  r.get("n_ions", ""), r.get("wall_s", ""), flush=True)
            submit()
    n = 1
    while (out / f"report_v{n}").exists():
        n += 1
    a.rtag = f"v{n}"
    cmd_report(a, R)


def cmd_status(a, R):
    out = R / ("c33_s0_crossings_" + a.tag)
    plan = json.loads((out / "plan.json").read_text())
    st = {}
    for t in plan["order"]:
        f = out / "crossings" / t / "done.json"
        s = json.loads(f.read_text())["status"] if f.exists() else ("FAILED" if (out / "crossings" / t / "failed.json").exists() else "not done")
        st[s] = st.get(s, 0) + 1
    print(st)


def cmd_report(a, R):
    out = R / ("c33_s0_crossings_" + a.tag)
    plan = json.loads((out / "plan.json").read_text())
    rep = out / ("report_" + a.rtag)
    need(not rep.exists(), f"{rep} exists; use a new --rtag")
    cen = pd.read_csv(out / "census.csv").set_index("tag")
    c33 = {w: read_c33(out / ("c33_" + w) / "run") for w in ("res", "exact")}
    rows, per = [], []
    for t in plan["order"]:
        rec = dict(tag=t, source=cen.loc[t, "source"], pdg=int(cen.loc[t, "pdg"]), span=cen.loc[t, "span"],
                   ions=int(cen.loc[t, "ions"]), c33_res=c33["res"].get(t, {}).get("klass", "NO_CLOUDS"),
                   c33_exact=c33["exact"].get(t, {}).get("klass", "NO_CLOUDS"))
        f = out / "crossings" / t / "done.json"
        rec["s0"] = json.loads(f.read_text())["status"] if f.exists() else "NOT_RUN"
        resp = {}
        if rec["s0"] == "S0_DONE":
            z = np.load(out / "crossings" / t / "s0.npz")
            nU = len(z["labU"])
            for k in ("S0_cloud", "S0_raw"):
                resp[k] = dict(labU=z["labU"], labV=z["labV"], U=z[k][:, :nU], V=z[k][:, nU:])
        for w, k in (("res", "C33_res"), ("exact", "C33_exact")):
            if c33[w].get(t, {}).get("usable"):
                resp[k] = c33[w][t]
        for pair, (cand, ref) in PAIRS.items():
            if cand in resp and ref in resp:
                z = compare(resp, cand, ref)
                verdict, fails = gate(z) if pair == "kernel" else ("INFO", [])
                rec[pair] = verdict
                if pair == "kernel":
                    rec["kernel_fails"] = " ".join(fails)
                for T in map(str, TIMES):
                    row = dict(tag=t, pair=pair, t_ns=int(T), dw_mm=z[T]["dw_mm"], du_mm=z[T]["du_mm"])
                    for pl in ("U", "V"):
                        m = z[pl][T]
                        row.update({f"{pl}_{k}": m[k] for k in ("Q_ref_fC", "charge_rel", "max_strip_over_peak",
                                                                 "centroid_delta", "width_delta", "lead_ref", "lead_cand")})
                        row[f"{pl}_L2_0_500ns"] = z[pl]["L2_0_500ns"]
                        row[f"{pl}_same_labels"] = z[pl]["same_labels"]
                    per.append(row)
            else:
                rec[pair] = "NOT_COMPARED"
        rows.append(rec)
    rep.mkdir()
    X = pd.DataFrame(rows)
    P_ = pd.DataFrame(per, columns=["tag", "pair", "t_ns", "dw_mm", "du_mm"] + [f"{pl}_{k}" for pl in ("U", "V") for k in (
        "Q_ref_fC", "charge_rel", "max_strip_over_peak", "centroid_delta", "width_delta", "lead_ref", "lead_cand",
        "L2_0_500ns", "same_labels")])
    X.to_csv(rep / "crossings.csv", index=False)
    P_.to_csv(rep / "metrics_long.csv", index=False)
    if "kernel_fails" not in X.columns:
        X["kernel_fails"] = ""
    k = X[X.kernel.isin(["PASS", "FAIL"])]
    frac = float((k.kernel == "PASS").mean()) if len(k) else float("nan")
    verdict = "NO_COMPARISONS" if not len(k) else ("PASS" if frac >= GATES["population_pass_fraction"] else "FAIL")
    def q(s):
        s = pd.to_numeric(s, errors="coerce").dropna().abs()
        return dict(median=float(s.median()), p95=float(s.quantile(.95)), max=float(s.max())) if len(s) else None
    stats = {}
    for pair in PAIRS:
        g = P_[P_.pair == pair]
        stats[pair] = {str(T): {c: q(g[g.t_ns == T][c]) for c in ("dw_mm", "du_mm", "U_charge_rel", "V_charge_rel",
                                                                    "U_centroid_delta", "V_centroid_delta",
                                                                    "U_max_strip_over_peak", "V_max_strip_over_peak")}
                       for T in TIMES}
        stats[pair]["L2_0_500ns"] = {pl: q(g[g.t_ns == TIMES[0]][f"{pl}_L2_0_500ns"]) for pl in ("U", "V")}
    strata = {s: dict(n=int(len(g)), pass_=int((g.kernel == "PASS").sum())) for s, g in k.groupby("span")}
    by_src = {s: dict(n=int(len(g)), pass_=int((g.kernel == "PASS").sum())) for s, g in k.groupby("source")}
    fail_counts = pd.Series(" ".join(k.kernel_fails.fillna("")).split()).str.replace(r"\d+$", "", regex=True).value_counts().to_dict() if len(k) else {}
    summary = dict(status=verdict, kernel_pass_fraction=frac, n_kernel_compared=int(len(k)), gates=GATES,
                   counts=dict(crossings=len(X), s0=X.s0.value_counts().to_dict(), c33_res=X.c33_res.value_counts().to_dict(),
                               c33_exact=X.c33_exact.value_counts().to_dict()),
                   kernel_by_span=strata, kernel_by_source=by_src, kernel_fail_reasons=fail_counts, stats=stats,
                   limitations=LIMITATIONS)
    (rep / "summary.json").write_text(json.dumps(summary, indent=1, default=float) + "\n")
    L = [f"# central33 vs S0 on {len(X)} full-crossing microscopic ion samples ({a.tag}/{a.rtag})", "",
         f"**Kernel verdict: {verdict}** — {int((k.kernel == 'PASS').sum())}/{len(k)} crossings pass all frozen gates "
         f"(required fraction {GATES['population_pass_fraction']}).", "",
         "Gates (kernel comparison, each plane, 100 and 500 ns): plane charge within 1%, largest strip error below 2% of "
         "the peak strip, centroid within 0.01 strip, same leading strip, |Δw| < 20 µm, |Δu| < 0.1 mm, same strip windows.", "",
         "| Wire span | Compared | Pass |", "|---|---:|---:|"]
    L += [f"| {s} | {v['n']} | {v['pass_']} |" for s, v in strata.items()]
    L += ["", "| Comparison | t (ns) | |Δw| median / p95 / max (mm) | |Δu| median / p95 / max (mm) | U charge |rel| p95 | V charge |rel| p95 |",
          "|---|---:|---|---|---:|---:|"]
    for pair in PAIRS:
        for T in map(str, TIMES):
            s = stats[pair][T]
            f3 = lambda d: "—" if d is None else f"{d['median']:.4f} / {d['p95']:.4f} / {d['max']:.4f}"  # noqa: E731
            fp = lambda d: "—" if d is None else f"{d['p95']:.2e}"  # noqa: E731
            L.append(f"| {pair} | {T} | {f3(s['dw_mm'])} | {f3(s['du_mm'])} | {fp(s['U_charge_rel'])} | {fp(s['V_charge_rel'])} |")
    L += ["", "Kernel failure reasons (counts of crossings x time): " + json.dumps(fail_counts), "",
          "## Limitations", ""] + ["- " + x for x in LIMITATIONS]
    (rep / "summary.md").write_text("\n".join(L) + "\n")
    print((rep / "summary.md").read_text())


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("mode", choices=("check", "run", "status", "report"))
    p.add_argument("--tag", default="v1")
    p.add_argument("--rtag", default="v1")
    p.add_argument("--root", type=Path, default=Path.home() / "na6p/primary_lut_2100_runs")
    p.add_argument("--green-bin", type=Path)
    p.add_argument("--mobility", type=Path)
    p.add_argument("--lut", type=Path)
    p.add_argument("--replay-dir", type=Path)
    p.add_argument("--workers", type=int, default=6)
    p.add_argument("--resume", action="store_true")
    a = p.parse_args()
    need(a.tag.startswith("v") and a.tag[1:].isdigit() and a.rtag.startswith("v") and a.rtag[1:].isdigit(), "bad tag")
    R = a.root.resolve()
    if a.mode in ("check", "run"):
        need(None not in (a.green_bin, a.mobility, a.lut, a.replay_dir), "--green-bin --mobility --lut --replay-dir required")
        a.green_bin, a.mobility, a.lut, a.replay_dir = (Path(x).resolve() for x in (a.green_bin, a.mobility, a.lut, a.replay_dir))
        need(1 <= a.workers <= 16, "workers 1..16")
    {"check": cmd_check, "run": cmd_run, "status": cmd_status, "report": cmd_report}[a.mode](a, R)


if __name__ == "__main__":
    main()
