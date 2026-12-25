#!/usr/bin/env python3
"""Basic MWPC response study (studies 1, 3, 4, 6 of the 2026-12-23 plan) from EXISTING fast-chain runs.

Input: strip_incidence_v2 (2100 V, Ar/CO2 70:30, Heed -> frozen LUT2 -> frozen central33 K2A, 0-7 us, 10 ns bins):
  native  35,806 Geant4 muon crossings (realistic angle/position/momentum mix)
  scan    9,450 controlled 10 GeV/c muons: |theta_w| x theta_u grid, 150 per point, d uniform in the wire cell
No new simulation, no electronics, no noise, no threshold: an idealised induced-charge study.

  python3 mwpc_response.py extract --root R --out NEW_DIR
      one pass over both runs -> NEW_DIR/{native,scan}/{events.csv, strips.npz} (+ manifest.json)
      events.csv: truth (angles, mid-gap position, strip coordinates, distance to the anode), avalanche statistics
      (primaries, avalanche clouds, avalanche charge, anodes and their charge fractions, charge fraction produced above
      the anode plane = sum N (1 + A) / 2 / sum N, A = charge-weighted hemisphere asymmetry, +1 = upper (U) side),
      Heed statistics (clusters, largest cluster electrons and energy transfer)
      strips.npz: per plane ragged strip labels, ion and prompt-electron charges at 25, 50, 100, 200, 500, 1000, 7000 ns
  python3 mwpc_response.py study1 EXTRACT_DIR --out NEW_DIR    individual muons (2x2, 100 and 500 ns) + unusual event
  python3 mwpc_response.py study3 EXTRACT_DIR --out NEW_DIR    strips needed: lead +-n reconstruction, paired
  python3 mwpc_response.py study4 EXTRACT_DIR --out NEW_DIR    U/V charge correlation and asymmetry
  python3 mwpc_response.py study6 EXTRACT_DIR --out NEW_DIR    what determines the cluster width
  python3 mwpc_response.py selftest

Conventions (identical to pi_questions.py strips / reco_residual_study.py):
  strip coordinate in label units (strip m centred at m); U = (w - 0.1 u)/1.7 mm, V = (w + 0.1 u)/1.7 mm at mid-gap
  plane charge = signed sum over the strips of the K2A window (strips under the track's ionisation +- 5)
  centroid = sum k Q_k / sum Q_k; w_reco = 0.85 (U + V) mm, u_reco = 8.5 (V - U) mm; residual = reco - truth (mid-gap)
  sigma68 = half the 16-84 % interval; Q_aval = total avalanche (ion) charge of the crossing, fC
Every output directory is new: the script refuses to overwrite anything.
"""
import argparse
import json
import math
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

TIMES = [25, 50, 100, 200, 500, 1000, 7000]
VERSION = "mwpc-response v1"
PITCH, TAN = 1.7, 0.1


def die(msg):
    sys.exit(f"MWPC-RESPONSE FAILED: {msg}")


def eb(ax, *args, yerr=None, xerr=None, **kw):
    """errorbar with undefined errors drawn as none: some matplotlib versions refuse an error array with no finite value."""
    fix = lambda e: None if e is None else np.nan_to_num(np.asarray(e, float), nan=0.0, posinf=0.0, neginf=0.0)
    return ax.errorbar(*args, yerr=fix(yerr), xerr=fix(xerr), **kw)


def fresh(p):
    p = Path(p)
    if p.exists():
        die(f"{p} exists (refusing overwrite)")
    p.mkdir(parents=True)
    return p


def jdump(path, obj):
    def conv(x):
        if isinstance(x, dict):
            return {str(k): conv(v) for k, v in x.items()}
        if isinstance(x, (list, tuple)):
            return [conv(v) for v in x]
        if isinstance(x, (np.integer,)):
            return int(x)
        if isinstance(x, (np.floating, float)):
            return None if not np.isfinite(x) else float(x)
        if isinstance(x, np.bool_):
            return bool(x)
        return x
    Path(path).write_text(json.dumps(conv(obj), indent=1) + "\n")


def fold_deg(t):
    """as pi_questions.fold_deg: tracks crossing from +v to -v carry angles near +-180 deg."""
    t = float(t)
    return t - math.copysign(180.0, t) if abs(t) > 90.0 else t


# ============================================================================================================ extract
def truth_of(ev, fr):
    tan, pitch, ps = fr["stereo_tan"], fr["strip_pitch_mm"], fr["patch_shift_cm"]
    if abs(tan - TAN) > 1e-12 or abs(pitch - PITCH) > 1e-12:
        die("frame stereo/pitch differ from 0.1 / 1.7 mm")
    u_mid = 0.5 * (ev["u_in_mm"] + ev["u_out_mm"])
    w_mid = 0.5 * (ev["w_in_mm"] + ev["w_out_mm"])
    u_rel = u_mid - 10.0 * ps
    d = u_rel - 3.0 * round(u_rel / 3.0)
    dv = ev["v_out_mm"] - ev["v_in_mm"]
    dw_dv, du_dv = (ev["w_out_mm"] - ev["w_in_mm"]) / dv, (ev["u_out_mm"] - ev["u_in_mm"]) / dv
    return dict(theta_u_deg=fold_deg(ev["theta_u_deg"]), theta_w_deg=fold_deg(ev["theta_w_deg"]),
                tan_tw=dw_dv, tan_tu=du_dv, momentum_GeV=ev["momentum_GeV"], pdg=ev.get("pdg", 0),
                path_mm=ev["path_length_mm"], edep_eV=ev["edep_eV"], u_mid_mm=u_mid, w_mid_mm=w_mid, d_anode_mm=d,
                x_U=(w_mid - tan * u_mid) / pitch, x_V=(w_mid + tan * u_mid) / pitch)


def aval_of(path):
    m = pd.read_csv(path, usecols=["primary", "wire", "N_fC", "A"])
    N = m.N_fC.to_numpy(float)
    tot = float(N.sum())
    q = m.groupby("wire").N_fC.sum().sort_values(ascending=False)
    fr = (q / tot).to_numpy() if tot > 0 else np.zeros(1)
    return dict(n_clouds=len(m), n_aval_primaries=int(m.primary.nunique()), Q_aval_fC=tot,
                n_wires=int((q > 0).sum()), n_wires_1pct=int((fr > 0.01).sum()), n_wires_5pct=int((fr > 0.05).sum()),
                wire_frac_1=float(fr[0]), wire_frac_2=float(fr[1]) if len(fr) > 1 else 0.0,
                wire_frac_3=float(fr[2]) if len(fr) > 2 else 0.0,
                lead_wire=int(q.index[0]), f_up=float((N * (1 + m.A.to_numpy(float)) / 2).sum() / tot) if tot > 0 else np.nan)


def extract_sample(sd, out, workers, times=None):
    times = list(times or TIMES)
    import mip_chain_c33 as MC
    t0 = time.time()
    run = MC.Run(sd / "run")
    acc = run.accepted().reset_index(drop=True)
    ids = acc.id.tolist()
    print(f"{sd.name}: {len(ids)} accepted crossings", flush=True)
    # Heed clusters: largest cluster per crossing (delta electrons)
    cl = pd.read_csv(sd / "heed" / "clusters.csv", usecols=["id", "n_original", "energy_transfer_eV"])
    g = cl.groupby("id")
    hstat = pd.DataFrame({"heed_clusters": g.size(), "heed_electrons": g.n_original.sum(),
                          "max_cluster_electrons": g.n_original.max(), "max_cluster_eV": g.energy_transfer_eV.max()})
    del cl
    print(f"  Heed clusters read ({time.time() - t0:.0f} s)", flush=True)

    def one(i):
        eid = ids[i]
        ev = json.loads((sd / "extract" / f"{eid}.event.json").read_text())
        fr = json.loads((sd / "extract" / f"{eid}.frame.json").read_text())
        return {**truth_of(ev, fr), **aval_of(sd / "moments" / f"{eid}.moments.csv")}

    with ThreadPoolExecutor(workers) as ex:
        info = list(ex.map(one, range(len(ids)), chunksize=64))
    print(f"  truth and avalanche moments read ({time.time() - t0:.0f} s)", flush=True)
    E = pd.concat([acc[["id", "n_primaries", "charge_fC", "n_clouds"]].rename(columns={"n_clouds": "k2a_clouds"}),
                   pd.DataFrame(info)], axis=1)
    E = E.join(hstat, on="id")
    if not np.allclose(E.Q_aval_fC, E.charge_fC, rtol=1e-6, atol=1e-6):
        die(f"{sd.name}: moments avalanche charge differs from the K2A run's charge_fC")
    if not (E.n_clouds == E.k2a_clouds).all():
        die(f"{sd.name}: moments cloud count differs from the K2A run")
    # strips
    planes = {p: dict(off=[0], lab=[], ion=[], ele=[]) for p in "UV"}
    nb_t = [int(math.floor(T / 10.0 + 1e-9)) for T in times]
    for i, r in enumerate(acc.itertuples(index=False)):
        if float(r.dt_ns) != 10.0:
            die("dt != 10 ns")
        w = run.waves(r)
        for p in "UV":
            lab, ion, ele = w[p]
            ci, ce = np.cumsum(ion, 1) * 10.0, np.cumsum(ele, 1) * 10.0
            P = planes[p]
            P["lab"].append(lab.astype(np.int32))
            P["ion"].append(np.stack([ci[:, n - 1] for n in nb_t], 1).astype(np.float32))
            P["ele"].append(np.stack([ce[:, n - 1] for n in nb_t], 1).astype(np.float32))
            P["off"].append(P["off"][-1] + len(lab))
        if (i + 1) % 5000 == 0:
            print(f"  strips {i + 1}/{len(acc)} ({time.time() - t0:.0f} s)", flush=True)
    arr = {}
    for p in "UV":
        P = planes[p]
        arr[f"{p}_off"] = np.array(P["off"], np.int64)
        arr[f"{p}_lab"] = np.concatenate(P["lab"])
        arr[f"{p}_ion"] = np.concatenate(P["ion"])
        arr[f"{p}_ele"] = np.concatenate(P["ele"])
        E[f"n_strips_{p}"] = np.diff(arr[f"{p}_off"])
    # parity with the run's own plane integrals (ion+electron per plane) at every time
    unchecked = [T for T in times if f"U_ion_fC_t{T}" not in acc.columns]
    for p in "UV":
        for k, T in enumerate(times):
            if T in unchecked:      # the run stores no integral at this time: the same waveforms, no independent check
                continue
            s = np.add.reduceat(arr[f"{p}_ion"][:, k] + arr[f"{p}_ele"][:, k], arr[f"{p}_off"][:-1])
            ref = acc[f"{p}_ion_fC_t{T}"].to_numpy(float) + acc[f"{p}_electron_fC_t{T}"].to_numpy(float)
            if not np.allclose(s, ref, rtol=1e-4, atol=1e-4):
                die(f"{sd.name}: plane {p} charge at {T} ns differs from the run's integral")
    o = fresh(out / sd.name)
    E.drop(columns=["k2a_clouds"]).to_csv(o / "events.csv", index=False, float_format="%.9g")
    np.savez_compressed(o / "strips.npz", times=np.array(times), **arr)
    print(f"  wrote {o} ({time.time() - t0:.0f} s)", flush=True)
    return dict(crossings=len(E), seconds=time.time() - t0, run=str(sd / "run"), times_ns=times,
                times_without_run_integral=unchecked,
                run_meta={k: run.meta[k] for k in ("driver", "kernel_id", "config", "manifest_sha256")})


def cmd_extract(a):
    R = Path(a.root).expanduser().resolve()
    base = R / a.run_dir
    for s in a.samples.split(","):
        if not (base / s / "run" / "run.json").is_file():
            die(f"{base / s}/run/run.json missing: is the run complete?")
    extra = list(getattr(a, "extra_times", None) or [])
    if any(T % 10 or T <= 0 or T > 7000 for T in extra):
        die("added integration times must be multiples of 10 ns in (0, 7000]")
    times = sorted(set(TIMES) | set(extra))
    out = fresh(Path(a.out).expanduser())
    man = dict(version=VERSION, source=str(base), times_ns=times, samples={})
    for s in a.samples.split(","):
        man["samples"][s] = extract_sample(base / s, out, a.workers, times)
    jdump(out / "manifest.json", man)
    print("done", out)


# ============================================================================================================== load
class Sample:
    """events + per-plane padded strip charges (NaN outside the window)."""

    def __init__(self, d, name):
        self.name = name
        self.E = pd.read_csv(Path(d) / name / "events.csv")
        z = np.load(Path(d) / name / "strips.npz")
        self.times = list(z["times"])
        self.N = len(self.E)
        self.pad = {}
        for p in "UV":
            off = z[f"{p}_off"]
            n = np.diff(off)
            nmax = int(n.max())
            row = np.repeat(np.arange(self.N), n)
            col = np.arange(off[-1]) - np.repeat(off[:-1], n)
            L = np.full((self.N, nmax), np.nan)
            L[row, col] = z[f"{p}_lab"]
            I = np.full((self.N, nmax, len(self.times)), np.nan)
            Ee = np.full((self.N, nmax, len(self.times)), np.nan)
            I[row, col] = z[f"{p}_ion"]
            Ee[row, col] = z[f"{p}_ele"]
            self.pad[p] = (L, I, Ee, n)

    def q(self, p, T, comp="total"):
        """(labels [N, n], charge [N, n]) at T ns; NaN outside the window."""
        L, I, Ee, n = self.pad[p]
        k = self.times.index(T)
        q = {"total": I[:, :, k] + Ee[:, :, k], "ion": I[:, :, k], "electron": Ee[:, :, k]}[comp]
        return L, q


def plane_stats(L, q, x_true):
    """per event: plane charge, centroid, residual, RMS width (signed charges), lead strip index and label."""
    tot = np.nansum(q, 1)
    cen = np.nansum(q * L, 1) / tot
    width = np.sqrt(np.clip(np.nansum(q * (L - cen[:, None]) ** 2, 1) / tot, 0, None))
    lead = np.nanargmax(np.where(np.isfinite(q), q, -np.inf), 1)
    lead_lab = L[np.arange(len(L)), lead]
    return dict(Q=tot, cen=cen, res=cen - x_true, width=width, lead=lead, lead_lab=lead_lab)


def s68(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) < 5:
        return np.nan
    lo, hi = np.percentile(x, [15.865, 84.135])
    return 0.5 * (hi - lo)


def band(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if not len(x):
        return np.nan, np.nan, np.nan
    return tuple(np.percentile(x, [15.865, 50, 84.135]))


def boot(fn, *xs, n=200, seed=1):
    """bootstrap standard error of fn over paired arrays (same resampled indices for all)."""
    rng = np.random.default_rng(seed)
    N = len(xs[0])
    if N < 20:
        return np.nan
    v = [fn(*(x[idx] for x in xs)) for idx in (rng.integers(0, N, N) for _ in range(n))]
    return float(np.nanstd(v))


SAMPLE_LINE = "Heed + LUT2 + K2A (central33), 2100 V, Ar/CO$_2$ 70:30"


def selection(E, name):
    tw, tu = E.theta_w_deg.abs(), E.theta_u_deg.abs()
    sel = {"all": tw < 45,
           "normal": (tw < 5) & (tu < 5),
           "tw5_20": (tw >= 5) & (tw < 20),
           "tw20_45": (tw >= 20) & (tw < 45),
           "tu_gt15": (tw < 45) & (tu >= 15)}
    return sel[name].to_numpy()


SEL_TEXT = {"all": "|θ$_w$| < 45°", "normal": "|θ$_w$|, |θ$_u$| < 5°", "tw5_20": "5° ≤ |θ$_w$| < 20°",
            "tw20_45": "20° ≤ |θ$_w$| < 45°", "tu_gt15": "|θ$_u$| ≥ 15°, |θ$_w$| < 45°"}


# =========================================================================================================== study 3
def recon_lead(L, q, x_true, n):
    """centroid over the lead strip +- n (lead chosen per plane); n=None = full window.
    returns residual, retained fraction of the full-window plane charge, truncated flag (requested strips beyond the
    window: those strips are missing, the centroid uses the available ones)."""
    valid = np.isfinite(q)
    tot = np.nansum(q, 1)
    if n is None:
        m = valid
        trunc = np.zeros(len(L), bool)
    else:
        lead = np.nanargmax(np.where(valid, q, -np.inf), 1)
        k = np.arange(L.shape[1])[None, :]
        m = valid & (np.abs(k - lead[:, None]) <= n)
        ns = valid.sum(1)
        trunc = (lead - n < 0) | (lead + n > ns - 1)
    qq = np.where(m, q, 0.0)
    s = qq.sum(1)
    cen = (qq * np.nan_to_num(L)).sum(1) / s
    return cen - x_true, s / tot, trunc


def metrics(r, u=False):
    r = r[np.isfinite(r)]
    out = dict(n=len(r), mean=r.mean(), sem=r.std() / math.sqrt(len(r)), std=r.std(), rmse=math.sqrt((r ** 2).mean()),
               s68=s68(r), s68_err=boot(s68, r), p95abs=np.percentile(np.abs(r), 95),
               p95abs_err=boot(lambda x: np.percentile(np.abs(x), 95), r))
    if u:
        out["frac_gt1mm"] = float((np.abs(r) > 1).mean())
        out["frac_gt1mm_err"] = math.sqrt(out["frac_gt1mm"] * (1 - out["frac_gt1mm"]) / len(r))
    return out


def cmd_study3(a):
    import atlas_style as S
    S.style(11)
    s = Sample(a.extract, "native")
    E = s.E
    out = fresh(a.out)
    configs = [0, 1, 2, 3, 4, 5, None]
    names = {None: "full"} | {n: f"lead+-{n}" for n in range(6)}
    rows, paired = [], []
    keep = {}
    for T in (100, 500):
        res = {}
        for n in configs:
            rU, fU, tU = recon_lead(*s.q("U", T), E.x_U.to_numpy(), n)
            rV, fV, tV = recon_lead(*s.q("V", T), E.x_V.to_numpy(), n)
            res[n] = (0.85 * (rU + rV), 8.5 * (rV - rU), 0.5 * (fU + fV), tU | tV)
        keep[T] = res
        for sel in ("all", "normal", "tw5_20", "tw20_45", "tu_gt15"):
            m = selection(E, sel)
            dw0, du0 = res[None][0][m], res[None][1][m]
            for n in configs:
                dw, du, f, tr = (x[m] for x in res[n])
                mw, mu = metrics(dw), metrics(du, u=True)
                row = dict(time_ns=T, selection=sel, config=names[n], strips=(2 * n + 1) if n is not None else -1,
                           n=int(m.sum()), retained_mean=f.mean(), retained_sem=f.std() / math.sqrt(len(f)),
                           truncated_frac=tr.mean())
                row |= {f"w_{k}": v for k, v in mw.items() if k != "n"} | {f"u_{k}": v for k, v in mu.items() if k != "n"}
                # paired with the full window: same events
                for c, x, x0 in (("w", dw, dw0), ("u", du, du0)):
                    d = x - x0
                    row[f"{c}_paired_mean_shift"] = np.nanmean(d)
                    row[f"{c}_paired_shift_rms"] = np.nanstd(d)
                    row[f"{c}_d_s68"] = s68(x) - s68(x0)
                    row[f"{c}_d_s68_err"] = boot(lambda p, q: s68(p) - s68(q), x, x0)
                rows.append(row)
    D = pd.DataFrame(rows)
    D.to_csv(out / "study3_strips_needed.csv", index=False, float_format="%.6g")
    # per-event residuals for the record (all configurations, 100 and 500 ns, |theta_w| < 45 deg)
    m = selection(E, "all")
    pe = E.loc[m, ["id", "theta_w_deg", "theta_u_deg", "d_anode_mm", "Q_aval_fC"]].copy()
    for T in (100, 500):
        for n in configs:
            pe[f"dw_{names[n]}_t{T}"] = keep[T][n][0][m]
            pe[f"du_{names[n]}_t{T}"] = keep[T][n][1][m]
    pe.to_csv(out / "study3_per_event_residuals.csv.gz", index=False, float_format="%.6g")

    import matplotlib.pyplot as plt
    xs = [1, 3, 5, 7, 9, 11, 13]
    xl = ["1", "3", "5", "7", "9", "11", "full"]

    def series(T, sel, col):
        d = D[(D.time_ns == T) & (D.selection == sel)].set_index("config").loc[[names[n] for n in configs]]
        return d[col].to_numpy(), d[col + "_err"].to_numpy() if col + "_err" in d else None

    fig, ax = plt.subplots(2, 2, figsize=(11, 8.4))
    nn = int(selection(E, "all").sum())
    for T in (100, 500):
        kw = dict(color="k", mfc="k" if T == 100 else "white", ls=S.LS[T], marker="o", label=f"0–{T} ns")
        y, _ = series(T, "all", "retained_mean")
        ax[0, 0].plot(xs, y, **kw)
        for i, (c, lab) in enumerate((("w", "w"), ("u", "u"))):
            y, e = series(T, "all", f"{c}_s68")
            a_ = ax[0, 1] if c == "w" else ax[1, 0]
            eb(a_, xs, y, yerr=e, **kw)
        for c, col in (("w", S.COL["U"]), ("u", S.COL["V"])):
            y, e = series(T, "all", f"{c}_d_s68")
            y0, _ = series(T, "all", f"{c}_s68")
            eb(ax[1, 1], xs, 100 * y / y0[-1], yerr=100 * e / y0[-1], color=col, marker="o" if T == 100 else "s",
                              mfc=col if T == 100 else "white", ls=S.LS[T], label=f"{c}, 0–{T} ns")
    for a_ in ax.ravel():
        a_.set_xticks(xs, xl)
        a_.set_xlim(0, 14)
    ax[0, 0].set_ylim(0, 1.25)
    S.axes(ax[0, 0], "Strips used (lead ± n)", "Retained fraction of plane charge")
    S.axes(ax[0, 1], "Strips used (lead ± n)", "σ$_{68}$(w$_{reco}$ − w$_{true}$) [mm]")
    S.axes(ax[1, 0], "Strips used (lead ± n)", "σ$_{68}$(u$_{reco}$ − u$_{true}$) [mm]")
    S.axes(ax[1, 1], "Strips used (lead ± n)", "Δσ$_{68}$ vs full window [%]")
    ax[1, 1].axhline(0, color="0.6", lw=0.8, ls=":")
    for a_, t in zip(ax.ravel(), "abcd"):
        S.label(a_, 0.05, 0.95, [f"Geant4 μ, {nn:,} crossings, {SEL_TEXT['all']}"])
        S.tag(a_, f"({t})")
        a_.legend(loc="lower right" if a_ is ax[0, 0] else "upper right", bbox_to_anchor=(1, 0.80) if a_ is not ax[0, 0] else None)
    for a_ in (ax[0, 1], ax[1, 0]):
        a_.set_ylim(0, None)
        lo, hi = a_.get_ylim()
        a_.set_ylim(0, hi * 1.45)
    lo, hi = ax[1, 1].get_ylim()
    ax[1, 1].set_ylim(lo, hi + 0.5 * (hi - lo))
    fig.tight_layout()
    S.save(fig, out / "study3_strips_needed")

    fig, ax = plt.subplots(2, 2, figsize=(11, 8.4))
    sels = ("normal", "tw5_20", "tw20_45", "tu_gt15")
    cols = (S.COL["k"], S.COL["U"], S.COL["V"], S.COL["green"])
    for (c, T), a_ in zip((("w", 100), ("u", 100), ("w", 500), ("u", 500)), ax.ravel()):
        for sel, col in zip(sels, cols):
            y, e = series(T, sel, f"{c}_s68")
            nsel = int(selection(E, sel).sum())
            eb(a_, xs, y, yerr=e, color=col, marker="o", mfc=col if T == 100 else "white", ls=S.LS[T],
                        label=f"{SEL_TEXT[sel]} ({nsel:,})")
        a_.set_xticks(xs, xl)
        a_.set_xlim(0, 14)
        S.axes(a_, "Strips used (lead ± n)", f"σ$_{{68}}$({c}$_{{reco}}$ − {c}$_{{true}}$) [mm]")
        a_.set_ylim(0, a_.get_ylim()[1] * 1.6)
        S.label(a_, 0.05, 0.95, [f"Geant4 μ, 0–{T} ns"])
        a_.legend(loc="upper right", fontsize=S.FS * 0.75)
    fig.tight_layout()
    S.save(fig, out / "study3_strips_needed_by_angle")
    jdump(out / "summary.json", dict(version=VERSION, sample="native", crossings_all=nn,
                                     note="paired: every configuration uses the same events; truncated = requested "
                                          "strips beyond the K2A window (centroid uses the available ones)",
                                     table=D[D.selection == "all"].to_dict("records")))
    print(D[D.selection == "all"][["time_ns", "config", "retained_mean", "truncated_frac", "w_s68", "u_s68", "u_frac_gt1mm"]]
          .to_string(index=False))


# =========================================================================================================== study 4
def corr(x, y):
    m = np.isfinite(x) & np.isfinite(y)
    x, y = x[m], y[m]
    r = float(np.corrcoef(x, y)[0, 1])
    rs = float(np.corrcoef(pd.Series(x).rank(), pd.Series(y).rank())[0, 1])
    return dict(pearson=r, pearson_err=(1 - r * r) / math.sqrt(len(x) - 1), spearman=rs, n=int(len(x)))


def binned_stats(x, y, edges, min_n=30):
    rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (x >= lo) & (x < hi) & np.isfinite(y)
        if m.sum() < min_n:
            continue
        v = y[m]
        p16, p50, p84 = band(v)
        rows.append(dict(lo=lo, hi=hi, x_mean=float(x[m].mean()), n=int(m.sum()), mean=v.mean(),
                         sem=v.std() / math.sqrt(len(v)), rms=v.std(),  # 'rms' = SD about the bin mean (kept as column name)
                          rms_err=v.std() / math.sqrt(2 * (len(v) - 1)),
                         median=p50, p16=p16, p84=p84, s68=0.5 * (p84 - p16)))
    return pd.DataFrame(rows)


def qedges(x, n):
    x = x[np.isfinite(x)]
    e = np.unique(np.percentile(x, np.linspace(0, 100, n + 1)))
    e[-1] += 1e-9
    return e


def cmd_study4(a):
    import atlas_style as S
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    S.style(11)
    s = Sample(a.extract, "native")
    E = s.E
    out = fresh(a.out)
    m = selection(E, "all")
    res, figs = {}, {}
    tables = []
    for T in (100, 500):
        QU = np.nansum(s.q("U", T)[1], 1)[m]
        QV = np.nansum(s.q("V", T)[1], 1)[m]
        Qa = E.Q_aval_fC.to_numpy()[m]
        fU, fV = QU / Qa, QV / Qa
        A = (QU - QV) / (QU + QV)
        r = dict(abs_QU_QV=corr(QU, QV), frac_U_V=corr(fU, fV),
                 A_UV=dict(mean=A.mean(), sem=A.std() / math.sqrt(len(A)), rms=A.std(), p16=band(A)[0],
                           median=band(A)[1], p84=band(A)[2], s68=s68(A)),
                 A_vs_f_up=corr(A, E.f_up.to_numpy()[m]),
                 A_vs_Qaval=corr(np.abs(A), Qa), n=int(m.sum()))
        # dependence of the asymmetry spread on avalanche and track variables
        dep = {}
        for var, edges in (("Q_aval_fC", qedges(Qa, 12)), ("n_primaries", qedges(E.n_primaries.to_numpy()[m].astype(float), 10)),
                           ("n_clouds", qedges(E.n_clouds.to_numpy()[m].astype(float), 10)),
                           ("n_wires_5pct", np.array([0.5, 1.5, 2.5, 3.5, 9.5])),
                           ("abs_theta_w", np.array([0, 5, 10, 15, 20, 30, 45.])),
                           ("abs_theta_u", np.array([0, 5, 10, 15, 20, 30, 45.])),
                           ("f_up", np.linspace(0, 1, 11)), ("abs_d_anode_mm", np.linspace(0, 1.5, 7))):
            x = {"abs_theta_w": E.theta_w_deg.abs(), "abs_theta_u": E.theta_u_deg.abs(),
                 "abs_d_anode_mm": E.d_anode_mm.abs()}.get(var, E[var] if var in E else None).to_numpy(float)[m]
            b = binned_stats(x, A, edges)
            b.insert(0, "variable", var)
            b.insert(0, "time_ns", T)
            tables.append(b)
            dep[var] = b
        res[T] = r
        figs[T] = (QU, QV, fU, fV, A, Qa, dep)
    pd.concat(tables).to_csv(out / "study4_asymmetry_binned.csv", index=False, float_format="%.6g")
    jdump(out / "summary.json", dict(version=VERSION, sample="native", selection=SEL_TEXT["all"], results=res,
                                     definitions=dict(Q_U="signed sum over the U window strips", Q_aval="avalanche charge",
                                                      A_UV="(Q_U - Q_V)/(Q_U + Q_V)",
                                                      f_up="avalanche charge produced on the upper (U) side of the anode plane")))
    for T in (100, 500):
        QU, QV, fU, fV, A, Qa, dep = figs[T]
        r = res[T]
        fig, ax = plt.subplots(2, 2, figsize=(11, 8.6))
        hi = np.percentile(np.r_[QU, QV], 99.5)
        h = ax[0, 0].hist2d(QU, QV, bins=80, range=[[0, hi], [0, hi]], cmap="viridis", norm=LogNorm(), cmin=1)
        ax[0, 0].set_ylim(0, 1.45 * hi)
        fig.colorbar(h[3], ax=ax[0, 0], pad=0.01).set_label("Crossings", loc="top")
        S.axes(ax[0, 0], f"Q$_U$ (0–{T} ns) [fC]", f"Q$_V$ (0–{T} ns) [fC]")
        flo, fhi = np.percentile(np.r_[fU, fV], [0.2, 99.8])
        h = ax[0, 1].hist2d(fU, fV, bins=80, range=[[flo, fhi], [flo, fhi]], cmap="viridis", norm=LogNorm(), cmin=1)
        ax[0, 1].set_ylim(flo, fhi + 0.45 * (fhi - flo))
        fig.colorbar(h[3], ax=ax[0, 1], pad=0.01).set_label("Crossings", loc="top")
        S.axes(ax[0, 1], "Q$_U$ / Q$_{aval}$", "Q$_V$ / Q$_{aval}$")
        st = r["A_UV"]
        amax = float(np.percentile(np.abs(A), 99.9)) * 1.1
        ax[1, 0].hist(A, bins=100, range=(-amax, amax), histtype="step", color="k", lw=1.2,
                      label=f"Mean {st['mean']:+.4f}\nSD {st['rms']:.4f}\n68%: [{st['p16']:+.3f}, {st['p84']:+.3f}]")
        ax[1, 0].set_yscale("log")
        ax[1, 0].set_ylim(0.5, ax[1, 0].get_ylim()[1] * 30)
        from matplotlib.ticker import MaxNLocator
        ax[1, 0].xaxis.set_major_locator(MaxNLocator(5))
        S.axes(ax[1, 0], "A$_{UV}$ = (Q$_U$ − Q$_V$)/(Q$_U$ + Q$_V$)", f"Crossings / {2 * amax / 100:.3g}")
        S.label(ax[1, 0], 0.05, 0.95, [f"{r['n']:,} crossings, 0–{T} ns"])
        ax[1, 0].legend(loc="upper right", handlelength=0)
        b = dep["Q_aval_fC"]
        ax[1, 1].fill_between(b.x_mean, b.p16, b.p84, color=S.COL["band"], lw=0, label="Central 68%")
        eb(ax[1, 1], b.x_mean, b["mean"], yerr=b["sem"], fmt="o", color="k", label="Mean")
        ax[1, 1].plot(b.x_mean, b.rms, "s--", color=S.COL["V"], mfc="white", label="SD about the bin mean")
        ax[1, 1].axhline(0, color="0.6", lw=0.8, ls=":")
        ax[1, 1].set_xscale("log")
        S.axes(ax[1, 1], "Q$_{aval}$ [fC] (deciles)", "A$_{UV}$")
        lo, hi2 = ax[1, 1].get_ylim()
        ax[1, 1].set_ylim(lo, hi2 + 0.6 * (hi2 - lo))
        S.label(ax[1, 1], 0.05, 0.95, [f"0–{T} ns"])
        ax[1, 1].legend(loc="upper right")
        for a_, t in zip(ax.ravel(), "abcd"):
            if a_ in (ax[0, 0], ax[0, 1]):
                S.label(a_, 0.05, 0.95, [f"{r['n']:,} crossings, 0–{T} ns",
                                         f"r = {(r['abs_QU_QV'] if a_ is ax[0, 0] else r['frac_U_V'])['pearson']:+.3f}"])
            S.tag(a_, f"({t})")
        fig.tight_layout()
        S.save(fig, out / f"study4_uv_correlation_t{T}")
        # dependence figure
        fig, ax = plt.subplots(2, 2, figsize=(11, 8.4))
        for a_, (var, xl) in zip(ax.ravel(), (("n_primaries", "Primary electrons"), ("n_wires_5pct", "Anodes with > 5% of the charge"),
                                              ("abs_theta_u", "|θ$_u$| [deg]"), ("f_up", "Avalanche charge fraction above the anode plane"))):
            b = dep[var]
            eb(a_, b.x_mean, b.rms, yerr=b.rms_err, fmt="o", color="k", label="SD(A$_{UV}$) about the bin mean")
            eb(a_, b.x_mean, b["mean"], yerr=b["sem"], fmt="s", color=S.COL["V"], mfc="white", label="Mean A$_{UV}$")
            a_.axhline(0, color="0.6", lw=0.8, ls=":")
            S.axes(a_, xl, "A$_{UV}$")
            lo, hi2 = a_.get_ylim()
            a_.set_ylim(lo, hi2 + 0.6 * (hi2 - lo))
            S.label(a_, 0.05, 0.95, [f"{r['n']:,} crossings, 0–{T} ns", f"{int(b.n.min()):,}–{int(b.n.max()):,} per point"])
            a_.legend(loc="upper right")
        for a_, t in zip(ax.ravel(), "abcd"):
            S.tag(a_, f"({t})")
        fig.tight_layout()
        S.save(fig, out / f"study4_asymmetry_dependence_t{T}")
    print(json.dumps({T: {k: res[T][k] for k in ("abs_QU_QV", "frac_U_V", "A_UV", "A_vs_f_up")} for T in res},
                     indent=1, default=float))


# =========================================================================================================== study 6
def cmd_study6(a):
    import atlas_style as S
    import matplotlib.pyplot as plt
    S.style(11)
    s = Sample(a.extract, "native")
    E = s.E
    out = fresh(a.out)
    m = selection(E, "all")
    W = {}
    for T in s.times:
        for p in "UV":
            st = plane_stats(*s.q(p, T), E[f"x_{p}"].to_numpy())
            W[(p, T)] = st["width"]
    tables = []

    def add(var, x, edges, T=100, label=None):
        for p in "UV":
            b = binned_stats(x[m], W[(p, T)][m], edges)
            b.insert(0, "plane", p)
            b.insert(0, "variable", var)
            b.insert(0, "time_ns", T)
            tables.append(b)
    Qa = E.Q_aval_fC.to_numpy(float)
    vars_ = {"Q_aval_fC": (Qa, qedges(Qa[m], 12)),
             "n_primaries": (E.n_primaries.to_numpy(float), qedges(E.n_primaries.to_numpy(float)[m], 10)),
             "n_wires_5pct": (E.n_wires_5pct.to_numpy(float), np.array([0.5, 1.5, 2.5, 3.5, 9.5])),
             "abs_theta_w": (E.theta_w_deg.abs().to_numpy(), np.array([0, 2.5, 5, 7.5, 10, 15, 20, 25, 30, 35, 40, 45.])),
             "abs_theta_u": (E.theta_u_deg.abs().to_numpy(), np.array([0, 2.5, 5, 7.5, 10, 15, 20, 25, 30, 45.])),
             "d_anode_mm": (E.d_anode_mm.to_numpy(), np.linspace(-1.5, 1.5, 13)),
             "frac_in_strip_U": (E.x_U.to_numpy() - np.floor(E.x_U.to_numpy() + 0.5), np.linspace(-0.5, 0.5, 11)),
             "frac_in_strip_V": (E.x_V.to_numpy() - np.floor(E.x_V.to_numpy() + 0.5), np.linspace(-0.5, 0.5, 11))}
    for T in (100, 500):
        for var, (x, e) in vars_.items():
            add(var, x, e, T)
    B = pd.concat(tables)
    # integration time (near-normal and all)
    trow = []
    for sel in ("all", "normal", "tw20_45"):
        ms = selection(E, sel)
        for T in s.times:
            for p in "UV":
                p16, p50, p84 = band(W[(p, T)][ms])
                trow.append(dict(selection=sel, time_ns=T, plane=p, n=int(ms.sum()), median=p50, p16=p16, p84=p84,
                                 mean=np.nanmean(W[(p, T)][ms])))
    TT = pd.DataFrame(trow)
    # window truncation: RMS over lead +- n against the full window (n = 3, 4, 5), 100 ns, near-normal crossings
    trunc = []
    for p in "UV":
        L, q = s.q(p, 100)
        valid = np.isfinite(q)
        lead = np.nanargmax(np.where(valid, q, -np.inf), 1)
        k = np.arange(L.shape[1])[None, :]
        for n in (2, 3, 4, 5, None):
            mm = valid if n is None else valid & (np.abs(k - lead[:, None]) <= n)
            qq = np.where(mm, q, 0)
            tot = qq.sum(1)
            c = (qq * np.nan_to_num(L)).sum(1) / tot
            w = np.sqrt(np.clip((qq * (np.nan_to_num(L) - c[:, None]) ** 2).sum(1) / tot, 0, None))
            for sel in ("all", "normal"):
                ms = selection(E, sel)
                p16, p50, p84 = band(w[ms])
                trunc.append(dict(plane=p, strips="full" if n is None else 2 * n + 1, selection=sel, median=p50,
                                  mean=float(np.nanmean(w[ms])), p16=p16, p84=p84))
    TR = pd.DataFrame(trunc)
    B.to_csv(out / "study6_width_binned.csv", index=False, float_format="%.6g")
    TT.to_csv(out / "study6_width_vs_time.csv", index=False, float_format="%.6g")
    TR.to_csv(out / "study6_width_window_truncation.csv", index=False, float_format="%.6g")
    dUV = W[("U", 100)][m] - W[("V", 100)][m]
    summ = dict(version=VERSION, sample="native", n=int(m.sum()), selection=SEL_TEXT["all"],
                width_100ns={p: dict(zip(("p16", "median", "p84"), band(W[(p, 100)][m]))) | {"mean": float(np.nanmean(W[(p, 100)][m]))} for p in "UV"},
                width_U_minus_V_100ns=dict(mean=float(np.nanmean(dUV)), rms=float(np.nanstd(dUV)), s68=s68(dUV)),
                corr_width_vs={v: corr(vars_[v][0][m], W[("U", 100)][m]) for v in ("Q_aval_fC", "n_primaries", "n_wires_5pct", "abs_theta_w")})
    jdump(out / "summary.json", summ)

    def panel(a_, var, xl, T=100, log=False, step=False):
        for p, mk in (("U", "o"), ("V", "s")):
            b = B[(B.variable == var) & (B.plane == p) & (B.time_ns == T)]
            off = 0 if p == "U" else (0.08 if step else 0)
            a_.fill_between(b.x_mean + off, b.p16, b.p84, color=S.COL[p], alpha=0.18, lw=0)
            a_.plot(b.x_mean + off, b["median"], mk + "-", color=S.COL[p], label=f"{p}: median, 68% band")
        if log:
            a_.set_xscale("log")
        S.axes(a_, xl, "RMS cluster width [strips]")
        bb = B[(B.variable == var) & (B.time_ns == T)]
        lo, hi = bb.p16.min(), bb.p84.max()
        a_.set_ylim(lo - 0.05 * (hi - lo), hi + 0.7 * (hi - lo))
        nb = B[(B.variable == var) & (B.time_ns == T)].n
        S.label(a_, 0.05, 0.95, [f"Geant4 μ, {int(m.sum()):,} crossings, 0–{T} ns",
                                 f"{int(nb.min()):,}–{int(nb.max()):,} per point"])
        a_.legend(loc="upper right", bbox_to_anchor=(1, 0.80))
    fig, ax = plt.subplots(2, 2, figsize=(11, 8.4))
    panel(ax[0, 0], "Q_aval_fC", "Q$_{aval}$ [fC] (deciles)", log=True)
    panel(ax[0, 1], "n_primaries", "Primary electrons (deciles)")
    panel(ax[1, 0], "n_wires_5pct", "Anodes with > 5% of the avalanche charge", step=True)
    panel(ax[1, 1], "abs_theta_w", "|θ$_w$| [deg]")
    for _, rr in B[(B.variable == "n_wires_5pct") & (B.plane == "U") & (B.time_ns == 100)].iterrows():
        ax[1, 0].annotate(f"n = {int(rr.n):,}", (rr.x_mean, rr.p16), xytext=(0, -14), textcoords="offset points",
                          ha="center", va="top", fontsize=S.FS * 0.75)
    lo, hi = ax[1, 0].get_ylim()
    ax[1, 0].set_ylim(lo - 0.12 * (hi - lo), hi)
    for a_, t in zip(ax.ravel(), "abcd"):
        S.tag(a_, f"({t})")
    fig.tight_layout()
    S.save(fig, out / "study6_width_drivers")
    fig, ax = plt.subplots(2, 2, figsize=(11, 8.4))
    panel(ax[0, 0], "frac_in_strip_U", "Track position within its strip (U) [strip]")
    panel(ax[0, 1], "d_anode_mm", "Distance to the nearest anode at mid-gap [mm]")
    for p, mk in (("U", "o"), ("V", "s")):
        for sel, ls in (("normal", "-"), ("tw20_45", "--")):
            t = TT[(TT.plane == p) & (TT.selection == sel)]
            ax[1, 0].plot(t.time_ns.map(t_eff), t["median"], mk + ls, color=S.COL[p], mfc=S.COL[p] if sel == "normal" else "white",
                          label=f"{p}, {SEL_TEXT[sel]}")
    ax[1, 0].set_xscale("log")
    lo, hi = TT["median"].min(), TT["median"].max()
    ax[1, 0].set_ylim(lo - 0.1 * (hi - lo + 0.01), hi + 0.8 * (hi - lo + 0.01))
    S.axes(ax[1, 0], "Integration time [ns]", "Median RMS width [strips]")
    S.label(ax[1, 0], 0.05, 0.95, ["Geant4 μ; first point: 0–20 ns"])
    ax[1, 0].legend(loc="upper right", bbox_to_anchor=(1, 0.80), fontsize=S.FS * 0.75)
    ax[1, 1].hist(dUV, bins=120, range=(-0.6, 0.6), histtype="step", color="k", lw=1.2,
                  label=f"Mean {np.nanmean(dUV):+.4f}\nRMS {np.nanstd(dUV):.4f}")
    ax[1, 1].set_yscale("log")
    ax[1, 1].set_ylim(0.5, ax[1, 1].get_ylim()[1] * 30)
    S.axes(ax[1, 1], "Width$_U$ − Width$_V$ [strips]", "Crossings / 0.01 strips")
    S.label(ax[1, 1], 0.05, 0.95, [f"{int(m.sum()):,} crossings, 0–100 ns"])
    ax[1, 1].legend(loc="upper right", handlelength=0)
    for a_, t in zip(ax.ravel(), "abcd"):
        S.tag(a_, f"({t})")
    fig.tight_layout()
    S.save(fig, out / "study6_width_position_time")
    print(json.dumps(summ, indent=1, default=float))
    print(TR.to_string(index=False))


# =========================================================================================================== study 2
def cmd_study2(a):
    """scan across one strip pitch (strip_pitch_scan.py sample 'scan'): sharing, mean reco, bias and sigma68 vs w."""
    import atlas_style as S
    import matplotlib.pyplot as plt
    S.style(11)
    s = Sample(a.extract, "scan")
    E = s.E
    out = fresh(a.out)
    idp = E.id.str.extract(r"pitch_d(\d{4})_w([+-]\d{4})_")
    if idp.isna().any().any():
        die("not a strip_pitch_scan sample (ids pitch_dNNNN_w+NNNN_k)")
    E["d_set"], E["delta"] = idp[0].astype(int) / 1000, idp[1].astype(int) / 1000
    w0 = 100.3
    E["w_true_rel"] = E.w_mid_mm - w0
    if not np.allclose(E.w_true_rel, E.delta, atol=1e-6):
        die("truth w differs from the id position")
    k_ref = {"U": int(round((w0 - TAN * 102.0) / PITCH)), "V": int(round((w0 + TAN * 102.0) / PITCH))}   # 53, 65
    rows, share = [], []
    for T in (100, 500):
        st = {p: plane_stats(*s.q(p, T), E[f"x_{p}"].to_numpy()) for p in "UV"}
        dw = 0.85 * (st["U"]["res"] + st["V"]["res"])
        du = 8.5 * (st["V"]["res"] - st["U"]["res"])
        wrec = 0.85 * (st["U"]["cen"] + st["V"]["cen"]) - w0
        fr = {}
        for p in "UV":
            L, q = s.q(p, T)
            tot = np.nansum(q, 1)
            for k in range(-2, 3):
                fr[(p, k)] = np.nansum(np.where(L == k_ref[p] + k, q, 0), 1) / tot
        for (d, dl), g in E.groupby(["d_set", "delta"]):
            i = g.index.to_numpy()
            row = dict(time_ns=T, d_mm=d, delta_mm=dl, n=len(i), w_reco_rel_mean=np.mean(wrec[i]),
                       w_reco_rel_sem=np.std(wrec[i]) / math.sqrt(len(i)))
            for c, x in (("w", dw[i]), ("u", du[i])):
                row |= {f"{c}_bias": np.mean(x), f"{c}_bias_sem": np.std(x) / math.sqrt(len(i)),
                        f"{c}_median": np.median(x), f"{c}_median_err": boot(np.median, x), f"{c}_s68": s68(x),
                        f"{c}_s68_err": boot(s68, x), f"{c}_rms": np.std(x)}
            for p in "UV":
                row[f"res_{p}_mean"] = np.mean(st[p]["res"][i])
                row[f"width_{p}_median"] = np.median(st[p]["width"][i])
                for k in range(-2, 3):
                    row[f"frac_{p}_k{k:+d}"] = np.mean(fr[(p, k)][i])
                    row[f"frac_{p}_k{k:+d}_sem"] = np.std(fr[(p, k)][i]) / math.sqrt(len(i))
            rows.append(row)
    D = pd.DataFrame(rows)
    D.to_csv(out / "study2_pitch_scan.csv", index=False, float_format="%.6g")
    M = D[D.d_mm == 0]
    n_per = int(M.n.median())
    # symmetry of the sharing: frac_k(delta) against frac_-k(-delta)
    sym = {}
    for T in (100, 500):
        m = M[M.time_ns == T].set_index("delta_mm")
        dd = [x for x in m.index if -x in m.index]
        for p in "UV":
            for k in (1, 2):
                a_ = m.loc[dd, f"frac_{p}_k{k:+d}"].to_numpy()
                b_ = m.loc[[-x for x in dd], f"frac_{p}_k{-k:+d}"].to_numpy()
                sym[f"{p}_k{k}_t{T}"] = float(np.max(np.abs(a_ - b_)))
    jdump(out / "summary.json", dict(version=VERSION, positions=int(M.delta_mm.nunique() // 1), per_position=n_per,
                                     reference_strips=k_ref, max_sharing_asymmetry=sym,
                                     w_bias_range_um={T: [1e3 * M[M.time_ns == T].w_bias.min(), 1e3 * M[M.time_ns == T].w_bias.max()] for T in (100, 500)},
                                     w_s68_range_um={T: [1e3 * M[M.time_ns == T].w_s68.min(), 1e3 * M[M.time_ns == T].w_s68.max()] for T in (100, 500)}))
    cols = {-2: S.COL["purple"], -1: S.COL["U"], 0: "k", 1: S.COL["V"], 2: S.COL["orange"]}
    fig, ax = plt.subplots(2, 2, figsize=(11, 8.4))
    m100 = M[M.time_ns == 100]
    for k in range(-2, 3):
        ax[0, 0].plot(m100.delta_mm, m100[f"frac_U_k{k:+d}"], "o-", color=cols[k], ms=3.5, label=f"k = {k:+d}")
        ax[0, 0].plot(m100.delta_mm, m100[f"frac_V_k{k:+d}"], "s--", color=cols[k], ms=3.5, mfc="white", lw=0.8)
    ax[0, 0].set_ylim(0, 0.75)
    S.axes(ax[0, 0], "True w − strip centre [mm]", "Mean charge fraction on strip k")
    S.label(ax[0, 0], 0.05, 0.95, ["Vertical μ on an anode, 0–100 ns", "U filled, V open"])
    ax[0, 0].legend(loc="upper right", ncol=1, fontsize=S.FS * 0.75)
    for T in (100, 500):
        m = M[M.time_ns == T]
        kw = dict(color="k", marker="o", mfc="k" if T == 100 else "white", ls="none", ms=4)
        eb(ax[0, 1], m.delta_mm, m.w_reco_rel_mean, yerr=m.w_reco_rel_sem, label=f"0–{T} ns", **kw)
        eb(ax[1, 0], m.delta_mm, 1e3 * m.w_median, yerr=1e3 * m.w_median_err, label=f"Median, 0–{T} ns", **kw)
        if T == 100:
            eb(ax[1, 0], m.delta_mm + 0.012, 1e3 * m.w_bias, yerr=1e3 * m.w_bias_sem, color=S.COL["grey"], marker="s",
                              ms=3, ls="none", mfc="white", lw=0.8, label="Mean, 0–100 ns")
        eb(ax[1, 1], m.delta_mm, 1e3 * m.w_s68, yerr=1e3 * m.w_s68_err, label=f"0–{T} ns", **kw)
    ax[0, 1].plot([-0.85, 0.85], [-0.85, 0.85], color="0.5", lw=0.8, ls=":", label="Ideal")
    ax[0, 1].set_ylim(-1.0, 1.0)
    ax[1, 0].axhline(0, color="0.5", lw=0.8, ls=":")
    S.axes(ax[0, 1], "True w − strip centre [mm]", "Mean w$_{reco}$ − strip centre [mm]")
    S.axes(ax[1, 0], "True w − strip centre [mm]", "Bias of w$_{reco}$ − w$_{true}$ [μm]")
    S.axes(ax[1, 1], "True w − strip centre [mm]", "σ$_{68}$(w$_{reco}$ − w$_{true}$) [μm]")
    for a_, t in zip(ax.ravel(), "abcd"):
        a_.set_xlim(-0.95, 0.95)
        if a_ is not ax[0, 0]:
            lo, hi = a_.get_ylim() if a_ is not ax[0, 1] else (-1.0, 1.0)
            a_.set_ylim(lo, hi + 0.6 * (hi - lo))
            S.label(a_, 0.05, 0.95, [f"Vertical μ on an anode, {n_per:,} per point"])
            a_.legend(loc="upper right")
        S.tag(a_, f"({t})", y=0.06)
    fig.tight_layout()
    S.save(fig, out / "study2_pitch_scan_w")
    # u and the nonzero-d check
    fig, ax = plt.subplots(2, 2, figsize=(11, 8.4))
    dcol = {0.0: "k", 0.75: S.COL["U"], 1.25: S.COL["V"]}
    for T, row in ((100, 0), (500, 1)):
        for d, g in D[D.time_ns == T].groupby("d_mm"):
            kw = dict(color=dcol[d], marker="o", ms=4, ls="-" if d == 0 else "none", lw=0.8, label=f"d = {d:.2f} mm")
            eb(ax[row, 0], g.delta_mm, 1e3 * g.w_median, yerr=1e3 * g.w_median_err, **kw)
            eb(ax[row, 1], g.delta_mm, 1e3 * g.u_median, yerr=1e3 * g.u_median_err, **kw)
        S.axes(ax[row, 0], "True w − strip centre [mm]", f"Median Δw, 0–{T} ns [μm]")
        S.axes(ax[row, 1], "True w − strip centre [mm]", f"Median Δu, 0–{T} ns [μm]")
    for a_ in ax.ravel():
        a_.axhline(0, color="0.5", lw=0.8, ls=":")
        a_.set_xlim(-0.95, 0.95)
        lo, hi = a_.get_ylim()
        a_.set_ylim(lo, hi + 0.6 * (hi - lo))
        S.label(a_, 0.05, 0.95, ["Vertical μ, d = distance to the anode"])
        a_.legend(loc="upper right", fontsize=S.FS * 0.8)
    fig.tight_layout()
    S.save(fig, out / "study2_pitch_scan_u_and_d")
    print(D[D.time_ns == 100][["d_mm", "delta_mm", "n", "w_median", "w_median_err", "w_bias", "w_s68", "u_median", "u_s68"]].to_string(index=False))




# ====================================================================================================== study 2 sep
def cmd_study2sep(a):
    """split the periodic w bias of the strip-pitch scan (d = 0) into window truncation and discrete sampling.
    Model: continuous mean strip profile f(o) from the scan's own sharing fractions (|o| <= 2.5 strips) continued by the
    measured exponential tail (ratio --tail-ratio per strip, cluster_shape_v1); centroid over the 11-strip window
    (= model of the run) and over all strips (= sampling only); truncation = difference."""
    import atlas_style as S
    import matplotlib.pyplot as plt
    S.style(11)
    D = pd.read_csv(a.study2_csv)
    out = fresh(a.out)
    rows = []
    for T in (100, 500):
        M = D[(D.time_ns == T) & (D.d_mm == 0)].sort_values("delta_mm")
        dl = M.delta_mm.to_numpy()
        o_pts = np.concatenate([k - dl / PITCH for k in range(-2, 3)])
        f_pts = np.concatenate([M[f"frac_U_k{k:+d}"].to_numpy() for k in range(-2, 3)])
        srt = np.argsort(o_pts)
        o_pts, lf = o_pts[srt], np.log(f_pts[srt])
        edge = 0.5 * (np.exp(np.interp(2.5, o_pts, lf)) + np.exp(np.interp(-2.5, o_pts, lf)))
        f = lambda o: np.where(np.abs(o) <= 2.5, np.exp(np.interp(o, o_pts, lf)), edge * a.tail_ratio ** (np.abs(o) - 2.5))
        K = np.arange(-60, 61)
        win = np.abs(K) <= 5
        for d_, ph, wm, we in zip(dl, dl / PITCH, M.w_median.to_numpy(), M.w_median_err.to_numpy()):
            q = f(K - ph)
            ci = (K * q).sum() / q.sum() - ph
            cw = (K[win] * q[win]).sum() / q[win].sum() - ph
            rows.append(dict(time_ns=T, delta_mm=d_, measured_median_um=1e3 * wm, measured_err_um=1e3 * we,
                             model_window_um=1e3 * 2 * 0.85 * cw, sampling_only_um=1e3 * 2 * 0.85 * ci,
                             truncation_um=1e3 * 2 * 0.85 * (cw - ci)))
    B = pd.DataFrame(rows)
    B.to_csv(out / "study2_bias_separation.csv", index=False, float_format="%.4f")
    summ = {}
    for T in (100, 500):
        b = B[(B.time_ns == T) & (B.delta_mm.abs() < 0.79)]
        summ[T] = dict(corr_measured_model=float(np.corrcoef(b.measured_median_um, b.model_window_um)[0, 1]),
                       **{f"rms_{c}": float(np.sqrt((b[c] ** 2).mean())) for c in
                          ("measured_median_um", "model_window_um", "sampling_only_um", "truncation_um")},
                       sampling_only_mean_um=float(b.sampling_only_um.mean()))
    jdump(out / "summary.json", dict(version=VERSION, tail_ratio=a.tail_ratio, note="interior points |delta| < 0.79 mm; "
                                     "at the boundary the run's window has 12 strips (symmetric), the model assumes 11",
                                     results=summ))
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.6))
    for a_, T in zip(ax, (100, 500)):
        b = B[B.time_ns == T]
        eb(a_, b.delta_mm, b.measured_median_um, yerr=b.measured_err_um, fmt="o", color="k", ms=4,
                    label="Simulation: median bias")
        a_.plot(b.delta_mm, b.model_window_um, "-", color=S.COL["V"], lw=1.5, label="Model: 11-strip window")
        a_.plot(b.delta_mm, b.truncation_um, "--", color=S.COL["orange"], lw=1.2, label="of which: window truncation")
        a_.plot(b.delta_mm, b.sampling_only_um, ":", color=S.COL["U"], lw=1.5, label="of which: discrete sampling")
        a_.axhline(0, color="0.6", lw=0.7, ls=":")
        a_.set_xlim(-0.95, 0.95)
        a_.set_ylim(-28, 38)
        S.axes(a_, "True w − strip centre [mm]", f"Bias of w$_{{reco}}$ − w$_{{true}}$, 0–{T} ns [μm]")
        S.label(a_, 0.04, 0.95, [f"Vertical μ on an anode, 2,000 per point",
                                 f"r(simulation, model) = {summ[T]['corr_measured_model']:.3f} (|w| < 0.79 mm)"])
        a_.legend(loc="lower left", fontsize=S.FS * 0.75)
    for a_, t in zip(ax, "ab"):
        S.tag(a_, f"({t})")
    fig.tight_layout()
    S.save(fig, out / "study2_bias_separation")
    print(json.dumps(summ, indent=1))


# =========================================================================================================== study 8
QTH = np.round(np.geomspace(0.1, 20.0, 31), 5)       # integrated-charge strip thresholds, fC (idealised; NOT amplitude)


def threshold_clusters(L, q, qth, neighbours):
    """VMM-study cluster rules on integrated strip charges: hits = q >= qth; with neighbours, the immediate +-1 strips of
    hits are also recorded (non-recursive, never establish detection); clusters = runs of contiguous recorded strips
    with q > 0 (a gap in the strip labels breaks a run); selected cluster = largest summed charge.
    Returns detected, n_hits, cluster size, cluster centroid (NaN if not detected)."""
    N, n = q.shape
    qz = np.nan_to_num(q, nan=-np.inf)
    hit = qz >= qth
    rec = hit.copy()
    if neighbours:
        rec[:, 1:] |= hit[:, :-1]
        rec[:, :-1] |= hit[:, 1:]
    rec &= qz > 0
    Lz = np.nan_to_num(L, nan=-10 ** 6)
    cont = np.zeros_like(rec)
    cont[:, 1:] = rec[:, 1:] & rec[:, :-1] & (Lz[:, 1:] - Lz[:, :-1] == 1)
    start = rec & ~cont
    run = np.cumsum(start, 1) * rec                    # run id per strip (0 = not recorded)
    nrun = int(run.max()) + 1
    qq = np.where(rec, qz, 0.0)
    rows = np.repeat(np.arange(N), n)
    S = np.zeros((N, nrun))
    np.add.at(S, (rows, run.ravel()), qq.ravel())
    S[:, 0] = -1
    best = np.argmax(S, 1)
    det = hit.any(1)
    sel = (run == best[:, None]) & rec & det[:, None]
    size = sel.sum(1)
    qs = np.where(sel, qz, 0.0)
    cen = np.where(det, (qs * Lz).sum(1) / np.where(det, qs.sum(1), 1), np.nan)
    return det, hit.sum(1), size, cen


def cmd_study8(a):
    """idealised integrated-charge threshold study (native sample), five cluster-size definitions."""
    import atlas_style as S
    import matplotlib.pyplot as plt
    S.style(11)
    s = Sample(a.extract, "native")
    E = s.E
    m = selection(E, "all")
    out = fresh(a.out)
    rows, hists = [], []
    for T in (100, 500):
        for nb in (False, True):
            for qth in QTH:
                R = {}
                for p in "UV":
                    L, q = s.q(p, T)
                    R[p] = threshold_clusters(L[m], q[m], qth, nb)
                dU, dV = R["U"][0], R["V"][0]
                both = dU & dV
                rU = R["U"][3] - E.x_U.to_numpy()[m]
                rV = R["V"][3] - E.x_V.to_numpy()[m]
                dw, du = (0.85 * (rU + rV))[both], (8.5 * (rV - rU))[both]
                row = dict(time_ns=T, neighbours=nb, qth_fC=qth, n=int(m.sum()), U=dU.mean(), V=dV.mean(), both=both.mean(),
                           both_err=math.sqrt(both.mean() * (1 - both.mean()) / m.sum()),
                           mean_hits_firing=float(np.mean(np.r_[R["U"][1][dU], R["V"][1][dV]])) if both.any() else np.nan,
                           mean_cluster_size=float(np.mean(np.r_[R["U"][2][dU], R["V"][2][dV]])) if both.any() else np.nan,
                           single_strip_frac=float(np.mean(np.r_[R["U"][2][dU], R["V"][2][dV]] == 1)) if both.any() else np.nan,
                           n_both=int(both.sum()))
                if both.sum() >= 50:
                    row |= dict(w_median=np.median(dw), w_s68=s68(dw), w_s68_err=boot(s68, dw, n=60),
                                u_median=np.median(du), u_s68=s68(du), u_s68_err=boot(s68, du, n=60),
                                w_out_frac=float((np.abs(dw) > 0.5).mean()), u_out_frac=float((np.abs(du) > 1.0).mean()))
                rows.append(row)
                if T == 100 and np.any(np.isclose(qth, a.hist_thresholds, rtol=0.03)):
                    for p in "UV":
                        det, nh, sz, _ = R[p]
                        for kind, v in (("hits", nh[det]), ("cluster", sz[det])):
                            h = np.bincount(v, minlength=16)[:16]
                            hists.append(dict(qth_fC=qth, neighbours=nb, plane=p, kind=kind,
                                              **{f"n{i}": int(c) for i, c in enumerate(h)}))
    D = pd.DataFrame(rows)
    D.to_csv(out / "study8_vs_threshold.csv", index=False, float_format="%.6g")
    H = pd.DataFrame(hists)
    H.to_csv(out / "study8_size_histograms.csv", index=False)
    # the five definitions of cluster size, 0-100 ns, no threshold unless stated
    defs = {}
    for p in "UV":
        L, q = s.q(p, 100)
        q, L = q[m], L[m]
        tot = np.nansum(q, 1)
        fz = np.nan_to_num(q) / tot[:, None]
        defs.setdefault("footprint_1pct", []).append((fz >= 0.01).sum(1))
        srt = -np.sort(-fz, 1)
        defs.setdefault("n90", []).append((np.cumsum(srt, 1) < 0.9).sum(1) + 1)
        st = plane_stats(L, q, E[f"x_{p}"].to_numpy()[m])
        defs.setdefault("rms_width", []).append(st["width"])
    defs = {k: np.concatenate(v) for k, v in defs.items()}
    summ = dict(version=VERSION, sample="native", selection=SEL_TEXT["all"], n=int(m.sum()),
                footprint_1pct=dict(mean=float(defs["footprint_1pct"].mean()), median=float(np.median(defs["footprint_1pct"]))),
                n90=dict(mean=float(defs["n90"].mean()), median=float(np.median(defs["n90"]))),
                rms_width=dict(median=float(np.median(defs["rms_width"]))),
                note="idealised: integrated induced charge per strip, no shaping, noise, baseline or dead time; "
                     "a charge threshold is not a shaped-amplitude threshold")
    for T in (100, 500):
        g = D[(D.time_ns == T) & (~D.neighbours)]
        for tgt in (0.99, 0.95, 0.90):
            ok = g[g.both >= tgt]
            summ[f"max_qth_both_{int(tgt * 100)}_t{T}"] = float(ok.qth_fC.max()) if len(ok) else None
    jdump(out / "summary.json", summ)

    def curve(a_, col, ylab, log=False, err=None):
        for T in (100, 500):
            for nb, ls in ((False, "-"), (True, "--")):
                g = D[(D.time_ns == T) & (D.neighbours == nb)]
                eb(a_, g.qth_fC, g[col], yerr=g[err] if err else None, color="k" if T == 100 else S.COL["V"],
                            marker="o" if not nb else "s", mfc="white" if nb else None, ms=3.5, ls=ls, lw=1.0,
                            label=f"0–{T} ns" + (", + neighbours" if nb else ""))
        a_.set_xscale("log")
        if log:
            a_.set_yscale("log")
        S.axes(a_, "Strip charge threshold (integrated, idealised) [fC]", ylab)
    fig, ax = plt.subplots(2, 2, figsize=(11, 8.4))
    for T in (100, 500):
        g = D[(D.time_ns == T) & (~D.neighbours)]
        for c, mk in (("U", "o"), ("V", "s"), ("both", "^")):
            ax[0, 0].plot(g.qth_fC, g[c], mk + ("-" if T == 100 else "--"), color={"U": S.COL["U"], "V": S.COL["V"], "both": "k"}[c],
                          ms=3.5, mfc="white" if T == 500 else None, label=f"{c}, 0–{T} ns")
    ax[0, 0].set_xscale("log")
    ax[0, 0].set_ylim(0, 1.45)
    S.axes(ax[0, 0], "Strip charge threshold (integrated, idealised) [fC]", "Detection probability")
    curve(ax[0, 1], "mean_cluster_size", "Mean selected-cluster size [strips]")
    curve(ax[1, 0], "u_s68", "σ$_{68}$(u$_{reco}$ − u$_{true}$) [mm]", err="u_s68_err")
    curve(ax[1, 1], "w_s68", "σ$_{68}$(w$_{reco}$ − w$_{true}$) [mm]", err="w_s68_err")
    for a_, t in zip(ax.ravel(), "abcd"):
        lo, hi = a_.get_ylim()
        if a_ is not ax[0, 0]:
            a_.set_ylim(0, hi * 1.55)
        S.label(a_, 0.04, 0.95, [f"Geant4 μ, {int(m.sum()):,} crossings", "no shaping, noise or baseline"])
        a_.legend(loc="upper right", fontsize=S.FS * 0.7)
        S.tag(a_, f"({t})")
    fig.tight_layout()
    S.save(fig, out / "study8_threshold_scan")
    fig, ax = plt.subplots(2, 2, figsize=(11, 8.4))
    bins = np.arange(0.5, 16.5, 1)
    ax[0, 0].hist(defs["footprint_1pct"], bins, histtype="step", color="k", lw=1.3,
                  label=f"Strips with ≥ 1% of the charge (mean {defs['footprint_1pct'].mean():.2f})")
    ax[0, 0].hist(defs["n90"], bins, histtype="step", color=S.COL["V"], lw=1.3,
                  label=f"Fewest strips holding 90% (mean {defs['n90'].mean():.2f})")
    S.axes(ax[0, 0], "Strips", "Planes")
    ax[0, 1].hist(defs["rms_width"], np.arange(1.2, 2.5, 0.02), histtype="step", color="k", lw=1.3,
                  label=f"RMS width (median {np.median(defs['rms_width']):.3f})")
    ax[0, 1].set_yscale("log")
    S.axes(ax[0, 1], "RMS width of the charge distribution [strips]", "Planes / 0.02 strips")
    cols = [S.COL["U"], "k", S.COL["V"]]
    for (kind, nb), a_ in zip((("hits", False), ("cluster", True)), (ax[1, 0], ax[1, 1])):
        for qv, col in zip(a.hist_thresholds, cols):
            h = H[(H.kind == kind) & (H.neighbours == nb) & np.isclose(H.qth_fC, qv, rtol=0.03)]
            if not len(h):
                continue
            cnt = h[[f"n{i}" for i in range(1, 16)]].sum().to_numpy()
            a_.step(np.arange(1, 16), cnt, where="mid", color=col, lw=1.3,
                    label=f"Q$_{{th}}$ = {float(h.qth_fC.iloc[0]):.2g} fC (mean {(cnt * np.arange(1, 16)).sum() / cnt.sum():.2f})")
        S.axes(a_, "Strips above threshold" if kind == "hits" else "Contiguous cluster size, + neighbours [strips]",
               "Firing planes")
    for a_, t in zip(ax.ravel(), "abcd"):
        lo, hi = a_.get_ylim()
        a_.set_ylim(lo if a_.get_yscale() == "log" else 0, hi * (30 if a_.get_yscale() == "log" else 1.6))
        S.label(a_, 0.04, 0.95, [f"Geant4 μ, {int(m.sum()):,} crossings, 0–100 ns"])
        a_.legend(loc="upper right", fontsize=S.FS * 0.7)
        S.tag(a_, f"({t})")
    fig.tight_layout()
    S.save(fig, out / "study8_cluster_size_definitions")
    print(json.dumps(summ, indent=1, default=float))
    print(D[(D.time_ns == 100)][["neighbours", "qth_fC", "both", "mean_cluster_size", "u_s68", "w_s68", "u_out_frac"]].to_string(index=False))


def cmd_study8cmp(a):
    """idealised charge thresholds vs the linear VMM3a replay, on the threshold-free axis 'both-plane efficiency'."""
    import atlas_style as S
    import matplotlib.pyplot as plt
    S.style(11)
    I = pd.read_csv(Path(a.study8) / "study8_vs_threshold.csv")
    vmm = []
    for spec in a.vmm:
        name, path = spec.split("=", 1)
        v = pd.read_csv(path)
        # the VMM table has counts in U, V, either, both and fractions in *_frac: keep the fractions only
        v = v.drop(columns=[c for c in ("U", "V", "either", "both") if c in v.columns])
        v = v.rename(columns={"both_frac": "both", "u_sigma68": "u_s68", "w_sigma68": "w_s68"})
        if v.columns.duplicated().any():
            die(f"{path}: duplicated columns after renaming")
        need_cols = {"both", "u_s68", "w_s68", "mean_cluster_size", "neighbours"}
        if not need_cols <= set(v.columns):
            die(f"{path}: missing columns {sorted(need_cols - set(v.columns))}")
        vmm.append((name, v))
    out = fresh(a.out)                         # only after every input has been read and checked
    fig, ax = plt.subplots(2, 2, figsize=(11, 8.4))
    series = [(f"Integrated charge, 0–{T} ns", I[(I.time_ns == T) & (I.neighbours == nb)], c, nb)
              for T, c in ((100, "k"), (500, "0.5")) for nb in (False, True)]
    vcols = [S.COL["V"], S.COL["U"], S.COL["green"]]
    for (name, v), c in zip(vmm, vcols):
        for nb in (False, True):
            series.append((f"VMM3a 200 ns, {name}", v[v.neighbours == nb], c, nb))
    for lab, g, c, nb in series:
        g = g.sort_values("both")
        kw = dict(color=c, ls="--" if nb else "-", lw=1.3, label=lab + (", + neighbours" if nb else ""))
        ax[0, 0].plot(g.both, g.u_s68, **kw)
        ax[0, 1].plot(g.both, g.w_s68, **kw)
        ax[1, 0].plot(g.both, g.mean_cluster_size, **kw)
    ax[0, 0].set_ylabel("")
    S.axes(ax[0, 0], "Both-plane detection probability", "σ$_{68}$(u$_{reco}$ − u$_{true}$) [mm]")
    S.axes(ax[0, 1], "Both-plane detection probability", "σ$_{68}$(w$_{reco}$ − w$_{true}$) [mm]")
    S.axes(ax[1, 0], "Both-plane detection probability", "Mean selected-cluster size [strips]")
    for a_ in ax.ravel()[:3]:
        a_.set_xlim(0.5, 1.005)
        lo, hi = a_.get_ylim()
        a_.set_ylim(0, hi * 1.5)
        S.label(a_, 0.04, 0.95, ["threshold varied along each curve", "different samples: see legend"])
    ax[0, 0].legend(loc="upper right", fontsize=S.FS * 0.6)
    ax[1, 1].axis("off")
    ax[1, 1].text(0.0, 0.95, "Comparison on a threshold-free axis.\n\nIntegrated induced charge (idealised) and the\n"
                  "peak of the shaped VMM3a pulse are different\nquantities: their thresholds are not compared.\n\n"
                  f"Samples:\n  integrated charge: {int(I.n.iloc[0]):,} fast-chain Geant4 μ, |θ$_w$| < 45°\n" +
                  "".join(f"  VMM3a {n_}: {Path(p_).parent.name}\n" for n_, p_ in (s_.split('=', 1) for s_ in a.vmm)),
                  transform=ax[1, 1].transAxes, va="top", fontsize=S.FS * 0.85)
    for a_, t in zip(ax.ravel()[:3], "abc"):
        S.tag(a_, f"({t})")
    fig.tight_layout()
    S.save(fig, out / "study8_charge_vs_vmm3a")
    jdump(out / "summary.json", dict(version=VERSION, study8=str(a.study8), vmm=a.vmm))
    print("wrote", out)

# =========================================================================================================== study 7
def t_eff(T):
    """integration end actually used: floor(T / 10 ns) bins of 10 ns (25 ns -> 0-20 ns)."""
    return int(math.floor(T / 10.0 + 1e-9)) * 10


def cmd_study7(a):
    """spatial charge distribution versus integration time (native sample, existing charges at 7 times)."""
    import atlas_style as S
    import matplotlib.pyplot as plt
    S.style(11)
    s = Sample(a.extract, "native")
    E = s.E
    out = fresh(a.out)
    edges = np.arange(-6.5, 6.51, 1.0)
    cen = 0.5 * (edges[1:] + edges[:-1])
    prof, rows = [], []
    final = s.times[-1]
    for sel in ("normal", "tw5_20", "tw20_45", "all"):
        m = selection(E, sel)
        for T in s.times:
            st = {p: plane_stats(*s.q(p, T), E[f"x_{p}"].to_numpy()) for p in "UV"}
            dw = 0.85 * (st["U"]["res"] + st["V"]["res"])
            du = 8.5 * (st["V"]["res"] - st["U"]["res"])
            row = dict(selection=sel, time_ns=T, t_eff_ns=t_eff(T), n=int(m.sum()),
                       n_with_charge=int((m & np.isfinite(dw)).sum()), w_median=np.nanmedian(dw[m]), w_s68=s68(dw[m]), w_s68_err=boot(s68, dw[m], n=100),
                       u_median=np.nanmedian(du[m]), u_s68=s68(du[m]), u_s68_err=boot(s68, du[m], n=100))
            for p in "UV":
                L, q = s.q(p, T)
                _, qf = s.q(p, final)
                tot, totf = np.nansum(q, 1), np.nansum(qf, 1)
                valid = np.isfinite(q)
                lead = np.nanargmax(np.where(valid, q, -np.inf), 1)
                k = np.arange(L.shape[1])[None, :]
                for n in (0, 1, 2):
                    cont = np.where(valid & (np.abs(k - lead[:, None]) <= n), q, 0).sum(1) / tot
                    row[f"{p}_contain_{2 * n + 1}"] = np.nanmean(cont[m])      # planes with no charge yet excluded
                row[f"{p}_width_median"] = np.nanmedian(st[p]["width"][m])
                row[f"{p}_plane_over_final"] = np.nanmean((tot / totf)[m])
                if sel in ("normal", "tw20_45"):
                    off = (L - E[f"x_{p}"].to_numpy()[:, None])[m]
                    for norm, den in (("final", totf), ("self", tot)):
                        f = (q / den[:, None])[m]
                        ok = np.isfinite(f)
                        h, _ = np.histogram(off[ok], edges, weights=f[ok])
                        # a bin is shown only where >= 90 % of the crossings have a strip in it (window edges otherwise)
                        cov = np.array([((off >= lo) & (off < hi) & np.isfinite(q[m])).any(1).mean()
                                        for lo, hi in zip(edges[:-1], edges[1:])])
                        for c, v, cv in zip(cen, h / max(int(ok.any(1).sum()), 1), cov):
                            if cv < 0.9:
                                continue
                            prof.append(dict(selection=sel, plane=p, time_ns=T, t_eff_ns=t_eff(T), norm=norm,
                                             offset_strips=c, mean_fraction=v, coverage=cv))
            rows.append(row)
    D, P = pd.DataFrame(rows), pd.DataFrame(prof)
    D.to_csv(out / "study7_vs_time.csv", index=False, float_format="%.6g")
    P.to_csv(out / "study7_profiles.csv", index=False, float_format="%.6g")
    cmap = plt.get_cmap("viridis")
    tc = {T: cmap(i / (len(s.times) - 1)) for i, T in enumerate(s.times)}
    fig, ax = plt.subplots(2, 2, figsize=(11, 8.4))
    for (sel, norm), a_ in zip((("normal", "final"), ("normal", "self"), ("tw20_45", "final"), ("tw20_45", "self")), ax.ravel()):
        for T in s.times:
            g = P[(P.selection == sel) & (P.norm == norm) & (P.time_ns == T)].groupby("offset_strips").mean_fraction.mean()
            g = g[g > 0]
            a_.plot(g.index, g.values, "o-", color=tc[T], ms=3.5, lw=1.0, label=f"0–{t_eff(T)} ns")
        a_.set_yscale("log")
        a_.set_ylim(1e-4, 30)
        a_.set_xlim(-6.6, 6.6)
        S.axes(a_, "Strip offset from the track [strips]",
               "Mean Q$_k$(t) / Q$_{plane}$(7 μs)" if norm == "final" else "Mean Q$_k$(t) / Σ$_j$Q$_j$(t)")
        S.label(a_, 0.04, 0.95, [f"Geant4 μ, {SEL_TEXT[sel]}, {int(selection(E, sel).sum()):,} crossings", "U and V averaged"])
        a_.legend(loc="upper right", fontsize=S.FS * 0.7, ncol=2)
    for a_, t in zip(ax.ravel(), "abcd"):
        S.tag(a_, f"({t})")
    fig.tight_layout()
    S.save(fig, out / "study7_profiles_vs_time")
    fig, ax = plt.subplots(2, 2, figsize=(11, 8.4))
    cs = {"normal": "k", "tw5_20": S.COL["U"], "tw20_45": S.COL["V"]}
    for sel, col in cs.items():
        g = D[D.selection == sel]
        t = g.t_eff_ns
        lab = SEL_TEXT[sel]
        for n, mk in ((1, "o"), (3, "s"), (5, "^")):
            ax[0, 0].plot(t, 0.5 * (g[f"U_contain_{n}"] + g[f"V_contain_{n}"]), mk + "-", color=col, ms=4, lw=0.9,
                          label=f"{n} strip{'s' if n > 1 else ''}" if sel == "normal" else None)
        ax[0, 1].plot(t, 0.5 * (g.U_width_median + g.V_width_median), "o-", color=col, label=lab)
        eb(ax[1, 0], t, 1e3 * g.w_s68, yerr=1e3 * g.w_s68_err, fmt="o-", color=col, label=lab)
        eb(ax[1, 1], t, g.u_s68, yerr=g.u_s68_err, fmt="o-", color=col, label=lab)
    for a_ in ax.ravel():
        a_.set_xscale("log")
    ax[0, 0].set_ylim(0, 1.35)
    S.axes(ax[0, 0], "Integration time [ns]", "Mean fraction of plane charge kept")
    S.axes(ax[0, 1], "Integration time [ns]", "Median RMS width [strips]")
    S.axes(ax[1, 0], "Integration time [ns]", "σ$_{68}$(w$_{reco}$ − w$_{true}$) [μm]")
    S.axes(ax[1, 1], "Integration time [ns]", "σ$_{68}$(u$_{reco}$ − u$_{true}$) [mm]")
    for a_ in ax.ravel()[1:]:
        lo, hi = a_.get_ylim()
        a_.set_ylim(lo, hi + 0.6 * (hi - lo))
        a_.legend(loc="upper right", fontsize=S.FS * 0.75)
    ax[0, 0].legend(loc="upper right", fontsize=S.FS * 0.75, title="lead ± n (black: |θ$_w$|,|θ$_u$|<5°)", title_fontsize=S.FS * 0.7)
    for a_, t in zip(ax.ravel(), "abcd"):
        S.label(a_, 0.04, 0.95, ["Geant4 μ; first point: 0–20 ns"])
        S.tag(a_, f"({t})")
    fig.tight_layout()
    S.save(fig, out / "study7_observables_vs_time")
    print(D[["selection", "t_eff_ns", "U_plane_over_final", "U_contain_1", "U_contain_5", "U_width_median", "w_s68", "u_s68",
             "w_median", "u_median"]].to_string(index=False))


# =========================================================================================================== study 5
def ratio(num, den):
    """num / den, NaN when den is zero (no charge yet at an early time): no warning per plane."""
    return float(num / den) if den != 0 else float("nan")


def cmd_study5(a):
    """electron and ion currents per strip from the run waveforms (native sample)."""
    import atlas_style as S
    import matplotlib.pyplot as plt
    import mip_chain_c33 as MC
    S.style(11)
    R = Path(a.root).expanduser().resolve()
    run = MC.Run(R / a.run_dir / "native" / "run")
    E = pd.read_csv(Path(a.extract) / "native" / "events.csv")
    acc = run.accepted().set_index("id")
    norm = getattr(a, "norm", "plane7us")          # plane7us: each plane's own charge at 7 us (end of the K2A window); qtot: the crossing's avalanche charge
    qtot = E.set_index("id").Q_aval_fC
    DEN = {"plane7us": "Q$_{plane}$(7 μs)", "qtot": "Q$_{tot}$"}[norm]
    out = fresh(a.out)
    nb, dt = 700, 10.0
    tcen = (np.arange(nb) + 0.5) * dt
    groups = ("lead", "n1", "n2", "plane")
    res, rows = {}, []
    for sel in ("normal", "tw20_45"):
        ids = E.id[selection(E, sel)].tolist()[: a.max_events]
        acc_cur = {(g, c): np.zeros(nb) for g in groups for c in ("ion", "ele")}
        neg = {g: 0 for g in groups}
        neg_frac = {g: [] for g in groups}
        per = []
        npl = 0
        for eid in ids:
            w = run.waves(acc.loc[eid].rename(None).to_frame().T.assign(id=eid).iloc[0])
            for p in "UV":
                lab, ion, ele = w[p]
                tot = ion + ele
                Qp = tot.sum() * dt
                Qa = float(qtot.loc[eid])
                Qf = Qp if norm == "plane7us" else Qa
                if not (Qp > 0 and Qf > 0):
                    continue
                q100 = tot[:, :10].sum(1)
                ld = int(np.argmax(q100))
                sel_rows = {"lead": [ld], "n1": [i for i in (ld - 1, ld + 1) if 0 <= i < len(lab)],
                            "n2": [i for i in (ld - 2, ld + 2) if 0 <= i < len(lab)], "plane": list(range(len(lab)))}
                for g, ii in sel_rows.items():
                    I_i = ion[ii].sum(0) / len(ii) if g != "plane" else ion.sum(0)
                    I_e = ele[ii].sum(0) / len(ii) if g != "plane" else ele.sum(0)
                    acc_cur[(g, "ion")] += I_i / Qf
                    acc_cur[(g, "ele")] += I_e / Qf
                    It = I_i + I_e
                    if (It < -1e-9 * np.abs(It).max()).any():
                        neg[g] += 1
                    neg_frac[g].append(-np.clip(It, None, 0).sum() / max(np.clip(It, 0, None).sum(), 1e-30))
                Ip = tot.sum(0)
                Q = np.cumsum(Ip) * dt
                tq = {f: float(tcen[np.searchsorted(Q, f * Q[-1])]) for f in (0.1, 0.5, 0.9)}
                per.append(dict(sel=sel, id=eid, plane=p, t_max_ns=float(tcen[np.argmax(Ip)]),
                                e_frac_final=float(ele.sum() / tot.sum()),
                                **{f"e_frac_t{t_eff(T)}": ratio(ele[:, :t_eff(T) // 10].sum(), tot[:, :t_eff(T) // 10].sum())
                                   for T in (25, 50, 100, 200, 500)},
                                **{f"Q_t{t_eff(T)}_over_7us": float(Q[t_eff(T) // 10 - 1] / Q[-1]) for T in (25, 50, 100, 200, 500, 1000)},
                                **{f"Q_t{t_eff(T)}_over_Qtot": float(Q[t_eff(T) // 10 - 1] / Qa) for T in (25, 50, 100, 200, 500, 1000)},
                                Q_7us_over_Qtot=float(Q[-1] / Qa),
                                t10_ns=tq[0.1], t50_ns=tq[0.5], t90_ns=tq[0.9]))
                npl += 1
        for k in acc_cur:
            acc_cur[k] /= max(npl, 1)
        res[sel] = (acc_cur, npl)
        Pe = pd.DataFrame(per)
        rows.append(Pe)
        summ = {c: dict(median=float(Pe[c].median()), p16=float(Pe[c].quantile(.16)), p84=float(Pe[c].quantile(.84)))
                for c in Pe.columns if c not in ("sel", "id", "plane")}
        summ["planes"] = npl
        summ["normalisation"] = {"plane7us": "each plane's own charge at 7 us", "qtot": "the crossing's total avalanche charge Q_tot (Q_aval_fC)"}[norm]
        summ["mean_Q_over_Qtot"] = {c: float(Pe[c].mean()) for c in Pe.columns if c.endswith("_over_Qtot")}
        summ["fraction_with_negative_current_bin"] = {g: neg[g] / npl for g in groups}
        summ["negative_over_positive_current_integral_median"] = {g: float(np.median(neg_frac[g])) for g in groups}
        jdump(out / f"summary_{sel}.json", summ)
        mc = pd.DataFrame({"t_ns": tcen, **{f"{g}_{c}": v for (g, c), v in acc_cur.items()}})
        mc.to_csv(out / f"study5_mean_currents_{sel}.csv", index=False, float_format="%.6g")
    pd.concat(rows).to_csv(out / "study5_per_plane.csv.gz", index=False, float_format="%.6g")
    names = {"lead": "Lead strip", "n1": "First neighbour (mean of ±1)", "n2": "Second neighbour (mean of ±2)", "plane": "Plane sum"}
    for sel in res:
        cur, npl = res[sel]
        fig, ax = plt.subplots(2, 2, figsize=(11, 8.4))
        for g, a_ in zip(groups, ax.ravel()):
            Ii, Ie = cur[(g, "ion")], cur[(g, "ele")]
            a_.step(tcen, 1e3 * (Ii + Ie), where="mid", color="k", lw=1.4, label="Total")
            a_.step(tcen, 1e3 * Ii, where="mid", color=S.COL["V"], lw=1.1, label="Ions")
            a_.step(tcen, 1e3 * Ie, where="mid", color=S.COL["U"], lw=1.1, label="Electrons (step in one bin)")
            a_.axhline(0, color="0.6", lw=0.7, ls=":")
            for T in (25, 50, 100, 200, 500):
                a_.axvline(T, color="0.75", lw=0.6, ls="--")
            a_.set_xlim(0, 520)
            lo, hi = a_.get_ylim()
            a_.set_ylim(lo, hi + 0.7 * (hi - lo))
            S.axes(a_, "Time [ns]", f"Mean current / {DEN} [10$^{{-3}}$ ns$^{{-1}}$]")
            S.label(a_, 0.04, 0.95, [names[g], f"Geant4 μ, {SEL_TEXT[sel]}, {npl:,} planes", "10 ns bins"])
            a_.legend(loc="upper right", fontsize=S.FS * 0.75)
        for a_, t in zip(ax.ravel(), "abcd"):
            S.tag(a_, f"({t})")
        fig.tight_layout()
        S.save(fig, out / f"study5_currents_{sel}")
        fig, ax = plt.subplots(2, 2, figsize=(11, 8.4))
        for g, a_ in zip(groups, ax.ravel()):
            Ii, Ie = cur[(g, "ion")], cur[(g, "ele")]
            for y, col, lab in ((Ii + Ie, "k", "Total"), (Ii, S.COL["V"], "Ions"), (Ie, S.COL["U"], "Electrons")):
                a_.plot(tcen + 5, np.cumsum(y) * dt, color=col, lw=1.3, label=lab)
            for T in (25, 50, 100, 200, 500):
                a_.axvline(t_eff(T), color="0.75", lw=0.6, ls="--")
            a_.axhline(0, color="0.6", lw=0.7, ls=":")
            a_.set_xscale("log")
            a_.set_xlim(10, 7000)
            lo, hi = a_.get_ylim()
            a_.set_ylim(min(lo, 0), hi + 0.7 * (hi - lo))
            S.axes(a_, "Integration time [ns]", f"Mean Q(t) / {DEN}")
            S.label(a_, 0.04, 0.95, [names[g], f"Geant4 μ, {SEL_TEXT[sel]}, {npl:,} planes",
                                     "7 μs = end of the K2A window, not the end of the ion drift"])
            a_.legend(loc="lower right", fontsize=S.FS * 0.75)
        for a_, t in zip(ax.ravel(), "abcd"):
            S.tag(a_, f"({t})")
        fig.tight_layout()
        S.save(fig, out / f"study5_cumulative_{sel}")
    print(json.dumps(json.loads((out / "summary_normal.json").read_text()), indent=1)[:3000])


# ========================================================================================================== timing
def cmd_timing(a):
    """avalanche times from the moments files; test whether the 100 ns U/V fraction correlation comes from timing."""
    import atlas_style as S
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    S.style(11)
    R = Path(a.root).expanduser().resolve()
    sd = R / a.run_dir / "native"
    s = Sample(a.extract, "native")
    E = s.E
    out = fresh(a.out)

    def one(eid):
        m = pd.read_csv(sd / "moments" / f"{eid}.moments.csv", usecols=["t_ns", "N_fC"])
        t, N = m.t_ns.to_numpy(float), m.N_fC.to_numpy(float)
        o = np.argsort(t)
        c = np.cumsum(N[o]) / N.sum()
        return dict(t_mean_ns=float((t * N).sum() / N.sum()), t_first_ns=float(t.min()), t_last_ns=float(t.max()),
                    t_rms_ns=float(np.sqrt(((t - (t * N).sum() / N.sum()) ** 2 * N).sum() / N.sum())),
                    t50_charge_ns=float(t[o][np.searchsorted(c, 0.5)]))
    with ThreadPoolExecutor(a.workers) as ex:
        T_ = pd.DataFrame(list(ex.map(one, E.id, chunksize=64)))
    T_.insert(0, "id", E.id)
    T_.to_csv(out / "avalanche_times.csv", index=False, float_format="%.6g")
    m = selection(E, "all")
    Qa = E.Q_aval_fC.to_numpy()
    res, tab = {}, []
    tm = T_.t_mean_ns.to_numpy()
    edges = qedges(tm[m], 10)
    for T in (100, 500):
        fU = np.nansum(s.q("U", T)[1], 1) / Qa
        fV = np.nansum(s.q("V", T)[1], 1) / Qa
        S_ = fU + fV
        res[T] = dict(r_fU_fV=corr(fU[m], fV[m]), r_sum_vs_tmean=corr(S_[m], tm[m]),
                      r_sum_vs_tfirst=corr(S_[m], T_.t_first_ns.to_numpy()[m]))
        for lo, hi in zip(edges[:-1], edges[1:]):
            b = m & (tm >= lo) & (tm < hi)
            tab.append(dict(time_ns=T, t_lo=lo, t_hi=hi, n=int(b.sum()), t_mean=float(tm[b].mean()),
                            r_fU_fV=corr(fU[b], fV[b])["pearson"], sum_mean=float(S_[b].mean())))
    B = pd.DataFrame(tab)
    B.to_csv(out / "timing_binned.csv", index=False, float_format="%.6g")
    jdump(out / "summary.json", dict(version=VERSION, selection=SEL_TEXT["all"], results=res,
                                     note="hypothesis: at 100 ns the two plane fractions share how much of the ion "
                                          "drift has happened, which depends on when the avalanches formed"))
    fig, ax = plt.subplots(2, 2, figsize=(11, 8.4))
    fU = np.nansum(s.q("U", 100)[1], 1) / Qa
    fV = np.nansum(s.q("V", 100)[1], 1) / Qa
    hi_t = np.percentile(tm[m], 99.5)
    S100 = (fU + fV)[m]
    h = ax[0, 0].hist2d(tm[m], S100, bins=80, range=[[0, hi_t], np.percentile(S100, [0.2, 99.8])], cmap="viridis",
                        norm=LogNorm(), cmin=1)
    fig.colorbar(h[3], ax=ax[0, 0], pad=0.01).set_label("Crossings", loc="top")
    lo, hi = ax[0, 0].get_ylim()
    ax[0, 0].set_ylim(lo, hi + 0.5 * (hi - lo))
    S.axes(ax[0, 0], "Charge-weighted mean avalanche time [ns]", "(Q$_U$ + Q$_V$)(100 ns) / Q$_{aval}$")
    S.label(ax[0, 0], 0.04, 0.95, [f"r = {res[100]['r_sum_vs_tmean']['pearson']:+.3f}", f"{int(m.sum()):,} crossings"])
    ax[0, 1].hist(tm[m], bins=80, range=(0, hi_t), histtype="step", color="k", lw=1.2,
                  label=f"Mean {tm[m].mean():.1f} ns\nRMS {tm[m].std():.1f} ns")
    S.axes(ax[0, 1], "Charge-weighted mean avalanche time [ns]", "Crossings")
    lo, hi = ax[0, 1].get_ylim()
    ax[0, 1].set_ylim(0, hi * 1.5)
    S.label(ax[0, 1], 0.04, 0.95, [f"{int(m.sum()):,} crossings"])
    ax[0, 1].legend(loc="upper right", handlelength=0)
    for T, mk in ((100, "o"), (500, "s")):
        g = B[B.time_ns == T]
        ax[1, 0].plot(g.t_mean, g.r_fU_fV, mk + "-", color="k", mfc="k" if T == 100 else "white", label=f"0–{T} ns")
        ax[1, 1].plot(g.t_mean, g.sum_mean, mk + "-", color="k", mfc="k" if T == 100 else "white", label=f"0–{T} ns")
    ax[1, 0].axhline(0, color="0.6", lw=0.7, ls=":")
    ax[1, 0].set_ylim(-1.1, 1.3)
    S.axes(ax[1, 0], "Mean avalanche time (deciles) [ns]", "r(Q$_U$/Q$_{aval}$, Q$_V$/Q$_{aval}$) in the bin")
    S.axes(ax[1, 1], "Mean avalanche time (deciles) [ns]", "Mean (Q$_U$ + Q$_V$)/Q$_{aval}$")
    lo, hi = ax[1, 1].get_ylim()
    ax[1, 1].set_ylim(lo, hi + 0.5 * (hi - lo))
    for a_ in (ax[1, 0], ax[1, 1]):
        S.label(a_, 0.04, 0.95, ["≈ 3,500 crossings per point"])
        a_.legend(loc="upper right")
    for a_, t in zip(ax.ravel(), "abcd"):
        S.tag(a_, f"({t})")
    fig.tight_layout()
    S.save(fig, out / "timing_uv_fraction_test")
    print(json.dumps(res, indent=1, default=float))
    print(B.to_string(index=False))


# =========================================================================================================== study 1
CASES = [("vertical, cell centre", "scan", lambda E: (E.theta_w_deg.abs() < 1) & (E.theta_u_deg.abs() < 1) & (E.d_anode_mm.abs() < 0.3)),
         ("vertical, cell boundary", "scan", lambda E: (E.theta_w_deg.abs() < 1) & (E.theta_u_deg.abs() < 1) & (E.d_anode_mm.abs() > 1.2)),
         ("θ$_w$ = 45°", "scan", lambda E: ((E.theta_w_deg.abs() - 45).abs() < 1) & (E.theta_u_deg.abs() < 1)),
         ("θ$_u$ = 20°", "scan", lambda E: (E.theta_w_deg.abs() < 1) & ((E.theta_u_deg.abs() - 20).abs() < 1))]


def pick_median(E, mask):
    """objective choice: the crossing whose avalanche charge is closest to the subsample median."""
    sub = E[mask]
    if not len(sub):
        die("empty subsample for an example event")
    med = sub.Q_aval_fC.median()
    return int((sub.Q_aval_fC - med).abs().idxmin()), len(sub), float(med)


def event_panel(a_, s, i, T, title, S, n_sub=None, med=None, extra=""):
    E = s.E
    r = E.iloc[i]
    st = {}
    xs_all, qmax = [], 0.0
    for p in "UV":
        L, q = s.q(p, T)
        ok = np.isfinite(q[i])
        xs_all += list(L[i][ok] - math.floor(r[f"x_{p}"] + 0.5))
        qmax = max(qmax, float(np.nanmax(q[i])))
    for p in "UV":
        L, q = s.q(p, T)
        L, q = L[i], q[i]
        ok = np.isfinite(q)
        L, q = L[ok], q[ok]
        x = r[f"x_{p}"]
        ref = math.floor(x + 0.5)
        tot = q.sum()
        cen = (q * L).sum() / tot
        lead = L[np.argmax(q)]
        st[p] = dict(Q=tot, cen=cen, res=cen - x)
        a_.bar(L - ref, q, width=1.0, fill=False, edgecolor=S.COL[p], lw=1.6, label=f"{p}: Q = {tot:.1f} fC")
        a_.vlines(x - ref, 0, 1.08 * qmax, color=S.COL[p], ls="--", lw=1.1)
        a_.vlines(cen - ref, 0, 1.08 * qmax, color=S.COL[p], ls="-", lw=0.9, alpha=0.8)
        a_.plot([lead - ref], [q.max()], "v", color=S.COL[p], ms=7, mfc="white")
    dw = 0.85 * (st["U"]["res"] + st["V"]["res"])
    du = 8.5 * (st["V"]["res"] - st["U"]["res"])
    wires = f"{int(r.n_wires_5pct)} (lead {r.wire_frac_1:.2f}, 2nd {r.wire_frac_2:.2f})"
    info = [f"{r.id}" + (f"  (median Q$_{{aval}}$ of {n_sub} such muons)" if n_sub else ""),
            f"θ$_w$ = {r.theta_w_deg:+.1f}°, θ$_u$ = {r.theta_u_deg:+.1f}°, d$_{{anode}}$ = {r.d_anode_mm:+.2f} mm",
            f"{int(r.n_primaries)} primaries, {int(r.n_clouds)} avalanches, Q$_{{aval}}$ = {r.Q_aval_fC:.0f} fC",
            f"Anodes > 5%: {wires}",
            f"Δw = {dw * 1e3:+.0f} μm, Δu = {du * 1e3:+.0f} μm" + extra]
    a_.set_xlim(min(-6.5, min(xs_all) - 0.7), max(6.5, max(xs_all) + 0.7))
    a_.set_ylim(0, qmax * 2.25)
    S.axes(a_, "Strip relative to the strip under the track", f"Charge per strip, 0–{T} ns [fC]")
    S.label(a_, 0.03, 0.96, info, step=0.062)
    a_.text(0.97, 0.96, title, transform=a_.transAxes, ha="right", va="top", fontsize=S.FS * 0.95)
    a_.legend(loc="upper right", bbox_to_anchor=(1, 0.62), fontsize=S.FS * 0.8)
    return dict(id=r.id, dw_mm=dw, du_mm=du, **{f"{p}_{k}": v for p in "UV" for k, v in st[p].items()})


def aligned_panel(a_, s, i, T, title, S, n_sub=None):
    """the same muon as event_panel, each plane drawn against strip minus ITS OWN true strip coordinate, as a fraction
    of that plane's charge: both truths sit at 0, so the two profiles and their centroid offsets compare directly."""
    r = s.E.iloc[i]
    st = {}
    for p, mk in (("U", "o"), ("V", "s")):
        L, q = s.q(p, T)
        L, q = L[i], q[i]
        ok = np.isfinite(q)
        L, q = L[ok], q[ok]
        x = r[f"x_{p}"]
        tot = q.sum()
        cen = (q * L).sum() / tot
        st[p] = cen - x
        a_.plot(L - x, q / tot, mk + "-", color=S.COL[p], mfc="white" if p == "V" else S.COL[p], ms=6, lw=1.2,
                label=f"{p}: centroid − truth = {cen - x:+.3f} strip")
    dw = 0.85 * (st["U"] + st["V"])
    du = 8.5 * (st["V"] - st["U"])
    info = [f"{r.id}" + (f"  (median Q$_{{aval}}$ of {n_sub} such muons)" if n_sub else ""),
            f"θ$_w$ = {r.theta_w_deg:+.1f}°, θ$_u$ = {r.theta_u_deg:+.1f}°, d$_{{anode}}$ = {r.d_anode_mm:+.2f} mm",
            f"Δw = 0.85 (r$_U$ + r$_V$) = {dw * 1e3:+.0f} μm",
            f"Δu = 8.5 (r$_V$ − r$_U$) = {du * 1e3:+.0f} μm"]
    a_.set_xlim(-6.5, 6.5)
    lo, hi = a_.get_ylim()
    a_.set_ylim(0, hi * 1.75)
    S.axes(a_, "Strip − true strip coordinate of the same plane [strips]", f"Fraction of plane charge, 0–{T} ns")
    S.label(a_, 0.03, 0.96, info, step=0.062)
    a_.text(0.97, 0.96, title, transform=a_.transAxes, ha="right", va="top", fontsize=S.FS * 0.95)
    a_.legend(loc="upper right", bbox_to_anchor=(1, 0.70), fontsize=S.FS * 0.8)
    return dict(rU_strip=st["U"], rV_strip=st["V"], dw_mm=dw, du_mm=du)


def centroid_offsets_figure(rows, T, path, S):
    """zoom on what the profiles cannot show: each plane's centroid minus its own truth (r_U, r_V) for the example muons,
    with dw = 0.85 (r_U + r_V) and du = 8.5 (r_V - r_U). rows: dicts with case, U_res, V_res, dw_mm, du_mm."""
    import matplotlib.pyplot as plt
    fig, a_ = plt.subplots(figsize=(7.5, 0.9 + 0.75 * len(rows)))
    lim = max(0.1, 1.15 * max(max(abs(r["U_res"]), abs(r["V_res"])) for r in rows))
    for k, r in enumerate(rows):
        y = len(rows) - 1 - k
        a_.plot([r["U_res"], r["V_res"]], [y, y], color="0.6", lw=1, zorder=1)
        a_.plot(r["U_res"], y, "o", color=S.COL["U"], ms=8, zorder=3, label="U" if k == 0 else None)
        a_.plot(r["V_res"], y, "s", color=S.COL["V"], mfc="white", ms=8, mew=1.6, zorder=3, label="V" if k == 0 else None)
        a_.text(-lim * 0.98, y + 0.28, r["case"], fontsize=S.FS * 0.85, va="bottom")
        a_.text(lim * 0.98, y + 0.28, f"Δw = {r['dw_mm'] * 1e3:+.0f} μm,  Δu = {r['du_mm'] * 1e3:+.0f} μm".replace("-", "−"),
                fontsize=S.FS * 0.85, va="bottom", ha="right")
    a_.axvline(0, color="k", ls="--", lw=1)
    a_.set_xlim(-lim, lim)
    a_.set_ylim(-0.6, len(rows) - 0.1)
    a_.set_yticks([])
    S.axes(a_, f"Centroid − true strip coordinate, same plane [strips], 0–{T} ns", "")
    sec = a_.secondary_xaxis("top", functions=(lambda x: 1.7 * x, lambda x: x / 1.7))
    sec.set_xlabel("same offset [mm]", fontsize=S.FS * 0.85)
    a_.legend(loc="lower right", ncol=2, fontsize=S.FS * 0.85)
    fig.tight_layout()
    S.save(fig, path)


def cmd_study1(a):
    import atlas_style as S
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    S.style(10)
    sc = Sample(a.extract, "scan")
    na = Sample(a.extract, "native")
    out = fresh(a.out)
    picks = []
    for title, smp, f in CASES:
        i, n, med = pick_median(sc.E, f(sc.E).to_numpy())
        picks.append((title, i, n, med))
    # unusual: largest single Heed cluster among native crossings with |theta_w| < 45 deg
    En = na.E
    mu = selection(En, "all")
    iu = int(En[mu].max_cluster_electrons.idxmax())
    rows = []
    for T in (100, 500):
        fig, ax = plt.subplots(2, 2, figsize=(12.5, 9.5))
        for a_, (title, i, n, med) in zip(ax.ravel(), picks):
            rec = event_panel(a_, sc, i, T, title, S, n_sub=n, med=med)
            rows.append(dict(time_ns=T, case=title, n_in_class=n, class_median_Qaval=med, **rec))
        h = [Line2D([], [], color="k", ls="--", label="True strip coordinate"),
             Line2D([], [], color="k", ls="-", label="Charge-weighted centroid"),
             Line2D([], [], color="k", marker="v", ls="", mfc="white", label="Lead strip")]
        fig.legend(handles=h, loc="lower center", ncol=3, bbox_to_anchor=(0.5, 0.0))
        fig.tight_layout(rect=(0, 0.04, 1, 1))
        S.save(fig, out / f"study1_individual_muons_t{T}")
        fig, ax = plt.subplots(2, 2, figsize=(12.5, 9.5))
        for a_, (title, i, n, med) in zip(ax.ravel(), picks):
            aligned_panel(a_, sc, i, T, title, S, n_sub=n)
        fig.tight_layout()
        S.save(fig, out / f"study1_individual_muons_aligned_t{T}")
        centroid_offsets_figure([r_ for r_ in rows if r_["time_ns"] == T and "n_in_class" in r_], T,
                                out / f"study1_centroid_offsets_t{T}", S)
        fig, a_ = plt.subplots(figsize=(7.5, 5.6))
        r = En.loc[iu]
        rec = event_panel(a_, na, iu, T, "largest Heed cluster", S,
                          extra=f"\nLargest cluster: {int(r.max_cluster_electrons)} e$^-$, {r.max_cluster_eV / 1e3:.1f} keV")
        rows.append(dict(time_ns=T, case="unusual: largest Heed cluster", **rec))
        a_.legend(handles=a_.get_legend_handles_labels()[0] + h, loc="upper right", bbox_to_anchor=(1, 0.62),
                  fontsize=S.FS * 0.75)
        fig.tight_layout()
        S.save(fig, out / f"study1_unusual_event_t{T}")
    P = pd.DataFrame(rows)
    P.to_csv(out / "study1_events.csv", index=False, float_format="%.6g")
    full = pd.concat([sc.E.loc[[i for _, i, _, _ in picks]], En.loc[[iu]]])
    full.to_csv(out / "study1_event_truth.csv", index=False, float_format="%.9g")
    jdump(out / "summary.json", dict(version=VERSION, selection_rule="crossing whose avalanche charge is closest to the "
                                     "median of its class (scan sample); unusual = native crossing (|theta_w| < 45 deg) "
                                     "with the largest Heed cluster",
                                     classes={t: dict(n=n, median_Qaval_fC=med, event=sc.E.id.iloc[i]) for t, i, n, med in picks},
                                     unusual=dict(event=En.id.loc[iu], max_cluster_electrons=int(En.max_cluster_electrons.loc[iu]),
                                                  max_cluster_eV=float(En.max_cluster_eV.loc[iu]))))
    print(P.to_string(index=False))



# =========================================================================================================== study 9
S9_TIMES = [100, 200, 400, 500]
S9_COLT = {100: "black", 200: "#2B5BA8", 400: "#1A9850", 500: "#D7191C"}
S9_VARS = [  # name, column, edges or categories, base selection, x label
    # signed angles: parallax has the sign of theta_w, so |theta| bins would cancel the mean and inflate the spread
    ("theta_w", "theta_w_deg", [-45, -40, -35, -30, -25, -20, -15, -10, -5, -2, 2, 5, 10, 15, 20, 25, 30, 35, 40, 45], "all",
     "θ$_w$, tilt along the wires (signed) [deg]"),
    ("theta_u", "theta_u_deg", [-45, -30, -20, -15, -10, -5, -2, 2, 5, 10, 15, 20, 30, 45], "tw10",
     "θ$_u$, tilt across the wires (signed) [deg]"),
    ("d_anode", "d_anode_mm", list(np.round(np.linspace(-1.5, 1.5, 13), 3)), "tw10", "d, true u − u of the nearest anode [mm]"),
    ("n_anodes", "n_anodes", [1, 2, 3], "tw10", "Anodes with > 5% of the avalanche charge"),
]
S9_SEL = {"all": "|θ$_w$| < 45°", "tw10": "|θ$_w$| < 10°"}


def s9_bins(E, var, col, edges, base):
    """list of (label, x, mask) for one variable: numeric bins, or the anode-count classes 1, 2, >= 3."""
    x = E[col].to_numpy(float)
    if var == "n_anodes":
        return [(lab, k, base & m) for lab, k, m in (("1", 1, x == 1), ("2", 2, x == 2), ("≥3", 3, x >= 3))]
    out = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        out.append((f"{lo:g} to {hi:g}", 0.5 * (lo + hi), base & (x >= lo) & (x < hi)))
    return out


def cmd_study9(a):
    """dw = w_reco - w_true and du = u_reco - u_true (full-window centroids, as slides 18-19) against |theta_w|, |theta_u|,
    the signed distance from the anode and the number of anodes with > 5% of the avalanche charge, at 100/200/400/500 ns."""
    import atlas_style as S
    import matplotlib.pyplot as plt
    S.style(11)
    s = Sample(a.extract, a.sample)
    missing = [T for T in a.times if T not in s.times]
    if missing:
        die(f"extract has no integral at {missing} ns (has {s.times}): make a new extract with --extra-times {' '.join(map(str, missing))}")
    E = s.E.copy()
    E["abs_tw"], E["abs_tu"] = E.theta_w_deg.abs(), E.theta_u_deg.abs()
    E["n_anodes"] = E.n_wires_5pct
    sel = {"all": (E.abs_tw < 45).to_numpy(), "tw10": (E.abs_tw < 10).to_numpy()}
    out = fresh(a.out)
    res = {}
    for T in a.times:
        st = {p: plane_stats(*s.q(p, T), E[f"x_{p}"].to_numpy()) for p in "UV"}
        res[T] = dict(dw=0.85 * (st["U"]["res"] + st["V"]["res"]), du=8.5 * (st["V"]["res"] - st["U"]["res"]))
    rows = []
    for var, col, edges, base, xl in S9_VARS:
        for lab, xc, m in s9_bins(E, var, col, edges, sel[base]):
            for T in a.times:
                for c in ("dw", "du"):
                    v = res[T][c][m]
                    v = v[np.isfinite(v)]
                    if len(v) < a.min_n:
                        continue
                    p16, p50, p84 = band(v)
                    rows.append(dict(variable=var, selection=base, bin=lab, x=xc, time_ns=T, coord=c, n=len(v),
                                     mean_mm=v.mean(), sem_mm=v.std() / math.sqrt(len(v)), sd_mm=v.std(), median_mm=p50,
                                     s68_mm=0.5 * (p84 - p16), s68_err_mm=boot(s68, v, n=100), frac_abs_gt_0p3mm=float(np.mean(np.abs(v) > 0.3))))
    B = pd.DataFrame(rows)
    B.to_csv(out / "study9_bins.csv", index=False, float_format="%.6g")
    names = {"dw": "Δw = w$_{reco}$ − w$_{true}$", "du": "Δu = u$_{reco}$ − u$_{true}$"}
    for var, col, edges, base, xl in S9_VARS:
        G = B[B.variable == var]
        fig, ax = plt.subplots(2, 2, figsize=(12.5, 9.5))
        width = (edges[-1] - edges[0]) if var != "n_anodes" else 2
        for r_, c in enumerate(("dw", "du")):
            for j, T in enumerate(a.times):
                g = G[(G.coord == c) & (G.time_ns == T)].sort_values("x")
                if g.empty:
                    continue
                dx = (j - (len(a.times) - 1) / 2) * 0.012 * width
                kw = dict(color=S9_COLT.get(T, None), marker="o", ms=5, lw=1, capsize=0, label=f"0–{T} ns")
                # bins too small for a bootstrap carry no error bar (some matplotlib versions refuse an all-NaN yerr)
                eb(ax[r_, 0], g.x + dx, g.mean_mm, yerr=np.nan_to_num(g.sem_mm.to_numpy()), **kw)
                eb(ax[r_, 1], g.x + dx, g.s68_mm, yerr=np.nan_to_num(g.s68_err_mm.to_numpy()), **kw)
            ax[r_, 0].axhline(0, color="0.6", lw=0.7, ls=":")
            S.axes(ax[r_, 0], xl, f"Mean {names[c]} [mm]")
            S.axes(ax[r_, 1], xl, f"σ$_{{68}}$ of {names[c].split(' =')[0]} [mm]")
            ax[r_, 1].set_ylim(0, None)
        n_base = int(sel[base].sum())
        for a_ in ax.ravel():
            if var == "n_anodes":
                a_.set_xticks([1, 2, 3]); a_.set_xticklabels(["1", "2", "≥3"]); a_.set_xlim(0.5, 3.5)
            lo, hi = a_.get_ylim()
            a_.set_ylim(lo, hi + 0.45 * (hi - lo))
            S.label(a_, 0.04, 0.95, [f"{a.sample} sample, {S9_SEL[base]}: {n_base:,} crossings", "full-window centroids; error bars: stat."])
            a_.legend(loc="upper right", fontsize=S.FS * 0.8, ncol=2)
        for a_, t in zip(ax.ravel(), "abcd"):
            S.tag(a_, f"({t})")
        fig.tight_layout()
        S.save(fig, out / f"study9_{var}")
        # distributions behind every point: 2D histogram (continuous variables) or one histogram per class (anodes)
        from matplotlib.colors import LogNorm
        for T in a.times:
            fig, ax = plt.subplots(1, 2, figsize=(12.5, 5.4))
            for a_, c, rng in ((ax[0], "dw", 1.5), (ax[1], "du", 3.0)):
                if var == "n_anodes":
                    for lab, xc, m in s9_bins(E, var, col, edges, sel[base]):
                        v = res[T][c][m]
                        v = v[np.isfinite(v)]
                        if len(v) >= a.min_n:
                            a_.hist(v, bins=120, range=(-rng, rng), histtype="step", lw=1.4, density=True,
                                    color={1: "black", 2: "#2B5BA8", 3: "#D7191C"}[xc], label=f"{lab} anode(s): {len(v):,}")
                    a_.set_yscale("log")
                    lo, hi = a_.get_ylim()
                    a_.set_ylim(lo, hi * 60)
                    S.axes(a_, f"{names[c]} [mm], 0–{T} ns", "Normalised to 1")
                    a_.legend(loc="upper right", fontsize=S.FS * 0.8)
                else:
                    m = sel[base]
                    xv, yv = E[col].to_numpy(float)[m], res[T][c][m]
                    ok = np.isfinite(yv)
                    h, xe, ye = np.histogram2d(xv[ok], yv[ok], bins=[60, 120], range=[[edges[0], edges[-1]], [-rng, rng]])
                    pc = a_.pcolormesh(xe, ye, np.where(h > 0, h, np.nan).T, norm=LogNorm(), cmap="viridis", rasterized=True)
                    fig.colorbar(pc, ax=a_, pad=0.01, label="Crossings")
                    g = G[(G.coord == c) & (G.time_ns == T)].sort_values("x")
                    a_.plot(g.x, g.median_mm, "o-", color="#D7191C", ms=4, lw=1.3, label="median")
                    a_.plot(g.x, g.median_mm + g.s68_mm, "--", color="#D7191C", lw=1, label="median ± σ$_{68}$")
                    a_.plot(g.x, g.median_mm - g.s68_mm, "--", color="#D7191C", lw=1)
                    S.axes(a_, xl, f"{names[c]} [mm], 0–{T} ns")
                    a_.set_ylim(-rng, rng * 1.6)
                    a_.legend(loc="upper right", fontsize=S.FS * 0.8)
                S.label(a_, 0.04, 0.95, [f"{a.sample} sample, {S9_SEL[base]}: {int(sel[base].sum()):,} crossings",
                                         f"outside ±{rng:g} mm not shown"])
            fig.tight_layout()
            S.save(fig, out / f"study9_{var}_dist_t{T}")
    # the anode-count effect depends on the sign of d: show dw and du against d separately for 1 and 2 anodes
    dvar = next(v for v in S9_VARS if v[0] == "d_anode")
    rows2 = []
    for na_lab, na_mask in (("1 anode", (E.n_anodes == 1).to_numpy()), ("2 anodes", (E.n_anodes == 2).to_numpy())):
        for lab, xc, m in s9_bins(E, "d_anode", "d_anode_mm", dvar[2], sel["tw10"] & na_mask):
            for T in a.times:
                for c in ("dw", "du"):
                    v = res[T][c][m]
                    v = v[np.isfinite(v)]
                    if len(v) < a.min_n:
                        continue
                    p16, p50, p84 = band(v)
                    rows2.append(dict(variable="d_anode_by_anodes", selection="tw10", anodes=na_lab, bin=lab, x=xc, time_ns=T,
                                      coord=c, n=len(v), mean_mm=v.mean(), sem_mm=v.std() / math.sqrt(len(v)), sd_mm=v.std(),
                                      median_mm=p50, s68_mm=0.5 * (p84 - p16), s68_err_mm=boot(s68, v, n=100),
                                      frac_abs_gt_0p3mm=float(np.mean(np.abs(v) > 0.3))))
    B2 = pd.DataFrame(rows2, columns=["variable", "selection", "anodes", "bin", "x", "time_ns", "coord", "n", "mean_mm", "sem_mm",
                                      "sd_mm", "median_mm", "s68_mm", "s68_err_mm", "frac_abs_gt_0p3mm"])
    B2.to_csv(out / "study9_d_anode_by_anodes.csv", index=False, float_format="%.6g")
    fig, ax = plt.subplots(2, 2, figsize=(12.5, 9.5))
    show_t = [T for T in (min(a.times), max(a.times))]
    for r_, c in enumerate(("dw", "du")):
        for na_lab, col_ in (("1 anode", "black"), ("2 anodes", "#D7191C")):
            for T in show_t:
                g = B2[(B2.coord == c) & (B2.time_ns == T) & (B2.anodes == na_lab)].sort_values("x")
                if g.empty:
                    continue
                kw = dict(color=col_, marker="o", ms=5, lw=1, mfc=col_ if T == show_t[0] else "white",
                          ls="-" if T == show_t[0] else "--", label=f"{na_lab}, 0–{T} ns")
                eb(ax[r_, 0], g.x, g.mean_mm, yerr=np.nan_to_num(g.sem_mm.to_numpy()), **kw)
                eb(ax[r_, 1], g.x, g.s68_mm, yerr=np.nan_to_num(g.s68_err_mm.to_numpy()), **kw)
        ax[r_, 0].axhline(0, color="0.6", lw=0.7, ls=":")
        S.axes(ax[r_, 0], dvar[4], f"Mean {names[c]} [mm]")
        S.axes(ax[r_, 1], dvar[4], f"σ$_{{68}}$ of {names[c].split(' =')[0]} [mm]")
        ax[r_, 1].set_ylim(0, None)
    n1, n2 = int((sel["tw10"] & (E.n_anodes == 1).to_numpy()).sum()), int((sel["tw10"] & (E.n_anodes == 2).to_numpy()).sum())
    n3 = int((sel["tw10"] & (E.n_anodes >= 3).to_numpy()).sum())
    for a_ in ax.ravel():
        lo, hi = a_.get_ylim()
        a_.set_ylim(lo, hi + 0.45 * (hi - lo))
        S.label(a_, 0.04, 0.95, [f"{a.sample} sample, |θ$_w$| < 10°", f"1 anode: {n1:,}; 2 anodes: {n2:,} ({n3} with ≥ 3 not shown)"])
        a_.legend(loc="upper right", fontsize=S.FS * 0.75, ncol=2)
    for a_, t in zip(ax.ravel(), "abcd"):
        S.tag(a_, f"({t})")
    fig.tight_layout()
    S.save(fig, out / "study9_d_anode_by_anodes")
    jdump(out / "summary.json", dict(version=VERSION, sample=a.sample, times_ns=a.times, n_crossings=len(E),
                                     selections={k: int(v.sum()) for k, v in sel.items()},
                                     definitions=dict(dw="0.85 (r_U + r_V) mm", du="8.5 (r_V - r_U) mm",
                                                      r="full-window charge-weighted centroid minus the plane's true strip coordinate",
                                                      n_anodes="n_wires_5pct", d_anode="signed, true u minus u of the nearest anode"),
                                     min_n=a.min_n))
    print(B.to_string(index=False, max_rows=40))


# ========================================================================================================== study 10
def s10_clusters(lab0, q, thr, valley):
    """clusters in one plane from contiguous strip charges q (labels lab0, lab0+1, ...): peaks above thr; two neighbouring
    peaks stay separate if the lowest strip between them is below valley x the smaller peak; the valley strip is shared
    half and half; only strips >= thr enter a cluster. Returns [(centroid label, charge)] sorted by centroid."""
    n = len(q)
    pk = [i for i in range(n) if q[i] >= thr and (i == 0 or q[i] > q[i - 1]) and (i == n - 1 or q[i] >= q[i + 1])]
    if not pk:
        return []
    keep, cuts = [pk[0]], []
    for j in pk[1:]:
        i = keep[-1]
        v = i + int(np.argmin(q[i:j + 1]))
        if q[v] < valley * min(q[i], q[j]):
            keep.append(j)
            cuts.append(v)
        elif q[j] > q[i]:
            keep[-1] = j
    bounds = [0] + cuts + [n - 1]
    out = []
    for c in range(len(keep)):
        lo, hi = bounds[c], bounds[c + 1]
        w = q[lo:hi + 1].copy()
        if c > 0:
            w[0] *= 0.5
        if c < len(keep) - 1:
            w[-1] *= 0.5
        w = np.where(q[lo:hi + 1] >= thr, w, 0.0)
        tot = w.sum()
        if tot > 0:
            out.append((lab0 + lo + float((w * np.arange(hi - lo + 1)).sum() / tot), float(tot)))
    return sorted(out)


def s10_plane(L, q, i):
    ok = np.isfinite(q[i])
    return L[i][ok].astype(int), q[i][ok]


def s10_overlay(la, qa, lb, qb):
    lo, hi = min(la.min(), lb.min()), max(la.max(), lb.max())
    arr = np.zeros(hi - lo + 1)
    np.add.at(arr, la - lo, qa)
    np.add.at(arr, lb - lo, qb)
    return lo, arr


def s10_dense(la, qa):
    lo = la.min()
    arr = np.zeros(la.max() - lo + 1)
    np.add.at(arr, la - lo, qa)
    return lo, arr


def cmd_study10(a):
    """two tracks close together: exact overlays of two Geant4 crossings (induced charge is linear), the second moved
    along the wire by an integer number of strips (both strip planes repeat every 1.7 mm in w); cluster separation,
    centroid pull, U/V pairing by charge and the extra position error, against the separation in each plane."""
    import atlas_style as S
    import matplotlib.pyplot as plt
    S.style(11)
    s = Sample(a.extract, a.sample)
    missing = [T for T in a.times if T not in s.times]
    if missing:
        die(f"extract has no integral at {missing} ns (has {s.times})")
    E = s.E
    sel = selection(E, a.selection)
    phase = np.round(np.mod((E.u_mid_mm - E.d_anode_mm).to_numpy(), 3.0), 3) % 3.0
    rng = np.random.default_rng(a.seed)
    idx = np.where(sel)[0]
    groups = {}
    for i in idx:
        groups.setdefault(phase[i], []).append(i)
    groups = {k: np.array(sorted(v, key=lambda j: E.u_mid_mm.iat[j])) for k, v in groups.items() if len(v) > 1}
    if not groups:
        die("no two crossings share a wire grid")
    keys = list(groups)
    wts = np.array([len(groups[k]) for k in keys], float)
    xU, xV, um = E.x_U.to_numpy(), E.x_V.to_numpy(), E.u_mid_mm.to_numpy()
    pairs = []
    tries = 0
    while len(pairs) < a.pairs and tries < 50 * a.pairs:
        tries += 1
        g = groups[keys[rng.choice(len(keys), p=wts / wts.sum())]]
        ia = g[rng.integers(len(g))]
        lo, hi = np.searchsorted(um[g], [um[ia] - a.du_max, um[ia] + a.du_max])
        if hi - lo < 2:
            continue
        ib = g[lo + rng.integers(hi - lo)]
        if ib == ia:
            continue
        target = rng.uniform(-a.sep_max, a.sep_max)
        k = int(round(target - (xU[ib] - xU[ia])))
        pairs.append((ia, ib, k))
    if len(pairs) < a.pairs:
        die(f"only {len(pairs)} pairs found within |du| < {a.du_max} mm")
    out = fresh(a.out)
    rows, examples = [], {}
    for T in a.times:
        P = {p: s.q(p, T) for p in "UV"}
        single = {}
        for p in "UV":
            L, q = P[p]
            for i in set([i for pr in pairs for i in pr[:2]]):
                la, qa = s10_plane(L, q, i)
                lo, arr = s10_dense(la, qa)
                single[(p, i)] = s10_clusters(lo, arr, a.thr, a.valley)
        for n_, (ia, ib, k) in enumerate(pairs):
            r = dict(time_ns=T, pair=n_, a=E.id.iat[ia], b=E.id.iat[ib], shift_strips=k)
            truth = {"A": (xU[ia], xV[ia]), "B": (xU[ib] + k, xV[ib] + k)}
            r["sep_U"] = truth["B"][0] - truth["A"][0]
            r["sep_V"] = truth["B"][1] - truth["A"][1]
            r["dw_true_mm"] = 0.85 * (r["sep_U"] + r["sep_V"])
            r["du_true_mm"] = 8.5 * (r["sep_V"] - r["sep_U"])
            cl = {}
            for p, j in (("U", 0), ("V", 1)):
                L, q = P[p]
                la, qa = s10_plane(L, q, ia)
                lb, qb = s10_plane(L, q, ib)
                lo, arr = s10_overlay(la, qa, lb + k, qb)
                c = s10_clusters(lo, arr, a.thr, a.valley)
                cl[p] = c
                sa, sb = single[(p, ia)], single[(p, ib)]
                r[f"n_{p}"] = len(c)
                r[f"single_ok_{p}"] = int(len(sa) == 1 and len(sb) == 1)
                if len(c) == 2 and len(sa) == 1 and len(sb) == 1:
                    ca, cb = sa[0][0], sb[0][0] + k
                    first_a = ca <= cb
                    c_a, c_b = (c[0], c[1]) if first_a else (c[1], c[0])
                    away = 1.0 if cb >= ca else -1.0          # pull counted positive towards the other track
                    r[f"pull_A_{p}"] = (c_a[0] - ca) * away
                    r[f"pull_B_{p}"] = -(c_b[0] - cb) * away
                    r[f"res_A_{p}"], r[f"res_B_{p}"] = c_a[0] - truth["A"][j], c_b[0] - truth["B"][j]
                    r[f"Q_A_{p}"], r[f"Q_B_{p}"] = c_a[1], c_b[1]
                    r[f"single_res_A_{p}"], r[f"single_res_B_{p}"] = ca - truth["A"][j], cb - truth["B"][j]
            if r["n_U"] == 2 and r["n_V"] == 2 and "Q_A_U" in r and "Q_A_V" in r:
                asym = lambda x, y: abs(x - y) / (x + y)
                good = asym(r["Q_A_U"], r["Q_A_V"]) + asym(r["Q_B_U"], r["Q_B_V"])
                swap = asym(r["Q_A_U"], r["Q_B_V"]) + asym(r["Q_B_U"], r["Q_A_V"])
                r["pair_correct"] = int(good <= swap)
                r["charge_ratio"] = min(r["Q_A_U"] + r["Q_A_V"], r["Q_B_U"] + r["Q_B_V"]) / max(r["Q_A_U"] + r["Q_A_V"], r["Q_B_U"] + r["Q_B_V"])
                for t in "AB":
                    r[f"ddw_{t}_mm"] = 0.85 * ((r[f"res_{t}_U"] + r[f"res_{t}_V"]) - (r[f"single_res_{t}_U"] + r[f"single_res_{t}_V"]))
                    r[f"ddu_{t}_mm"] = 8.5 * ((r[f"res_{t}_V"] - r[f"res_{t}_U"]) - (r[f"single_res_{t}_V"] - r[f"single_res_{t}_U"]))
            rows.append(r)
            if T == a.times[0]:
                for tgt in (1.5, 2.5, 3.5, 5.0):
                    dist = abs(abs(r["sep_U"]) - tgt)
                    if dist < examples.get(tgt, (9, None))[0] and r.get("single_ok_U"):
                        examples[tgt] = (dist, (ia, ib, k, r["sep_U"]))
    R_ = pd.DataFrame(rows)
    R_.to_csv(out / "study10_pairs.csv", index=False, float_format="%.6g")
    # ---- binned summaries against |separation| in that plane
    edges = np.arange(0, a.sep_max + 1e-9, 0.25)
    B = []
    for T in a.times:
        G = R_[R_.time_ns == T]
        for p in "UV":
            sep = G[f"sep_{p}"].abs().to_numpy()
            ok = G[f"single_ok_{p}"].to_numpy() == 1
            for lo, hi in zip(edges[:-1], edges[1:]):
                m = ok & (sep >= lo) & (sep < hi)
                if m.sum() < a.min_n:
                    continue
                g = G[m]
                res2 = (g[f"n_{p}"] == 2)
                pulls = np.concatenate([g[f"pull_A_{p}"].dropna(), g[f"pull_B_{p}"].dropna()])
                row = dict(time_ns=T, plane=p, lo=lo, hi=hi, x=0.5 * (lo + hi), n=int(m.sum()),
                           p_two=float(res2.mean()), p_two_err=float(math.sqrt(max(res2.mean() * (1 - res2.mean()), 1e-12) / m.sum())),
                           p_one=float((g[f"n_{p}"] == 1).mean()), p_more=float((g[f"n_{p}"] > 2).mean()))
                if len(pulls) >= a.min_n:
                    row.update(pull_mean=float(pulls.mean()), pull_sem=float(pulls.std() / math.sqrt(len(pulls))),
                               pull_s68=s68(pulls), pull_s68_err=boot(s68, pulls, n=100))
                B.append(row)
        sepU = G.sep_U.abs().to_numpy()
        for lo, hi in zip(edges[:-1], edges[1:]):
            m = (sepU >= lo) & (sepU < hi) & G.pair_correct.notna().to_numpy() if "pair_correct" in G else np.zeros(len(G), bool)
            if m.sum() < a.min_n:
                continue
            g = G[m]
            ddw = np.concatenate([g.ddw_A_mm, g.ddw_B_mm]); ddu = np.concatenate([g.ddu_A_mm, g.ddu_B_mm])
            both = ((G.n_U == 2) & (G.n_V == 2))[(sepU >= lo) & (sepU < hi)].mean()
            B.append(dict(time_ns=T, plane="UV", lo=lo, hi=hi, x=0.5 * (lo + hi), n=int(m.sum()), p_both=float(both),
                          pair_correct=float(g.pair_correct.mean()),
                          pair_correct_err=float(math.sqrt(max(g.pair_correct.mean() * (1 - g.pair_correct.mean()), 1e-12) / m.sum())),
                          ddw_mean=float(np.mean(ddw)), ddw_s68=s68(ddw), ddu_mean=float(np.mean(ddu)), ddu_s68=s68(ddu)))
    B = pd.DataFrame(B)
    B.to_csv(out / "study10_bins.csv", index=False, float_format="%.6g")
    # fake splits of single tracks (reference)
    fake = {T: {p: float(np.mean([len(v) != 1 for (pp, i), v in single.items() if pp == p])) for p in "UV"} for T in a.times[-1:]}
    # ---- figures
    colT = {a.times[0]: "black", a.times[-1]: "#D7191C"}
    info = [f"{a.sample} sample, {SEL_TEXT[a.selection]}: {len(pairs):,} overlaid pairs", f"strip threshold {a.thr:g} fC, valley < {a.valley:g} × smaller peak"]
    fig, ax = plt.subplots(2, 2, figsize=(12.5, 9.5))
    for T in a.times:
        c_ = colT.get(T, None)
        for p, mk in (("U", "o"), ("V", "s")):
            g = B[(B.time_ns == T) & (B.plane == p)]
            eb(ax[0, 0], g.x, g.p_two, yerr=g.p_two_err, color=c_, marker=mk, mfc=c_ if p == "U" else "white", ls="-", label=f"{p}, 0–{T} ns")
            gg = g.dropna(subset=["pull_mean"])
            eb(ax[1, 0], gg.x, gg.pull_mean, yerr=gg.pull_sem, color=c_, marker=mk, mfc=c_ if p == "U" else "white", ls="-", label=f"{p}, 0–{T} ns")
            eb(ax[1, 1], gg.x, gg.pull_s68, yerr=gg.pull_s68_err, color=c_, marker=mk, mfc=c_ if p == "U" else "white", ls="-", label=f"{p}, 0–{T} ns")
        g = B[(B.time_ns == T) & (B.plane == "UV")]
        if len(g):
            eb(ax[0, 1], g.x, g.pair_correct, yerr=g.pair_correct_err, color=c_, marker="D", ls="-", label=f"correct U/V pairing, 0–{T} ns")
            ax[0, 1].plot(g.x, g.p_both, color=c_, ls=":", label=f"both planes split, 0–{T} ns")
    S.axes(ax[0, 0], "|separation| in that plane [strips]", "Probability of two clusters")
    S.axes(ax[0, 1], "|separation| in U [strips]", "Fraction")
    S.axes(ax[1, 0], "|separation| in that plane [strips]", "Mean centroid pull towards the other track [strips]")
    S.axes(ax[1, 1], "|separation| in that plane [strips]", "σ$_{68}$ of the pull [strips]")
    for a_ in ax.ravel():
        lo, hi = a_.get_ylim()
        a_.set_ylim(min(lo, 0), hi + 0.5 * (hi - lo))
        S.label(a_, 0.04, 0.95, info)
        a_.legend(loc="upper right", fontsize=S.FS * 0.7, ncol=2)
    ax[1, 0].axhline(0, color="0.6", lw=0.7, ls=":")
    for a_ in (ax[0, 0], ax[0, 1]):
        a_.set_ylim(0, 1.5)
    for a_, t in zip(ax.ravel(), "abcd"):
        S.tag(a_, f"({t})")
    fig.tight_layout()
    S.save(fig, out / "study10_two_tracks")
    # extra position error for correctly paired, split tracks
    fig, ax = plt.subplots(1, 2, figsize=(12.5, 5.2))
    for T in a.times:
        g = B[(B.time_ns == T) & (B.plane == "UV")]
        if not len(g):
            continue
        c_ = colT.get(T, None)
        ax[0].plot(g.x, g.ddw_s68, "o-", color=c_, label=f"σ$_{{68}}$, 0–{T} ns"); ax[0].plot(g.x, g.ddw_mean, "o--", color=c_, mfc="white", label=f"mean, 0–{T} ns")
        ax[1].plot(g.x, g.ddu_s68, "o-", color=c_, label=f"σ$_{{68}}$, 0–{T} ns"); ax[1].plot(g.x, g.ddu_mean, "o--", color=c_, mfc="white", label=f"mean, 0–{T} ns")
    S.axes(ax[0], "|separation| in U [strips]", "Extra Δw from the other track [mm]")
    S.axes(ax[1], "|separation| in U [strips]", "Extra Δu from the other track [mm]")
    for a_ in ax:
        a_.axhline(0, color="0.6", lw=0.7, ls=":")
        lo, hi = a_.get_ylim()
        a_.set_ylim(lo, hi + 0.5 * (hi - lo))
        S.label(a_, 0.04, 0.95, info[:1] + ["both planes split into two; change w.r.t. the same track alone"])
        a_.legend(loc="upper right", fontsize=S.FS * 0.75, ncol=2)
    fig.tight_layout()
    S.save(fig, out / "study10_extra_error")
    # examples: U strips of single overlays
    T = a.times[0]
    L, q = s.q("U", T)
    fig, ax = plt.subplots(1, len(examples), figsize=(3.4 * max(1, len(examples)), 4.2), squeeze=False)
    for a_, (tgt, (_, (ia, ib, k, sepu))) in zip(ax[0], sorted(examples.items())):
        la, qa = s10_plane(L, q, ia); lb, qb = s10_plane(L, q, ib)
        lo, arr = s10_overlay(la, qa, lb + k, qb)
        a_.bar(la - lo, qa, width=1, fill=False, edgecolor="0.5", lw=1, label="track A alone")
        a_.bar(lb + k - lo, qb, width=1, fill=False, edgecolor="#2B5BA8", lw=1, ls="--", label="track B alone")
        a_.step(np.arange(len(arr)), arr, where="mid", color="black", lw=1.6, label="sum")
        for cx, cq in s10_clusters(lo, arr, a.thr, a.valley):
            a_.axvline(cx - lo, color="#D7191C", lw=1.2)
        S.axes(a_, "U strip (relative)", f"Charge per strip, 0–{T} ns [fC]")
        lo_, hi_ = a_.get_ylim(); a_.set_ylim(0, hi_ * 1.45)
        a_.set_title(f"separation {abs(sepu):.2f} strips", fontsize=S.FS)
        a_.legend(loc="upper right", fontsize=S.FS * 0.65)
    fig.tight_layout()
    S.save(fig, out / "study10_examples")
    jdump(out / "summary.json", dict(version=VERSION, sample=a.sample, selection=a.selection, pairs=len(pairs), times_ns=a.times,
                                     thr_fC=a.thr, valley=a.valley, du_max_mm=a.du_max, sep_max_strips=a.sep_max, seed=a.seed,
                                     wire_grid_phases=len(groups), single_track_not_one_cluster=fake,
                                     method="exact overlay of two crossings; second moved by an integer number of strips along w"))
    print(B.to_string(index=False, max_rows=60))

# ========================================================================================================== selftest
def make_mock(root, n=400, seed=3, pitch=False):
    """fake strip_incidence_v2 tree in the real file layouts (events.csv, waveforms.f32, extract jsons, moments, heed)."""
    rng = np.random.default_rng(seed)
    base = root / ("strip_incidence_pitch" if pitch else "strip_incidence_v2")
    TRI = np.dtype([("s", "<i4"), ("b", "<i4"), ("v", "<f4")])
    pts = [(d, dl) for d in (0.0,) for dl in np.round(np.arange(-0.85, 0.851, 0.05), 2)] + \
          [(d, dl) for d in (0.75, 1.25) for dl in (-0.85, -0.4, 0.0, 0.4, 0.85)]
    for name in (("scan",) if pitch else ("native", "scan")):
        sd = base / name
        for d in ("run", "extract", "moments", "heed"):
            (sd / d).mkdir(parents=True)
        rows, wf, off, cl = [], bytearray(), 0, []
        for i in range(n):
            eid = f"{name}_{i:08d}"
            tw = rng.choice([0.0, 45.0, 10.0]) if name == "scan" else rng.uniform(-50, 50)
            tu = rng.choice([0.0, 20.0]) if name == "scan" else rng.uniform(-30, 30)
            umid, wmid = 60 + rng.uniform(-1.5, 1.5), 100 + rng.uniform(0, 1.7)
            if pitch:
                d_, dl_ = pts[i % len(pts)]
                eid = f"pitch_d{round(d_ * 1000):04d}_w{round(dl_ * 1000):+05d}_{i:05d}"
                tw = tu = 0.0
                umid, wmid = 102.0 + d_, 100.3 + dl_
            du, dw = 3 * math.tan(math.radians(tu)), 3 * math.tan(math.radians(tw))
            ev = dict(station=1, momentum_GeV=10.0, path_length_mm=6.0, theta_u_deg=tu, theta_w_deg=tw, u_in_mm=umid - du,
                      u_out_mm=umid + du, v_in_mm=-3.0, v_out_mm=3.0, w_in_mm=wmid - dw, w_out_mm=wmid + dw, edep_eV=1500.0,
                      pdg=13, patch_shift_cm=6.0)
            fr = dict(stereo_tan=0.1, strip_pitch_mm=1.7, patch_shift_cm=6.0, w_in_mm=wmid, base_U=0, base_V=0)
            (sd / "extract" / f"{eid}.event.json").write_text(json.dumps(ev))
            (sd / "extract" / f"{eid}.frame.json").write_text(json.dumps(fr))
            nc = int(rng.integers(5, 40))
            N = rng.exponential(5, nc)
            m = pd.DataFrame(dict(primary=np.arange(nc), wire=rng.integers(-1, 2, nc), t_ns=rng.uniform(0, 60, nc), t_rms_ns=1.0, N_fC=N,
                                  r_eff_um=50.0, D_U_mm=0.0, D_V_mm=0.0, C1=0.0, S1=0.0, C2=0.0, S2=0.0,
                                  A=rng.uniform(-1, 1, nc)))
            m.to_csv(sd / "moments" / f"{eid}.moments.csv", index=False)
            for j in range(nc):
                cl.append(dict(id=eid, cluster=j, n_original=int(rng.integers(1, 4)), n_kept=1, u_mm=0, v_mm=0, w_mm=0,
                               t_ns=0, energy_transfer_eV=30.0, along_chord_mm=0))
            Q = float(N.sum())
            x = {"U": (wmid - .1 * umid) / 1.7, "V": (wmid + .1 * umid) / 1.7}
            nb = 700
            strips, ions, eles = {}, {}, {}
            for p in "UV":
                ns = int(rng.choice([11, 12, 13]))
                lab = np.round(x[p]).astype(int) - 5 + np.arange(ns)
                prof = np.exp(-np.abs(lab - x[p]) / 0.9)
                prof /= prof.sum()
                tt = np.arange(nb) * 10 + 5
                shape = 1 / (1 + tt / 50) ** 1.2
                shape /= shape.sum() * 10
                ions[p] = (0.3 * Q * prof[:, None] * shape[None, :]).astype(np.float32)
                e = np.zeros((ns, nb), np.float32)
                e[:, 0] = 0.02 * Q * prof / 10
                eles[p] = e
                strips[p] = lab
            row = dict(id=eid, source=name, station="1", edep_eV=1500.0, n_primaries=nc, **{"class": "STRICT"},
                       k2a_usable="true", strict_usable="true", k2a_status="OK", n_clouds=nc, charge_fC=Q, nbins=nb,
                       dt_ns=10, U_strips=" ".join(map(str, strips["U"])), V_strips=" ".join(map(str, strips["V"])),
                       wf_offset=off, nU=len(strips["U"]), nV=len(strips["V"]), neU=len(strips["U"]), neV=len(strips["V"]))
            for T in TIMES:
                k = int(T // 10)
                for p in "UV":
                    row[f"{p}_ion_fC_t{T}"] = float(ions[p][:, :k].astype(float).sum() * 10)
                    row[f"{p}_electron_fC_t{T}"] = float(eles[p][:, :k].astype(float).sum() * 10)
            rows.append(row)
            blob = ions["U"].tobytes() + ions["V"].tobytes()
            for p in "UV":
                t = np.zeros(len(strips[p]), TRI)
                t["s"] = np.arange(len(strips[p]))
                t["b"] = 0
                t["v"] = eles[p][:, 0]
                blob += t.tobytes()
            wf += blob
            off += len(blob)
        pd.DataFrame(rows).to_csv(sd / "run" / "events.csv", index=False)
        (sd / "run" / "waveforms.f32").write_bytes(bytes(wf))
        pd.DataFrame(columns=["id", "primary", "wire", "status", "omitted"]).to_csv(sd / "run" / "clouds_flagged.csv", index=False)
        (sd / "run" / "run.json").write_text(json.dumps(dict(complete=True, driver="mock", kernel_id="mock", config={},
                                                             manifest_sha256="mock")))
        pd.DataFrame(cl).to_csv(sd / "heed" / "clusters.csv", index=False)


def cmd_selftest(a):
    import tempfile
    tmp = Path(tempfile.mkdtemp())
    make_mock(tmp)
    ns = argparse.Namespace
    cmd_extract(ns(root=str(tmp), out=str(tmp / "ex"), workers=4, run_dir="strip_incidence_v2", samples="native,scan"))
    s = Sample(tmp / "ex", "native")
    # extra integration time: same waveforms, shared times identical, 400 ns between 200 and 500 ns (positive mock currents)
    cmd_extract(ns(root=str(tmp), out=str(tmp / "ex400"), workers=4, run_dir="strip_incidence_v2", samples="native",
                   extra_times=[400]))
    s4 = Sample(tmp / "ex400", "native")
    assert 400 in s4.times and all(T in s4.times for T in TIMES)
    for p in "UV":
        for T in TIMES:
            assert np.array_equal(s.q(p, T)[1], s4.q(p, T)[1], equal_nan=True), f"extra time changed {p} at {T} ns"
        q2, q4, q5 = (np.nansum(s4.q(p, T)[1], 1) for T in (200, 400, 500))
        assert np.all(q2 <= q4 + 1e-6) and np.all(q4 <= q5 + 1e-6), "400 ns plane charge not between 200 and 500 ns"
    try:
        cmd_study9(ns(extract=str(tmp / "ex"), out=str(tmp / "s9_refused"), sample="native", times=S9_TIMES, min_n=5))
        raise AssertionError("study9 accepted an extract without 400 ns")
    except SystemExit:
        pass
    cmd_study9(ns(extract=str(tmp / "ex400"), out=str(tmp / "study9"), sample="native", times=S9_TIMES, min_n=5))
    cmd_study10(ns(extract=str(tmp / "ex"), out=str(tmp / "study10"), sample="native", selection="all", times=[100, 500],
                   pairs=400, thr=0.5, valley=0.8, du_max=30.0, sep_max=8.0, min_n=5, seed=10))
    P10 = pd.read_csv(tmp / "study10" / "study10_pairs.csv")
    assert len(P10) == 800 and {"n_U", "n_V", "sep_U", "sep_V"} <= set(P10.columns)
    far = P10[(P10.sep_U.abs() > 6) & (P10.single_ok_U == 1)]
    assert len(far) == 0 or (far.n_U == 2).mean() > 0.9, "well separated mock tracks not split"
    # cluster finder on a hand-made profile: two peaks 4 strips apart split, 1 strip apart merge
    two = np.array([0, 1, 5, 1, 0.2, 1, 5, 1, 0.0]); one = np.array([0, 1, 5, 4, 1, 0])
    assert len(s10_clusters(0, two, 0.5, 0.8)) == 2 and len(s10_clusters(0, one, 0.5, 0.8)) == 1
    B9 = pd.read_csv(tmp / "study9" / "study9_bins.csv")
    assert set(B9.time_ns) == set(S9_TIMES) and set(B9.coord) == {"dw", "du"}
    # centroid of the mock profile sits on the truth (symmetric profile, window fully containing it)
    st = plane_stats(*s.q("U", 7000), s.E.x_U.to_numpy())
    assert np.nanmax(np.abs(st["res"])) < 0.6, "centroid far from truth on the mock"
    # charges round-trip: plane sum equals the run integrals (checked inside extract); lead +- n monotone retention
    _, f1, _ = recon_lead(*s.q("U", 100), s.E.x_U.to_numpy(), 1)
    _, f3, _ = recon_lead(*s.q("U", 100), s.E.x_U.to_numpy(), 3)
    assert (f3 >= f1 - 1e-9).all()
    for c, f in (("study1", cmd_study1), ("study3", cmd_study3), ("study4", cmd_study4), ("study6", cmd_study6)):
        f(ns(extract=str(tmp / "ex"), out=str(tmp / c)))
    make_mock(tmp, n=45 * 20, pitch=True)
    cmd_extract(ns(root=str(tmp), out=str(tmp / "exp"), workers=4, run_dir="strip_incidence_pitch", samples="scan"))
    cmd_study2(ns(extract=str(tmp / "exp"), out=str(tmp / "study2")))
    cmd_study7(ns(extract=str(tmp / "ex"), out=str(tmp / "study7")))
    cmd_study2sep(ns(study2_csv=str(tmp / "study2" / "study2_pitch_scan.csv"), out=str(tmp / "study2sep"), tail_ratio=0.327))
    # cluster rules on a hand-made plane: strips 10..16, hits at >= 1 fC, neighbours non-recursive, gap breaks runs
    Lh = np.array([[10, 11, 12, 13, 14, 15, 17.]])
    qh = np.array([[0.2, 1.5, 3.0, 0.4, 0.0, 1.2, 2.0]])
    det, nh, sz, cen = threshold_clusters(Lh, qh, 1.0, False)
    assert det[0] and nh[0] == 4 and sz[0] == 2 and abs(cen[0] - (11 * 1.5 + 12 * 3) / 4.5) < 1e-12
    det, nh, sz, cen = threshold_clusters(Lh, qh, 1.0, True)
    assert sz[0] == 4, sz                          # 10..13 recorded (14 has zero charge, 17 is behind a label gap)
    cmd_study8(ns(extract=str(tmp / "ex"), out=str(tmp / "study8"), hist_thresholds=[0.5, 2.0, 5.0]))
    vm = pd.read_csv(tmp / "study8" / "study8_vs_threshold.csv").query("time_ns == 100").rename(
        columns={"both": "both_frac", "u_s68": "u_sigma68", "w_s68": "w_sigma68"})
    vm["both"] = (vm.both_frac * 977).round().astype(int)          # the real table also carries counts named 'both'
    vm["U"], vm["V"], vm["either"] = vm["both"], vm["both"], vm["both"]
    vm.to_csv(tmp / "fake_curves.csv", index=False)
    cmd_study8cmp(ns(study8=str(tmp / "study8"), vmm=[f"mock={tmp / 'fake_curves.csv'}"], out=str(tmp / "study8cmp")))
    for c, f in (("study5", cmd_study5), ("timing", cmd_timing)):
        f(ns(extract=str(tmp / "ex"), root=str(tmp), run_dir="strip_incidence_v2", out=str(tmp / c), workers=4, max_events=100000))
    cmd_study5(ns(extract=str(tmp / "ex"), root=str(tmp), run_dir="strip_incidence_v2", out=str(tmp / "study5_qtot"), workers=4,
                  max_events=100000, norm="qtot"))
    a7 = pd.read_csv(tmp / "study5" / "study5_mean_currents_normal.csv"); aq = pd.read_csv(tmp / "study5_qtot" / "study5_mean_currents_normal.csv")
    sq = json.loads((tmp / "study5_qtot" / "summary_normal.json").read_text())
    assert sq["normalisation"].startswith("the crossing") and 0 < sq["mean_Q_over_Qtot"]["Q_7us_over_Qtot"] < 1.5
    assert abs((aq.plane_ion + aq.plane_ele).sum() * 10 - sq["mean_Q_over_Qtot"]["Q_7us_over_Qtot"]) < 1e-3 * max(1, sq["mean_Q_over_Qtot"]["Q_7us_over_Qtot"])
    assert abs((a7.plane_ion + a7.plane_ele).sum() * 10 - 1) < 1e-3
    print("selftest passed", tmp)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("extract")
    p.add_argument("--root", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--run-dir", default="strip_incidence_v2", help="run directory under --root")
    p.add_argument("--samples", default="native,scan")
    p.add_argument("--extra-times", type=int, nargs="*", default=[],
                   help="integration times in ns added to the default set (e.g. 400); checked against the run only where it stores an integral")
    for c in ("study1", "study2", "study3", "study4", "study6", "study7"):
        p = sp.add_parser(c)
        p.add_argument("extract")
        p.add_argument("--out", required=True)
    p = sp.add_parser("study8")
    p.add_argument("extract")
    p.add_argument("--out", required=True)
    p.add_argument("--hist-thresholds", type=float, nargs="+", default=[0.5, 2.0, 5.0])
    p = sp.add_parser("study8cmp")
    p.add_argument("study8")
    p.add_argument("--vmm", nargs="+", required=True, help="NAME=PATH/curves_qcut.csv from vmm_performance_c33.py analyze")
    p.add_argument("--out", required=True)
    p = sp.add_parser("study2sep")
    p.add_argument("study2_csv")
    p.add_argument("--out", required=True)
    p.add_argument("--tail-ratio", type=float, default=0.327, help="strip-to-strip tail ratio (cluster_shape_v1: 0.327)")
    for c in ("study5", "timing"):
        p = sp.add_parser(c)
        p.add_argument("extract")
        p.add_argument("--root", required=True)
        p.add_argument("--run-dir", default="strip_incidence_v2")
        p.add_argument("--out", required=True)
        p.add_argument("--workers", type=int, default=4)
        p.add_argument("--max-events", type=int, default=100000)
        if c == "study5":
            p.add_argument("--norm", choices=("plane7us", "qtot"), default="plane7us",
                           help="denominator of currents and charges: each plane's charge at 7 us (default, as before) or the crossing's total avalanche charge Q_tot")
    p = sp.add_parser("study9")
    p.add_argument("extract")
    p.add_argument("--out", required=True)
    p.add_argument("--sample", default="native")
    p.add_argument("--times", type=int, nargs="+", default=S9_TIMES)
    p.add_argument("--min-n", type=int, default=30, help="bins with fewer crossings are not shown")
    p = sp.add_parser("study10")
    p.add_argument("extract")
    p.add_argument("--out", required=True)
    p.add_argument("--sample", default="native")
    p.add_argument("--selection", default="all", choices=sorted(SEL_TEXT))
    p.add_argument("--times", type=int, nargs="+", default=[100, 500])
    p.add_argument("--pairs", type=int, default=20000)
    p.add_argument("--thr", type=float, default=0.5, help="strip threshold on integrated charge [fC]")
    p.add_argument("--valley", type=float, default=0.8, help="split two peaks if the valley is below this fraction of the smaller")
    p.add_argument("--du-max", type=float, default=6.0, help="max |u_B - u_A| [mm] of a pair (keeps the V separation close to U)")
    p.add_argument("--sep-max", type=float, default=8.0, help="max |separation| in U [strips]")
    p.add_argument("--min-n", type=int, default=30)
    p.add_argument("--seed", type=int, default=10)
    sp.add_parser("selftest")
    a = ap.parse_args()
    out = Path(a.out).expanduser() if getattr(a, "out", None) else None
    existed = out.exists() if out else True
    try:
        run_cmd(a)
    except BaseException:
        # a failed step leaves no folder at the requested path: whatever it wrote is kept under a new name, so the same
        # command can be rerun as it is and nothing is deleted or overwritten
        if out is not None and not existed and out.exists():
            kept = out.with_name(out.name + time.strftime(".failed-%Y%m%dT%H%M%S"))
            out.rename(kept)
            print(f"MWPC-RESPONSE: partial output kept in {kept}", file=sys.stderr)
        raise


def run_cmd(a):
    {"extract": cmd_extract, "study2sep": cmd_study2sep, "study8": cmd_study8, "study8cmp": cmd_study8cmp, "study1": cmd_study1, "study2": cmd_study2, "study5": cmd_study5, "study7": cmd_study7,
     "timing": cmd_timing, "study3": cmd_study3, "study4": cmd_study4, "study6": cmd_study6,
     "study9": cmd_study9, "study10": cmd_study10, "selftest": cmd_selftest}[a.cmd](a)


if __name__ == "__main__":
    main()
