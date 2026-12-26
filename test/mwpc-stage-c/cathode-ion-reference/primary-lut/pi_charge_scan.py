#!/usr/bin/env python3
"""PI charge scan (Sunday 2026-12-27): the same crossings followed through three stages, from EXISTING outputs only.

Working interpretation (agreed 2026-12-26): upper-versus-lower asymmetry A = (X_up - X_low)/(X_up + X_low), upper = v > 0
(towards the U cathode), computed per crossing before any averaging.
  stage 1  primary ionisation   X = number of primary electrons born above / below the wire plane (Heed primaries,
                                v0_mm > 0 / < 0; electrons exactly at v0 = 0 are counted separately and left out of A0)
  stage 2  avalanche formation  X = avalanche (ion) charge produced on the upper / lower side of the anode wires
                                (LUT2 clouds: Q_up = sum N (1 + A)/2 with A = <sign sin theta> of the ion births around
                                the wire, the BirthMoments definition; this is the formation side, not a collection side)
  stage 3  cathode induction    X = signed sum of the induced charge on ALL STORED strips of U / of V (K2A window
                                = strips under the ionisation +- 5), ions + prompt electrons, 0-100 and 0-500 ns
Neighbouring-wire sharing is a separate observable: A_LR = (Q_R - Q_L)/(Q_R + Q_L) for the two wires bracketing the
track at v = 0 (fixed by geometry, never by charge), with the charge outside the pair reported.

Inputs (read-only): ROOT/strip_incidence_<tag>/{native,scan}/{heed/primaries.csv, moments/*.moments.csv,
extract/*.event.json, run/} and, for parent-collision grouping of the native sample, ROOT/mixed_crossings_100000_v1/
crossings.csv (row i = native_<i>). Nothing is simulated; frozen LUT2/K2A/kernels are not touched.

  python3 pi_charge_scan.py table   --root ~/na6p/primary_lut_2100_runs --tag v2 --out NEW_DIR   per-crossing table
  python3 pi_charge_scan.py analyse NEW_DIR/crossings.csv --out NEW_DIR2                           figures + summaries
  python3 pi_charge_scan.py selftest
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
VERSION = "pi-charge-scan v1"
E_AC = 0.1602176634          # one electron in aC
WIRE_PITCH = 3.0
V_FACE = 2.999                # |v| above this at entry/exit = complete traversal (gas planes at +-2.99988 mm)
TIMES = (100, 500)
ANGLES = (-20.0, 0.0, 20.0)
D_TARGETS = (0.0, 0.75, 1.5)


def die(msg):
    sys.exit(f"PI-CHARGE-SCAN FAILED: {msg}")


def fresh(p):
    p = Path(p).expanduser()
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
        if isinstance(x, np.integer):
            return int(x)
        if isinstance(x, (np.floating, float)):
            return None if not np.isfinite(x) else float(x)
        if isinstance(x, np.bool_):
            return bool(x)
        return x
    Path(path).write_text(json.dumps(conv(obj), indent=1) + "\n")


def asym(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    s = a + b
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(s != 0, (a - b) / s, np.nan)


# ============================================================================================ per-crossing quantities
def geometry(ev):
    """entry point, reference wire and the requested entrance coordinate, in the patch frame (wires at u = 3 k mm)."""
    ps = 10.0 * ev["patch_shift_cm"]
    ui, uo, vi, vo = ev["u_in_mm"] - ps, ev["u_out_mm"] - ps, ev["v_in_mm"], ev["v_out_mm"]
    wi, wo = ev["w_in_mm"], ev["w_out_mm"]
    dv = vo - vi
    du_dv, dw_dv = (uo - ui) / dv, (wo - wi) / dv
    u0 = ui + (0.0 - vi) * du_dv                                    # crossing of the wire plane
    k_ref = int(np.rint(ui / WIRE_PITCH))                           # wire nearest to the ENTRY point
    k_mid = int(np.rint(u0 / WIRE_PITCH))                           # wire nearest to the v = 0 crossing
    kL = int(math.floor(u0 / WIRE_PITCH))                           # the two wires bracketing the track at v = 0
    tie = abs(u0 - WIRE_PITCH * round(u0 / WIRE_PITCH)) < 1e-9      # exactly over a wire: pair = (k-1, k)? see below
    if tie:                                                         # documented tie rule: pair (k, k+1)
        kL = int(round(u0 / WIRE_PITCH))
    return dict(entry_face="V" if vi < 0 else "U", complete=bool(abs(vi) > V_FACE and abs(vo) > V_FACE),
                v_in_mm=vi, tan_tu=du_dv, tan_tw=dw_dv, theta_u_deg=math.degrees(math.atan(du_dv)),
                theta_w_deg=math.degrees(math.atan(dw_dv)), d_in_mm=ui - WIRE_PITCH * k_ref,
                d0_mm=u0 - WIRE_PITCH * k_ref, d_mid_mm=u0 - WIRE_PITCH * k_mid, k_ref=k_ref, k_mid=k_mid,
                k_L=kL, k_R=kL + 1, pair_tie=bool(tie), path_mm=float(ev.get("path_length_mm", np.nan)),
                momentum_GeV=float(ev.get("momentum_GeV", np.nan)), pdg=int(ev.get("pdg", 0)))


def primary_stage(P):
    v = P.v0_mm.to_numpy(float)
    up, low, tie = int((v > 0).sum()), int((v < 0).sum()), int((v == 0).sum())
    return dict(N0=len(v), N0_up=up, N0_low=low, N0_tie=tie, A0=float(asym(up, low)) if up + low else np.nan)


def avalanche_stage(M, born_up, g):
    N, A = M.N_fC.to_numpy(float), M.A.to_numpy(float)
    q = float(N.sum())
    qup = float((N * (1 + A) / 2).sum())
    wire = M.wire.to_numpy(int)
    out = dict(Q_aval_fC=q, Q_aval_up_fC=qup, Q_aval_low_fC=q - qup, A_aval=float(asym(qup, q - qup)) if q > 0 else np.nan,
               n_clouds=len(N))
    # avalanche charge grouped by the BIRTH side of its primary (links stage 1 to stage 2)
    bu = np.array([born_up.get(int(p), np.nan) for p in M.primary.to_numpy(int)], float)
    qb_up, qb_low = float(N[bu == 1].sum()), float(N[bu == 0].sum())
    out.update(Q_aval_born_up_fC=qb_up, Q_aval_born_low_fC=qb_low, A_aval_birth=float(asym(qb_up, qb_low)) if qb_up + qb_low else np.nan,
               same_side_fC=float((N * np.where(bu == 1, (1 + A) / 2, np.where(bu == 0, (1 - A) / 2, np.nan))).sum()))
    # wire charges relative to the reference wire, and the geometric left/right pair
    for k in (-2, -1, 0, 1, 2):
        out[f"Q_wire_ref{k:+d}_fC"] = float(N[wire == g["k_ref"] + k].sum())
    qL, qR = float(N[wire == g["k_L"]].sum()), float(N[wire == g["k_R"]].sum())
    out.update(Q_L_fC=qL, Q_R_fC=qR, Q_outside_pair_fC=q - qL - qR, A_LR=float(asym(qR, qL)) if qL + qR > 0 else np.nan,
               n_wires_5pct=int((pd.Series(N).groupby(wire).sum() > 0.05 * q).sum()) if q > 0 else 0)
    return out


def cathode_stage(r):
    out = {}
    for T in TIMES:
        qu = float(r[f"U_ion_fC_t{T}"]) + float(r[f"U_electron_fC_t{T}"])
        qv = float(r[f"V_ion_fC_t{T}"]) + float(r[f"V_electron_fC_t{T}"])
        out.update({f"Q_U_t{T}_fC": qu, f"Q_V_t{T}_fC": qv, f"A_UV_t{T}": float(asym(qu, qv)) if qu + qv != 0 else np.nan})
    return out


def crossing_row(ident, ev, P, M, run_row):
    g = geometry(ev)
    p = primary_stage(P)
    born_up = {int(a): (1 if b > 0 else 0 if b < 0 else np.nan) for a, b in zip(P.primary, P.v0_mm)}
    a = avalanche_stage(M, born_up, g)
    c = cathode_stage(run_row)
    return {"id": ident, **g, **p, **a, **c}


# ================================================================================================== table (read data)
def cmd_table(a):
    import mip_chain_c33 as MC
    R = Path(a.root).expanduser().resolve()
    base = R / f"strip_incidence_{a.tag}"
    out = fresh(a.out)
    parents = None
    cpath = R / "mixed_crossings_100000_v1" / "crossings.csv"
    if cpath.is_file():
        cc = pd.read_csv(cpath, usecols=lambda c: c in ("event",))
        if "event" in cc.columns:
            parents = cc.event.to_numpy()
    rows, checks = [], {}
    for sample in a.samples.split(","):
        sd = base / sample
        t0 = time.time()
        run = MC.Run(sd / "run")
        acc = run.accepted().set_index("id")
        need_cols = [f"{p}_{k}_fC_t{T}" for p in "UV" for k in ("ion", "electron") for T in TIMES]
        miss = [c for c in need_cols if c not in acc.columns]
        if miss:
            die(f"{sample}: run has no plane integrals {miss}")
        prim = pd.read_csv(sd / "heed" / "primaries.csv", usecols=["id", "primary", "v0_mm"], float_precision="round_trip")
        groups = dict(tuple(prim.groupby("id")))
        ids = list(acc.index)

        def one(ident):
            ev = json.loads((sd / "extract" / f"{ident}.event.json").read_text())
            M = pd.read_csv(sd / "moments" / f"{ident}.moments.csv", usecols=["primary", "wire", "N_fC", "A"])
            return crossing_row(ident, ev, groups[ident], M, acc.loc[ident])

        with ThreadPoolExecutor(a.workers) as ex:
            res = list(ex.map(one, ids, chunksize=64))
        D = pd.DataFrame(res)
        D.insert(1, "sample", sample)
        # identities against the run's own bookkeeping
        nprim = acc.loc[D.id, "n_primaries"].to_numpy(float)
        qrun = acc.loc[D.id, "charge_fC"].to_numpy(float)
        chk = dict(crossings=len(D), N0_equals_run_n_primaries=int((D.N0.to_numpy() == nprim).sum()),
                   Q_aval_equals_run_charge=int(np.isclose(D.Q_aval_fC, qrun, rtol=1e-6, atol=1e-6).sum()),
                   up_plus_low_equals_total=int(np.isclose(D.Q_aval_up_fC + D.Q_aval_low_fC, D.Q_aval_fC).sum()),
                   A_in_range=int(((D[["A0", "A_aval", "A_UV_t100", "A_UV_t500"]].abs() <= 1 + 1e-12)
                                   | D[["A0", "A_aval", "A_UV_t100", "A_UV_t500"]].isna()).all(axis=1).sum()),
                   primaries_exactly_at_v0=int(D.N0_tie.sum()), incomplete_traversals=int((~D.complete).sum()),
                   entry_face=D.entry_face.value_counts().to_dict(), zero_A0_denominator=int(D.A0.isna().sum()),
                   zero_UV_denominator={T: int(D[f"A_UV_t{T}"].isna().sum()) for T in TIMES},
                   negative_plane_sums={T: int(((D[f"Q_U_t{T}_fC"] < 0) | (D[f"Q_V_t{T}_fC"] < 0)).sum()) for T in TIMES},
                   seconds=time.time() - t0)
        if chk["N0_equals_run_n_primaries"] != len(D) or chk["Q_aval_equals_run_charge"] != len(D):
            die(f"{sample}: stage totals do not reproduce the run bookkeeping: {chk}")
        if sample == "native" and parents is not None:
            idx = D.id.str.replace("native_", "", regex=False).astype(int).to_numpy()
            D["parent"] = parents[idx]
        else:
            D["parent"] = np.arange(len(D))
        checks[sample] = chk
        rows.append(D)
        print(sample, json.dumps({k: v for k, v in chk.items() if k != "seconds"}), f"{chk['seconds']:.0f} s", flush=True)
    T = pd.concat(rows, ignore_index=True)
    T.to_csv(out / "crossings.csv", index=False, float_format="%.9g")
    jdump(out / "manifest.json", dict(version=VERSION, root=str(R), tag=a.tag, checks=checks,
                                      definitions=__doc__.split("Inputs")[0], parents_from=str(cpath) if parents is not None else None))
    print(f"wrote {out}/crossings.csv ({len(T)} rows)")


# ========================================================================================================= analysis
def select_groups(D, sample):
    """returns list of (label, theta_u target, d target, mask). Folding (d, theta_u) -> (-d, -theta_u) is a mirror in u
    that leaves upper/lower untouched; it is applied so that every group has d_in >= 0."""
    sgn = np.where(D.d_in_mm < 0, -1.0, 1.0)
    d = np.abs(D.d_in_mm.to_numpy())
    tu = sgn * D.theta_u_deg.to_numpy()
    if sample == "scan":
        base = (np.abs(D.theta_w_deg) < 0.5) & D.complete
        tu_half, d_half = 0.5, (0.25, 0.25, 0.25)
    else:
        base = (np.abs(D.theta_w_deg) < 5.0) & D.complete
        tu_half, d_half = 5.0, (0.15, 0.15, 0.15)
    G = []
    for dt, dh in zip(D_TARGETS, d_half):
        for at in ANGLES:
            m = base & (np.abs(tu - at) <= tu_half) & (np.abs(d - dt) <= dh)
            G.append((f"d_in {dt:.2f} mm, theta_u {at:+.0f} deg", at, dt, m.to_numpy() if hasattr(m, "to_numpy") else m))
    return G, tu, d


def qstats(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) < 5:
        return dict(n=len(x))
    p16, p50, p84 = np.percentile(x, [15.865, 50, 84.135])
    return dict(n=len(x), median=p50, P16=p16, P84=p84, mean=x.mean(), sd=x.std(ddof=1),
                skew_q=(p84 + p16 - 2 * p50) / (p84 - p16) if p84 > p16 else np.nan, zero_frac=float((x == 0).mean()))


def boot(x, parent, fn, n=200, seed=1):
    x, parent = np.asarray(x, float), np.asarray(parent)
    ok = np.isfinite(x)
    x, parent = x[ok], parent[ok]
    if len(x) < 5:
        return np.nan
    up = np.unique(parent)
    idx = {p: np.flatnonzero(parent == p) for p in up}
    rng = np.random.default_rng(seed)
    vals = []
    for _ in range(n):
        pick = rng.choice(up, len(up))
        vals.append(fn(x[np.concatenate([idx[p] for p in pick])]))
    return float(np.std(vals, ddof=1))


STAGE = [("primary", "N0", "A0", "primary electrons per crossing"),
         ("avalanche", "Q_aval_fC", "A_aval", "avalanche charge Q_aval per crossing [fC]"),
         ("cathode_t100", ("Q_U_t100_fC", "Q_V_t100_fC"), "A_UV_t100", "plane sum, 0-100 ns [fC]"),
         ("cathode_t500", ("Q_U_t500_fC", "Q_V_t500_fC"), "A_UV_t500", "plane sum, 0-500 ns [fC]")]


def summary_table(D, sample, G):
    rows = []
    par = D.parent.to_numpy()
    for lab, at, dt, m in G:
        for st, qcol, acol, _ in STAGE:
            qcols = qcol if isinstance(qcol, tuple) else (qcol,)
            for qc in qcols:
                s = qstats(D.loc[m, qc])
                a = D.loc[m, acol].to_numpy(float)
                ra = dict(sample=sample, geometry=lab, theta_u_target=at, d_in_target=dt, stage=st, quantity=qc,
                          n_total=int(m.sum()), n_valid_asym=int(np.isfinite(a).sum()),
                          d_in_actual=float(np.abs(D.loc[m, "d_in_mm"]).mean()) if m.any() else np.nan,
                          theta_u_actual=float(np.mean(np.abs(D.loc[m, "theta_u_deg"]) * np.sign(at))) if m.any() and at else 0.0,
                          **{f"q_{k}": v for k, v in s.items()},
                          A_mean=float(np.nanmean(a)) if np.isfinite(a).any() else np.nan,
                          A_sd=float(np.nanstd(a, ddof=1)) if np.isfinite(a).sum() > 1 else np.nan,
                          A_mean_err=boot(a, par[m], np.mean), A_sd_err=boot(a, par[m], lambda z: np.std(z, ddof=1)),
                          q_median_err=boot(D.loc[m, qc].to_numpy(float), par[m], np.median),
                          A_endpoint_frac=float(np.mean(np.abs(a[np.isfinite(a)]) == 1)) if np.isfinite(a).any() else np.nan)
                rows.append(ra)
    return pd.DataFrame(rows)


def cmd_analyse(a):
    import atlas_style as S
    import matplotlib.pyplot as plt
    S.style(10.5)
    D = pd.read_csv(Path(a.table).expanduser())
    out = fresh(a.out)
    res, tabs = {}, []
    COLA = {-20.0: S.COL["U"], 0.0: "black", 20.0: S.COL["V"]}
    for sample in sorted(D["sample"].unique()):
        X = D[D["sample"] == sample].reset_index(drop=True)
        G, tu_fold, d_fold = select_groups(X, sample)
        tab = summary_table(X, sample, G)
        tabs.append(tab)
        face = X.entry_face.value_counts()
        res[sample] = dict(crossings=len(X), entry_face=face.to_dict(),
                           group_counts={lab: int(m.sum()) for lab, _, _, m in G})
        note = ("controlled 10 GeV/c muons, θ$_w$ = 0°, 150 per angle; pilot statistics" if sample == "scan" else
                "Geant4 muon crossings, |θ$_w$| < 5°; angle bins ±5°; d$_{in}$ bins ±0.15 mm")
        # ---------------------------------------------------------------- small multiples, one figure per stage
        specs = [("primary", [("N0", np.arange(0, 153, 3), "primary electrons N$_0$")], "A0", "A$_0$ (birth side)"),
                 ("avalanche", [("Q_aval_fC", np.arange(0, 1530, 30), "Q$_{aval}$ [fC]")], "A_aval", "A$_{aval}$ (formation side)")]
        for T in TIMES:
            specs.append((f"cathode_t{T}", [(f"Q_U_t{T}_fC", np.linspace(0, 200 if T == 100 else 300, 51), f"Q$_U$ (0–{T} ns) [fC]"),
                                            (f"Q_V_t{T}_fC", np.linspace(0, 200 if T == 100 else 300, 51), f"Q$_V$ (0–{T} ns) [fC]")],
                          f"A_UV_t{T}", f"A$_{{UV}}$ (0–{T} ns)"))
        specs.append(("sharing", [("Q_wire_ref+0_fC", np.arange(0, 1530, 30), "charge on the reference wire [fC]")],
                      "A_LR", "A$_{LR}$ = (Q$_R$ − Q$_L$)/(Q$_R$ + Q$_L$)"))
        for st, qspecs, acol, alab in specs:
            nc = len(qspecs) + 1
            fig, axs = plt.subplots(3, nc, figsize=(3.6 * nc, 8.6), squeeze=False)
            for r_, dt in enumerate(D_TARGETS):
                for c_, (qc, bins, ql) in enumerate(qspecs):
                    ax = axs[r_, c_]
                    for lab, at, dtt, m in G:
                        if dtt != dt or not m.any():
                            continue
                        x = np.clip(X.loc[m, qc].to_numpy(float), bins[0], bins[-1] - 1e-9)
                        ax.hist(x, bins=bins, histtype="step", color=COLA[at], lw=1.3, density=True,
                                label=f"θ$_u$ {at:+.0f}° (N={int(m.sum())}, med {np.median(X.loc[m, qc]):.0f})")
                    S.axes(ax, ql if r_ == 2 else "", "fraction per unit" if c_ == 0 else "")
                    ax.legend(loc="upper right", fontsize=7.2)
                    if c_ == 0:
                        ax.text(0.03, 0.95, f"d$_{{in}}$ ≈ {dt:.2f} mm", transform=ax.transAxes, va="top", fontsize=9)
                ax = axs[r_, nc - 1]
                for lab, at, dtt, m in G:
                    if dtt != dt or not m.any():
                        continue
                    v = X.loc[m, acol].to_numpy(float)
                    v = v[np.isfinite(v)]
                    lim = 0.15 if acol.startswith("A_UV") else 1.0
                    ax.hist(np.clip(v, -lim, lim), bins=np.linspace(-lim, lim, 61 if lim < 1 else 41), histtype="step",
                            color=COLA[at], lw=1.3, density=True,
                            label=f"mean {v.mean():+.3f}, SD {v.std(ddof=1):.3f}" if len(v) > 1 else "")
                S.axes(ax, alab if r_ == 2 else "", "")
                ax.legend(loc="upper right", fontsize=7.2)
            S.label(axs[0, 0], 0.03, 0.80, [note.split(";")[0]], step=0.07)
            fig.suptitle(f"{sample}: {st.replace('_t', ', 0–').replace('cathode', 'cathode plane sums') + (' ns' if 'cathode' in st else '')}",
                         fontsize=10, y=0.995)
            fig.tight_layout()
            S.save(fig, str(out / f"{sample}_{st}_small_multiples"))
        # ---------------------------------------------------------------- compact summary versus entrance position
        fig, axs = plt.subplots(2, 4, figsize=(14, 6.4))
        for c_, (st, qcol, acol, ql) in enumerate(STAGE):
            qc = qcol[0] if isinstance(qcol, tuple) else qcol
            for at in ANGLES:
                sub = tab[(tab.stage == st) & (tab.quantity == qc) & (tab.theta_u_target == at)]
                S.__dict__  # noqa
                axs[0, c_].errorbar(sub.d_in_target + at * 0.002, sub.q_median, yerr=sub.q_median_err, marker="o", color=COLA[at],
                                    label=f"θ$_u$ {at:+.0f}°")
                axs[1, c_].errorbar(sub.d_in_target + at * 0.002, sub.A_mean, yerr=sub.A_mean_err, marker="o", color=COLA[at])
                axs[1, c_].fill_between(sub.d_in_target, sub.A_mean - sub.A_sd, sub.A_mean + sub.A_sd, color=COLA[at], alpha=0.12)
            S.axes(axs[0, c_], "", "median " + ql.split(" [")[0] if c_ == 0 else "median")
            axs[0, c_].set_title(st.replace("_t", ", 0–") + (" ns" if "cathode" in st else ""), fontsize=9.5)
            S.axes(axs[1, c_], "entrance distance |d$_{in}$| to the reference wire [mm]", "mean A ± SD (band)" if c_ == 0 else "")
            axs[1, c_].axhline(0, color="0.6", lw=0.7)
        axs[0, 0].legend(fontsize=8)
        fig.tight_layout()
        S.save(fig, str(out / f"{sample}_summary_vs_entrance"))
        # ---------------------------------------------------------------- event-by-event correlations
        base = X.complete.to_numpy() & (np.abs(X.theta_w_deg.to_numpy()) < 45)
        pairs = [("A0", "A_aval", "A$_0$ (primary electrons, birth side)", "A$_{aval}$ (avalanche formation side)"),
                 ("A_aval", "A_UV_t100", "A$_{aval}$ (avalanche formation side)", "A$_{UV}$, 0–100 ns"),
                 ("A_aval", "A_UV_t500", "A$_{aval}$ (avalanche formation side)", "A$_{UV}$, 0–500 ns")]
        fig, axs = plt.subplots(1, 3, figsize=(14, 4.6))
        corr = {}
        for ax, (xc, yc, xl, yl) in zip(axs, pairs):
            x, y = X.loc[base, xc].to_numpy(float), X.loc[base, yc].to_numpy(float)
            ok = np.isfinite(x) & np.isfinite(y)
            x, y = x[ok], y[ok]
            lim_y = (-1, 1) if yc == "A_aval" else (-0.2, 0.2)
            lim_x = (-1, 1)
            h = ax.hist2d(x, y, bins=[np.linspace(*lim_x, 81), np.linspace(*lim_y, 81)], cmap="viridis", cmin=1,
                          norm=__import__("matplotlib").colors.LogNorm())
            e = np.linspace(-1, 1, 21)
            c = 0.5 * (e[1:] + e[:-1])
            mb = [y[(x >= e[i]) & (x < e[i + 1])] for i in range(20)]
            mu = np.array([v.mean() if len(v) >= 20 else np.nan for v in mb])
            sd = np.array([v.std(ddof=1) if len(v) >= 20 else np.nan for v in mb])
            ax.errorbar(c, mu, yerr=sd, fmt="o", color="white", mec="black", ms=4, ecolor="black", lw=0.9)
            r = float(np.corrcoef(x, y)[0, 1])
            sl = float(np.polyfit(x, y, 1)[0])
            from scipy.stats import spearmanr
            rho = float(spearmanr(x, y).statistic)
            corr[f"{yc}_vs_{xc}"] = dict(n=int(len(x)), pearson=r, spearman=rho, slope=sl, r2=r * r)
            S.axes(ax, xl, yl)
            ax.text(0.03, 0.95, f"N = {len(x):,}\nr = {r:+.3f}, ρ$_s$ = {rho:+.3f}\nslope {sl:+.3f}", transform=ax.transAxes,
                    va="top", fontsize=8.5, color="white", bbox=dict(fc="black", alpha=0.5, ec="none"))
        S.label(axs[0], 0.03, 1.12, [], step=0.07)
        fig.tight_layout()
        S.save(fig, str(out / f"{sample}_correlations"))
        res[sample]["correlations"] = corr
        # per-geometry correlations (same quantities, by group)
        res[sample]["correlations_by_group"] = {
            lab: {f"{yc}_vs_{xc}": (float(np.corrcoef(*X.loc[m, [xc, yc]].dropna().to_numpy().T)[0, 1])
                                    if X.loc[m, [xc, yc]].dropna().shape[0] > 10 else None) for xc, yc, _, _ in pairs}
            for lab, _, _, m in G}
        # neighbouring-wire sharing (separate observable)
        res[sample]["left_right"] = {lab: dict(n=int(m.sum()),
                                               A_LR_mean=float(X.loc[m, "A_LR"].mean()) if m.any() else None,
                                               A_LR_sd=float(X.loc[m, "A_LR"].std()) if m.sum() > 1 else None,
                                               A_LR_at_plus1=float((X.loc[m, "A_LR"] == 1).mean()) if m.any() else None,
                                               A_LR_at_minus1=float((X.loc[m, "A_LR"] == -1).mean()) if m.any() else None,
                                               outside_pair_frac=float((X.loc[m, "Q_outside_pair_fC"] / X.loc[m, "Q_aval_fC"]).mean()) if m.any() else None)
                                     for lab, _, _, m in G}
    T = pd.concat(tabs, ignore_index=True)
    T.to_csv(out / "summary_table.csv", index=False, float_format="%.6g")
    jdump(out / "summary.json", dict(version=VERSION, table=str(a.table), results=res))
    print(json.dumps({s: dict(group_counts=v["group_counts"], correlations=v["correlations"]) for s, v in res.items()}, indent=1))


# ========================================================================================================= selftest
def cmd_selftest(_a):
    rng = np.random.default_rng(7)
    ev = dict(patch_shift_cm=2.0, u_in_mm=20.0 + 30.5, u_out_mm=20.0 + 31.6, v_in_mm=-2.99988, v_out_mm=2.99988,
              w_in_mm=100.0, w_out_mm=100.0, path_length_mm=6.1, momentum_GeV=10.0, pdg=13)
    g = geometry(ev)
    assert g["entry_face"] == "V" and g["complete"] and g["k_ref"] == 10 and abs(g["d_in_mm"] - 0.5) < 1e-9
    assert abs(g["d0_mm"] - 1.05) < 1e-6 and g["k_L"] == 10 and g["k_R"] == 11
    P = pd.DataFrame(dict(primary=np.arange(8), v0_mm=[-2.5, -1.0, -0.2, 0.0, 0.3, 1.1, 2.0, 2.9]))
    p = primary_stage(P)
    assert (p["N0"], p["N0_up"], p["N0_low"], p["N0_tie"]) == (8, 4, 3, 1) and abs(p["A0"] - 1 / 7) < 1e-12
    M = pd.DataFrame(dict(primary=[0, 1, 2, 4, 5, 6], wire=[10, 10, 11, 11, 10, 9], N_fC=[5.0, 7.0, 3.0, 4.0, 6.0, 1.0],
                          A=[-1.0, 0.5, 1.0, 0.0, -0.2, 1.0]))
    born = {int(a): (1 if b > 0 else 0 if b < 0 else np.nan) for a, b in zip(P.primary, P.v0_mm)}
    av = avalanche_stage(M, born, g)
    q = 26.0
    qup = (5 * 0 + 7 * .75 + 3 * 1 + 4 * .5 + 6 * .4 + 1 * 1)
    assert abs(av["Q_aval_fC"] - q) < 1e-12 and abs(av["Q_aval_up_fC"] - qup) < 1e-12
    assert abs(av["A_aval"] - (2 * qup - q) / q) < 1e-12
    assert abs(av["Q_L_fC"] - 18.0) < 1e-12 and abs(av["Q_R_fC"] - 7.0) < 1e-12 and abs(av["Q_outside_pair_fC"] - 1.0) < 1e-12
    assert abs(av["A_aval_birth"] - asym(4 + 6 + 1, 5 + 7 + 3)) < 1e-12
    # mirror v -> -v reverses every upper/lower asymmetry
    Pm = P.assign(v0_mm=-P.v0_mm)
    Mm = M.assign(A=-M.A)
    bm = {int(a): (1 if b > 0 else 0 if b < 0 else np.nan) for a, b in zip(Pm.primary, Pm.v0_mm)}
    assert abs(primary_stage(Pm)["A0"] + p["A0"]) < 1e-12
    assert abs(avalanche_stage(Mm, bm, g)["A_aval"] + av["A_aval"]) < 1e-12
    r = {f"{pl}_{k}_fC_t{T}": rng.uniform(1, 20) for pl in "UV" for k in ("ion", "electron") for T in TIMES}
    c = cathode_stage(r)
    rs = {k.replace("U_", "X_").replace("V_", "U_").replace("X_", "V_"): v for k, v in r.items()}
    assert abs(cathode_stage(rs)["A_UV_t100"] + c["A_UV_t100"]) < 1e-12
    # synthetic table through the analysis (figures and summaries) to catch plotting errors
    n = 3000
    D = pd.DataFrame(dict(id=[f"x{i}" for i in range(n)], sample=np.where(np.arange(n) % 2, "scan", "native"),
                          entry_face="V", complete=True, theta_w_deg=0.0,
                          theta_u_deg=rng.choice([-20.0, 0.0, 20.0], n) + rng.normal(0, 1, n) * (np.arange(n) % 2 == 0),
                          d_in_mm=rng.uniform(-1.5, 1.5, n), N0=rng.poisson(50, n)))
    D["A0"] = rng.normal(0, 0.15, n).clip(-1, 1)
    D["Q_aval_fC"] = D.N0 * 5.7 * rng.lognormal(0, .3, n)
    D["A_aval"] = (0.6 * D.A0 + rng.normal(0, 0.1, n)).clip(-1, 1)
    for T, f in ((100, .118), (500, .196)):
        a_uv = 0.15 * D.A_aval + rng.normal(0, 0.02, n)
        s = f * 2 * D.Q_aval_fC
        D[f"Q_U_t{T}_fC"], D[f"Q_V_t{T}_fC"], D[f"A_UV_t{T}"] = s * (1 + a_uv) / 2, s * (1 - a_uv) / 2, a_uv
    D["A_LR"] = rng.uniform(-1, 1, n)
    D["Q_outside_pair_fC"] = 0.0
    D["Q_wire_ref+0_fC"] = D.Q_aval_fC * rng.uniform(0.5, 1.0, n)
    D["parent"] = np.arange(n) // 3
    import tempfile
    tmp = Path(tempfile.mkdtemp())
    D.to_csv(tmp / "crossings.csv", index=False)
    cmd_analyse(argparse.Namespace(table=str(tmp / "crossings.csv"), out=str(tmp / "an")))
    S = json.loads((tmp / "an" / "summary.json").read_text())
    r1 = S["results"]["native"]["correlations"]["A_aval_vs_A0"]["pearson"]
    assert 0.6 < r1 < 0.95, r1
    print("selftest OK", tmp / "an")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    t = sp.add_parser("table")
    t.add_argument("--root", default="~/na6p/primary_lut_2100_runs")
    t.add_argument("--tag", default="v2")
    t.add_argument("--samples", default="native,scan")
    t.add_argument("--workers", type=int, default=4)
    t.add_argument("--out", required=True)
    an = sp.add_parser("analyse")
    an.add_argument("table")
    an.add_argument("--out", required=True)
    sp.add_parser("selftest")
    a = ap.parse_args()
    dict(table=cmd_table, analyse=cmd_analyse, selftest=cmd_selftest)[a.cmd](a)


if __name__ == "__main__":
    main()
