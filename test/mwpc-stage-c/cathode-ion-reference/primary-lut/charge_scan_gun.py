#!/usr/bin/env python3
"""PI charge scan with a particle gun: equal numbers of muons at fixed entry points and angles (2026-12-26).

The same frozen chain as strip_incidence_scan.py (Heed traced reference -> frozen LUT2, one draw per crossing ->
frozen central33 K2A, 0-7 us at 10 ns; R = ~/na6p/primary_lut_2100_runs).  This script writes ONLY the 'prepare' stage, as the sample 'scan' of
$ROOT/strip_incidence_<tag>; the unchanged stages of strip_incidence_scan.py then run on it, and pi_charge_scan.py
builds the crossing table.  Run it once per momentum (separate tags).

  python3 charge_scan_gun.py prepare --momentum 10 --tag chargegun_p10_v1 [--per-point 2000]
  python3 strip_incidence_scan.py heed      --tag chargegun_p10_v1 --heed-bin $R/mixed_heed_build_v1/mwpc_heed_native_reference_trace_v1
  python3 strip_incidence_scan.py moments   --tag chargegun_p10_v1
  python3 strip_incidence_scan.py waveforms --tag chargegun_p10_v1 --wave-bin $R/pi_c33_build_v1/k2a_waveforms_central33
  python3 pi_charge_scan.py table --tag chargegun_p10_v1 --samples scan --out NEW_TABLE_DIR
  (repeat with --momentum 4 --tag chargegun_p4_v1)
  fine design: python3 charge_scan_gun.py prepare --design fine --momentum 10 --tag chargegun_fine_p10_v1 --per-point 1000
               (then the same stages; analysis with pi_charge_scan_xscan.py; see run_charge_scan_fine.sh)
  python3 charge_scan_gun.py analyse NEW_TABLE_DIR_P10/crossings.csv=10 NEW_TABLE_DIR_P4/crossings.csv=4 --out NEW_DIR

Points (12 x per-point crossings per momentum):
  entry offset at the incoming gas face d_in = u(v_in) - u_wire = 0, 0.75, 1.45 mm  x  theta_u = -20, 0, +20 deg,
  theta_w = 0  (1.45 mm instead of 1.50 mm keeps the nearest-wire choice at entry unambiguous; the cell edge is 1.50)
  controls: theta_w = +45 and -45 deg at d_in = 0, theta_u = 0
  mirror check: d_in = -0.75 mm, theta_u = +20 deg (the mirror image of d_in = +0.75 mm, theta_u = -20 deg)
All muons enter through the lower (V) gas face, v_in = -3 mm, as in the controlled angle scan.  The position along
the wire is uniform over one cathode strip pitch (1.7 mm) and the patch is moved by whole wire pitches, as in the
controlled angle scan, so that frames are not identical.  Muon charge alternates.
Ids: cg_p{p}_d{d_in in um, signed}_tu{theta_u}_tw{theta_w}_{k}.

analyse: per-point statistics (no folding), fixed-point small multiples for every stage and momentum, the mirror
check, the theta_w = +-45 controls and a momentum comparison.  Inputs are read-only; every output directory is new.
"""
import argparse
import json
import math
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
D_IN = (0.0, 0.75, 1.45)
TU = (-20, 0, 20)
CONTROLS = ((0.0, 0, 45), (0.0, 0, -45))
MIRROR = (-0.75, 20, 0)
SALT = "charge-scan-gun-20261226"
IDRE = re.compile(r"^cg_p(?P<p>[0-9.]+)_d(?P<d>[+-]\d{4})_tu(?P<tu>[+-]\d{2})_tw(?P<tw>[+-]\d{2})_(?P<k>\d{5})$")


# fine design (added 2026-12-26): where the tilted track crosses the wire plane decides the sign of the mean avalanche
# asymmetry; this maps it.  d_in = 0 ... 1.375 mm in 0.125 mm steps x 9 angles at theta_w = 0.  d_in >= 0 with both signs
# of theta_u covers every case: (d, theta_u) and (-d, -theta_u) are mirror images (checked with the main design's mirror point).
D_FINE = tuple(round(0.125 * i, 3) for i in range(12))
TU_FINE = (-30, -20, -10, -5, 0, 5, 10, 20, 30)
DESIGNS = ("main", "fine")


def points(design="main"):
    if design == "fine":
        for d in D_FINE:
            for tu in TU_FINE:
                yield d, tu, 0
        return
    for d in D_IN:
        for tu in TU:
            yield d, tu, 0
    yield from CONTROLS
    yield MIRROR


def ident(p, d, tu, tw, k):
    return f"cg_p{p:g}_d{round(d * 1000):+05d}_tu{tu:+03d}_tw{tw:+03d}_{k:05d}"


# ================================================================================================== prepare
def cmd_prepare(a):
    import primary_lut as PL
    import strip_incidence_scan as SI
    R = a.root.expanduser().resolve()
    out = R / ("strip_incidence_" + a.tag)
    SI.need(not out.exists(), "refusing overwrite " + str(out))
    ld = R / "lut_20261130T190842Z"
    seal = json.loads((R / "fast10k_pilot100_v1/manifest.json").read_text())
    for k, n in (("lut_json_sha256", "lut.json"), ("lut_npz_sha256", "lut.npz")):
        SI.need(PL.sha256(ld / n) == seal[k], "LUT hash")
    V = SI.V_GAS
    rng = PL.rng_for(SALT, f"p{a.momentum:g}") if a.design == "main" else PL.rng_for(SALT, f"p{a.momentum:g}", a.design)
    rows, ev = [], {}
    for d, tu, tw in points(a.design):
        du, dw = V * math.tan(math.radians(tu)), V * math.tan(math.radians(tw))
        for k in range(a.per_point):
            wire = 3.0 * int(rng.integers(20, 40))          # move the patch by whole wire pitches
            wmid = 100.0 + rng.uniform(0.0, 1.7)            # uniform along one strip pitch
            umid = wire + d + du                            # entry at v = -V lies at u = wire + d_in
            row = dict(station=1, u_in_mm=umid - du, u_out_mm=umid + du, v_in_mm=-V, v_out_mm=V,
                       w_in_mm=wmid - dw, w_out_mm=wmid + dw, theta_u_in_deg=float(tu), theta_w_in_deg=float(tw),
                       path_length_mm=math.sqrt((2 * du) ** 2 + (2 * V) ** 2 + (2 * dw) ** 2), edep_eV=0.0)
            SI.add(rows, ev, ident(a.momentum, d, tu, tw, k), row, 13 if k % 2 == 0 else -13, float(a.momentum))
    j = SI.unique_seeds(rows)
    out.mkdir()
    SI.write_sample(out / "scan", j, ev)
    PL.jwrite(out / "plan.json", dict(status="PREPARED", study="PI charge scan, particle gun at fixed points",
                                      momentum_GeV=float(a.momentum), per_point=a.per_point, design=a.design,
                                      points=[dict(d_in_mm=d, theta_u_deg=tu, theta_w_deg=tw) for d, tu, tw in points(a.design)],
                                      crossings=len(j), entry_face="V (v_in = -3 mm)",
                                      seed_collisions_resolved=int((j.seed != pd.DataFrame(rows).seed).sum()),
                                      lut=str(ld), scope="Fast chain with validated LUT2 and frozen central33; one LUT2 "
                                      "draw per crossing; no electronics, noise or threshold."))
    print(f"prepared {len(j)} crossings ({len(list(points(a.design)))} points x {a.per_point}, design {a.design}) at {a.momentum:g} GeV/c in {out}/scan")


# ================================================================================================== analyse
QTY = {
    "primary": [("N0", "primary electrons N$_0$", np.linspace(0, 300, 61), True),
                ("A0", "A$_0$ (birth side)", np.linspace(-1, 1, 41), False)],
    "avalanche": [("Q_aval_fC", "Q$_{aval}$ [fC]", np.linspace(0, 2000, 51), True),
                  ("f_mid", "fraction of Q$_{aval}$ on the nearest wire", np.linspace(0, 1, 41), True),
                  ("A_aval", "A$_{aval}$ (formation side)", np.linspace(-1, 1, 41), False)],
    "cathode_t100": [("Q_U_t100_fC", "Q$_U$, all stored strips, 0–100 ns [fC]", np.linspace(0, 250, 51), True),
                     ("Q_V_t100_fC", "Q$_V$, all stored strips, 0–100 ns [fC]", np.linspace(0, 250, 51), True),
                     ("A_UV_t100", "A$_{UV}$, 0–100 ns", np.linspace(-0.15, 0.15, 61), False)],
    "cathode_t500": [("Q_U_t500_fC", "Q$_U$, all stored strips, 0–500 ns [fC]", np.linspace(0, 400, 51), True),
                     ("Q_V_t500_fC", "Q$_V$, all stored strips, 0–500 ns [fC]", np.linspace(0, 400, 51), True),
                     ("A_UV_t500", "A$_{UV}$, 0–500 ns", np.linspace(-0.15, 0.15, 61), False)],
    "sharing": [("A_LR", "A$_{LR}$ = (Q$_R$ − Q$_L$)/(Q$_R$ + Q$_L$), geometric pair", np.linspace(-1, 1, 41), False)],
}
STATQ = ["N0", "A0", "Q_aval_fC", "f_mid", "A_aval", "Q_U_t100_fC", "Q_V_t100_fC", "A_UV_t100", "Q_U_t500_fC",
         "Q_V_t500_fC", "A_UV_t500", "A_LR"]


def fresh(p):
    p = Path(p).expanduser()
    if p.exists():
        sys.exit(f"refusing to overwrite existing {p}")
    p.mkdir(parents=True)
    return p


def load(spec):
    path, _, lab = spec.partition("=")
    D = pd.read_csv(Path(path).expanduser())
    m = D.id.str.extract(IDRE)
    if m.isna().any().any():
        sys.exit(f"{path}: ids are not charge_scan_gun ids")
    D["p_set"] = m.p.astype(float)
    D["d_set"] = m.d.astype(int) / 1000.0
    D["tu_set"] = m.tu.astype(int)
    D["tw_set"] = m.tw.astype(int)
    D["f_mid"] = np.where(D.k_mid == D.k_L, D.Q_L_fC, D.Q_R_fC) / D.Q_aval_fC
    D["label"] = lab or f"{D.p_set.iloc[0]:g} GeV/c"
    return D


def stats(v):
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    if len(v) < 2:
        return dict(n=len(v))
    p16, p50, p84 = np.percentile(v, [15.87, 50, 84.13])
    return dict(n=int(len(v)), mean=float(v.mean()), sem=float(v.std(ddof=1) / np.sqrt(len(v))), sd=float(v.std(ddof=1)),
                median=float(p50), p16=float(p16), p84=float(p84),
                robust_skew=float((p84 + p16 - 2 * p50) / (p84 - p16)) if p84 > p16 else float("nan"))


def cmd_analyse(a):
    import atlas_style as S
    import matplotlib.pyplot as plt
    from scipy.stats import ks_2samp
    S.style(10.5)
    tabs = [load(s) for s in a.tables]
    out = fresh(a.out)
    rows, res = [], {}
    colr = {-20: S.COL["U"], 0: "black", 20: S.COL["V"]}
    for D in tabs:
        lab = D.label.iloc[0]
        X = D[D.complete]
        res[lab] = dict(crossings=int(len(D)), complete=int(len(X)))
        # ---- per-point statistics, no folding
        for (d, tu, tw), Y in X.groupby(["d_set", "tu_set", "tw_set"]):
            for q in STATQ:
                rows.append(dict(momentum=lab, d_in_mm=d, theta_u_deg=tu, theta_w_deg=tw, quantity=q, **stats(Y[q])))
        # ---- fixed-point small multiples (theta_w = 0, mirror point excluded)
        F = X[(X.tw_set == 0) & (X.d_set >= 0)]
        for stage, cols in QTY.items():
            nc = len(cols)
            fig, axs = plt.subplots(3, nc, figsize=(4.6 * nc + 0.6, 9.6), squeeze=False)
            for i, d in enumerate(D_IN):
                for tu in TU:
                    Y = F[(F.d_set == d) & (F.tu_set == tu)]
                    for j, (q, ql, edges, logy) in enumerate(cols):
                        v = Y[q].replace([np.inf, -np.inf], np.nan).dropna().to_numpy(float)
                        if not len(v):
                            continue
                        ax = axs[i, j]
                        ax.hist(np.clip(v, edges[0], edges[-1] - 1e-9), bins=edges, density=True, histtype="step",
                                color=colr[tu], lw=1.4,
                                label=(f"θ$_u$ = {tu:+d}°: N = {len(v):,}, median {np.median(v):.3g}" if not q.startswith("A")
                                       else f"mean {v.mean():+.3f}, SD {v.std(ddof=1):.3f}"))
                        if logy:
                            ax.set_yscale("log")
                for j, (q, ql, edges, logy) in enumerate(cols):
                    ax = axs[i, j]
                    S.axes(ax, ql if i == 2 else "", "fraction per unit" if j == 0 else "")
                    ax.legend(loc="upper right", fontsize=7.2, frameon=False)
                    if j == 0:
                        ax.text(0.03, 0.06, f"d$_{{in}}$ = {d:.2f} mm", transform=ax.transAxes, fontsize=9)
                    if logy:
                        lo, hi = ax.get_ylim()
                        ax.set_ylim(lo, hi * 30)
                    elif q.startswith("A"):
                        ax.set_ylim(0, ax.get_ylim()[1] * 1.35)
            S.label(axs[0, 0], 0.03, 1.13, [], step=0.07)
            axs[0, -1].text(1.0, 1.04, f"particle gun, μ$^\\pm$ {lab}, θ$_w$ = 0, complete traversals",
                            transform=axs[0, -1].transAxes, ha="right", fontsize=8.5)
            fig.tight_layout()
            S.save(fig, str(out / f"gun_{lab.split()[0]}_{stage}_fixed_points"))
            plt.close(fig)
        # ---- mirror check: (-0.75, +20) against (+0.75, -20)
        mA = X[(X.d_set == -0.75) & (X.tu_set == 20) & (X.tw_set == 0)]
        mB = X[(X.d_set == 0.75) & (X.tu_set == -20) & (X.tw_set == 0)]
        mc = {}
        for q in ("N0", "A0", "Q_aval_fC", "A_aval", "A_UV_t100", "A_UV_t500"):
            if len(mA) and len(mB):
                ks = ks_2samp(mA[q].dropna(), mB[q].dropna())
                mc[q] = dict(mirror=stats(mA[q]), partner=stats(mB[q]), ks_pvalue=float(ks.pvalue))
        if len(mA) and len(mB):   # A_LR swaps sign under the mirror
            ks = ks_2samp(-mA.A_LR.dropna(), mB.A_LR.dropna())
            mc["A_LR (mirror sign-flipped)"] = dict(mirror=stats(-mA.A_LR), partner=stats(mB.A_LR), ks_pvalue=float(ks.pvalue))
        res[lab]["mirror_check"] = mc
        # ---- correlations at every theta_w = 0 point and pooled
        cor = {}
        for key, Y in [("pooled theta_w = 0, d_in >= 0", F)] + [
                (f"d_in {d:.2f} mm, theta_u {tu:+d}", F[(F.d_set == d) & (F.tu_set == tu)]) for d in D_IN for tu in TU]:
            if len(Y) > 10:
                cor[key] = {f"{y}_vs_{x}": float(np.corrcoef(Y[x], Y[y])[0, 1]) for x, y in
                            (("A0", "A_aval"), ("A_aval", "A_UV_t100"), ("A_aval", "A_UV_t500"), ("A0", "A_UV_t100"))}
        res[lab]["correlations"] = cor
    T = pd.DataFrame(rows)
    T.to_csv(out / "gun_point_stats.csv", index=False, float_format="%.6g")
    # ---- momentum comparison: pooled theta_w = 0 points, d_in >= 0
    if len(tabs) > 1:
        comp = [("N0", "primary electrons N$_0$", np.linspace(0, 300, 61), True),
                ("Q_aval_fC", "Q$_{aval}$ [fC]", np.linspace(0, 2000, 51), True),
                ("Q_U_t100_fC", "Q$_U$, 0–100 ns [fC]", np.linspace(0, 250, 51), True),
                ("A0", "A$_0$", np.linspace(-1, 1, 41), False),
                ("A_aval", "A$_{aval}$", np.linspace(-1, 1, 41), False),
                ("A_UV_t100", "A$_{UV}$, 0–100 ns", np.linspace(-0.15, 0.15, 61), False)]
        fig, axs = plt.subplots(2, 3, figsize=(14.5, 8.2))
        mom = {}
        for D, col, ls in zip(tabs, ("black", S.COL["V"], S.COL["U"]), ("-", "--", ":")):
            lab = D.label.iloc[0]
            F = D[D.complete & (D.tw_set == 0) & (D.d_set >= 0)]
            for ax, (q, ql, edges, logy) in zip(axs.flat, comp):
                v = F[q].dropna().to_numpy(float)
                st = stats(v)
                mom.setdefault(q, {})[lab] = st
                ax.hist(np.clip(v, edges[0], edges[-1] - 1e-9), bins=edges, density=True, histtype="step", color=col,
                        ls=ls, lw=1.5, label=f"{lab}: N = {st['n']:,}, " +
                        (f"median {st['median']:.3g}, skew {st['robust_skew']:.2f}" if not q.startswith("A")
                         else f"SD {st['sd']:.3f}"))
                if logy:
                    ax.set_yscale("log")
                S.axes(ax, ql, "fraction per unit")
                ax.legend(loc="upper right", fontsize=8, frameon=False)
        S.label(axs[0, 0], 0.03, 1.12, [], step=0.07)
        axs[0, 2].text(1.0, 1.04, "particle gun, nine θ$_w$ = 0 points pooled", transform=axs[0, 2].transAxes,
                       ha="right", fontsize=8.5)
        fig.tight_layout()
        S.save(fig, str(out / "gun_momentum_comparison"))
        plt.close(fig)
        res["momentum_comparison"] = mom
    (out / "gun_summary.json").write_text(json.dumps(dict(tables=a.tables, results=res), indent=1))
    print(f"wrote {out}")


def cmd_selftest(a):
    """geometry of every point through the chain's own geometry and Heed guard, and the id round trip"""
    import fast10k_prepare as F
    import strip_incidence_scan as SI
    V = SI.V_GAS
    for d, tu, tw in [q for des in DESIGNS for q in points(des)]:
        du, dw = V * math.tan(math.radians(tu)), V * math.tan(math.radians(tw))
        umid = 60.0 + d + du
        row = dict(station=1, u_in_mm=umid - du, u_out_mm=umid + du, v_in_mm=-V, v_out_mm=V, w_in_mm=100.5 - dw,
                   w_out_mm=100.5 + dw, theta_u_in_deg=float(tu), theta_w_in_deg=float(tw),
                   path_length_mm=math.sqrt((2 * du) ** 2 + (2 * V) ** 2 + (2 * dw) ** 2), edep_eV=0.0)
        p0, p1, fr, _ = F.geometry(dict(row, pdg=13, momentum_GeV=10.0))
        assert SI.heed_guard(p0, p1), (d, tu, tw)
        assert abs(p0[0] - d) < 1e-9 and abs(p0[1] + V) < 1e-9, (d, tu, tw, p0)
        assert abs((p1[0] - p0[0]) / (p1[1] - p0[1]) - math.tan(math.radians(tu))) < 1e-9
        for p in (10, 4):
            m = IDRE.match(ident(p, d, tu, tw, 7))
            assert m and float(m["p"]) == p and int(m["d"]) / 1000 == d and int(m["tu"]) == tu and int(m["tw"]) == tw
    assert len(set(points("fine"))) == 108 and len(list(points())) == 12
    print(f"selftest OK: {len(list(points()))} + {len(list(points('fine')))} (fine) points, entry at d_in relative to the wire, slopes and ids round-trip")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="mode", required=True)
    p = sp.add_parser("prepare")
    p.add_argument("--root", type=Path, default=Path.home() / "na6p/primary_lut_2100_runs")
    p.add_argument("--tag", required=True)
    p.add_argument("--momentum", type=float, default=10.0)
    p.add_argument("--per-point", type=int, default=2000)
    p.add_argument("--design", choices=DESIGNS, default="main",
                   help="main: the 12 points of the first run (unchanged); fine: d_in 0-1.375 mm in 0.125 mm steps x theta_u "
                        "-30,-20,-10,-5,0,5,10,20,30 deg (108 points)")
    p = sp.add_parser("analyse")
    p.add_argument("tables", nargs="+", help="crossings.csv from pi_charge_scan.py table, optionally =LABEL (e.g. =10)")
    p.add_argument("--out", required=True)
    sp.add_parser("selftest")
    a = ap.parse_args()
    if a.mode == "analyse":
        a.tables = [t if "=" not in t or "GeV" in t else t + " GeV/c" for t in a.tables]
    dict(prepare=cmd_prepare, analyse=cmd_analyse, selftest=cmd_selftest)[a.mode](a)


if __name__ == "__main__":
    main()
