#!/usr/bin/env python3
"""Independent re-derivation of the corrected Heed delta-electron stopping table (P0d).

Read-only cross-check written separately from heed_raw_stopping.py / heed_effective_stopping.py
(own Berger-Seltzer algebra, own mesh, own analytic integral; numpy only). It
  1. rebuilds the corrected table for I = 15.8*Zbar and for the Geant4 I,
  2. compares the continuous path with the sealed heed_effective_stopping_v1 values,
  3. splits the Heed/OPT0 CSDA ratio into an I part and a mesh/correction/threshold part,
  4. tests the index convention of the low-energy correction,
  5. bounds the bias of Heed's discrete starting-energy stepping (10% / 50 eV loss cap),
  6. adds the molecular-Bragg (ESTAR-like) I as a further reference.
Assumes the same matched material as the prior scripts (no runtime Heed dump). No transport.
"""
import argparse, hashlib, json, math
from pathlib import Path
import numpy as np

ME, RE, NA = 510998.95, 2.8179403262e-13, 6.02214076e23  # eV, cm, 1/mol
ATOMS = {"Ar": (18, 39.948, .7), "C": (6, 12.011, .3), "O": (8, 15.999, .6)}  # Z, A, atoms per mixture molecule


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def stopping(E, I, rho, za):
    """Unrestricted Moller collision stopping (Berger-Seltzer F-), eV/mm, density effect zero."""
    t = np.asarray(E, float) / ME
    g = t + 1
    b2 = 1 - 1 / g**2
    fm = 1 - b2 + (t * t / 8 - (2 * t + 1) * math.log(2)) / g**2
    return 2 * math.pi * RE**2 * ME * NA * rho * za * (np.log(t * t * (t + 2) / (2 * (I / ME) ** 2)) + fm) / b2 / 10


def beta(E):
    g = np.asarray(E, float) / ME + 1
    return np.sqrt(1 - 1 / g**2)


EDGES = 2.0 * (1e5) ** (np.arange(201) / 200)  # 200 geometric intervals, 2 eV .. 200 keV
EC = .5 * (EDGES[1:] + EDGES[:-1])


def corrected(I, rho, za, anchor_shift=-1):
    """Replace the low-energy part by a straight line in beta*S with the most negative slope.

    anchor_shift=-1: anchor one node below the steepest forward segment (prior reconstruction);
    0: anchor at the segment start. Used only to show the convention does not matter."""
    y = stopping(EC, I, rho, za)
    yb = y * beta(EC)
    d = np.diff(yb) / np.diff(EC)
    j = int(np.argmin(d))
    a = j + anchor_shift
    v = y.copy()
    v[:a] = (yb[a] + d[j] * (EC[:a] - EC[a])) / beta(EC[:a])
    if not (v > 0).all():
        raise SystemExit("nonpositive corrected table")
    return v, j


def interp(E, v):
    E = np.asarray(E, float)
    k = np.clip(np.searchsorted(EC, E, side="right") - 1, 0, len(EC) - 2)
    return v[k] + (E - EC[k]) * (v[k + 1] - v[k]) / (EC[k + 1] - EC[k])


def continuous_path(E, v):
    """Exact integral of 1/(linear interpolant) from 0 to E, segment by segment."""
    x = np.r_[0., EC[EC < E], E]
    y0, y1 = interp(x[:-1], v), interp(x[1:], v)
    dx = np.diff(x)
    slope = (y1 - y0) / dx
    flat = np.abs(y1 - y0) <= 1e-12 * y0
    seg = np.where(flat, dx / y0, np.log(np.where(flat, 1, y1 / y0)) / np.where(flat, 1, slope))
    return float(seg.sum())


def discrete_path(E, v, frac=.1, floor=50.):
    """Starting-energy stepping with loss cap max(frac*E, floor), capped at remaining energy."""
    L = 0.
    while E > 0:
        dE = min(max(frac * E, floor), E)
        L += dE / float(interp(E, v))
        E -= dE
    return L


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", type=Path, default=Path.home() / "na6p/primary_lut_2100_runs")
    ap.add_argument("--tag", default="v1")
    a = ap.parse_args()
    R = a.root.resolve()
    g4, eff = R / "electron_stopping_table_v1", R / "heed_effective_stopping_v1"
    out = R / ("independent_heed_stopping_check_" + a.tag)
    if out.exists():
        raise SystemExit("refusing overwrite " + str(out))
    gs = json.loads((g4 / "summary.json").read_text())
    for f, h in gs["outputs"].items():
        if sha(g4 / f) != h:
            raise SystemExit("changed G4 output " + f)
    es = json.loads((eff / "summary.json").read_text())
    for f, h in es["outputs"].items():
        if sha(eff / f) != h:
            raise SystemExit("changed effective-table output " + f)
    import csv
    rows = {float(r["E_eV"]): r for r in csv.DictReader(open(eff / "comparison.csv"))}
    rho = gs["material"]["rho_g_cm3"]
    n = sum(f for _, _, f in ATOMS.values())
    zbar = sum(z * f for z, _, f in ATOMS.values()) / n
    za = zbar / (sum(A * f for _, A, f in ATOMS.values()) / n)
    I_h, I_g, I_m = 15.8 * zbar, gs["material"]["OPT0_I_eV"], gs["material"]["bragg_molecular_I_eV"]
    vh, jh = corrected(I_h, rho, za)
    vg, jg = corrected(I_g, rho, za)
    vm, _ = corrected(I_m, rho, za)
    alt = corrected(I_h, rho, za, anchor_shift=0)[0]
    M = 1e-3 * (.7 * 39.948 + .3 * (12.011 + 2 * 15.999))
    res = []
    for E in (1000., 2000., 3000., 5000., 8000., 10000., 30000., 100000.):
        r = rows[E]
        opt0 = float(r["OPT0_csda_range_mm"])
        ch, cg = continuous_path(E, vh), continuous_path(E, vg)
        dh = discrete_path(E, vh)
        res.append(dict(E_eV=E, path_heedI_mm=ch, prior_heed_integral_mm=float(r["heed_integral_mm"]),
                        rel_diff_vs_prior=ch / float(r["heed_integral_mm"]) - 1,
                        heedI_over_OPT0=ch / opt0, I_part=ch / cg, mesh_correction_threshold_part=cg / opt0,
                        anchor_convention_ratio=continuous_path(E, alt) / ch,
                        discrete_over_continuous_upper=dh / ch, discrete_heedI_over_OPT0_upper=dh / opt0,
                        molecularI_over_G4I=continuous_path(E, vm) / cg))
    out.mkdir()
    with open(out / "decomposition.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res[0]))
        w.writeheader()
        w.writerows(res)
    summ = dict(status="INDEPENDENT_DESK_CHECK_NOT_TRANSPORT",
                inputs={str(p): sha(p) for p in (g4 / "summary.json", eff / "summary.json", eff / "comparison.csv", Path(__file__).resolve())},
                zbar=zbar, za_mol_g=za, I_eV=dict(heed=I_h, g4=I_g, molecular_bragg=I_m),
                correction_index=dict(heed=jh, g4=jg), anchor_eV=float(EC[jh - 1]),
                ideal_gas_rho_check=101325 * M / (8.314462618 * 293.15) * 1e-3 / rho,
                max_abs_rel_diff_vs_prior=max(abs(x["rel_diff_vs_prior"]) for x in res),
                outputs={"decomposition.csv": sha(out / "decomposition.csv")},
                scope="Matched-material reconstruction only. Discrete-path ratio is an upper bound reached when the 10%/50eV loss cap limits every Heed step; elastic step limits reduce it. CSDA path is not projected range or escape probability.")
    (out / "summary.json").write_text(json.dumps(summ, indent=1))
    for x in res:
        print(" ".join(f"{k}={v:.6g}" for k, v in x.items()))
    print("REPORT", out / "summary.json")


if __name__ == "__main__":
    main()
