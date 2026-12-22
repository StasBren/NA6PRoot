#!/usr/bin/env python3
"""Strip capacitance per unit length of the NA60+ MWPC cathode strips from a 2D electrostatic field solve.

Cross-section perpendicular to the strips (the strips run almost along u, the wires along w, so in this cut the
wire grid is a set of conductors running across the strips; it is treated as an equivalent conducting plane).

Geometry from the repository (sim/src/NA6PMWPCChamber.cxx, central33 weighting geometry):
  strips: copper on the gas face of the 0.8 mm FR4 readout board, pitch 1.7 mm; the field model of the response
          uses width = pitch (no gap), so the interstrip gap is NOT known from the repository and is scanned.
  gas side: anode wire grid 3 mm from the strips (pitch 3 mm, 30 um wires), opposite cathode 6 mm away.
  back side: 0.8 mm FR4, 6 mm honeycomb, 0.15 mm FR4 skin, no copper in the Geant4 model.
Every strip other than the one being measured is held at 0 V (front-end inputs are virtual grounds), so the
"total" capacitance is the load seen by one VMM input: C_total = C_to_planes + sum_k C_interstrip(k).

Scanned, because the repository does not fix them: interstrip gap; how the wire grid looks to the strip (solid plane
at 3 mm = upper bound, equivalent plane of a thin-wire grid = estimate, absent = lower bound); a hypothetical ground
plane on the back of the readout board (not in the Geant4 model); permittivities. Routing, connector and front-end
input capacitance are not computed here (no layout exists in the repository); they are added as stated ranges.
"""
import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

EPS0 = 8.8541878128e-12  # F/m
PITCH = 1.7              # mm
GAS_GAP_HALF = 3.0       # mm, strip plane to wire plane
GAS_GAP_FULL = 6.0       # mm, strip plane to opposite cathode
WIRE_PITCH, WIRE_R = 3.0, 0.015  # mm
FR4_T, HONEY_T, SKIN_T = 0.8, 6.0, 0.15


def grid_equivalent_offset(s=WIRE_PITCH, a=WIRE_R):
    """Distance behind a thin-wire grid (pitch s, radius a) of the conducting plane with the same far field:
    d = s/(2 pi) ln(s/(2 pi a))  [standard grid-capacitance result]."""
    return s / (2 * math.pi) * math.log(s / (2 * math.pi * a))


def graded(a, b, h0, h1):
    """Node coordinates from a to b, spacing growing geometrically from h0 (at a) to at most h1."""
    x = [a]
    h = h0
    while x[-1] + h < b - 1e-12:
        x.append(x[-1] + h)
        h = min(h * 1.25, h1)
    if b - x[-1] < 0.3 * h and len(x) > 1:
        x[-1] = b
    else:
        x.append(b)
    return np.array(x)


def axis_w(nstrip, gap, fine):
    """Nodes across nstrip periods centred on strip 0; fine spacing at every strip edge."""
    half = nstrip // 2
    edges = []
    for k in range(-half, half + 1):
        c = k * PITCH
        edges += [c - PITCH / 2 + gap / 2, c + PITCH / 2 - gap / 2]
    pts = set()
    lo, hi = -half * PITCH - PITCH / 2, half * PITCH + PITCH / 2
    seg = sorted([lo] + edges + [hi])
    out = [lo]
    for a, b in zip(seg[:-1], seg[1:]):
        if b - a < 1e-9:
            continue
        m = 0.5 * (a + b)
        left = graded(a, m, fine, 0.08)
        right = b - graded(0, b - m, fine, 0.08)[::-1]
        out += list(left[1:]) + list(right[1:])
    x = np.unique(np.round(np.array(out), 9))
    return x, edges


def axis_z(z_top, z_bot, fine):
    up = graded(0.0, z_top, fine, 0.25)
    down = -graded(0.0, -z_bot, fine, 0.25)
    return np.unique(np.concatenate([down[::-1], up]))


def solve(gap=0.2, wire="equivalent", back_ground=False, eps_fr4=4.4, eps_honey=1.05, nstrip=15, fine=0.01,
          far_mm=60.0):
    """Capacitance per metre (pF/m) of strip 0: total and to each neighbour, plus to the planes."""
    import scipy.sparse as sp
    import scipy.sparse.linalg as spl
    if wire == "solid":
        z_top = GAS_GAP_HALF
    elif wire == "equivalent":
        z_top = GAS_GAP_HALF + grid_equivalent_offset()
    elif wire == "none":
        z_top = GAS_GAP_FULL
    else:
        raise ValueError(wire)
    # a top boundary beyond the wire plane would be the opposite cathode: the grounded plane at z_top stands for
    # whichever is nearer (the wire grid shields the opposite cathode almost completely)
    z_bot = -FR4_T if back_ground else -(FR4_T + HONEY_T + SKIN_T + far_mm)
    x, edges = axis_w(nstrip, gap, fine)
    z = axis_z(z_top, z_bot, fine)
    nx, nz = len(x), len(z)
    dx, dz = np.diff(x), np.diff(z)
    zc = 0.5 * (z[1:] + z[:-1])
    eps_cell = np.ones(nz - 1)                       # by row of cells (layers are horizontal)
    eps_cell[(zc < 0) & (zc > -FR4_T)] = eps_fr4
    eps_cell[(zc < -FR4_T) & (zc > -(FR4_T + HONEY_T))] = eps_honey
    eps_cell[(zc < -(FR4_T + HONEY_T)) & (zc > -(FR4_T + HONEY_T + SKIN_T))] = eps_fr4
    idx = np.arange(nx * nz).reshape(nz, nx)
    ea, eb, ec = [], [], []
    # horizontal edges (i,j)-(i+1,j): faces bounded by the half cells above and below
    wz = np.zeros(nz)
    wz[1:] += eps_cell * dz / 2
    wz[:-1] += eps_cell * dz / 2
    ea.append(idx[:, :-1].ravel()); eb.append(idx[:, 1:].ravel()); ec.append((wz[:, None] / dx[None, :]).ravel())
    # vertical edges (i,j)-(i,j+1): one dielectric (cell row j), face width = half cells left and right
    wx = np.zeros(nx)
    wx[:-1] += dx / 2
    wx[1:] += dx / 2
    ea.append(idx[:-1, :].ravel()); eb.append(idx[1:, :].ravel()); ec.append(((eps_cell / dz)[:, None] * wx[None, :]).ravel())
    ea, eb, ec = np.concatenate(ea), np.concatenate(eb), np.concatenate(ec)
    rows = np.concatenate([ea, eb, ea, eb])
    cols = np.concatenate([ea, eb, eb, ea])
    vals = np.concatenate([ec, ec, -ec, -ec])
    A = sp.csr_matrix((vals, (rows, cols)), shape=(nx * nz, nx * nz))
    # conductors: strips on row z = 0; ground planes at the top (and bottom) rows
    j0 = int(np.argmin(np.abs(z)))
    half = nstrip // 2
    strip_of = np.full(nx, -999)
    for k in range(-half, half + 1):
        lo, hi = k * PITCH - PITCH / 2 + gap / 2, k * PITCH + PITCH / 2 - gap / 2
        strip_of[(x >= lo - 1e-9) & (x <= hi + 1e-9)] = k
    phi = np.full(nx * nz, np.nan)
    fixed = np.zeros(nx * nz, bool)
    for k in range(nx):
        if strip_of[k] != -999:
            fixed[idx[j0, k]] = True
            phi[idx[j0, k]] = 1.0 if strip_of[k] == 0 else 0.0
    fixed[idx[-1, :]] = True
    phi[idx[-1, :]] = 0.0
    fixed[idx[0, :]] = True
    phi[idx[0, :]] = 0.0
    free = ~fixed
    Aff = A[free][:, free]
    rhs = -A[free][:, fixed] @ phi[fixed]
    phi[free] = spl.spsolve(Aff.tocsc(), rhs)
    q = A @ phi                                       # charge per node (eps0 * V * mm/mm -> per unit length)
    out = {}
    for k in range(-half, half + 1):
        nodes = idx[j0, strip_of == k]
        out[k] = float(q[nodes].sum()) * EPS0 * 1e12  # pF/m (2D: charge per metre per volt)
    top = float(q[idx[-1, :]].sum()) * EPS0 * 1e12
    bot = float(q[idx[0, :]].sum()) * EPS0 * 1e12
    total = out[0]
    return dict(gap_mm=gap, wire=wire, back_ground=back_ground, eps_fr4=eps_fr4, eps_honey=eps_honey,
                nstrip=nstrip, fine_mm=fine, nodes=nx * nz, C_total_pF_per_m=total,
                C_nn_pF_per_m=-(out[1] + out[-1]) / 2, C_nnn_pF_per_m=-(out[2] + out[-2]) / 2,
                C_all_strips_pF_per_m=-sum(v for kk, v in out.items() if kk != 0),
                C_top_plane_pF_per_m=-top, C_bottom_pF_per_m=-bot,
                charge_balance=float(sum(out.values()) + top + bot) / total)


def parallel_plate_check():
    """Unit test of the solver: gap -> 0 strips form a plane; C between it and a plane at distance d in vacuum is
    eps0 / d per unit area, i.e. eps0 * pitch / d per metre of one strip (fringing vanishes when all neighbours are
    at the same potential: emulate by comparing the sum over all strips of the charge with the plate formula)."""
    r = solve(gap=0.02, wire="solid", back_ground=True, eps_fr4=1.0, eps_honey=1.0, nstrip=15, fine=0.01)
    # the strip-0 charge to the planes (total minus interstrip) for a plate pair (d = 3 mm above, 0.8 mm below)
    to_planes = r["C_total_pF_per_m"] - r["C_all_strips_pF_per_m"]
    expect = EPS0 * 1e12 * PITCH * (1 / GAS_GAP_HALF + 1 / FR4_T)
    return to_planes, expect


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("out", help="output json (refuses to overwrite)")
    ap.add_argument("--quick", action="store_true", help="coarser mesh, fewer cases (tests)")
    a = ap.parse_args()
    out = Path(a.out).expanduser()
    if out.exists():
        sys.exit(f"STOP: {out} exists")
    fine = 0.02 if a.quick else 0.01
    pp, pe = parallel_plate_check()
    rows = []
    gaps = (0.2,) if a.quick else (0.1, 0.2, 0.3, 0.5)
    for gap in gaps:
        for wire in ("solid", "equivalent", "none"):
            for bg in (False, True):
                r = solve(gap=gap, wire=wire, back_ground=bg, fine=fine)
                rows.append(r)
                print(f"gap {gap:.2f} mm  wire {wire:10s} back ground {str(bg):5s}  C_total {r['C_total_pF_per_m']:7.1f} pF/m"
                      f"  C_nn {r['C_nn_pF_per_m']:6.1f}  C_planes {r['C_total_pF_per_m'] - r['C_all_strips_pF_per_m']:6.1f}",
                      file=sys.stderr)
    conv = None
    if not a.quick:
        c1 = solve(gap=0.2, wire="equivalent", fine=0.01)["C_total_pF_per_m"]
        c2 = solve(gap=0.2, wire="equivalent", fine=0.005)["C_total_pF_per_m"]
        c3 = solve(gap=0.2, wire="equivalent", fine=0.01, nstrip=25)["C_total_pF_per_m"]
        c4 = solve(gap=0.2, wire="equivalent", fine=0.01, far_mm=120)["C_total_pF_per_m"]
        e1 = solve(gap=0.2, wire="equivalent", fine=0.01, eps_fr4=4.0)["C_total_pF_per_m"]
        e2 = solve(gap=0.2, wire="equivalent", fine=0.01, eps_fr4=4.8)["C_total_pF_per_m"]
        conv = dict(fine_0p01=c1, fine_0p005=c2, nstrip25=c3, far120=c4, eps_fr4_4p0=e1, eps_fr4_4p8=e2)
    lengths = {"chamber gas length 51.2 cm (bodyX 53.2 - 2 x 1 cm frame)": 0.512,
               "chamber gas length 66.56 cm (bodyY 68.56 - 2 x 1 cm frame)": 0.6656,
               "narrow MS0 gas 30.72 cm": 0.3072}
    doc = dict(tool="strip_capacitance.py", geometry=dict(pitch_mm=PITCH, strip_to_wires_mm=GAS_GAP_HALF,
               strip_to_opposite_cathode_mm=GAS_GAP_FULL, wire_pitch_mm=WIRE_PITCH, wire_radius_mm=WIRE_R,
               grid_equivalent_offset_mm=grid_equivalent_offset(), fr4_mm=FR4_T, honeycomb_mm=HONEY_T, skin_mm=SKIN_T,
               source="sim/src/NA6PMWPCChamber.cxx constants; central33 geometry (3+3 mm gap, 3 mm wire pitch)"),
               solver_check=dict(plate_formula_pF_per_m=pe, solver_pF_per_m=pp, rel_diff=pp / pe - 1),
               convergence=conv, cases=rows, strip_lengths_m=lengths,
               note="strip length = chamber dimension along the strips / cos(5.7 deg); which body dimension the strips "
                    "run along is not fixed in the repository, so both are given. Stereo strips that leave through a "
                    "long side are shorter. Routing, connector, protection network and VMM input are not included.")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(doc, indent=1))
    print(f"plate check: solver {pp:.2f} pF/m, formula {pe:.2f} pF/m ({100 * (pp / pe - 1):+.2f} %)", file=sys.stderr)
    if conv:
        print("convergence:", json.dumps({k: round(v, 2) for k, v in conv.items()}), file=sys.stderr)


if __name__ == "__main__":
    main()
