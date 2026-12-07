#!/usr/bin/env python3
"""Read-only numbers for the PI's presentation questions (2026-12-07). No Geant4, Heed, Garfield++, LUT2 or K2A run:
every subcommand reads existing, completed outputs and writes CSV/JSON into a NEW directory (refuses overwrite).
pi_questions_root.C draws the figures (and the Landau fits) from these files.

  strips   strip charge vs incidence: the 977 archived microscopic muons, central33 K2A waveforms (pi_c33_977_vN/run),
           geometry from the extract (event.json, frame.json). Per muon and plane U/V at 100, 500, 7000 ns: total,
           lead-strip fraction, charge-weighted centroid and RMS width (strips), residual to the track's strip
           coordinate; versus |theta_w| (along the wires, spreads charge over strips), theta_u (across the wires) and
           the track's distance to the nearest anode at mid-gap. Also the strip-charge profile around the track, and
           the per-plane parallax (residual versus the signed slope dw/dv: each cathode sees the nearer half-track).
           Also reads strip_incidence_scan.py samples (STRIP_INCIDENCE/{native,scan}/{run,extract}).
  wvalue   effective W of direct Heed = sum of cluster energy transfers / sum of conduction electrons, per source and
           particle species, from existing Heed cluster tables (energy_transfer_eV, n_original).
  dedx     Geant4 energy deposit per mm versus beta*gamma, per species, from the 147-collision native bank
           (mixed_crossings_100000_v1/crossings.csv): how Geant4 treats hadrons, muons and electrons.
  hits     chamber crossings per muon per station, and stations per muon, from the 120 manifest-verified 2M-parent
           exports (signal J/psi, phi, omega) and the 147-collision native bank.
  timing   measured Geant4 wall times (completed.json of every 2M chunk, the 147-event bank) and fast-chain times
           (central33 run), with explicit extrapolations to 1e7 events.

  python3 pi_questions.py strips --run R/pi_c33_977_v1/run --extract R/extract_20261129T205739Z/events --out NEW
  python3 pi_questions.py wvalue --root R --out NEW
  python3 pi_questions.py dedx --bank R/mixed_crossings_100000_v1/crossings.csv --out NEW
  python3 pi_questions.py hits --export-root EXPORTS --bank R/mixed_crossings_100000_v1/crossings.csv --out NEW
  python3 pi_questions.py timing --campaign CAMPAIGN --bank-dir R/mixed_crossings_100000_v1 --run R/pi_c33_977_v1/run --out NEW
"""
import argparse
import csv
import importlib.util
import json
import math
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent


def load(name, file):
    spec = importlib.util.spec_from_file_location(name, HERE / file)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def die(msg):
    sys.exit(f"PI-QUESTIONS FAILED: {msg}")


def fresh(p):
    p = Path(p).expanduser().resolve()
    if p.exists():
        die(f"{p} exists (refusing overwrite)")
    p.mkdir(parents=True)
    return p


def jwrite(p, obj):
    Path(p).write_text(json.dumps(obj, indent=1, default=lambda x: x.item() if hasattr(x, "item") else str(x)) + "\n")


def binned_rms(df, x, y, edges, series, figure, rows):
    """Per bin RMS of y about its mean (stored in 'mean'), with its approximate standard error RMS/sqrt(2n)."""
    k = np.digitize(df[x].to_numpy(), edges) - 1
    for i in range(len(edges) - 1):
        v = df[y].to_numpy()[(k == i) & np.isfinite(df[y].to_numpy())]
        if len(v) < 5:
            continue
        r = float(v.std())
        rows.append(dict(figure=figure, series=series, x_lo=edges[i], x_hi=edges[i + 1],
                         x_mean=float(df[x].to_numpy()[k == i].mean()), n=len(v), mean=r, rms=np.nan,
                         sem=r / math.sqrt(2 * len(v))))


def binned(df, x, y, edges, series, figure, rows):
    """Profile of y in bins of x: mean, RMS, standard error of the mean, n (means/RMS only)."""
    k = np.digitize(df[x].to_numpy(), edges) - 1
    for i in range(len(edges) - 1):
        v = df[y].to_numpy()[(k == i) & np.isfinite(df[y].to_numpy())]
        if len(v) == 0:
            continue
        rows.append(dict(figure=figure, series=series, x_lo=edges[i], x_hi=edges[i + 1],
                         x_mean=float(df[x].to_numpy()[k == i].mean()), n=len(v), mean=float(v.mean()),
                         rms=float(v.std()), sem=float(v.std() / math.sqrt(len(v))) if len(v) > 1 else 0.0))


# --------------------------------------------------------------------------------------------------------- strips
TIMES = (100, 500, 7000)


def fold_deg(t):
    """Inclination relative to the chamber normal: event.json angles of tracks crossing the gap from +v to -v are near
    +-180 deg; fold them to (-90, 90] keeping the sign of the transverse direction."""
    t = float(t)
    return t - math.copysign(180.0, t) if abs(t) > 90.0 else t


def cmd_strips(a):
    MC = load("mip_chain_c33", "mip_chain_c33.py")
    run = MC.Run(a.run)
    acc = run.accepted()
    ext = Path(a.extract)
    rows, prof = [], []
    for _, r in acc.iterrows():
        ev = json.loads((ext / f"{r.id}.event.json").read_text())
        fr = json.loads((ext / f"{r.id}.frame.json").read_text())
        tan, pitch, ps = fr["stereo_tan"], fr["strip_pitch_mm"], fr["patch_shift_cm"]
        u_mid = 0.5 * (ev["u_in_mm"] + ev["u_out_mm"])
        w_mid = 0.5 * (ev["w_in_mm"] + ev["w_out_mm"])
        u_rel = u_mid - 10.0 * ps                      # relative to the patch-centre anode
        d_anode = u_rel - 3.0 * round(u_rel / 3.0)    # signed distance to the nearest anode at mid-gap (wire pitch 3 mm)
        # strip coordinate (label units; strip m is centred at m) of the track at mid-gap, same stereo convention as
        # primary_lut.moments_rows: U measures w - tan*u, V measures w + tan*u
        x = {"U": (w_mid - tan * u_mid) / pitch, "V": (w_mid + tan * u_mid) / pitch}
        tu, tw = fold_deg(ev["theta_u_deg"]), fold_deg(ev["theta_w_deg"])
        # track slopes per mm of v (gap direction); sign fixed by geometry, not by the folded angle convention
        # (older extracts carry no v_in/v_out: fall back to the folded angles, theta = atan(d./dv) by construction)
        if "v_in_mm" in ev and "v_out_mm" in ev and abs(ev["v_out_mm"] - ev["v_in_mm"]) > 1e-9:
            dv = ev["v_out_mm"] - ev["v_in_mm"]
            dw_dv, du_dv, slope_src = (ev["w_out_mm"] - ev["w_in_mm"]) / dv, (ev["u_out_mm"] - ev["u_in_mm"]) / dv, "endpoints"
        else:
            dw_dv, du_dv, slope_src = math.tan(math.radians(tw)), math.tan(math.radians(tu)), "folded_angles"
        base = dict(event=r.id, station=ev.get("station"), momentum_GeV=ev["momentum_GeV"],
                    path_mm=ev["path_length_mm"], theta_u_raw_deg=ev["theta_u_deg"], theta_w_raw_deg=ev["theta_w_deg"],
                    theta_u_deg=tu, theta_w_deg=tw, abs_theta_w_deg=abs(tw), abs_theta_u_deg=abs(tu),
                    u_rel_mm=u_rel, d_anode_mm=d_anode, abs_d_anode_mm=abs(d_anode),
                    u_span_mm=abs(ev["u_out_mm"] - ev["u_in_mm"]), w_span_mm=abs(ev["w_out_mm"] - ev["w_in_mm"]),
                    dw_dv=dw_dv, du_dv=du_dv, slope_source=slope_src, theta_w_signed_deg=math.degrees(math.atan(dw_dv)) if dw_dv == dw_dv else np.nan,
                    # strip-coordinate change per mm of v (strips/mm): a plane whose centroid follows the track at height
                    # v_eff shows residual = v_eff * g (parallax; U on the upper cathode v=+3 mm, V on the lower)
                    g_U=(dw_dv - tan * du_dv) / pitch, g_V=(dw_dv + tan * du_dv) / pitch,
                    ion_charge_fC=float(r.charge_fC), n_primaries=int(r.n_primaries) if r.n_primaries == r.n_primaries else -1)
        w = run.waves(r)
        dt = float(r.dt_ns)
        for p in "UV":
            labels, ion, ele = w[p]
            base[f"x_track_{p}"] = x[p]
            base[f"frac_track_{p}"] = x[p] - math.floor(x[p] + 0.5)   # track position inside its strip, -0.5..0.5
            for T in TIMES:
                nb = int(math.floor(T / dt + 1e-9))
                q = (ion[:, :nb] + ele[:, :nb]).sum(axis=1) * dt
                tot = float(q.sum())
                qp = np.clip(q, 0, None)
                cen = float((labels * qp).sum() / qp.sum()) if qp.sum() > 0 else np.nan
                width = float(math.sqrt(max(((labels - cen) ** 2 * qp).sum() / qp.sum(), 0.0))) if qp.sum() > 0 else np.nan
                lead = int(np.argmax(q))
                base[f"Q_{p}_t{T}"] = tot
                base[f"frac_{p}_t{T}"] = tot / float(r.charge_fC) if r.charge_fC > 0 else np.nan
                base[f"lead_frac_{p}_t{T}"] = float(q[lead] / tot) if tot > 0 else np.nan
                base[f"centroid_{p}_t{T}"] = cen
                base[f"width_{p}_t{T}"] = width
                base[f"residual_{p}_t{T}"] = cen - x[p]
                base[f"nstrips5_{p}_t{T}"] = int((q > 0.05 * tot).sum()) if tot > 0 else 0
                base[f"neg_frac_{p}_t{T}"] = float(-np.clip(q, None, 0).sum() / tot) if tot > 0 else np.nan
                if T == 100 and tot > 0:
                    for s, qq in zip(labels, q):
                        prof.append(dict(event=r.id, plane=p, offset=float(s - x[p]), frac=float(qq / tot)))
        for T in TIMES:
            qu, qv = base[f"Q_U_t{T}"], base[f"Q_V_t{T}"]
            base[f"asym_UV_t{T}"] = (qu - qv) / (qu + qv) if qu + qv > 0 else np.nan
        rows.append(base)
    D = pd.DataFrame(rows)
    P = pd.DataFrame(prof).merge(D[["event", "abs_theta_w_deg", "abs_d_anode_mm", "theta_u_deg"]], on="event")
    out = fresh(a.out)
    D.to_csv(out / "strips_per_muon.csv", index=False)
    P.to_csv(out / "strip_profile_t100.csv", index=False)
    # binning (folded angles, degrees; positions mm); defaults for the 977-muon sample, overridable for larger samples
    figs = []
    tw = np.array([float(x) for x in a.theta_w_edges.split(",")])
    tu = np.array([float(x) for x in a.theta_u_edges.split(",")])
    wedges = np.array([float(x) for x in a.width_edges.split(",")])
    dedges = np.linspace(-1.5, 1.5, a.d_bins + 1)
    off_edges = np.arange(-6.25, 6.26, 0.5)
    for p in a.profile_planes:
        for i in range(len(tu) - 1):
            sub = P[(P.plane == p) & (P.theta_u_deg >= tu[i]) & (P.theta_u_deg < tu[i + 1])]
            binned(sub, "offset", "frac", off_edges, f"{p}: theta_u {tu[i]:.0f}-{tu[i + 1]:.0f} deg", "profile_vs_theta_u", figs)
    for p in "UV":
        for T in (100, 7000):
            binned_rms(D, "abs_theta_w_deg", f"residual_{p}_t{T}", wedges, f"{p} {T} ns", "resolution_vs_theta_w", figs)
            binned_rms(D, "theta_u_deg", f"residual_{p}_t{T}", tu, f"{p} {T} ns", "resolution_vs_theta_u", figs)
            binned(D, "abs_theta_w_deg", f"nstrips5_{p}_t{T}", wedges, f"{p} {T} ns", "nstrips_vs_theta_w", figs)
            binned(D, "abs_theta_w_deg", f"lead_frac_{p}_t{T}", wedges, f"{p} {T} ns", "lead_vs_theta_w", figs)
            binned(D, "theta_u_deg", f"width_{p}_t{T}", tu, f"{p} {T} ns", "width_vs_theta_u", figs)
    for p in a.profile_planes:
        for i in range(len(tw) - 1):
            sub = P[(P.plane == p) & (P.abs_theta_w_deg >= tw[i]) & (P.abs_theta_w_deg < tw[i + 1])]
            binned(sub, "offset", "frac", off_edges, f"{p}: |theta_w| {tw[i]:.1f}-{tw[i + 1]:.1f} deg", "profile_vs_theta_w", figs)
        for i, (lo, hi) in enumerate(((0, .5), (.5, 1.), (1., 1.5000001))):
            sub = P[(P.plane == p) & (P.abs_d_anode_mm >= lo) & (P.abs_d_anode_mm < hi)]
            binned(sub, "offset", "frac", off_edges, f"{p}: |d| {lo:.1f}-{min(hi, 1.5):.1f} mm", "profile_vs_anode", figs)
    for p in "UV":
        for T in TIMES:
            binned(D, "abs_theta_w_deg", f"width_{p}_t{T}", wedges, f"{p} {T} ns", "width_vs_theta_w", figs)
            binned(D, "d_anode_mm", f"frac_{p}_t{T}", dedges, f"{p} {T} ns", "fraction_vs_anode", figs)
            binned(D, "theta_u_deg", f"frac_{p}_t{T}", tu, f"{p} {T} ns", "fraction_vs_theta_u", figs)
            binned(D, "d_anode_mm", f"Q_{p}_t{T}", dedges, f"{p} {T} ns", "charge_vs_anode", figs)
            binned(D, "theta_u_deg", f"Q_{p}_t{T}", tu, f"{p} {T} ns", "charge_vs_theta_u", figs)
            binned(D, "d_anode_mm", f"residual_{p}_t{T}", dedges, f"{p} {T} ns", "residual_vs_anode", figs)
        binned(D, "frac_track_" + p, f"lead_frac_{p}_t100", np.linspace(-.5, .5, 11), f"{p} 100 ns", "lead_vs_strip_phase", figs)
    # parallax: residual = v_eff * g per plane and time (least squares through the origin); v_eff in mm from mid-gap
    sw = np.array([float(x) for x in a.signed_w_edges.split(",")])
    parallax = {}
    for p in "UV":
        for T in TIMES:
            r, g = D[f"residual_{p}_t{T}"].to_numpy(float), D[f"g_{p}"].to_numpy(float)
            ok = np.isfinite(r) & np.isfinite(g)
            veff = float((r[ok] * g[ok]).sum() / (g[ok] ** 2).sum()) if (g[ok] ** 2).sum() > 0 else float("nan")
            res = r - g * veff
            se = float(math.sqrt(((res[ok]) ** 2).sum() / max(ok.sum() - 1, 1) / (g[ok] ** 2).sum())) if (g[ok] ** 2).sum() > 0 else float("nan")
            D[f"residual_corr_{p}_t{T}"] = res
            # RMS about zero (a residual should be zero-mean), before and after the correction
            parallax[f"{p}_t{T}"] = dict(v_eff_mm=veff, v_eff_err_mm=se, rms0_before=float(np.sqrt(np.mean(r[ok] ** 2))),
                                         rms0_after=float(np.sqrt(np.mean(res[ok] ** 2))), mean_after=float(res[ok].mean()),
                                         n=int(ok.sum()))
            binned(D, "theta_w_signed_deg", f"residual_{p}_t{T}", sw, f"{p} {T} ns", "residual_vs_theta_w_signed", figs)
        for T in (100, 7000):
            binned_rms(D, "abs_theta_w_deg", f"residual_corr_{p}_t{T}", wedges, f"{p} {T} ns", "resolution_corr_vs_theta_w", figs)
    for T in TIMES:
        binned(D, "d_anode_mm", f"asym_UV_t{T}", dedges, f"{T} ns", "asym_vs_anode", figs)
        binned(D, "theta_u_deg", f"asym_UV_t{T}", tu, f"{T} ns", "asym_vs_theta_u", figs)
    pd.DataFrame(figs).to_csv(out / "profiles.csv", index=False)
    D.to_csv(out / "strips_per_muon.csv", index=False)          # again, now with the parallax-corrected residuals
    # K2A-blocked crossings per angle bin (they are excluded above): needed to read the large-angle bins honestly
    cen = []
    for _, r in run.ev.iterrows():
        ev = json.loads((ext / f"{r.id}.event.json").read_text())
        cen.append(dict(abs_theta_w_deg=abs(fold_deg(ev["theta_w_deg"])), theta_u_deg=fold_deg(ev["theta_u_deg"]),
                        accepted=bool(r.k2a_usable), status=r.k2a_status))
    C = pd.DataFrame(cen)
    C["tw_bin"] = pd.cut(C.abs_theta_w_deg, wedges, right=False)
    C["tu_bin"] = pd.cut(C.theta_u_deg, tu, right=False)
    C.groupby(["tw_bin", "tu_bin"], observed=True).accepted.agg(["size", "sum"]).rename(
        columns={"size": "crossings", "sum": "accepted"}).reset_index().astype(str).to_csv(out / "k2a_census_by_angle.csv", index=False)
    blocked_status = C[~C.accepted].status.value_counts().to_dict()
    summ = dict(muons=len(D), accepted_of=len(run.ev), blocked_status=blocked_status, theta_w_bins_deg=tw.tolist(), theta_u_bins_deg=tu.tolist(),
                muons_per_theta_w_bin=np.histogram(D.abs_theta_w_deg, tw)[0].tolist(),
                muons_per_theta_u_bin=np.histogram(D.theta_u_deg, tu)[0].tolist(),
                folded_angles=int(((D.theta_u_raw_deg.abs() > 90) | (D.theta_w_raw_deg.abs() > 90)).sum()),
                residual_mean_strips={f"{p}_t{T}": float(D[f"residual_{p}_t{T}"].mean()) for p in "UV" for T in TIMES},
                residual_rms_strips={f"{p}_t{T}": float(D[f"residual_{p}_t{T}"].std()) for p in "UV" for T in TIMES},
                parallax=parallax, slope_source=D.slope_source.value_counts().to_dict(),
                note="Only K2A-accepted muons (blocked ones are the high-charge tail, see PI document). Charges include "
                     "the prompt-electron part. Strip coordinate of the track at mid-gap from the extract geometry. Each cathode "
                     "plane weights the half of the track nearer to it (ions drift towards it), so an inclined track gives "
                     "residual = v_eff * g (parallax; see 'parallax', g = strip shift per mm of v). A residual left after "
                     "that, or a non-zero mean at zero slope, would be a convention offset. Angles folded to (-90, 90] relative to the "
                     "chamber normal; fraction = plane charge / avalanche ion charge.")
    jwrite(out / "summary.json", summ)
    print(json.dumps(summ, indent=1))


# --------------------------------------------------------------------------------------------------------- wvalue
def cmd_wvalue(a):
    R = Path(a.root).expanduser().resolve()
    srcs = [("hadron_native_holdout", R / "muon_ionization_calibration_hadron_native_v1", "hadron_"),
            ("muon_joint_holdout", R / "muon_ionization_calibration_joint_v1", "joint_"),
            ("mixed_microscopic_panel", R / "mixed_microscopic_panel_v1", "")]
    rows = []
    for name, d, prefix in srcs:
        cl = d / ("heed_reference" if name.startswith("mixed") else "heed") / "clusters.csv"
        panel = d / "panel.csv"
        if not cl.is_file() or not panel.is_file():
            print("skip", name, "(missing", cl if not cl.is_file() else panel, ")")
            continue
        pan = pd.read_csv(panel, usecols=lambda c: c in ("panel_id", "pdg", "bg")).set_index("panel_id")
        acc = {}
        for ch in pd.read_csv(cl, usecols=["id", "n_original", "energy_transfer_eV"], chunksize=2_000_000):
            pid = ch.id.str.slice(len(prefix)).str.rsplit("_r", n=1).str[0]
            ch = ch.assign(pdg=pid.map(pan.pdg).fillna(0).astype(int).abs())
            for g, x in ch.groupby("pdg"):
                s = acc.setdefault(g, [0, 0.0, 0, 0, 0.0])
                s[0] += len(x); s[1] += float(x.energy_transfer_eV.sum()); s[2] += int(x.n_original.sum())
                one = x[x.n_original == 1]
                s[3] += len(one); s[4] += float(one.energy_transfer_eV.sum())
        for g, (n, e, ne, n1, e1) in sorted(acc.items()):
            rows.append(dict(source=name, abs_pdg=g, clusters=n, electrons=ne, energy_eV=e,
                             W_eff_eV=e / ne if ne else np.nan, mean_electrons_per_cluster=ne / n if n else np.nan,
                             single_electron_clusters=n1, mean_energy_single_eV=e1 / n1 if n1 else np.nan))
    out = fresh(a.out)
    pd.DataFrame(rows).to_csv(out / "w_value.csv", index=False)
    print(pd.DataFrame(rows).to_string(index=False))
    jwrite(out / "summary.json", dict(rows=rows, note="W_eff = total Heed energy transfer / total conduction electrons "
                                      "(n_original, before gas/wire cuts). Compare with MediumMagboltz GetW() printed by "
                                      "garfield_w_check.C."))


# ----------------------------------------------------------------------------------------------------------- dedx
MASS = {11: 0.000510999, 13: 0.1056584, 211: 0.1395704, 321: 0.493677, 2212: 0.9382721}
NAME = {11: "e", 13: "mu", 211: "pi", 321: "K", 2212: "p"}


def cmd_dedx(a):
    X = pd.read_csv(a.bank, usecols=["pdg", "px_in_GeV", "py_in_GeV", "pz_in_GeV", "path_length_mm", "edep_eV"])
    X["apdg"] = X.pdg.abs()
    X = X[X.apdg.isin(MASS) & (X.path_length_mm > 0.5)].copy()
    p = np.sqrt(X.px_in_GeV ** 2 + X.py_in_GeV ** 2 + X.pz_in_GeV ** 2)
    X["log10_bg"] = np.log10(p / X.apdg.map(MASS))
    X["dedx_keV_mm"] = X.edep_eV / 1000.0 / X.path_length_mm
    rows, tab = [], []
    edges = np.arange(-1.0, 5.01, 0.25)
    for g, x in X.groupby("apdg"):
        binned(x, "log10_bg", "dedx_keV_mm", edges, NAME[g], "dedx_vs_bg", rows)
        k = np.digitize(x.log10_bg, edges) - 1
        for i in range(len(edges) - 1):
            v = x.dedx_keV_mm.to_numpy()[k == i]
            if len(v) >= 20:
                tab.append(dict(species=NAME[g], log10_bg_lo=edges[i], n=len(v), mean=float(v.mean()),
                                median=float(np.median(v)), trunc70_mean=float(np.sort(v)[:int(.7 * len(v))].mean())))
    out = fresh(a.out)
    pd.DataFrame(rows).to_csv(out / "profiles.csv", index=False)
    pd.DataFrame(tab).to_csv(out / "dedx_table.csv", index=False)
    cnt = X.groupby("apdg").size().rename(index=NAME).to_dict()
    jwrite(out / "summary.json", dict(crossings=len(X), by_species=cnt, bank=str(Path(a.bank).resolve()),
                                      note="Geant4 FTFP_BERT, standard EM (G4EmStandardPhysics); edep per crossing / chord."))
    print(cnt)
    print(pd.DataFrame(tab).to_string(index=False))


# ----------------------------------------------------------------------------------------------------------- hits
def _hits_chunk(job):
    path = job
    cnt = {}
    with open(path, newline="") as f:
        rd = csv.reader(f)
        head = next(rd)
        ip, ie, it, ist, idt = (head.index(c) for c in ("pdg", "event", "track_id", "station", "det_id"))
        for r in rd:
            if r[ip] not in ("13", "-13"):
                continue
            d = cnt.setdefault((int(r[ie]), int(r[it])), {})
            d.setdefault(int(r[ist]), set()).add(int(r[idt]))
    hist_per_station = np.zeros((6, 6), np.int64)   # [station, crossings 0..5+]
    hist_stations = np.zeros(7, np.int64)
    for d in cnt.values():
        hist_stations[min(len(d), 6)] += 1
        for st, dets in d.items():
            if 0 <= st < 6:
                hist_per_station[st, min(len(dets), 5)] += 1
    return str(path), hist_per_station, hist_stations, len(cnt)


def cmd_hits(a):
    jobs = []
    if a.export_root:
        root = Path(a.export_root).expanduser().resolve()
        for ch in ("jpsi", "phi", "omega"):
            for i in range(1, 41):
                f = root / ch / f"chunk{i:04d}" / "geant_muon_crossings.csv"
                if f.is_file():
                    jobs.append(f)
    rows = []
    out = fresh(a.out)
    agg = {}
    with Pool(a.jobs) as pool:
        for path, hps, hs, n in pool.imap_unordered(_hits_chunk, jobs):
            ch = Path(path).parents[1].name
            s = agg.setdefault(ch, [np.zeros((6, 6), np.int64), np.zeros(7, np.int64), 0, 0])
            s[0] += hps; s[1] += hs; s[2] += n; s[3] += 1
    if a.bank:
        _, hps, hs, n = _hits_chunk(Path(a.bank))
        agg["mixed_bank_147_events"] = [hps, hs, n, 1]
    for ch, (hps, hs, n, files) in agg.items():
        for st in range(6):
            tot = hps[st].sum()
            mean = float((np.arange(6) * hps[st]).sum() / tot) if tot else np.nan
            rows.append(dict(sample=ch, station=st, muons_with_hit=int(tot), mean_chambers=mean,
                             **{f"n{k}": int(hps[st, k]) for k in range(1, 6)}))
    pd.DataFrame(rows).to_csv(out / "hits_per_station.csv", index=False)
    stations = {ch: {"muon_tracks_with_any_hit": int(v[2]), "files": v[3],
                     "stations_hit_histogram_0to6": v[1].tolist()} for ch, v in agg.items()}
    jwrite(out / "summary.json", dict(stations=stations, note="One hit = one chamber gas crossing (one U and one V "
                                      "measurement). Counted per muon track (event, track_id) with |pdg|=13 that has at "
                                      "least one crossing in that station; 'n5' = 5 or more. Distinct det_id per station."))
    print(pd.DataFrame(rows).to_string(index=False))
    print(json.dumps(stations, indent=1))


# --------------------------------------------------------------------------------------------------------- timing
def cmd_timing(a):
    res = {}
    if a.campaign:
        g = []
        for f in sorted(Path(a.campaign).expanduser().glob("*/chunk*/completed.json")):
            c = json.loads(f.read_text())
            cmd = json.loads((f.parent / "command.json").read_text())
            workers = len(cmd.get("worker_n_events", [])) or 1
            g.append(dict(channel=c["channel"], chunk=c["chunk"], events=c["events"], workers=workers,
                          geant4_wall_s=c["wall_seconds"]["geant4"]))
        G = pd.DataFrame(g)
        if len(G):
            G["wall_ms_per_parent"] = 1e3 * G.geant4_wall_s / G.events
            G["worker_s_per_parent"] = G.geant4_wall_s * G.workers / G.events
            res["signal_only_2M_campaign"] = dict(
                chunks=len(G), parents=int(G.events.sum()), total_wall_h=float(G.geant4_wall_s.sum() / 3600),
                workers=sorted(G.workers.unique().tolist()),
                wall_ms_per_parent_mean=float(G.wall_ms_per_parent.mean()),
                worker_ms_per_parent_mean=float(1e3 * G.worker_s_per_parent.mean()),
                by_channel=G.groupby("channel").wall_ms_per_parent.mean().to_dict(),
                extrapolate_1e7_parents_wall_h_same_4_workers=float(1e7 * G.wall_ms_per_parent.mean() / 1e3 / 3600),
                extrapolate_1e7_parents_worker_h=float(1e7 * G.worker_s_per_parent.mean() / 3600),
                note="One signal parent (J/psi, phi or omega -> mu mu) per event, NO hadronic background.")
            G.to_csv(fresh(a.out) / "geant4_chunks.csv", index=False)
            out = Path(a.out).expanduser().resolve()
        else:
            out = fresh(a.out)
    else:
        out = fresh(a.out)
    if a.bank_dir:
        b = Path(a.bank_dir).expanduser()
        log = (b / "transport.log").read_text().split()
        sec = float(log[-1])
        plan = json.loads((b / "plan.json").read_text())
        n_ev = int(plan["events_to_generate"])
        ncross = sum(1 for _ in open(b / "crossings.csv")) - 1
        res["full_collision_bank"] = dict(events=n_ev, geant4_wall_s=sec, processes=1, s_per_event=sec / n_ev,
                                          gas_crossings=ncross, crossings_per_event=ncross / n_ev,
                                          extrapolate_1e7_events_cpu_years=1e7 * sec / n_ev / 3600 / 24 / 365.25,
                                          note="Complete Pb-Pb collision events (signal + generated background), one "
                                               "process; transport.log last line is the wall seconds.")
    if a.run:
        r = json.loads((Path(a.run) / "run.json").read_text())
        ev = pd.read_csv(Path(a.run) / "events.csv", usecols=["k2a_usable", "evaluate_ms"], keep_default_na=False)
        acc = ev[ev.k2a_usable.astype(str).str.lower() == "true"]
        ms = pd.to_numeric(acc.evaluate_ms, errors="coerce")
        res["fast_chain_central33_waveforms"] = dict(
            muons=len(acc), evaluate_ms_mean=float(ms.mean()), evaluate_ms_median=float(ms.median()),
            timing_s=r.get("timing_s"),
            note="K2A central33 evaluation of the full 0-7000 ns waveform per accepted crossing (one station crossing). "
                 "LUT2 draw and moments add ~1 ms per crossing (THESIS_METHODS section 9 benchmark).")
        if "full_collision_bank" in res:
            c = res["full_collision_bank"]["crossings_per_event"]
            res["fast_chain_central33_waveforms"]["extrapolate_1e7_events_crossings_cpu_h"] = float(1e7 * c * ms.mean() / 1e3 / 3600)
    jwrite(out / "timing.json", res)
    print(json.dumps(res, indent=1))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("strips"); s.add_argument("--run", required=True); s.add_argument("--extract", required=True); s.add_argument("--out", required=True)
    s.add_argument("--theta-w-edges", default="0,2,5,10,90"); s.add_argument("--theta-u-edges", default="-90,-10,-5,-2,0,2,5,10,90")
    s.add_argument("--width-edges", default="0,1,2,3,5,8,12,20,90"); s.add_argument("--d-bins", type=int, default=6)
    s.add_argument("--profile-planes", default="UV")
    s.add_argument("--signed-w-edges", default="-90,-30,-20,-10,-5,-2,2,5,10,20,30,90",
                   help="bins of the signed angle along the wires, atan(dw/dv), for the parallax figure")
    s = sub.add_parser("wvalue"); s.add_argument("--root", required=True); s.add_argument("--out", required=True)
    s = sub.add_parser("dedx"); s.add_argument("--bank", required=True); s.add_argument("--out", required=True)
    s = sub.add_parser("hits"); s.add_argument("--export-root"); s.add_argument("--bank"); s.add_argument("--out", required=True); s.add_argument("--jobs", type=int, default=4)
    s = sub.add_parser("timing"); s.add_argument("--campaign"); s.add_argument("--bank-dir"); s.add_argument("--run"); s.add_argument("--out", required=True)
    a = ap.parse_args()
    dict(strips=cmd_strips, wvalue=cmd_wvalue, dedx=cmd_dedx, hits=cmd_hits, timing=cmd_timing)[a.cmd](a)


if __name__ == "__main__":
    main()
