#!/usr/bin/env python3
"""Linear VMM3a replay of the central33 v2 K2A waveforms of the 977 archived muons (NA60+/DiCE MWPC, 3+3 mm gas,
two instrumented cathodes, tan(stereo) = +-0.1, 1.7 mm strips; geometry is whatever produced the archive and is not
changed here).

  selftest
        synthetic checks: VMM response constants, exact box integration against direct quadrature, the repository
        reader against the supplied kit reader on a synthetic archive written in the k2a_waveforms_central33 layout
  replay RUN OUT [--tp 25,50,100,200] [--step 1] [--events muon_0587,...]
        UNTHRESHOLDED analog replay. Reads RUN with the repository reader (mip_chain_c33.Run). For every accepted
        muon, plane, strip, filter (cr3 = repository CR-RC^3 stand-in, vmm = nominal three-pole VMM3a) and peaking
        time: channel peak (fC-equivalent, unit-peak calibration) and its time; per plane: plane-sum peak, largest
        channel peak, sum of channel peaks. No gain, noise, threshold, timing gate, neighbour logic or digitisation.
        Writes channel_peaks.csv, plane_peaks.csv, manifest.json (input SHA-256, kernel id, git commit, kit hashes,
        configuration, counts, wall time) into a NEW directory OUT.
  verify RUN OUT [--analysis ANALYSIS_DIR] [--replay REPLAY_DIR]
        independent checks on the real archive: (1) repository reader vs kit reader, every current of every muon;
        (2) CR-RC^3 peaks of this replay vs the archived central33 analysis/mip_events.csv (lead and sum, all Tp);
        (3) this script's VMM peaks vs the kit's VMM (same events, same mesh); writes verify.json + verify_*.csv
  thresholds REPLAY OUT [--gain-mV-per-fC 3] [--thresholds-mV 40,60,80] [--tp 200] [--filter vmm]
                        [--threshold-meaning excursion-above-baseline] [--frozen-ids KIT/mip_events.csv]
        PROVISIONAL discriminator study on an existing replay: a channel fires if gain x channel peak >= threshold
        (threshold = excursion above the channel baseline in the signal direction; one channel per strip; no noise,
        no time window, no neighbour logic). Per threshold: U, V, either, both over ALL valid events, channel
        multiplicity, and the same on the 929 muons accepted by the frozen kernel for the legacy comparison.

  mesh REPLAY_1NS REPLAY_025NS OUT       peak and peak-time changes between the 1 ns and 0.25 ns output meshes
  summary REPLAY RUN OUT                 mean peak / avalanche ion charge by filter and Tp, VMM vs CR-RC^3, paired table
  example RUN OUT [--event muon_0587] [--tp 200]   plane-sum and lead-strip curves (CSV, PNG if matplotlib)

All outputs are simulation. Nothing here is a measured detector efficiency.
"""
import argparse
import csv
import hashlib
import importlib.util
import json
import math
import platform
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PRIMARY = HERE.parent / "primary-lut"
KIT = HERE / "kit"
VERSION = "vmm-replay-c33 v2"
KERNEL_ID = "44ffdfa79e026c9b737b27d036e9374ad05af82b1d3fd4d8553aaba8a4087a97"
NBINS, DT, WINDOW = 700, 10.0, 7000.0


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def die(msg):
    print("ERROR: " + msg, file=sys.stderr)
    sys.exit(2)


def fresh(path):
    p = Path(path).expanduser()
    if p.exists() and any(p.iterdir()):
        die(f"{p} exists and is not empty; choose a new output directory (runs are never overwritten)")
    p.mkdir(parents=True, exist_ok=True)
    return p


def sha256(path, chunk=1 << 22):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            b = f.read(chunk)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def git_commit():
    try:
        return subprocess.run(["git", "-C", str(HERE), "rev-parse", "HEAD"], capture_output=True, text=True,
                              check=True).stdout.strip()
    except Exception:
        return "unknown"


# ---------------------------------------------------------------- responses (unit PEAK for a delta charge)
# CR-RC^3: the repository stand-in, primary_lut.crrc_step (imported, not re-coded).
# VMM3a nominal: ATLAS VMM_Shaper.cxx rounded poles and residues, written here in real form, x = 1.5 t / Tp:
#   f(x) = K e^(-P x) + e^(-R x) [A cos(W x) + B sin(W x)],  K = 1.584, A = -1.584, B = 0.230,
#   P = 1.263, R = 1.149, W = 0.786.   Normalised by its own maximum (found below, not copied).
K_, A_, B_, P_, R_, W_ = 1.584, -1.584, 0.230, 1.263, 1.149, 0.786
SCALE = 1.5


def _f(x):
    return K_ * np.exp(-P_ * x) + np.exp(-R_ * x) * (A_ * np.cos(W_ * x) + B_ * np.sin(W_ * x))


def _df(x):
    return (-P_ * K_ * np.exp(-P_ * x)
            + np.exp(-R_ * x) * ((-R_ * A_ + W_ * B_) * np.cos(W_ * x) + (-R_ * B_ - W_ * A_) * np.sin(W_ * x)))


def _vmm_peak():
    x = np.linspace(0.5, 3.0, 25001)
    x0 = float(x[np.argmax(_f(x))])
    for _ in range(50):  # Newton on f'(x) = 0 with a numerical second derivative
        h = 1e-6
        d2 = (_df(x0 + h) - _df(x0 - h)) / (2 * h)
        x0 -= float(_df(x0) / d2)
    return x0, float(_f(x0))


VMM_XPEAK, VMM_FMAX = _vmm_peak()


def vmm_impulse(t, tp):
    x = SCALE * np.maximum(np.asarray(t, float), 0.0) / tp
    return np.where(np.asarray(t) > 0, _f(x), 0.0) / VMM_FMAX


def vmm_step(t, tp):
    """int_0^t h(u) du in ns (h unit peak); closed form of the exponential integrals."""
    x = SCALE * np.maximum(np.asarray(t, float), 0.0) / tp
    rw = R_ * R_ + W_ * W_
    e = np.exp(-R_ * x)
    ic = (R_ - e * (R_ * np.cos(W_ * x) - W_ * np.sin(W_ * x))) / rw   # int_0^x e^(-R s) cos(W s) ds
    is_ = (W_ - e * (R_ * np.sin(W_ * x) + W_ * np.cos(W_ * x))) / rw  # int_0^x e^(-R s) sin(W s) ds
    integral_x = K_ * (-np.expm1(-P_ * x)) / P_ + A_ * ic + B_ * is_
    return integral_x * tp / (SCALE * VMM_FMAX)


def response_step(kind, PL):
    if kind == "cr3":
        return PL.crrc_step
    if kind == "vmm":
        return vmm_step
    raise ValueError(kind)


_BOX = {}


def shape_binned(cur, step_fn, kind, tp, fine):
    """Output of bin-averaged currents cur[ch, bin] (fC/ns, 10 ns bins), exact for piecewise-constant current, on the
    repository's mesh convention (primary_lut.shape_binned): samples at the END of each fine step, 0-7000 ns window."""
    nb = cur.shape[1]
    up = int(round(DT / fine))
    if abs(up * fine - DT) > 1e-12:
        raise ValueError("fine step must divide 10 ns")
    T = nb * up
    n = 1 << int(np.ceil(np.log2(2 * T)))
    key = (kind, tp, fine, nb)
    if key not in _BOX:
        t = np.arange(T) * fine
        box = step_fn(t + fine, tp) - step_fn(t + fine - DT, tp)
        _BOX[key] = np.fft.rfft(box, n)
    x = np.zeros((cur.shape[0], T))
    x[:, ::up] = cur
    y = np.fft.irfft(np.fft.rfft(x, n) * _BOX[key], n)[:, :T]
    return np.arange(1, T + 1) * fine, y


# ---------------------------------------------------------------- replay
def plane_records(eid, plane, labels, cur, PL, tps, fine, kinds=("cr3", "vmm")):
    chan, summ = [], []
    for kind in kinds:
        fn = response_step(kind, PL)
        for tp in tps:
            t, y = shape_binned(cur, fn, kind, tp, fine)
            jk = np.argmax(y, axis=1)
            pk = y[np.arange(len(y)), jk]
            ys = y.sum(0)
            js = int(np.argmax(ys))
            L = int(np.argmax(pk))
            edge = WINDOW - tp
            for i, lab in enumerate(labels):
                chan.append([eid, plane, int(lab), kind, tp, fine, repr(float(pk[i])), repr(float(t[jk[i]])),
                             int(t[jk[i]] >= edge)])
            summ.append([eid, plane, kind, tp, fine, len(labels), int(labels[L]), repr(float(pk[L])),
                         repr(float(t[jk[L]])), repr(float(ys[js])), repr(float(t[js])), repr(float(pk.sum())),
                         repr(float(np.clip(pk, 0, None).sum())), int(t[js] >= edge), int(t[jk[L]] >= edge)])
    return chan, summ


CHAN_HDR = ["event", "plane", "strip", "filter", "tp_ns", "step_ns", "peak_fC_eq", "peak_time_ns", "peak_near_window_end"]
PLANE_HDR = ["event", "plane", "filter", "tp_ns", "step_ns", "n_channels", "lead_strip", "lead_peak_fC_eq",
             "lead_peak_time_ns", "sum_peak_fC_eq", "sum_peak_time_ns", "sum_of_channel_peaks_fC_eq",
             "sum_of_positive_channel_peaks_fC_eq", "sum_peak_near_window_end", "lead_peak_near_window_end"]


def repo_reader():
    return load("mip_chain_c33", PRIMARY / "mip_chain_c33.py")


def input_manifest(run):
    run = Path(run)
    meta = json.loads((run / "run.json").read_text())
    if meta.get("kernel_id") != KERNEL_ID:
        die(f"unexpected kernel id {meta.get('kernel_id')}")
    if not meta.get("complete"):
        die("run.json not complete")
    files = {n: {"sha256": sha256(run / n), "bytes": (run / n).stat().st_size}
             for n in ("run.json", "events.csv", "waveforms.f32", "clouds_flagged.csv")}
    return meta, files


def cmd_replay(a):
    t0 = time.time()
    M = repo_reader()
    PL = M.PL
    run = Path(a.run).expanduser()
    meta, files = input_manifest(run)
    R = M.Run(run)
    acc = R.accepted()
    if a.events:
        want = set(a.events.split(","))
        acc = acc[acc.id.isin(want)]
        if set(acc.id) != want:
            die(f"events not found among accepted: {sorted(want - set(acc.id))}")
    else:
        classes = set(acc["class"])
        if a.expect_events and len(acc) != a.expect_events:
            die(f"expected {a.expect_events} accepted muons, found {len(acc)} (use --expect-events 0 for another run)")
        if not classes <= ({"STRICT", "BOUNDED"} if a.allow_bounded else {"STRICT"}):
            die(f"accepted classes {sorted(classes)}; BOUNDED events need --allow-bounded")
    out = fresh(a.out)
    tps = [float(x) for x in a.tp.split(",")]
    kinds = tuple(a.filters.split(","))
    if not set(kinds) <= {"cr3", "vmm"}:
        die("filters must be vmm and/or cr3")
    nch = 0
    with open(out / "channel_peaks.csv", "w", newline="") as fc, open(out / "plane_peaks.csv", "w", newline="") as fp:
        wc, wp = csv.writer(fc, lineterminator="\n"), csv.writer(fp, lineterminator="\n")
        wc.writerow(CHAN_HDR)
        wp.writerow(PLANE_HDR)
        for row in acc.itertuples(index=False):
            w = R.waves(row)
            for p in "UV":
                labels, I, E = w[p]
                ch, sm = plane_records(row.id, p, labels, I + E, PL, tps, a.step, kinds)
                wc.writerows(ch)
                wp.writerows(sm)
                nch += len(labels)
    man = {"version": VERSION, "kind": "unthresholded linear analog replay (simulation)", "run_dir": str(run),
           "inputs": files, "kernel_id": meta["kernel_id"], "git_commit": git_commit(),
           "kit_sha256": {f.name: sha256(f) for f in sorted(KIT.glob("*")) if f.is_file()},
           "config": {"tp_ns": tps, "step_ns": a.step, "filters": list(kinds), "window_ns": [0, WINDOW],
                      "classes": sorted(set(acc["class"])),
                      "input": "ion + prompt-electron current, fC/ns, 700 x 10 ns, read with mip_chain_c33.Run.waves",
                      "calibration": "unit peak for a delta charge (fC-equivalent); no gain, baseline, noise, threshold,"
                                     " timing gate, neighbour logic, multiplexing or digitisation",
                      "channels": "one electronics channel per K2A strip label, all strips kept, signed tails kept",
                      "vmm": {"poles": [P_, R_, W_], "coefficients": [K_, A_, B_], "x_scale": SCALE,
                              "x_peak": VMM_XPEAK, "f_max": VMM_FMAX, "t_peak_over_tp": VMM_XPEAK / SCALE,
                              "source": "ATLAS MM_Digitization VMM_Shaper.cxx rounded poles/residues; Micromegas ion"
                                        " factor and absolute prefactor omitted"},
                      "cr3": "primary_lut.crrc_step (impulse (t/tau)^3 e^-t/tau, tau = Tp/3, unit peak)",
                      "mesh": "samples at the end of each fine step (primary_lut.shape_binned convention)",
                      "window_end_flag": "peak time >= 7000 ns - Tp"},
           "counts": {"events": int(len(acc)), "channels": nch},
           "versions": {"python": platform.python_version(), "numpy": np.__version__},
           "wall_s": round(time.time() - t0, 2)}
    (out / "manifest.json").write_text(json.dumps(man, indent=2))
    print(f"REPLAY done: {len(acc)} events, {nch} channel records per filter and Tp, {man['wall_s']} s -> {out}",
          file=sys.stderr)


# ---------------------------------------------------------------- verify
def cmd_verify(a):
    t0 = time.time()
    M = repo_reader()
    PL = M.PL
    sys.path.insert(0, str(KIT))
    kit = load("central33_replay", KIT / "central33_replay.py")
    kref = sys.modules["vmm_reference"]
    run = Path(a.run).expanduser()
    meta, files = input_manifest(run)
    out = fresh(a.out)
    R = M.Run(run)
    acc = R.accepted()
    rows = {r["id"]: r for r in kit.read_table(run / "events.csv")}
    raw = np.memmap(run / "waveforms.f32", dtype="u1", mode="r")
    rep = {"version": VERSION, "inputs": files, "git_commit": git_commit()}
    # (1) readers, every current of every accepted muon
    worst, n = 0.0, 0
    for row in acc.itertuples(index=False):
        w = R.waves(row)
        k, _ = kit.decode(raw, rows[row.id])
        for p in "UV":
            lab, I, E = w[p]
            klab, kx = k[p]
            if not np.array_equal(lab, klab):
                die(f"{row.id} {p}: strip labels differ between readers")
            worst = max(worst, float(np.max(np.abs((I + E) - kx))))
            n += 1
    rep["readers"] = {"planes_compared": n, "max_abs_current_difference_fC_per_ns": worst, "pass": worst == 0.0}
    print(f"[1] readers: {n} planes, max |difference| = {worst:g} fC/ns", file=sys.stderr)
    # (2) CR-RC^3 vs archived central33 analysis
    ana = Path(a.analysis).expanduser() if a.analysis else run.parent / "analysis"
    import pandas as pd
    old = pd.read_csv(ana / "mip_events.csv")
    old = old.set_index("event" if "event" in old.columns else "id")
    tps = (25.0, 50.0, 100.0, 200.0)
    diffs = []
    for row in acc.itertuples(index=False):
        w = R.waves(row)
        for p in "UV":
            lab, I, E = w[p]
            res, _ = M.shaped({q: w[q] for q in "UV"}, tps) if p == "U" else (res, None)
            for tp in tps:
                for what in ("lead", "sum"):
                    col = f"{p}_tp{tp:g}_{what}_peak_fC"
                    t, y = shape_binned(I + E, PL.crrc_step, "cr3", tp, 1.0)
                    mine = float(y.max(1).max() if what == "lead" else y.sum(0).max())
                    arch = float(old.loc[row.id, col])
                    repo = float(res[col])
                    diffs.append([row.id, p, tp, what, arch, repo, mine,
                                  abs(mine / arch - 1) if arch else abs(mine), abs(repo / arch - 1) if arch else abs(repo)])
    d = np.array([x[7] for x in diffs])
    dr = np.array([x[8] for x in diffs])
    with open(out / "verify_cr3_vs_archive.csv", "w", newline="") as f:
        cw = csv.writer(f, lineterminator="\n")
        cw.writerow(["event", "plane", "tp_ns", "quantity", "archived_fC_eq", "repository_shaped_fC_eq",
                     "this_script_fC_eq", "rel_this_vs_archive", "rel_repository_vs_archive"])
        cw.writerows(diffs)
    rep["cr3_vs_archive"] = {"comparisons": len(diffs), "max_rel_this_script": float(d.max()),
                             "max_rel_repository_shaped": float(dr.max()), "pass": bool(d.max() < 1e-9),
                             "archive": str(ana / "mip_events.csv"), "archive_sha256": sha256(ana / "mip_events.csv")}
    print(f"[2] CR-RC3 vs archived analysis: {len(diffs)} values, max rel {d.max():.2e} "
          f"(repository shaped(): {dr.max():.2e})", file=sys.stderr)
    # (3) VMM: this script vs the kit's FFT path and the kit's direct (matrix) integration at the found peaks
    vd, vdd, rows3 = [], [], []
    ids = list(acc.id) if a.all_vmm else list(acc.id[:: max(1, len(acc) // 60)]) + ["muon_0587"]
    for eid in dict.fromkeys(ids):
        row = acc[acc.id == eid].iloc[0]
        w = R.waves(row)
        for p in "UV":
            lab, I, E = w[p]
            x = I + E
            for tp in tps:
                t, y = shape_binned(x, vmm_step, "vmm", tp, 1.0)
                kk = {m: (tt, yy) for m, tt, yy in kit.filtered(x, int(tp), 1.0)}
                ky = kk["vmm"][1]
                vd.append(float(np.max(np.abs(y - ky)) / max(1e-30, np.abs(ky).max())))
                j = np.argmax(y, axis=1)
                tpk = t[j]
                direct = np.array([float((10 * x[i]) @ kref.matrix(np.arange(NBINS + 1) * DT, [tpk[i]], tp, "vmm")[0])
                                   for i in range(len(x))])
                pk = y[np.arange(len(y)), j]
                vdd.append(float(np.max(np.abs(pk - direct)) / max(1e-30, np.abs(direct).max())))
                rows3.append([eid, p, tp, vd[-1], vdd[-1]])
    with open(out / "verify_vmm_vs_kit.csv", "w", newline="") as f:
        cw = csv.writer(f, lineterminator="\n")
        cw.writerow(["event", "plane", "tp_ns", "max_rel_vs_kit_fft_waveform", "max_rel_vs_kit_direct_at_peaks"])
        cw.writerows(rows3)
    rep["vmm_vs_kit"] = {"plane_tp_cases": len(vd), "max_rel_fft": max(vd), "max_rel_direct": max(vdd),
                         "pass": max(vd) < 1e-9 and max(vdd) < 1e-9}
    print(f"[3] VMM vs kit: {len(vd)} cases, max rel {max(vd):.2e} (FFT), {max(vdd):.2e} (direct)", file=sys.stderr)
    rep["wall_s"] = round(time.time() - t0, 1)
    rep["pass"] = all(rep[k]["pass"] for k in ("readers", "cr3_vs_archive", "vmm_vs_kit"))
    (out / "verify.json").write_text(json.dumps(rep, indent=2))
    print(("PASS" if rep["pass"] else "FAIL") + f" verify ({rep['wall_s']} s) -> {out}", file=sys.stderr)
    if not rep["pass"]:
        sys.exit(1)


# ---------------------------------------------------------------- thresholds (provisional)
def cmd_thresholds(a):
    import pandas as pd
    rep_dir = Path(a.replay).expanduser()
    man = json.loads((rep_dir / "manifest.json").read_text())
    out = fresh(a.out)
    pp = pd.read_csv(rep_dir / "plane_peaks.csv")
    cp = pd.read_csv(rep_dir / "channel_peaks.csv")
    ths = [float(x) for x in a.thresholds_mV.split(",")]
    G = a.gain_mV_per_fC
    frozen = None
    if a.frozen_ids:
        import csv as _c
        with open(Path(a.frozen_ids).expanduser(), newline="", encoding="utf-8-sig") as f:
            frozen = {r["event"] for r in _c.DictReader(f) if r["k2a_usable"].lower() == "true"}
    res = {"version": VERSION, "replay": str(rep_dir), "replay_manifest_inputs": man["inputs"],
           "assumption": {"threshold_meaning": a.threshold_meaning, "gain_mV_per_fC": G, "thresholds_mV": ths,
                          "status": "PROVISIONAL, pending confirmation by the electronics colleague",
                          "logic": "a channel fires if gain x unthresholded channel peak >= threshold; one channel per"
                                   " strip; no noise, no time window, no neighbour logic, no dead time; plane passes"
                                   " if any of its channels fires; the plane sum never enters the decision"},
           "tables": []}
    rows = []
    for filt in a.filter.split(","):
        for tp in [float(x) for x in a.tp.split(",")]:
            sel = pp[(pp["filter"] == filt) & (pp.tp_ns == tp)]
            if sel.empty:
                die(f"no replay rows for filter {filt} Tp {tp}")
            piv = sel.pivot(index="event", columns="plane", values="lead_peak_fC_eq")
            spiv = sel.pivot(index="event", columns="plane", values="sum_peak_fC_eq")
            csel = cp[(cp["filter"] == filt) & (cp.tp_ns == tp)]
            for sample, idx in [("all_valid", piv.index), ("frozen_929", piv.index[piv.index.isin(frozen)] if frozen else None)]:
                if idx is None:
                    continue
                P = piv.loc[idx]
                S = spiv.loc[idx]
                for th in ths:
                    q = th / G
                    u, v = (P["U"] >= q), (P["V"] >= q)
                    su, sv = (S["U"] >= q), (S["V"] >= q)
                    mult = csel[csel.event.isin(idx) & (csel.peak_fC_eq >= q)].groupby(["event", "plane"]).size()
                    allpl = pd.MultiIndex.from_product([idx, ["U", "V"]], names=["event", "plane"])
                    mult = mult.reindex(allpl, fill_value=0)
                    rows.append([filt, tp, sample, len(idx), th, q, int(u.sum()), int(v.sum()), int((u | v).sum()),
                                 int((u & v).sum()), round(100 * (u & v).mean(), 2), float(mult.mean()),
                                 float(mult[mult > 0].mean()) if (mult > 0).any() else 0.0,
                                 int((su & sv).sum())])
    hdr = ["filter", "tp_ns", "sample", "n_events", "threshold_mV", "equivalent_peak_fC", "U_passes", "V_passes",
           "either_passes", "both_pass", "both_pct", "mean_channels_above_per_plane",
           "mean_channels_above_per_firing_plane", "both_if_plane_sum_were_used_(wrong,_reference_only)"]
    with open(out / "threshold_counts.csv", "w", newline="") as f:
        cw = csv.writer(f, lineterminator="\n")
        cw.writerow(hdr)
        cw.writerows(rows)
    # lead-channel peak distribution in mV at nominal gain, for the record
    sel = pp[(pp["filter"] == a.filter.split(",")[0]) & (pp.tp_ns == float(a.tp.split(",")[0]))]
    pct = np.percentile(G * sel.lead_peak_fC_eq.to_numpy(), [10, 50, 90, 99])
    res["lead_channel_peak_mV_percentiles_10_50_90_99"] = [round(float(x), 2) for x in pct]
    res["tables"] = [dict(zip(hdr, r)) for r in rows]
    (out / "thresholds.json").write_text(json.dumps(res, indent=2))
    for r in rows:
        print(f"{r[0]:>3} Tp {r[1]:g} {r[2]:>10} N={r[3]} {r[4]:g} mV ({r[5]:.2f} fC): U {r[6]} V {r[7]} "
              f"either {r[8]} both {r[9]} ({r[10]}%)", file=sys.stderr)
    print(f"THRESHOLDS (provisional) -> {out}", file=sys.stderr)


# ---------------------------------------------------------------- mesh convergence, summary by Tp, example overlays
def cmd_mesh(a):
    import pandas as pd
    out = fresh(a.out)
    A = pd.read_csv(Path(a.coarse).expanduser() / "channel_peaks.csv")
    B = pd.read_csv(Path(a.fine).expanduser() / "channel_peaks.csv")
    key = ["event", "plane", "strip", "filter", "tp_ns"]
    m = A.merge(B, on=key, suffixes=("_c", "_f"))
    if len(m) != len(A) or len(m) != len(B):
        die("the two replays do not contain the same channels")
    big = m.groupby(["event", "plane", "filter", "tp_ns"]).peak_fC_eq_f.transform("max")
    m["rel"] = (m.peak_fC_eq_c - m.peak_fC_eq_f).abs() / big.where(big > 0, 1.0)
    m["dt"] = (m.peak_time_ns_c - m.peak_time_ns_f).abs()
    rows = []
    for (f, tp), g in m.groupby(["filter", "tp_ns"]):
        rows.append({"filter": f, "tp_ns": tp, "channels": len(g), "max_rel_peak_change_of_plane_lead": float(g.rel.max()),
                     "median_rel": float(g.rel.median()), "channels_time_shift_gt_1ns": int((g.dt > 1.0 + 1e-9).sum())})
    pd.DataFrame(rows).to_csv(out / "mesh_convergence.csv", index=False)
    for r in rows:
        print(f"{r['filter']} Tp {r['tp_ns']:g}: max |1 ns - 0.25 ns| = {r['max_rel_peak_change_of_plane_lead']:.2e} of the "
              f"plane's lead peak; {r['channels_time_shift_gt_1ns']} channels with peak-time shift > 1 ns", file=sys.stderr)


def cmd_summary(a):
    import pandas as pd
    out = fresh(a.out)
    pp = pd.read_csv(Path(a.replay).expanduser() / "plane_peaks.csv")
    ev = pd.read_csv(Path(a.run).expanduser() / "events.csv", dtype={"id": str}, keep_default_na=False)
    q = pd.to_numeric(ev.set_index("id").charge_fC)
    pp["Q_birth_fC"] = pp.event.map(q)
    if pp.Q_birth_fC.isna().any() or (pp.Q_birth_fC <= 0).any():
        die("avalanche ion charge missing for some events")
    rows = []
    for (f, tp), g in pp.groupby(["filter", "tp_ns"]):
        for plane in ("U", "V", "both"):
            h = g if plane == "both" else g[g.plane == plane]
            rows.append({"filter": f, "tp_ns": tp, "plane": plane, "planes": len(h),
                         "mean_sum_peak_over_Qbirth_pct": 100 * float((h.sum_peak_fC_eq / h.Q_birth_fC).mean()),
                         "mean_lead_peak_over_Qbirth_pct": 100 * float((h.lead_peak_fC_eq / h.Q_birth_fC).mean()),
                         "mean_sum_peak_fC_eq": float(h.sum_peak_fC_eq.mean()),
                         "mean_lead_peak_fC_eq": float(h.lead_peak_fC_eq.mean()),
                         "lead_peak_p50_p99_fC_eq": "%.3f %.3f" % tuple(np.percentile(h.lead_peak_fC_eq, [50, 99])),
                         "sum_peaks_near_window_end": int(h.sum_peak_near_window_end.sum())})
    S = pd.DataFrame(rows)
    S.to_csv(out / "summary_by_tp.csv", index=False)
    if set(pp["filter"]) != {"cr3", "vmm"}:
        print(S.to_string(index=False), file=sys.stderr)
        return
    piv = S.pivot_table(index=["tp_ns", "plane"], columns="filter",
                        values=["mean_sum_peak_over_Qbirth_pct", "mean_lead_peak_over_Qbirth_pct"])
    rel = pd.DataFrame({"sum_peak_vmm_over_cr3_minus_1_pct": 100 * (piv[("mean_sum_peak_over_Qbirth_pct", "vmm")] /
                                                                 piv[("mean_sum_peak_over_Qbirth_pct", "cr3")] - 1),
                        "lead_peak_vmm_over_cr3_minus_1_pct": 100 * (piv[("mean_lead_peak_over_Qbirth_pct", "vmm")] /
                                                                  piv[("mean_lead_peak_over_Qbirth_pct", "cr3")] - 1)})
    S.to_csv(out / "summary_by_tp.csv", index=False)
    rel.to_csv(out / "vmm_vs_cr3_by_tp.csv")
    # paired per event (same events, same planes)
    w = pp.pivot_table(index=["event", "plane", "tp_ns"], columns="filter", values=["sum_peak_fC_eq", "lead_peak_fC_eq"])
    w.columns = [f"{x}_{y}" for x, y in w.columns]
    w.to_csv(out / "paired_events.csv")
    print(S[S.plane == "U"][["filter", "tp_ns", "mean_sum_peak_over_Qbirth_pct", "mean_lead_peak_over_Qbirth_pct"]]
          .to_string(index=False), file=sys.stderr)
    print(rel.to_string(), file=sys.stderr)


def cmd_example(a):
    M = repo_reader()
    PL = M.PL
    R = M.Run(Path(a.run).expanduser())
    acc = R.accepted()
    if a.event not in set(acc.id):
        die(f"{a.event} not accepted in this run")
    out = fresh(a.out)
    w = R.waves(acc[acc.id == a.event].iloc[0])
    tp = a.tp
    cols, data = ["time_ns"], []
    for p in "UV":
        labels, I, E = w[p]
        x = I + E
        for kind in a.filters.split(","):
            t, y = shape_binned(x, response_step(kind, PL), kind, tp, a.step)
            L = int(np.argmax(y.max(1)))
            cols += [f"{p}_{kind}_sum", f"{p}_{kind}_lead_strip_{int(labels[L])}"]
            data += [y.sum(0), y[L]]
    arr = np.column_stack([t] + data)
    np.savetxt(out / f"{a.event}_tp{tp:g}_curves.csv", arr, delimiter=",", header=",".join(cols), comments="", fmt="%.10g")
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 2, figsize=(12, 4.2))
        for k, p in enumerate("UV"):
            nk = len(a.filters.split(","))
            for j, kind in enumerate(a.filters.split(",")):
                ls = "--" if kind == "cr3" else "-"
                ax[k].plot(t, data[2 * nk * k + 2 * j], ls, color="k", label=f"plane sum, {kind}")
                ax[k].plot(t, data[2 * nk * k + 2 * j + 1], ls, color="C3", label=f"lead strip, {kind}")
            ax[k].set_xlim(0, min(WINDOW, 8 * tp + 400))
            ax[k].set_xlabel("time since the muon (ns)")
            ax[k].set_ylabel("output (fC-equivalent, unit peak)")
            ax[k].set_title(f"{a.event}, {p} plane, Tp = {tp:g} ns (simulation, no noise)")
            ax[k].legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(out / f"{a.event}_tp{tp:g}_overlay.png", dpi=150)
    except ImportError:
        print("matplotlib not available: CSV only", file=sys.stderr)
    print(f"EXAMPLE {a.event} Tp {tp:g} -> {out}", file=sys.stderr)


# ---------------------------------------------------------------- self-test (no archive needed)
TRIPLE = np.dtype([("s", "<i4"), ("b", "<i4"), ("v", "<f4")])


def write_synthetic_run(d, rng, n_events=6):
    """A run folder in the k2a_waveforms_central33 layout (events.csv, run.json, waveforms.f32, clouds_flagged.csv),
    with realistic-looking signed currents: a 1/t ion tail on the strips near the cloud, negative neighbours, sparse
    prompt-electron steps in the first bins. Not physics."""
    d.mkdir(parents=True)
    times = [25, 50, 100, 200, 500, 1000, 2000, 5000, 7000]
    hdr = ("id,source,station,edep_eV,n_primaries,class,k2a_usable,strict_usable,k2a_status,n_clouds,charge_fC,"
           "blocked_charge_fC,omitted_fC,omitted_clouds,omitted_fraction,nbins,dt_ns,U_strips,V_strips,wf_offset,nU,nV,"
           "neU,neV,evaluate_ms,U_ion_total_fC,U_electron_total_fC,V_ion_total_fC,V_electron_total_fC,"
           "U_peak_current_fC_ns,V_peak_current_fC_ns")
    for t in times:
        hdr += f",U_ion_fC_t{t},U_electron_fC_t{t},V_ion_fC_t{t},V_electron_fC_t{t}"
    lines, blob, off = [hdr], bytearray(), 0
    tc = (np.arange(NBINS) + 0.5) * DT
    for e in range(n_events):
        nU, nV = int(rng.integers(9, 14)), int(rng.integers(9, 14))
        planes, ion_all, tri_all, ne = {}, [], [], []
        for p, n in (("U", nU), ("V", nV)):
            c = int(rng.integers(-60, 60))
            labels = np.arange(c - n // 2, c - n // 2 + n)
            amp = rng.exponential(60.0) + 2.0
            prof = np.exp(-0.5 * ((labels - c - rng.normal(0, .3)) / 1.2) ** 2) - 0.08
            tail = amp * 0.03 / (1 + tc / rng.uniform(5, 30))
            ion = (prof[:, None] * tail[None, :]).astype("<f4")
            el = np.zeros_like(ion, dtype=float)
            hits = []
            for s in range(n):
                if abs(prof[s]) > 0.05:
                    b = int(rng.integers(0, 3))
                    v = float(amp * 0.01 * prof[s])
                    el[s, b] += np.float32(v)
                    hits.append((s, b, v))
            planes[p] = (labels, ion, np.array(hits, dtype=TRIPLE), el)
            ion_all.append(ion)
            ne.append(len(hits))
        rec = np.concatenate(ion_all).tobytes() + planes["U"][2].tobytes() + planes["V"][2].tobytes()
        integ = []
        for p in "UV":
            ion = planes[p][1].astype(float)
            el = np.zeros(ion.shape)
            h = planes[p][2]
            np.add.at(el, (h["s"], h["b"]), h["v"].astype(float))
            integ.append((ion, el))
        row = [f"muon_{e:04d}", "synthetic", "1", "0", "1", "STRICT", "true", "true", "OK", "1", "1", "0", "0", "0", "0",
               "700", "10", " ".join(map(str, planes["U"][0])), " ".join(map(str, planes["V"][0])), str(off), str(nU),
               str(nV), str(ne[0]), str(ne[1]), "1"]
        for ion, el in integ:
            row += [repr(float(ion.sum() * DT)), repr(float(el.sum() * DT))]
        for ion, el in integ:
            row.append(repr(float((ion + el).sum(0).max())))
        for t in times:
            b = int(math.floor(t / DT + 1e-9))
            for ion, el in integ:
                row += [repr(float(ion[:, :b].sum() * DT)), repr(float(el[:, :b].sum() * DT))]
        lines.append(",".join(row))
        blob += rec
        off += len(rec)
    (d / "events.csv").write_text("\n".join(lines) + "\n")
    (d / "waveforms.f32").write_bytes(bytes(blob))
    (d / "clouds_flagged.csv").write_text("id,primary,wire,r_eff_um,N_fC,t_ns,D_U_mm,D_V_mm,status,omitted\n")
    (d / "run.json").write_text(json.dumps({"kernel_id": KERNEL_ID, "complete": True}))
    return [f"muon_{e:04d}" for e in range(n_events)]


def cmd_selftest(a):
    import tempfile
    M = repo_reader()
    PL = M.PL
    sys.path.insert(0, str(KIT))
    kit = load("central33_replay", KIT / "central33_replay.py")
    kref = sys.modules["vmm_reference"]
    ok = True

    def check(cond, msg):
        nonlocal ok
        print(("PASS " if cond else "FAIL ") + msg, file=sys.stderr)
        ok &= bool(cond)

    # constants derived here vs the brief / kit
    check(abs(VMM_XPEAK - 1.48361257733) < 1e-9 and abs(VMM_FMAX - 0.16824815448009262) < 1e-13,
          f"VMM peak x = {VMM_XPEAK:.11f}, f_max = {VMM_FMAX:.17f} (brief: 1.48361257733, 0.16824815448009262)")
    s = vmm_impulse(np.array([.25, .5, 1, 2, 3]), 1.0)
    check(np.allclose(s, [0.26591435, 0.66637520, 0.99986310, 0.45601941, 0.07839760], atol=5e-9),
          "VMM samples at t/Tp = 0.25, 0.5, 1, 2, 3 = " + ", ".join(f"{x:.8f}" for x in s))
    check(abs(vmm_step(1e4, 1.0) - 1.617914) < 1e-6, f"VMM area / Tp = {vmm_step(1e4, 1.0):.7f} (brief 1.617914)")
    check(float(vmm_impulse(-1.0, 100.0)) == 0.0 and float(vmm_step(0.0, 100.0)) == 0.0, "VMM causal")
    for tp in (25., 50., 100., 200.):
        check(abs(vmm_impulse(tp * VMM_XPEAK / SCALE, tp) - 1) < 1e-12, f"unit peak at t = {VMM_XPEAK / SCALE:.8f} Tp, Tp = {tp:g}")
    # step function vs kit closed form and vs quadrature of the impulse
    t = np.linspace(0, 2000, 4001)
    for tp in (25., 200.):
        check(np.max(np.abs(vmm_step(t, tp) - kref.shape(t, tp, "vmm", True))) < 1e-10, f"VMM step = kit, Tp {tp:g}")
        g, w = np.polynomial.legendre.leggauss(64)
        q = [float(np.sum(w * vmm_impulse((g + 1) * tt / 2, tp)) * tt / 2) for tt in (10., 37., 150., 600.)]
        check(np.allclose(q, vmm_step(np.array([10., 37., 150., 600.]), tp), rtol=0, atol=2e-11),
              f"VMM step = Gauss quadrature of the impulse, Tp {tp:g}")
        check(np.max(np.abs(PL.crrc_step(t, tp) - kref.shape(t, tp, "cr3", True))) < 1e-10, f"CR-RC3 repository = kit, Tp {tp:g}")
    # binned shaping: FFT path vs direct exact sum, 1 ns and 0.25 ns; bin split invariance
    rng = np.random.default_rng(587)
    x = rng.normal(0, 1, (3, NBINS)) * np.exp(-np.arange(NBINS) / 60.)
    for kind, fn in (("cr3", PL.crrc_step), ("vmm", vmm_step)):
        for tp in (25., 200.):
            for fine in (1.0, 0.25):
                tt, y = shape_binned(x, fn, kind, tp, fine)
                pick = np.r_[0:200:7, 400, len(tt) - 1]
                edges = np.arange(NBINS + 1) * DT
                dmat = -np.diff(fn(tt[pick][:, None] - edges[None, :], tp), axis=1) / DT
                direct = (DT * x) @ dmat.T
                check(np.max(np.abs(y[:, pick] - direct)) < 1e-10, f"{kind} Tp {tp:g} step {fine:g}: FFT = direct sum")
                if kind == "cr3" and fine == 1.0:
                    tr, yr = PL.shape_binned(x, DT, tp, fine)
                    check(np.array_equal(tr, tt) and np.max(np.abs(yr - y)) < 1e-12, f"cr3 Tp {tp:g}: = primary_lut.shape_binned")
    # synthetic archive: repository reader vs kit decoder; replay and thresholds end to end
    with tempfile.TemporaryDirectory() as td:
        d = Path(td) / "run"
        ids = write_synthetic_run(d, rng, 12)
        R = M.Run(d)
        rows = {r["id"]: r for r in kit.read_table(d / "events.csv")}
        raw = np.memmap(d / "waveforms.f32", dtype="u1", mode="r")
        worst = 0.0
        for row in R.accepted().itertuples(index=False):
            w = R.waves(row)
            k, _ = kit.decode(raw, rows[row.id])
            for p in "UV":
                worst = max(worst, float(np.max(np.abs(w[p][1] + w[p][2] - k[p][1]))))
                check(np.array_equal(w[p][0], k[p][0]), f"{row.id} {p} labels agree") if row.id == ids[0] else None
        check(worst == 0.0, f"repository reader = kit decoder on the synthetic archive (max |diff| {worst:g})")
        row = next(R.accepted().itertuples(index=False))
        res, _ = M.shaped(R.waves(row), (25., 200.))
        ch, sm = plane_records(row.id, "U", *R.waves(row)["U"][:1], R.waves(row)["U"][1] + R.waves(row)["U"][2], PL,
                               (25., 200.), 1.0, ("cr3",))
        check(abs(float(sm[1][7]) - res["U_tp200_lead_peak_fC"]) < 1e-12 and abs(float(sm[1][9]) - res["U_tp200_sum_peak_fC"]) < 1e-12,
              "replay CR-RC3 lead and sum peaks = mip_chain_c33.shaped on the synthetic archive")
        # end to end through the command functions (short Tp list)
        o1, o2 = Path(td) / "rep", Path(td) / "thr"
        ns = argparse.Namespace(run=str(d), out=str(o1), tp="200", step=1.0, events=",".join(ids), filters="cr3,vmm",
                                expect_events=0, allow_bounded=False)
        cmd_replay(ns)
        cp = list(csv.DictReader(open(o1 / "channel_peaks.csv")))
        pp = list(csv.DictReader(open(o1 / "plane_peaks.csv")))
        check(len(pp) == len(ids) * 2 * 2 and len(cp) == sum(int(r.nU) + int(r.nV) for r in R.accepted().itertuples()) * 2,
              f"replay wrote {len(pp)} plane rows and {len(cp)} channel rows")
        ns = argparse.Namespace(replay=str(o1), out=str(o2), gain_mV_per_fC=3.0, thresholds_mV="40,60,80", tp="200",
                                filter="vmm,cr3", threshold_meaning="excursion-above-baseline", frozen_ids=None)
        cmd_thresholds(ns)
        tc = list(csv.DictReader(open(o2 / "threshold_counts.csv")))
        lead = {(r["event"], r["plane"]): float(r["lead_peak_fC_eq"]) for r in pp if r["filter"] == "vmm"}
        exp = sum(1 for e in ids if lead[(e, "U")] >= 40 / 3 and lead[(e, "V")] >= 40 / 3)
        got = int(next(r for r in tc if r["filter"] == "vmm" and r["threshold_mV"] == "40.0")["both_pass"])
        check(exp == got and got > 0, f"threshold 'both' count reproduced independently ({got} of {len(ids)})")
        # verify on the synthetic archive (its analysis file is written by the repository's own shaped())
        (d.parent / "analysis").mkdir()
        recs = []
        for row in R.accepted().itertuples(index=False):
            res, _ = M.shaped(R.waves(row), (25., 50., 100., 200.))
            recs.append({"event": row.id, **res})
        import pandas as pd
        pd.DataFrame(recs).to_csv(d.parent / "analysis" / "mip_events.csv", index=False)
        cmd_verify(argparse.Namespace(run=str(d), out=str(Path(td) / "ver"), analysis="", all_vmm=True))
        vj = json.loads((Path(td) / "ver" / "verify.json").read_text())
        check(vj["pass"], "verify plumbing on the synthetic archive (readers, CR-RC3 vs analysis file, VMM vs kit)")
        try:
            cmd_replay(argparse.Namespace(run=str(d), out=str(o1), tp="200", step=1.0, events=ids[0], filters="vmm",
                                          expect_events=0, allow_bounded=False))
            check(False, "refuses to overwrite")
        except SystemExit:
            check(True, "refuses to overwrite an existing output directory")
    print("PASS selftest" if ok else "FAIL selftest", file=sys.stderr)
    sys.exit(0 if ok else 1)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    sp.add_parser("selftest")
    r = sp.add_parser("replay")
    r.add_argument("run")
    r.add_argument("out")
    r.add_argument("--tp", default="200", help="default 200 ns (confirmed); 25,50,100 only as controls")
    r.add_argument("--step", type=float, default=1.0, choices=(1.0, 0.25))
    r.add_argument("--events", default="")
    r.add_argument("--filters", default="vmm", help="default vmm; cr3 is retired and kept only to reproduce history")
    r.add_argument("--expect-events", type=int, default=977, help="0 = no count check (other runs)")
    r.add_argument("--allow-bounded", action="store_true", help="accept BOUNDED events (e.g. the native sample)")
    v = sp.add_parser("verify")
    v.add_argument("run")
    v.add_argument("out")
    v.add_argument("--analysis", default="")
    v.add_argument("--all-vmm", action="store_true", help="compare VMM with the kit on all 977 (default: ~60 + muon_0587)")
    t = sp.add_parser("thresholds")
    t.add_argument("replay")
    t.add_argument("out")
    t.add_argument("--gain-mV-per-fC", type=float, default=3.0)
    t.add_argument("--thresholds-mV", default="40,60,80")
    t.add_argument("--tp", default="200")
    t.add_argument("--filter", default="vmm")
    t.add_argument("--threshold-meaning", default="excursion-above-baseline",
                   choices=("excursion-above-baseline",),
                   help="only the provisional meaning is implemented; an absolute voltage or DAC code needs the "
                        "measured baseline and conversion first")
    t.add_argument("--frozen-ids", default=str(KIT / "mip_events.csv"))
    m = sp.add_parser("mesh")
    m.add_argument("coarse")
    m.add_argument("fine")
    m.add_argument("out")
    s_ = sp.add_parser("summary")
    s_.add_argument("replay")
    s_.add_argument("run")
    s_.add_argument("out")
    e = sp.add_parser("example")
    e.add_argument("run")
    e.add_argument("out")
    e.add_argument("--event", default="muon_0587")
    e.add_argument("--tp", type=float, default=200.0)
    e.add_argument("--step", type=float, default=0.25, choices=(1.0, 0.25))
    e.add_argument("--filters", default="vmm")
    a = ap.parse_args()
    {"selftest": cmd_selftest, "replay": cmd_replay, "verify": cmd_verify, "thresholds": cmd_thresholds,
     "mesh": cmd_mesh, "summary": cmd_summary, "example": cmd_example}[a.cmd](a)


if __name__ == "__main__":
    main()
