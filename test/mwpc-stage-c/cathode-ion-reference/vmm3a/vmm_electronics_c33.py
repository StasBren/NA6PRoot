#!/usr/bin/env python3
"""Electronics operating points for the NA60+ MWPC with the linear VMM3a response: noise, thresholds, saturation,
neighbour recording, peaking time, and the v_eff sign closure. Simulation only: no measured efficiency is implied.

Inputs (unchanged): the 977 accepted central33 muons (archive pi_c33_977_v1/run, read with mip_chain_c33.Run.waves),
their truth from the event extract, the VMM3a shaper of vmm_replay_c33 (unit peak for a delta charge, 1 ns mesh).

Subcommands
  scan        noise x threshold x gas gain x neighbour x saturation grid at one or more peaking times
  noise       noise-only windows: generator validation (rms, autocorrelation, Rice crossing rate), accidental rates
  binning     bound on the 10 ns input-current binning at short peaking times
  veff        v_eff sign closure (common/difference modes, slopes by sign, intercepts, cell/phase, avalanche positions)
  summary     operating-point table and the PI plots from scan + noise outputs
  selftest    synthetic end-to-end tests

Noise model (documented in every output):
  intrinsic: white Gaussian current filtered by the VMM3a response on a 1 ns grid. Two independent sources: parallel
    (charge-current) noise, shaped by h(t), and series (voltage) noise, shaped by dh/dt. Not independent per sample.
    The output rms is ENC in fC-equivalent of the unit-peak calibration (ENC electrons x 1.602e-4 fC).
  common mode: a fraction rho of the variance shared by all channels of a plane (same realisation), default 0.
  baseline dispersion: a static Gaussian offset per channel and realisation (sigma in fC of input charge), default 0.
  external pickup: not modelled (no measured spectrum); common mode is the stand-in.
Gas gain: A_scaled = A_native x G_gas / G_native (sensitivity approximation; event-by-event fluctuations kept).
Physical input thresholds and noise apply to the scaled signal; native-gain-equivalent threshold = theta / scale.
Hit (VMM-like): within the association window the first local maximum of signal + noise that reaches the threshold
  (= first crossing followed by the peak finder); its value is the recorded amplitude. "global" amplitudes (the
  maximum over the whole window) are kept only to measure the optimistic bias of that choice.
"""
import argparse
import hashlib
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
VERSION = "vmm-electronics-c33 v1"
E_FC = 1.602176634e-4
SEED = 20261222
G_EL = (3.0, 4.5, 6.0, 9.0, 12.0, 16.0)
VMM_GAINS = (0.5, 1.0, 3.0, 4.5, 6.0, 9.0, 12.0, 16.0)
GAS = ("native", 50000.0, 60000.0, 70000.0, 80000.0)
ENC = (0.0, 500.0, 1000.0, 2000.0, 3000.0, 4000.0)
TH_B = (0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 7.5, 10.0)                 # physical input charge, fC
TH_FINE = (0.75, 1.25, 1.75, 2.25, 2.75, 3.25, 3.75, 4.5, 6.0)                  # near the transitions
TH_A_MV = (40.0, 60.0, 80.0)                                                    # beam-test settings at 3 mV/fC
TH_X_MV = (10.0, 15.0, 20.0, 30.0)                                              # exploratory, at every gain
TH_K = (4.0, 5.0, 6.0)                                                          # x RMS noise
VSAT_MV = (1040.0, 800.0)          # 1200 mV chip maximum - 160 mV band-gap baseline; 800 mV: reduced linear range
MODES = ("ind", "ind_global", "nb_gated", "nb_global", "nb_chip")
SAT_MODES = ("ind", "nb_gated")
ENC_MODEL = dict(a_e=400.0, b_e_per_pF=8.0, tp_ref=200.0)   # ENC = a + b C sqrt(tp_ref/tp)  (see README)
CHIP = 64
EPS_REL = 1e-6


def load(name, path):
    import importlib.util
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


V = load("vmm_replay_c33", HERE / "vmm_replay_c33.py")
P = load("vmm_performance_c33", HERE / "vmm_performance_c33.py")


def die(msg, code=2):
    print(f"ERROR: {msg}", file=sys.stderr)
    sys.exit(code)


def fresh(p):
    p = Path(p).expanduser()
    if p.exists() and any(p.iterdir()):
        die(f"{p} exists and is not empty: refusing to overwrite")
    p.mkdir(parents=True, exist_ok=True)
    return p


def gas_scale(g, g_native):
    return 1.0 if g == "native" else float(g) / g_native


def gas_label(g):
    return "native" if g == "native" else f"{int(g)}"


def event_seed(eid, tp, salt=0):
    h = hashlib.sha256(f"{SEED}|{eid}|{tp}|{salt}".encode()).digest()
    return int.from_bytes(h[:8], "little")


# ------------------------------------------------------------------------------------------------ noise
class Noise:
    """Unit-variance shaped noise on a 1 ns grid: n = sqrt(fs) n_series + sqrt(1 - fs) n_parallel, each a white
    Gaussian sequence filtered by its kernel (parallel: h(t); series: dh/dt), normalised to unit variance."""

    def __init__(self, tp, T, series_frac=0.8, rho_cm=0.0):
        self.tp, self.T, self.fs, self.rho = float(tp), int(T), float(series_frac), float(rho_cm)
        L = int(math.ceil(8 * tp)) + 8
        t = np.arange(L + 1, dtype=float)
        hp = V.vmm_impulse(t[:-1] + 0.5, tp)
        hs = np.diff(V.vmm_impulse(t, tp))
        self.kp, self.ks = hp / np.sqrt((hp ** 2).sum()), hs / np.sqrt((hs ** 2).sum())
        self.L = L
        self.n = 1 << int(math.ceil(math.log2(self.T + L)))
        self.Fp, self.Fs = np.fft.rfft(self.kp, self.n), np.fft.rfft(self.ks, self.n)

    def autocorr(self, lags):
        """Analytic normalised autocorrelation of the mixed process at integer lags (ns)."""
        def ac(k):
            return np.array([float(np.dot(k[:len(k) - l], k[l:])) if l < len(k) else 0.0 for l in lags])
        return self.fs * ac(self.ks) + (1 - self.fs) * ac(self.kp)

    def rice_nu0(self):
        """Upward zero-crossing rate per ns (Rice): (1/2pi) sqrt(-R''(0)), R'' from the discrete kernels."""
        m = lambda k: float((np.diff(k) ** 2).sum())                                  # -R''(0) per ns^2
        return math.sqrt(self.fs * m(self.ks) + (1 - self.fs) * m(self.kp)) / (2 * math.pi)

    def sample(self, rng, R, nch):
        """(R, nch, T) unit-variance noise; one common-mode realisation per (R) shared by the nch channels."""
        shape = (R, nch + 1, self.T + self.L)
        ws = rng.standard_normal(shape)
        wp = rng.standard_normal(shape)
        y = np.fft.irfft(np.fft.rfft(ws, self.n) * self.Fs * math.sqrt(self.fs)
                         + np.fft.rfft(wp, self.n) * self.Fp * math.sqrt(1 - self.fs), self.n)
        y = y[..., self.L:self.L + self.T]                                            # steady state only
        ch, cm = y[:, :nch], y[:, nch:nch + 1]
        return math.sqrt(1 - self.rho) * ch + math.sqrt(self.rho) * cm


def enc_model(C_pF, tp):
    return ENC_MODEL["a_e"] + ENC_MODEL["b_e_per_pF"] * C_pF * math.sqrt(ENC_MODEL["tp_ref"] / tp)


# ------------------------------------------------------------------------------------------------ hits
def records(s, t_end):
    """Record-breaking local maxima of s (..., T) in [1, t_end): values (strictly increasing), times, count.
    The first local maximum reaching theta is the first record >= theta (all earlier maxima are below theta)."""
    x = s[..., :t_end + 1]
    mid = x[..., 1:-1]
    lm = (mid > x[..., :-2]) & (mid >= x[..., 2:])
    v = np.where(lm, mid, -np.inf)
    pm = np.maximum.accumulate(v, axis=-1)
    prev = np.concatenate([np.full(v.shape[:-1] + (1,), -np.inf), pm[..., :-1]], axis=-1)
    rec = lm & (v > prev)
    cnt = rec.sum(-1)
    K = max(int(cnt.max()), 1)
    rv = np.full(v.shape[:-1] + (K,), np.inf)
    rt = np.zeros(v.shape[:-1] + (K,), int)
    idx = np.nonzero(rec)
    k = (np.cumsum(rec, -1) - 1)[idx]
    rv[idx[:-1] + (k,)] = v[idx]
    rt[idx[:-1] + (k,)] = idx[-1] + 1
    return rv, rt, cnt


def first_hit(rv, rt, cnt, theta):
    """theta (...broadcastable to rv[..., 0]) -> hit, amplitude, peak time."""
    th = np.asarray(theta, float)
    i = (rv < th[..., None]).sum(-1)
    hit = i < cnt
    ii = np.minimum(i, rv.shape[-1] - 1)
    amp = np.take_along_axis(rv, ii[..., None], -1)[..., 0]
    tpk = np.take_along_axis(rt, ii[..., None], -1)[..., 0]
    return hit, np.where(hit, amp, 0.0), np.where(hit, tpk, -1)


def gated_max(s, tc, half, t_end):
    """max of s[r, j, tc-half : tc+half] for every (r, j); tc (R, nch) int, -1 = none (returns 0)."""
    off = np.arange(-half, half + 1)
    ti = np.clip(tc[..., None] + off, 0, t_end - 1)
    g = np.take_along_axis(s, ti, -1).max(-1)
    return np.where(tc >= 0, g, 0.0)


def select_cluster(a, labels):
    """a (R, nch): recorded amplitude (> 0 recorded). Contiguous recorded strips form clusters; the largest summed
    amplitude is selected (first on an exact tie). Returns centroid (label units), size, n clusters, n recorded,
    cluster sum and the selected-cluster mask."""
    R, n = a.shape
    rec = a > 0
    start = rec & ~np.concatenate([np.zeros((R, 1), bool), rec[:, :-1]], 1)
    cid = np.cumsum(start, 1) * rec
    ncl = start.sum(1)
    sums = np.bincount((np.arange(R)[:, None] * (n + 1) + cid).ravel(), np.where(rec, a, 0.0).ravel(),
                       minlength=R * (n + 1)).reshape(R, n + 1)
    sums[:, 0] = -np.inf
    best = np.argmax(sums, 1)
    inb = rec & (cid == best[:, None]) & (ncl[:, None] > 0)
    S = np.where(inb, a, 0.0).sum(1)
    with np.errstate(invalid="ignore", divide="ignore"):
        cen = np.where(S > 0, (np.where(inb, a, 0.0) * labels[None, :]).sum(1) / S, np.nan)
    return cen, inb.sum(1), ncl, rec.sum(1), S, inb


def plane_modes(s, y_peak, labels, rv, rt, cnt, gmax, theta, tp, t_end, chip_off):
    """Recorded amplitudes for every mode at one threshold (native units). Returns dict mode -> (R, nch) array,
    plus the trigger mask and the noise-only forced counts."""
    hit, amp, tpk = first_hit(rv, rt, cnt, theta)
    R, n = hit.shape
    half = int(round(tp / 2))
    left = np.concatenate([np.zeros((R, 1), bool), hit[:, :-1]], 1)     # channel j-1 triggered
    right = np.concatenate([hit[:, 1:], np.zeros((R, 1), bool)], 1)     # channel j+1 triggered
    forced = (left | right) & ~hit
    # trigger time for a forced channel: the peak time of the larger triggered neighbour
    aL = np.concatenate([np.zeros((R, 1)), amp[:, :-1]], 1)
    aR = np.concatenate([amp[:, 1:], np.zeros((R, 1))], 1)
    tL = np.concatenate([-np.ones((R, 1), int), tpk[:, :-1]], 1)
    tR = np.concatenate([tpk[:, 1:], -np.ones((R, 1), int)], 1)
    tc = np.where(aL >= aR, tL, tR)
    tc = np.where(forced, tc, -1)
    g = gated_max(s, tc, half, t_end)
    chip = np.floor((labels + chip_off) / CHIP).astype(int)
    sameL = np.concatenate([[False], chip[1:] == chip[:-1]])
    sameR = np.concatenate([chip[:-1] == chip[1:], [False]])
    forced_chip = ((left & sameL[None, :]) | (right & sameR[None, :])) & ~hit
    tc2 = np.where((left & sameL[None, :]) & (~(right & sameR[None, :]) | (aL >= aR)), tL, tR)
    tc2 = np.where(forced_chip, tc2, -1)
    g2 = gated_max(s, tc2, half, t_end)
    out = {"ind": amp,
           "ind_global": np.where(hit, gmax, 0.0),
           "nb_gated": np.where(hit, amp, np.where(forced & (g > 0), g, 0.0)),
           "nb_global": np.where(hit, amp, np.where(forced & (gmax > 0), gmax, 0.0)),
           "nb_chip": np.where(hit, amp, np.where(forced_chip & (g2 > 0), g2, 0.0))}
    return out, hit, forced, forced_chip


# ------------------------------------------------------------------------------------------------ data
def load_sample(run, extract, expect, tps):
    """Shaped noiseless channel waveforms (native, fC-eq) per event and plane for each peaking time, truth, lead."""
    import pandas as pd
    M = V.repo_reader()
    R = M.Run(Path(run).expanduser())
    acc = R.accepted()
    if expect and len(acc) != expect:
        die(f"expected {expect} accepted muons, found {len(acc)}")
    ext = Path(extract).expanduser()
    out, truth, births, npri = [], [], 0.0, 0.0
    for row in acc.itertuples(index=False):
        e = json.loads((ext / f"{row.id}.event.json").read_text())
        f = json.loads((ext / f"{row.id}.frame.json").read_text())
        truth.append(dict(event=row.id, **P.truth(e, f)))
        births += float(e.get("ion_births_exact", -1))
        npri += float(e.get("n_primaries", -1))
        w = R.waves(row)
        ev = dict(id=row.id, planes={})
        for p in "UV":
            labels, I, Ee = w[p]
            if len(labels) > 1 and not np.all(np.diff(labels) == 1):
                die(f"{row.id} {p}: strip labels not contiguous")
            ev["planes"][p] = dict(labels=np.asarray(labels, float), cur=(I + Ee).astype(np.float64))
        out.append(ev)
    T = pd.DataFrame(truth)
    g_native = births / npri if births > 0 and npri > 0 else float("nan")
    return out, T, g_native


def shape_all(events, tp):
    """y[p] (nch, 7000) for each event at peaking time tp; lead label and lead peak time."""
    lead_t = []
    for ev in events:
        for p, pl in ev["planes"].items():
            t, y = V.shape_binned(pl["cur"], V.vmm_step, "vmm", tp, 1.0)
            # sample k of y is at t = k + 1 ns; shift so that index k is time k ns (prepend the t = 0 sample = 0)
            y = np.concatenate([np.zeros((y.shape[0], 1)), y], 1)
            pl[f"y{tp}"] = y[:, :int(4 * tp + 800)].astype(np.float32)    # lead peaks end by ~1.7 Tp + 100 ns
            pk = y.max(1)
            L = int(np.argmax(pk))
            pl[f"lead{tp}"] = (pl["labels"][L], float(pk[L]), int(np.argmax(y[L])))
            lead_t.append(int(np.argmax(y[L])))
    return np.array(lead_t)


# ------------------------------------------------------------------------------------------------ scan
def thresholds_all(sigma_phys):
    """Physical input-charge thresholds (fC) with family labels; sigma_phys = RMS noise (fC) or 0."""
    th = {}
    for q in TH_B:
        th.setdefault(round(q, 6), []).append(f"B:{q:g}fC")
    for q in TH_FINE:
        th.setdefault(round(q, 6), []).append(f"B+:{q:g}fC")
    for v in TH_A_MV:
        th.setdefault(round(v / 3.0, 6), []).append(f"A:{v:g}mV@3")
    for g in G_EL:
        for v in TH_X_MV:
            th.setdefault(round(v / g, 6), []).append(f"X:{v:g}mV@{g:g}")
    if sigma_phys > 0:
        for k in TH_K:
            th.setdefault(round(k * sigma_phys, 6), []).append(f"C:{k:g}sigma")
    ks = sorted(th)
    return np.array(ks), [";".join(th[k]) for k in ks]


def thresholds_res(sigma_phys):
    th = {round(q, 6): [f"B:{q:g}fC"] for q in TH_B}
    for v in TH_A_MV:
        th.setdefault(round(v / 3.0, 6), []).append(f"A:{v:g}mV@3")
    if sigma_phys > 0:
        for k in TH_K:
            th.setdefault(round(k * sigma_phys, 6), []).append(f"C:{k:g}sigma")
    ks = sorted(th)
    return np.array(ks), [";".join(th[k]) for k in ks]


def boot_sig68(x, B, rng):
    """x (NEV, R) with NaN = not accepted; sigma68 over all finite entries; bootstrap over events."""
    f = np.isfinite(x)
    flat = x[f]
    if flat.size < 10:
        return float("nan"), float("nan")
    s = P.sig68(flat)
    if B <= 0:
        return s, float("nan")
    n = x.shape[0]
    bs = []
    for _ in range(B):
        i = rng.integers(0, n, n)
        xb = x[i]
        xb = xb[np.isfinite(xb)]
        if xb.size >= 10:
            bs.append(P.sig68(xb))
    return s, float(np.std(bs, ddof=1)) if len(bs) > 2 else float("nan")


def stat_row(x):
    x = np.asarray(x, float).ravel()
    x = x[np.isfinite(x)]
    if x.size < 10:
        return dict(n=int(x.size))
    s68 = P.sig68(x)
    med = float(np.median(x))
    return dict(n=int(x.size), mean=float(x.mean()), median=med, rms=float(np.sqrt(np.mean(x ** 2))), sigma68=s68,
                q2p5=float(np.percentile(x, 2.5)), q97p5=float(np.percentile(x, 97.5)),
                tail3=float(np.mean(np.abs(x - med) > 3 * s68)) if s68 > 0 else float("nan"))


CTX = {}


def run_config(job):
    """One (Tp, gas gain, ENC) configuration over all events, using the cached noise of CTX (shared by fork)."""
    tp, g, enc = job
    events, T, NEV, R, t_end, g_nat = CTX["events"], CTX["T"], CTX["NEV"], CTX["R"], CTX["t_end"], CTX["g_nat"]
    a = CTX["args"]
    sc = gas_scale(g, g_nat)
    sig_phys = enc * E_FC
    sig = sig_phys / sc
    thA, labA = thresholds_all(sig_phys)
    thR, labR = thresholds_res(sig_phys)
    nA, nR, nM = len(thA), len(thR), len(MODES)
    cnt = {k: np.zeros((nA, R)) for k in ("U", "V", "either", "both", "both_any", "acc_hits", "both_lead")}
    F = {k: np.full((nR, nM, NEV, R), np.nan, np.float32) for k in ("u", "w", "sizeU", "sizeV", "nclU", "nclV",
                                                                    "nrec", "noise_nb", "qU", "qV")}
    acc_res = np.zeros((nR, nM, NEV, R), bool)
    do_sat = enc in (0.0, 1000.0, 2000.0)
    sat_ref = [i for i, lab in enumerate(labR) if ("B:2fC" in lab or "C:5sigma" in lab)] if do_sat else []
    nS = len(G_EL) * len(VSAT_MV)
    SU = np.full((len(sat_ref), len(SAT_MODES), nS + 1, NEV, R), np.nan, np.float32)
    SW = np.full_like(SU, np.nan)
    SQ = np.zeros_like(SU)
    lead_amp = np.zeros((NEV, R, 2))
    sat_ev = np.zeros((len(G_EL), len(VSAT_MV)))
    sat_ch = np.zeros((len(G_EL), len(VSAT_MV)))
    nch_tot = 0
    for ie, ev in enumerate(events):
        tr = T.iloc[ie]
        cen, det = {}, {}
        for ip, p in enumerate("UV"):
            pl = ev["planes"][p]
            lab = pl["labels"]
            y = pl[f"y{tp}"][:, :t_end + 1].astype(float)
            nch = len(lab)
            nz, base = pl["noise"]
            s = y[None] + sig * nz + base * (a.baseline_sigma_fC / sc)
            rv, rt, cn = records(s, t_end)
            gmax = s[..., :t_end].max(-1)
            lead_lab, lead_pk, _ = pl[f"lead{tp}"]
            near = np.abs(lab - lead_lab) <= 2
            th_n = thA / sc
            hit, _, _ = first_hit(rv[..., None, :], rt[..., None, :], cn[..., None], th_n[None, None, :])
            gen = (hit & near[None, :, None]).any(1).T
            det[p] = (gen, hit.any(1).T)
            cnt[p] += gen
            cnt["acc_hits"] += (hit & ~near[None, :, None]).sum(1).T
            ymax = y.max(1)
            lead_amp[ie, :, ip] = s[:, int(np.argmax(ymax)), :t_end].max(-1) * sc
            nch_tot += nch * R
            for ig, gel in enumerate(G_EL):
                for iv, vs in enumerate(VSAT_MV):
                    sat_ch[ig, iv] += (gmax * sc > vs / gel).sum()
            for i, th in enumerate(thR):
                modes, trig, forced, _ = plane_modes(s, y, lab, rv, rt, cn, gmax, th / sc, tp, t_end, pl["chip_off"])
                for im, m in enumerate(MODES):
                    c, size, ncl, nrec, S, inb = select_cluster(modes[m], lab)
                    cen[(p, i, im)] = c
                    F[f"size{p}"][i, im, ie] = size
                    F[f"ncl{p}"][i, im, ie] = ncl
                    F["nrec"][i, im, ie] = np.nan_to_num(F["nrec"][i, im, ie]) + nrec
                    F[f"q{p}"][i, im, ie] = S * sc
                    if m.startswith("nb"):
                        fz = (modes[m] > 0) & ~trig & (ymax[None, :] < max(sig, 1e-12))
                        F["noise_nb"][i, im, ie] = np.nan_to_num(F["noise_nb"][i, im, ie]) + fz.sum(1)
                    if i in sat_ref and m in SAT_MODES:
                        k, km = sat_ref.index(i), SAT_MODES.index(m)
                        SQ[k, km, 0, ie] += S * sc
                        j = 0
                        for gel in G_EL:
                            for vs in VSAT_MV:
                                j += 1
                                c2, _, _, _, S2, _ = select_cluster(np.minimum(modes[m], vs / gel / sc), lab)
                                cen[(p, i, im, j)] = c2
                                SQ[k, km, j, ie] += S2 * sc
        xU, xV = float(tr.x_U), float(tr.x_V)
        cnt["either"] += det["U"][0] | det["V"][0]
        cnt["both"] += det["U"][0] & det["V"][0]
        cnt["both_any"] += det["U"][1] & det["V"][1]
        cnt["both_lead"] += (min(ev["planes"]["U"][f"lead{tp}"][1], ev["planes"]["V"][f"lead{tp}"][1]) >= thA / sc)[:, None]
        for ig, gel in enumerate(G_EL):
            for iv, vs in enumerate(VSAT_MV):
                sat_ev[ig, iv] += (lead_amp[ie].max(1) > vs / gel).sum()
        for i in range(nR):
            for im in range(nM):
                dU, dV = cen[("U", i, im)] - xU, cen[("V", i, im)] - xV
                F["u"][i, im, ie] = 8.5 * (dV - dU)
                F["w"][i, im, ie] = 0.85 * (dU + dV)
                acc_res[i, im, ie] = np.isfinite(dU) & np.isfinite(dV)
        for k, i in enumerate(sat_ref):
            for km, m in enumerate(SAT_MODES):
                im = MODES.index(m)
                SU[k, km, 0, ie] = F["u"][i, im, ie]
                SW[k, km, 0, ie] = F["w"][i, im, ie]
                for j in range(1, nS + 1):
                    dU, dV = cen[("U", i, im, j)] - xU, cen[("V", i, im, j)] - xV
                    SU[k, km, j, ie] = 8.5 * (dV - dU)
                    SW[k, km, j, ie] = 0.85 * (dU + dV)
    per_cfg_rows, res_rows, sat_rows, amp_rows = [], [], [], []
    for k in range(nA):
        row = dict(tp_ns=tp, gas=gas_label(g), scale=sc, enc_e=enc, sigma_fC=sig_phys, theta_fC=float(thA[k]),
                   theta_native_fC=float(thA[k] / sc),
                   theta_over_sigma=float(thA[k] / sig_phys) if sig_phys > 0 else float("inf"),
                   families=labA[k], n_events=NEV, realizations=R)
        for key in ("U", "V", "either", "both", "both_any", "both_lead"):
            c = cnt[key][k]
            p_, lo, hi = P.wilson(float(c.mean()), NEV)
            row.update({f"{key}_frac": p_, f"{key}_lo68": lo, f"{key}_hi68": hi,
                        f"{key}_real_sd": float(c.std(ddof=1)) / NEV if R > 1 else float("nan")})
        row["accidental_hits_per_event"] = float(cnt["acc_hits"][k].mean()) / NEV
        row["accidental_hits_per_channel"] = float(cnt["acc_hits"][k].sum()) / max(nch_tot, 1)
        if R >= 4:
            h = R // 2
            row["both_frac_first_half"] = float(cnt["both"][k][:h].mean()) / NEV
            row["both_frac_second_half"] = float(cnt["both"][k][h:].mean()) / NEV
        per_cfg_rows.append(row)
    brng = np.random.default_rng(SEED)
    for i in range(nR):
        for im, m in enumerate(MODES):
            row = dict(tp_ns=tp, gas=gas_label(g), scale=sc, enc_e=enc, sigma_fC=sig_phys, theta_fC=float(thR[i]),
                       theta_native_fC=float(thR[i] / sc), families=labR[i], mode=m,
                       accepted_frac=float(acc_res[i, im].mean()))
            for nm in ("u", "w"):
                row.update({f"{nm}_{k2}": v for k2, v in stat_row(F[nm][i, im]).items()})
                row[f"{nm}_sigma68_err"] = boot_sig68(F[nm][i, im].astype(float), a.boot, brng)[1]
            acc = acc_res[i, im]
            for nm in ("sizeU", "sizeV", "nclU", "nclV", "nrec", "noise_nb", "qU", "qV"):
                x = F[nm][i, im][acc]
                x = x[np.isfinite(x)]
                row[f"mean_{nm}"] = float(x.mean()) if x.size else float("nan")
            row["multi_cluster_frac"] = float(np.mean((F["nclU"][i, im][acc] > 1) | (F["nclV"][i, im][acc] > 1))) \
                if acc.any() else float("nan")
            res_rows.append(row)
        common = acc_res[i].all(0)
        for im, m in enumerate(MODES):
            row = dict(tp_ns=tp, gas=gas_label(g), enc_e=enc, theta_fC=float(thR[i]), families=labR[i], mode=m,
                       subset="all_modes_accepted", n_pairs=int(common.sum()))
            for nm in ("u", "w"):
                row.update({f"{nm}_{k2}": v for k2, v in stat_row(np.where(common, F[nm][i, im], np.nan)).items()})
            res_rows.append(row)
    for k, i in enumerate(sat_ref):
        for km, m in enumerate(SAT_MODES):
            j = 0
            for gel in G_EL:
                for vs in VSAT_MV:
                    j += 1
                    du, dw = SU[k, km, j] - SU[k, km, 0], SW[k, km, j] - SW[k, km, 0]
                    ok = np.isfinite(du) & np.isfinite(dw)
                    nn = int(ok.sum())
                    f = lambda x: P.sig68(x[ok]) if nn > 10 else float("nan")
                    sat_rows.append(dict(
                        tp_ns=tp, gas=gas_label(g), enc_e=enc, theta_fC=float(thR[i]), families=labR[i], mode=m,
                        gain_mV_per_fC=gel, vsat_mV=vs, A_sat_fC=vs / gel, n=nn,
                        u_sigma68_unclipped=f(SU[k, km, 0]), u_sigma68_clipped=f(SU[k, km, j]),
                        w_sigma68_unclipped=f(SW[k, km, 0]), w_sigma68_clipped=f(SW[k, km, j]),
                        du_mean=float(np.mean(du[ok])) if nn else float("nan"),
                        dw_mean=float(np.mean(dw[ok])) if nn else float("nan"),
                        du_rms=float(np.sqrt(np.mean(du[ok] ** 2))) if nn else float("nan"),
                        dw_rms=float(np.sqrt(np.mean(dw[ok] ** 2))) if nn else float("nan"),
                        frac_changed=float(np.mean((np.abs(du[ok]) > 1e-9) | (np.abs(dw[ok]) > 1e-9))) if nn else float("nan"),
                        cluster_charge_ratio=float(np.mean(SQ[k, km, j][ok] / SQ[k, km, 0][ok])) if nn else float("nan")))
    la = lead_amp.reshape(-1, 2)
    for ip, p in enumerate("UV"):
        q = np.percentile(la[:, ip], [50, 90, 95, 99])
        row = dict(tp_ns=tp, gas=gas_label(g), enc_e=enc, plane=p, lead_median_fC=q[0], lead_p90_fC=q[1],
                   lead_p95_fC=q[2], lead_p99_fC=q[3], lead_max_fC=float(la[:, ip].max()))
        for ig, gel in enumerate(G_EL):
            for iv, vs in enumerate(VSAT_MV):
                row[f"frac_events_lead_sat_{gel:g}mVfC_{vs:g}mV"] = sat_ev[ig, iv] / (NEV * R)
                row[f"frac_channels_sat_{gel:g}mVfC_{vs:g}mV"] = sat_ch[ig, iv] / max(nch_tot, 1)
        amp_rows.append(row)
    arrays = None
    if a.save_arrays and enc in (1000.0, 2000.0):
        arrays = dict(u=F["u"], w=F["w"], acc=acc_res, theta=thR, labels=np.array(labR), modes=np.array(MODES))
    return (tp, gas_label(g), enc), per_cfg_rows, res_rows, sat_rows, amp_rows, arrays


def cmd_scan(a):
    import pandas as pd
    import multiprocessing as mp
    t0 = time.time()
    out = fresh(a.out)
    tps = [float(x) for x in a.tp.split(",")]
    gases = [g if g == "native" else float(g) for g in a.gas.split(",")]
    encs = [float(x) for x in a.enc.split(",")]
    cap = [float(x) for x in a.enc_cap_pF.split(",")] if a.enc_cap_pF else []
    events, T, g_nat = load_sample(a.run, a.extract, a.expect_events, tps)
    if a.max_events:
        events, T = events[:a.max_events], T.iloc[:a.max_events].reset_index(drop=True)
    NEV, R = len(events), a.realizations
    gates = {}

    def gate(name, ok, detail):
        gates[name] = dict(pass_=bool(ok), detail=detail)
        print(("PASS" if ok else "FAIL") + f" [gate] {name}: {detail}", file=sys.stderr)

    if not np.isfinite(g_nat):
        g_nat = a.g_native
    gate("native gas gain from the extract", a.expect_events == 0 or abs(g_nat - a.g_native) < 1e-6 * a.g_native,
         f"G_native = {g_nat:.6f} (reference {a.g_native:.6f})")
    manifest = dict(version=VERSION, git_commit=V.git_commit(), run=str(Path(a.run).expanduser()),
                    extract=str(Path(a.extract).expanduser()), inputs=V.input_manifest(Path(a.run).expanduser())[1],
                    events=NEV, realizations=R, seed=SEED, tps=tps, gases=[gas_label(g) for g in gases], enc=encs,
                    enc_cap_pF=cap, enc_model=ENC_MODEL, series_fraction=a.series_fraction, common_mode=a.common_mode,
                    baseline_sigma_fC=a.baseline_sigma_fC, vsat_mV=list(VSAT_MV), g_native=g_nat, jobs=a.jobs,
                    noise="white current filtered by the VMM3a response (parallel: h, series: dh/dt), 1 ns grid; the "
                          "same unit-noise draw (seeded per event) is scaled for every gas gain and ENC",
                    hit="first local maximum of signal+noise reaching theta inside the association window",
                    genuine="a hit within +-2 strips of the noiseless lead strip; other hits are accidental",
                    neighbours=dict(nb_gated="immediate geometric neighbours of triggered strips, amplitude = maximum of"
                                             " the neighbour within +-Tp/2 of the triggering strip's peak time",
                                    nb_global="same strips, amplitude = maximum over the whole window (bias check)",
                                    nb_chip="as nb_gated, no neighbour across a 64-channel chip boundary (no "
                                            "inter-chip neighbour link), random strip-to-channel offset per event",
                                    ind_global="triggered strips only, global-maximum amplitude (bias check)"),
                    saturation="recorded amplitudes clipped at V_sat / G_el (physical), peak times unchanged; "
                               "evaluated for ENC 0, 1000, 2000 at 2 fC and 5 sigma")
    for tp in tps:
        tdir = out / f"tp{int(tp)}"
        tdir.mkdir()
        lead_t = shape_all(events, tp)
        t_end = int(math.ceil(lead_t.max() + tp / 2)) + 2
        gate(f"Tp {tp:g}: association window covers every noiseless lead peak", True,
             f"lead peak times max {lead_t.max()} ns -> window [0, {t_end}) ns")
        noise = Noise(tp, t_end + 1, a.series_fraction, a.common_mode)
        for ev in events:                                   # one unit-noise draw per event and plane (cached)
            rng = np.random.default_rng(event_seed(ev["id"], tp))
            chip_off = int(rng.integers(0, CHIP))
            for p in "UV":
                pl = ev["planes"][p]
                n = len(pl["labels"])
                pl["noise"] = (noise.sample(rng, R, n).astype(np.float32), rng.standard_normal((R, n, 1)))
                pl["chip_off"] = chip_off
        enc_list = list(encs) + [round(enc_model(c, tp), 1) for c in cap]
        jobs = [(tp, g, e) for g in gases for e in enc_list]
        CTX.update(events=events, T=T, NEV=NEV, R=R, t_end=t_end, g_nat=g_nat, args=a)
        results = []
        if a.jobs > 1:
            with mp.get_context("fork").Pool(min(a.jobs, len(jobs))) as pool:
                for r in pool.imap_unordered(run_config, jobs):
                    results.append(r)
                    print(f"tp {tp:g} gas {r[0][1]} ENC {r[0][2]:g}: done ({time.time() - t0:.0f} s)", file=sys.stderr)
        else:
            for j in jobs:
                r = run_config(j)
                results.append(r)
                print(f"tp {tp:g} gas {r[0][1]} ENC {r[0][2]:g}: done ({time.time() - t0:.0f} s)", file=sys.stderr)
        results.sort(key=lambda r: (str(r[0][1]), r[0][2]))
        PC = pd.DataFrame([x for r in results for x in r[1]])
        RS = pd.DataFrame([x for r in results for x in r[2]])
        SE = pd.DataFrame([x for r in results for x in r[3]])
        AM = pd.DataFrame([x for r in results for x in r[4]])
        for r in results:
            if r[5] is not None:
                np.savez_compressed(tdir / f"arrays_{r[0][1]}_enc{int(r[0][2])}.npz", events=np.array([e["id"] for e in events]),
                                    **r[5])
        if tp == 200.0 and NEV == 977 and "native" in [gas_label(g) for g in gases] and 0.0 in encs:
            z = PC[(PC.gas == "native") & (PC.enc_e == 0)]
            got = []
            for v, ref in zip(TH_A_MV, ((299, 302, 319, 282), (131, 126, 140, 117), (72, 66, 74, 64))):
                r = z[np.isclose(z.theta_fC, v / 3.0)].iloc[0]
                got.append((v, tuple(int(round(r[f"{k}_frac"] * NEV)) for k in ("U", "V", "either", "both")), ref))
            gate("noiseless counts reproduce the validated VMM replay (40/60/80 mV at 3 mV/fC)",
                 all(g4 == ref for _, g4, ref in got), "; ".join(f"{v:g} mV {g4} expected {ref}" for v, g4, ref in got))
        z = PC[PC.enc_e == 0]
        if len(z):
            gate(f"Tp {tp:g}: noiseless genuine both = both lead strips above threshold",
                 bool(np.allclose(z.both_frac, z.both_lead_frac)), "genuine detection reduces to the lead strip without noise")
        mono = all(bool(np.all(np.diff(zz.sort_values("theta_fC").both_frac.to_numpy()) <= 1e-12))
                   for _, zz in PC.groupby(["gas", "enc_e"]))
        gate(f"Tp {tp:g}: both-plane acceptance falls with threshold in every configuration", mono, "monotone")
        z = RS[RS["subset"].isna() & (RS.enc_e == 0)]
        if len(z):
            piv = z.pivot_table(index=["gas", "theta_fC"], columns="mode", values="accepted_frac")
            gate(f"Tp {tp:g}: neighbour recording never changes acceptance (noiseless)",
                 bool(np.allclose(piv.to_numpy(), piv[["ind"]].to_numpy())), "accepted fractions identical across modes")
        PC.to_csv(tdir / "acceptance.csv", index=False)
        RS.to_csv(tdir / "resolution.csv", index=False)
        SE.to_csv(tdir / "saturation_effects.csv", index=False)
        AM.to_csv(tdir / "amplitudes.csv", index=False)
        for ev in events:
            for pl in ev["planes"].values():
                pl.pop(f"y{tp}", None)
                pl.pop("noise", None)
        json.dump(dict(t_end_ns=t_end, lead_peak_time_max_ns=int(lead_t.max()), enc_list=enc_list,
                       rice_nu0_per_ns=noise.rice_nu0()), open(tdir / "tp_info.json", "w"), indent=1)
    manifest["gates"] = gates
    manifest["wall_s"] = time.time() - t0
    (out / "manifest.json").write_text(json.dumps(manifest, indent=1, default=str))
    bad = [k for k, v in gates.items() if not v["pass_"]]
    print(f"SCAN done ({time.time() - t0:.0f} s) -> {out}" + (f"; FAILED gates: {bad}" if bad else ""), file=sys.stderr)
    if bad:
        sys.exit(1)


# ------------------------------------------------------------------------------------------------ noise-only
def cmd_noise(a):
    import pandas as pd
    out = fresh(a.out)
    rows, ac_rows, conv = [], [], []
    gates = {}
    for tp in [float(x) for x in a.tp.split(",")]:
        for fs in [float(x) for x in a.series_fraction.split(",")]:
            T = int(a.window_us * 1000)
            N = Noise(tp, T, fs, 0.0)
            rng = np.random.default_rng(event_seed("noise-only", tp, int(fs * 1000)))
            nu0 = N.rice_nu0()
            ups = {k: 0 for k in np.arange(1.0, 7.01, 0.5)}
            sq, n_s = 0.0, 0
            lags = np.array([0, 1, 2, 5, 10, 20, 50, 100, 200, 400])
            lags = lags[lags < T // 4]
            acs = np.zeros(len(lags))
            blocks = []
            for b in range(a.traces // 50):
                x = N.sample(rng, 50, 1)[:, 0]                                         # (50, T), unit variance
                sq += float((x ** 2).sum())
                n_s += x.size
                for k in ups:
                    c = (x[:, 1:] >= k) & (x[:, :-1] < k)
                    ups[k] += int(c.sum())
                acs += np.array([float((x[:, :T - l] * x[:, l:]).mean()) for l in lags])
                blocks.append(int(((x[:, 1:] >= 4.0) & (x[:, :-1] < 4.0)).sum()))
            acs /= (a.traces // 50)
            rms = math.sqrt(sq / n_s)
            dur_ns = a.traces * (T - 1)
            th = N.autocorr(lags)
            for l, m_, t_ in zip(lags, acs, th):
                ac_rows.append(dict(tp_ns=tp, series_fraction=fs, lag_ns=int(l), measured=m_, analytic=t_))
            for k, c in ups.items():
                rate = c / dur_ns
                rice = nu0 * math.exp(-k * k / 2)
                rows.append(dict(tp_ns=tp, series_fraction=fs, k_sigma=float(k), crossings=c,
                                 rate_per_us_sim=rate * 1e3, rate_per_us_rice=rice * 1e3,
                                 ratio=rate / rice if rice > 0 else float("nan"),
                                 rel_stat_err=1 / math.sqrt(c) if c > 0 else float("nan")))
            cb = np.cumsum(blocks) / (np.arange(1, len(blocks) + 1) * 50 * (T - 1))
            conv.append(dict(tp_ns=tp, series_fraction=fs, rate4_first_10pct=float(cb[max(len(cb) // 10 - 1, 0)]) * 1e3,
                             rate4_half=float(cb[len(cb) // 2 - 1]) * 1e3, rate4_all=float(cb[-1]) * 1e3))
            ok_rms = abs(rms - 1) < 0.01
            r3 = [r for r in rows if r["tp_ns"] == tp and r["series_fraction"] == fs and r["k_sigma"] == 3.0][0]
            ok_rice = abs(r3["ratio"] - 1) < max(0.1, 4 * r3["rel_stat_err"])
            gates[f"Tp {tp:g} fs {fs:g}: unit rms"] = dict(pass_=ok_rms, detail=f"rms {rms:.4f}")
            gates[f"Tp {tp:g} fs {fs:g}: Rice rate at 3 sigma"] = dict(pass_=ok_rice, detail=f"sim/Rice {r3['ratio']:.3f}")
            ac_ok = np.max(np.abs(acs - th)) < 0.03
            gates[f"Tp {tp:g} fs {fs:g}: autocorrelation = analytic"] = dict(pass_=bool(ac_ok),
                                                                            detail=f"max |diff| {np.max(np.abs(acs - th)):.4f}")
            print(f"tp {tp:g} fs {fs:g}: rms {rms:.4f}, nu0 {nu0 * 1e3:.3f}/us, 3sigma sim/Rice {r3['ratio']:.3f}",
                  file=sys.stderr)
    for k, v in gates.items():
        print(("PASS" if v["pass_"] else "FAIL") + f" [gate] {k}: {v['detail']}", file=sys.stderr)
    pd.DataFrame(rows).to_csv(out / "crossing_rates.csv", index=False)
    pd.DataFrame(ac_rows).to_csv(out / "autocorrelation.csv", index=False)
    pd.DataFrame(conv).to_csv(out / "convergence.csv", index=False)
    (out / "manifest.json").write_text(json.dumps(dict(version=VERSION, gates=gates, traces=a.traces,
                                                       window_us=a.window_us, seed=SEED), indent=1))
    if not all(v["pass_"] for v in gates.values()):
        sys.exit(1)


def accidental_table(nu0_per_ns, sigma_fC, theta_fC, window_ns, n_strips):
    """Rice upward crossings: per-channel rate and expected accidental hits per plane in the association window."""
    rate = nu0_per_ns * math.exp(-0.5 * (theta_fC / sigma_fC) ** 2) if sigma_fC > 0 else 0.0
    return rate * 1e6, rate * window_ns * n_strips          # kHz per channel, hits per plane per window


# ------------------------------------------------------------------------------------------------ binning
def cmd_binning(a):
    """The archive stores 10 ns bin-averaged currents. Bound the effect on the shaped lead peak by redistributing each
    bin's charge: piecewise constant (archive convention), all at the bin start, all at the bin end, all at the centre,
    and piecewise linear between bin centres (integral-preserving). Output-mesh convergence does not test this."""
    import pandas as pd
    out = fresh(a.out)
    M = V.repo_reader()
    R = M.Run(Path(a.run).expanduser())
    acc = R.accepted()
    if a.max_events:
        acc = acc.iloc[:a.max_events]
    tps = [float(x) for x in a.tp.split(",")]
    rows = []
    for row in acc.itertuples(index=False):
        w = R.waves(row)
        for p in "UV":
            lab, I, E = w[p]
            cur = I + E                                                    # fC/ns, 700 x 10 ns
            q = cur * V.DT                                                 # fC per bin
            nb = cur.shape[1]
            T = nb * 10 + 1
            for tp in tps:
                t = np.arange(T + 1, dtype=float)
                h = V.vmm_impulse(t, tp)                                   # unit peak per fC, sampled at integer ns
                n = 1 << int(math.ceil(math.log2(2 * T)))
                Fh = np.fft.rfft(h, n)
                res = {}
                x = np.zeros((cur.shape[0], T))
                x[:, np.arange(nb) * 10 + 5] += q
                res["centre"] = np.fft.irfft(np.fft.rfft(x, n) * Fh, n)[:, :T]
                rng = np.random.default_rng(event_seed(row.id, tp, 99))
                for k in range(5):                  # each bin's charge at an independent random time inside the bin
                    x = np.zeros((cur.shape[0], T))
                    pos = rng.integers(0, 10, (cur.shape[0], nb))
                    np.add.at(x, (np.repeat(np.arange(cur.shape[0]), nb), (np.arange(nb)[None, :] * 10 + pos).ravel()),
                              q.ravel())
                    res[f"random{k}"] = np.fft.irfft(np.fft.rfft(x, n) * Fh, n)[:, :T]
                _, y = V.shape_binned(cur, V.vmm_step, "vmm", tp, 1.0)
                res["constant"] = y
                # piecewise linear: current at bin centres, linear in between, rescaled per bin to keep its charge
                tc = (np.arange(nb) + 0.5) * 10
                tt = np.arange(nb * 10) + 0.5
                lin = np.stack([np.interp(tt, tc, c) for c in cur])
                bsum = lin.reshape(cur.shape[0], nb, 10).sum(-1)
                with np.errstate(invalid="ignore", divide="ignore"):
                    fac = np.where(np.abs(bsum) > 1e-30, q / bsum, 0.0)
                lin = (lin.reshape(cur.shape[0], nb, 10) * fac[..., None]).reshape(cur.shape[0], -1)
                x = np.zeros((cur.shape[0], T))
                x[:, :nb * 10] = lin
                hm = V.vmm_impulse(np.arange(T + 1) + 0.5, tp)
                res["linear"] = np.fft.irfft(np.fft.rfft(x, n) * np.fft.rfft(hm, n), n)[:, :T]
                pk = {k: v.max(1) for k, v in res.items()}
                L = int(np.argmax(pk["constant"]))
                r = dict(event=row.id, plane=p, tp_ns=tp, lead_constant=float(pk["constant"][L]))
                for k in ["centre", "linear"] + [f"random{i}" for i in range(5)]:
                    r[f"lead_{k}"] = float(pk[k][L])
                    r[f"rel_{k}"] = float(pk[k][L] / pk["constant"][L] - 1)
                rr = np.array([pk[f"random{i}"][L] for i in range(5)])
                r["random_spread_rel"] = float(rr.std(ddof=1) / pk["constant"][L])
                r["lead_random_min"], r["lead_random_max"] = float(rr.min()), float(rr.max())
                rows.append(r)
    D = pd.DataFrame(rows)
    D.to_csv(out / "binning_per_plane.csv", index=False)
    S = []
    for tp, g in D.groupby("tp_ns"):
        r = dict(tp_ns=tp, planes=len(g))
        for k in ["centre", "linear", "random0"]:
            x = g[f"rel_{k}"]
            r.update({f"{k}_mean": float(x.mean()), f"{k}_rms": float(np.sqrt((x ** 2).mean())),
                      f"{k}_p99_abs": float(np.percentile(np.abs(x), 99))})
        r["random_spread_rel_rms"] = float(np.sqrt((g.random_spread_rel ** 2).mean()))
        r["random_spread_rel_p99"] = float(np.percentile(g.random_spread_rel, 99))
        for qq in (1.0, 2.0, 3.0):
            r[f"lead_detect_change_{qq:g}fC_linear"] = int(((g.lead_constant >= qq) != (g.lead_linear >= qq)).sum())
            r[f"lead_detect_change_{qq:g}fC_random_any"] = int(((g.lead_random_min < qq) & (g.lead_random_max >= qq)).sum())
        S.append(r)
    pd.DataFrame(S).to_csv(out / "binning_summary.csv", index=False)
    print(pd.DataFrame(S).round(4).to_string(), file=sys.stderr)


# ------------------------------------------------------------------------------------------------ v_eff closure
def lsq(y, X):
    m = np.isfinite(y) & np.all(np.isfinite(X), 1)
    if m.sum() <= X.shape[1] + 2:
        return np.full(X.shape[1], np.nan), np.full(X.shape[1], np.nan), int(m.sum())
    b, *_ = np.linalg.lstsq(X[m], y[m], rcond=None)
    r = y[m] - X[m] @ b
    s2 = r @ r / (m.sum() - X.shape[1])
    cov = s2 * np.linalg.pinv(X[m].T @ X[m])
    return b, np.sqrt(np.diag(cov)), int(m.sum())


def cmd_veff(a):
    """v_eff sign closure on the unthresholded VMM peaks of the 977 muons (micro977/per_event.csv)."""
    import pandas as pd
    out = fresh(a.out)
    d = pd.read_csv(Path(a.per_event).expanduser())
    ext = Path(a.extract).expanduser()
    dU = (d.unthr_cen_U - d.x_U).to_numpy()
    dV = (d.unthr_cen_V - d.x_V).to_numpy()
    dw, du = d.dw_dv.to_numpy(), d.du_dv.to_numpy()
    tan, pitch = 0.1, 1.7
    gw, gu = dw / pitch, tan * du / pitch               # strip shift per mm of v from w-tilt and from u-tilt
    one = np.ones(len(d))
    # avalanche-position prediction from the extract (charge-weighted strip coordinate of the avalanches)
    PU, PV, vq, wq = [], [], [], []
    for eid in d.event:
        f = ext / f"{eid}.moments.csv"
        pr = ext / f"{eid}.primaries.csv"
        if not f.exists():
            PU.append(np.nan); PV.append(np.nan); vq.append(np.nan); wq.append(np.nan)
            continue
        m = pd.read_csv(f)
        N = m.N_fC.to_numpy(float)
        ok = np.isfinite(N) & (N > 0) & np.isfinite(m.D_U_mm) & np.isfinite(m.D_V_mm)
        if not ok.any():
            PU.append(np.nan); PV.append(np.nan); vq.append(np.nan); wq.append(np.nan)
            continue
        PU.append(float(m.base_U.iloc[0] + (N[ok] * m.D_U_mm[ok]).sum() / N[ok].sum() / pitch))
        PV.append(float(m.base_V.iloc[0] + (N[ok] * m.D_V_mm[ok]).sum() / N[ok].sum() / pitch))
        if pr.exists():
            q = pd.read_csv(pr)
            n2 = q.N_fC.to_numpy(float)
            k = np.isfinite(n2) & (n2 > 0)
            vq.append(float((n2[k] * q.v0_mm[k]).sum() / n2[k].sum()) if k.any() else np.nan)
            wq.append(float((n2[k] * (q.w0_mm[k] + q.dw_mm[k])).sum() / n2[k].sum()) if k.any() else np.nan)
        else:
            vq.append(np.nan); wq.append(np.nan)
    PU, PV, vq, wq = map(np.array, (PU, PV, vq, wq))
    rows = []

    def add(label, y, X, names, mask=None):
        mm = np.ones(len(y), bool) if mask is None else mask
        b, e, n = lsq(np.where(mm, y, np.nan), X)
        rows.append(dict(fit=label, n=n, **{f"{k}": float(v) for k, v in zip(names, b)},
                         **{f"{k}_err": float(v) for k, v in zip(names, e)}))

    C, D = (dU + dV) / 2, (dV - dU) / 2
    add("U: dU vs g_U through origin (as reported)", dU, np.c_[d.g_U], ["v_eff_mm"])
    add("V: dV vs g_V through origin (as reported)", dV, np.c_[d.g_V], ["v_eff_mm"])
    add("U: with free intercept", dU, np.c_[one, d.g_U], ["c_strips", "v_eff_mm"])
    add("V: with free intercept", dV, np.c_[one, d.g_V], ["c_strips", "v_eff_mm"])
    add("U: separate w-tilt and u-tilt terms", dU, np.c_[one, gw, -gu], ["c_strips", "v_w_mm", "v_u_mm"])
    add("V: separate w-tilt and u-tilt terms", dV, np.c_[one, gw, gu], ["c_strips", "v_w_mm", "v_u_mm"])
    add("common (U+V)/2 vs w-tilt, u-tilt", C, np.c_[one, gw, gu], ["c_strips", "common_w_mm", "common_u_mm"])
    add("difference (V-U)/2 vs w-tilt, u-tilt", D, np.c_[one, gw, gu], ["c_strips", "diff_w_mm", "diff_u_mm"])
    for nm, m in (("dw/dv > 0", dw > 0), ("dw/dv < 0", dw < 0)):
        add(f"common vs w-tilt, {nm}", C, np.c_[one, gw], ["c_strips", "common_w_mm"], m)
        add(f"difference vs w-tilt, {nm}", D, np.c_[one, gw], ["c_strips", "diff_w_mm"], m)
    for nm, m in (("du/dv > 0", du > 0), ("du/dv < 0", du < 0)):
        add(f"difference vs u-tilt, {nm}", D, np.c_[one, gu], ["c_strips", "diff_u_mm"], m)
    # mirrored trajectories: residual of a track with slope s vs the mirror -s, binned
    for lo, hi in ((0, 0.5), (0.5, 1.0), (1.0, 1.6)):
        m = (d.abs_d_anode_mm >= lo) & (d.abs_d_anode_mm < hi)
        add(f"common vs w-tilt, |d_anode| {lo}-{hi} mm", C, np.c_[one, gw], ["c_strips", "common_w_mm"], m.to_numpy())
        add(f"difference vs w-tilt, |d_anode| {lo}-{hi} mm", D, np.c_[one, gw], ["c_strips", "diff_w_mm"], m.to_numpy())
    for lo, hi in ((0, 0.125), (0.125, 0.25), (0.25, 0.375), (0.375, 0.51)):
        m = (np.abs(d.phase_U) >= lo) & (np.abs(d.phase_U) < hi)
        add(f"common vs w-tilt, |phase_U| {lo}-{hi}", C, np.c_[one, gw], ["c_strips", "common_w_mm"], m.to_numpy())
    add("common vs w-tilt with signed-anode interaction", C, np.c_[one, gw, d.d_anode_mm * gw],
        ["c_strips", "common_w_mm", "d_anode_x_gw"])
    # robustness: least squares is pulled by a few large-residual muons (delta electrons); clipped fits, restricted
    # slopes and the Theil-Sen median pairwise slope (all in mm of shift per unit dw/dv)
    def s68(x):
        lo_, hi_ = np.percentile(x[np.isfinite(x)], [15.865, 84.135])
        return 0.5 * (hi_ - lo_)
    rrng = np.random.default_rng(SEED)
    out_mask = {}
    for nm, y in (("common", C * pitch), ("difference", D * pitch)):
        for k in (5.0, 3.0):
            r_ = y - np.nanmedian(y)
            m = np.abs(r_) < k * s68(y)
            out_mask[(nm, k)] = ~m
            add(f"{nm} (mm) vs dw/dv, |residual| < {k:g} sigma68 ({int(m.sum())} kept)", y, np.c_[one, dw], ["c_mm", "slope_mm"], m)
        add(f"{nm} (mm) vs dw/dv, |dw/dv| < 0.35", y, np.c_[one, dw], ["c_mm", "slope_mm"], np.abs(dw) < 0.35)
        i, j = rrng.integers(0, len(y), 400000), rrng.integers(0, len(y), 400000)
        ok_ = (np.abs(dw[i] - dw[j]) > 0.02) & np.isfinite(y[i]) & np.isfinite(y[j])
        ts = (y[i] - y[j])[ok_] / (dw[i] - dw[j])[ok_]
        rows.append(dict(fit=f"{nm} (mm) vs dw/dv, Theil-Sen median pairwise slope", n=int(len(y)),
                         slope_mm=float(np.median(ts))))
    big = out_mask[("common", 3.0)]
    rows.append(dict(fit="muons with |common residual| > 3 sigma68", n=int(big.sum()),
                     frac_dw_positive=float(np.mean(dw[big] > 0)),
                     mean_vq_mm=float(np.nanmean(vq[big])) if np.isfinite(vq).any() else float("nan"),
                     mean_vq_mm_others=float(np.nanmean(vq[~big])) if np.isfinite(vq).any() else float("nan"),
                     mean_charge_fC=float(d.charge_fC[big].mean()), mean_charge_fC_others=float(d.charge_fC[~big].mean())))
    # avalanche positions: residual = (P - x) [where the avalanches are] + (cen - P) [induction]
    if np.isfinite(PU).sum() > 50:
        aU, aV = PU - d.x_U.to_numpy(), PV - d.x_V.to_numpy()
        iU, iV = d.unthr_cen_U.to_numpy() - PU, d.unthr_cen_V.to_numpy() - PV
        add("avalanche part, common", (aU + aV) / 2, np.c_[one, gw, gu], ["c_strips", "common_w_mm", "common_u_mm"])
        add("avalanche part, difference", (aV - aU) / 2, np.c_[one, gw, gu], ["c_strips", "diff_w_mm", "diff_u_mm"])
        add("induction part, common", (iU + iV) / 2, np.c_[one, gw, gu], ["c_strips", "common_w_mm", "common_u_mm"])
        add("induction part, difference", (iV - iU) / 2, np.c_[one, gw, gu], ["c_strips", "diff_w_mm", "diff_u_mm"])
        for nm_, y_ in (("avalanche part, common", (aU + aV) / 2), ("induction part, common", (iU + iV) / 2),
                        ("avalanche part, difference", (aV - aU) / 2), ("induction part, difference", (iV - iU) / 2)):
            r_ = y_ - np.nanmedian(y_)
            lo_, hi_ = np.nanpercentile(y_, [15.865, 84.135])
            add(f"{nm_}, |residual| < 3 sigma68", y_, np.c_[one, gw], ["c_strips", "slope_mm"],
                np.abs(r_) < 1.5 * (hi_ - lo_))
    if np.isfinite(vq).sum() > 50:
        rows.append(dict(fit="charge-weighted mean v of the ionisation (mm), mean over muons", n=int(np.isfinite(vq).sum()),
                         value=float(np.nanmean(vq)), value_err=float(np.nanstd(vq) / math.sqrt(np.isfinite(vq).sum()))))
        add("common residual (mm in w) vs dw/dv x <v>_q (slope 1 expected if ionisation explains it)",
            0.85 * 2 * C, np.c_[one, dw * vq], ["c_mm", "slope"])
        wmid_rel = 0.5 * (d.dw_dv.to_numpy() * 6.0)                   # w_mid - w_in for v from -3 to +3
        add("w of avalanches - w_mid (mm) vs dw/dv", wq - wmid_rel, np.c_[one, dw], ["c_mm", "v_eff_from_avalanches_mm"])
    # centroid bias (S-curve) vs strip phase, unthresholded and nominal thresholds
    prof = []
    edges = np.linspace(-0.5, 0.5, 11)
    for p, cen, x, ph in (("U", d.unthr_cen_U, d.x_U, d.phase_U), ("V", d.unthr_cen_V, d.x_V, d.phase_V)):
        r_ = (cen - x).to_numpy()
        for lo, hi in zip(edges[:-1], edges[1:]):
            m = (ph >= lo) & (ph < hi)
            prof.append(dict(plane=p, phase_lo=lo, phase_hi=hi, n=int(m.sum()), mean_residual_strips=float(np.mean(r_[m])),
                             err=float(np.std(r_[m]) / math.sqrt(max(m.sum(), 1)))))
    for col in [c for c in d.columns if c.startswith("res_u_mm_") and c.endswith("_ind")]:
        tag_ = col[len("res_u_mm_"):]
        for lo, hi in zip(edges[:-1], edges[1:]):
            m = (d.phase_U >= lo) & (d.phase_U < hi)
            prof.append(dict(plane=f"w_{tag_}", phase_lo=lo, phase_hi=hi, n=int(np.isfinite(d[f"res_w_mm_{tag_}"][m]).sum()),
                             mean_residual_strips=float(np.nanmean(d[f"res_w_mm_{tag_}"][m]) / 1.7) if m.any() else np.nan,
                             err=float(np.nanstd(d[f"res_w_mm_{tag_}"][m]) / 1.7 / math.sqrt(max(m.sum(), 1)))))
    R = pd.DataFrame(rows)
    R.to_csv(out / "veff_closure.csv", index=False)
    pd.DataFrame(prof).to_csv(out / "centroid_bias_vs_phase.csv", index=False)
    pd.DataFrame(dict(event=d.event, dU=dU, dV=dV, common=C, diff=D, PU=PU, PV=PV, vq=vq, wq=wq)).to_csv(
        out / "veff_per_event.csv", index=False)
    with_pd = R.copy()
    print(with_pd.round(4).to_string(), file=sys.stderr)
    veff_plots(out, d, C, D, gw, gu)


# ------------------------------------------------------------------------------------------------ plots & summary
def style(plt):
    P.style(plt)
    plt.rcParams.update({"axes.titlesize": 13, "axes.titleweight": "bold", "axes.titlecolor": "black"})


def save(fig, out, name):
    for ext in ("png", "pdf"):
        fig.savefig(out / f"{name}.{ext}", dpi=150, bbox_inches="tight")


def veff_plots(out, d, C, D, gw, gu):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    style(plt)
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    tw = d.dw_dv.to_numpy()
    bins = np.linspace(-0.6, 0.6, 13)
    for k, (y, nm, col) in enumerate(((C, "common (U+V)/2", "black"), (D, "difference (V-U)/2", "#C62828"))):
        xc, ym, ye = [], [], []
        for lo, hi in zip(bins[:-1], bins[1:]):
            m = (tw >= lo) & (tw < hi) & np.isfinite(y)
            if m.sum() > 5:
                xc.append(0.5 * (lo + hi)); ym.append(np.mean(y[m]) * 1.7); ye.append(np.std(y[m]) * 1.7 / math.sqrt(m.sum()))
        ax[k].errorbar(xc, ym, ye, fmt="o", color=col, ms=4, capsize=2)
        ax[k].axhline(0, color="grey", lw=0.8)
        ax[k].set_xlabel("track slope dw/dv")
        ax[k].set_ylabel(f"{nm} residual (mm)")
        ax[k].set_title(nm)
    save(fig, out, "veff_common_difference")
    plt.close(fig)


def cmd_summary(a):
    """Operating-point table: for each gas gain, electronics gain and ENC at Tp 200 ns, the thresholds available in
    every family, with acceptance, noise occupancy, saturation, channels per muon and resolution."""
    import pandas as pd
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    style(plt)
    scans = [Path(x).expanduser() for x in a.scan]
    out = fresh(a.out)
    man = {str(sc_): json.loads((sc_ / "manifest.json").read_text()).get("gates") for sc_ in scans}
    tdirs = {}
    for sc_ in scans:
        for td_ in sorted(sc_.glob("tp*")):
            tdirs.setdefault(float(td_.name[2:]), td_)
    rows = []
    figs = out / "figures"
    figs.mkdir()
    for tp, tdir in sorted(tdirs.items()):
        A = pd.read_csv(tdir / "acceptance.csv")
        RS = pd.read_csv(tdir / "resolution.csv")
        RS = RS[RS["subset"].isna()] if "subset" in RS else RS
        AM = pd.read_csv(tdir / "amplitudes.csv")
        info = json.loads((tdir / "tp_info.json").read_text())
        nu0 = info["rice_nu0_per_ns"]
        win = info["t_end_ns"]
        for (g, enc), z in A.groupby(["gas", "enc_e"]):
            sig = enc * E_FC
            am = AM[(AM.gas == g) & (AM.enc_e == enc)]
            for gel in G_EL:
                for _, r in z.iterrows():
                    th_mV = r.theta_fC * gel
                    fams = r.families
                    kHz, acc_plane = accidental_table(nu0, sig, r.theta_fC, win, a.n_strips)
                    rr = RS[(RS.gas == g) & (RS.enc_e == enc) & np.isclose(RS.theta_fC, r.theta_fC) & (RS["mode"] == "nb_gated")]
                    ri = RS[(RS.gas == g) & (RS.enc_e == enc) & np.isclose(RS.theta_fC, r.theta_fC) & (RS["mode"] == "ind")]
                    sat_ev = float(am[f"frac_events_lead_sat_{gel:g}mVfC_1040mV"].mean()) if len(am) else float("nan")
                    rows.append(dict(tp_ns=tp, gas=g, enc_e=enc, gain_mV_per_fC=gel, theta_fC=r.theta_fC,
                                     theta_native_fC=r.theta_native_fC, theta_mV=th_mV, theta_over_sigma=r.theta_over_sigma,
                                     families=fams, both=r.both_frac, both_lo68=r.both_lo68, both_hi68=r.both_hi68,
                                     noise_rate_kHz_per_channel=kHz, accidental_hits_per_plane_window=acc_plane,
                                     sim_accidental_hits_per_channel=r.accidental_hits_per_channel,
                                     sat_event_frac_1040mV=sat_ev,
                                     u_sigma68_nb=float(rr.u_sigma68.iloc[0]) if len(rr) else float("nan"),
                                     w_sigma68_nb=float(rr.w_sigma68.iloc[0]) if len(rr) else float("nan"),
                                     u_sigma68_ind=float(ri.u_sigma68.iloc[0]) if len(ri) else float("nan"),
                                     w_sigma68_ind=float(ri.w_sigma68.iloc[0]) if len(ri) else float("nan"),
                                     channels_per_muon_nb=float(rr.mean_nrec.iloc[0]) if len(rr) else float("nan")))
    S = pd.DataFrame(rows)
    # a threshold is "usable" at a given electronics gain when it is one of that gain's families (B, C, or a mV
    # setting at that gain) and at least 5 sigma (or noiseless)
    def usable(r):
        f = r.families
        mine = any(t.startswith(("B:", "B+:", "C:")) for t in f.split(";")) or f"@{r.gain_mV_per_fC:g}" in f
        return mine and (r.enc_e == 0 or r.theta_over_sigma >= a.min_k)
    S["usable"] = S.apply(usable, axis=1)
    S.to_csv(out / "operating_points_all.csv", index=False)
    best = []
    for target in (0.95, 0.99):
        z = S[S.usable & (S.both_lo68 >= target) & (S.sat_event_frac_1040mV <= a.max_sat)]
        for key, g in z.groupby(["tp_ns", "gas", "enc_e", "gain_mV_per_fC"]):
            g = g.sort_values(["u_sigma68_nb", "noise_rate_kHz_per_channel"], na_position="last")
            r = g.iloc[0].to_dict()
            r["target"] = target
            best.append(r)
    B = pd.DataFrame(best)
    B.to_csv(out / "operating_points_feasible.csv", index=False)
    # ---- figures (Tp 200 unless absent)
    tp0 = 200.0 if 200.0 in tdirs else min(tdirs)
    A = pd.read_csv(tdirs[tp0] / "acceptance.csv")
    cols = {"native": "black", "50000": "#2E7D32", "60000": "#1F5FBF", "70000": "#E08A00", "80000": "#7B3FA0"}
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.6), sharey=True)
    for ax, enc in zip(axs, (1000.0, 2000.0)):
        for g, z in A[A.enc_e == enc].groupby("gas"):
            z = z.sort_values("theta_fC")
            ax.errorbar(z.theta_fC, z.both_frac, [z.both_frac - z.both_lo68, z.both_hi68 - z.both_frac], fmt="-o", ms=3,
                        color=cols.get(str(g), "grey"), label=f"gas gain {g}")
        for k in TH_K:
            ax.axvline(k * enc * E_FC, color="grey", ls=":", lw=1)
        ax.axhline(0.95, color="grey", lw=0.6)
        ax.axhline(0.99, color="grey", lw=0.6)
        ax.set_xscale("log")
        ax.set_xlabel("physical input threshold (fC)")
        ax.set_title(f"ENC = {enc:.0f} e (dotted: 4, 5, 6 sigma)")
    axs[0].set_ylabel("both-plane acceptance (simulated)")
    if axs[0].get_legend_handles_labels()[0]:
        axs[0].legend(frameon=False, fontsize=9)
    save(fig, figs, "01_acceptance_vs_threshold_enc1000_2000")
    plt.close(fig)
    # resolution vs threshold, modes, ENC 2000 native
    RS = pd.read_csv(tdirs[tp0] / "resolution.csv")
    RS = RS[RS["subset"].isna()] if "subset" in RS else RS
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.6))
    for enc, ls in ((0.0, ":"), (1000.0, "--"), (2000.0, "-")):
        for m, col in (("ind", "black"), ("nb_gated", "#C62828"), ("nb_global", "#1F5FBF")):
            z = RS[(RS.gas == "native") & (RS.enc_e == enc) & (RS["mode"] == m)].sort_values("theta_fC")
            if len(z) == 0:
                continue
            for k, c in enumerate(("u", "w")):
                axs[k].plot(z.theta_fC, z[f"{c}_sigma68"], ls=ls, color=col, marker="o", ms=3,
                            label=f"{m}, ENC {enc:.0f}" if k == 0 else None)
    for k, c in enumerate(("u", "w")):
        axs[k].set_xscale("log")
        axs[k].set_xlabel("physical input threshold (fC)")
        axs[k].set_ylabel(f"sigma68 of {c} residual (mm)")
        axs[k].set_title(f"{c} resolution, native gas gain, Tp {tp0:g} ns")
    if axs[0].get_legend_handles_labels()[0]:
        axs[0].legend(frameon=False, fontsize=8)
    save(fig, figs, "02_resolution_vs_threshold_modes")
    plt.close(fig)
    # amplitude distribution vs saturation (lead strip quantiles per gas, ENC 0)
    AM = pd.read_csv(tdirs[tp0] / "amplitudes.csv")
    fig, ax = plt.subplots(figsize=(7, 4.6))
    z = AM[(AM.enc_e == 0) & (AM.plane == "U")]
    for gel, col in zip(G_EL, ("#000000", "#555555", "#2E7D32", "#1F5FBF", "#E08A00", "#C62828")):
        ax.plot([str(g) for g in z.gas], z.lead_p99_fC * gel, "-o", color=col, label=f"P99 x {gel:g} mV/fC")
    ax.axhline(1040, color="black", ls="--", lw=1)
    ax.text(0.02, 1060, "1040 mV: 1200 mV maximum - 160 mV baseline", fontsize=8)
    ax.set_yscale("log")
    ax.set_xlabel("gas gain")
    ax.set_ylabel("lead-strip peak, P99 (mV above baseline)")
    ax.legend(frameon=False, fontsize=8)
    save(fig, figs, "03_lead_amplitude_vs_saturation")
    plt.close(fig)
    # amplitude table in mV for every electronics gain (lead strip, physical charge x gain)
    am_rows = []
    for _, r in AM.iterrows():
        for gel in G_EL:
            am_rows.append(dict(tp_ns=tp0, gas=r.gas, enc_e=r.enc_e, plane=r.plane, gain_mV_per_fC=gel,
                                median_mV=r.lead_median_fC * gel, p90_mV=r.lead_p90_fC * gel, p95_mV=r.lead_p95_fC * gel,
                                p99_mV=r.lead_p99_fC * gel, max_mV=r.lead_max_fC * gel,
                                frac_events_lead_above_1040mV=r[f"frac_events_lead_sat_{gel:g}mVfC_1040mV"],
                                frac_events_lead_above_800mV=r[f"frac_events_lead_sat_{gel:g}mVfC_800mV"],
                                frac_channels_above_1040mV=r[f"frac_channels_sat_{gel:g}mVfC_1040mV"]))
    pd.DataFrame(am_rows).to_csv(out / "amplitudes_mV.csv", index=False)
    # neighbour modes on identical subsets (ENC 2000, native)
    RA = pd.read_csv(tdirs[tp0] / "resolution.csv")
    sub = RA[(RA["subset"] == "all_modes_accepted") & (RA.gas == "native")]
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.6))
    for m, col in zip(MODES, ("black", "grey", "#C62828", "#1F5FBF", "#E08A00")):
        for enc, ls in ((1000.0, "--"), (2000.0, "-")):
            z = sub[(sub["mode"] == m) & (sub.enc_e == enc)].sort_values("theta_fC")
            if len(z):
                axs[0].plot(z.theta_fC, z.u_sigma68, ls=ls, color=col, marker="o", ms=3, label=f"{m}, ENC {enc:.0f}")
                axs[1].plot(z.theta_fC, z.w_sigma68, ls=ls, color=col, marker="o", ms=3)
    for k, c in enumerate(("u", "w")):
        axs[k].set_xscale("log")
        axs[k].set_xlabel("physical input threshold (fC)")
        axs[k].set_ylabel(f"sigma68 of {c} residual (mm)")
        axs[k].set_title(f"{c}: modes on identical accepted events")
    if axs[0].get_legend_handles_labels()[0]:
        axs[0].legend(frameon=False, fontsize=7)
    save(fig, figs, "04_neighbour_modes_identical_subsets")
    plt.close(fig)
    # peaking time: acceptance vs threshold, native gas gain, each ENC available at every Tp
    if len(tdirs) > 1:
        fig, ax = plt.subplots(figsize=(7.5, 4.8))
        for (tp, td_), col in zip(sorted(tdirs.items()), ("#C62828", "#E08A00", "#1F5FBF", "black", "grey")):
            A2 = pd.read_csv(td_ / "acceptance.csv")
            for enc, ls in ((1000.0, "--"), (2000.0, "-")):
                z = A2[(A2.gas == "native") & (A2.enc_e == enc)].sort_values("theta_fC")
                if len(z):
                    ax.plot(z.theta_fC, z.both_frac, ls=ls, color=col, label=f"Tp {tp:g} ns, ENC {enc:.0f}")
        ax.set_xscale("log")
        ax.axhline(0.95, color="grey", lw=0.6)
        ax.axhline(0.99, color="grey", lw=0.6)
        ax.set_xlabel("physical input threshold (fC)")
        ax.set_ylabel("both-plane acceptance (simulated)")
        ax.set_title("peaking time, native gas gain")
        ax.legend(frameon=False, fontsize=7)
        save(fig, figs, "05_peaking_time_acceptance")
        plt.close(fig)
    (out / "summary.json").write_text(json.dumps(dict(scans=[str(x) for x in scans], scan_manifest_gates=man,
                                                      n_strips_per_plane=a.n_strips, min_k_sigma=a.min_k,
                                                      max_saturated_event_fraction=a.max_sat,
                                                      note="simulated acceptance only; no measured efficiency; no "
                                                           "hardware setting is recommended without calibration"),
                                                 indent=1))
    print(f"SUMMARY -> {out}", file=sys.stderr)


# ------------------------------------------------------------------------------------------------ selftest
def cmd_selftest(a):
    import tempfile
    import pandas as pd
    ok = True

    def check(c, msg):
        nonlocal ok
        print(("PASS " if c else "FAIL ") + msg, file=sys.stderr)
        ok &= bool(c)

    # records / first hit
    s = np.array([[[0, 1, 0.5, 2, 1, 3, 2, 2.5, 0]]], float)
    rv, rt, cn = records(s, 8)
    check(list(rv[0, 0, :cn[0, 0]]) == [1, 2, 3] and list(rt[0, 0, :cn[0, 0]]) == [1, 3, 5],
          "records: increasing local maxima 1, 2, 3 at t = 1, 3, 5 (2.5 at t = 7 is not a record)")
    h, am, tpk = first_hit(rv, rt, cn, np.array(1.5))
    check(bool(h[0, 0]) and am[0, 0] == 2 and tpk[0, 0] == 3, "first local maximum reaching 1.5 is 2 at t = 3")
    h, am, _ = first_hit(rv, rt, cn, np.array(3.5))
    check(not h[0, 0] and am[0, 0] == 0, "no hit above the largest maximum")
    # cluster selection
    a_ = np.array([[0, 2, 5, 0, 7, 0.0]])
    c, size, ncl, nrec, S, _ = select_cluster(a_, np.arange(10, 16, dtype=float))
    check(ncl[0] == 2 and size[0] == 2 and abs(c[0] - (11 * 2 + 12 * 5) / 7) < 1e-12,
          "clusters: (11,12) sum 7 ties with (14) sum 7 -> first selected, centroid weighted")
    # gated neighbour: neighbour has a noise spike far from the trigger time and a genuine bump at the trigger time
    T = 600
    sig = np.zeros((1, 3, T))
    tt = np.arange(T)
    sig[0, 1] = 10 * np.exp(-0.5 * ((tt - 200) / 40) ** 2)
    sig[0, 0] = 1.0 * np.exp(-0.5 * ((tt - 205) / 40) ** 2) + 3.0 * np.exp(-0.5 * ((tt - 500) / 10) ** 2)
    rv, rt, cn = records(sig, T - 1)
    gm = sig[..., :T - 1].max(-1)
    modes, trig, forced, _ = plane_modes(sig, sig[0], np.array([0.0, 1.0, 2.0]), rv, rt, cn, gm, 5.0, 200.0, T - 1, 0)
    check(abs(modes["nb_gated"][0, 0] - 1.0) < 0.02 and abs(modes["nb_global"][0, 0] - 3.0) < 1e-9,
          "neighbour amplitude: gated takes the coincident bump (1.0), global takes the late spike (3.0)")
    modes, _, forced, fchip = plane_modes(sig, sig[0], np.array([63.0, 64.0, 65.0]), rv, rt, cn, gm, 5.0, 200.0, T - 1, 0)
    check(modes["nb_chip"][0, 0] == 0 and bool(fchip[0, 2]) and not fchip[0, 0] and bool(forced[0, 0]) and modes["nb_gated"][0, 0] > 0,
          "chip neighbours: strip 63 is on the other side of a 64-channel boundary from 64 -> not forced")
    # noise generator: unit variance, Rice rate, autocorrelation
    for fs in (0.0, 1.0, 0.8):
        N = Noise(100.0, 20000, fs, 0.0)
        rng = np.random.default_rng(1)
        x = np.concatenate([N.sample(rng, 50, 1)[:, 0] for _ in range(4)])
        rms = float(np.sqrt((x ** 2).mean()))
        c = int(((x[:, 1:] >= 2) & (x[:, :-1] < 2)).sum())
        rate, rice = c / (len(x) * 19999), N.rice_nu0() * math.exp(-2)
        lag = 50
        acm = float((x[:, :-lag] * x[:, lag:]).mean())
        check(abs(rms - 1) < 0.02 and abs(rate / rice - 1) < 0.08 and abs(acm - N.autocorr([lag])[0]) < 0.03,
              f"noise fs={fs:g}: rms {rms:.3f}, 2-sigma crossings sim/Rice {rate / rice:.3f}, "
              f"autocorr(50 ns) {acm:.3f} vs {N.autocorr([lag])[0]:.3f}")
    N = Noise(100.0, 5000, 0.8, 0.5)
    x = N.sample(np.random.default_rng(2), 200, 2)
    r = float(np.mean(x[:, 0] * x[:, 1]))
    check(abs(r - 0.5) < 0.05, f"common mode: channel correlation {r:.3f} (rho 0.5)")
    # thresholds bookkeeping
    th, lab = thresholds_all(0.32)
    check(any("C:5sigma" in l for l in lab) and any("A:40mV@3" in l for l in lab) and np.all(np.diff(th) > 0),
          "threshold families present and sorted")
    check(abs(enc_model(100, 200) - 1200) < 1e-9 and abs(enc_model(100, 25) - (400 + 800 * math.sqrt(8))) < 1e-9,
          "ENC model 400 e + 8 e/pF x C x sqrt(200 ns / Tp)")
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        rng = np.random.default_rng(7)
        run, ext, rep, ids = P.write_synthetic(td / "syn", rng, 60)
        o = td / "scan"
        cmd_scan(argparse.Namespace(run=str(run), extract=str(ext), out=str(o), tp="200,25", gas="native,80000",
                                    enc="0,2000", enc_cap_pF="100", realizations=4, series_fraction=0.8,
                                    common_mode=0.0, baseline_sigma_fC=0.0, expect_events=0, max_events=0,
                                    g_native=float("nan"), boot=20, save_arrays=True, jobs=2))
        M = json.loads((o / "manifest.json").read_text())
        check(all(v["pass_"] for v in M["gates"].values()), f"scan gates pass ({len(M['gates'])})")
        A = pd.read_csv(o / "tp200" / "acceptance.csv")
        z0 = A[(A.gas == "native") & (A.enc_e == 0)].sort_values("theta_fC")
        z2 = A[(A.gas == "native") & (A.enc_e == 2000)].sort_values("theta_fC")
        check(len(z0) > 20 and z0.both_frac.iloc[0] >= z0.both_frac.iloc[-1], "acceptance table written, falls with theta")
        hi = A[(A.gas == "80000") & (A.enc_e == 0)].set_index("theta_fC").both_frac
        lo = z0.set_index("theta_fC").both_frac
        common = hi.index.intersection(lo.index)
        check(bool((hi[common] >= lo[common] - 1e-12).all()), "higher gas gain never lowers noiseless acceptance")
        RS = pd.read_csv(o / "tp200" / "resolution.csv")
        check(set(RS["mode"].dropna()) == set(MODES), "resolution rows for every mode")
        SE = pd.read_csv(o / "tp200" / "saturation_effects.csv")
        big = SE[(SE.gain_mV_per_fC == 16) & (SE.vsat_mV == 800)]
        check(len(SE) > 0 and bool((big.cluster_charge_ratio <= 1 + 1e-9).all()), "clipping never raises cluster charge")
        check((o / "tp25" / "acceptance.csv").exists(), "second peaking time written")
        o2 = td / "noise"
        cmd_noise(argparse.Namespace(out=str(o2), tp="200", series_fraction="0.8", traces=200, window_us=20.0))
        check((o2 / "crossing_rates.csv").exists(), "noise-only windows")
        o3 = td / "bin"
        cmd_binning(argparse.Namespace(run=str(run), out=str(o3), tp="25,200", max_events=10))
        Bs = pd.read_csv(o3 / "binning_summary.csv")
        check(len(Bs) == 2 and bool((Bs.random_spread_rel_rms.iloc[0] >= Bs.random_spread_rel_rms.iloc[1])),
              f"binning: sub-bin timing matters more at 25 ns than at 200 ns ({Bs.random_spread_rel_rms.round(5).tolist()})")
        o4 = td / "sum"
        cmd_summary(argparse.Namespace(scan=[str(o)], out=str(o4), n_strips=300, min_k=5.0, max_sat=0.01))
        check((o4 / "operating_points_all.csv").exists(), "operating-point summary written")
        try:
            cmd_scan(argparse.Namespace(run=str(run), extract=str(ext), out=str(o), tp="200", gas="native", enc="0",
                                        enc_cap_pF="", realizations=2, series_fraction=0.8, common_mode=0.0,
                                        baseline_sigma_fC=0.0, expect_events=0, max_events=0, g_native=float("nan"),
                                        boot=0, save_arrays=False, jobs=1))
            check(False, "refuses to overwrite")
        except SystemExit:
            check(True, "refuses to overwrite an existing output directory")
    print("PASS selftest" if ok else "FAIL selftest", file=sys.stderr)
    sys.exit(0 if ok else 1)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    x = sub.add_parser("scan")
    x.add_argument("run")
    x.add_argument("extract")
    x.add_argument("out")
    x.add_argument("--tp", default="200")
    x.add_argument("--gas", default=",".join(gas_label(g) for g in GAS))
    x.add_argument("--enc", default=",".join(f"{e:g}" for e in ENC))
    x.add_argument("--enc-cap-pF", default="", help="also ENC from the capacitance model for these C values")
    x.add_argument("--realizations", type=int, default=10)
    x.add_argument("--series-fraction", type=float, default=0.8)
    x.add_argument("--common-mode", type=float, default=0.0)
    x.add_argument("--baseline-sigma-fC", type=float, default=0.0)
    x.add_argument("--expect-events", type=int, default=977)
    x.add_argument("--max-events", type=int, default=0)
    x.add_argument("--g-native", type=float, default=35959.08863239573)
    x.add_argument("--boot", type=int, default=100)
    x.add_argument("--save-arrays", action="store_true")
    x.add_argument("--jobs", type=int, default=4, help="parallel configurations (fork)")
    x = sub.add_parser("noise")
    x.add_argument("out")
    x.add_argument("--tp", default="25,50,100,200")
    x.add_argument("--series-fraction", default="0,0.8,1")
    x.add_argument("--traces", type=int, default=1000)
    x.add_argument("--window-us", type=float, default=20.0)
    x = sub.add_parser("binning")
    x.add_argument("run")
    x.add_argument("out")
    x.add_argument("--tp", default="25,50,100,200")
    x.add_argument("--max-events", type=int, default=0)
    x = sub.add_parser("veff")
    x.add_argument("per_event")
    x.add_argument("extract")
    x.add_argument("out")
    x = sub.add_parser("summary")
    x.add_argument("scan", nargs="+", help="one or more scan output folders (the first one wins for a repeated Tp)")
    x.add_argument("out")
    x.add_argument("--n-strips", type=int, default=300, help="strips per plane for noise occupancy (51.2 cm / 1.7 mm)")
    x.add_argument("--min-k", type=float, default=5.0)
    x.add_argument("--max-sat", type=float, default=0.01)
    sub.add_parser("selftest")
    a = ap.parse_args()
    dict(scan=cmd_scan, noise=cmd_noise, binning=cmd_binning, veff=cmd_veff, summary=cmd_summary,
         selftest=cmd_selftest)[a.cmd](a)


if __name__ == "__main__":
    main()
