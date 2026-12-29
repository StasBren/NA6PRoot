#!/usr/bin/env python3
"""Paired angular scenarios applied to archived cloud moments (one avalanche = one primary on one wire).

The frozen K2A sees an avalanche only through N, r_eff, D_U, D_V, t and the angular moments C1, S1, C2, S2 and
A = <sign(sin theta)>. A change of the ion angles about the same wire, at fixed charge, radius, position along the
wire and time, therefore changes only those five numbers:
  uniform  fraction f of the charge spread evenly:  C1 S1 C2 S2 A -> (1-f) * value                        (exact)
  broaden  circular convolution, extra SD s:        C1,S1 -> exp(-s^2/2);  C2,S2 -> exp(-2 s^2)           (exact)
           A = (4/pi) sum_{n odd} S_n/n: exact with the raw births, otherwise (4/pi) S1 is damped with n=1 and
           the remainder with n=3 (approximation, tested below)
D_U and D_V (which include 0.1 * the ion's few-micron offset across the wire) are left unchanged: below 2 um.
"""
import numpy as np
D2R = np.pi / 180


def csd(c, s):
    return np.degrees(np.sqrt(-2 * np.log(np.clip(np.hypot(c, s), 1e-12, 1))))


def uniform(m, f):
    m = m.copy()
    for k in ("C1", "S1", "C2", "S2", "A"):
        m[k] = m[k] * (1 - f)
    return m


def extra_sd(m, target):
    """Extra SD per cloud in degrees; clouds already wider than the target are left unchanged (0)."""
    return np.sqrt(np.maximum(0, target ** 2 - csd(m["C1"], m["S1"]) ** 2))


def broaden(m, target):
    m = m.copy(); s = extra_sd(m, target) * D2R; k = lambda n: np.exp(-.5 * (n * s) ** 2)
    a1 = 4 / np.pi * m["S1"]; m["A"] = np.clip(a1 * k(1) + (m["A"] - a1) * k(3), -1, 1)
    m["C1"] = m["C1"] * k(1); m["S1"] = m["S1"] * k(1); m["C2"] = m["C2"] * k(2); m["S2"] = m["S2"] * k(2)
    return m


def gaussian_core(m, sd=14.):
    """Synthetic control: every cloud replaced by a Gaussian of the given SD about its own centroid."""
    from scipy.special import erf
    m = m.copy(); t = np.arctan2(m["S1"], m["C1"]); s = sd * D2R; k = lambda n: np.exp(-.5 * (n * s) ** 2)
    m["C1"], m["S1"], m["C2"], m["S2"] = k(1) * np.cos(t), k(1) * np.sin(t), k(2) * np.cos(2 * t), k(2) * np.sin(2 * t)
    m["A"] = 4 / np.pi * sum(k(n) * np.sin(n * t) / n for n in range(1, 400, 2)); return m


if __name__ == "__main__":
    rng = np.random.default_rng(1); mom = lambda t: dict(C1=np.cos(t).mean(), S1=np.sin(t).mean(), C2=np.cos(2*t).mean(), S2=np.sin(2*t).mean(), A=np.sign(np.sin(t)).mean())
    worst = {}
    for i in range(300):
        t0 = rng.uniform(-np.pi, np.pi); t = t0 + rng.normal(0, rng.uniform(10, 22) * D2R, 256) + (rng.random(256) < .1) * rng.normal(0, .5, 256); m = {k: np.array(v) for k, v in mom(t).items()}
        # direct: replicate births on a fine angular grid
        g = (np.arange(720) + .5) * np.pi / 360; f = .2; u = mom(g); d = {k: .8 * m[k] + .2 * u[k] for k in m}; a = uniform(m, f)
        for tg in (20, 35):
            s = extra_sd(m, tg) * D2R; z = np.linspace(-5, 5, 401); w = np.exp(-z**2/2); w /= w.sum(); T = (t[:, None] + s * z[None]); q = dict(C1=(np.cos(T)@w).mean(), S1=(np.sin(T)@w).mean(), C2=(np.cos(2*T)@w).mean(), S2=(np.sin(2*T)@w).mean(), A=(np.sign(np.sin(T))@w).mean()); b = broaden(m, tg)
            for k in q: worst[f"broaden{tg} {k}"] = max(worst.get(f"broaden{tg} {k}", 0), abs(float(q[k] - b[k])))
        for k in d: worst[f"uniform20 {k}"] = max(worst.get(f"uniform20 {k}", 0), abs(float(d[k] - a[k])))
    print("largest error against direct averaging over ion angles, 300 test clouds:"); [print(f"  {k:14s} {v:.2e}") for k, v in worst.items()]
