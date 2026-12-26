#!/usr/bin/env python3
"""New analyses for NA60_Sasha_charge_asymmetry_v2 (existing tables only, nothing is simulated).
  python3 analysis_v2.py MAIN_10GeV/crossings.csv OUT_DIR
MAIN = pi_charge_scan_table_chargegun_p10_v1.  Only this one run is used, so no muon is counted twice.
Window 0-500 ns.  Uncertainties: bootstrap over muons (1000 resamples, fixed seed).
  response_fits.csv   A_UV = b + k A_aval per setting: least squares, core |A_aval| < 0.5, cubic term, residual SD, r
  response_pooled.csv one straight line for several settings: chi2-like test against separate lines
  transfer.csv        r, slope for A0-A_aval, A_aval-A_UV, A0-A_UV
  normalised.csv      R = (Q_U+Q_V)/Q_aval: mean, SD, ratio of sums, dependence on |A_aval|
  tails.csv           central skewness, P95 and P99 relative to the median and to the mean
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

RNG, NB = np.random.default_rng(20261227), 1000


def load(p):
    D = pd.read_csv(p, low_memory=False)
    m = D.id.str.extract(r"_d([+-]\d{4})_tu([+-]\d{2})_tw([+-]\d{2})_")
    D["d"], D["t"], D["w"] = m[0].astype(int) / 1000, m[1].astype(int), m[2].astype(int)
    D["R"] = (D.Q_U_t500_fC + D.Q_V_t500_fC) / D.Q_aval_fC
    return D[(D.w == 0) & (D.d >= 0)].copy()


def boot(f, n):
    return np.std([f(RNG.integers(0, n, n)) for _ in range(NB)], axis=0, ddof=1)


def main(path, out):
    out = Path(out); out.mkdir(parents=True, exist_ok=True)
    X = load(path); S = list(X.groupby(["d", "t"])); F, T, N, Q = [], [], [], []
    for (d, t), g in S:
        x, y, a0 = g.A_aval.to_numpy(), g.A_UV_t500.to_numpy(), g.A0.to_numpy(); n = len(g)
        lin = lambda i: np.polyfit(x[i], y[i], 1)
        k, b = lin(slice(None)); ek, eb = boot(lin, n)
        c = np.abs(x) < .5; xc, yc = x[c], y[c]; kc, bc = np.polyfit(xc, yc, 1); ekc, ebc = boot(lambda i: np.polyfit(xc[i], yc[i], 1), len(xc))
        res = y - b - k * x; p3 = np.polyfit(x, y, 3); r3 = y - np.polyval(p3, x)
        F.append(dict(d_in_mm=d, theta_u_deg=t, n=n, k=k, k_err=ek, b=b, b_err=eb, r=np.corrcoef(x, y)[0, 1], r_err=boot(lambda i: np.corrcoef(x[i], y[i])[0, 1], n),
                      residual_sd=res.std(ddof=2), A_UV_sd=y.std(ddof=1), k_core=kc, k_core_err=ekc, b_core=bc, b_core_err=ebc, n_core=int(c.sum()), residual_sd_cubic=r3.std(ddof=4),
                      cubic=p3[0], cubic_err=boot(lambda i: np.polyfit(x[i], y[i], 3)[0], n), mean_A_aval=x.mean(), mean_A_UV=y.mean(), ratio_of_means=y.mean() / x.mean()))
        for u, v, un, vn in ((a0, x, "A0", "A_aval"), (x, y, "A_aval", "A_UV"), (a0, y, "A0", "A_UV")):
            T.append(dict(d_in_mm=d, theta_u_deg=t, n=n, x=un, y=vn, r=np.corrcoef(u, v)[0, 1], r_err=boot(lambda i: np.corrcoef(u[i], v[i])[0, 1], n), slope=np.polyfit(u, v, 1)[0], slope_err=boot(lambda i: np.polyfit(u[i], v[i], 1)[0], n)))
        R = g.R.to_numpy(); s, q = (g.Q_U_t500_fC + g.Q_V_t500_fC).to_numpy(), g.Q_aval_fC.to_numpy(); m = np.abs(x)
        lo, hi = R[m < .2], R[m > .5]
        N.append(dict(d_in_mm=d, theta_u_deg=t, n=n, R_mean=R.mean(), R_sem=R.std(ddof=1) / n ** .5, R_sd=R.std(ddof=1), R_ratio_of_sums=s.sum() / q.sum(), slope_vs_absA=np.polyfit(m, R, 1)[0], slope_err=boot(lambda i: np.polyfit(m[i], R[i], 1)[0], n),
                      R_absA_below_0p2=lo.mean(), n_low=len(lo), R_absA_above_0p5=hi.mean() if len(hi) else np.nan, n_high=len(hi)))
        for c_, nm in (("N0", "N0"), ("Q_aval_fC", "Q_aval"), ("Q_U_t500_fC", "Q_U"), ("Q_V_t500_fC", "Q_V")):
            v = g[c_].to_numpy(float)
            def st(i):
                a = np.percentile(v[i], [15.87, 50, 84.13, 95, 99]); return np.array([(a[2] + a[0] - 2 * a[1]) / (a[2] - a[0]), a[3] / a[1], a[4] / a[1], a[3] / v[i].mean(), a[4] / v[i].mean()])
            z, e = st(slice(None)), boot(st, n)
            Q.append(dict(d_in_mm=d, theta_u_deg=t, n=n, quantity=nm, median=np.median(v), skew=z[0], skew_err=e[0], P95_P50=z[1], P95_P50_err=e[1], P99_P50=z[2], P99_P50_err=e[2], P95_mean=z[3], P95_mean_err=e[3], P99_mean=z[4], P99_mean_err=e[4], mean=v.mean()))
    F = pd.DataFrame(F); P = []
    for nm, sel in (("0.75 mm, three angles", F.d_in_mm == .75), ("all nine settings", F.k > -9)):
        ks = [(a.d_in_mm, a.theta_u_deg) for a in F[sel].itertuples()]; G = [g for q_, g in S if q_ in ks]
        x, y = np.concatenate([g.A_aval for g in G]), np.concatenate([g.A_UV_t500 for g in G]); k, b = np.polyfit(x, y, 1)
        P.append(dict(settings=nm, n=len(x), k=k, b=b, residual_sd_one_line=(y - b - k * x).std(), residual_sd_separate_lines=np.sqrt(np.average(F[sel].residual_sd ** 2, weights=F[sel].n)), largest_mean_offset=max(abs((g.A_UV_t500 - b - k * g.A_aval).mean()) for g in G)))
    for d_, n_ in ((F, "response_fits"), (pd.DataFrame(P), "response_pooled"), (pd.DataFrame(T), "transfer"), (pd.DataFrame(N), "normalised"), (pd.DataFrame(Q), "tails")):
        d_.to_csv(out / f"{n_}.csv", index=False, float_format="%.6g"); print("\n" + n_); print(d_.round(4).to_string(index=False))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
