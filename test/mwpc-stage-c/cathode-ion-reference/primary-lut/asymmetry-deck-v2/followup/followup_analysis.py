#!/usr/bin/env python3
"""Numbers for the follow-up to Sasha's questions of 27 December 2026.  Existing tables only.
Usage: followup_analysis.py GUN_MAIN.csv IONIZATION.npz MAP_CELLS.csv OUT_DIR
 a0_width.csv      SD of A0: simulation, binomial with the N0 of each muon, independent Heed-cluster model
 sd_budget.csv     SD of A_aval split into the part following A0 and the rest; same for A_UV against A_aval
 height.csv        mean ion height above the wire plane from (Q_U-Q_V)/Q_aval at 100 and 500 ns
 landau_full.csv   Landau and Landau x Gauss, unbinned maximum likelihood over all muons"""
import sys, numpy as np, pandas as pd
from scipy import stats as st, optimize as op, special as sp
MAIN, ION, CELLS, OUT = sys.argv[1:5]; V = 2.99987792969; rng = np.random.default_rng(20261227); SH = .22278298
X = pd.read_csv(MAIN, low_memory=False); m = X.id.str.extract(r"_d([+-]\d{4})_tu([+-]\d{2})_tw([+-]\d{2})_"); X['d'], X['t'], X['w'] = m[0].astype(int) / 1000, m[1].astype(int), m[2].astype(int); X = X[(X.w == 0) & (X.d >= 0)]
z = np.load(ION); sizes, start, off, tsz = z['sizes'], z['tpl_start'], z['tpl_off'], z['tpl_size']; lam = z['lam'][np.clip(np.searchsorted(z['lam_edges'], 10 / .10566, side='right') - 1, 0, len(z['lam']) - 1)]
C = pd.read_csv(CELLS); same, sw = C.same.to_numpy().reshape(15, 15), C.sw.to_numpy().reshape(15, 15)
# independent cluster model: Poisson clusters on the chord, sizes and electron displacements of real Heed clusters (template archive, other muons)
def clusters(d, t, n):
    tu = np.tan(np.radians(t)); L = 2 * V * np.hypot(1, tu); o = []
    for _ in range(n):
        k = rng.poisson(lam * L); i = rng.integers(len(tsz), size=k); v0 = rng.uniform(-V, V, k); u, v = [], []
        for j, y in zip(i, v0): q = off[start[j]:start[j + 1]]; u.append(d + (y + V) * tu + q[:, 0]); v.append(y + q[:, 1])
        u, v = (np.concatenate(u), np.concatenate(v)) if k else (np.empty(0), np.empty(0)); g = np.abs(v) < 3; u, v = u[g], v[g]; o.append((u, v, k, sum(tsz[i])))
    return o
def share(u, v):                                                    # mean same-side and other-side charge of the start cell
    du = np.abs(u - 3 * np.rint(u / 3)); i = np.minimum((du / .1).astype(int), 14); j = np.minimum((np.abs(v) / .2).astype(int), 14); return same[i, j], sw[i, j]
rows, bud, H, sim = [], [], [], {}
for (d, t), h in X.groupby(['d', 't']):
    N = h.N0.to_numpy(int); A = h.A0.to_numpy(float); b = np.concatenate([2 * rng.binomial(N, .5) / N - 1 for _ in range(20)])
    ev = clusters(d, t, 6000); a = np.array([np.sign(v).sum() / len(v) for u, v, *_ in ev if len(v)]); nn = np.array([len(e[1]) for e in ev]); sim[d, t] = (b, a, nn)
    rows.append(dict(d_in_mm=d, theta_u_deg=t, n=len(h), sd_A0=A.std(ddof=1), sd_err=np.std([rng.choice(A, len(A)).std() for _ in range(400)]), binomial=np.sqrt((1 / N).mean()), cluster_model=a.std(), cluster_model_err=a.std() / np.sqrt(2 * len(a)), clusters_mean=np.mean([e[2] for e in ev]), N0_mean=N.mean(), N0_model=nn.mean(), KS_binomial=st.ks_2samp(A, b).pvalue, KS_cluster=st.ks_2samp(A, a).pvalue, chi_ratio2=(A.var() / (1 / N).mean())))
    # what a straight track predicts from the map: retained fraction and mean
    y = (np.arange(3000) + .5) / 3000 * 2 * V - V; s, w = share(d + (y + V) * np.tan(np.radians(t)), y); pm = (np.sign(y) * (s - w)).sum() / (s + w).sum(); keep = (s - w).sum() / (s + w).sum()
    Av, Au = h.A_aval.to_numpy(), h.A_UV_t500.to_numpy(); c = np.cov(A, Av)[0, 1] / A.var(ddof=1); k = np.cov(Av, Au)[0, 1] / Av.var(ddof=1)
    # same clusters through the map with one exponential gain per electron: how much spread do ionisation + gain + mean sharing give?
    mm = []
    for u, v, *_ in ev:
        if len(v): s, w = share(u, v); g = rng.exponential(size=len(v)); p, q = s * g, w * g; sg = np.sign(v); mm.append((sg * (p - q)).sum() / (p + q).sum())
    bud.append(dict(d_in_mm=d, theta_u_deg=t, sd_A0=A.std(ddof=1), slope_c=c, map_keep=keep, sd_aval=Av.std(ddof=1), from_A0=abs(c) * A.std(ddof=1), rest=np.std(Av - c * A, ddof=1), model_sd_aval=np.std(mm), mean_aval=Av.mean(), mean_map=pm, model_mean_aval=np.mean(mm), slope_k=k, sd_UV=Au.std(ddof=1), from_aval=k * Av.std(ddof=1), rest_UV=np.std(Au - k * Av, ddof=1)))
    for T in (100, 500):
        D = (h[f'Q_U_t{T}_fC'] - h[f'Q_V_t{T}_fC']) / h.Q_aval_fC; S = (h[f'Q_U_t{T}_fC'] + h[f'Q_V_t{T}_fC']) / h.Q_aval_fC; H.append(dict(d_in_mm=d, theta_u_deg=t, t_ns=T, height_per_A_mm=V * np.cov(Av, D)[0, 1] / Av.var(ddof=1), mean_height_mm=V * D.mean(), sd_height_mm=V * D.std(), R=S.mean(), slope_k=np.cov(Av, h[f'A_UV_t{T}'])[0, 1] / Av.var(ddof=1), sd_A_UV=h[f'A_UV_t{T}'].std()))
    print('.', end='', flush=True)
np.savez_compressed(OUT + '/a0_model.npz', **{f'{n}_{d}_{t}': v for (d, t), T in sim.items() for n, v in zip('bcn', T)})
for n, r in (('a0_width', rows), ('sd_budget', bud), ('height', H)): pd.DataFrame(r).to_csv(f'{OUT}/{n}.csv', index=False, float_format='%.6g')
# ---- Landau over all data
lp = lambda x, mu, c: st.landau.pdf(x, mu + SH * c, c)              # mu = most probable value
GH, GW = np.polynomial.hermite_e.hermegauss(40)
def lg(x, mu, c, s): return (lp(x[:, None] - s * GH, mu, c) * GW).sum(1) / GW.sum()
def ml(f, x, p0):
    nll = lambda p: 1e12 if min(p[1:]) <= 0 else -np.log(np.maximum(f(x, *p), 1e-300)).sum(); r = op.minimize(nll, p0, method='Nelder-Mead', options=dict(maxiter=4000, xatol=1e-4, fatol=1e-4)); return r.x, r.fun
L = []
for q in ('N0', 'Q_aval_fC', 'Q_U_t500_fC', 'Q_V_t500_fC'):
    for (d, t), h in X.groupby(['d', 't']):
        x = h[q].to_numpy(float); p, f1 = ml(lp, x, [np.median(x) * .8, x.mean() * .2]); b = [ml(lp, rng.choice(x, len(x)), p)[0] for _ in range(40)]; e = np.std(b, 0)
        g, f2 = ml(lg, x, [p[0], p[1], p[1] * .5]); ed = np.unique(np.r_[-np.inf, np.quantile(x, np.linspace(0, 1, 41)[1:-1]), np.inf])
        if q == 'N0': ed = np.unique(np.r_[-np.inf, np.floor(ed[1:-1]) + .5, np.inf])
        O = np.histogram(x, ed)[0]; E = len(x) * np.diff(st.landau.cdf(ed, p[0] + SH * p[1], p[1])); c2 = ((O - E) ** 2 / E).sum()
        G = np.array([st.landau.cdf(ed, g[0] + SH * g[1] + g[2] * y, g[1]) for y in GH]); G = len(x) * np.diff((G * GW[:, None]).sum(0) / GW.sum()); c3 = ((O - G) ** 2 / G).sum(); hi = np.quantile(x, .95)
        L.append(dict(quantity=q, d_in_mm=d, theta_u_deg=t, n=len(x), mean=x.mean(), sd=x.std(ddof=1), max=x.max(), MPV=p[0], MPV_err=e[0], width=p[1], width_err=e[1], chi2=c2, ndf=len(O) - 3, LG_MPV=g[0], LG_width=g[1], LG_sigma=g[2], LG_chi2=c3, LG_ndf=len(O) - 4, dlnL=f1 - f2, above_P95_landau_pct=100 * st.landau.sf(hi, p[0] + SH * p[1], p[1])))
pd.DataFrame(L).to_csv(OUT + '/landau_full.csv', index=False, float_format='%.6g')
pd.set_option('display.width', 260); pd.set_option('display.max_columns', 40)
print('\nlam', lam, 'e/cluster', tsz.mean()); [print(n, '\n', pd.DataFrame(r).round(4).to_string()) for n, r in (('A0', rows), ('budget', bud), ('height', H), ('landau', L))]
