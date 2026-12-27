#!/usr/bin/env python3
"""Figures of the follow-up deck (needs the tables of followup_analysis.py; style helpers from figures_v2.py)."""
import re, sys
src = open('/home/claude/sasha2/figures_v2.py').read(); exec(src[:src.index('# ------------------------------------------------------------------ Landau fits')])
from scipy import stats as st
_z = np.load('tables/a0_model.npz'); Z = {re.sub(r'_(\d+)\.0_', r'_\1_', k): _z[k] for k in _z.files}; W0 = pd.read_csv('tables/a0_width.csv'); B = pd.read_csv('tables/sd_budget.csv'); LF = pd.read_csv('tables/landau_full.csv'); Q = lambda T, d, t: T[(T.d_in_mm == d) & (T.theta_u_deg == t)].iloc[0]
cat = lambda n: np.concatenate([Z[f'{n}_{d}_{t}'] for d in DS for t in TS])
# --- A0 against binomial and clusters
f, ax = plt.subplots(1, 2, figsize=(7.9, 4.6)); e = np.linspace(-1, 1, 42); a = ax[0]; A = X.A0.to_numpy(float); b, c = cat('b'), cat('c')
H(a, A, e, color='black', lw=1.7, label='simulated muons'); H(a, b, e, color=CV, lw=1.5, ls='--', label='binomial'); H(a, c, e, color=CU, lw=1.3, label='cluster model')
a.set_ylim(0, 17.5); S.axes(a, 'Primary asymmetry A$_0$', 'Muons per bin [%]'); lab(a); a.legend(fontsize=10, loc='upper right', bbox_to_anchor=(1, .9), handlelength=1.2)
a = ax[1]; N = X.N0.to_numpy(float); nb = np.array([10, 20, 27, 34, 42, 52, 66, 90, 140, 300, 1400]); nm = np.concatenate([Z[f'n_{d}_{t}'][Z[f'n_{d}_{t}'] > 0] for d in DS for t in TS])
for n, v, cl, mk, l in ((N, A, 'black', 'o', 'simulated muons'), (nm, c, CU, 's', 'cluster model')):
    i = np.digitize(n, nb) - 1; k = [j for j in range(len(nb) - 1) if (i == j).sum() > 30]; y = [v[i == j].std() for j in k]; a.errorbar([n[i == j].mean() for j in k], y, [q / np.sqrt(2 * (i == j).sum()) for q, j in zip(y, k)], fmt=mk, color=cl, mfc=cl if mk == 'o' else 'white', ms=6, label=l)
x = np.geomspace(10, 1000, 100); a.plot(x, 1 / np.sqrt(x), color=CV, ls='--', lw=1.5, label='binomial: 1/√N$_0$'); a.set_xscale('log'); a.set_ylim(0, 1.0); a.set_xlim(9, 1100); a.xaxis.set_major_formatter(FuncFormatter(lambda v, _: {10: '10', 100: '10$^2$', 1000: '10$^3$'}.get(round(v), ''))); S.axes(a, 'Number of primary electrons N$_0$', 'SD of A$_0$'); a.legend(fontsize=10, loc='upper left'); f.tight_layout(); sv(f, 'a0')
# --- 1.45 mm perpendicular
f, ax = plt.subplots(1, 3, figsize=(11.55, 3.75))
for a, d in zip(ax, (0, 1.45)):
    h = g(d, 0); u, v = h.A0.to_numpy(), h.A_aval.to_numpy(); r = Q(B, d, 0); im = a.hist2d(u, v, bins=[np.linspace(-1, 1, 42)] * 2, cmap=KB, cmin=1, vmin=0, vmax=20)[3]; z = np.array([-1, 1]); a.plot(z, r.slope_c * z + v.mean() - r.slope_c * u.mean(), color=CV, lw=1.7); a.axhline(0, color='0.5', lw=.8, ls=':'); a.axvline(0, color='0.5', lw=.8, ls=':'); a.set_ylim(-1, 1.4); S.axes(a, 'Primary asymmetry A$_0$', 'Avalanche asymmetry A$_{aval}$'); a.text(.96, .05, f'slope {r.slope_c:.2f}\nmap: {r.map_keep:.2f}', transform=a.transAxes, ha='right', va='bottom', fontsize=11); a.text(.04, .95, f'd$_{{in}}$ = {d:g} mm, θ$_u$ = 0°', transform=a.transAxes, va='top', fontsize=11)
a = ax[2]
for t in TS: q = B[B.theta_u_deg == t]; a.plot(q.map_keep, q.slope_c, MK[t], color=CA[t], ms=8, label=TL[t])
a.plot([0, 1.05], [0, 1.05], color='0.5', lw=1, ls=':'); a.set_xlim(0, 1.05); a.set_ylim(0, 1.25); S.axes(a, 'Imbalance kept, from the drift table', 'Slope of A$_{aval}$ against A$_0$'); a.legend(fontsize=10, loc='lower right'); f.tight_layout(rect=(0, 0, 1, .94)); head(f, SUB, .01, .985); sv(f, 'edge')
# --- where the shift comes from
C = pd.read_csv(U + 'lut_side_switch_map_v1/map_cells.csv'); sm, sw = C.same.to_numpy().reshape(15, 15), C.sw.to_numpy().reshape(15, 15)
def tr(d, t):
    y = (np.arange(6000) + .5) / 6000 * 2 * V - V; u = d + (y + V) * np.tan(np.radians(t)); du = np.abs(u - 3 * np.rint(u / 3)); i, j = np.minimum((du / .1).astype(int), 14), np.minimum((np.abs(y) / .2).astype(int), 14); return y, sm[i, j], sw[i, j]
f, ax = plt.subplots(1, 3, figsize=(11.55, 3.75), sharey=True); out = {}
for a, t in zip(ax, TS):
    y, s, w = tr(.75, t); p = 100 * s / (s + w); a.plot(y, p, color=CA[t], lw=1.6); a.axvline(0, color='0.5', lw=.9, ls=':'); up, lo = y > 0, y < 0; ku, kl = 100 * s[up].sum() / (s + w)[up].sum(), 100 * s[lo].sum() / (s + w)[lo].sum(); T = (s + w).sum(); qu = (s[up].sum() + w[lo].sum()) / T; out[t] = (ku, kl, 100 * qu, 2 * qu - 1, 100 * (s + w)[up].sum() / T)
    a.hlines(kl, -3, 0, color=CV, ls='--', lw=1.5); a.hlines(ku, 0, 3, color=CU, ls='--', lw=1.5); a.text(-1.5, 108, f'lower half\nkeeps {kl:.0f}%', color=CV, ha='center', va='bottom', fontsize=10.5); a.text(1.5, 108, f'upper half\nkeeps {ku:.0f}%', color=CU, ha='center', va='bottom', fontsize=10.5); a.set_xlim(-3, 3); a.set_ylim(40, 128); a.set_yticks((50, 60, 70, 80, 90, 100)); a.set_title(f'd$_{{in}}$ = 0.75 mm, {TL[t]}', fontsize=11.5); S.axes(a, 'Birth height v of the electron [mm]', 'Charge staying on its side [%]' if t == -20 else '')
f.tight_layout(rect=(0, 0, 1, .945)); head(f, 'straight track through the drift table (Garfield++)', .01, .985); sv(f, 'shift'); print({k: np.round(v, 3) for k, v in out.items()})
# --- ion height
f, ax = plt.subplots(1, 2, figsize=(7.9, 4.6), width_ratios=(1, 1.15)); a = ax[0]; a.fill_between([-1.6, 1.6], 3, 3.25, color=CU, lw=0); a.fill_between([-1.6, 1.6], -3.25, -3, color=CV, lw=0); a.axhline(0, color='0.6', ls=':', lw=.8); rg = np.random.default_rng(3); ph = np.radians(90 + 38 * rg.normal(size=130)); a.plot(.21 * np.cos(ph), .21 * np.sin(ph), '.', color='#FF6600', ms=3.5); a.plot(0, 0, 'o', color='black', ms=3); a.annotate('', xy=(.55, 3), xytext=(.55, 0), arrowprops=dict(arrowstyle='<->', lw=1.1)); a.text(.62, 1.5, '3 mm', fontsize=11, va='center'); a.annotate('ions after 500 ns:\nabout 0.2 mm\nfrom the wire', xy=(-.12, .24), xytext=(-1.55, 1.25), fontsize=10.5, arrowprops=dict(arrowstyle='-', lw=.9)); a.text(0, 3.12, 'cathode U', color='white', ha='center', va='center', fontsize=10, weight='bold'); a.text(0, -3.12, 'cathode V', color='white', ha='center', va='center', fontsize=10, weight='bold'); a.text(.1, -.35, 'wire', fontsize=10.5); a.set_xlim(-1.6, 1.6); a.set_ylim(-3.3, 3.3); a.axis('off'); a = ax[1]; h = g(0, 0); e = np.linspace(-1, 1, 82)
for q, c, l in (('A_aval', 'black', 'A$_{aval}$'), ('A_UV_t500', CG, 'A$_{UV}$, 0–500 ns'), ('A_UV_t100', '#FF6600', 'A$_{UV}$, 0–100 ns')): H(a, h[q], e, color=c, lw=1.5, label=f'{l}: SD {h[q].std():.3f}')
a.set_ylim(0, 41); S.axes(a, 'Asymmetry', 'Muons per bin [%]'); lab(a, sub='d$_{in}$ = 0 mm, θ$_u$ = 0°'); a.legend(fontsize=10, loc='upper right', bbox_to_anchor=(1, .84), handlelength=1); f.tight_layout(); sv(f, 'height')
# --- Landau, all data, no collecting bin
def full(cols, xl, n, xr, yr, model=False):
    f, a = grid(); 
    for i, d in enumerate(DS):
        for j, t in enumerate(TS):
            x = a[i, j]; k = 0
            for q, c, nm in cols:
                v = g(d, t)[q].to_numpy(float); e = np.geomspace(xr[0], xr[1], 46); e = np.unique(np.floor(e) + .5) if q == 'N0' else e; assert v.min() >= e[0] and v.max() < e[-1], (q, v.min(), v.max()); h = np.histogram(v, e)[0]; y = h / len(v) / np.diff(e); m = h > 0; xc = np.sqrt(e[1:] * e[:-1]); hc = c if len(cols) > 1 else 'black'; x.errorbar(xc[m], y[m], (y / np.sqrt(np.maximum(h, 1)))[m], fmt='.', color=hc, ms=3.5, lw=.8); r = Q(LF[LF.quantity == q], d, t); z = np.geomspace(*xr, 400); x.plot(z, lfit.landau.pdf(z, r.MPV + lfit.SH * r.width, r.width), color=CV if len(cols) == 1 else c, lw=1.3)
                x.text(.96, .95 - .13 * k, f'{nm}{r.MPV:.1f}, χ$^2$/ndf {r.chi2:.0f}/{r.ndf:.0f}', transform=x.transAxes, ha='right', va='top', fontsize=9, color=CV if len(cols) == 1 else c); k += 1
            if model: v = Z[f'n_{d}_{t}'].astype(float); e = np.unique(np.floor(np.geomspace(*xr, 26)) + .5); h = np.histogram(v, e)[0]; y = h / len(v) / np.diff(e); x.plot(np.sqrt(e[1:] * e[:-1])[h > 0], y[h > 0], color=CU, lw=1.2, ls='--')
            x.set_xscale('log'); x.set_yscale('log'); x.set_xlim(*xr); x.set_ylim(*yr); pw = lambda v, _: {0: '1', 1: '10'}.get(round(np.log10(v)), f'10$^{{{round(np.log10(v))}}}$'.replace('-', '−')); x.xaxis.set_major_formatter(FuncFormatter(pw)); x.yaxis.set_major_formatter(FuncFormatter(pw)); x.yaxis.set_minor_formatter(NullFormatter()); x.xaxis.set_minor_formatter(NullFormatter())
    fin(f, a, xl, 'Probability density' + (' [1/fC]' if 'fC' in xl else ''), n)
from matplotlib.ticker import NullFormatter
full([('N0', 'black', 'MPV ')], 'Number of primary electrons N$_0$', 'l_N0', (4, 1600), (2e-7, 3), True); full([('Q_aval_fC', 'black', 'MPV ')], 'Avalanche ion charge on all wires Q$_{aval}$ [fC]', 'l_Q', (20, 9000), (3e-8, .6)); full([('Q_U_t500_fC', CU, 'U: MPV '), ('Q_V_t500_fC', CV, 'V: MPV ')], 'Charge induced on one cathode, 0–500 ns [fC]', 'l_UV', (4, 1800), (1e-7, 60))
