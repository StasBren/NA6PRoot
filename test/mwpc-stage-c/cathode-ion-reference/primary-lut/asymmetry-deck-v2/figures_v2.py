#!/usr/bin/env python3
"""All figures of NA60_Sasha_charge_asymmetry_v2 in ATLAS/ROOT style (white, ticks inside on four sides, Helvetica, axis
titles at the axis ends, NA60+ Simulation label, kBird palette).  Existing tables only.  Means are plain means over all
muons, including those beyond the axis.  Landau fits: lfit.py, binned Poisson likelihood from the 5% to the 90% point.
  Run analysis_v2.py first (needs tables/ and an existing fig/ in the working directory), then
  GUN_DIR=... RESULTS_DIR=... ATLAS_STYLE_DIR=... python3 figures_v2.py"""
import os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.environ.get('ATLAS_STYLE_DIR', '/home/claude/stasbren/na6proot/test/mwpc-stage-c/cathode-ion-reference/primary-lut')); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import atlas_style as S, matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import FuncFormatter, NullLocator, MaxNLocator, AutoMinorLocator
import lfit
S.style(11); plt.rcParams.update({'xtick.major.size': 6, 'ytick.major.size': 6, 'xtick.minor.size': 3, 'ytick.minor.size': 3, 'axes.linewidth': 1.1, 'xtick.major.width': 1, 'ytick.major.width': 1, 'patch.linewidth': 1.4})
r_, g_, b_ = (.2082, .0592, .0780, .0232, .1802, .5301, .8186, .9956, .9764), (.1664, .3599, .5041, .6419, .7178, .7492, .7328, .7862, .9832), (.5293, .8684, .8385, .7914, .6425, .4662, .3499, .1968, .0539)
KB = LinearSegmentedColormap.from_list('kBird', list(zip(r_, g_, b_)), 255)
U = os.environ.get('RESULTS_DIR', '/mnt/user-data/uploads/na60_response_figs_v3') + '/'; D = os.environ.get('GUN_DIR', '/home/claude/sasha_in/data') + '/'; TR = U + 'charge_scan_targeted_results_v1/'; V = 2.99987792969
CU, CV, CG = '#0000CC', '#CC0000', '#009900'; CA = {-20: '#990099', 0: 'black', 20: '#FF6600'}; TL = {-20: 'θ$_u$ = −20°', 0: 'θ$_u$ = 0°', 20: 'θ$_u$ = +20°'}; MK = {-20: 'o', 0: 's', 20: '^'}
SUB = 'particle gun, 10 GeV/c muons'; neg = lambda s: s.replace('-', '−')


def rd(p):
    X = pd.read_csv(p, low_memory=False); m = X.id.str.extract(r"_d([+-]\d{4})_tu([+-]\d{2})_tw([+-]\d{2})_")
    X['d'], X['t'], X['w'] = m[0].astype(int) / 1000, m[1].astype(int), m[2].astype(int); return X


M, Q4, F = (rd(D + p + '/crossings.csv') for p in ('gun_p10_main', 'gun_p4_main', 'gun_fine_p10'))
X, X4 = M[(M.w == 0) & (M.d >= 0)], Q4[(Q4.w == 0) & (Q4.d >= 0)]; DS, TS = (0, .75, 1.45), (-20, 0, 20)
g = lambda d, t, Z=X: Z[(Z.d == d) & (Z.t == t)]


def sv(f, n): f.savefig(f'fig/{n}.png', dpi=220); plt.close(f)
def rlog(a):                                                        # ROOT log labels: 1, 10, 10^2
    a.set_yscale('log'); a.yaxis.set_major_formatter(FuncFormatter(lambda v, _: {0: '1', 1: '10'}.get(round(np.log10(v)), f'10$^{{{round(np.log10(v))}}}$'.replace('-', '−'))))
def head(f, sub=SUB, x=.02, xr=.99, y=.992):
    t = f.text(x, y, 'NA60+', fontsize=13, weight='bold', style='italic', va='top'); f.canvas.draw(); bb = t.get_window_extent().transformed(f.transFigure.inverted())
    f.text(bb.x1 + .07 / f.get_figwidth(), y, 'Simulation', fontsize=13, va='top'); f.text(xr, y - .004, sub, fontsize=10.5, va='top', ha='right')
def lab(a, x=.05, y=.95, sub=None, fs=12):
    t = a.text(x, y, 'NA60+', transform=a.transAxes, fontsize=fs, weight='bold', style='italic', va='top')
    a.annotate('Simulation', xy=(1, 0), xycoords=t, xytext=(4, 0), textcoords='offset points', fontsize=fs, va='bottom')
    if sub: a.text(x, y - .085, sub, transform=a.transAxes, fontsize=9.5, va='top')
def grid():
    f, a = plt.subplots(3, 3, figsize=(7.7, 5.25), sharex=True, sharey=True)
    for j, t in enumerate(TS): a[0, j].set_title(TL[t], fontsize=11.5, color=CA[t], pad=4)
    return f, a
def fin(f, a, xl, yl, n, sub=SUB):
    for i, d in enumerate(DS): a[i, 2].text(1.03, .5, f'd$_{{in}}$ = {d:g} mm', transform=a[i, 2].transAxes, rotation=270, va='center', fontsize=11)
    f.tight_layout(rect=(.028, .035, .985, .955), h_pad=.35, w_pad=.35); p = a[0, 2].get_position(); f.text(p.x1, .008, xl, ha='right', va='bottom', fontsize=11.5); f.text(.006, p.y1, yl, rotation=90, va='top', ha='left', fontsize=11.5); head(f, sub); sv(f, n)
H = lambda x, v, e, **k: x.hist(np.clip(v, e[0], np.nextafter(e[-1], 0)), e, weights=np.full(len(v), 100 / len(v)), histtype='step', **k)
# ------------------------------------------------------------------ Landau fits
FITW = {'N0': 4, 'Q_aval_fC': 20, 'Q_U_t500_fC': 4, 'Q_V_t500_fC': 4}; FIT = {}; rows = []
for q, w in FITW.items():
    for d in DS:
        for t in TS:
            v = g(d, t)[q].to_numpy(float); s = .5 if q == 'N0' else 0
            lo, hi = np.floor(np.percentile(v, 5) / w) * w - s, np.ceil(np.percentile(v, 90) / w) * w - s; r = lfit.fit(v, lo, hi, int(round((hi - lo) / w))); FIT[q, d, t] = (r, lo, hi); n, m, sg = r['p']; c95 = np.percentile(v, 95)
            alt = [lfit.fit(v, np.floor(np.percentile(v, a) / w) * w - s, np.ceil(np.percentile(v, b) / w) * w - s, int(round((np.ceil(np.percentile(v, b) / w) - np.floor(np.percentile(v, a) / w)))))['p'][1] for a, b in ((2, 95), (10, 85))]
            rows.append(dict(quantity=q, d_in_mm=d, theta_u_deg=t, n=len(v), mean=v.mean(), sem=v.std(ddof=1) / len(v) ** .5, fit_lo=lo, fit_hi=hi, MPV=m, MPV_err=r['err'][1], MPV_range_shift=max(abs(x - m) for x in alt), sigma=sg, sigma_err=r['err'][2], chi2=r['chi2'], ndf=r['ndf'], prob=r['prob'],
                             above_P95_data_pct=100 * (v > c95).mean(), above_P95_fit_pct=100 * n * lfit.landau.sf(c95, m + lfit.SH * sg, sg) / len(v)))
pd.DataFrame(rows).to_csv('tables/landau_fits.csv', index=False, float_format='%.6g')
def lcurve(x, q, d, t, w, c):
    r, lo, hi = FIT[q, d, t]; n, m, s = r['p']; f = lambda z: 100 / len(g(d, t)) * n * w * lfit.landau.pdf(z, m + lfit.SH * s, s); z = np.linspace(lo, hi, 300); x.plot(z, f(z), color=c, lw=1.7); z = np.linspace(hi, x.get_xlim()[1], 200); x.plot(z, f(z), color=c, lw=1.2, ls=(0, (4, 2))); return r
def spec(q, hi, w, xl, n, s=0.):
    f, a = grid(); e = np.arange(0, hi + w / 2, w) - s
    for i, d in enumerate(DS):
        for j, t in enumerate(TS):
            x = a[i, j]; v = g(d, t)[q].to_numpy(float); x.set_xlim(-.02 * hi, hi * 1.02); H(x, v, e, color='black', lw=1.3); r = lcurve(x, q, d, t, w, CV); rlog(x); x.set_ylim(.03, 90)
            x.text(.95, .94, f'mean {v.mean():.{1 if v.mean() < 100 else 0}f}', transform=x.transAxes, ha='right', va='top', fontsize=9.5); x.text(.95, .80, f'MPV {r["p"][1]:.1f} ± {r["err"][1]:.1f}\nχ$^2$/ndf {r["chi2"]:.0f}/{r["ndf"]}', transform=x.transAxes, ha='right', va='top', fontsize=9.5, color=CV)
    fin(f, a, xl, 'Muons per bin [%]', n)
spec('N0', 250, 5, 'Number of primary electrons N$_0$', 'q1_spec', .5); spec('Q_aval_fC', 1600, 40, 'Avalanche ion charge on all wires Q$_{aval}$ [fC]', 'q2_spec')
f, a = grid(); e = np.arange(0, 321, 8)
for i, d in enumerate(DS):
    for j, t in enumerate(TS):
        x = a[i, j]; x.set_xlim(-6, 326)
        for k, (q, c, l) in enumerate((('Q_U_t500_fC', CU, 'U'), ('Q_V_t500_fC', CV, 'V'))): v = g(d, t)[q]; H(x, v, e, color=c, lw=1.3); r = lcurve(x, q, d, t, 8, c); x.text(.95, .94 - .14 * k, f'{l}: mean {v.mean():.1f}, MPV {r["p"][1]:.0f}', transform=x.transAxes, ha='right', va='top', fontsize=9.3, color=c)
        rlog(x); x.set_ylim(.03, 90)
fin(f, a, 'Charge induced on one cathode, 0–500 ns [fC]', 'Muons per bin [%]', 'q3_spec')
def asy(q, xl, n, lim=1, nb=40, log=0):
    f, a = grid(); e = np.linspace(-lim, lim, nb + 1)
    for i, d in enumerate(DS):
        for j, t in enumerate(TS):
            x = a[i, j]; v = g(d, t)[q].dropna(); H(x, v, e, color=CA[t], lw=1.5); x.axvline(0, color='0.55', lw=.9, ls=':'); x.axvline(v.mean(), color=CV, ls='--', lw=1.4)
            tx = neg(f'mean {v.mean():+.3f}\nSD {v.std():.3f}').replace('−0.000', '0.000')
            x.text(.05 if not log else .5, .94, tx if not log else neg(f'mean {v.mean():+.2f}'), transform=x.transAxes, va='top', ha='left' if not log else 'center', fontsize=9.5, bbox=dict(fc='white', ec='none', pad=.6))
    if log: rlog(a[0, 0]); a[0, 0].set_ylim(.03, 900)
    else: a[0, 0].set_ylim(0, 1.25 * a[0, 0].get_ylim()[1])
    fin(f, a, xl, 'Muons per bin [%]', n)
asy('A0', 'Primary electrons A$_0$', 'q1_asym', nb=41); asy('A_aval', 'Avalanche charge A$_{aval}$', 'q2_asym'); asy('A_UV_t500', 'Induced charge A$_{UV}$, 0–500 ns', 'q3_asym', .2, 50); asy('A_LR', 'Right against left wire A$_{LR}$', 'b_alr', log=1)
# ------------------------------------------------------------------ geometry
f, a = plt.subplots(figsize=(7.7, 5.25)); a.fill_between([-3.4, 5.4], 3, 3.42, color=CU, lw=0); a.fill_between([-3.4, 5.4], -3.42, -3, color=CV, lw=0); a.axhline(0, color='0.6', lw=.8, ls=':')
for w in (-3, 0, 3): a.plot(w, 0, 'o', color='black', ms=8)
for b in (-1.5, 1.5, 4.5): a.plot([b, b], [-3, 3], color='0.45', ls='--', lw=1)
for t in TS:
    s = np.tan(np.radians(t)) * 3; a.annotate('', xy=(.75 + 2 * s, 3), xytext=(.75, -3), arrowprops=dict(arrowstyle='-|>', color=CA[t], lw=2)); a.plot(.75 + s, 0, 'x', color=CA[t], ms=9, mew=2.2); a.text(.75 + 2 * s + (0 if t else .08), 2.55, neg(f'{t:+d}°') if t else '0°', color=CA[t], fontsize=13, ha={-20: 'right', 0: 'left', 20: 'left'}[t], weight='bold', bbox=dict(fc='white', ec='none', pad=.8))
for d, h in zip(DS, ('center', 'center', 'left')): a.plot([d, d], [-3.42, -3.58], color='black', lw=1.5); a.text(d, -3.86, f'{d:g}', ha=h, fontsize=11.5)
a.text(-.35, -3.86, 'd$_{in}$ [mm] =', ha='right', fontsize=11.5); a.annotate('', xy=(.75, -2.45), xytext=(0, -2.45), arrowprops=dict(arrowstyle='<->', color='black', lw=1.2)); a.plot([0, 0], [-3, 0], color='0.75', lw=.8); a.text(-.1, -2.45, 'd$_{in}$', ha='right', va='center', fontsize=12.5)
a.text(5.3, 3.2, 'cathode U (upper), v = +3 mm', color='white', fontsize=11.5, va='center', ha='right', weight='bold'); a.text(5.3, -3.22, 'cathode V (lower), v = −3 mm', color='white', fontsize=11.5, ha='right', va='center', weight='bold'); a.text(3.15, .3, 'anode wire', fontsize=11.5); a.text(4.42, 1.7, 'cell\nboundary', fontsize=10.5, color='0.3', ha='right')
a.annotate('', xy=(3, -1), xytext=(0, -1), arrowprops=dict(arrowstyle='<->', color='0.2', lw=1.1)); a.text(2.35, -.93, '3 mm', fontsize=11, ha='center', va='bottom', bbox=dict(fc='white', ec='none', pad=.6)); a.text(-3.3, .15, 'wire plane, v = 0', fontsize=10.5, color='0.3', va='bottom')
a.set_xlim(-3.4, 5.4); a.set_ylim(-4.05, 3.45); a.set_aspect('equal'); a.axis('off'); a.annotate('', xy=(5.3, -3.86), xytext=(4.1, -3.86), arrowprops=dict(arrowstyle='-|>', color='black')); a.text(4.0, -3.86, 'u', ha='right', va='center', fontsize=12.5); f.subplots_adjust(0, 0, 1, 1); sv(f, 'geom')
# special angles, to scale
f, ax = plt.subplots(1, 3, figsize=(11.55, 3.45))
for a, (d, t, l) in zip(ax, ((0, np.degrees(np.arctan(.5)), 'between wires'), (.75, -np.degrees(np.arctan(.25)), 'at a wire'), (.75, np.degrees(np.arctan(.25)), 'between wires'))):
    s = 3 * np.tan(np.radians(t)); a.fill_between([-2.4, 4.4], 3, 3.3, color=CU, lw=0); a.fill_between([-2.4, 4.4], -3.3, -3, color=CV, lw=0); a.axhline(0, color='0.6', lw=.8, ls=':')
    for w in (0, 3): a.plot(w, 0, 'o', color='black', ms=9)
    for b in (-1.5, 1.5): a.plot([b, b], [-3, 3], color='0.45', ls='--', lw=1)
    a.annotate('', xy=(d + 2 * s, 3), xytext=(d, -3), arrowprops=dict(arrowstyle='-|>', color=CV if abs(d + s - 1.5) < .01 else CG, lw=2.2)); a.plot(d + s, 0, 'x', color='black', ms=11, mew=2.4); a.set_xlim(-2.4, 4.4); a.set_ylim(-3.35, 4.3); a.set_aspect('equal'); a.axis('off'); a.text(1, 4.2, neg(f'd$_{{in}}$ = {d:g} mm, θ$_u$ = {t:+.3f}°'), ha='center', va='top', fontsize=12.5); a.text(4.35, -2.6, f'u$_0$ = {abs(d + s):.1f} mm\n{l}', ha='right', va='bottom', fontsize=11, bbox=dict(fc='white', ec='none', pad=1))
f.subplots_adjust(0, 0, 1, 1, .02); sv(f, 'special')
# ------------------------------------------------------------------ wires
f, ax = plt.subplots(1, 3, figsize=(11.55, 3.55), sharey=True); e = np.linspace(0, 1000, 51)
for x, d in zip(ax, DS):
    h = g(d, 20); en, nx = h['Q_wire_ref+0_fC'], h['Q_wire_ref+1_fC']
    for v, c, l, y in ((h.Q_aval_fC, 'black', 'all wires', .93), (en, CA[20], 'entry wire', .85), (nx, CG, 'next wire', .77)): H(x, v, e, color=c, lw=1.6); x.text(.94, y, f'{l}: mean {v.mean():.0f} fC', color=c, transform=x.transAxes, ha='right', va='top', fontsize=10.5)
    rlog(x); x.set_ylim(.03, 800); x.set_title(f'd$_{{in}}$ = {d:g} mm, θ$_u$ = +20°', fontsize=11.5); S.axes(x, 'Avalanche ion charge [fC]', 'Muons per 20 fC [%]' if d == 0 else '')
lab(ax[0], .3, .985); [t.set_position((t.get_position()[0], t.get_position()[1] - .1)) for t in ax[0].texts[:3]]; f.tight_layout(); sv(f, 'wire')
f, a = grid()
for i, d in enumerate(DS):
    for j, t in enumerate(TS):
        h = g(d, t); en = h['Q_wire_ref+0_fC']; H(a[i, j], h.Q_aval_fC, e, color='0.6', lw=1.2); H(a[i, j], en, e, color=CA[t], lw=1.5); rlog(a[i, j]); a[i, j].set_ylim(.03, 300); a[i, j].text(.95, .94, f'mean {en.mean():.0f} fC\nexactly zero: {100 * (en == 0).mean():.1f}%', transform=a[i, j].transAxes, ha='right', va='top', fontsize=9.5)
fin(f, a, 'Avalanche ion charge on the entry wire [fC]  (grey: all wires)', 'Muons per 20 fC [%]', 'b_wire')
# ------------------------------------------------------------------ means at the three stages
ST = (('A0', 'Mean A$_0$', .4), ('A_aval', 'Mean A$_{aval}$', .4), ('A_UV_t500', 'Mean A$_{UV}$, 0–500 ns', .08))
f, ax = plt.subplots(1, 3, figsize=(11.55, 3.55))
for k, (x, (q, l, y)) in enumerate(zip(ax, ST)):
    x.axhline(0, color='0.5', lw=.9, ls=':')
    for t, o in zip(TS, (-.03, 0, .03)): r = [g(d, t)[q] for d in DS]; x.errorbar(np.array(DS) + o, [v.mean() for v in r], [v.sem() for v in r], fmt=MK[t] + '-', color=CA[t], ms=7, lw=1, label=TL[t])
    x.set_ylim(-y, y); x.set_xlim(-.15, 1.6); S.axes(x, 'Entry offset d$_{in}$ [mm]', l)
lab(ax[0]); ax[1].legend(fontsize=10, loc='upper left', ncol=1); ax[2].text(.05, .95, 'scale 5 times finer', transform=ax[2].transAxes, va='top', fontsize=10.5); f.tight_layout(); sv(f, 'means')
# ------------------------------------------------------------------ response A_UV(A_aval), 0.75 mm
def prof(x, y, e): i = np.digitize(x, e) - 1; o = [(.5 * (e[k] + e[k + 1]), y[i == k].mean(), y[i == k].std(ddof=1) / np.sqrt((i == k).sum())) for k in range(len(e) - 1) if (i == k).sum() >= 10]; return np.array(o).T
RF = pd.read_csv('tables/response_fits.csv')
def h2(a, u, v, eu, ev, vm): i = a.hist2d(u, v, bins=[eu, ev], cmap=KB, cmin=1, vmin=0, vmax=vm)[3]; return i
def response(d, n, ts=TS):
    f, ax = plt.subplots(1, 3, figsize=(11.55, 3.75), sharey=True); E, EV = np.linspace(-1, 1, 51), np.linspace(-.2, .2, 51); EP = np.linspace(-1, 1, 21)
    for a, t in zip(ax, ts):
        h = g(d, t); im = h2(a, h.A_aval, h.A_UV_t500, E, EV, 30); px, py, pe = prof(h.A_aval.to_numpy(), h.A_UV_t500.to_numpy(), EP); r = RF[(RF.d_in_mm == d) & (RF.theta_u_deg == t)].iloc[0]; z = np.array([-1, 1]); a.plot(z, r.b + r.k * z, color=CV, lw=1.6); a.errorbar(px, py, pe, fmt='o', color='black', ms=4)
        a.axhline(0, color='0.5', lw=.8, ls=':'); a.axvline(0, color='0.5', lw=.8, ls=':'); a.set_title(f'd$_{{in}}$ = {d:g} mm, {TL[t]}', fontsize=11.5); S.axes(a, 'Avalanche asymmetry A$_{aval}$', 'Cathode asymmetry A$_{UV}$' if t == ts[0] else '')
        a.text(.96, .05, neg(f'k = {r.k:.4f} ± {r.k_err:.4f}\nb = {r.b:+.4f} ± {r.b_err:.4f}\nr = {r.r:.3f}').replace('b = +0.0001', 'b = 0.0001'), transform=a.transAxes, ha='right', va='bottom', fontsize=10)
    lab(ax[0]); f.tight_layout(rect=(0, 0, .94, 1)); p = ax[2].get_position(); c = f.colorbar(im, cax=f.add_axes([.945, p.y0, .012, p.height])); c.set_label('Muons', loc='top'); sv(f, n)
response(.75, 'resp')
f, a = grid(); f0 = np.linspace(-1, 1, 42); ev = np.linspace(-.25, .25, 41)
for i, d in enumerate(DS):
    for j, t in enumerate(TS): h = g(d, t); h2(a[i, j], h.A_aval, h.A_UV_t500, f0, ev, 40); r = RF[(RF.d_in_mm == d) & (RF.theta_u_deg == t)].iloc[0]; z = np.array([-1, 1]); a[i, j].plot(z, r.b + r.k * z, color=CV, lw=1.2); a[i, j].set_xticks((-.5, 0, .5)); a[i, j].text(.05, .94, f'k = {r.k:.3f}\nr = {r.r:.3f}', transform=a[i, j].transAxes, va='top', fontsize=9.5); a[i, j].axhline(0, color='0.5', lw=.7, ls=':'); a[i, j].axvline(0, color='0.5', lw=.7, ls=':')
fin(f, a, 'Avalanche asymmetry A$_{aval}$', 'Cathode asymmetry A$_{UV}$, 0–500 ns', 'b_c2')
f, a = grid()
for i, d in enumerate(DS):
    for j, t in enumerate(TS): h = g(d, t); h2(a[i, j], h.A0, h.A_aval, f0, f0, 14); a[i, j].text(.05, .94, f'r = {h.A0.corr(h.A_aval):.2f}', transform=a[i, j].transAxes, va='top', fontsize=9.5); a[i, j].axhline(0, color='0.5', lw=.7, ls=':'); a[i, j].axvline(0, color='0.5', lw=.7, ls=':'); a[i, j].set_ylim(-1, 1.45); a[i, j].set_xticks((-.5, 0, .5))
fin(f, a, 'Primary asymmetry A$_0$', 'Avalanche asymmetry A$_{aval}$', 'b_c1')
def chain(d, t, n):
    f, ax = plt.subplots(1, 3, figsize=(11.55, 3.75)); h = g(d, t); L = {'A0': ('Primary asymmetry A$_0$', 1), 'A_aval': ('Avalanche asymmetry A$_{aval}$', 1), 'A_UV_t500': ('Cathode asymmetry A$_{UV}$', .2)}
    for a, (p, q) in zip(ax, (('A0', 'A_aval'), ('A_aval', 'A_UV_t500'), ('A0', 'A_UV_t500'))):
        u, v = h[p].to_numpy(), h[q].to_numpy(); y = L[q][1]; im = h2(a, u, v, np.linspace(-1, 1, 42), np.linspace(-y, y, 41), 25); px, py, pe = prof(u, v, np.linspace(-1, 1, 21)); a.errorbar(px, py, pe, fmt='o', color='black', ms=4); a.set_ylim(-y, 1.35 * y); a.axhline(0, color='0.5', lw=.8, ls=':'); a.axvline(0, color='0.5', lw=.8, ls=':'); S.axes(a, L[p][0], L[q][0]); a.text(.96, .05, f'r = {np.corrcoef(u, v)[0, 1]:.2f}', transform=a.transAxes, ha='right', va='bottom', fontsize=12)
    for a, s in zip(ax, ('ionisation → avalanche', 'avalanche → cathodes', 'ionisation → cathodes')): a.text(.96, .95, s, transform=a.transAxes, ha='right', va='top', fontsize=10.5)
    f.tight_layout(rect=(0, 0, .94, .94)); p = ax[2].get_position(); c = f.colorbar(im, cax=f.add_axes([.945, p.y0, .012, p.height])); c.set_label('Muons', loc='top'); head(f, f'{SUB}, d$_{{in}}$ = {d:g} mm, {TL[t]}, same muons in all panels', .01, .935); sv(f, n)
chain(.75, 20, 'chain'); chain(.75, 0, 'b_chain0')
# ------------------------------------------------------------------ mechanism map
C = pd.read_csv(U + 'lut_side_switch_map_v1/map_cells.csv'); K = (C.sw / (C.sw + C.same)).to_numpy().reshape(15, 15); K = np.c_[K[:, ::-1], K]; K = np.r_[K[::-1], K]; K = np.r_[K, K]
for n, tr in (('map0', ()), ('mech', (-20, 20))):
    f, a = plt.subplots(figsize=(7.7, 5.25)); im = a.imshow(100 * K.T, origin='lower', extent=(-1.5, 4.5, -3, 3), cmap=KB, vmin=0, vmax=50, aspect='equal', interpolation='nearest')
    for w in (0, 3): a.plot(w, 0, 'o', color='white', ms=11); a.plot(w, 0, 'o', color='black', ms=8)
    (a.axhline(0, color='white', lw=.9, ls=':') if tr else None); a.axvline(1.5, color='black', ls='--', lw=1)
    if not tr:
        for x, y, s in ((0, 1.5, 'near a wire:\nstays on its side'), (3, -1.5, 'near a wire:\nstays on its side')): a.text(x, y, s, ha='center', va='center', color='white', fontsize=12, weight='bold')
        a.text(1.72, 1.6, 'cell boundary: shared', ha='center', va='center', rotation=90, fontsize=12, weight='bold'); a.text(1.5, -.02, 'wire plane: shared', ha='center', va='center', fontsize=10.5, weight='bold')
    for t in tr: s = np.tan(np.radians(t)) * 3; a.annotate('', xy=(.75 + 2 * s, 3), xytext=(.75, -3), arrowprops=dict(arrowstyle='-|>', color='white', lw=5.5)); a.annotate('', xy=(.75 + 2 * s, 3), xytext=(.75, -3), arrowprops=dict(arrowstyle='-|>', color=CA[t], lw=2.8)); a.text((-.75, 2.7)[t > 0], (1.9, 1.75)[t > 0], neg(f'{t:+d}°'), color=CA[t], fontsize=14, weight='bold', ha='center' if t < 0 else 'left', bbox=dict(fc='white', ec='none', pad=1.5))
    S.axes(a, 'Birth position of the electron u − u$_{wire}$ [mm]', 'Birth height v [mm]'); c = f.colorbar(im, fraction=.045, pad=.02); c.set_label('Avalanche charge on the other side [%]', loc='top'); f.tight_layout(rect=(0, 0, 1, .955)); head(f, 'drift table (Garfield++), 0.1 × 0.2 mm cells'); sv(f, n)
# ------------------------------------------------------------------ maps over 108 settings
G = F.groupby(['d', 't']); ds, ts = sorted(F.d.unique()), sorted(F.t.unique()); dm = lambda v: (np.array(v)[1:] + np.array(v)[:-1]) / 2; xe, ye, th = np.r_[-.0625, dm(ds), 1.4375], np.r_[-35, dm(ts), 35], np.linspace(-35, 35, 1401)
def zmap(a, Z, cm, lo, hi, lines=1, ms=2.5):
    im = a.pcolormesh(xe, ye, Z, cmap=cm, vmin=lo, vmax=hi); a.plot(*np.meshgrid(ds, ts), '.', color='0.3', ms=ms)
    if lines: [a.plot(n - V * np.tan(np.radians(th)), th, l, color='black', lw=1.8) for n, l in ((0, '-'), (3, '-'), (1.5, '--'), (-1.5, '--'))]; a.axhline(0, color='black', ls=':', lw=1.8)
    a.set_xlim(xe[0], xe[-1]); a.set_ylim(-35, 35); a.minorticks_off(); a.set_yticks(ts); a.set_yticklabels([neg(str(t)) for t in ts]); return im
f, ax = plt.subplots(1, 2, figsize=(7.7, 5.25), sharey=True)
for a, q, l in ((ax[0], 'A_aval', 'Mean A$_{aval}$'), (ax[1], 'A_UV_t500', 'Mean A$_{UV}$, 0–500 ns')): Z = G[q].mean().unstack().T.to_numpy(); v = np.abs(Z).max(); im = zmap(a, Z, 'RdBu_r', -v, v); a.set_xlabel('Entry offset d$_{in}$ [mm]', loc='right'); c = f.colorbar(im, ax=a, orientation='horizontal', pad=.14, fraction=.05); c.set_label(l, loc='right'); c.locator = MaxNLocator(5); c.update_ticks()
ax[0].set_ylabel('θ$_u$ [deg]', loc='top'); f.tight_layout(rect=(0, 0, 1, .95)); head(f); sv(f, 'zeros')
f, ax = plt.subplots(2, 3, figsize=(8.9, 5.25)); LB = {'A0': 'A$_0$', 'A_aval': 'A$_{aval}$', 'A_UV_t500': 'A$_{UV}$'}
for j, q in enumerate(LB):
    for i, k in enumerate(('mean', 'std')): Z = G[q].agg(k).unstack().T.to_numpy(); a = ax[i, j]; v = np.abs(G['A_aval' if q == 'A0' else q].mean()).max(); im = zmap(a, Z, 'RdBu_r' if i == 0 else KB, -v if i == 0 else 0, v if i == 0 else Z.max(), i == 0, 1.5); a.set_title(('Mean ' if i == 0 else 'SD of ') + LB[q], fontsize=11); f.colorbar(im, ax=a, pad=.02).ax.tick_params(labelsize=9); a.tick_params(labelsize=9); a.set_yticks((-30, -20, -10, 0, 10, 20, 30)); a.set_yticklabels(['−30', '−20', '−10', '0', '10', '20', '30'])
    ax[1, j].set_xlabel('d$_{in}$ [mm]', loc='right')
for i in (0, 1): ax[i, 0].set_ylabel('θ$_u$ [deg]', loc='top')
f.tight_layout(rect=(0, 0, 1, .955)); head(f); sv(f, 'b_six')
# ------------------------------------------------------------------ prediction, theta_w
P, L = pd.read_csv(TR + 'figures/points.csv'), pd.read_csv(TR + 'lut_prediction.csv'); L = L[L.kind == 'curve']
f, ax = plt.subplots(2, 2, figsize=(7.9, 5.25), sharex=True)
for i, d in enumerate((0, .75)):
    z = P[(P.d_in_mm == d) & (P.theta_w_deg == 0)]; k = np.arange(-2, 3)
    for j, (q, l) in enumerate((('A_aval', 'Mean A$_{aval}$'), ('A_UV_t500', 'Mean A$_{UV}$, 0–500 ns'))):
        a = ax[i, j]; a.axhline(0, color='0.5', lw=.9, ls=':')
        for c, ls in ((3 * k - d, '-'), (3 * k + 1.5 - d, '--')): [a.axvline(t, color='0.5', lw=1, ls=ls) for t in np.degrees(np.arctan(c / V))]
        if j == 0: c = L[L.d_in_mm == d]; a.plot(c.theta_u_deg, c.A_pred_cells, color=CV, lw=1.7, label='prediction')
        for new, fc, lb in ((0, 'white', 'earlier runs'), (1, 'black', 'new run')): h = z[(z.run == 'targeted') == bool(new)]; a.errorbar(h.theta_u_deg, h[q + '_mean'], h[q + '_sem'], fmt='o', color='black', mfc=fc, ms=5, label=lb)
        a.set_xlim(-37, 37); a.set_ylim(*((-.33, .45) if j == 0 else (-.065, .085))); S.axes(a, 'θ$_u$ [deg]' if i else '', l); a.text(.96, .95, f'd$_{{in}}$ = {d:g} mm', transform=a.transAxes, ha='right', va='top', fontsize=10.5, bbox=dict(fc='white', ec='none', pad=1))
lab(ax[0, 0], fs=11.5); ax[1, 0].legend(fontsize=10, loc='upper left', ncol=1, handlelength=1.3, borderaxespad=.3, frameon=True, facecolor='white', edgecolor='none', framealpha=1); f.tight_layout(); sv(f, 'blind')
z = P[(P.d_in_mm == .75) & P.theta_u_deg.isin(TS) & P.run.isin(('main', 'targeted'))]; ms = pd.read_csv(TR + 'figures/theta_w_sd_matched_N0.csv')
f, ax = plt.subplots(1, 3, figsize=(11.55, 3.55)); f2, a2 = plt.subplots(1, 3, figsize=(11.55, 3.55))
for j, (q, l, y) in enumerate(ST):
    ax[j].axhline(0, color='0.5', lw=.9, ls=':')
    for t in TS: h = z[z.theta_u_deg == t].sort_values('theta_w_deg'); ax[j].errorbar(h.theta_w_deg, h[q + '_mean'], h[q + '_sem'], fmt=MK[t] + '-', color=CA[t], ms=6, lw=1, label=TL[t]); a2[j].errorbar(h.theta_w_deg, h[q + '_sd'], h[q + '_sd_err'], fmt=MK[t] + '-', color=CA[t], ms=6, lw=1, label=TL[t]); r = ms[(ms.theta_u_deg == t) & (ms.quantity == q)]; a2[j].plot(r.theta_w_deg, r.sd_same_N0, MK[t] + '--', color=CA[t], mfc='white', ms=6, lw=1)
    ax[j].set_ylim(-y, y); a2[j].set_ylim(0, (.6, .6, .075)[j]); S.axes(ax[j], 'θ$_w$ [deg]', l); S.axes(a2[j], 'θ$_w$ [deg]', l.replace('Mean', 'SD of'))
for A in (ax, a2): lab(A[0], sub='d$_{in}$ = 0.75 mm'); A[1].legend(fontsize=10, loc='lower left')
f.tight_layout(); sv(f, 'thw'); f2.tight_layout(); sv(f2, 'b_thw_sd')
Z = pd.read_csv(U + 'pi_charge_scan_table_chargegun_targeted_p10_v1/crossings.csv', low_memory=False); m = Z.id.str.extract(r"_d([+-]\d+)_tu([+-]\d+)_tw([+-]\d+)_\d+$"); Z['t'], Z['w'] = m[1].astype(int) / 1000, m[2].astype(int) / 1000; W = pd.concat([Z[Z.w > 0], X[X.d == .75]]); W = W.assign(nm=W.N0 / W.path_mm, R=(W.Q_U_t500_fC + W.Q_V_t500_fC) / W.Q_aval_fC); W['w'] = W.w.astype(float)
f, ax = plt.subplots(1, 3, figsize=(11.55, 3.55))
for a, (q, l, y) in zip(ax, (('N0', 'Mean N$_0$', 115), ('nm', 'Mean N$_0$ per mm of path', 14), ('R', 'Mean (Q$_U$ + Q$_V$)/Q$_{aval}$', .55))):
    for t in TS: h = W[W.t == t].groupby('w')[q].agg(['mean', 'sem']); a.errorbar(h.index, h['mean'], h['sem'], fmt=MK[t] + '-', color=CA[t], ms=6, lw=1, label=TL[t])
    a.set_ylim(0, y); S.axes(a, 'θ$_w$ [deg]', l)
lab(ax[0], sub='d$_{in}$ = 0.75 mm'); ax[1].legend(fontsize=10, loc='lower left'); f.tight_layout(); sv(f, 'b_thw_q')
# ------------------------------------------------------------------ shapes, momentum, mirror, R, delay
f, a = grid(); e = np.linspace(0, 5, 51)
for i, d in enumerate(DS):
    for j, t in enumerate(TS): h = g(d, t); [H(a[i, j], h[q] / h[q].mean(), e, color=c, lw=1.2, ls=ls, label=l) for q, c, ls, l in (('N0', '0.6', '-', 'N$_0$'), ('Q_aval_fC', 'black', '-', 'Q$_{aval}$'), ('Q_U_t500_fC', CU, '-', 'Q$_U$'), ('Q_V_t500_fC', CV, '--', 'Q$_V$'))]; rlog(a[i, j]); a[i, j].set_ylim(.03, 60)
a[0, 2].legend(fontsize=9); fin(f, a, 'Charge / its mean at that setting', 'Muons per bin [%]', 'b_sup')
f, a = grid(); e = np.linspace(-3.5, 3.5, 36); sd = {q: X[q].std() for q in LB}
for i, d in enumerate(DS):
    for j, t in enumerate(TS): h = g(d, t); [H(a[i, j], h[q].dropna() / sd[q], e, color=c, lw=1.4, label=LB[q]) for q, c in (('A0', '0.6'), ('A_aval', 'black'), ('A_UV_t500', CG))]; a[i, j].axvline(0, color='0.5', lw=.8, ls=':')
a[0, 2].legend(fontsize=9.5); fin(f, a, 'Asymmetry / its SD over all nine settings', 'Muons per bin [%]', 'b_supa')
f, ax = plt.subplots(2, 3, figsize=(7.9, 5.25))
for a, (q, l, b) in zip(ax.flat, (('N0', 'N$_0$', np.linspace(0, 250, 41)), ('Q_aval_fC', 'Q$_{aval}$ [fC]', np.linspace(0, 1600, 41)), ('Q_U_t500_fC', 'Q$_U$ [fC]', np.linspace(0, 320, 41)), ('A0', 'A$_0$', np.linspace(-1, 1, 42)), ('A_aval', 'A$_{aval}$', np.linspace(-1, 1, 41)), ('A_UV_t500', 'A$_{UV}$', np.linspace(-.2, .2, 41)))):
    for ZZ, c, ls, lb in ((X, 'black', '-', '10 GeV/c'), (X4, CV, '--', '4 GeV/c')): v = ZZ[q].dropna(); H(a, v, b, color=c, ls=ls, lw=1.4, label=lb)
    (rlog(a), a.set_ylim(.02, 60)) if b[0] == 0 else a.set_ylim(0, 1.2 * a.get_ylim()[1]); S.axes(a, l, '')
ax[0, 0].legend(fontsize=9.5); f.tight_layout(rect=(.025, 0, 1, .955)); f.text(.006, .93, 'Muons per bin [%]', rotation=90, va='top', fontsize=11.5); head(f, 'particle gun muons, nine settings together'); sv(f, 'b_mom')
f, ax = plt.subplots(1, 3, figsize=(11.55, 3.55)); A1, A2 = g(.75, -20, M[M.w == 0]), M[M.d == -.75]
for a, (q, l, b) in zip(ax, (('A0', 'A$_0$', np.linspace(-1, 1, 32)), ('A_aval', 'A$_{aval}$', np.linspace(-1, 1, 31)), ('A_UV_t500', 'A$_{UV}$, 0–500 ns', np.linspace(-.2, .2, 31)))): H(a, A1[q], b, color='black', lw=1.5, label='d$_{in}$ = +0.75 mm, −20°'); H(a, A2[q], b, color=CV, ls='--', lw=1.5, label='d$_{in}$ = −0.75 mm, +20°'); S.axes(a, l, 'Muons per bin [%]'); a.set_ylim(0, 1.55 * a.get_ylim()[1])
lab(ax[0]); ax[1].legend(fontsize=10); f.tight_layout(); sv(f, 'b_mir')
X_ = X.assign(R=(X.Q_U_t500_fC + X.Q_V_t500_fC) / X.Q_aval_fC); f, ax = plt.subplots(1, 3, figsize=(11.55, 3.55))
for t in TS:
    r = [g(d, t, X_).R for d in DS]; ax[1].errorbar(DS, [v.mean() for v in r], [v.std() for v in r], fmt=MK[t] + '-', color=CA[t], ms=6, lw=1, label=TL[t], capsize=3)
    h = g(.75, t, X_); H(ax[0], h.R, np.linspace(.38, .4, 41), color=CA[t], lw=1.5, label=TL[t]); px, py, pe = prof(np.abs(h.A_aval).to_numpy(), h.R.to_numpy(), np.linspace(0, 1, 11)); ax[2].errorbar(px, py, pe, fmt=MK[t] + '-', color=CA[t], ms=6, lw=1, label=TL[t])
S.axes(ax[0], 'R = (Q$_U$ + Q$_V$)/Q$_{aval}$', 'Muons per bin [%]'); S.axes(ax[1], 'Entry offset d$_{in}$ [mm]', 'Mean R (bars: SD)'); S.axes(ax[2], '|A$_{aval}$|', 'Mean R'); ax[0].set_ylim(0, 1.5 * ax[0].get_ylim()[1]); [a.set_ylim(.38, .4) for a in ax[1:]]; ax[0].xaxis.set_major_locator(MaxNLocator(5)); lab(ax[0], sub='d$_{in}$ = 0.75 mm, 0–500 ns'); ax[1].legend(fontsize=10, loc='lower left'); ax[2].text(.05, .95, 'd$_{in}$ = 0.75 mm', transform=ax[2].transAxes, va='top', fontsize=10.5); f.tight_layout(); sv(f, 'b_R')
import pdfplumber
pg = pdfplumber.open(TR + 'zero_delay/zero_delay.pdf').pages[0]; cs = [c['pts'] for c in pg.curves if len(c['pts']) > 100]; ysc = .02 / (257.7 - 202.3); T = pd.read_csv(TR + 'zero_delay/zero_delay.csv'); cc = {0: 'black', .75: CG, 1.45: CV}
f, ax = plt.subplots(1, 3, figsize=(11.55, 3.55)); ed = np.linspace(0, 120, 61); hh = []
for d, p in zip(DS, cs): y = np.array([(311.452 - p[k][1]) * ysc for k in range(1, 120, 2)]); hh.append(y); ax[0].stairs(100 * 2 * y, ed, color=cc[d], lw=1.5, label=f'd$_{{in}}$ = {d:g} mm')
print('time histogram integrals', [round(2 * y.sum(), 3) for y in hh], 'means', [round((y * (ed[1:] + ed[:-1]) / 2).sum() / y.sum(), 1) for y in hh])
for d in DS:
    for n, ls, mk, fc in (('real', '-', 'o', cc[d]), ('zero', '--', 'o', 'white')):
        q = T[(T.d_in_mm == d) & (T.times == n)]; ax[1].plot(q.t_ns, 100 * q['mean'], ls=ls, marker=mk, color=cc[d], mfc=fc, lw=1.2)
        if d: ax[2].plot(q.t_ns, 100 * q.deficit, ls=ls, marker=mk, color=cc[d], mfc=fc, lw=1.2, label=f"{d:g} mm, {'actual times' if n == 'real' else 'all at t = 0'}")
for a in ax[1:]: a.set_xscale('log'); a.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f'10$^{{{round(np.log10(v))}}}$')); a.axvline(500, color='0.5', lw=.9, ls=':')
ax[0].set_xlim(0, 90); ax[0].set_ylim(0, 30); ax[0].legend(fontsize=10, loc='upper right', bbox_to_anchor=(1, .88)); lab(ax[0]); S.axes(ax[0], 'Mean avalanche time of the muon [ns]', 'Muons per 2 ns [%]'); S.axes(ax[1], 'Integration time [ns]', 'Mean (Q$_U$ + Q$_V$)/Q$_{aval}$ [%]'); S.axes(ax[2], 'Integration time [ns]', 'Deficit against d$_{in}$ = 0 [%]'); ax[2].axhline(0, color='0.5', lw=.9, ls=':'); ax[2].legend(fontsize=9.5); f.tight_layout(); sv(f, 'delay')
print('ok')
