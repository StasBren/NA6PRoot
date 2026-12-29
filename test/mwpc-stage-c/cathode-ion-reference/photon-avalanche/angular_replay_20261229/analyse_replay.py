#!/usr/bin/env python3
"""Reconstruction from the replayed strip charges: paired shifts, parallax, resolution. usage: analyse_replay.py WORK_DIR"""
import json, sys, numpy as np
W = sys.argv[1]; Z = np.load(W + '/results.npz'); rng = np.random.default_rng(20261229); TT = (100, 200, 500); OUT = {}; rows = []
s68 = lambda x: np.percentile(np.abs(x - np.median(x)), 68.27); rms = lambda x: np.sqrt(np.mean(x ** 2)); cen = {'all': 2, '3': 4, '5': 5}
for tag, name in (('a', '977 muons (Garfield++ avalanches)'), ('b', 'native crossings (LUT2 avalanches)')):
    t = Z[tag + '_truth']; fr = -t[:, 2] / (t[:, 3] - t[:, 2]); dv = t[:, 3] - t[:, 2]; u0, w0 = t[:, 0] + fr * (t[:, 1] - t[:, 0]), t[:, 4] + fr * (t[:, 5] - t[:, 4]); gu, gw = (t[:, 1] - t[:, 0]) / dv, (t[:, 5] - t[:, 4]) / dv
    S = [k for k in Z.files if k.startswith(tag + '_') and Z[k].ndim == 2 and Z[k].shape[1] == 38]; S.sort(key=lambda k: (k[2:] != 'base', k)); ok = np.all([Z[k][:, 0] == 1 for k in S], 0) & np.isfinite(u0) & np.isfinite(gw); full = (np.abs(t[:, 2]) > 2.9) & (np.abs(t[:, 3]) > 2.9)
    print(f'\n==== {name}: {len(u0)} events, common usable {ok.sum()}, crossing the whole gap {(ok & full).sum()}'); ok &= full; aw = np.degrees(np.arctan(np.abs(gw))); au = np.degrees(np.arctan(np.abs(gu)))
    print('|theta_w| quantiles', np.round(np.percentile(aw[ok], [5, 25, 50, 75, 95]), 1), '|theta_u|', np.round(np.percentile(au[ok], [5, 25, 50, 75, 95]), 1)); ok &= aw < 45; print('|theta_w| < 45:', ok.sum())
    tU, tV = (w0 - .1 * u0) / 1.7, (w0 + .1 * u0) / 1.7; hU, hV = (gw - .1 * gu) / 1.7, (gw + .1 * gu) / 1.7; half = rng.permutation(len(u0)) % 2 == 0
    B = [('all', ok), ('0-2', ok & (aw < 2)), ('2-5', ok & (aw >= 2) & (aw < 5)), ('5-10', ok & (aw >= 5) & (aw < 10)), ('10-20', ok & (aw >= 10) & (aw < 20)), ('20-30', ok & (aw >= 20) & (aw < 30)), ('30-45', ok & (aw >= 30))]
    def rec(k, i, c):
        q = Z[k][:, 2:].reshape(-1, 3, 2, 6)[:, i]; return q[:, 0, cen[c]] - tU, q[:, 1, cen[c]] - tV, q
    fit = lambda r, h, m: float((r[m] * h[m]).sum() / (h[m] ** 2).sum())
    for i, T in enumerate(TT):
        for c in ('all', '3', '5'):
            r0U, r0V, q0 = rec(S[0], i, c); vU0, vV0 = fit(r0U, hU, ok), fit(r0V, hV, ok); f0U, f0V = r0U - vU0 * hU, r0V - vV0 * hV; bu, bw = 8.5 * (f0V - f0U), .85 * (f0U + f0V)
            for k in S:
                rU, rV, q = rec(k, i, c); vU, vV = fit(rU, hU, ok), fit(rV, hV, ok); xu, xw = 8.5 * ((rV - vV0 * hV) - (rU - vU0 * hU)), .85 * ((rU - vU0 * hU) + (rV - vV0 * hV)); du, dw = xu - bu, xw - bw
                # recalibrated: slopes fitted on one half, applied to the other
                cU, cV = np.where(half, fit(rU, hU, ok & ~half), fit(rU, hU, ok & half)), np.where(half, fit(rV, hV, ok & ~half), fit(rV, hV, ok & half)); yu, yw = 8.5 * ((rV - cV * hV) - (rU - cU * hU)), .85 * ((rU - cU * hU) + (rV - cV * hV))
                As = (q[:, 0, 0] - q[:, 1, 0]) / (q[:, 0, 0] + q[:, 1, 0])
                for bn, m in B:
                    if m.sum() < 20: continue
                    ln = np.corrcoef(du[m], gw[m])[0, 1] if k != S[0] else np.nan
                    rows.append([tag, k[2:], T, c, bn, int(m.sum()), 1e3 * rms(du[m]), 1e3 * rms(dw[m]), 1e3 * s68(xu[m]), 1e3 * s68(xw[m]), 1e3 * xu[m].std(), 1e3 * xw[m].std(), 1e3 * s68(yu[m]), 1e3 * s68(yw[m]), 1e3 * yu[m].std(), 1e3 * yw[m].std(), 1e3 * np.mean(du[m] * np.sign(gw[m])), 1e3 * vU * 1, 1e3 * vV * 1, 100 * As[m].std(), float(np.abs(q[m][:, :, 0].sum(1) / q0[m][:, :, 0].sum(1) - 1).max()), ln, 1e3 * rms(du[m] - (yu[m] * 0 + 8.5 * ((vU - vU0) * hU[m] - (vV - vV0) * hV[m])))])
H = 'sample,scenario,t_ns,centroid,abs_theta_w,n,rms_du_um,rms_dw_um,s68_u_um,s68_w_um,sd_u_um,sd_w_um,recal_s68_u_um,recal_s68_w_um,recal_sd_u_um,recal_sd_w_um,mean_du_times_slope_sign_um,v_eff_U_um,v_eff_V_um,sd_UV_asym_pct,max_rel_charge_change,corr_du_slope,rms_du_after_slope_removed_um'.split(',')
open(W + '/summary.csv', 'w').write(','.join(H) + '\n' + '\n'.join(','.join(x if isinstance(x, str) else f'{x:.5g}' for x in r) for r in rows) + '\n')
def show(tag, T, bins, scen=None):
    print(f'\n{tag} {T} ns, all-strip centroid: scenario bin n | RMS shift u w | s68 u w fixed calib | s68 u recal | sd u fixed recal | signed shift | v_eff U V | sd asym | shift left after slope')
    for r in rows:
        if r[0] == tag and r[2] == T and r[3] == 'all' and r[4] in bins and (scen is None or r[1] in scen): print('%-10s %-6s %6d | %6.1f %5.1f | %7.1f %6.1f | %7.1f | %7.1f %7.1f | %+7.1f | %+6.1f %+6.1f | %5.2f | %6.1f' % (r[1], r[4], r[5], r[6], r[7], r[8], r[9], r[12], r[10], r[14], r[16], r[17], r[18], r[19], r[22]))
for tag in 'ab': show(tag, 200, ('all',))
show('b', 200, ('0-2', '2-5', '5-10', '10-20', '20-30', '30-45'), ('base', 'u20', 'b35'))
for T in (100, 500): show('b', T, ('all',), ('base', 'u20', 'b35', 'u10'))
print('\nlargest relative change of total ion charge in any scenario', max(r[20] for r in rows))
for c in ('3', '5'): print('centroid', c, [(r[1], round(r[6], 1), round(r[8], 1), round(r[12], 1)) for r in rows if r[0] == 'b' and r[2] == 200 and r[3] == c and r[4] == 'all'])
