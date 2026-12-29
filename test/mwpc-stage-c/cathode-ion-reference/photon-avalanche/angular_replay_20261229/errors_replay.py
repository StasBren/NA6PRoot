#!/usr/bin/env python3
"""Paired bootstrap errors, cell-position recalibration on held-out crossings, and histograms (all-strip centroid). usage: errors_replay.py WORK_DIR"""
import json, pickle, sys, numpy as np
W = sys.argv[1]; Z = np.load(W + '/results.npz'); a, b = pickle.load(open(W + '/in.pkl', 'rb')); rng = np.random.default_rng(7); H = {}
for tag, S in (('a', a), ('b', b)):
    t = Z[tag + '_truth']; dv = t[:, 3] - t[:, 2]; fr = -t[:, 2] / dv; u0, w0 = t[:, 0] + fr * (t[:, 1] - t[:, 0]), t[:, 4] + fr * (t[:, 5] - t[:, 4]); gu, gw = (t[:, 1] - t[:, 0]) / dv, (t[:, 5] - t[:, 4]) / dv; c0 = np.array([10 * f['patch_shift_cm'] for f in S['frames']])
    names = [k for k in Z.files if k.startswith(tag + '_') and Z[k].ndim == 2 and Z[k].shape[1] == 38 and 'exact' not in k]; ok = np.all([Z[k][:, 0] == 1 for k in names], 0) & (np.abs(t[:, 2]) > 2.9) & (np.abs(t[:, 3]) > 2.9) & (np.abs(gw) < 1); u0, w0, gu, gw, c0 = (x[ok] for x in (u0, w0, gu, gw, c0)); n = len(u0); h = rng.permutation(n) % 2 == 0
    hU, hV = (gw - .1 * gu) / 1.7, (gw + .1 * gu) / 1.7; tU, tV = (w0 - .1 * u0) / 1.7, (w0 + .1 * u0) / 1.7; fit = lambda r, x, m: (r[m] * x[m]).sum() / (x[m] ** 2).sum(); wire = c0 + 3 * np.rint((u0 - c0) / 3); print(f'\n{tag}: {n} crossings; sd of track - nearest wire {1e3 * (u0 - wire).std():.0f} um')
    for i, T in ((1, 200),) if tag == 'a' else ((0, 100), (1, 200), (2, 500)):
        keep = {}; par = None
        for k in sorted(names, key=lambda k: (k[2:] != 'base', k)):
            q = Z[k][ok][:, 2:].reshape(-1, 3, 2, 6)[:, i, :, 2]; rU, rV = q[:, 0] - tU, q[:, 1] - tV; own = [np.where(h, fit(r, x, ~h), fit(r, x, h)) for r, x in ((rU, hU), (rV, hV))]
            if par is None: par = [fit(rU, hU, np.ones(n, bool)), fit(rV, hV, np.ones(n, bool))]
            out = []
            for cU, cV in (par, own): out.append((8.5 * ((rV - cV * hV) - (rU - cU * hU)), .85 * ((rU - cU * hU) + (rV - cV * hV))))
            def cell(res, train_res):                                    # residual against reconstructed position inside the cell, learned on the other half
                y = np.empty(n); x = u0 + res; xl = x - c0 - 3 * np.rint((x - c0) / 3); xt = u0 + train_res; tl = xt - c0 - 3 * np.rint((xt - c0) / 3); e = np.linspace(-1.5, 1.5, 31); z = (e[1:] + e[:-1]) / 2
                for m in (h, ~h): j = np.clip(np.digitize(tl[~m], e) - 1, 0, 29); c = np.bincount(j, minlength=30); f = np.where(c > 9, np.bincount(j, train_res[~m], 30) / np.maximum(c, 1), 0.); y[m] = res[m] - np.interp(xl[m], z, f)
                return y
            base = keep.get('base', out[0][0]) if False else None; keep[k[2:]] = (out[0][0], out[0][1], out[1][0], out[1][1], cell(out[1][0], out[1][0]), None)
            if k[2:] == 'base': tb = out[1][0]
            keep[k[2:]] = keep[k[2:]][:5] + (cell(out[0][0], tb),)       # old calibration, old cell correction
        B = keep['base']; sel = [rng.integers(0, n, n) for _ in range(200)]; print(f' {T} ns | sd(u) fixed calib, change vs baseline | sd(u) recalibrated slope, change | with cell correction: old calib, recalibrated | sd(w) change um | mean shift of u um')
        for k, x in keep.items():
            f = lambda j: ['%8.1f (%+.1f +- %.1f)' % (1e3 * x[j].std(), 1e3 * (x[j].std() - B[j].std()), 1e3 * np.std([x[j][s].std() - B[j][s].std() for s in sel]))][0]
            print('  %-7s %s %s %s %s | %+.2f | %+.1f +- %.1f' % (k, f(0), f(2), f(5), f(4), 1e3 * (x[1].std() - B[1].std()), 1e3 * (x[0] - B[0]).mean(), 1e3 * (x[0] - B[0]).std() / n ** .5))
        if tag == 'b' and T == 200:
            e = np.linspace(-2, 2, 81); H['res_edges'] = e.tolist(); H['res'] = {k: np.histogram(keep[k][0], e)[0].tolist() for k in ('base', 'u20', 'b35')}; e = np.linspace(-.4, .4, 81); H['du_edges'] = e.round(3).tolist(); H['du'] = {k: np.histogram(keep[k][0] - B[0], e)[0].tolist() for k in ('u10', 'u20', 'b35')}; an = np.degrees(np.arctan(gw)); g = np.arange(-45, 46, 5.); j = np.digitize(an, g) - 1; H['angle'] = {k: [[float(g[m] + 2.5), int((j == m).sum()), round(1e3 * float((keep[k][0] - B[0])[j == m].mean()), 1), round(1e3 * float((keep[k][0] - B[0])[j == m].std()), 1)] for m in range(18)] for k in ('u10', 'u20', 'b35')}; H['beyond_0.4mm'] = {k: int((np.abs(keep[k][0] - B[0]) > .4).sum()) for k in ('u10', 'u20', 'b35')}
print('\nHIST ' + json.dumps(H, separators=(',', ':')))
