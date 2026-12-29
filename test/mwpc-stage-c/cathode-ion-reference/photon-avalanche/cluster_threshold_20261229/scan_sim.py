#!/usr/bin/env python3
"""Threshold scan in percent of the anode charge on the archived design-cell simulation. usage: scan_sim.py DATA WORK_REPLAY WORK BINARY STAGE
STAGE: export NAME [HALF OMIT_ABS OMIT_REL] | check | parents HEAD.csv | scan NAME... (NAME = a_base, b_base, a_u20, b_u20, b_b35: a = 977 Garfield++ muons, b = native LUT2 crossings)"""
import csv, json, os, pickle, subprocess, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'angular_replay_20261229'))
from clusters import dense, cluster, selftest
from scenarios import uniform, broaden
D, W0, W, EXE, STAGE = sys.argv[1:6]; ARG = sys.argv[6:]; os.makedirs(W, exist_ok=True); R = D + '/primary_lut_2100_runs/'; KID = '44ffdfa79e026c9b737b27d036e9374ad05af82b1d3fd4d8553aaba8a4087a97'
AR = D + '/cathode-overnight-2100/test_runs/mwpc_stage_c/overnight_2100_weighted_k256_v1/'; EC = 1.602176634e-4   # fC per electron
P = [0, .05, .1, .2, .3, .5, .75, 1, 1.25, 1.5, 1.75, 2, 2.25, 2.5, 2.75, 3, 3.25, 3.5, 3.75, 4, 4.25, 4.5, 4.75, 5, 5.5, 6, 6.5, 7, 7.5, 8, 9, 10, 12.5, 15, 20]; WIN = ['50', '100', '200', '500', 'vmm200', '200fixed', 'vmm200fixed']; C = ['primary', 'wire', 't_ns', 'N_fC', 'r_eff_um', 'D_U_mm', 'D_V_mm', 'C1', 'S1', 'C2', 'S2', 'A']


def inputs(): return dict(zip('ab', pickle.load(open(W0 + '/in.pkl', 'rb'))))


def moments(S, sc):
    X = S['X'].copy(); m = {c: X[:, C.index(c)] for c in ('C1', 'S1', 'C2', 'S2', 'A')}
    if sc != 'base':
        for c, v in (uniform(m, int(sc[1:]) / 100) if sc[0] == 'u' else broaden(m, int(sc[1:]))).items(): X[:, C.index(c)] = v
    return X


def export(name, half='5', oa='0.001', orel='1e-6', tag=''):
    S = inputs()[name[0]]; X = moments(S, name[2:]); b, o = f'{W}/{name}{tag}.in', f'{W}/{name}{tag}.strips'
    if os.path.exists(o): return
    with open(b, 'wb') as f:
        np.int32(len(S['ids'])).tofile(f)
        for i in range(len(S['ids'])): q = X[S['off'][i]:S['off'][i + 1]]; np.array([len(q), *S['base'][i]], np.int32).tofile(f); q.astype('<f8').tofile(f)
    r = subprocess.run([EXE, R + 'k2a_central33_v2/kernel', KID, b, o + '.part', half, oa, orel], capture_output=True, text=True); os.remove(b)
    if r.returncode: raise SystemExit(name + r.stderr)
    os.rename(o + '.part', o); print(name + tag, r.stdout.strip())


def read(name):
    raw = np.fromfile(f'{W}/{name}.strips', np.int32); fl = raw.view(np.float32); i = 0; ok, ev, pl, idx = [], [], [], []; n = 0
    while i < len(raw):
        u, st, a, b = raw[i:i + 4]; ok.append(u); i += 4
        if a + b: ev.append(np.full(a + b, n)); pl.append(np.repeat([0, 1], [a, b])); idx.append(i + 11 * np.arange(a + b)); i += 11 * (a + b)
        n += 1
    idx = np.concatenate(idx); z = fl[idx[:, None] + np.arange(1, 11)]; return dict(ok=np.array(ok) == 1, ev=np.concatenate(ev), pl=np.concatenate(pl), lab=raw[idx], ion=z[:, :4].astype(float), el=z[:, 4:8].astype(float), vmm=z[:, 8].astype(float), tpk=z[:, 9], n=n)


def anode(k, S):
    Qion = np.add.reduceat(S['X'][:, 3], S['off'][:-1])
    if k == 'b': return Qion, None
    c = []
    for i in S['ids']:
        r = next(csv.DictReader(open(AR + i + '/microscopic_crossing.csv'))); c.append([float(r['collected_avalanche_electrons']), float(r['ion_births']), float(r['heed_primaries']), float(r['zero_seeds'])])
    return Qion, np.array(c)


def geom(S):
    t = S['truth']; dv = t[:, 3] - t[:, 2]; fr = -t[:, 2] / dv; u0, w0 = t[:, 0] + fr * (t[:, 1] - t[:, 0]), t[:, 4] + fr * (t[:, 5] - t[:, 4]); gu, gw = (t[:, 1] - t[:, 0]) / dv, (t[:, 5] - t[:, 4]) / dv
    return dict(u=u0, w=w0, gu=gu, gw=gw, full=(np.abs(t[:, 2]) > 2.9) & (np.abs(t[:, 3]) > 2.9), hU=(gw - .1 * gu) / 1.7, hV=(gw + .1 * gu) / 1.7, tU=(w0 - .1 * u0) / 1.7, tV=(w0 + .1 * u0) / 1.7)


def parents(S, pdg, sta):
    """Conservative muon blocks. A crossing joins the previous one of the same charge (at most 40 rows and 13 muon crossings back) if the station does not decrease,
    the slopes agree within 6 deg (u) and 60 deg (w, magnetic field) and the momentum change is < 0.5 p + 4 GeV. Tuned on the first 1290 crossings with known tracks: 95 % of true pairs kept, some different muons merged."""
    n = len(S['ids']); num = np.array([int(i.split('_')[1]) for i in S['ids']]); t = S['truth']; dv = t[:, 3] - t[:, 2]; gu = np.degrees(np.arctan((t[:, 1] - t[:, 0]) / dv)); gw = np.degrees(np.arctan((t[:, 5] - t[:, 4]) / dv)); p = t[:, 6]; par = np.arange(n)
    for i in range(n):
        for j in range(i - 1, max(-1, i - 13), -1):
            if num[i] - num[j] > 40: break
            if pdg[i] == pdg[j] and sta[j] <= sta[i] and abs(gu[i] - gu[j]) < 6 and abs(gw[i] - gw[j]) < 60 and abs(p[i] - p[j]) < .5 * max(p[j], 1) + 4: par[i] = par[j]; break
    return par


def s68(x): return .5 * np.subtract(*np.percentile(x, [84.135, 15.865])) if len(x) > 5 else np.nan


def scan(name, out):
    S = inputs()[name[0]]; s = read(name); g = geom(S); ne = s['n']; Qion, c = anode(name[0], S); QA = Qion if c is None else c[:, 0] * EC; z = np.load(f'{W}/{name[0]}_parent.npy') if name[0] == 'b' else np.arange(ne); _, mu = np.unique(z, return_inverse=True)
    sel = s['ok'] & g['full'] & (np.abs(g['gw']) < 1); nsel = sel.sum(); rng = np.random.default_rng(20261229); nm = mu.max() + 1; BW = rng.multinomial(nm, np.ones(nm) / nm, 200).astype(np.float32); half = rng.permutation(nm)[mu] % 2 == 0
    print(f'{name}: {ne} jobs, usable {s["ok"].sum()}, full gap and |theta_w| < 45 deg {nsel}, muons {len(np.unique(mu[sel]))}, zero anode charge {(QA[sel] <= 0).sum()}', flush=True); keepev = {}
    def boot(num, den):                                                   # ratio of sums, resampled by muon
        A = np.bincount(mu[sel], num, nm); B = np.bincount(mu[sel], den, nm); return np.std((BW @ A) / np.maximum(BW @ B, 1e-9))
    def bsd(x, m):
        x = np.where(m, x, 0.); a, b, d = (np.bincount(mu, y, nm) for y in (m * 1., x, x * x)); a, b, d = BW @ a, BW @ b, BW @ d; return np.std(np.sqrt(np.maximum(d / a - (b / a) ** 2, 0)))
    PL = []
    for k in (0, 1):
        m = s['pl'] == k; PL.append(dense(s['ev'][m], s['lab'][m], np.c_[s['ion'][m] + s['el'][m], s['vmm'][m]], ne))
    print('  strips inserted inside gaps', [x[3] for x in PL], 'negative 200 ns strip integrals', [round(float((x[2][:, 2] < 0).mean()), 4) for x in PL], 'their charge / positive charge', [round(float(-x[2][:, 2][x[2][:, 2] < 0].sum() / x[2][:, 2][x[2][:, 2] > 0].sum()), 5) for x in PL])
    QT = QA; QM = np.full(ne, np.median(QA[sel])); print('  Q_A fC: median %.1f mean %.1f, 5-95 %% %.1f-%.1f' % (np.median(QA[sel]), QA[sel].mean(), *np.percentile(QA[sel], [5, 95])))
    for T in (WIN if name.endswith('base') else ['200']):
        wi = {'50': 0, '100': 1, '200': 2, '500': 3, 'vmm200': 4}[T.replace('fixed', '')]; QC = QM if 'fixed' in T else QT      # 'fixed': one threshold in fC for all events, p % of the median anode charge
        raw = [cluster(E, L, q[:, wi], np.ones(len(E), bool), ne) for E, L, q, _ in PL]; pos = [np.bincount(E, np.maximum(q[:, wi], 0), ne) for E, L, q, _ in PL]; tot = [np.bincount(E, q[:, wi], ne) for E, L, q, _ in PL]
        cen = [np.bincount(E, q[:, wi] * L, ne) / np.where(tot[j] != 0, tot[j], 1) for j, (E, L, q, _) in enumerate(PL)]
        fit = lambda r, x, m: (r[m] * x[m]).sum() / (x[m] ** 2).sum()
        cal = [fit(cen[0] - g['tU'], g['hU'], sel), fit(cen[1] - g['tV'], g['hV'], sel)]                                             # parallax slope from the unthresholded centroid, then fixed
        def reco(a, b, cU, cV): rU, rV = a - g['tU'] - cU * g['hU'], b - g['tV'] - cV * g['hV']; return 8.5e3 * (rV - rU), .85e3 * (rU + rV)
        res = {}
        for p in ['none'] + P:
            r = raw if p == 'none' else [cluster(E, L, q[:, wi], (QA[E] > 0) & (100 * q[:, wi] > p * QC[E]), ne) for E, L, q, _ in PL]
            res[p] = r
        ref = 2.; common = sel & (res[ref][0]['size'] > 0) & (res[ref][1]['size'] > 0)
        for p in ['none'] + P:
            r = res[p]; hit = [x['size'] > 0 for x in r] if p != 'none' else [sel | True] * 2; both = hit[0] & hit[1]; a, b = (cen if p == 'none' else [x['pos'] for x in r]); du, dw = reco(a, b, *cal); ok = sel & both & np.isfinite(du)
            own = [np.zeros(ne), np.zeros(ne)]
            for m in (half, ~half):
                for j, (q, tr, h) in enumerate(((a, g['tU'], g['hU']), (b, g['tV'], g['hV']))): t = ok & ~m; own[j][m] = fit(q - tr, h, t) if t.sum() > 20 else np.nan
            du2, dw2 = reco(a, b, *own); cm = ok & common
            row = dict(sample=name, window_ns=T, threshold_pct=p, threshold_fC_median=np.nan if p == 'none' else p / 100 * np.median(QA[sel]), n_crossings=nsel, n_U=(hit[0] & sel).sum(), n_V=(hit[1] & sel).sum(), n_both=(both & sel).sum(), n_any=((hit[0] | hit[1]) & sel).sum(), eff_both_err=boot(both[sel] * 1., np.ones(nsel)),
                       bias_u_um=du[ok].mean() if ok.any() else np.nan, sd_u_um=du[ok].std() if ok.any() else np.nan, sd_u_err=bsd(du, ok) if ok.sum() > 50 else np.nan, s68_u_um=s68(du[ok]), bias_w_um=dw[ok].mean() if ok.any() else np.nan, sd_w_um=dw[ok].std() if ok.any() else np.nan, s68_w_um=s68(dw[ok]), sd_u_recal_um=np.nanstd(du2[ok]) if ok.any() else np.nan, sd_w_recal_um=np.nanstd(dw2[ok]) if ok.any() else np.nan,
                       n_common=cm.sum() if p == 'none' or p <= ref else 0, sd_u_common_um=du[cm].std() if p == 'none' or p <= ref else np.nan, sd_w_common_um=dw[cm].std() if p == 'none' or p <= ref else np.nan, s68_u_common_um=s68(du[cm]) if p == 'none' or p <= ref else np.nan, s68_w_common_um=s68(dw[cm]) if p == 'none' or p <= ref else np.nan, veff_U_um=1000 * np.nanmean(own[0]) if p != 'none' else 1000 * cal[0], veff_V_um=1000 * np.nanmean(own[1]) if p != 'none' else 1000 * cal[1])
            for j, k in enumerate('UV'):
                x = r[j]; h = hit[j] & sel; n = x['size'] if p != 'none' else x['nstrip']; q = np.where(QA > 0, QA, np.nan)
                row.update({f'{k}_size_all': n[sel].mean(), f'{k}_size_all_err': boot(n[sel] * 1., np.ones(nsel)), f'{k}_size_hit': n[h].mean() if h.any() else np.nan, f'{k}_size_hit_err': boot(n[sel] * h[sel] * 1., h[sel] * 1.), f'{k}_strips_all': x['nstrip'][sel].mean(), **{f'{k}_P{i}': (n[sel] == i).mean() for i in range(5)}, f'{k}_P5plus': (n[sel] >= 5).mean(), f'{k}_ncl0': (x['ncl'][sel] == 0).mean(), f'{k}_ncl1': (x['ncl'][sel] == 1).mean(), f'{k}_ncl2plus': (x['ncl'][sel] > 1).mean(), f'{k}_split_of_hit': (x['ncl'][h] > 1).mean() if h.any() else np.nan,
                            f'{k}_lead_over_QA_pct': 100 * np.nanmean(x['lead'][h] / q[h]) if h.any() else np.nan, f'{k}_cluster_over_QA_pct': 100 * np.nanmean(x['Q'][h] / q[h]) if h.any() else np.nan, f'{k}_cluster_over_QA_ratio_of_sums_pct': 100 * x['Q'][sel].sum() / QA[sel].sum(), f'{k}_kept_of_plane_mean_pct': 100 * np.mean(x['Q'][h] / pos[j][h]) if h.any() else np.nan, f'{k}_kept_of_plane_ratio_of_sums_pct': 100 * x['Q'][sel].sum() / pos[j][sel].sum(), f'{k}_cluster_fC_mean': x['Q'][h].mean() if h.any() else np.nan, f'{k}_cluster_fC_median': np.median(x['Q'][h]) if h.any() else np.nan, f'{k}_second_over_lead_size2plus': np.mean((x['second'] / np.where(x['lead'] > 0, x['lead'], 1))[h & (n > 1)]) if (h & (n > 1)).any() else np.nan})
            out.writerow({k: (f'{v:.6g}' if isinstance(v, (float, np.floating)) else v) for k, v in row.items()}) if out.fieldnames else (setattr(out, 'fieldnames', list(row)), out.writeheader(), out.writerow({k: (f'{v:.6g}' if isinstance(v, (float, np.floating)) else v) for k, v in row.items()}))
            if T == '200': keepev[p] = (r, du, dw)
        for lo in (0, 5, 10, 20, 30):                                                                                          # angle dependence at selected thresholds
            hi = {0: 5, 5: 10, 10: 20, 20: 30, 30: 45}[lo]; th = np.degrees(np.arctan(np.abs(g['gw']))); m = sel & (th >= lo) & (th < hi)
            if T in ('200', 'vmm200') and name.endswith('base'): print(f'  {T} |theta_w| {lo}-{hi} n {m.sum()}: ' + '; '.join('%s%%: size U %.2f V %.2f both %.4f sd_u %.0f sd_w %.0f' % (p, res[p][0]['size'][m & (res[p][0]['size'] > 0)].mean(), res[p][1]['size'][m & (res[p][1]['size'] > 0)].mean(), ((res[p][0]['size'] > 0) & (res[p][1]['size'] > 0))[m].mean(), *(np.nanstd(q[m & (res[p][0]['size'] > 0) & (res[p][1]['size'] > 0)]) for q in reco(res[p][0]['pos'], res[p][1]['pos'], *cal))) for p in (.5, 1, 2, 3)), flush=True)
    r200 = {p: v for p, v in keepev.items() if p in ('none', .5, 1, 2, 3, 5)}
    np.savez_compressed(f'{W}/{name}_events.npz', sel=sel, muon=mu, QA_fC=QA, Qion_fC=Qion, theta_w=np.degrees(np.arctan(g['gw'])), **{f'{q}_{k}_{p}': r200[p][0][j][q] for p in r200 for j, k in enumerate('UV') for q in ('size', 'ncl', 'Q', 'lead')}, **{f'du_{p}': r200[p][1] for p in r200}, **{f'dw_{p}': r200[p][2] for p in r200})


if __name__ == '__main__':
    if STAGE == 'export': export(ARG[0], *ARG[1:4], tag='_' + '_'.join(ARG[1:4]) if ARG[1:] else '')
    elif STAGE == 'check':
        selftest(); I = inputs(); Z = np.load(W0 + '/results.npz')
        for n in ('a_base', 'b_base'):
            s = read(n); arc = Z[n][:, 2:].reshape(-1, 3, 2, 6); ok = s['ok']; print(n, 'same acceptance', np.array_equal(ok, Z[n][:, 0] == 1))
            for a, w in ((0, 1), (1, 2), (2, 3)):
                for k in (0, 1):
                    m = s['pl'] == k; qi = np.bincount(s['ev'][m], s['ion'][m, w], s['n']); qe = np.bincount(s['ev'][m], s['el'][m, w], s['n']); ce = np.bincount(s['ev'][m], (s['ion'] + s['el'])[m, w] * s['lab'][m], s['n']) / np.where(ok, qi + qe, 1); x = arc[:, a, k]
                    print('  %s ns plane %s: max rel. diff ion %.1e electron %.1e, centroid %.1e strips' % (WIN[w], 'UV'[k], np.nanmax(np.abs(qi / x[:, 0] - 1)[ok]), np.nanmax(np.abs(qe / x[:, 1] - 1)[ok]), np.nanmax(np.abs(ce - x[:, 2])[ok])))
        Q, c = anode('a', I['a']); print('977: collected / ion births mean %.5f, min %.5f, max %.5f; ion births x e / sum N_fC mean %.6f, range %.6f-%.6f; zero-ion primaries %.3f' % ((c[:, 0] / c[:, 1]).mean(), (c[:, 0] / c[:, 1]).min(), (c[:, 0] / c[:, 1]).max(), (c[:, 1] * EC / Q).mean(), (c[:, 1] * EC / Q).min(), (c[:, 1] * EC / Q).max(), c[:, 3].sum() / c[:, 2].sum()))
        for f in sorted(os.listdir(W)):
            if f.startswith('a_base_') and f.endswith('.strips'):
                s0, s1 = read('a_base'), read(f[:-7]); d0 = {}; g = [dict(zip(zip(s['ev'], s['pl'], s['lab']), (s['ion'] + s['el'])[:, 2])) for s in (s0, s1)]; QA = c[:, 0] * EC; dif = [100 * abs(g[1].get(k, 0) - g[0].get(k, 0)) / QA[k[0]] for k in set(g[0]) | set(g[1]) if s0['ok'][k[0]]]; ext = [100 * v / QA[k[0]] for k, v in g[1].items() if k not in g[0]]
                print(f, 'strips', len(g[0]), len(g[1]), 'largest change of one strip %.2e %% of Q_A' % max(dif), 'extra strips: largest %.4f %%, smallest %.4f %% of Q_A' % ((max(ext), min(ext)) if ext else (0, 0)), 'acceptance same', np.array_equal(s0['ok'], s1['ok']))
    elif STAGE == 'parents':
        S = inputs()['b']; N = R + 'strip_incidence_v2/native/extract/'; e = [json.load(open(N + i + '.event.json')) for i in S['ids']]; pdg = np.array([x['pdg'] for x in e]); sta = np.array([x['station'] for x in e]); par = parents(S, pdg, sta); np.save(W + '/b_parent.npy', par); np.save(W + '/b_station.npy', sta); n = np.unique(par, return_counts=True)[1]; print('native crossings', len(par), 'reconstructed muons', len(n), 'crossings per muon', np.bincount(n))
        if ARG:
            m = dict(tuple(map(int, l.split(','))) for l in open(ARG[0]) if l.strip()); k = [(j, m[int(i.split('_')[1])]) for j, i in enumerate(S['ids']) if int(i.split('_')[1]) in m]; a = par[[x[0] for x in k]]; b = np.array([x[1] for x in k]); same = lambda x: x[:, None] == x[None]; A, B = same(a), same(b); np.fill_diagonal(A, 0); np.fill_diagonal(B, 0); print('check on', len(k), 'crossings with known track: pairs of the same muon found %d of %d, wrong pairs %d' % ((A & B).sum() // 2, B.sum() // 2, (A & ~B).sum() // 2))
    elif STAGE == 'table':                                                                                                 # compact per-event table
        z = dict(np.load(f'{W}/{ARG[0]}_events.npz')); S = inputs()[ARG[0][0]]; o = open(f'{W}/{ARG[0]}_events.csv', 'w'); ps = ['0.5', '1', '2', '3', '5']
        o.write('id,muon_block,Q_A_fC,theta_w_deg,' + ','.join(f'nU_{p},nV_{p},QU_{p},QV_{p}' for p in ps) + ',du_um_none,dw_um_none,du_um_1,dw_um_1,du_um_3,dw_um_3\n')
        for i in np.flatnonzero(z['sel']): o.write(f"{S['ids'][i]},{z['muon'][i]},{z['QA_fC'][i]:.2f},{z['theta_w'][i]:.2f}," + ','.join(f"{z[f'size_U_{p}'][i]},{z[f'size_V_{p}'][i]},{z[f'Q_U_{p}'][i]:.3g},{z[f'Q_V_{p}'][i]:.3g}" for p in ps) + ',' + ','.join(f"{z[f'{c}_{p}'][i]:.0f}" for p in ('none', '1', '3') for c in ('du', 'dw')) + '\n')
        o.close(); print('WROTE', o.name)
    elif STAGE == 'scan':
        f = open(W + '/threshold_scan_' + '_'.join(ARG) + '.csv', 'w', newline=''); o = csv.DictWriter(f, None)
        for n in ARG: scan(n, o)
        f.close(); print('WROTE', f.name)
