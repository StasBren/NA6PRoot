#!/usr/bin/env python3
"""Paired angular replay on archived avalanches (read-only inputs). usage: run_replay.py DATA_DIR WORK_DIR REPLAY_BINARY
Stages (each short, results cached in WORK_DIR): raw -> load -> scen A B ... -> pack. usage: ... BINARY STAGE [scenario names]"""
import csv, json, os, pickle, subprocess, sys
import numpy as np
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from scenarios import uniform, broaden, gaussian_core, extra_sd, csd, D2R
D, W, EXE, STAGE = sys.argv[1:5]; R = D + '/primary_lut_2100_runs/'; KID = '44ffdfa79e026c9b737b27d036e9374ad05af82b1d3fd4d8553aaba8a4087a97'
AR = D + '/cathode-overnight-2100/test_runs/mwpc_stage_c/overnight_2100_weighted_k256_v1/'
C = ['primary', 'wire', 't_ns', 'N_fC', 'r_eff_um', 'D_U_mm', 'D_V_mm', 'C1', 'S1', 'C2', 'S2', 'A']; E = ('u_in_mm', 'u_out_mm', 'v_in_mm', 'v_out_mm', 'w_in_mm', 'w_out_mm')
os.makedirs(W, exist_ok=True)


def load(ids, mom, ev):
    cl, tr, off = [], [], [0]; bu = []; rows = []; frames = []
    for i in ids:
        L = open(mom % i).read().split('\n'); h = L[0].split(','); a = np.array([l.split(',') for l in L[1:] if l], float)
        cl.append(a[:, [h.index(c) for c in C]]); rows.append(a[:, h.index('rows')]); bu.append((int(a[0, h.index('base_U')]), int(a[0, h.index('base_V')]))); off.append(off[-1] + len(a))
        e = json.load(open(ev % i)); f = json.load(open((ev % i).replace('.event.', '.frame.'))); tr.append([e.get(k, np.nan) for k in E] + [e.get('momentum_GeV', np.nan)]); frames.append(f)
    return dict(ids=ids, X=np.concatenate(cl), rows=np.concatenate(rows), off=np.array(off), base=np.array(bu), truth=np.array(tr, float), frames=frames)


def run(S, X, name):
    b, o = f'{W}/{name}.in', f'{W}/{name}.out'
    if os.path.exists(o): return np.fromfile(o).reshape(len(S['ids']), 38)
    with open(b, 'wb') as f:
        np.int32(len(S['ids'])).tofile(f)
        for i in range(len(S['ids'])):
            q = X[S['off'][i]:S['off'][i + 1]]; np.array([len(q), *S['base'][i]], np.int32).tofile(f); q.astype('<f8').tofile(f)
    r = subprocess.run([EXE, R + 'k2a_central33_v2/kernel', KID, b, o], capture_output=True, text=True); os.remove(b)
    if r.returncode: raise SystemExit(name + r.stderr)
    return np.fromfile(o).reshape(len(S['ids']), 38)


def cols(X): return {c: X[:, C.index(c)] for c in ('C1', 'S1', 'C2', 'S2', 'A')}


def put(X, m):
    Y = X.copy()
    for c, v in m.items(): Y[:, C.index(c)] = v
    return Y


def archived(path, ids):
    a = {r['id']: r for r in csv.DictReader(open(path))}; out = np.full((len(ids), 3, 2, 2), np.nan)
    for n, i in enumerate(ids):
        r = a[i]
        if r['k2a_usable'] == 'true': out[n] = [[[float(r[f'{p}_{k}_fC_t{t}']) for k in ('ion', 'electron')] for p in 'UV'] for t in (100, 200, 500)]
    return out


def closure(name, S, o, arc):
    q = o[:, 2:].reshape(-1, 3, 2, 6)[..., :2]; ok = o[:, 0] == 1; same = ok == np.isfinite(arc[:, 0, 0, 0]); d = np.abs(q - arc) / np.maximum(np.abs(arc), 1e-12); print(f'CLOSURE {name}: {len(o)} events, usable {ok.sum()}, same acceptance {same.all()}, largest relative charge difference {np.nanmax(d[ok]):.2e}', flush=True)



A7 = [r['id'] for r in csv.DictReader(open(R + 'pi_c33_977_v1/jobs.csv'))]; NS = R + 'strip_incidence_v2/native/'; NI = [r['id'] for r in csv.DictReader(open(NS + 'k2a_jobs.csv'))]; z = np.linspace(-5, 5, 201); gw = np.exp(-z ** 2 / 2); gw /= gw.sum()


def one(i):
    """Angular moments of one muon's clouds from the raw births, and A after exact Gaussian broadening."""
    b = np.loadtxt(AR + i + '/microscopic_ion_birth_sample.csv', delimiter=',', skiprows=1, usecols=(2, 3, 4, 8), ndmin=2); L = open(R + f'extract_20261129T205739Z/events/{i}.moments.csv').read().split('\n'); h = L[0].split(','); a = np.array([l.split(',') for l in L[1:] if l], float)
    k = np.rint(b[:, 1] / 3.); th = np.arctan2(b[:, 2], b[:, 1] - 3 * k); out = []
    for x in a:
        g = (b[:, 0] == x[0]) & (k == x[1])
        if not g.any(): out.append([np.nan] * 7); continue
        t, q = th[g], b[g, 3] / b[g, 3].sum(); s0 = csd(x[h.index('C1')], x[h.index('S1')]); A = [q @ (np.sign(np.sin(t[:, None] + np.sqrt(max(0, T ** 2 - s0 ** 2)) * D2R * z)) @ gw) for T in (20, 35)]
        out.append([q @ np.cos(t), q @ np.sin(t), q @ np.cos(2 * t), q @ np.sin(2 * t), q @ np.sign(np.sin(t)), *A])
    return len(b), np.array(out)


def births(S):
    q = S['X'][:, 3]; n = np.repeat(np.arange(len(S['ids'])), np.diff(S['off'])); return np.bincount(n, q * S['X'][:, 11]) / np.bincount(n, q), np.bincount(n, q)


if __name__ == '__main__':
    if STAGE == 'raw':
        with ProcessPoolExecutor(4) as P: o = list(P.map(one, A7, chunksize=8))
        np.savez(W + '/raw.npz', n=sum(x[0] for x in o), m=np.concatenate([x[1] for x in o])); print('RAW', sum(x[0] for x in o)); sys.exit()
    if STAGE == 'load':
        a = load(A7, R + 'extract_20261129T205739Z/events/%s.moments.csv', R + 'extract_20261129T205739Z/events/%s.event.json'); b = load(NI, NS + 'moments/%s.moments.csv', NS + 'extract/%s.event.json'); pickle.dump((a, b), open(W + '/in.pkl', 'wb'), 4); print('LOADED', len(a['X']), len(b['X'])); sys.exit()
    a, b = pickle.load(open(W + '/in.pkl', 'rb')); m, mb = cols(a['X']), cols(b['X']); G = {'a': (a, m), 'b': (b, mb)}
    def moments(k):
        S, M = G[k[0]]; n = k[2:]
        if n == 'base': return M
        if n == 'core14': return gaussian_core(M, 14.)
        if n[0] == 'u': return uniform(M, int(n[1:]) / 100)
        x = broaden(M, int(n[1:3]))
        if n.endswith('exact'): A = np.load(W + '/raw.npz')['m'][:, 5 if n[1:3] == '20' else 6]; x['A'] = np.where(np.isfinite(A), A, x['A'])
        return x
    if STAGE == 'scen':
        def go(k):
            S = G[k[0]][0]; run(S, put(S['X'], moments(k)), k); return k
        with ThreadPoolExecutor(3) as P: print('DONE', list(P.map(go, sys.argv[5:]))); sys.exit()
    s = csd(m['C1'], m['S1']); sel = a['rows'] >= 256; print('977 SET', len(A7), 'clouds', len(s), 'with 256 births', sel.sum(), 'median SD %.3f, 5-95%% %.2f-%.2f, > 20 deg %d, > 35 deg %d' % (np.median(s[sel]), *np.percentile(s[sel], [5, 95]), (s[sel] > 20).sum(), (s[sel] > 35).sum()))
    w = np.load(W + '/raw.npz'); f = np.isfinite(w['m'][:, 0]); print('RAW BIRTHS', int(w['n']), 'clouds matched', f.sum(), 'of', len(f), 'largest |raw - archived|', {c: float('%.1e' % np.abs(w['m'][f, j] - m[c][f]).max()) for j, c in enumerate(('C1', 'S1', 'C2', 'S2', 'A'))}, 'A approx - exact rms', [float('%.2g' % np.sqrt(np.mean((broaden(m, T)['A'][f] - w['m'][f, 5 + j]) ** 2))) for j, T in enumerate((20, 35))])
    sb = csd(mb['C1'], mb['S1']); print('NATIVE', len(NI), 'clouds', len(sb), 'median SD (256 births) %.3f, > 20 deg %d, > 35 deg %d' % (np.median(sb[b['rows'] >= 256]), (sb > 20).sum(), (sb > 35).sum()))
    for k in ('a_b20', 'a_b35', 'b_b20', 'b_b35'): x = moments(k); c0 = csd(G[k[0]][1]['C1'], G[k[0]][1]['S1']); print('ACHIEVED', k, 'median SD %.2f' % np.median(csd(x['C1'], x['S1'])), 'unchanged', (c0 >= float(k[3:])).sum(), 'of', len(c0))
    res = {f[:-4]: np.fromfile(W + '/' + f).reshape(-1, 38) for f in sorted(os.listdir(W)) if f.endswith('.out')}; print('SCENARIOS', list(res))
    closure('977', a, res['a_base'], archived(R + 'pi_c33_977_v1/run/events.csv', A7)); closure('native', b, res['b_base'], archived(NS + 'run/events.csv', NI))
    np.savez_compressed(W + '/results.npz', a_truth=a['truth'], b_truth=b['truth'], a_ids=A7, b_ids=NI, a_A=births(a)[0], a_Q=births(a)[1], b_A=births(b)[0], b_Q=births(b)[1], **res); print('SAVED', os.path.getsize(W + '/results.npz') // 1000000, 'MB')
