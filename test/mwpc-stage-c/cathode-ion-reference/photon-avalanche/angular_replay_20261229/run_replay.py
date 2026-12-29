#!/usr/bin/env python3
"""Paired angular replay on archived avalanches (read-only inputs). usage: run_replay.py DATA_DIR WORK_DIR REPLAY_BINARY
Stages: load -> check raw births -> baseline closure against the archived response -> scenarios. Results in WORK_DIR/*.npz"""
import csv, json, os, subprocess, sys, glob
import numpy as np
from concurrent.futures import ThreadPoolExecutor
from scenarios import uniform, broaden, gaussian_core, extra_sd, csd, D2R
D, W, EXE = sys.argv[1:4]; R = D + '/primary_lut_2100_runs/'; KID = '44ffdfa79e026c9b737b27d036e9374ad05af82b1d3fd4d8553aaba8a4087a97'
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
    if os.path.exists(o): os.remove(o)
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


A7 = [r['id'] for r in csv.DictReader(open(R + 'pi_c33_977_v1/jobs.csv'))]; a = load(A7, R + 'extract_20261129T205739Z/events/%s.moments.csv', R + 'extract_20261129T205739Z/events/%s.event.json')
m = cols(a['X']); s = csd(m['C1'], m['S1']); sel = a['rows'] >= 256; print('977 SET', len(A7), 'clouds', len(s), 'with 256 births', sel.sum(), 'median SD %.3f, 5-95%% %.2f-%.2f, > 20 deg %d, > 35 deg %d' % (np.median(s[sel]), *np.percentile(s[sel], [5, 95]), (s[sel] > 20).sum(), (s[sel] > 35).sum()), flush=True)
base = run(a, a['X'], 'a_base'); closure('977', a, base, archived(R + 'pi_c33_977_v1/run/events.csv', A7))
# raw births: exact recomputation of the angular moments and exact A after broadening
mm = {k: np.full(len(s), np.nan) for k in ('C1', 'S1', 'C2', 'S2', 'A', 'A20', 'A35')}; z = np.linspace(-5, 5, 201); gw = np.exp(-z ** 2 / 2); gw /= gw.sum(); ex = {t: extra_sd(m, t) * D2R for t in (20, 35)}; nr = 0
for n, i in enumerate(A7):
    L = open(AR + i + '/microscopic_ion_birth_sample.csv').read().split('\n'); h = L[0].split(','); ix = [h.index(c) for c in ('primary_index', 'u_mm', 'v_mm', 'reservoir_weight')]; b = np.array([[l.split(',')[j] for j in ix] for l in L[1:] if l], float); nr += len(b)
    k = np.rint(b[:, 1] / 3.); th = np.arctan2(b[:, 2], b[:, 1] - 3 * k)
    for j in range(a['off'][n], a['off'][n + 1]):
        p, w = a['X'][j, 0], a['X'][j, 1]; g = (b[:, 0] == p) & (k == w); t, q = th[g], b[g, 3]
        if not g.any(): continue
        q = q / q.sum(); mm['C1'][j], mm['S1'][j], mm['C2'][j], mm['S2'][j], mm['A'][j] = q @ np.cos(t), q @ np.sin(t), q @ np.cos(2 * t), q @ np.sin(2 * t), q @ np.sign(np.sin(t))
        for T in (20, 35): mm[f'A{T}'][j] = q @ (np.sign(np.sin(t[:, None] + ex[T][j] * z)) @ gw)
f = np.isfinite(mm['C1']); print(f'RAW BIRTHS {nr}; clouds matched {f.sum()} of {len(f)}; largest |raw - archived| moment', {k: float('%.1e' % np.abs(mm[k][f] - m[k][f]).max()) for k in ('C1', 'S1', 'C2', 'S2', 'A')}, flush=True)
NS = R + 'strip_incidence_v2/native/'; NI = [r['id'] for r in csv.DictReader(open(NS + 'k2a_jobs.csv'))]; b = load(NI, NS + 'moments/%s.moments.csv', NS + 'extract/%s.event.json'); mb = cols(b['X']); sb = csd(mb['C1'], mb['S1']); print('NATIVE', len(NI), 'clouds', len(sb), 'median SD %.3f, > 20 deg %d, > 35 deg %d' % (np.median(sb[b['rows'] >= 256]), (sb > 20).sum(), (sb > 35).sum()), flush=True)
jobs = {}
for tag, S, M in (('a', a, m), ('b', b, mb)):
    jobs |= {f'{tag}_core14': (S, gaussian_core(M, 14.)), **{f'{tag}_u{int(q * 100):02d}': (S, uniform(M, q)) for q in (.05, .1, .2, .3)}, **{f'{tag}_b{t}': (S, broaden(M, t)) for t in (20, 35)}}
jobs['b_base'] = (b, mb)
for T in (20, 35): x = broaden(m, T); x['A'] = np.where(np.isfinite(mm[f'A{T}']), mm[f'A{T}'], x['A']); jobs[f'a_b{T}exact'] = (a, x)
for k in ('a_b20', 'a_b35', 'b_b20', 'b_b35'): S, x = jobs[k]; c = csd(x['C1'], x['S1']); print('ACHIEVED', k, 'median SD %.2f' % np.median(c), 'clouds left unchanged %d of %d' % ((csd(*(cols(S['X'])[q] for q in ('C1', 'S1'))) >= float(k[3:])).sum(), len(c)))
with ThreadPoolExecutor(3) as P: res = dict(zip(jobs, P.map(lambda k: run(jobs[k][0], put(jobs[k][0]['X'], jobs[k][1]), k), jobs)))
closure('native', b, res['b_base'], archived(NS + 'run/events.csv', NI)); res['a_base'] = base
def births(S):                                  # birth-charge up/down asymmetry per crossing
    q = S['X'][:, 3]; n = np.repeat(np.arange(len(S['ids'])), np.diff(S['off'])); return np.bincount(n, q * S['X'][:, 11]) / np.bincount(n, q), np.bincount(n, q)
np.savez_compressed(W + '/results.npz', a_truth=a['truth'], b_truth=b['truth'], a_ids=A7, b_ids=NI, a_A=births(a)[0], a_Q=births(a)[1], b_A=births(b)[0], b_Q=births(b)[1], **res)
print('SAVED', W + '/results.npz', os.path.getsize(W + '/results.npz') // 1000000, 'MB', flush=True)
