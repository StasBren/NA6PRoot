"""Prototype 3 events: Heed tracks -> microscopic electron arrivals -> analytic strip response with VMM3a shaping -> peak charge of every channel (fC per unit gain scale).
usage: p3_mc.py HEED OUT NEVENT SEED [key=value ...]  keys: resp (response file), sg (sd of ln gain from track to track), pitch (mm), ntr (fixed number of tracks), dip (0.8 = 20 % of the ions spread evenly around the wire)
The gain scale, pedestal, thresholds and dead channels are applied later, so one file serves all electronics settings."""
import sys, time, numpy as np
from scipy.spatial import cKDTree
heed, out, nev, seed = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]); OPT = dict(a.split('=') for a in sys.argv[5:]); PITCH = float(OPT.get('pitch', 2.4)); SG = float(OPT.get('sg', 0))
rng = np.random.default_rng(seed); t0 = time.time(); EC = 1.602176634e-4
L = np.array([list(map(float, l.split())) for f in ('d1.tmp', 'd2.tmp') for l in open(f).read().split('\n')[:-1] if len(l.split()) == 8]); L = L[np.isfinite(L).all(1)]; Lm = L.copy(); Lm[:, [0, 2, 3]] *= -1; L = np.r_[L, Lm]; tree = cKDTree(L[:, :2]); arrived = L[:, 7] == -5
print('drift library', len(L), 'arrive', arrived.mean().round(3), 'mean time %.1f ns' % L[arrived, 6].mean())
z = np.load(OPT.get('resp', 'resp_1900.npz')); A = z['A'] * np.array([1., float(OPT.get('dip', 1)), float(OPT.get('dip', 1))])[:, None, None]; wg = z['w']; tout = z['tout']; T = np.arange(8, 60); nT = len(T); dw = wg[1] - wg[0]
n = np.load('/home/claude/w/replay/run/native.npz', allow_pickle=True); xi = n['clouds'][:, 6]; xi = xi / xi.mean(); print('avalanche size spread (sd/mean) of non-empty native clouds %.2f' % xi.std())
H = np.loadtxt(heed); tr = H[:, 0].astype(int); start = np.searchsorted(tr, np.arange(tr.max() + 2)); nt = tr.max() + 1
G1 = 49700. / (arrived.mean() * (.75 * (2 / 3) + 1 / 3)) * EC          # fC of an avalanche of mean size on the 2 mm side so that the average over all primaries is 49,700 ions (Garfield++ Stage A, 1900 V, 760 Torr)
Ntr = np.full(nev, int(OPT['ntr'])) if 'ntr' in OPT else rng.integers(1, 31, nev); Q = np.zeros((nev, 2, 257), np.float32); nearest = np.full((nev, 30, 3), np.nan, np.float32); QA = np.zeros((nev, 30), np.float32); lib = np.zeros((nev, 30), np.float32)
for i in range(nev):
    buf = np.zeros(2 * 257 * nT)
    for j in range(Ntr[i]):
        k = rng.integers(nt); e = H[start[k]:start[k + 1]]
        if len(e) == 0: continue
        u = rng.uniform(0, 508.); XX = rng.uniform(-12, 269); u1 = u + 10 * e[:, 1]; m0 = np.rint(u1 / 4.); x0 = (u1 - 4 * m0) / 10.; q = tree.query(np.c_[x0, e[:, 2]], 3)[1][np.arange(len(e)), rng.integers(0, 3, len(e))]; ok = arrived[q]; q = q[ok]; e = e[ok]; m = m0[ok] + L[q, 2]
        if len(q) == 0: continue
        r = np.hypot(L[q, 3], L[q, 4]); c, s = L[q, 3] / r, L[q, 4] / r; N = G1 * np.where(s > 0, 1., .75) * rng.choice(xi, len(q)) * np.exp(SG * rng.normal() - .5 * SG ** 2); w = XX + (10 * (e[:, 3] + L[q, 5])) / PITCH; ts = np.rint((e[:, 4] + L[q, 6]) / 10.).astype(int); QA[i, j] = N.sum(); nearest[i, j] = XX - (u / 4 - 63.5), XX + (u / 4 - 63.5), u
        for f, sg in ((0, -1), (1, 1)):
            x = w + sg * (m - 63.5 + .5) ; b = np.rint(x)
            for o in range(-5, 6):
                S = b + o; g = (S >= 1) & (S <= 256)
                if not g.any(): continue
                dist = (S[g] - x[g]) * PITCH; iw = np.rint(((-dist if f == 0 else dist) - wg[0]) / dw).astype(int)          # table argument: avalanche position relative to the strip; second family is the mirror image
                ti = np.clip(T[None] - ts[g][:, None], 0, len(tout) - 1); y = N[g][:, None] * (A[0][iw[:, None], ti] + c[g][:, None] * A[1][iw[:, None], ti] * 1. + s[g][:, None] * A[2][iw[:, None], ti])
                buf += np.bincount(((f * 257 + S[g].astype(int))[:, None] * nT + np.arange(nT)[None]).ravel(), y.ravel(), 2 * 257 * nT)
    Q[i] = buf.reshape(2, 257, nT).max(-1)
np.savez_compressed(out, Q=Q, Ntr=Ntr, truth=nearest, QA=QA); print(heed, nev, 'events, tracks', Ntr.sum(), 'mean anode charge per track %.1f fC, median %.1f' % (QA[QA > 0].mean(), np.median(QA[QA > 0])), 'time %.0f s' % (time.time() - t0))
