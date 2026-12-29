"""Electronics and cluster step for the Prototype 3 events, with the same rules as the Run 96 file, and the comparison with the data."""
import csv, sys, numpy as np
from scipy.optimize import nnls
ADC_FC = 3. / .8                                       # nominal: 3 mV/fC, 0.8 mV per ADC count (run log)
BOX = ((115, 250), (140, 185)); CH = np.load('run96_channels.npz'); SZ = 40


def channels(shift=0.):
    thr = np.full((2, 257), 1e9)
    for p in (0, 1):
        t = CH[f'thr{p}'][:257]; med = np.nanmedian(t); t = np.where(np.isfinite(t), t, med); thr[p] = t + shift; dead = CH[f'dead{p}']; thr[p, dead[dead < 257]] = 1e9; thr[p, 0] = 1e9
    return thr


def clusters(adc, hit, maxhole=1):
    """adc, hit: [event, plane, strip]. A cluster may contain single empty strips, as in the Run 96 file. Returns event, plane, size, sum, lead, position, id of the strips."""
    e, p, s = np.nonzero(hit); q = adc[e, p, s]; new = np.r_[True, (np.diff(e) != 0) | (np.diff(p) != 0) | (np.diff(s) > maxhole + 1)]; c = np.cumsum(new) - 1; n = np.bincount(c); su = np.bincount(c, q); lead = np.maximum.reduceat(q, np.flatnonzero(new)); pos = np.bincount(c, q * s) / su
    return dict(ev=e[new], pl=p[new], n=n, sum=su, lead=lead, pos=pos, c=c, s=s, q=q, first=np.flatnonzero(new))


def data_multiplicity():
    v = {}
    for r in csv.DictReader(open('/home/claude/w/run96/clean_spectra.csv')): v.setdefault(r['kind'], {})[int(r['low_edge'])] = int(r['n'])
    return v


V = data_multiplicity()
PM = np.array([[V[f'pairs_per_plane{p}_cluster'].get(i, 0) for i in range(1, 31)] for p in (0, 1)], float); PM /= PM.sum(1, keepdims=True)


def weights(cl, Ntr, reg=.02):
    """weights of the number of tracks per event so that the number of partner clusters matches the data (sizes are not used)"""
    ne = len(Ntr); N = np.array([np.bincount(cl['ev'][cl['pl'] == p], minlength=ne) for p in (0, 1)]); M = np.zeros((60, 30)); u = np.unique(Ntr)
    for k in u:
        m = Ntr == k
        for p in (0, 1): M[30 * p:30 * p + 30, k - 1] = np.bincount(np.clip(N[1 - p][m], 0, 30), N[p][m], 31)[1:] / m.sum()
    D2 = np.diff(np.eye(30), 2, 0) * reg * M.sum(0).mean(); y = np.r_[PM[0], PM[1], np.zeros(28)]; w, _ = nnls(np.r_[M, D2], y); return w[Ntr - 1] / np.maximum(np.bincount(Ntr, minlength=31)[Ntr], 1), w, M @ w


def simulate(f, g=1., p0=50., shift=0., noise=2., adc_fc=ADC_FC, thr=None, sat=1023, seed=5, Q=None, Ntr=None):
    if Q is None: z = np.load(f); Q, Ntr = z['Q'], z['Ntr']
    rng = np.random.default_rng(seed); T = channels(shift) if thr is None else thr; x = p0 + adc_fc * g * Q + rng.normal(0, noise, Q.shape); hit = x > T[None]; return clusters(np.minimum(np.rint(x), sat), hit), Ntr


def box(cl): return np.where(cl['pl'] == 0, (cl['pos'] > BOX[0][0]) & (cl['pos'] < BOX[0][1]), (cl['pos'] > BOX[1][0]) & (cl['pos'] < BOX[1][1]))


def load_data(pat='clusters_*.csv'):
    from run96_strips import load
    R = load(pat); o = {k: [] for k in ('pl', 'n', 'sum', 'lead', 'pos')}; A = []
    for p in (0, 1):
        for r in R: a = np.array(r[f'strips{p}'].split(), float); A.append(a); o['pl'].append(p); o['n'].append(len(a)); o['sum'].append(a.sum()); o['lead'].append(a.max()); o['pos'].append(float(r[f'pos{p}']))
    o = {k: np.array(v) for k, v in o.items()}; o['A'] = A; return o


def sizes(n, w=None): h = np.bincount(np.minimum(n, SZ), w, SZ + 1)[1:]; return h / h.sum()


def data_sizes(p): h = np.array([V[f'plane{p}_box_size'].get(i, 0) for i in range(1, SZ + 1)], float); h[-1] += sum(v for k, v in V[f'plane{p}_box_size'].items() if k > SZ); return h / h.sum(), h.sum()


if __name__ == '__main__':
    D = load_data(); bd = box(D)
    for g, p0 in ((1., 50.), (1.5, 50.), (2., 50.), (3., 50.), (1, 0), (3, 0)):
        cl, Nt = simulate(sys.argv[1], g, p0); w, wn, fit = weights(cl, Nt); b = box(cl); print(f'\ng {g} p0 {p0}: mean tracks/event {(w * Nt).sum() / w.sum():.1f}, clusters', len(cl['n']))
        for p in (0, 1):
            m = b & (cl['pl'] == p); h = sizes(cl['n'][m], w[cl['ev'][m]]); hd, nd = data_sizes(p); k = bd & (D['pl'] == p); hs = sizes(D['n'][k]); L = np.arange(1, SZ + 1); W = w[cl['ev'][m]]; q = lambda x, W, f: np.interp(f, np.cumsum(W[np.argsort(x)]) / W.sum(), np.sort(x))
            print(' plane', p, 'mean size MC %.2f data all %.2f pairs %.2f' % ((h * L).sum(), (hd * L).sum(), (hs * L).sum())); print('   MC   ', h[:10].round(3)); print('   data ', hd[:10].round(3)); print('   pairs', hs[:10].round(3))
            print('   lead ADC quantiles 10/25/50/75/90: MC', [round(q(cl['lead'][m], W, f)) for f in (.1, .25, .5, .75, .9)], 'data', np.percentile(D['lead'][k], [10, 25, 50, 75, 90]).round(), '| sum: MC', [round(q(cl['sum'][m], W, f)) for f in (.1, .25, .5, .75, .9)], 'data', np.percentile(D['sum'][k], [10, 25, 50, 75, 90]).round())
