"""One clustering code for simulation and data. A cluster is a maximal run of neighbouring strips above threshold (a gap splits it)."""
import numpy as np


def dense(ev, lab, q, nev):
    """Sort strips by (event, label) and fill missing labels inside an event with zero charge."""
    k = np.lexsort((lab, ev)); ev, lab, q = ev[k], lab[k], q[k]
    assert not np.any((np.diff(ev) == 0) & (np.diff(lab) == 0)), 'a strip appears twice in one event'
    first = np.flatnonzero(np.r_[True, np.diff(ev) != 0]); last = np.r_[first[1:], len(ev)] - 1; n = lab[last] - lab[first] + 1; s = np.r_[0, np.cumsum(n)]
    E = np.repeat(ev[first], n); L = np.arange(s[-1]) - np.repeat(s[:-1], n) + np.repeat(lab[first], n); Q = np.zeros((s[-1],) + q.shape[1:], q.dtype)
    Q[np.repeat(s[:-1], last - first + 1) + lab - np.repeat(lab[first], last - first + 1)] = q
    return E, L, Q, len(E) - len(ev)


def cluster(E, L, q, keep, nev):
    """q: strip charges, keep: strip passes. Main cluster = largest summed charge (ties: lowest strip number). Per event arrays."""
    p = np.flatnonzero(keep); o = dict(nstrip=np.bincount(E[p], minlength=nev), ncl=np.zeros(nev, int), size=np.zeros(nev, int), Q=np.zeros(nev), lead=np.zeros(nev), second=np.zeros(nev), pos=np.full(nev, np.nan), all_Q=np.bincount(E[p], q[p], nev))
    if len(p) == 0: return o
    new = np.r_[True, (np.diff(p) != 1) | (np.diff(E[p]) != 0)]; c = np.cumsum(new) - 1; ce = E[p][new]; n = np.bincount(c); Q = np.bincount(c, q[p]); o['ncl'] = np.bincount(ce, minlength=nev)
    k = np.lexsort((np.arange(len(ce)), -Q, ce)); f = k[np.r_[True, np.diff(ce[k]) != 0]]; main = np.zeros(len(ce), bool); main[f] = True; e = ce[f]
    o['size'][e] = n[f]; o['Q'][e] = Q[f]; m = main[c]; x = p[m]; o['pos'][e] = (np.bincount(E[x], q[x] * L[x], nev) / np.where(o['Q'] != 0, o['Q'], 1))[e]
    k = x[np.lexsort((-q[x], E[x]))]; r = np.arange(len(k)) - np.repeat(np.flatnonzero(np.r_[True, np.diff(E[k]) != 0]), n[f][np.argsort(e)]); o['lead'][E[k[r == 0]]] = q[k[r == 0]]; o['second'][E[k[r == 1]]] = q[k[r == 1]]
    return o


def selftest():
    t = [5, 15, 40, 80, 55, 20, 6]; QA = 1000.
    ev = np.repeat([0, 1, 2, 3], [7, 7, 7, 3]); lab = np.r_[np.arange(7), np.arange(7), np.arange(7), 0, 1, 3]; q = np.r_[t, [0, 30, 0, 0, 60, 70, 0], np.zeros(7), 10., 12., 90.]
    E, L, Q, fill = dense(ev, lab, q, 4); assert fill == 1
    f = lambda p: cluster(E, L, Q, 100 * Q / QA > p, 4)
    a, b = f(1.), f(5.); assert a['size'][0] == 5 and b['size'][0] == 2 and a['ncl'][0] == 1, (a, b)
    assert a['ncl'][1] == 2 and a['size'][1] == 2 and a['Q'][1] == 130 and a['nstrip'][1] == 3 and abs(a['pos'][1] - (4 * 60 + 5 * 70) / 130) < 1e-12 and a['lead'][1] == 70 and a['second'][1] == 60
    assert a['size'][2] == 0 and a['ncl'][2] == 0 and np.isnan(a['pos'][2])
    assert a['size'][3] == 1 and a['ncl'][3] == 2 and a['Q'][3] == 90        # strip with exactly 1.0 % is rejected (strict >), and the gap at label 2 splits
    prev = None
    for p in (0, .5, 1, 2, 5, 9):
        r = f(p); assert prev is None or np.all(r['nstrip'] <= prev); prev = r['nstrip']
    print('SELFTEST PASS')


if __name__ == '__main__': selftest()
