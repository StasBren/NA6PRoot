"""Run 96: put strip numbers back on the 70,000 sampled pairs (the text sample keeps only the cluster centroid and the ordered ADC list) and derive channel facts."""
import csv, glob, itertools, numpy as np
D = '/home/claude/w/run96/'


def load(pat='clusters_*.csv'):
    R = []
    for f in sorted(glob.glob(D + pat)): R += list(csv.DictReader(open(f)))
    return R


def solve(pos, a, dead=frozenset(), tol=.0065):
    """All ways to place the strips with at most one empty strip between neighbours that give the stored centroid. Prefer the fewest holes that are not dead channels, then the fewest holes."""
    n = len(a); best = None; amb = 0
    if n == 1: return (np.array([int(round(pos))]), 1) if abs(pos - round(pos)) < tol else (None, 0)
    if n > 11: return None, 0
    for k in range(n):
        for g in itertools.combinations(range(1, n), k):
            x = np.arange(n) + sum((np.arange(n) >= i) for i in g) if g else np.arange(n); f = pos - (x * a).sum() / a.sum(); r = round(f)
            if abs(f - r) > tol: continue
            s = x + r; holes = set(range(s[0], s[-1] + 1)) - set(s.tolist()); c = (len(holes - dead) + sum(int(q) in dead for q in s), k)
            if best is None or c < best[0]: best = (c, s); amb = 1
            elif c == best[0]: amb += 1
    return (best[1], amb) if best else (None, 0)


if __name__ == '__main__':
    R = load(); out = {}
    for pl in (0, 1):
        pos = np.array([float(r[f'pos{pl}']) for r in R]); A = [np.array(r[f'strips{pl}'].split(), float) for r in R]; n = np.array(list(map(len, A))); cnt = np.zeros(260)
        for i in np.flatnonzero(n <= 2):
            s, _ = solve(pos[i], A[i])
            if s is not None: np.add.at(cnt, s, 1)
        med = np.median(cnt[1:257][cnt[1:257] > 0]); dead = frozenset(int(s) for s in range(1, 257) if cnt[s] < .05 * med); lo, hi = ((115, 250), (140, 185))[pl]
        print('plane', pl, 'median count', med, 'dead (<5% of median)', sorted(dead), 'in box', len([s for s in dead if lo <= s <= hi]), 'weak 5-25%', [s for s in range(1, 257) if .05 * med <= cnt[s] < .25 * med])
        S = [solve(pos[i], A[i], dead) for i in range(len(R))]; ok = np.array([s[0] is not None for s in S]); uni = np.array([s[1] == 1 for s in S]); print('  solved %.3f, unique %.3f' % (ok.mean(), uni.mean())); 
        h = [len(set(range(S[i][0][0], S[i][0][-1] + 1)) - set(S[i][0].tolist())) for i in np.flatnonzero(uni)]; hd = [len((set(range(S[i][0][0], S[i][0][-1] + 1)) - set(S[i][0].tolist())) - dead) for i in np.flatnonzero(uni)]; print('  clusters with holes %.3f, with a hole at a live channel %.3f' % (np.mean(np.array(h) > 0), np.mean(np.array(hd) > 0)))
        s = np.concatenate([S[i][0] for i in np.flatnonzero(uni)]); q = np.concatenate([A[i] for i in np.flatnonzero(uni)]); thr = np.array([np.percentile(q[s == c], 1) if (s == c).sum() > 80 else np.nan for c in range(260)])
        print('  channel threshold (1%% quantile, ADC): 5/50/95%% of channels %s; in box %s' % (np.nanpercentile(thr, [5, 50, 95]).round(), np.nanpercentile(thr[lo:hi + 1], [5, 50, 95]).round())); out[f'thr{pl}'] = thr; out[f'cnt{pl}'] = cnt; out[f'dead{pl}'] = np.array(sorted(dead))
        # mean neighbour ADC against lead ADC: intercept -> pedestal
        L, N = [], []
        for i in np.flatnonzero(uni & (n >= 3)):
            st, a = S[i][0], A[i]; k = a.argmax()
            if 0 < k < len(a) - 1 and st[k + 1] - st[k - 1] == 2 and a[k] < 1000: L.append(a[k]); N.append(a[k - 1] + a[k + 1])
        L, N = np.array(L), np.array(N) / 2; print('  lead bin: mean of the two neighbours', [(int(b), int(m.sum()), round(N[m].mean(), 1)) for b in range(200, 1000, 100) for m in [(L >= b) & (L < b + 100)]])
        for lo2 in (400, 500, 600):
            m = (L > lo2); p = np.polyfit(L[m], N[m], 1); print('   fit lead > %d: slope %.3f intercept %.1f -> pedestal %.1f' % (lo2, p[0], p[1], p[1] / (1 - p[0])))
    np.savez('/home/claude/w/p3/run96_channels.npz', **out)
