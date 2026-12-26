"""Landau fits (ROOT 'landau' = CERNLIB denlan; scipy.stats.landau is the same density).  Binned Poisson likelihood; the
expected counts are integrals over the bins.  MPV reported = true maximum = loc - 0.22278 * sigma."""
import numpy as np
from scipy.stats import landau, norm, chi2
from scipy.optimize import minimize
SH = 0.22278298


def expected(e, p):
    n, mp, s = p; return n * np.diff(landau.cdf(e, loc=mp + SH * s, scale=s))


def fit(v, lo, hi, nb):
    e = np.linspace(lo, hi, nb + 1); o, _ = np.histogram(v, e)
    c = (e[1:] + e[:-1]) / 2; mp = c[np.argmax(np.convolve(o, np.ones(3), "same"))]; s = .2 * mp
    sc = np.array([len(v), mp, s], float)
    def nll(q):
        if min(q) <= 0: return 1e12
        m = np.maximum(expected(e, q * sc), 1e-12); return (m - o * np.log(m)).sum()
    r = minimize(nll, np.ones(3), method="Nelder-Mead", options=dict(maxiter=4000, xatol=1e-7, fatol=1e-7)); q = r.x
    H = np.zeros((3, 3)); h = 1e-3
    for i in range(3):
        for j in range(3):
            a, b = np.eye(3)[i] * h, np.eye(3)[j] * h; H[i, j] = (nll(q + a + b) - nll(q + a - b) - nll(q - a + b) + nll(q - a - b)) / (4 * h * h)
    er = np.sqrt(np.diag(np.linalg.inv(H))) * sc; p = q * sc; m = expected(e, p)
    # Poisson deviance chi2 (Baker-Cousins); bins grouped so that each expects at least 5
    O, M, a, b = [], [], 0, 0
    for x, y in zip(o, m):
        a += x; b += y
        if b >= 5: O.append(a); M.append(b); a = b = 0
    if b > 0 and M: O[-1] += a; M[-1] += b
    O, M = np.array(O, float), np.array(M); x2 = 2 * (M - O + np.where(O > 0, O * np.log(np.maximum(O, 1e-9) / M), 0)).sum(); nd = len(O) - 3
    return dict(p=p, err=er, chi2=x2, ndf=nd, prob=chi2.sf(x2, nd), e=e, o=o)
