"""Strip response of the Prototype 3 readout cathode: interleaved 1.2 mm (along wire) x 2 mm (across) pads, two strip families, wires on the row boundaries.
Analytic electrostatics (Fourier in both directions between grounded planes at +2 and -4 mm, 21 grounded thin wires), radial Ar+ drift near the wire, nominal VMM3a shaper.
Coordinates: u across the wires, w along the wires, v across the gap (+ towards the readout cathode). Lengths mm, times ns. Output table A[component, w, t]:
component 0 = avalanche on the wire (monopole), 1 = x cos(phi), 2 = x sin(phi) of the avalanche direction seen from the wire (phi from +u to +v)."""
import numpy as np
from scipy.special import k0, k1, i0, i1
a, d, D, s = .015, 2., 4., 4.; TOR = 760.; TEMP = 293.15


def mobility(path='/home/claude/w/gpp/Data/IonMobility_Ar+_Ar.txt'):
    x = np.array([list(map(float, l.split()[:2])) for l in open(path) if l.strip() and l.strip()[0].isdigit()]); return x[:, 0], x[:, 1]   # Td, cm2/(V s) at the reference density


def radius(t, r0=.0177, K=324.6, torr=TOR, temp=TEMP):
    """ion radius (mm) at the times t; E = K / r near the wire"""
    en, mu = mobility(); N = 2.6867811e19 * (torr / 760.) * (273.15 / temp); f = lambda r: np.interp(K / (r / 10.) / N * 1e17, en, mu) * (2.6867811e19 / N) * K / (r / 10.) * 10. * 1e-9      # mm/ns
    out = []; r = r0; tt = 0.; h = .5
    for T in t:
        while tt < T - 1e-9: k = f(r); r += h * f(r + .5 * h * k); tt += h
        out.append(r)
    return np.array(out)


def table(times, wgrid, K=324.6, r0=.0177, pad_w=1.2, pad_u=2., slope=+1, torr=TOR, temp=TEMP, nw=10):
    """integrated charge fraction (positive = signal polarity) on one strip centred at w = 0 on the wire at u = 0, for an avalanche at w; before shaping"""
    dk = .01; k = (np.arange(700) + .5) * dk; p = np.linspace(-8., 8., 6401); dp = p[1] - p[0]; r = radius(times, r0, K, torr, temp); rows = np.arange(-6, 6)
    G = np.zeros((3, len(wgrid), len(times))); jw = np.arange(-nw, nw + 1)
    U1, U0 = (rows + 1) * pad_u, rows * pad_u
    with np.errstate(divide='ignore', invalid='ignore'): box = np.where(np.abs(p)[None] > 1e-9, (np.exp(1j * p[None] * U1[:, None]) - np.exp(1j * p[None] * U0[:, None])) / (1j * p[None]), pad_u)       # int over a row of exp(ipu)
    du = np.arange(0, 2 * nw + 1) * s
    for kk in k:
        ka = np.sqrt(p * p + kk * kk); g = np.exp(-ka * d) * (1 - np.exp(-2 * ka * D)) / (1 - np.exp(-2 * ka * (d + D))); gv = ka * np.exp(-ka * d) * (1 + np.exp(-2 * ka * D)) / (1 - np.exp(-2 * ka * (d + D)))          # density on the readout plane: monopole, d/dv
        full = (1 - np.exp(-2 * ka * D)) * (1 - np.exp(-2 * ka * d)) / (2 * ka * (1 - np.exp(-2 * ka * (d + D)))); x_ = np.linspace(-14, 14, 1401); kx = kk * np.cosh(x_); im = ((1 - np.exp(-2 * kx * D)) * (1 - np.exp(-2 * kx * d)) / (1 - np.exp(-2 * kx * (d + D))) - 1).sum() * (x_[1] - x_[0]) / (4 * np.pi)                                          # reduced self potential (image part)
        gg = np.array([(k0(kk * a) / (2 * np.pi) + im) if x == 0 else (full * np.cos(p * x)).sum() * dp / (2 * np.pi) for x in du]); M = gg[np.abs(jw[:, None] - jw[None])]
        gr = k0(kk * r) * i0(kk * a) / (2 * np.pi) + im                                                                                                                                                      # ion at r on its own wire
        rhs = np.repeat(-M[:, [nw]], len(r), 1); rhs[nw] = -gr; q = np.linalg.solve(M, rhs); q[nw] += 1.                                                                                                        # line charges incl. the ion
        ph = np.exp(-1j * p[None] * (jw * s)[:, None]); dens = q.T @ ph                                                                                                                                      # [t, p] sum over wires
        dip = 2 * (i1(kk * r) - i1(kk * a) * k1(kk * r) / k1(kk * a)) / kk
        F0 = (box[None] * (dens * g)[:, None]).sum(-1) * dp / (2 * np.pi) if len(r) * len(rows) < 1 else np.einsum('rp,tp->rt', box, dens * g) * dp / (2 * np.pi)                                               # [row, t]
        Fu = (box * (-1j * p) * -1 * g).sum(-1) * dp / (2 * np.pi); Fv = (box * gv).sum(-1) * dp / (2 * np.pi)
        wc = slope * pad_w * (rows + .5); win = np.sin(kk * pad_w / 2) / (kk / 2)
        for c, Q in ((0, F0), (1, Fu[:, None] * dip[None]), (2, Fv[:, None] * dip[None])):
            e = np.exp(1j * kk * (wgrid[:, None] - wc[None])); G[c] += win * np.real(e @ Q) * dk / np.pi
    return G, r


def vmm_F(t, Tp=200.):
    t = np.maximum(np.asarray(t, float), 0.); x = 1.5 * t / Tp; l = complex(-1.149, .786); aa = complex(-1.584, -.230); return Tp / (1.5 * 0.16824815448009262) * (1.584 * np.expm1(-1.263 * x) / -1.263 + np.real(aa * (np.exp(l * x) - 1) / l))


def vmm_h(t, Tp=200.):
    t = np.asarray(t, float); x = 1.5 * np.maximum(t, 0) / Tp; return np.where(t > 0, (1.584 * np.exp(-1.263 * x) + np.exp(-1.149 * x) * (-1.584 * np.cos(.786 * x) + .230 * np.sin(.786 * x))) / 0.16824815448009262, 0.)


def shaped(G, times, tout, Tp=200.):
    """prompt part (value at the first time, avalanche + electron collection, taken at t = 0) + ion current"""
    B = np.array([[(vmm_F(T - t0, Tp) - vmm_F(T - t1, Tp)) / (t1 - t0) for t0, t1 in zip(times[:-1], times[1:])] for T in tout]); return G[..., :1] * vmm_h(tout, Tp) + np.einsum('cwj,Tj->cwT', np.diff(G, axis=-1), B)


if __name__ == '__main__':
    import sys, time
    t0 = time.time(); times = np.r_[0, 1, 2, 4, 7, 10, 15, 20, 30, 40, 50, 65, 80, 100, 125, 150, 175, 200, 250, 300, 350, 400, 450, 500, 600, 700, 800.]; w = np.arange(-14.4, 14.4001, .1); tout = np.arange(0, 801, 10.)
    hv = float(sys.argv[1]) if len(sys.argv) > 1 else 1900.; G, r = table(times, w, K=324.622 * hv / 1900., pad_w=float(sys.argv[3]) if len(sys.argv) > 3 else 1.2); A = shaped(G, times, tout); np.savez(sys.argv[2] if len(sys.argv) > 2 else f'resp_{hv:.0f}.npz', G=G, times=times, w=w, tout=tout, A=A, r=r)
    print('time %.0f s' % (time.time() - t0)); print('r(t) um', dict(zip(times.astype(int).tolist(), (1e3 * r).round(1).tolist())))
    tot = np.array([[G[c][::1][np.abs(((w + 1.2) % 2.4) - 1.2) < .051].sum(0)] for c in range(3)])[:, 0]           # sum of one strip family = sampling at 2.4 mm steps
    i2 = list(times).index(200.); print('one family, all strips, 200 ns integral: monopole %.4f, cos %.4f, sin %.4f' % tuple(tot[:, i2])); T = shaped(tot[:, None], times, tout)[:, 0]; print('both families, VMM 200 ns peak / avalanche charge: on axis %.4f, towards readout %.4f, away %.4f; peak at %.0f ns' % (2 * T[0].max(), 2 * (T[0] + T[2]).max(), 2 * (T[0] - T[2]).max(), tout[T[0].argmax()]))
    for q in (0, .6, 1.2, 1.8, 2.4, 3.6, 4.8, 7.2): j = abs(w - q).argmin(); print('strip at distance %.1f mm: %.4f (200 ns integral), VMM peak %.4f, sin part %.4f' % (q, G[0, j, i2], A[0, j].max(), G[2, j, i2]))
