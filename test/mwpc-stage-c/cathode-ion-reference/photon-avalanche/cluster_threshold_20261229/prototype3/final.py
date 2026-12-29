"""Run 96 against the Prototype 3 simulation. Calibration: pedestal from the neighbour/lead relation, charge scale and its track-to-track spread from the lead-strip spectrum. Cluster sizes are never used in the calibration."""
import json, sys; from fit import *; from prf import rel_data, rel_mc
OUT = {}; z = {k: dict(np.load(v)) for k, v in dict(w22='n_w22_s7.npz', u22='n_u22_s7.npz', n0='m_0_s7.npz', w22s0='m_w22_s0.npz', w22s4='m_w22_s4.npz', one='m_single.npz', dip='m_w22_s7_dip.npz', ref6='m_w22_s7.npz', pad='m_w22_pad06.npz', w65='m_w65.npz').items()}
def fitg(k, p0=50., shift=0., grid=np.arange(2.5, 6.01, .25)):
    c = [chi(*run(None, g, p0, shift, z=z[k])[:2]) for g in grid]; i = int(np.argmin(c)); return grid[i], c[i], dict(zip(grid.round(2).tolist(), np.round(c, 1).tolist()))
def sz(k, g, p0=50., shift=0., wt=None, **kw):
    cl, w, Nt = run(None, g, p0, shift, z=z[k], **kw); w = w if wt is None else wt; b = box(cl); r = []
    for p in (0, 1): m = b & (cl['pl'] == p); r.append(sizes(cl['n'][m], w[cl['ev'][m]]))
    return np.array(r), cl, w
mean = lambda h, a=1, b=SZ: float((h[a - 1:b] * L[a - 1:b]).sum() / h[a - 1:b].sum())
# --- 1 pedestal from the neighbour relation (mean of the two neighbours in bins of the lead ADC)
d = rel_data(); d = d[d[:, 1] < 1000]; Bn = np.arange(200, 1000, 100); prof = lambda o, w: np.array([np.average((o[m, 2] + o[m, 3]) / 2, weights=w[m]) for b in Bn for m in [(o[:, 1] >= b) & (o[:, 1] < b + 100)]]); err = np.array([((d[m, 2] + d[m, 3]) / 2).std() / m.sum() ** .5 for b in Bn for m in [(d[:, 1] >= b) & (d[:, 1] < b + 100)]]); pd = prof(d, np.ones(len(d))); OUT['neighbour_data'] = pd.tolist(); OUT['neighbour_err'] = err.tolist(); OUT['neighbour_mc'] = {}
for k, ps in (('w22', (0, 20, 30, 40, 50, 60, 70)), ('u22', (40, 50, 60)), ('n0', (40, 50, 60)), ('pad', (0, 30, 50))):
    for p0 in ps:
        cl, w, _ = run(None, 4., p0, z=z[k]); o = rel_mc(cl, w); o = o[o[:, 1] < 1000]; q = prof(o, o[:, 6]); n = np.array([((o[:, 1] >= b) & (o[:, 1] < b + 100)).sum() for b in Bn]); OUT['neighbour_mc'][f'{k}_{p0}'] = q.tolist(); print('neighbours', k, 'pedestal', p0, 'MC/data', (q / pd).round(3), 'rms deviation %.1f %%' % (100 * np.sqrt(np.mean((q / pd - 1) ** 2))), flush=True)
# --- 2 charge scale
fits = {k: fitg(k) for k in ('w22', 'u22', 'n0', 'w22s0', 'w22s4')}
for k, v in fits.items(): print('charge scale', k, 'g %.2f chi2 %.0f' % v[:2], v[2], flush=True)
var = {'base': ('w22', fits['w22'][0], 50., 0.), 'tilt across wires': ('u22', fits['u22'][0], 50., 0.), 'no tilt': ('n0', fits['n0'][0], 50., 0.)}
for nm, p0, sh in (('pedestal 40', 40., 0.), ('pedestal 60', 60., 0.), ('threshold +5 ADC', 50., 5.), ('threshold -5 ADC', 50., -5.)): var[nm] = ('w22', fitg('w22', p0, sh)[0], p0, sh)
H = {}
for nm, (k, g, p0, sh) in var.items(): H[nm], cl, w = sz(k, g, p0, sh); print('%-20s g %.2f mean size %.2f %.2f, up to 9 strips %.2f %.2f, >=10: %.3f %.3f' % (nm, g, mean(H[nm][0]), mean(H[nm][1]), mean(H[nm][0], 1, 9), mean(H[nm][1], 1, 9), H[nm][0][9:].sum(), H[nm][1][9:].sum()), H[nm][0][:6].round(3), H[nm][1][:6].round(3), flush=True)
hd = np.array([data_sizes(p)[0] for p in (0, 1)]); nd = [data_sizes(p)[1] for p in (0, 1)]; hp = np.array([sizes(D['n'][bd & (D['pl'] == p)]) for p in (0, 1)]); np_ = [(bd & (D['pl'] == p)).sum() for p in (0, 1)]
for t, h in (('DATA all clusters', hd), ('DATA pair sample', hp)): print('%-20s mean size %.2f %.2f, up to 9 strips %.2f %.2f, >=10: %.3f %.3f' % (t, mean(h[0]), mean(h[1]), mean(h[0], 1, 9), mean(h[1], 1, 9), h[0][9:].sum(), h[1][9:].sum()), h[0][:6].round(3), h[1][:6].round(3))
# --- 3 what drives the size
g0 = var['base'][1]; ex = {}
ex['no tuning (Garfield++ gain, no gain spread)'] = sz('w22s0', 1.)[0]; ex['no gain spread'] = sz('w22s0', fits['w22s0'][0])[0]
ex['single tracks, no overlap'] = sz('one', g0, wt=np.ones(len(z['one']['Q'])))[0]; T = channels(); T2 = T.copy(); T2[T2 > 1e8] = np.median(T[T < 1e8]); T2[:, 0] = 1e9; cl, Nt = simulate(None, g0, 50., thr=T2, Q=z['w22']['Q'], Ntr=z['w22']['Ntr']); w = run(None, g0, 50., z=z['w22'])[1]; b = box(cl); ex['no dead channels'] = np.array([sizes(cl['n'][b & (cl['pl'] == p)], w[cl['ev'][b & (cl['pl'] == p)]]) for p in (0, 1)])
a, _, w6 = sz('ref6', g0); ex['same 6000 events, original avalanche'] = a; ex['same 6000 events, 20 % of ions even'] = sz('dip', g0, wt=w6)[0]; ex['tracks at 65 deg along the wires, single'] = sz('w65', g0, wt=np.ones(len(z['w65']['Q'])))[0]; ex['pad pitch 1.2 mm, tan 0.3 (memo table)'] = sz('pad', fitg('pad')[0])[0]
for nm, h in ex.items(): print('%-45s mean %.3f %.3f, >=10: %.4f %.4f' % (nm, mean(h[0]), mean(h[1]), h[0][9:].sum(), h[1][9:].sum()), h[0][:6].round(3), h[1][:6].round(3), flush=True)
# --- 4 other runs of the same chamber: gain ratio from Garfield++ Stage A, everything else unchanged
GA = {1700: 7.6, 1750: 12.1, 1800: 19.3, 1825: 24.2, 1850: 30.3, 1875: 38.8, 1900: 49.7, 1925: 63.0}; w0 = run(None, g0, 50., z=z['w22'])[1]; hv = {}
for lab, el, thr, vs in (('runs 92-96: 3 mV/fC, 40 mV', 3., 40., (1800, 1825, 1850, 1875, 1900)), ('runs 97-99: 3 mV/fC, 35 mV', 3., 35., (1875, 1900, 1925)), ('runs 100-108: 6 mV/fC, 70 mV', 6., 70., (1700, 1750, 1800, 1825, 1850, 1875, 1900, 1925)), ('runs 109-113: 12 mV/fC, 130 mV', 12., 130., (1700, 1750, 1800, 1850, 1900))):
    hv[lab] = [(v, *(mean(x) for x in sz('w22', g0 * GA[v] / 49.7, 50., (thr - 40.) / .8, wt=w0, adc_fc=el / .8)[0])) for v in vs]; print(lab, [(v, round(a, 2), round(b, 2)) for v, a, b in hv[lab]], flush=True)
# --- 5 save
def boot(k, g, p0, sh, n=60):
    cl, w, Nt = run(None, g, p0, sh, z=z[k]); b = box(cl); rng = np.random.default_rng(3); r = []
    for _ in range(n): c = np.bincount(rng.integers(0, len(w), len(w)), minlength=len(w)); r.append([sizes(cl['n'][b & (cl['pl'] == p)], (w * c)[cl['ev'][b & (cl['pl'] == p)]]) for p in (0, 1)])
    return np.std(r, 0)
cl, w, _ = run(None, *var['base'][1:], z=z['w22']); b = box(cl); ES = np.r_[np.arange(60, 1000, 40), np.arange(1000, 2400, 100), np.arange(2400, 6001, 400)]
OUT.update(var={k: dict(cfg=list(var[k]), sizes=H[k].tolist()) for k in H}, extra={k: v.tolist() for k, v in ex.items()}, data_all=hd.tolist(), data_all_n=[float(x) for x in nd], data_pairs=hp.tolist(), data_pairs_n=[int(x) for x in np_], mc_stat=boot(*var['base']).tolist(), lead_edges=E.tolist(), lead_data=[x.tolist() for x in HD], lead_n=[int(x) for x in ND], lead_mc=[hist(cl['lead'][b & (cl['pl'] == p) & (cl['lead'] < 1000)], w[cl['ev'][b & (cl['pl'] == p) & (cl['lead'] < 1000)]]).tolist() for p in (0, 1)], hv=hv, fits={k: [float(v[0]), float(v[1]), v[2]] for k, v in fits.items()},
           sum_edges=ES.tolist(), sum_mc=[(np.histogram(cl['sum'][b & (cl['pl'] == p)], ES, weights=w[cl['ev'][b & (cl['pl'] == p)]])[0] / w[cl['ev'][b & (cl['pl'] == p)]].sum()).tolist() for p in (0, 1)], sum_data=[(np.histogram(D['sum'][bd & (D['pl'] == p)], ES)[0] / (bd & (D['pl'] == p)).sum()).tolist() for p in (0, 1)], tracks_per_event=float((w * z['w22']['Ntr']).sum() / w.sum()))
json.dump(OUT, open('final.json', 'w')); print('SAVED')
