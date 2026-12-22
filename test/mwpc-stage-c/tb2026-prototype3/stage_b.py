#!/usr/bin/env python3
"""Stage B1/B2 for the August 2026 Prototype 3 hypothesis (continuous cathodes, no pixels).

  stage_b.py run BINARY OUT --mobility FILE [--hv ...] [--first-seed S] [--tracks N] [--jobs J]
  stage_b.py analyze OUT RESULTS [--tp 25 50 100 200]
  stage_b.py observable RESULTS HEED_CSV OUT --stage-a ROOT [ROOT ...] [--workbook XLSX] [--tp 200]
  stage_b.py selftest

B1 (analyze): the fraction of the avalanche charge that the VMM3a peak shows on the
2 mm readout cathode, f_peak(Tp) = peak of the shaped readout signal / (ion births x e),
from Garfield currents (prompt electrons + RKF-drifted ion sample), per track and per
avalanche, the latter grouped by the gap the primary electron started in. Avalanches stay
on the side of the wire the electron came from and their ions return to that side's
cathode, so the final readout charge follows where the track ionised (it is not 2/3).
Check: readout + back + anode final charges sum to zero.
B2 (observable): the U+V cluster-charge spectrum a MIP would give if the whole readout-plane
charge were summed (no pixel threshold losses, an upper bound), built from the Heed primary
counts, the Stage A per-electron gain distribution at each HV and the B1 per-track f_peak.
Its most probable value is compared run by run with the logged MPV, in ADC counts and in
fC-equivalent, with no factor 2 and no assumed primary count. Nothing is fitted.
The VMM3a shaper is the one validated in ../cathode-ion-reference/vmm3a/vmm_replay_c33.py
(ATLAS VMM_Shaper poles and residues, unit peak for a delta charge), copied here.
"""
import argparse
import csv
import json
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

import scan

HERE = Path(__file__).resolve().parent
E_FC = 1.602176634e-4
ADC_MV = .8
LABELS = ('readout', 'back', 'anode')
GRID = (1700, 1800, 1900)
TPS = (25, 50, 100, 200)

# VMM3a nominal impulse response, x = 1.5 t / Tp, normalised to unit peak.
K_, A_, B_, P_, R_, W_ = 1.584, -1.584, 0.230, 1.263, 1.149, 0.786


def _f(x):
    return K_ * np.exp(-P_ * x) + np.exp(-R_ * x) * (A_ * np.cos(W_ * x) + B_ * np.sin(W_ * x))


_X = np.linspace(.5, 3., 250001)
VMM_FMAX = float(_f(_X).max())


def vmm_impulse(t, tp):
    t = np.asarray(t, float)
    return np.where(t > 0, _f(1.5 * np.maximum(t, 0.) / tp), 0.) / VMM_FMAX


def shaped(current, dt, tp):
    """Amplitude (fC-equivalent) of a current (fC/ns) sampled at bin centres, bin width dt."""
    n = len(current)
    h = vmm_impulse(np.arange(n) * dt + dt / 2, tp)
    return np.convolve(current * dt, h)[:n]


# ----------------------------------------------------------------------------- run
def run(binary, root, mobility, grid, first, tracks, jobs, pressure, temperature, ions):
    root.mkdir(parents=True, exist_ok=True)
    manifest = dict(schema=1, binary_sha256=scan.digest(binary), source_sha256=scan.digest(HERE/'signal.cxx'),
                    driver_sha256=scan.digest(Path(__file__)), mobility=str(mobility),
                    mobility_sha256=scan.digest(mobility), grid=list(grid), first_seed=first,
                    tracks=tracks, pressure_Torr=pressure, temperature_K=temperature, ions=ions,
                    garfield_revision=os.environ.get('TB26_GARFIELD_REV', 'unrecorded'))
    mf = root/'manifest.json'
    if mf.exists():
        scan.require(json.loads(mf.read_text()) == manifest, 'configuration changed: use a fresh directory')
    else:
        scan.require(not any(root.iterdir()), 'output directory is not empty')
        mf.write_text(json.dumps(manifest, indent=2, sort_keys=True))

    def one(job):
        hv, key = job
        final = root/('hv_%d' % hv)/('track_%d' % key)
        final.parent.mkdir(exist_ok=True)
        tmp = Path(tempfile.mkdtemp(dir=final.parent, prefix='pending_%d_' % key))
        print('Running', key, hv, 'log in', tmp, flush=True)
        with (tmp/'run.log').open('x') as log:
            subprocess.run([str(binary), '--mobility', str(mobility), '--pressure', repr(pressure),
                            '--temperature', repr(temperature), '--ions', str(ions), str(key), str(hv)],
                           cwd=tmp, stdout=log, stderr=subprocess.STDOUT, check=True)
        validate(tmp, key, hv)
        (tmp/'checksums.json').write_text(json.dumps({p.name: scan.digest(p) for p in tmp.glob('*.csv')},
                                                     sort_keys=True))
        tmp.rename(final)

    todo = [(hv, k) for hv in grid for k in range(first, first + tracks)
            if not (root/('hv_%d' % hv)/('track_%d' % k)).exists()]
    # Longest jobs first: high voltage.
    todo.sort(key=lambda j: -j[0])
    if jobs > 1 and len(todo) > 1:
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            for f in [pool.submit(one, j) for j in todo]:
                f.result()
    else:
        for j in todo:
            one(j)
    for hv in grid:
        for k in range(first, first + tracks):
            d = root/('hv_%d' % hv)/('track_%d' % k)
            for name, h in json.loads((d/'checksums.json').read_text()).items():
                scan.require(scan.digest(d/name) == h, 'checksum mismatch in %s' % d)
    print('complete:', root)


def validate(d, key, hv):
    t = scan.read(d/'track.csv')
    scan.require(len(t) == 1 and int(t[0]['seed']) == key and int(t[0]['hv']) == hv, 'bad track.csv')
    a = scan.read(d/'avalanches.csv')
    scan.require(len(a) == int(t[0]['primaries']), 'avalanche rows differ from primaries')
    scan.require(sum(int(r['births']) for r in a) == int(t[0]['births']), 'birth totals differ')
    scan.require(sum(int(r['ion_failures']) for r in a) == 0, 'ion drift failures')
    with open(d/'signal.csv') as f:
        rows = sum(1 for _ in f) - 1
    scan.require(rows == 4000, 'signal.csv must have 4000 bins')
    with open(d/'avalanche_readout.csv') as f:
        rows = sum(1 for _ in f) - 1
    scan.require(rows == len(a), 'avalanche_readout.csv must have one row per avalanche')


# ----------------------------------------------------------------------------- analyze
def load_track(d):
    t = scan.read(d/'track.csv')[0]
    a = scan.read(d/'avalanches.csv')
    s = np.genfromtxt(d/'signal.csv', delimiter=',', names=True)
    return t, a, s


def analyze(root, out, tps):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    out.mkdir(parents=True, exist_ok=False)
    man = json.loads((root/'manifest.json').read_text())
    per_track, summary, sides = [], [], []
    curves = {}
    for hv in man['grid']:
        tracks = sorted((root/('hv_%d' % hv)).glob('track_*'))
        rows = []
        mean_cur = None
        for d in tracks:
            t, a, s = load_track(d)
            q = int(t['births']) * E_FC
            if q <= 0:
                continue
            dt = float(s['t_ns'][1] - s['t_ns'][0])
            fin = {l: sum(float(r['qe_' + l]) + float(r['qi_ramo_' + l]) for r in a) for l in LABELS}
            cur = s['electron_readout'] + s['ion_readout']
            # Orient the signal so that its integral has the sign of the final induced charge.
            sign = 1. if np.sum(cur) * fin['readout'] >= 0 else -1.
            row = dict(hv=hv, seed=int(t['seed']), primaries=int(t['primaries']), births=int(t['births']),
                       signal_sign=sign,
                       final_readout_over_Q=fin['readout'] / q, final_back_over_Q=fin['back'] / q,
                       final_anode_over_Q=fin['anode'] / q,
                       final_sum_over_Q=(fin['readout'] + fin['back'] + fin['anode']) / q,
                       ions_to_readout_fraction=sum(int(r['ions_to_readout']) for r in a) /
                       max(1, sum(int(r['sampled']) for r in a)),
                       prompt_electron_readout_over_Q=sum(float(r['qe_readout']) for r in a) / q,
                       window_readout_over_Q=sign * float(np.sum(cur)) * dt / q)
            for tp in tps:
                amp = shaped(sign * cur, dt, tp)
                ampe = shaped(sign * s['electron_readout'], dt, tp)
                row['f_peak_%d' % tp] = float(amp.max()) / q
                row['t_peak_%d' % tp] = float((np.argmax(amp) + .5) * dt)
                row['f_peak_electron_only_%d' % tp] = float(ampe.max()) / q
            # Per-avalanche shaped peaks (2 ns bins, 0-1.5 us), grouped by the gap the
            # primary electron started in: y > 0 is the 2 mm readout gap.
            av = np.genfromtxt(d/'avalanche_readout.csv', delimiter=',', skip_header=1)
            av = av.reshape(-1, av.shape[-1]) if av.size else av
            for r_, c_ in zip(a, av):
                qa = int(r_['births']) * E_FC
                rec = dict(hv=hv, seed=int(t['seed']), i=int(r_['i']), births=int(r_['births']),
                           gap='readout' if float(r_['y0_cm']) > 0 else 'back',
                           final_readout=float(r_['qe_readout']) + float(r_['qi_ramo_readout']))
                for tp in tps:
                    rec['peak_%d' % tp] = float(shaped(sign * c_[3:], 2., tp).max()) if qa > 0 else 0.
                sides.append(rec)
            mine = [x for x in sides if x['hv'] == hv and x['seed'] == int(t['seed'])]
            for tp in tps:
                row['f_peak_sum_of_avalanche_peaks_%d' % tp] = sum(x['peak_%d' % tp] for x in mine) / q
            rows.append(row)
            norm = sign * cur / q
            mean_cur = norm if mean_cur is None else mean_cur + norm
        scan.require(rows, 'no tracks at %d V' % hv)
        per_track += rows
        curves[hv] = (mean_cur / len(rows), dt)
        res = dict(hv=hv, tracks=len(rows))
        births = np.array([r['births'] for r in rows], float)
        for k in [k for k in rows[0] if k.endswith('_over_Q') or k.startswith('f_peak') or
                  k == 'ions_to_readout_fraction']:
            v = np.array([r[k] for r in rows])
            # Charge-weighted mean (ratio estimator, track as unit) and its SE.
            m = float(np.sum(v * births) / births.sum())
            se = float(np.sqrt(np.sum((births * (v - m)) ** 2) * len(v) / max(1, len(v) - 1)) / births.sum())
            res[k], res[k + '_se'], res[k + '_track_sd'] = m, se, float(np.std(v))
        for tp in tps:
            res['t_peak_%d' % tp] = float(np.median([r['t_peak_%d' % tp] for r in rows]))
        summary.append(res)
    scan.write(out/'b1_per_track.csv', per_track)
    scan.write(out/'b1_summary.csv', summary)
    scan.write(out/'b1_avalanches.csv', sides)
    by_gap = []
    for hv in man['grid']:
        for gap in ('readout', 'back'):
            sel = [x for x in sides if x['hv'] == hv and x['gap'] == gap]
            q = sum(x['births'] for x in sel) * E_FC
            if not sel or q <= 0:
                continue
            res = dict(hv=hv, gap=gap, avalanches=len(sel), mean_births=q / E_FC / len(sel),
                       final_readout_over_Q=sum(x['final_readout'] for x in sel) / q)
            for tp in tps:
                res['f_peak_%d' % tp] = sum(x['peak_%d' % tp] for x in sel) / q
            by_gap.append(res)
    scan.write(out/'b1_by_gap.csv', by_gap)
    for r in by_gap:
        print('HV %d %-7s gap: %4d avalanches, mean gain %.0f, final readout %.3f, ' %
              (r['hv'], r['gap'], r['avalanches'], r['mean_births'], r['final_readout_over_Q']) +
              ', '.join('f_peak(%d) %.3f' % (tp, r['f_peak_%d' % tp]) for tp in tps))

    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 12,
                         'axes.spines.top': False, 'axes.spines.right': False})
    fig, ax = plt.subplots(1, 2, figsize=(14.5, 5.3))
    hv0 = min(curves, key=lambda h: abs(h - 1800))
    cur, dt = curves[hv0]
    t = (np.arange(len(cur)) + .5) * dt
    cum = np.cumsum(cur) * dt
    ax[0].plot(t, cum, color='#14213D', lw=2, label='induced charge so far (readout)')
    cols = ['#9AA5B4', '#6A3D9A', '#D55E00', '#1F5FBF']
    for c, tp in zip(cols, tps):
        ax[0].plot(t, shaped(cur, dt, tp), color=c, lw=1.6, label='VMM3a output, Tp = %d ns' % tp)
    ax[0].set_xscale('log')
    ax[0].set_xlim(1, 4000)
    ax[0].set_xlabel('time after the muon [ns]')
    ax[0].set_ylabel('fraction of the avalanche charge')
    ax[0].set_title('Readout cathode at %d V (mean of %d tracks)' % (hv0, len([r for r in per_track if r['hv'] == hv0])),
                    loc='left', fontweight='bold', fontsize=12)
    ax[0].legend(frameon=False, fontsize=9)
    for c, tp in zip(cols, tps):
        ax[1].errorbar([r['hv'] for r in summary], [r['f_peak_%d' % tp] for r in summary],
                       yerr=[r['f_peak_%d_se' % tp] for r in summary], color=c, marker='o', lw=2,
                       capsize=0, label='Tp = %d ns' % tp)
    ax[1].errorbar([r['hv'] for r in summary], [r['final_readout_over_Q'] for r in summary],
                   yerr=[r['final_readout_over_Q_se'] for r in summary], color='#14213D', ls='--',
                   marker='s', label='after full ion collection')
    ax[1].set_ylim(0, .8)
    ax[1].set_xlabel('anode HV [V]')
    ax[1].set_ylabel('readout peak / avalanche charge')
    ax[1].set_title('Fraction seen by the VMM3a peak', loc='left', fontweight='bold', fontsize=12)
    ax[1].legend(frameon=False, fontsize=9)
    fig.text(.01, -.03, 'Prototype 3 continuous 2 mm readout cathode, no pixel pattern. Prompt electrons + '
             'RKF ions (mobility %s), %s Torr, %s K.' % (Path(man['mobility']).name, man['pressure_Torr'],
                                                          man['temperature_K']), fontsize=9)
    fig.tight_layout()
    for ext in ('png', 'pdf'):
        fig.savefig(out/('b1_shaped_fraction.' + ext), dpi=170, bbox_inches='tight')
    (out/'sources.json').write_text(json.dumps(dict(manifest=man, analysis_sha256=scan.digest(Path(__file__))),
                                               indent=2))
    for r in summary:
        print('HV %d: final readout %.3f, sum %.4f, ' % (r['hv'], r['final_readout_over_Q'], r['final_sum_over_Q']) +
              ', '.join('f_peak(%d ns) %.3f +- %.3f' % (tp, r['f_peak_%d' % tp], r['f_peak_%d_se' % tp]) for tp in tps))


# ----------------------------------------------------------------------------- observable
def mode(values, bins=400):
    lo, hi = np.percentile(values, [0.5, 90])
    h, e = np.histogram(values, bins=bins, range=(lo, hi))
    k = np.ones(9) / 9
    hs = np.convolve(h, k, mode='same')
    i = int(np.argmax(hs))
    return float(.5 * (e[i] + e[i + 1]))


def stage_a_seeds(roots):
    """Per-electron ion births by HV and by start gap (y > 0: readout gap) from Stage A tracks."""
    by = {}
    for root in roots:
        for d in sorted(Path(root).glob('track_*')):
            y = {int(p['i']): float(p['y_cm']) for p in scan.read(d/'primaries.csv')}
            for r in scan.read(d/'avalanches.csv'):
                gap = 'readout' if y[int(r['i'])] > 0 else 'back'
                by.setdefault((int(r['hv']), gap), []).append(int(r['births']))
    return {k: np.array(v, float) for k, v in by.items()}


def observable(results, heed, out, roots, workbook, tp, n_mc=200000, seed=20261222):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    out.mkdir(parents=True, exist_ok=False)
    rng = np.random.default_rng(seed)
    gaps = scan.read(Path(results)/'b1_by_gap.csv')
    heed_rows = scan.read(Path(heed))
    scan.require('electrons_readout_gap' in heed_rows[0],
                 'heed_primaries.csv lacks per-gap counts: regenerate it with this tb26_gain --primaries')
    n_top = np.array([int(r['electrons_readout_gap']) for r in heed_rows])
    n_bot = np.array([int(r['electrons_back_gap']) for r in heed_rows])
    seeds = stage_a_seeds(roots)

    def f_at(gap, hv):
        pts = sorted((float(r['hv']), float(r['f_peak_%d' % tp])) for r in gaps if r['gap'] == gap)
        xs, ys = np.array([p[0] for p in pts]), np.array([p[1] for p in pts])
        if len(xs) == 1 or xs.min() <= hv <= xs.max():
            return float(np.interp(hv, xs, ys))
        return float(np.polyval(np.polyfit(xs, ys, 1), hv))

    def total(counts, pool):
        tot = np.zeros(len(counts))
        idx = np.repeat(np.arange(len(counts)), counts)
        np.add.at(tot, idx, rng.choice(pool, idx.size))
        return tot

    rows = []
    for hv in sorted({k[0] for k in seeds}):
        g_top, g_bot = seeds[(hv, 'readout')], seeds[(hv, 'back')]
        f_top, f_bot = f_at('readout', hv), f_at('back', hv)
        pick = rng.integers(0, len(n_top), n_mc)
        s_top, s_bot = total(n_top[pick], g_top), total(n_bot[pick], g_bot)
        q_true = (s_top + s_bot) * E_FC
        q_eq = (f_top * s_top + f_bot * s_bot) * E_FC
        mpv = mode(q_eq)
        g_true = float(np.concatenate([g_top, g_bot]).mean())
        rows.append(dict(hv=hv, stage_a_seeds=len(g_top) + len(g_bot), gain_true=g_true,
                         gain_readout_gap=float(g_top.mean()), gain_back_gap=float(g_bot.mean()),
                         f_peak_readout_gap=f_top, f_peak_back_gap=f_bot,
                         f_peak_effective=float(np.sum(q_eq) / np.sum(q_true)),
                         mpv_fC_eq=mpv, median_fC_eq=float(np.median(q_eq)), mean_fC_eq=float(q_eq.mean()),
                         mpv_true_fC=mode(q_true), primaries_mean=float((n_top + n_bot).mean()),
                         readout_gap_primary_fraction=float(n_top.sum() / (n_top + n_bot).sum()),
                         # What the run-log formula would return for this simulated spectrum.
                         gain_logformula=mpv * 6240. * 2 / 50, logformula_over_true=mpv * 6240. * 2 / 50 / g_true,
                         mpv_over_gain_e_fC=mpv / (g_true * E_FC)))
    scan.write(out/'b2_prediction.csv', rows)
    if workbook:
        import openpyxl
        wb = openpyxl.load_workbook(workbook, read_only=True, data_only=True)
        try:
            runs = scan.extract(wb['log'].values)
        finally:
            wb.close()
        hv = np.array([r['hv'] for r in rows], float)
        lm = np.log([r['mpv_fC_eq'] for r in rows])
        comp = []
        for r in runs:
            pred = float(np.exp(np.interp(r['hv'], hv, lm)))
            meas = r['mpv_adc'] * ADC_MV / r['gain_mV_fC']
            comp.append(dict(run=r['run'], chamber=r['chamber'], hv=r['hv'], gain_mV_fC=r['gain_mV_fC'],
                             threshold_mV=r['threshold_mV'], mpv_adc=r['mpv_adc'],
                             mpv_fC_eq_measured=meas, mpv_fC_eq_predicted=pred,
                             predicted_mpv_adc=pred * r['gain_mV_fC'] / ADC_MV, measured_over_predicted=meas / pred,
                             threshold_over_predicted_mpv=r['cut_fC'] / pred, flags=r['flags']))
        scan.write(out/'b2_runs.csv', comp)
        plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 12,
                             'axes.spines.top': False, 'axes.spines.right': False})
        fig, axes = plt.subplots(1, 2, figsize=(14.5, 5.6), sharey=True)
        from compare_gain import COLOURS, MARKERS
        for ch, ax in enumerate(axes):
            ax.plot(hv, [r['mpv_fC_eq'] for r in rows], color='#14213D', lw=2, marker='D', ms=5,
                    label='simulation: MIP peak, whole readout plane, Tp = %d ns' % tp)
            for g_el in sorted({c['gain_mV_fC'] for c in comp if c['chamber'] == ch}):
                pts = sorted((c for c in comp if c['chamber'] == ch and c['gain_mV_fC'] == g_el), key=lambda c: c['hv'])
                ax.plot([c['hv'] for c in pts], [c['mpv_fC_eq_measured'] for c in pts], color=COLOURS[g_el], lw=1, alpha=.6)
                for c in pts:
                    ax.plot(c['hv'], c['mpv_fC_eq_measured'], MARKERS[g_el], ms=8, mew=1.8, color=COLOURS[g_el],
                            mfc='white' if c['flags'] else COLOURS[g_el])
                ax.plot([], [], MARKERS[g_el], color=COLOURS[g_el], ms=8,
                        label='run log MPV x 0.8 mV / %g mV/fC' % g_el)
            ax.set_yscale('log')
            ax.set_xlabel('anode HV [V]')
            ax.grid(axis='y', which='both', color='#E3E7ED', lw=.8)
            ax.set_axisbelow(True)
            ax.set_title('Chamber %d (%s)' % (ch, 'silver PCB' if ch == 0 else 'new PCB'), loc='left', fontweight='bold')
            ax.legend(frameon=False, fontsize=9, loc='upper left')
        axes[0].set_ylabel('cluster-charge peak [fC-equivalent]')
        fig.text(.01, -.02, 'Measured: logged Landau MPV of adc0+adc1 converted with 0.8 mV/count and the nominal '
                 'VMM gain. Simulated: most probable U+V charge if all readout-plane charge were summed (no pixel '
                 'threshold losses). 760 Torr, 293 K unless stated. Not fitted.', fontsize=9)
        fig.tight_layout()
        for ext in ('png', 'pdf'):
            fig.savefig(out/('b2_mpv_vs_hv.' + ext), dpi=170, bbox_inches='tight')
    (out/'sources.json').write_text(json.dumps(dict(
        b1=str(results), heed=str(heed), heed_sha256=scan.digest(Path(heed)), stage_a=[str(r) for r in roots],
        workbook_sha256=scan.digest(Path(workbook)) if workbook else None, tp=tp, n_mc=n_mc, seed=seed,
        analysis_sha256=scan.digest(Path(__file__))), indent=2))
    for r in rows:
        print('HV %d: true gain %.0f, f_peak readout/back gap %.3f/%.3f (effective %.3f), MPV %.2f fC-eq, '
              'log formula/true %.3f' % (r['hv'], r['gain_true'], r['f_peak_readout_gap'], r['f_peak_back_gap'],
                                          r['f_peak_effective'], r['mpv_fC_eq'], r['logformula_over_true']))


# ----------------------------------------------------------------------------- selftest
def selftest():
    for tp in TPS:
        dt = .25
        t = np.arange(int(12 * tp / dt)) * dt
        cur = np.zeros_like(t)
        cur[0] = 1. / dt                       # 1 fC in one bin
        a = shaped(cur, dt, tp)
        assert abs(a.max() - 1.) < 2e-3, (tp, a.max())
        # A long constant current approaches total charge x integral(h) only slowly; check linearity.
        assert np.allclose(shaped(2 * cur, dt, tp), 2 * a)
        peak_t = (np.argmax(a) + .5) * dt
        assert .8 * tp < peak_t < 1.6 * tp, (tp, peak_t)
    # Ballistic deficit of an ideal 1/(t + t0) ion current: monotonic in Tp.
    dt = 1.
    t = (np.arange(4000) + .5) * dt
    cur = 1. / (t + 3.) / np.log(1e5 / 3.)
    f = [shaped(cur, dt, tp).max() for tp in TPS]
    assert all(x < y for x, y in zip(f, f[1:])), f
    # Mode of a known distribution.
    v = np.random.default_rng(1).gamma(9., 1., 400000)
    assert abs(mode(v) - 8.) < .3, mode(v)
    print('selftest passed; ideal 1/(t+3ns) current over 100 us: f_peak', [round(x, 3) for x in f])


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = cli.add_subparsers(dest='action', required=True)
    r = sub.add_parser('run')
    r.add_argument('binary', type=Path)
    r.add_argument('out', type=Path)
    r.add_argument('--mobility', type=Path, required=True)
    r.add_argument('--hv', type=int, nargs='+', default=list(GRID))
    r.add_argument('--first-seed', type=int, default=260900)
    r.add_argument('--tracks', type=int, default=10)
    r.add_argument('--jobs', type=int, default=1)
    r.add_argument('--pressure', type=float, default=760.)
    r.add_argument('--temperature', type=float, default=293.15)
    r.add_argument('--ions', type=int, default=500)
    a_ = sub.add_parser('analyze')
    a_.add_argument('out', type=Path)
    a_.add_argument('results', type=Path)
    a_.add_argument('--tp', type=int, nargs='+', default=list(TPS))
    o = sub.add_parser('observable')
    o.add_argument('results', type=Path)
    o.add_argument('heed', type=Path)
    o.add_argument('out', type=Path)
    o.add_argument('--stage-a', type=Path, nargs='+', required=True)
    o.add_argument('--workbook', type=Path)
    o.add_argument('--tp', type=int, default=200)
    sub.add_parser('selftest')
    a = cli.parse_args()
    if a.action == 'run':
        run(a.binary.resolve(), a.out, a.mobility.resolve(), sorted(a.hv), a.first_seed, a.tracks, a.jobs,
            a.pressure, a.temperature, a.ions)
    elif a.action == 'analyze':
        analyze(a.out, a.results, a.tp)
    elif a.action == 'observable':
        observable(a.results, a.heed, a.out, a.stage_a, a.workbook, a.tp)
    else:
        selftest()
