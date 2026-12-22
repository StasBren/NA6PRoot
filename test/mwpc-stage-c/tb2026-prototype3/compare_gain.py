#!/usr/bin/env python3
"""Stage A figures: simulated avalanche gain vs HV and the run-log gain estimates.

  compare_gain.py gain WORKBOOK OUT [--summary LABEL=summary.csv ...]
  compare_gain.py primaries heed_primaries.csv OUT

The workbook stays outside git. OUT must not exist. Nothing here is fitted.
The run-log 'Gain' is a spectrum-derived estimate:
    Gain = MPV_ADC * 0.8 mV/count * 6240 e/fC / (50 primaries * G_el) * 2
The simulated gain is ion births per Heed electron (simulation truth).
They are different observables; the overlay shows scale and trend only.
"""
import argparse
import csv
import json
import math
from pathlib import Path

import scan

HERE = Path(__file__).resolve().parent
# Wire-grid capacitance factor K = pi l / s - ln(2 pi a / s), l = 2 d1 d2 / (d1 + d2).
# Near the wire the field is lambda / (2 pi eps0 r) and lambda = V / K, so two cells
# with equal V / K have the same avalanche field (same gas density).
def grid_k(pitch_cm, d1_cm, d2_cm, radius_cm=.0015):
    l = 2 * d1_cm * d2_cm / (d1_cm + d2_cm)
    return math.pi * l / pitch_cm - math.log(2 * math.pi * radius_cm / pitch_cm)


K_P3 = grid_k(.4, .4, .2)        # 5.842: 4 mm pitch, 4 + 2 mm
K_DESIGN = grid_k(.3, .3, .3)    # 6.602: 3 mm pitch, 3 + 3 mm
COLOURS = {3.0: '#1F5FBF', 6.0: '#D55E00', 12.0: '#6A3D9A'}
MARKERS = {3.0: 'o', 6.0: 's', 12.0: '^'}


def reference():
    rows = scan.read(HERE/'reference_design_geometry_gain.csv')
    for r in rows:
        r['p3_hv'] = float(r['design_hv_V']) * K_P3 / K_DESIGN
    return rows


def interp_log(x, xs, ys):
    if not xs[0] <= x <= xs[-1]:
        return float('nan')
    for (x0, y0), (x1, y1) in zip(zip(xs, ys), zip(xs[1:], ys[1:])):
        if x0 <= x <= x1:
            return math.exp(math.log(y0) + (math.log(y1) - math.log(y0)) * (x - x0) / (x1 - x0))
    return float('nan')


def gain(book, out, summaries):
    import openpyxl
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    out.mkdir(parents=True, exist_ok=False)
    wb = openpyxl.load_workbook(book, read_only=True, data_only=True)
    try:
        runs = scan.extract(wb['log'].values)
    finally:
        wb.close()
    sims = []
    for item in summaries:
        label, _, path = item.partition('=')
        rows = scan.read(Path(path))
        sims.append((label, Path(path), sorted(rows, key=lambda r: float(r['hv']))))
    ref = reference()

    table = []
    for r in runs:
        row = dict(r)
        row['reference_design_scaled_gain'] = interp_log(r['hv'], [x['p3_hv'] for x in ref],
                                                         [float(x['mean_gain']) for x in ref])
        for label, _, rows in sims:
            g = {float(s['hv']): float(s['ion_gain']) for s in rows}
            row['sim_gain_' + label] = g.get(float(r['hv']), float('nan'))
            row['log_over_sim_' + label] = r['inferred_gain'] / row['sim_gain_' + label] \
                if row['sim_gain_' + label] == row['sim_gain_' + label] else float('nan')
        table.append(row)
    scan.write(out/'comparison_table.csv', table)

    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 12,
                         'axes.spines.top': False, 'axes.spines.right': False})
    fig, axes = plt.subplots(1, 2, figsize=(14.5, 5.6), sharey=True)
    for ch, ax in enumerate(axes):
        x = [r['p3_hv'] for r in ref]
        ax.plot(x, [float(r['mean_gain']) for r in ref], color='#7A8494', lw=1.6, ls='--',
                label='design-geometry simulation, HV scaled to equal wire charge')
        for k, (label, _, rows) in enumerate(sims):
            hv = [float(s['hv']) for s in rows]
            g = [float(s['ion_gain']) for s in rows]
            e = [float(s['ion_gain_se'] or 0) for s in rows]
            ax.errorbar(hv, g, yerr=e, color=['#14213D', '#2E7D32', '#B3261E'][k % 3], lw=2,
                        marker='D', ms=5, capsize=0,
                        label=f'Prototype 3 simulation, {label} ({rows[0]["muons"]} muons/HV)')
        for g_el in sorted({r['gain_mV_fC'] for r in runs if r['chamber'] == ch}):
            pts = sorted((r for r in runs if r['chamber'] == ch and r['gain_mV_fC'] == g_el),
                         key=lambda r: r['hv'])
            thr = sorted({r['threshold_mV'] for r in pts})
            ax.plot([r['hv'] for r in pts], [r['inferred_gain'] for r in pts], color=COLOURS[g_el],
                    lw=1, alpha=.6)
            for r in pts:
                ax.plot(r['hv'], r['inferred_gain'], MARKERS[g_el], ms=8, mew=1.8, color=COLOURS[g_el],
                        mfc='white' if r['flags'] else COLOURS[g_el])
            ax.plot([], [], MARKERS[g_el], color=COLOURS[g_el], ms=8,
                    label='run log, %g mV/fC, %s mV' % (g_el, '/'.join('%g' % t for t in thr)))
        ax.set_yscale('log')
        ax.set_ylim(2.5e3, 2.5e5)
        ax.set_xlim(1590, 1960)
        ax.set_xlabel('anode HV [V]')
        ax.grid(axis='y', which='both', color='#E3E7ED', lw=.8)
        ax.set_axisbelow(True)
        ax.set_title('Chamber %d (%s)' % (ch, 'silver PCB' if ch == 0 else 'new PCB'),
                     loc='left', fontweight='bold')
        ax.legend(fontsize=8.5, frameon=False, loc='upper left')
    axes[0].set_ylabel('gain')
    fig.text(.01, -.02, 'Run log: MPV x 0.8 mV/count x 6240 / (50 x G_el) x 2, a spectrum estimate; '
             'open markers flag run comments. Simulation: ion births per Heed electron, '
             'Ar/CO2 70/30, Penning r = 0.57, gas conditions as labelled. Not fitted.', fontsize=9)
    fig.tight_layout()
    for ext in ('png', 'pdf'):
        fig.savefig(out/('gain_vs_hv.' + ext), dpi=170, bbox_inches='tight')
    (out/'sources.json').write_text(json.dumps(dict(
        workbook_sha256=scan.digest(book), importer_sha256=scan.digest(HERE/'scan.py'),
        figure_sha256=scan.digest(Path(__file__)),
        summaries={label: dict(path=str(p), sha256=scan.digest(p)) for label, p, _ in sims},
        reference_sha256=scan.digest(HERE/'reference_design_geometry_gain.csv'),
        K_P3=K_P3, K_design=K_DESIGN), indent=2))
    print(out/'gain_vs_hv.png')


def primaries(path, out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    out.mkdir(parents=True, exist_ok=False)
    rows = scan.read(path)
    n = sorted(int(r['electrons']) for r in rows)
    clusters = sorted(int(r['clusters']) for r in rows)
    m = len(n)
    mean = sum(n) / m
    median = n[m // 2] if m % 2 else .5 * (n[m//2 - 1] + n[m//2])
    # Most probable value from a histogram with unit bins smoothed over +-2.
    top = n[int(.99 * (m - 1))]
    counts = [0] * (top + 3)
    for v in n:
        if v <= top + 2:
            counts[v] += 1
    smooth = [sum(counts[max(0, i-2):i+3]) for i in range(len(counts))]
    mpv = max(range(len(smooth)), key=smooth.__getitem__)
    result = dict(tracks=m, mean_electrons=mean, median_electrons=median, mpv_electrons=mpv,
                  mean_clusters=sum(clusters) / m, fraction_below_50=sum(v < 50 for v in n) / m,
                  ratio_50_over_mpv=50 / mpv if mpv else None,
                  ratio_mean_over_mpv=mean / mpv if mpv else None,
                  p10=n[int(.1 * (m-1))], p90=n[int(.9 * (m-1))])
    (out/'primary_statistics.json').write_text(json.dumps(result, indent=2))
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 12,
                         'axes.spines.top': False, 'axes.spines.right': False})
    fig, ax = plt.subplots(figsize=(8.5, 5))
    ax.hist(n, bins=range(0, min(top, 250) + 2), color='#C9D1DC', histtype='stepfilled')
    for v, lab, c in ((mpv, 'most probable %d' % mpv, '#B3261E'), (median, 'median %g' % median, '#14213D'),
                      (mean, 'mean %.1f' % mean, '#1F5FBF'), (50, 'run-log assumption 50', '#7A8494')):
        ax.axvline(v, color=c, lw=1.6, ls='-' if v != 50 else '--', label=lab)
    ax.set_xlabel('Heed electrons in the 6 mm gas gap (20 GeV/c muon, normal incidence)')
    ax.set_ylabel('tracks per electron')
    ax.legend(frameon=False)
    fig.tight_layout()
    for ext in ('png', 'pdf'):
        fig.savefig(out/('primaries.' + ext), dpi=170)
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = cli.add_subparsers(dest='action', required=True)
    g = sub.add_parser('gain')
    g.add_argument('xlsx', type=Path)
    g.add_argument('out', type=Path)
    g.add_argument('--summary', action='append', default=[], help='LABEL=path/to/summary.csv')
    p = sub.add_parser('primaries')
    p.add_argument('csv', type=Path)
    p.add_argument('out', type=Path)
    a = cli.parse_args()
    if a.action == 'gain':
        gain(a.xlsx, a.out, a.summary)
    else:
        primaries(a.csv, a.out)
