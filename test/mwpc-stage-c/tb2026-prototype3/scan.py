#!/usr/bin/env python3
"""Run isolated Heed events and reduce the matched HV scan. Python 3.9+."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import statistics as stats
import subprocess
import tempfile

GRID = sorted([*range(1600, 1951, 50), 1825, 1875, 1925])
HERE = Path(__file__).resolve().parent
ANGLES = ['a%d' % j for j in range(36)]


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def write(path, rows, fields=None):
    with path.open('x', newline='', encoding='utf8') as f:
        writer = csv.DictWriter(f, fieldnames=fields or list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def read(path):
    with path.open(newline='', encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def validate(folder, key, grid):
    track, = read(folder/'track.csv')
    n = int(track['primaries'])
    require(int(track['seed']) == key and n >= 0 and abs(float(track['x0_cm'])) <= .2,
            'track mismatch')
    particles = read(folder/'primaries.csv')
    require([int(p['i']) for p in particles] == list(range(n)), 'lost Heed seeds')
    for p in particles:
        require(-.4 < float(p['y_cm']) < .2 and
                all(math.isfinite(float(p[k])) for k in ('x_cm','z_cm','t_ns')), 'bad start')
    aval = read(folder/'avalanches.csv')
    require([(int(r['hv']), int(r['i'])) for r in aval] ==
            [(h, i) for h in grid for i in range(n)], 'incomplete or repeated HV/primary')
    groups = {h: [] for h in grid}
    for raw in aval:
        r = {k: int(v) for k, v in raw.items()}
        require(min(r.values()) >= 0 and r['plus'] + r['minus'] <= r['births'] and
                sum(r[k] for k in ANGLES) == r['births'], 'invalid birth census')
        require(r['endpoints'] == r['collected'] + r['attached'] + r['other'],
                'endpoint mismatch')
        groups[r['hv']].append(r)
    return track, groups


def ratio_error(events):
    # Muon is the sampling unit, including empty tracks and zero-gain seeds.
    den = sum(n for n, b in events)
    require(den > 0, 'no valid primaries in the entire scan')
    gain = sum(b for n, b in events) / den
    if len(events) < 2:
        return gain, ''
    residuals = [b - gain*n for n, b in events]
    return gain, stats.stdev(residuals) * math.sqrt(len(events)) / den


def reduce_events(all_events, grid, folder):
    summaries, angular, events = [], [], []
    for h in grid:
        samples, aval = [], []
        for track, group in all_events:
            rows = group[h]
            aval.extend(rows)
            births = sum(r['births'] for r in rows)
            samples.append((len(rows), births))
            events.append(dict(hv=h, **track, births=births,
                               collected=sum(r['collected'] for r in rows)))
        gain, se = ratio_error(samples)
        n = len(aval)
        def total(k):
            return sum(r[k] for r in aval)
        sigma = stats.pstdev(r['births'] for r in aval)
        plus, minus = total('plus'), total('minus')
        summaries.append(dict(hv=h, muons=len(samples), primaries=n,
            primaries_mean=n/len(samples), primaries_rms=stats.pstdev(t[0] for t in samples),
            ion_gain=gain, ion_gain_se=se, seed_gain_sd=sigma,
            seed_gain_cv=sigma/gain if gain else '', collected_gain=total('collected')/n,
            seeds_with_collection_fraction=sum(r['collected']>0 for r in aval)/n,
            endpoint_collection_fraction=total('collected')/total('endpoints') if total('endpoints') else '',
            zero_birth_fraction=sum(r['births']==0 for r in aval)/n,
            births=total('births'), garfield_ions=total('ni'),
            counter_disagreements=sum(r['ni']!=r['births'] for r in aval),
            attached=total('attached'), other=total('other'), plus=plus, minus=minus,
            on_plane=total('births')-plus-minus,
            asymmetry=(plus-minus)/(plus+minus) if plus+minus else ''))
        angular.extend(dict(hv=h, low_deg=j*10-180, high_deg=j*10-170, births=total(a))
                       for j, a in enumerate(ANGLES))
    write(folder/'events.csv', events)
    write(folder/'summary.csv', summaries)
    write(folder/'angles.csv', angular)
    return summaries


def execute(binary, root, count, grid, start):
    binary = binary.resolve(strict=True)
    require(0 < count and 0 < start <= 2000000001-count, 'invalid seed range')
    require(grid and grid == sorted(set(grid)) and min(grid)>=1600 and max(grid)<=1950,
            'voltages must be unique and within 1600..1950 V')
    root.mkdir(parents=True, exist_ok=True)
    manifest = dict(schema=1, voltages=grid, first_seed=start, count=count,
                    binary_sha256=digest(binary), source_sha256=digest(HERE/'gain.cxx'),
                    driver_sha256=digest(Path(__file__)), particle='mu-', momentum_GeV_c=20,
                    penning=.57, temperature_K=293.15, pressure_Torr=760, magnetic_T=0,
                    pitch_mm=4, back_mm=-4, readout_mm=2, wire_diameter_um=30)
    spec = root/'manifest.json'
    if spec.exists():
        require(json.loads(spec.read_text()) == manifest, 'run changed: use a fresh output directory')
    else:
        require(not any(root.iterdir()), 'refusing a nonempty directory without a manifest')
        with spec.open('x') as f:
            json.dump(manifest, f, indent=2)
    inputs = []
    for key in range(start, start+count):
        event = root/('track_%d' % key)
        if not event.exists():
            tmp = Path(tempfile.mkdtemp(dir=root, prefix='pending_%d_' % key))
            print('Running', key, grid, 'log in', tmp, flush=True)
            with (tmp/'run.log').open('x') as log:
                subprocess.run([str(binary), str(key), *map(str, grid)], cwd=tmp,
                               stdout=log, stderr=subprocess.STDOUT, check=True)
            validate(tmp, key, grid)
            hashes = {p.name: digest(p) for p in tmp.glob('*.csv')}
            (tmp/'checksums.json').write_text(json.dumps(hashes, sort_keys=True))
            tmp.rename(event)
        hashes = json.loads((event/'checksums.json').read_text())
        require(hashes == {p.name:digest(p) for p in event.glob('*.csv')}, 'corrupt event')
        inputs.append(validate(event, key, grid))
    if not (root/'results').exists():
        tmp = Path(tempfile.mkdtemp(dir=root, prefix='analysis_'))
        rows = reduce_events(inputs, grid, tmp)
        plot(tmp/'gain.svg', rows, [])
        tmp.rename(root/'results')
    print((root/'results'/'summary.csv').resolve())


def extract(rows):
    # Only the August 2026 log. Read chamber switches even on free-text rows.
    chamber = header = None
    runs = []
    for row in rows:
        cells = [str(v).strip() if v is not None else '' for v in row]
        compact = ' '.join(cells).lower().replace(' ', '')
        if 'VMMthr - baseline [mV]' in cells:
            header = {k: cells.index(k) for k in
                      ['run','HV [V]','VMMthr - baseline [mV]','gain [mV/fC]','MPV','Gain','Beam state']}
            continue
        if not header:
            continue
        def get(k):
            return cells[header[k]] if header[k] < len(cells) else ''
        if not get('run').isdigit():
            if 'silverchamber(chamber0)' in compact:
                chamber = 0
            if 'newchamber(chamber1)' in compact:
                chamber = 1
            continue
        if get('MPV').lower() in ('', 'too low th', 'masks', 'more mask', 'empty'):
            require(not get('Gain'), 'missing MPV for a populated gain')
            continue
        require(chamber is not None, 'unknown chamber')
        run = int(get('run'))
        g, t, mpv = (float(get(k)) for k in ('gain [mV/fC]','VMMthr - baseline [mV]','MPV'))
        require(min(g,t,mpv)>0, 'invalid run settings')
        calc = 2*mpv*.8*6240/(50*g)
        cached = float(get('Gain')) if get('Gain') else None
        require(cached is None or abs(cached/calc-1)<.01, 'gain convention changed in run %d'%run)
        notes = ' '.join(cells[header['Beam state']+1:header['MPV']]).lower()
        flags = [s for s in ('trip','discharge','unstable','noise','ignore') if s in notes]
        if get('Beam state').lower() != 'on':
            flags.append('beam')
        if 'bad' in [s.lower() for s in cells]:
            flags.append('bad')
        runs.append(dict(run=run, chamber=chamber, hv=int(get('HV [V]')), gain_mV_fC=g,
                         threshold_mV=t, cut_fC=t/g, mpv_adc=mpv, inferred_gain=cached or calc,
                         source='cached' if cached else 'reconstructed', flags='|'.join(flags)))
    require(runs and len(set(r['run'] for r in runs)) == len(runs),
            'missing or duplicate MPVs: check log sheet and Excel cached values')
    return runs


def compare(book, folder, summary=None):
    import openpyxl
    wb = openpyxl.load_workbook(book, read_only=True, data_only=True)
    try:
        runs = extract(wb['log'].values)
    finally:
        wb.close()
    sims = read(summary) if summary else []
    folder.mkdir(parents=True, exist_ok=False)
    write(folder/'inferred.csv', runs)
    plot(folder/'gain.svg', sims, runs)
    (folder/'sources.json').write_text(json.dumps(dict(workbook=digest(book),
        summary=digest(summary) if summary else None, importer=digest(Path(__file__))), indent=2))
    print(len(runs), 'populated MPVs;', sum(bool(r['flags']) for r in runs), 'flagged runs')


def plot(path, sim, data):
    # Plain SVG for headless machines. Keep each MPV at the logged voltage.
    top = max([10000]+[float(r['inferred_gain']) for r in data]+
              [float(r['ion_gain'])+float(r['ion_gain_se'] or 0) for r in sim])
    step = 1000*math.ceil(top/5000)
    X = lambda h: 96+(float(h)-1600)*2.35
    Y = lambda v: 480-370*float(v)/(5*step)
    parts = ['<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="605" viewBox="0 0 1000 605">',
             '<rect width="100%" height="100%" fill="white"/>',
             '<g font-family="Arial,sans-serif" font-size="15" fill="#131820">']
    add = parts.append
    def label(x,y,s,anchor='start'):
        add(f'<text x="{x}" y="{y}" text-anchor="{anchor}">{s}</text>')
    def line(x,y,u,v,c='black'):
        add(f'<path d="M{x},{y} L{u},{v}" stroke="{c}" fill="none" stroke-width="1.5"/>')
    add('<text x="60" y="34" font-size="23" font-weight="bold">Prototype 3 hypothesis   /   Gain vs anode voltage</text>')
    if sim:
        label(60,66,'Black  ·  Simulated ion gain, muon-based SE when available')
    if data:
        label(540,66,'Blue circles  ·  Chamber 0      Orange squares  ·  Chamber 1')
    for j in range(6):
        y = Y(j*step)
        line(90,y,939,y,'#d9dfe5')
        label(80,y+5,f'{j*step:,}','end')
    for h in range(1600,1951,50):
        line(X(h),480,X(h),486)
        label(X(h),505,str(h),'middle')
    line(90,480,939,480)
    line(90,480,90,90)
    label(512,532,'Anode voltage [V]','middle')
    label(90,93,'Gain')
    prev = None
    for r in sim:
        x, g, e = X(r['hv']), float(r['ion_gain']), float(r['ion_gain_se'] or 0)
        y = Y(g)
        if prev:
            line(*prev,x,y)
        prev = x,y
        line(x,Y(g-e),x,Y(g+e))
        add(f'<circle cx="{x}" cy="{y}" r="3.5"/>')
    for r in data:
        x, y = X(r['hv']), Y(r['inferred_gain'])
        title = 'Run {run}, {gain_mV_fC:g} mV/fC, {threshold_mV:g} mV {flags}'.format(**r)
        fill = 'none' if r['flags'] else 'currentColor'
        if r['chamber']==0:
            tag = f'circle cx="{x}" cy="{y}" r="5" color="#145aac"'
        else:
            tag = f'rect x="{x-5}" y="{y-5}" width="10" height="10" color="#d45e0a"'
        add(f'<{tag} fill="{fill}" stroke="currentColor" stroke-width="2"><title>{title}</title></{tag.split()[0]}>')
    if data:
        label(60,562,'Beam points are preliminary MPV estimates. Open markers flag run comments. Hover for run and settings.')
        label(60,584,'Different observables and particle samples. No absolute calibration or efficiency inference.')
    add('</g></svg>')
    with path.open('x', encoding='utf8') as f:
        f.write('\n'.join(parts))


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    sub = cli.add_subparsers(dest='action', required=True)
    run = sub.add_parser('run')
    run.add_argument('binary', type=Path)
    run.add_argument('out', type=Path)
    run.add_argument('--muons', type=int, default=1)
    run.add_argument('--first-seed', type=int, default=260822)
    run.add_argument('--hv', type=int, nargs='+', default=GRID)
    cmp = sub.add_parser('compare')
    cmp.add_argument('xlsx', type=Path)
    cmp.add_argument('out', type=Path)
    cmp.add_argument('--summary', type=Path)
    a = cli.parse_args()
    if a.action == 'run':
        execute(a.binary, a.out, a.muons, sorted(a.hv), a.first_seed)
    else:
        compare(a.xlsx, a.out, a.summary)
