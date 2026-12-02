#!/usr/bin/env python3
"""Read-only interactive NA60+ K2A U/V waveform explorer.

Reads a previously computed K2A evaluation:
  .../k2a/muon_NNNN/replay/waveforms.csv
  .../k2a/muon_NNNN/prompt/prompt_waveforms.csv
Writes a self-contained HTML dashboard *outside the source evaluation directory*.

Requires: numpy, pandas, plotly. Never runs Garfield, K2A, or modifies kernels/archives.
"""
import argparse
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

try:
    from plotly.offline import get_plotlyjs
except ImportError as e:
    raise SystemExit("Missing plotly. Install it in your Python environment (python3 -m pip install plotly).") from e


def choose_eval(runs_root: Path, event: str, eval_dir: str | None) -> Path:
    if eval_dir:
        d = Path(eval_dir).expanduser().resolve()
        if not (d / 'replay' / 'waveforms.csv').is_file():
            raise SystemExit(f'Missing {d}/replay/waveforms.csv')
        return d
    paths = list(runs_root.expanduser().glob(f'mip_chain_*/k2a/{event}/replay/waveforms.csv'))
    if not paths:
        raise SystemExit(f'No K2A waveform files for {event} under {runs_root}/mip_chain_*/k2a/; use --eval-dir')
    return max(paths, key=lambda p: p.stat().st_mtime).parent.parent


def read_curves(base: Path):
    ion = pd.read_csv(base / 'replay' / 'waveforms.csv')
    prompt_path = base / 'prompt' / 'prompt_waveforms.csv'
    prompt = pd.read_csv(prompt_path) if prompt_path.is_file() else None
    if 'time_center_ns' not in ion:
        raise SystemExit('Expected time_center_ns in replay/waveforms.csv')
    t = ion['time_center_ns'].to_numpy(dtype=float)
    if len(t) < 2 or not np.all(np.isfinite(t)) or not np.all(np.diff(t) > 0):
        raise SystemExit('Unexpected time axis')
    dt = float(np.median(np.diff(t)))
    if not np.allclose(np.diff(t), dt, rtol=1e-6, atol=1e-6):
        raise SystemExit('Non-uniform time bins; this dashboard expects uniform current bins')
    if prompt is not None and (len(prompt) != len(ion) or not np.allclose(prompt['time_center_ns'].to_numpy(), t)):
        raise SystemExit('Ion and prompt time axes do not match')
    data = {'t': np.round(t, 7).tolist(), 'dt': dt, 'planes': {}}
    for plane in ('U', 'V'):
        rex = re.compile(rf'^{plane}_(-?\d+)$')
        ion_cols = {int(rex.fullmatch(col).group(1)): col for col in ion if rex.fullmatch(col)}
        if not ion_cols:
            raise SystemExit(f'No {plane}_NNN columns in replay waveforms')
        ele_cols = {} if prompt is None else {int(rex.fullmatch(col).group(1)): col for col in prompt if rex.fullmatch(col)}
        ids = sorted(set(ion_cols) | set(ele_cols))
        Ii = np.stack([ion[ion_cols[k]].to_numpy(float) if k in ion_cols else np.zeros(len(t)) for k in ids])
        Ie = np.stack([prompt[ele_cols[k]].to_numpy(float) if k in ele_cols else np.zeros(len(t)) for k in ids]) if prompt is not None else np.zeros_like(Ii)
        if not np.all(np.isfinite(Ii)) or not np.all(np.isfinite(Ie)):
            raise SystemExit(f'Nonfinite {plane} currents')
        I = Ii + Ie
        Qi, Qe = np.cumsum(Ii * dt, axis=1), np.cumsum(Ie * dt, axis=1)
        Q = Qi + Qe
        score = np.max(np.abs(Q), axis=1)
        top = np.sort(np.argsort(-score)[:min(9, len(ids))])
        data['planes'][plane] = {
            'ids': [int(ids[j]) for j in top],
            'I': [np.round(I[j], 8).tolist() for j in top],
            'Q': [np.round(Q[j], 7).tolist() for j in top],
            'I_total': np.round(I.sum(axis=0), 8).tolist(),
            'I_ions': np.round(Ii.sum(axis=0), 8).tolist(),
            'I_electrons': np.round(Ie.sum(axis=0), 8).tolist(),
            'Q_total': np.round(Q.sum(axis=0), 7).tolist(),
            'Q_ions': np.round(Qi.sum(axis=0), 7).tolist(),
            'Q_electrons': np.round(Qe.sum(axis=0), 7).tolist(),
            'total_strips': len(ids),
            'ions_final_fC': float(Qi[:, -1].sum()),
            'electrons_final_fC': float(Qe[:, -1].sum()),
        }
    return data


PAGE = r'''<!doctype html>
<html lang="en"><head><meta charset="UTF-8"/><meta name="viewport" content="width=device-width,initial-scale=1"/>
<title>NA60+ MWPC — __EVENT__ strip signals</title>
<style>
:root{color-scheme:light;font:15px/1.42 system-ui,-apple-system,"Segoe UI",Arial,sans-serif;color:#17212d;background:#f4f6fa}
main{max-width:1510px;margin:20px auto;padding:0 18px}h1{font-size:25px;margin:10px 0}p{color:#526176}
.top{background:white;border:1px solid #e1e6ee;border-radius:12px;padding:18px;margin-bottom:14px}
.controls{display:flex;align-items:center;gap:16px;flex-wrap:wrap}input[type=range]{width:min(700px,85vw);accent-color:#285eac}
.grid{display:grid;grid-template-columns:1.15fr 1.15fr .85fr;gap:12px;margin-bottom:16px}
.chart{background:#fff;border:1px solid #e1e6ee;border-radius:12px;min-height:315px}
.tag{font-size:17px;font-weight:650;margin:22px 0 9px}.stats{font-variant-numeric:tabular-nums;font-weight:500}
small{color:#64748b}@media(max-width:1000px){.grid{grid-template-columns:1fr}}
</style></head><body><main><h1>NA60+ MWPC — __EVENT__</h1>
<p>Real archived Heed + Garfield++ ion clouds → K2A 10 ns-bin U/V strip currents; read-only visualization of existing waveforms, not a new simulation.</p>
<div class="top"><div class="controls"><label for="tSlider"><b>Time:</b> <span id="tLabel"></span> ns</label>
<input id="tSlider" type="range" min="0" value="0" step="1"><button id="play">▶ Play</button>
<label>View <select id="horizon"><option value="1200">0–1200 ns</option><option value="7000">Full 7 µs</option></select></label>
</div><p class="stats" id="stats"></p><small>Hover or zoom the curves for exact values. The slider moves the time cursor and updates charge accumulated on each displayed strip. The black trace sums <i>all</i> strips; only the strongest nine strips appear individually. The electron component is shown separately. Current units are fC/ns; cumulative charge units are fC.</small></div>
<div class="tag">U plane</div><div class="grid"><div id="UI" class="chart"></div><div id="UQ" class="chart"></div><div id="UB" class="chart"></div></div>
<div class="tag">V plane</div><div class="grid"><div id="VI" class="chart"></div><div id="VQ" class="chart"></div><div id="VB" class="chart"></div></div>
<p><small>Plots show integrated induced charge over the K2A waveform window, not avalanche ion charge. Dashed electron/ion traces are the respective contributions to the plane sum. The display does not calculate electronics shaping, thresholds or track reconstruction.</small></p>
</main><script>__PLOTLY__</script><script>
const D=__DATA__;const t=D.t;const sl=document.getElementById('tSlider');sl.max=t.length-1;
const palette=['#1a8a89','#6d55ae','#e28a2d','#4784bd','#59a46b','#bd557a','#9e8b3f','#b570c8','#5e778b'];
const graphCfg={responsive:true,displaylogo:false};
const common={margin:{l:67,r:12,t:43,b:54},paper_bgcolor:'white',plot_bgcolor:'white',hovermode:'x unified',legend:{orientation:'h',y:-.24,font:{size:10}},font:{size:11},xaxis:{title:'Time [ns]',range:[0,1200],zeroline:false,gridcolor:'#e9edf3'},yaxis:{zeroline:false,gridcolor:'#e9edf3'}};
const copy=o=>JSON.parse(JSON.stringify(o));
for(const pl of ['U','V']){
 const a=D.planes[pl];
 const curr=[{x:t,y:a.I_total,name:'All strips · total',line:{color:'#142c45',width:2.5}},
 {x:t,y:a.I_ions,name:'Ions · total',line:{color:'#bb4e4c',dash:'dash',width:1.6}},
 {x:t,y:a.I_electrons,name:'Electrons · total',line:{color:'#777d86',dash:'dot',width:1.5}}];
 const ch=[{x:t,y:a.Q_total,name:'All strips · total',line:{color:'#142c45',width:2.5}},
 {x:t,y:a.Q_ions,name:'Ions · total',line:{color:'#bb4e4c',dash:'dash',width:1.6}},
 {x:t,y:a.Q_electrons,name:'Electrons · total',line:{color:'#777d86',dash:'dot',width:1.5}}];
 a.ids.forEach((id,j)=>{
  curr.push({x:t,y:a.I[j],name:'Strip '+id,line:{color:palette[j],width:1.1}});
  ch.push({x:t,y:a.Q[j],name:'Strip '+id,line:{color:palette[j],width:1.1}});
 });
 const l1=copy(common);l1.title={text:pl+' · induced current [fC/ns]',font:{size:14}};l1.yaxis.title='fC/ns';
 const l2=copy(common);l2.title={text:pl+' · cumulative induced charge [fC]',font:{size:14}};l2.yaxis.title='fC';
 for(const lay of [l1,l2])lay.shapes=[{type:'line',xref:'x',yref:'paper',x0:t[0],x1:t[0],y0:0,y1:1,line:{color:'#ec6c40',width:2,dash:'dash'}}];
 Plotly.newPlot(pl+'I',curr,l1,graphCfg);Plotly.newPlot(pl+'Q',ch,l2,graphCfg);
 Plotly.newPlot(pl+'B',[{type:'bar',x:a.ids.map(x=>''+x),y:a.Q.map(row=>row[0]),marker:{color:palette}}],
 {title:{text:pl+' · charge per strip',font:{size:14}},margin:{l:55,r:8,t:43,b:54},paper_bgcolor:'white',plot_bgcolor:'white',xaxis:{title:'Strip ID'},yaxis:{title:'Accumulated fC',gridcolor:'#e9edf3'},font:{size:11}},graphCfg);
}
let running=false,timer=null;
function update(){const j=+sl.value;document.getElementById('tLabel').textContent=t[j].toFixed(1);
 let ss=[];for(const pl of ['U','V']){const a=D.planes[pl];Plotly.restyle(pl+'B',{y:[a.Q.map(row=>row[j])]});
  for(const kind of ['I','Q'])Plotly.relayout(pl+kind,{'shapes[0].x0':t[j],'shapes[0].x1':t[j]});
  ss.push(`${pl}: ${a.Q_total[j].toFixed(2)} fC total (${a.Q_ions[j].toFixed(2)} ions + ${a.Q_electrons[j].toFixed(2)} electrons; ${a.total_strips} strips)`);
 }document.getElementById('stats').textContent=ss.join('   |   ');
}
sl.addEventListener('input',update);
document.getElementById('horizon').addEventListener('change',e=>{const hi=+e.target.value;for(const id of ['UI','UQ','VI','VQ'])Plotly.relayout(id,{'xaxis.range':[0,hi]});});
document.getElementById('play').addEventListener('click',()=>{running=!running;const btn=document.getElementById('play');btn.textContent=running?'■ Stop':'▶ Play';
 if(timer){clearInterval(timer);timer=null;}if(running){timer=setInterval(()=>{sl.value=(+sl.value+1)%t.length;update();},65);}});
update();
</script></body></html>'''


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--runs-root', default=str(Path.home() / 'na6p' / 'primary_lut_2100_runs'))
    ap.add_argument('--event', default='muon_0587')
    ap.add_argument('--eval-dir', help='Exact path to an existing K2A evaluation directory (contains replay/ and prompt/)')
    ap.add_argument('--out', required=True, help='Path for a new HTML dashboard (outside the K2A input folder)')
    args = ap.parse_args()
    d = choose_eval(Path(args.runs_root), args.event, args.eval_dir)
    out = Path(args.out).expanduser().resolve()
    if d == out or d in out.parents or out in (d / 'replay', d / 'prompt'):
        raise SystemExit('Output must be outside source K2A evaluation directory')
    if out.exists():
        raise SystemExit(f'Output already exists, refusing overwrite: {out}')
    payload = read_curves(d)
    html = (PAGE.replace('__PLOTLY__', get_plotlyjs())
            .replace('__DATA__', json.dumps(payload, separators=(',', ':'), allow_nan=False))
            .replace('__EVENT__', args.event))
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(html, encoding='utf8')
    print(f'PASS: {out} ({len(html)/1e6:.2f} MB), {len(payload["t"])} time bins, source {d}')


if __name__ == '__main__':
    main()
