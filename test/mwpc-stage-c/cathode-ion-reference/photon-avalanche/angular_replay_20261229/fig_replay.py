"""Figure of the replay; numbers copied from the errors_replay.py output (hist.json)."""
import json,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H=json.load(open('hist.json')); plt.rcParams.update({'font.size':12.5}); f,a=plt.subplots(1,3,figsize=(17,5.2),constrained_layout=True); c={'base':'k','u20':'#c0392b','b35':'#1d55d6'}
e=np.array(H['res_edges']); L={'base':'LUT as it is, SD 590 µm','u20':'20% of ions spread evenly, SD 613 µm','b35':'avalanche SD 35°, SD 606 µm'}
for k in('base','u20','b35'): a[0].stairs(H['res'][k],e*1e3,color=c[k],lw=2,label=L[k])
a[0].set(xlabel='u reconstructed − u true (µm)',ylabel='crossings per 50 µm',title='Position error in u',ylim=(0,1500),xticks=[-2000,-1000,0,1000,2000]); a[0].legend(frameon=False,fontsize=11,loc='upper center')
e=np.array(H['du_edges']); L={'u20':'20% spread evenly, RMS 56 µm','b35':'avalanche SD 35°, RMS 39 µm'}
for k in('u20','b35'): a[1].stairs(H['du'][k],e*1e3,color=c[k],lw=2,label=L[k])
a[1].set(xlabel='change of u for the same crossing (µm)',ylabel='crossings per 10 µm',title='Shift caused by the change',ylim=(0,5000)); a[1].legend(frameon=False,fontsize=11,loc='upper center')
for k,l in(('u10','10% spread evenly'),('u20','20% spread evenly'),('b35','avalanche SD 35°')): q=np.array(H['angle'][k]); a[2].errorbar(q[:,0],q[:,2],yerr=q[:,3]/np.sqrt(q[:,1]),fmt='o-',ms=5,color={'u10':'#e59866'}.get(k,c.get(k)),label=l)
a[2].axhline(0,color='gray',lw=.6); a[2].axvline(0,color='gray',lw=.6); a[2].set(xlabel='track angle along the wires (deg)',ylabel='mean shift of u (µm)',title='Same calibration kept: shift grows with angle'); a[2].legend(frameon=False,fontsize=11,loc='upper left')
f.suptitle('35,147 simulated muon crossings, 2100 V, charge integrated to 200 ns. No noise, threshold or electronics.',fontsize=12.5); f.savefig('/home/claude/out/angular_replay.png',dpi=130)
